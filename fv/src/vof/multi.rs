// SPDX-License-Identifier: AGPL-3.0-or-later
//! Three or more immiscible fluids on the volume-of-fluid solver: water under oil under air,
//! two liquids released together in a dam break.
//!
//! Each fluid k has a volume fraction β_k, and Σ β_k = 1 in every cell. Their mixture is one
//! fluid with ρ = Σ β_k ρ_k and μ = Σ β_k μ_k, which the two-phase solver
//! [`super::inter::TwoPhase`] moves with its pressure–velocity coupling, gravity and boundaries
//! as they are. Its water fraction becomes the density's share of the range ρ_min … ρ_max,
//!
//! ```text
//! α = (ρ − ρ_min) / (ρ_max − ρ_min) = Σ w_k β_k,    w_k = (ρ_k − ρ_min) / (ρ_max − ρ_min),
//! ```
//!
//! so that its two-phase density ρ_min + α (ρ_max − ρ_min) is the mixture's, and its α flux
//! Σ w_k F_k carries the mixture's mass flux exactly: Σ ρ_k F_k = ρ_min φ + (ρ_max − ρ_min)
//! Σ w_k F_k for face volume fluxes F_k with Σ F_k = φ. The viscosity, which is not linear in
//! the density, comes from the fractions themselves ([`Multiphase::viscosity`]).
//!
//! Each time step moves the fractions together, in the sub-steps of the free-surface scheme
//! ([`alpha::advance`]: the Courant number of a sub-step stays below
//! [`AlphaSettings::max_courant`]):
//!
//! 1. Every fluid gets the upwind face flux φ β_k of its donor cell (bounded, but it smears),
//!    and a compressive face value of the HRIC or CICSAM kind from its own normalised
//!    variable. The face values are scaled to sum to one, so the high-order corrections
//!    φ (β_k,f − β_k,D) of all fluids sum to zero on every face.
//! 2. Each fluid's corrections are limited cell by cell as in Zalesak's flux-corrected
//!    transport, which keeps it inside [0, 1] and the range of its neighbours. A face takes
//!    the smallest of the fluids' limiter coefficients, so the limited fluxes still sum to the
//!    volume flux φ and every fluid stays bounded (a smaller coefficient only takes away
//!    correction). The interface between any two fluids is sharpened that way.
//! 3. Every fluid but the last is updated from its fluxes, which conserves it exactly. The
//!    last, the background (the gas of a free surface), is what the others leave, β_N = 1 −
//!    Σ_{k<N} β_k, so the fractions sum to one to round-off. Its face flux φ − Σ_{k<N} F_k
//!    conserves it as far as φ is divergence free; where the solver's tolerance leaves the
//!    others summing to a little more than one, they are scaled back and the volume this moves
//!    is booked per fluid ([`Multiphase::clipped`]), so the volume monitor shows it.
//!
//! With two fluids this is the two-phase scheme itself: the face values of α and 1 − α of
//! HRIC and CICSAM already sum to one, and the limiter coefficients of the two are the same.
//!
//! Sources (clean room: papers and textbooks only):
//! * C. W. Hirt, B. D. Nichols, *Volume of fluid (VOF) method for the dynamics of free
//!   boundaries*, J. Comput. Phys. 39 (1981) 201–225.
//! * O. Ubbink, R. I. Issa, *A method for capturing sharp fluid interfaces on arbitrary meshes*,
//!   J. Comput. Phys. 153 (1999) 26–50 (CICSAM).
//! * S. Muzaferija, M. Perić, *Computation of free-surface flows using interface-tracking and
//!   interface-capturing methods*, in O. Mahrenholtz, M. Markiewicz (eds.), Nonlinear Water
//!   Wave Interaction, WIT Press, 1999 (HRIC).
//! * J. H. Ferziger, M. Perić, R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed.,
//!   Springer, 2020 (interface capturing; the mixture's density and viscosity).
//! * S. T. Zalesak, *Fully multidimensional flux-corrected transport algorithms for fluids*,
//!   J. Comput. Phys. 31 (1979) 335–362 (the limiter).
//! * R. Löhner, K. Morgan, J. Peraire, M. Vahdati, *Finite element flux-corrected transport
//!   (FEM-FCT) for the Euler and Navier–Stokes equations*, Int. J. Numer. Meth. Fluids 7
//!   (1987) 1093–1109 (one limiter coefficient shared by several transported quantities).

use super::alpha::{self, AlphaSettings, AlphaStats, InterfaceScheme};
use super::inter::{Phases, TwoPhase};
use crate::field::{Bc, ScalarField};
use crate::{grad, FvMesh, V3};
use fluidcraft_case::{Issue, NodePath};
use fluidcraft_mesh::geom::{dot, norm, sub};

/// One fluid of a mixture of immiscible fluids.
#[derive(Clone, Debug, PartialEq)]
pub struct Fluid {
    pub name: String,
    /// Density, kg/m³.
    pub rho: f64,
    /// Dynamic viscosity, Pa·s.
    pub mu: f64,
}

/// Where a fluid starts ([`Multiphase::place`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Region {
    /// Between two heights `from` < `to` (m), measured along `up` (against gravity): a layer.
    Layer { up: V3, from: f64, to: f64 },
    /// An axis-aligned box from corner `min` to corner `max` (m). A cell the box cuts gets the
    /// share of its volume inside, sampled to well under 1 % of the cell.
    Box { min: V3, max: V3 },
    /// The whole domain.
    All,
}

/// Three or more immiscible fluids (see the module documentation). The last fluid is the
/// background: it fills what the others leave, and it is what flows in at open boundaries.
#[derive(Clone, Debug)]
pub struct Multiphase {
    pub fluids: Vec<Fluid>,
    /// Volume fraction of each fluid, in the cells and on the boundary faces.
    pub fractions: Vec<ScalarField>,
    /// Volume each fluid lost (+) or gained (−) where moved fractions overlapped and were
    /// scaled back, m³, since the start.
    pub clipped: Vec<f64>,
    /// Volume each fluid carried out through the boundaries (+) or in (−), m³, since the start.
    pub outflow: Vec<f64>,
    /// Each fluid's volume at the start, m³ ([`Multiphase::reset_monitor`]).
    pub volume0: Vec<f64>,
}

impl Multiphase {
    /// `fluids` on mesh `m`, all the background (the last fluid) at first; with the boundary
    /// conditions of the two-phase solver's water fraction `alpha` (inlets and openings given,
    /// walls zero gradient). What flows in at a given boundary is the background until
    /// [`Multiphase::set_inflow`] says otherwise.
    pub fn new(m: &FvMesh, alpha: &ScalarField, fluids: Vec<Fluid>) -> Result<Multiphase, String> {
        if fluids.len() < 2 {
            return Err("a mixture needs two fluids or more".into());
        }
        for f in &fluids {
            if !(f.rho.is_finite() && f.rho > 0.0 && f.mu.is_finite() && f.mu >= 0.0) {
                return Err(format!(
                    "{}: the density must be above zero and the viscosity zero or more",
                    f.name
                ));
            }
        }
        let n = fluids.len();
        let fractions = (0..n)
            .map(|k| {
                let v = if k == n - 1 { 1.0 } else { 0.0 };
                let mut f = ScalarField::uniform(
                    m,
                    &format!("fraction.{}", fluids[k].name),
                    v,
                    Bc::ZeroGradient,
                );
                f.bcs = alpha.bcs.clone();
                f
            })
            .collect();
        let mut s = Multiphase {
            clipped: vec![0.0; n],
            outflow: vec![0.0; n],
            volume0: vec![0.0; n],
            fluids,
            fractions,
        };
        s.reset_monitor(m);
        Ok(s)
    }

    /// The background fluid's index (the last).
    pub fn background(&self) -> usize {
        self.fluids.len() - 1
    }

    /// Index of the fluid called `name`.
    pub fn index(&self, name: &str) -> Option<usize> {
        self.fluids.iter().position(|f| f.name == name)
    }

    fn range(&self) -> (f64, f64) {
        self.fluids
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                (lo.min(f.rho), hi.max(f.rho))
            })
    }

    /// Each fluid's weight w_k = (ρ_k − ρ_min) / (ρ_max − ρ_min) in the two-phase solver's
    /// water fraction (all 0 when the densities are equal).
    pub fn weights(&self) -> Vec<f64> {
        let (lo, hi) = self.range();
        self.fluids
            .iter()
            .map(|f| {
                if hi > lo {
                    (f.rho - lo) / (hi - lo)
                } else {
                    0.0
                }
            })
            .collect()
    }

    /// The two-phase solver's phases that carry the mixture: the heaviest fluid as its water,
    /// the lightest as its air.
    pub fn phases(&self) -> Phases {
        let heaviest = (0..self.fluids.len())
            .max_by(|&a, &b| self.fluids[a].rho.total_cmp(&self.fluids[b].rho));
        let lightest = (0..self.fluids.len())
            .min_by(|&a, &b| self.fluids[a].rho.total_cmp(&self.fluids[b].rho));
        let (h, l) = (
            &self.fluids[heaviest.unwrap_or(0)],
            &self.fluids[lightest.unwrap_or(0)],
        );
        Phases {
            rho_water: h.rho,
            rho_air: l.rho,
            mu_water: h.mu,
            mu_air: l.mu,
        }
    }

    /// The water fraction α = Σ w_k β_k of every cell that carries the mixture's density.
    pub fn alpha(&self) -> Vec<f64> {
        let w = self.weights();
        let n = self.fractions[0].cells.len();
        (0..n)
            .map(|c| {
                self.fractions
                    .iter()
                    .zip(&w)
                    .map(|(f, w)| w * f.cells[c])
                    .sum()
            })
            .collect()
    }

    /// The fraction of every cell that is not the background: the liquids under a gas.
    pub fn liquid(&self) -> Vec<f64> {
        self.fractions[self.background()]
            .cells
            .iter()
            .map(|b| 1.0 - b)
            .collect()
    }

    /// The water fraction with which fluid `k` flows in: its weight.
    pub fn inflow_alpha(&self, k: usize) -> f64 {
        self.weights()[k]
    }

    /// Fluid `k` flows in through patch `patch` (an inlet).
    pub fn set_inflow(&mut self, m: &FvMesh, patch: &str, k: usize) {
        let ni = m.n_internal();
        let Some(p) = m.mesh.patches().iter().find(|p| p.name == patch) else {
            return;
        };
        for f in p.faces() {
            for (j, fr) in self.fractions.iter_mut().enumerate() {
                fr.boundary[f - ni] = if j == k { 1.0 } else { 0.0 };
            }
        }
    }

    /// Fluid `k` flows in through patch `patch` below the height `level` (measured along `up`),
    /// the background above it: a calm sea outside an opening. A face the level cuts gets the
    /// share of its height below the level.
    pub fn set_inflow_below(&mut self, m: &FvMesh, patch: &str, k: usize, up: V3, level: f64) {
        let ni = m.n_internal();
        let bg = self.background();
        let Some(p) = m.mesh.patches().iter().find(|p| p.name == patch) else {
            return;
        };
        let (pts, fc) = (m.mesh.points(), m.mesh.face_centres());
        for f in p.faces() {
            let (lo, hi) = m
                .mesh
                .face(f)
                .iter()
                .map(|&i| dot(pts[i], up))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
                    (lo.min(h), hi.max(h))
                });
            let below = if hi - lo < 1e-12 {
                if dot(fc[f], up) < level {
                    1.0
                } else {
                    0.0
                }
            } else {
                ((level - lo) / (hi - lo)).clamp(0.0, 1.0)
            };
            for (j, fr) in self.fractions.iter_mut().enumerate() {
                fr.boundary[f - ni] = if j == k {
                    below
                } else if j == bg {
                    1.0 - below
                } else {
                    0.0
                };
            }
        }
    }

    /// Fill `region` with fluid `k`: the region's share s of a cell becomes fluid `k`. It takes
    /// that volume from the background first and only then from the other fluids, in proportion
    /// to what they hold, so regions that do not overlap (layers on top of each other, boxes
    /// side by side) share a cell exactly, and a later region goes over an earlier one where they
    /// do overlap.
    pub fn place(&mut self, m: &FvMesh, k: usize, region: &Region) {
        let n = m.n_cells();
        let share: Vec<f64> = match *region {
            Region::All => vec![1.0; n],
            Region::Layer { up, from, to } => (0..n)
                .map(|c| {
                    super::init::cell_fraction_below(m, c, up, to)
                        - super::init::cell_fraction_below(m, c, up, from)
                })
                .collect(),
            Region::Box { min, max } => {
                // sampled; half-open, so that boxes side by side take every sample once
                let mut f = ScalarField::uniform(m, "share", 0.0, Bc::ZeroGradient);
                super::init::fill(m, &mut f, 3, |x| {
                    (0..3).all(|i| x[i] >= min[i] && x[i] < max[i])
                });
                f.cells
            }
        };
        let bg = self.background();
        for (c, s) in share.into_iter().enumerate() {
            // the region adds what the cell does not hold of fluid k yet, at most its share
            let mut need = s.clamp(0.0, 1.0).min(1.0 - self.fractions[k].cells[c]);
            if need <= 0.0 {
                continue;
            }
            let mut added = 0.0;
            if k != bg {
                let take = need.min(self.fractions[bg].cells[c]);
                self.fractions[bg].cells[c] -= take;
                added += take;
                need -= take;
            }
            let others = |j: usize| j != k && (j != bg || k == bg);
            let held: f64 = (0..self.fluids.len())
                .filter(|&j| others(j))
                .map(|j| self.fractions[j].cells[c])
                .sum();
            if need > 0.0 && held > 0.0 {
                let keep = (1.0 - need / held).max(0.0);
                for j in (0..self.fluids.len()).filter(|&j| others(j)) {
                    let b = self.fractions[j].cells[c];
                    added += b * (1.0 - keep);
                    self.fractions[j].cells[c] = b * keep;
                }
            }
            self.fractions[k].cells[c] += added;
        }
        for f in self.fractions.iter_mut() {
            f.update_boundary(m, None);
        }
    }

    /// Move the fractions through one flow step with face fluxes `flux` (divergence free) and
    /// set the two-phase solver's water fraction `alpha` from them (see the module
    /// documentation). Returns the α face fluxes Σ w_k F_k averaged over the sub-steps (for the
    /// mass flux) and the statistics of α.
    pub fn alpha_step(
        &mut self,
        m: &FvMesh,
        alpha: &mut ScalarField,
        flux: &[f64],
        dt: f64,
        s: &AlphaSettings,
    ) -> (Vec<f64>, AlphaStats) {
        let co = alpha::cell_courant(m, flux, dt)
            .into_iter()
            .fold(0.0, f64::max);
        let n_sub = ((co / s.max_courant).ceil() as usize).clamp(1, s.max_sub_cycles.max(1));
        let dts = dt / n_sub as f64;
        let (nf, ni) = (m.mesh.n_faces(), m.n_internal());
        let w = self.weights();
        let mut alpha_flux = vec![0.0; nf];
        let mut outflow = 0.0;
        for _ in 0..n_sub {
            let fluxes = self.sub_step(m, flux, dts, s);
            for (k, fk) in fluxes.iter().enumerate() {
                let out = (ni..nf).map(|f| fk[f]).sum::<f64>() * dts;
                self.outflow[k] += out;
                outflow += w[k] * out;
                for f in 0..nf {
                    alpha_flux[f] += w[k] * fk[f] / n_sub as f64;
                }
            }
        }
        for f in self.fractions.iter_mut() {
            f.update_boundary(m, None);
        }
        alpha.cells = self.alpha();
        alpha.update_boundary(m, None);
        let vol = m.mesh.cell_volumes();
        let stats = AlphaStats {
            sub_cycles: n_sub,
            courant: co,
            min: alpha.cells.iter().cloned().fold(f64::INFINITY, f64::min),
            max: alpha
                .cells
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max),
            volume: alpha.cells.iter().zip(vol).map(|(a, v)| a * v).sum(),
            boundary_outflow: outflow,
        };
        (alpha_flux, stats)
    }

    /// One bounded sub-step of all fractions; returns every fluid's face fluxes.
    fn sub_step(&mut self, m: &FvMesh, flux: &[f64], dt: f64, s: &AlphaSettings) -> Vec<Vec<f64>> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let cc = m.mesh.cell_centres();
        let vol = m.mesh.cell_volumes();
        let (ni, nf, nc) = (m.n_internal(), m.mesh.n_faces(), m.n_cells());
        let n = self.fluids.len();
        let bg = n - 1;
        let compress = s.scheme != InterfaceScheme::Upwind;
        for f in self.fractions.iter_mut() {
            f.update_boundary(m, None);
        }
        let grads: Vec<Vec<V3>> = self
            .fractions
            .iter()
            .map(|f| {
                if compress {
                    grad::least_squares(m, f)
                } else {
                    Vec::new()
                }
            })
            .collect();
        // upwind fluxes, and the corrections to the face values scaled to sum to one
        let mut low = vec![vec![0.0; nf]; n];
        let mut anti = vec![vec![0.0; nf]; n];
        let mut face = vec![0.0; n];
        for f in 0..ni {
            let fl = flux[f];
            if fl == 0.0 {
                continue;
            }
            let (d, acc) = if fl > 0.0 {
                (own[f], nb[f])
            } else {
                (nb[f], own[f])
            };
            let courant = fl.abs() * dt / vol[d];
            let dv = sub(cc[acc], cc[d]);
            for k in 0..n {
                let b = &self.fractions[k].cells;
                low[k][f] = fl * b[d];
                face[k] = if compress {
                    face_value(s.scheme, b, &grads[k], d, acc, courant, dv)
                } else {
                    b[d]
                };
            }
            let sum: f64 = face.iter().sum();
            if !compress || sum <= 1e-12 {
                continue;
            }
            for k in 0..n {
                anti[k][f] = fl * (face[k] / sum - self.fractions[k].cells[d]);
            }
        }
        // boundary faces: the owner's fractions flow out, the boundary's (scaled to sum to one)
        // flow in
        let mut inflow = vec![0.0; n];
        for f in ni..nf {
            let fl = flux[f];
            if fl == 0.0 || matches!(self.fractions[0].bc_of(m, f), Bc::Empty) {
                continue;
            }
            if fl > 0.0 {
                for k in 0..n {
                    low[k][f] = fl * self.fractions[k].cells[own[f]];
                }
                continue;
            }
            for k in 0..n {
                inflow[k] = self.fractions[k].boundary[f - ni].clamp(0.0, 1.0);
            }
            let sum: f64 = inflow.iter().sum();
            for k in 0..n {
                low[k][f] = fl
                    * match sum > 1e-12 {
                        true => inflow[k] / sum,
                        false if k == bg => 1.0,
                        false => 0.0,
                    };
            }
        }
        // one limiter coefficient per face for all fluids: the smallest of theirs
        let mut lambda = vec![1.0_f64; ni];
        if compress && s.limiter {
            for k in 0..n {
                let coef = limiter(m, &self.fractions[k], flux, &low[k], &anti[k], dt);
                for f in 0..ni {
                    if anti[k][f] != 0.0 {
                        lambda[f] = lambda[f].min(coef[f]);
                    }
                }
            }
        }
        let mut total = low;
        for k in 0..n {
            for f in 0..ni {
                total[k][f] += lambda[f] * anti[k][f];
            }
        }
        // the background carries what the others leave of the volume flux
        for f in 0..nf {
            total[bg][f] = flux[f] - (0..bg).map(|k| total[k][f]).sum::<f64>();
        }
        let mut net = vec![0.0; nc];
        for k in 0..bg {
            net.iter_mut().for_each(|x| *x = 0.0);
            for f in 0..nf {
                net[own[f]] += total[k][f];
                if f < ni {
                    net[nb[f]] -= total[k][f];
                }
            }
            for c in 0..nc {
                self.fractions[k].cells[c] -= dt / vol[c] * net[c];
            }
        }
        self.fill_background(m);
        total
    }

    /// The background fills what the others leave, β_N = 1 − Σ_{k<N} β_k. Where the others sum
    /// to more than one, they are scaled back to one and the volume this moves is booked.
    fn fill_background(&mut self, m: &FvMesh) {
        let bg = self.background();
        let vol = m.mesh.cell_volumes();
        for c in 0..m.n_cells() {
            let sum: f64 = (0..bg).map(|k| self.fractions[k].cells[c]).sum();
            if sum > 1.0 {
                for k in 0..bg {
                    let b = self.fractions[k].cells[c];
                    self.fractions[k].cells[c] = b / sum;
                    self.clipped[k] += (b - b / sum) * vol[c];
                }
                // 1 − sum would have kept the background's volume; 0 adds sum − 1
                self.clipped[bg] -= (sum - 1.0) * vol[c];
                self.fractions[bg].cells[c] = 0.0;
            } else {
                self.fractions[bg].cells[c] = 1.0 - sum;
            }
        }
    }

    /// The mixture's viscosity Σ β_k μ_k, Pa·s: in every cell, and on every boundary face.
    pub fn viscosity(&self) -> (Vec<f64>, Vec<f64>) {
        let mix = |at: &dyn Fn(&ScalarField) -> f64| -> f64 {
            self.fractions
                .iter()
                .zip(&self.fluids)
                .map(|(f, fl)| at(f) * fl.mu)
                .sum()
        };
        let cells = (0..self.fractions[0].cells.len())
            .map(|c| mix(&|f| f.cells[c]))
            .collect();
        let faces = (0..self.fractions[0].boundary.len())
            .map(|b| mix(&|f| f.boundary[b]))
            .collect();
        (cells, faces)
    }

    /// The mixture's viscosity Σ β_k μ_k on boundary face `b` (counted from the first boundary
    /// face), Pa·s.
    pub fn boundary_viscosity(&self, b: usize) -> f64 {
        self.fractions
            .iter()
            .zip(&self.fluids)
            .map(|(f, fl)| f.boundary[b] * fl.mu)
            .sum()
    }

    /// Each fluid's volume in the domain, m³.
    pub fn volumes(&self, m: &FvMesh) -> Vec<f64> {
        let vol = m.mesh.cell_volumes();
        self.fractions
            .iter()
            .map(|f| f.cells.iter().zip(vol).map(|(b, v)| b * v).sum())
            .collect()
    }

    /// The largest |Σ β_k − 1| of any cell.
    pub fn sum_error(&self) -> f64 {
        (0..self.fractions[0].cells.len())
            .map(|c| (self.fractions.iter().map(|f| f.cells[c]).sum::<f64>() - 1.0).abs())
            .fold(0.0, f64::max)
    }

    /// The volumes now are the start of the volume monitor.
    pub fn reset_monitor(&mut self, m: &FvMesh) {
        self.volume0 = self.volumes(m);
        self.outflow.iter_mut().for_each(|x| *x = 0.0);
        self.clipped.iter_mut().for_each(|x| *x = 0.0);
    }

    /// How much of each fluid went missing since the start, relative to the domain's volume:
    /// (V + outflow − V₀) / V_domain. Equal to the booked overlap volume over the domain's
    /// volume ([`Multiphase::clipped`]) when the transport conserves each fluid.
    pub fn volume_errors(&self, m: &FvMesh) -> Vec<f64> {
        let total: f64 = m.mesh.cell_volumes().iter().sum();
        self.volumes(m)
            .iter()
            .zip(&self.outflow)
            .zip(&self.volume0)
            .map(|((v, o), v0)| (v + o - v0) / total)
            .collect()
    }
}

/// Preflight of a run with more fluids: a fluid that starts in fewer full cells than cells its
/// interfaces cut is thinner than about three cells across and smears into its neighbours
/// (a volume-of-fluid interface takes about two cells).
pub fn preflight(s: &TwoPhase, physics: &str) -> Vec<Issue> {
    let Some(mp) = &s.multiphase else {
        return vec![];
    };
    let node = NodePath::from(format!("physics/{physics}/multiphase"));
    let mut out = vec![];
    for (k, fl) in mp.fluids.iter().enumerate().take(mp.background()) {
        let b = &mp.fractions[k].cells;
        let full = b.iter().filter(|&&x| x >= 0.99).count();
        let cut = b.iter().filter(|&&x| x > 0.01 && x < 0.99).count();
        if cut > 0 && full < cut {
            out.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "{} starts in {full} full cells and {cut} cells it shares with other fluids: thinner than about three cells across, it smears into them.",
                        fl.name
                    ),
                )
                .rule("vof.multiphase.thin")
                .hint("Refine the mesh across the layer to five cells or more."),
            );
        }
    }
    out
}

/// Compressive face value of fraction `b` on the face from donor `d` to acceptor `acc`: the
/// normalised-variable scheme of the free-surface transport ([`alpha::advance`]) with the
/// virtual upwind–upwind value of the donor's gradient `g`; the donor value where the
/// neighbourhood is flat.
fn face_value(
    scheme: InterfaceScheme,
    b: &[f64],
    g: &[V3],
    d: usize,
    acc: usize,
    courant: f64,
    dv: V3,
) -> f64 {
    let au = (b[acc] - 2.0 * dot(dv, g[d])).clamp(0.0, 1.0);
    let den = b[acc] - au;
    if den.abs() < 1e-9 {
        return b[d];
    }
    let ad = (b[d] - au) / den;
    let gn = norm(g[d]);
    let cos_theta = if gn > 1e-300 {
        (dot(g[d], dv) / (gn * norm(dv))).abs()
    } else {
        0.0
    };
    au + alpha::compressive(scheme, ad, courant, cos_theta) * den
}

/// Zalesak's limiter coefficient of every internal face for one fraction `b` with upwind fluxes
/// `low` and corrections `anti`: the largest share of each correction that keeps every cell
/// inside [0, 1] and the range of its own and its neighbours' old and upwind values.
fn limiter(
    m: &FvMesh,
    b: &ScalarField,
    flux: &[f64],
    low: &[f64],
    anti: &[f64],
    dt: f64,
) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let vol = m.mesh.cell_volumes();
    let (ni, nf, nc) = (m.n_internal(), m.mesh.n_faces(), m.n_cells());
    let a = &b.cells;
    let mut net = vec![0.0; nc];
    for f in 0..nf {
        net[own[f]] += low[f];
        if f < ni {
            net[nb[f]] -= low[f];
        }
    }
    let atd: Vec<f64> = (0..nc).map(|c| a[c] - dt / vol[c] * net[c]).collect();
    let mut amax: Vec<f64> = (0..nc).map(|c| a[c].max(atd[c])).collect();
    let mut amin: Vec<f64> = (0..nc).map(|c| a[c].min(atd[c])).collect();
    for f in 0..ni {
        let (p, n) = (own[f], nb[f]);
        let (hp, lp) = (a[p].max(atd[p]), a[p].min(atd[p]));
        let (hn, ln) = (a[n].max(atd[n]), a[n].min(atd[n]));
        amax[p] = amax[p].max(hn);
        amax[n] = amax[n].max(hp);
        amin[p] = amin[p].min(ln);
        amin[n] = amin[n].min(lp);
    }
    for f in ni..nf {
        if flux[f] < 0.0 && !matches!(b.bc_of(m, f), Bc::Empty) {
            let v = b.boundary[f - ni].clamp(0.0, 1.0);
            let c = own[f];
            amax[c] = amax[c].max(v);
            amin[c] = amin[c].min(v);
        }
    }
    // incoming (P+) and outgoing (P−) corrections of every cell
    let mut pp = vec![0.0; nc];
    let mut pm = vec![0.0; nc];
    for f in 0..ni {
        let x = anti[f];
        let (p, n) = (own[f], nb[f]);
        if x > 0.0 {
            pm[p] += x;
            pp[n] += x;
        } else {
            pp[p] -= x;
            pm[n] -= x;
        }
    }
    let ratio = |room: f64, c: usize, p: f64| {
        if p > 1e-300 {
            (room.max(0.0) * vol[c] / dt / p).min(1.0)
        } else {
            0.0
        }
    };
    let rp: Vec<f64> = (0..nc)
        .map(|c| ratio(amax[c].min(1.0) - atd[c], c, pp[c]))
        .collect();
    let rm: Vec<f64> = (0..nc)
        .map(|c| ratio(atd[c] - amin[c].max(0.0), c, pm[c]))
        .collect();
    (0..ni)
        .map(|f| {
            let (p, n) = (own[f], nb[f]);
            if anti[f] > 0.0 {
                rm[p].min(rp[n])
            } else {
                rp[p].min(rm[n])
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// A closed 2D box of nx × ny cells over [0, 1]².
    fn closed_box(nx: usize, ny: usize) -> FvMesh {
        let mut b = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [1.0, 1.0], 1.0);
        for k in 0..4 {
            b = b.side(k, "walls", PatchKind::Wall);
        }
        FvMesh::new(b.build().unwrap())
    }

    /// Face fluxes of the single vortex of Rider & Kothe (1998) over the unit square, from its
    /// stream function ψ = sin²(πx) sin²(πy) / π at the ends of every face: divergence free on
    /// every cell to round-off, and zero through the walls.
    fn vortex(m: &FvMesh) -> Vec<f64> {
        use std::f64::consts::PI;
        let psi = |x: f64, y: f64| (PI * x).sin().powi(2) * (PI * y).sin().powi(2) / PI;
        let (sf, fc) = (m.mesh.face_areas(), m.mesh.face_centres());
        (0..m.mesh.n_faces())
            .map(|f| {
                let (s, c) = (sf[f], fc[f]);
                let h = 0.5 * (s[0] * s[0] + s[1] * s[1]).sqrt();
                if s[0].abs() > s[1].abs() {
                    // u = ∂ψ/∂y through a face across x
                    s[0].signum() * (psi(c[0], c[1] + h) - psi(c[0], c[1] - h))
                } else if s[1].abs() > 0.0 {
                    // v = −∂ψ/∂x through a face across y
                    -s[1].signum() * (psi(c[0] + h, c[1]) - psi(c[0] - h, c[1]))
                } else {
                    0.0
                }
            })
            .collect()
    }

    fn fluids() -> Vec<Fluid> {
        vec![
            Fluid {
                name: "Water".into(),
                rho: 998.2,
                mu: 1.002e-3,
            },
            Fluid {
                name: "Oil".into(),
                rho: 900.0,
                mu: 0.05,
            },
            Fluid {
                name: "Air".into(),
                rho: 1.204,
                mu: 1.813e-5,
            },
        ]
    }

    #[test]
    fn weights_carry_the_density_and_viscosity_of_the_mixture() {
        let m = closed_box(4, 4);
        let alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        let mut mp = Multiphase::new(&m, &alpha, fluids()).unwrap();
        let ph = mp.phases();
        assert_eq!((ph.rho_water, ph.rho_air), (998.2, 1.204));
        // a layer of oil between 0.25 and 0.5 m over water below 0.25 m, air above
        let up = [0.0, 1.0, 0.0];
        mp.place(
            &m,
            0,
            &Region::Layer {
                up,
                from: -1.0,
                to: 0.25,
            },
        );
        mp.place(
            &m,
            1,
            &Region::Layer {
                up,
                from: 0.25,
                to: 0.5,
            },
        );
        assert!(mp.sum_error() < 1e-15);
        let a = mp.alpha();
        let cc = m.mesh.cell_centres();
        let (mu, _) = mp.viscosity();
        for c in 0..m.n_cells() {
            let want = match cc[c][1] {
                y if y < 0.25 => (998.2, 1.002e-3),
                y if y < 0.5 => (900.0, 0.05),
                _ => (1.204, 1.813e-5),
            };
            assert!((ph.rho(a[c]) - want.0).abs() < 1e-9, "{c}");
            assert!((mu[c] - want.1).abs() < 1e-15, "{c}");
        }
        let v = mp.volumes(&m);
        assert!(
            (v[0] - 0.25).abs() < 1e-12
                && (v[1] - 0.25).abs() < 1e-12
                && (v[2] - 0.5).abs() < 1e-12,
            "{v:?}"
        );
    }

    #[test]
    fn layers_and_boxes_that_meet_inside_a_cell_share_it_exactly() {
        // ten cells over 1 m: water to 0.33 m and oil to 0.62 m cut two cells
        let m = closed_box(1, 10);
        let alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        let mut mp = Multiphase::new(&m, &alpha, fluids()).unwrap();
        let up = [0.0, 1.0, 0.0];
        mp.place(
            &m,
            0,
            &Region::Layer {
                up,
                from: -1.0,
                to: 0.33,
            },
        );
        mp.place(
            &m,
            1,
            &Region::Layer {
                up,
                from: 0.33,
                to: 0.62,
            },
        );
        let close = |a: [f64; 3], b: [f64; 3]| (0..3).all(|i| (a[i] - b[i]).abs() < 1e-12);
        let at = |mp: &Multiphase, c: usize| [0, 1, 2].map(|k| mp.fractions[k].cells[c]);
        assert!(close(at(&mp, 3), [0.3, 0.7, 0.0]), "{:?}", at(&mp, 3));
        assert!(close(at(&mp, 6), [0.0, 0.2, 0.8]), "{:?}", at(&mp, 6));
        // a later region goes over an earlier one: oil everywhere takes the water's place too
        mp.place(&m, 1, &Region::All);
        assert!(close(at(&mp, 0), [0.0, 1.0, 0.0]) && close(at(&mp, 9), [0.0, 1.0, 0.0]));
        // boxes side by side: the cell their common side cuts in half holds about half of each
        // (the share of a box is sampled), and the second box leaves the first one's water alone
        let m = closed_box(4, 1);
        let alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        let mut mp = Multiphase::new(&m, &alpha, fluids()).unwrap();
        let (lo, hi) = ([0.0, 0.0, -1.0], [1.0, 1.0, 1.0]);
        mp.place(
            &m,
            0,
            &Region::Box {
                min: lo,
                max: [0.375, 1.0, 1.0],
            },
        );
        let water = mp.fractions[0].cells[1];
        assert!((water - 0.5).abs() < 0.02, "{water}");
        mp.place(
            &m,
            1,
            &Region::Box {
                min: [0.375, 0.0, -1.0],
                max: hi,
            },
        );
        assert!(
            close(at(&mp, 1), [water, 1.0 - water, 0.0]),
            "{:?}",
            at(&mp, 1)
        );
        assert!(mp.sum_error() < 1e-15);
    }

    #[test]
    fn moved_fractions_sum_to_one_and_each_fluid_is_kept() {
        // blobs of water and oil next to each other in air, stirred by a vortex; the walls hold
        // everything in
        let m = closed_box(20, 20);
        let alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        let mut mp = Multiphase::new(&m, &alpha, fluids()).unwrap();
        mp.place(
            &m,
            0,
            &Region::Box {
                min: [0.1, 0.1, -1.0],
                max: [0.35, 0.6, 1.0],
            },
        );
        mp.place(
            &m,
            1,
            &Region::Box {
                min: [0.3, 0.2, -1.0],
                max: [0.55, 0.7, 1.0],
            },
        );
        mp.reset_monitor(&m);
        // a vortex in the box: divergence free on the faces, nothing through the walls
        let ni = m.n_internal();
        let flux = vortex(&m);
        let mut a = alpha.clone();
        let s = AlphaSettings::default();
        for _ in 0..40 {
            let (af, st) = mp.alpha_step(&m, &mut a, &flux, 0.01, &s);
            assert!(mp.sum_error() < 1e-14, "{}", mp.sum_error());
            assert!(st.min >= -1e-12 && st.max <= 1.0 + 1e-12);
            assert!(mp
                .fractions
                .iter()
                .all(|f| f.cells.iter().all(|&b| (-1e-12..=1.0 + 1e-12).contains(&b))));
            // the α flux carries the mixture's mass: no flux, no α flux at the walls, and on
            // every face a density between the lightest and the heaviest fluid's
            assert!((ni..m.mesh.n_faces()).all(|f| af[f].abs() < 1e-15));
            assert!(af
                .iter()
                .zip(&flux)
                .all(|(a, f)| a * f >= -1e-15 && a.abs() <= f.abs() * (1.0 + 1e-12) + 1e-15));
        }
        // each fluid's volume is kept: the fluxes sum to the (divergence-free) volume flux, so
        // nothing had to be scaled back
        let errors = mp.volume_errors(&m);
        for (k, e) in errors.iter().enumerate() {
            assert!(e.abs() < 1e-13, "{k}: {e}");
            assert!(mp.clipped[k].abs() < 1e-13, "{k}: {}", mp.clipped[k]);
        }
        // and the fluids moved: the water went down with the vortex (its centre started at 0.35 m)
        let (cc, vol) = (m.mesh.cell_centres(), m.mesh.cell_volumes());
        let v: f64 = (0..m.n_cells())
            .map(|c| mp.fractions[0].cells[c] * vol[c])
            .sum();
        let y = (0..m.n_cells())
            .map(|c| mp.fractions[0].cells[c] * vol[c] * cc[c][1])
            .sum::<f64>()
            / v;
        assert!(y < 0.3, "{y}");
    }

    #[test]
    fn two_fluids_move_as_the_two_phase_scheme() {
        // water and air: the fractions' scheme is the free-surface scheme itself
        let m = closed_box(16, 16);
        let alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        let two = vec![
            Fluid {
                name: "Water".into(),
                rho: 998.2,
                mu: 1.002e-3,
            },
            Fluid {
                name: "Air".into(),
                rho: 1.204,
                mu: 1.813e-5,
            },
        ];
        let mut mp = Multiphase::new(&m, &alpha, two).unwrap();
        mp.place(
            &m,
            0,
            &Region::Box {
                min: [0.2, 0.2, -1.0],
                max: [0.45, 0.7, 1.0],
            },
        );
        let mut a = alpha.clone();
        a.cells = mp.alpha();
        let mut b = a.clone();
        let flux = vortex(&m);
        for scheme in [InterfaceScheme::Cicsam, InterfaceScheme::Hric] {
            let s = AlphaSettings {
                scheme,
                ..Default::default()
            };
            for _ in 0..20 {
                let (fa, _) = alpha::advance(&m, &mut a, &flux, 0.02, &s);
                let (fb, _) = mp.alpha_step(&m, &mut b, &flux, 0.02, &s);
                let worst = a
                    .cells
                    .iter()
                    .zip(&b.cells)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0.0, f64::max);
                assert!(worst < 1e-10, "{scheme:?}: {worst}");
                assert!(fa
                    .iter()
                    .zip(&fb)
                    .all(|(x, y)| (x - y).abs() < 1e-10 * (1.0 + x.abs())));
            }
        }
    }

    #[test]
    fn an_inlet_brings_its_fluid_and_the_fractions_still_sum_to_one() {
        // a channel along x: oil flows in on the left and the outlet on the right lets out what
        // comes; water in the bottom half to start with
        let mut b = BlockMesh::new_2d(20, 10, [0.0, 0.0], [2.0, 1.0], 1.0);
        b = b
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch);
        b = b
            .side(2, "walls", PatchKind::Wall)
            .side(3, "walls", PatchKind::Wall);
        let m = FvMesh::new(b.build().unwrap());
        let mut alpha = ScalarField::uniform(&m, "alpha", 0.0, Bc::ZeroGradient);
        alpha.set_patch(&m, "inlet", |_| 0.0);
        let mut mp = Multiphase::new(&m, &alpha, fluids()).unwrap();
        mp.place(
            &m,
            0,
            &Region::Layer {
                up: [0.0, 1.0, 0.0],
                from: -1.0,
                to: 0.5,
            },
        );
        mp.set_inflow(&m, "inlet", 1);
        mp.reset_monitor(&m);
        // uniform flow at 1 m/s along x
        let sf = m.mesh.face_areas();
        let flux: Vec<f64> = (0..m.mesh.n_faces()).map(|f| sf[f][0]).collect();
        let inlet = m.mesh.patch("inlet").unwrap().faces();
        let (s, dt) = (AlphaSettings::default(), 0.02);
        let mut a = alpha.clone();
        let mut oil_in = 0.0;
        for _ in 0..30 {
            let (af, st) = mp.alpha_step(&m, &mut a, &flux, dt, &s);
            assert!(mp.sum_error() < 1e-14, "{}", mp.sum_error());
            assert!(st.min >= -1e-12 && st.max <= 1.0 + 1e-12);
            // oil comes in at the inlet: α = w_oil there
            for f in inlet.clone() {
                assert!((af[f] - mp.weights()[1] * flux[f]).abs() < 1e-12);
                oil_in -= flux[f] * dt;
            }
        }
        // the oil that came in is in the domain or went out at the outlet (the outflow is net
        // of what came in), and so is every other fluid
        for (k, e) in mp.volume_errors(&m).iter().enumerate() {
            assert!(e.abs() < 1e-12, "{k}: {e}");
        }
        let v = mp.volumes(&m);
        assert!(
            v[1] > 0.5 * oil_in && v[1] <= oil_in + 1e-12,
            "{} {oil_in}",
            v[1]
        );
    }
}
