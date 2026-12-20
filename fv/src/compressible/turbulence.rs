// SPDX-License-Identifier: AGPL-3.0-or-later
//! The k-ω SST model of Menter, Kuntz & Langtry (2003) for the density-based solver: turbulent
//! flow of a compressible gas, wall-resolved (the first cell next to a wall at y+ of about 1).
//!
//! Written from the equations of the NASA Turbulence Modeling Resource ("SST-2003", conservative
//! form) and the constants of [`crate::turbulence`]'s pressure-based model, so that the two
//! agree where the density is constant:
//!
//! ```text
//! ∂(ρk)/∂t + ∇·(ρ u k)  = P − β* ρ ω k + ∇·[(μ + σ_k μ_t) ∇k]
//! ∂(ρω)/∂t + ∇·(ρ u ω)  = γ ρ P/μ_t − β ρ ω² + ∇·[(μ + σ_ω μ_t) ∇ω] + 2 (1 − F1) ρ σ_ω2/ω ∇k·∇ω
//! μ_t = ρ a1 k / max(a1 ω, F2 S),   P = min(μ_t (S² − ⅔ (∇·u)²), 10 β* ρ k ω)
//! ```
//!
//! ρk and ρω are two more variables of each cell next to the five of the gas, stepped by the
//! same three-stage Runge–Kutta scheme as the flow ([`Euler::runge_kutta`]):
//!
//! * They are carried by the mass flux of the flow's Riemann solver with the value of the cell
//!   the mass comes from (first-order upwind): never negative, whatever the mesh does to ω
//!   next to a wall.
//! * Their diffusion has the same least-squares face gradients as the viscous flux. The
//!   diffusivity of ω between two cells is that of the near-wall profile ω ∝ 1/y², as in the
//!   pressure-based model ([`crate::turbulence::sst::near_wall_flux`]), and the production and
//!   destruction of ω are their mean over the cell for the profile of ω around it
//!   ([`crate::turbulence::sst::near_wall_source_factor`]).
//! * The destruction terms (β* ω in the k equation, β ω in the ω equation) are treated
//!   implicitly in each stage, per cell, so the stiff near-wall values of ω leave the time step
//!   to the flow; the production and the cross-diffusion are explicit.
//! * Next to a no-slip wall ω is held at Menter's value 6 ν / (β₁ d²) (ν at the wall's
//!   temperature, d the distance of the cell centre), and k is 0 on the wall, with 10 times
//!   the held ω as the wall's face value: the mesh must resolve the viscous sublayer.
//! * The momentum and energy equations get the eddy viscosity μ_t in the stress, and
//!   c_p μ_t / Pr_t (Pr_t = 0.9) in the heat flux. The ⅔ ρ k terms of the stress and of the
//!   energy, and the diffusion of k in the energy equation, are left out, as in the "m"
//!   variants of the Turbulence Modeling Resource: they are small while k / a² is small.
//!
//! The free stream carries an intensity and a viscosity ratio ([`Inflow::from_intensity`]);
//! the boundary faces where the gas comes in through an inlet or a far field take them.

use super::{correct_gradient, Cons, Euler, GasBc, GasError, Prim, ViscGrad, WallHeat};
use crate::V3;
use fluidcraft_mesh::geom::{add, dot, norm, scale, sub};
use rayon::prelude::*;

pub use crate::turbulence::{Inflow, BETA_STAR, KAPPA};

/// a₁ of the eddy viscosity limiter.
pub const A1: f64 = 0.31;
/// σ_k, σ_ω, β and γ of the inner (1, k-ω) and the outer (2, k-ε) set.
pub const SIGMA_K: [f64; 2] = [0.85, 1.0];
pub const SIGMA_W: [f64; 2] = [0.5, 0.856];
pub const BETA: [f64; 2] = [0.075, 0.0828];
pub const GAMMA: [f64; 2] = [5.0 / 9.0, 0.44];
/// Turbulent Prandtl number of the heat flux.
pub const PRANDTL_T: f64 = 0.9;

/// A cell next to a no-slip wall.
#[derive(Clone, Copy, Debug)]
pub(crate) struct WallCell {
    pub(crate) cell: usize,
    /// The wall's temperature, K, when it is held at one; None where the gas next to it sets it.
    pub(crate) wall_temperature: Option<f64>,
}

/// The state of the k-ω model of a run, [`Euler::turbulence`].
pub struct Sst {
    /// ρk and ρω of each cell, kg/(m s²) and kg/(m³ s).
    pub q: Vec<[f64; 2]>,
    /// Distance from each cell centre to the nearest no-slip wall, m (a very large number with no
    /// wall: F1 and F2 are then 0).
    pub distance: Vec<f64>,
    /// Eddy viscosity of each cell at the start of the last step, Pa s: it sets the next time
    /// step.
    pub mu_t: Vec<f64>,
    /// k and ω of the gas that comes in through each patch (None: nothing comes in there, or
    /// nothing is given).
    pub inflow: Vec<Option<Inflow>>,
    /// The smallest k (m²/s²) and ω (1/s) the equations keep.
    pub floor: [f64; 2],
    /// The cells next to a no-slip wall (where ω is held).
    pub(crate) walls: Vec<WallCell>,
}

/// What [`Sst::closure`] finds from the flow and the model's variables at one stage.
pub(super) struct Closure {
    /// k and ω of each cell, floored, with the wall cells' ω held.
    pub spec: Vec<[f64; 2]>,
    pub mu_t: Vec<f64>,
    /// Least-squares gradients of k and ω.
    pub gk: Vec<V3>,
    pub gw: Vec<V3>,
    /// k and ω on the boundary faces where they are given (a wall, an inlet where gas comes in);
    /// None: zero gradient. Index face − internal faces.
    pub given: Vec<Option<[f64; 2]>>,
    /// μ + σ μ_t of the k and the ω equation in each cell.
    pub gamma: Vec<[f64; 2]>,
    /// The diffusivity (μ) on a boundary face with a given value: the wall's, from its
    /// temperature; the cell's otherwise.
    pub gamma_given: Vec<[f64; 2]>,
    /// Explicit sources of ρk and ρω per volume.
    pub src: Vec<[f64; 2]>,
    /// Implicit sink coefficients of ρk and ρω (1/s): the sources are −sink · ρk and −sink · ρω.
    pub sink: Vec<[f64; 2]>,
    /// The blending function F1.
    pub f1: Vec<f64>,
}

/// The right-hand side of the model's two equations at one stage.
pub struct Rates {
    /// Net rate of ρk and ρω into each cell times its volume, from fluxes and explicit sources.
    pub r: Vec<[f64; 2]>,
    /// Implicit sink coefficients, 1/s.
    pub sink: Vec<[f64; 2]>,
    /// The eddy viscosity of each cell, Pa s.
    pub mu_t: Vec<f64>,
}

/// What a scene shows of the model.
pub struct Outputs {
    /// k, m²/s².
    pub k: Vec<f64>,
    /// ω, 1/s.
    pub omega: Vec<f64>,
    /// μ_t, Pa s.
    pub mu_t: Vec<f64>,
    /// F1.
    pub f1: Vec<f64>,
}

impl Euler {
    /// Turn on the k-ω SST model: the run must be viscous ([`Euler::viscous`]). `start` is the
    /// k and ω of every cell at the start, `inflow` the k and ω of the gas that comes in through
    /// each named patch (an inlet or far-field boundary). Walls need the viscosity too: they
    /// are the no-slip walls ([`GasBc::Wall`]) of the run.
    pub fn enable_sst(&mut self, start: Inflow, inflow: &[(&str, Inflow)]) -> Result<(), GasError> {
        if self.viscous.is_none() {
            return Err(GasError::NotViscous);
        }
        let m = &self.mesh;
        let (own, sf, fc, cc) = (m.mesh.owner(), m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
        let mut per_patch: Vec<Option<Inflow>> = vec![None; m.mesh.patches().len()];
        for (name, t) in inflow {
            match m.mesh.patches().iter().position(|p| p.name == *name) {
                Some(k) => per_patch[k] = Some(*t),
                None => return Err(GasError::UnknownPatch(name.to_string())),
            }
        }
        let mut wall_patches = Vec::new();
        let mut walls: Vec<WallCell> = Vec::new();
        let mut seen = vec![false; m.n_cells()];
        let mut normal_distance = vec![f64::INFINITY; m.n_cells()];
        for (k, p) in m.mesh.patches().iter().enumerate() {
            if let Some(GasBc::Wall { heat, .. }) = self.bcs[k] {
                wall_patches.push(k);
                for f in p.faces() {
                    let c = own[f];
                    let n = scale(sf[f], 1.0 / norm(sf[f]));
                    normal_distance[c] = normal_distance[c].min(dot(sub(fc[f], cc[c]), n).abs());
                    if !std::mem::replace(&mut seen[c], true) {
                        walls.push(WallCell {
                            cell: c,
                            wall_temperature: match heat {
                                WallHeat::Temperature(t) => Some(t),
                                _ => None,
                            },
                        });
                    }
                }
            }
        }
        let n = m.n_cells();
        let distance = if wall_patches.is_empty() {
            vec![1e30; n]
        } else {
            let mut d = crate::turbulence::wall_distance(m, &wall_patches);
            for w in &walls {
                d[w.cell] = d[w.cell].min(normal_distance[w.cell]);
            }
            d
        };
        let a = self.scales[1];
        let floor = [1e-14 * a * a, 1e-6 * a / self.length.max(1e-300)];
        let mu_t = self.cons.iter().map(|c| c[0] * start.k / start.omega).collect();
        let mut s = Sst { q: self.cons.iter().map(|c| [c[0] * start.k, c[0] * start.omega]).collect(), distance, mu_t, inflow: per_patch, floor, walls };
        let held = s.held_omega(self, &|c| super::to_prim(&self.gas, &self.cons[c]));
        for (c, om) in held {
            s.q[c][1] = self.cons[c][0] * om;
        }
        self.turbulence = Some(s);
        Ok(())
    }

    /// The model's variables after one Runge–Kutta stage with weight `a` on the base state
    /// `base` (the step's start): the stage update of [`Euler::runge_kutta`] with the
    /// destruction implicit, the floors, and the wall cells' ω.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn turbulence_stage(&self, next: &[Cons], base: &[[f64; 2]], cur: &[[f64; 2]], rates: &Rates, dt: &[f64], vol: &[f64], a: f64) -> Vec<[f64; 2]> {
        let s = self.turbulence.as_ref().expect("the model is on");
        let mut q: Vec<[f64; 2]> = (0..cur.len())
            .into_par_iter()
            .map(|c| {
                let rho = next[c][0];
                std::array::from_fn(|k| {
                    let explicit = a * base[c][k] + (1.0 - a) * (cur[c][k] + dt[c] / vol[c] * rates.r[c][k]);
                    (explicit / (1.0 + (1.0 - a) * dt[c] * rates.sink[c][k])).max(rho * s.floor[k])
                })
            })
            .collect();
        for (c, om) in s.held_omega(self, &|c| super::to_prim(&self.gas, &next[c])) {
            q[c][1] = next[c][0] * om;
        }
        q
    }

    /// k, ω, μ_t and F1 of every cell at the current state, for scenes and reports. None
    /// without the model.
    pub fn turbulence_outputs(&self) -> Option<Outputs> {
        let s = self.turbulence.as_ref()?;
        let v = self.viscous?;
        let m = &self.mesh;
        let (ni, nf, own) = (m.n_internal(), m.mesh.n_faces(), m.mesh.owner());
        let w = self.prims();
        let ghosts: Vec<Option<Prim>> = (ni..nf).map(|f| self.bcs[m.face_patch[f - ni]].map(|_| self.ghost(f, &w[own[f]]))).collect();
        let vg = self.viscous_gradients(&v, &w, &ghosts);
        let c = s.closure(self, &w, &vg, &s.q, &ghosts);
        Some(Outputs { k: c.spec.iter().map(|v| v[0]).collect(), omega: c.spec.iter().map(|v| v[1]).collect(), mu_t: c.mu_t, f1: c.f1 })
    }
}

impl Sst {
    /// Menter's ω of the cells next to no-slip walls, 6 ν / (β₁ d²), as (cell, ω): ν the
    /// kinematic viscosity at the wall's temperature when the wall holds one and at the cell's
    /// otherwise, d the distance of the cell centre from the wall.
    fn held_omega(&self, e: &Euler, prim: &dyn Fn(usize) -> Prim) -> Vec<(usize, f64)> {
        let v = e.viscous.expect("the model runs with viscosity");
        self.walls
            .iter()
            .map(|w| {
                let p = prim(w.cell);
                let t = w.wall_temperature.unwrap_or_else(|| p.temperature(&e.gas));
                let nu = v.mu.at(t) / e.gas.density(p.p, t);
                let d = self.distance[w.cell];
                (w.cell, 6.0 * nu / (BETA[0] * d * d))
            })
            .collect()
    }

    /// The model's closure at the stage values `q` (ρk and ρω) of the flow `w`: the eddy
    /// viscosity of every cell, its sources and the data of the transport of k and ω.
    /// `vg` has the gradients of the velocity.
    pub(super) fn closure(&self, e: &Euler, w: &[Prim], vg: &ViscGrad, q: &[[f64; 2]], ghosts: &[Option<Prim>]) -> Closure {
        let m = &e.mesh;
        let (ni, nf, n) = (m.n_internal(), m.mesh.n_faces(), m.n_cells());
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, fc, cc) = (m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
        let v = e.viscous.expect("the model runs with viscosity");
        // k and ω of each cell, the wall cells' ω held
        let mut spec: Vec<[f64; 2]> = (0..n).into_par_iter().map(|c| [(q[c][0] / w[c].rho).max(self.floor[0]), (q[c][1] / w[c].rho).max(self.floor[1])]).collect();
        for (c, om) in self.held_omega(e, &|c| w[c]) {
            spec[c][1] = om;
        }
        // k and ω on the boundary faces that give them: 0 and 10 times the held ω on a wall, the
        // inflow where the gas comes in
        let given: Vec<Option<[f64; 2]>> = (ni..nf)
            .into_par_iter()
            .map(|f| {
                let patch = m.face_patch[f - ni];
                let b = e.bcs[patch]?;
                let c = own[f];
                match b {
                    GasBc::Wall { .. } => Some([0.0, 10.0 * spec[c][1]]),
                    _ => {
                        let inflow = self.inflow[patch]?;
                        let g = ghosts[f - ni]?;
                        let n = scale(sf[f], 1.0 / norm(sf[f]));
                        let through = dot(scale(add(w[c].u, g.u), 0.5), n);
                        (through < 0.0).then_some([inflow.k, inflow.omega])
                    }
                }
            })
            .collect();
        let (gk, gw): (Vec<V3>, Vec<V3>) = (0..n)
            .into_par_iter()
            .map(|c| {
                let mut b = [[0.0f64; 3]; 2];
                for &f in m.mesh.cell_faces(c) {
                    let (d, val) = if f < ni {
                        let o = if own[f] == c { nb[f] } else { own[f] };
                        (sub(cc[o], cc[c]), spec[o])
                    } else {
                        if e.bcs[m.face_patch[f - ni]].is_none() {
                            continue;
                        }
                        (sub(fc[f], cc[c]), given[f - ni].unwrap_or(spec[c]))
                    };
                    let wt = 1.0 / dot(d, d);
                    for k in 0..2 {
                        for i in 0..3 {
                            b[k][i] += wt * d[i] * (val[k] - spec[c][k]);
                        }
                    }
                }
                let a = &e.ls[c];
                (std::array::from_fn(|i| dot(a[i], b[0])), std::array::from_fn(|i| dot(a[i], b[1])))
            })
            .unzip();
        // the sources of ω as their mean over each cell for the profile of ω around it, like the
        // pressure-based model's ([`crate::turbulence::sst::near_wall_source_factor`])
        let mut held = vec![false; n];
        for wall in &self.walls {
            held[wall.cell] = true;
        }
        let omega_cells: Vec<f64> = spec.iter().map(|v| v[1]).collect();
        let mean = crate::turbulence::sst::near_wall_source_factor(m, &self.distance, &omega_cells, &held);
        let rows: Vec<Row> = (0..n)
            .into_par_iter()
            .map(|c| {
                let rho = w[c].rho;
                let [k, om] = spec[c];
                let mu = v.mu.at(vg.t[c]);
                let nu = mu / rho;
                let d = self.distance[c];
                let g = &vg.grad[c];
                // S² = 2 S_ij S_ij and the same of the traceless strain
                let mut s2 = 0.0;
                for (i, gi) in g.iter().take(3).enumerate() {
                    for (j, gij) in gi.iter().enumerate() {
                        let s = 0.5 * (gij + g[j][i]);
                        s2 += 2.0 * s * s;
                    }
                }
                let div = g[0][0] + g[1][1] + g[2][2];
                let s2_traceless = (s2 - 2.0 / 3.0 * div * div).max(0.0);
                let kw = dot(gk[c], gw[c]);
                let cd = (2.0 * SIGMA_W[1] / om * kw).max(1e-10);
                let inner = (k.sqrt() / (BETA_STAR * om * d)).max(500.0 * nu / (d * d * om));
                let f1 = inner.min(4.0 * SIGMA_W[1] * k / (cd * d * d)).powi(4).tanh();
                let arg2 = (2.0 * k.sqrt() / (BETA_STAR * om * d)).max(500.0 * nu / (d * d * om));
                let f2 = (arg2 * arg2).tanh();
                let denominator = (A1 * om).max(f2 * s2.sqrt());
                let mu_t = rho * A1 * k / denominator;
                // P / μ_t with the limit P ≤ 10 β* ρ k ω
                let strain = s2_traceless.min(10.0 * BETA_STAR * om * denominator / A1);
                let blend = |p: [f64; 2]| f1 * p[0] + (1.0 - f1) * p[1];
                let cross = 2.0 * (1.0 - f1) * rho * SIGMA_W[1] / om * kw;
                Row {
                    mu_t,
                    f1,
                    gamma: [mu + blend(SIGMA_K) * mu_t, mu + blend(SIGMA_W) * mu_t],
                    src: [mu_t * strain, blend(GAMMA) * rho * strain * mean[c] + cross.max(0.0)],
                    sink: [BETA_STAR * om, blend(BETA) * om * mean[c] + (-cross).max(0.0) / (rho * om)],
                }
            })
            .collect();
        // the wall's own viscosity on its faces
        let gamma_given: Vec<[f64; 2]> = (ni..nf)
            .into_par_iter()
            .map(|f| {
                let c = own[f];
                match (given[f - ni], e.bcs[m.face_patch[f - ni]]) {
                    (Some(_), Some(GasBc::Wall { .. })) => {
                        let mu = v.mu.at(vg.bvals[f - ni].map_or(vg.t[c], |b| b[3]));
                        [mu, mu]
                    }
                    _ => rows[c].gamma,
                }
            })
            .collect();
        Closure {
            spec,
            mu_t: rows.iter().map(|r| r.mu_t).collect(),
            gk,
            gw,
            given,
            gamma: rows.iter().map(|r| r.gamma).collect(),
            gamma_given,
            src: rows.iter().map(|r| r.src).collect(),
            sink: rows.iter().map(|r| r.sink).collect(),
            f1: rows.iter().map(|r| r.f1).collect(),
        }
    }

    /// The fluxes and sources of ρk and ρω into each cell: the mass flux of each face (the
    /// first component of `fluxes`) carries the value of the cell the mass comes from, and the
    /// gradients of k and ω diffuse them.
    pub(super) fn transport(&self, e: &Euler, fluxes: &[Cons], cl: Closure) -> Rates {
        let m = &e.mesh;
        let (ni, nf) = (m.n_internal(), m.mesh.n_faces());
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, fc, cc) = (m.mesh.face_areas(), m.mesh.face_centres(), m.mesh.cell_centres());
        let vol = m.mesh.cell_volumes();
        // the diffusivity of ω across an internal face: the linear interpolation, scaled to the
        // flux of the near-wall profile ω ∝ 1/y²
        let omega: Vec<f64> = cl.spec.iter().map(|v| v[1]).collect();
        let mut gamma_w: Vec<f64> = (0..ni).map(|f| m.weight[f] * cl.gamma[own[f]][1] + (1.0 - m.weight[f]) * cl.gamma[nb[f]][1]).collect();
        crate::turbulence::sst::near_wall_flux(m, &self.distance, &omega, &mut gamma_w);
        let face: Vec<[f64; 2]> = (0..nf)
            .into_par_iter()
            .map(|f| {
                let o = own[f];
                let area = norm(sf[f]);
                let n = scale(sf[f], 1.0 / area);
                let mdot = fluxes[f][0];
                let grads = |c: usize| [cl.gk[c], cl.gw[c]];
                if f < ni {
                    let p = nb[f];
                    let d = sub(cc[p], cc[o]);
                    let (go, gp) = (grads(o), grads(p));
                    std::array::from_fn(|k| {
                        let up = if mdot >= 0.0 { cl.spec[o][k] } else { cl.spec[p][k] };
                        let gamma = if k == 0 { m.weight[f] * cl.gamma[o][0] + (1.0 - m.weight[f]) * cl.gamma[p][0] } else { gamma_w[f] };
                        let gf = correct_gradient(scale(add(go[k], gp[k]), 0.5), cl.spec[p][k] - cl.spec[o][k], d);
                        mdot * up - gamma * dot(gf, n) * area
                    })
                } else if e.bcs[m.face_patch[f - ni]].is_none() {
                    [0.0; 2]
                } else {
                    match cl.given[f - ni] {
                        Some(val) => {
                            let d = sub(fc[f], cc[o]);
                            let go = grads(o);
                            std::array::from_fn(|k| {
                                // gas coming in brings the given value, gas going out its own
                                let carried = if mdot < 0.0 { val[k] } else { cl.spec[o][k] };
                                let gf = correct_gradient(go[k], val[k] - cl.spec[o][k], d);
                                mdot * carried - cl.gamma_given[f - ni][k] * dot(gf, n) * area
                            })
                        }
                        None => std::array::from_fn(|k| mdot * cl.spec[o][k]),
                    }
                }
            })
            .collect();
        let r: Vec<[f64; 2]> = (0..m.n_cells())
            .into_par_iter()
            .map(|c| {
                let mut r = [0.0; 2];
                for &f in m.mesh.cell_faces(c) {
                    let s = if own[f] == c { -1.0 } else { 1.0 };
                    for k in 0..2 {
                        r[k] += s * face[f][k];
                    }
                }
                for (rk, sk) in r.iter_mut().zip(cl.src[c]) {
                    *rk += vol[c] * sk;
                }
                r
            })
            .collect();
        Rates { r, sink: cl.sink, mu_t: cl.mu_t }
    }
}

/// The closure of one cell.
struct Row {
    mu_t: f64,
    f1: f64,
    gamma: [f64; 2],
    src: [f64; 2],
    sink: [f64; 2],
}
