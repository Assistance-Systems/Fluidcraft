// SPDX-License-Identifier: AGPL-3.0-or-later
//! Walls for the turbulence models: the distance of every cell to the nearest wall, the wall
//! faces, and the law of the wall that links the speed of the cell next to a wall to the
//! friction velocity u_τ.
//!
//! The law is a [`WallLaw`]: by default Spalding's (1961), a single formula from the viscous
//! sublayer (u+ = y+) through the buffer layer to the log layer (u+ = ln(y+)/κ + B), so it holds
//! wherever the first cell centre lies. A model whose own inner-layer solution is known supplies
//! that instead ([`super::RansModel::wall_law`]). The [`WallTreatment`] decides what the models
//! do with it.

use super::KAPPA;
use crate::field::{Bc, ScalarField};
use crate::ops;
use crate::solve::{self, Controls};
use crate::{grad, FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_mesh::geom::{dot, norm, sub};
use std::sync::Arc;

/// Log-law intercept B (u+ = ln(y+)/κ + B) of Spalding's wall law.
pub const B: f64 = 5.2;

/// A law of the wall: the mean velocity of the inner layer, u+ as a function of y+, which links
/// the speed at the first cell centre to the friction velocity u_τ. The wall treatments take
/// u_τ, y+ and the momentum wall flux from it. [`Spalding`] is the default; a model whose own
/// solution of the inner layer is known supplies that ([`super::RansModel::wall_law`]), so that
/// the wall shear agrees with the profile the model produces in the cells above.
pub trait WallLaw: Send + Sync + std::fmt::Debug {
    /// u+ at `y_plus`.
    fn u_plus(&self, y_plus: f64) -> f64;
    /// Friction velocity (m/s) from the speed `u` along the wall at distance `d` from it, with
    /// kinematic viscosity `nu`: the u_τ with u/u_τ = u+(d u_τ/ν). Zero when u is.
    fn friction_velocity(&self, u: f64, d: f64, nu: f64) -> f64;
    /// The intercept of the law's log layer, lim (u+ − ln(y+)/κ) far from the wall: B = 5.2 of
    /// Spalding's law by default. Rough walls shift that layer ([`super::rough`]).
    fn intercept(&self) -> f64 {
        B
    }
    /// y+ at `u_plus`, the inverse of [`WallLaw::u_plus`] (rough walls: the virtual origin
    /// whose u+ is the roughness function, [`super::rough`]). By default bisection on ln y+
    /// between u+ (u+ ≤ y+) and a bound found by doubling.
    fn y_plus(&self, u_plus: f64) -> f64 {
        if u_plus.is_nan() || u_plus <= 0.0 {
            return 0.0;
        }
        let (mut lo, mut hi) = (u_plus, 2.0 * u_plus);
        while self.u_plus(hi) < u_plus && hi < 1e300 {
            lo = hi;
            hi *= 2.0;
        }
        for _ in 0..200 {
            let mid = (lo * hi).sqrt();
            if self.u_plus(mid) < u_plus {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo <= 1e-14 * hi {
                break;
            }
        }
        0.5 * (lo + hi)
    }
}

/// Spalding's law of the wall with κ = 0.41 and B = 5.2, the default [`WallLaw`].
#[derive(Clone, Copy, Debug, Default)]
pub struct Spalding;

impl WallLaw for Spalding {
    /// Newton's method on Spalding's y+(u+) = y+, which is convex and increasing in u+, so the
    /// iteration converges from either side. It starts from u+ = y+ (above the root), or from the
    /// log law when that is lower, which lies close to the root far out in the log layer.
    fn u_plus(&self, y_plus: f64) -> f64 {
        if y_plus.is_nan() || y_plus <= 0.0 {
            return 0.0;
        }
        let log = y_plus.ln() / KAPPA + B;
        let mut up = if log > 1.0 && log < y_plus { log } else { y_plus };
        for _ in 0..100 {
            let step = (spalding_y_plus(up) - y_plus) / spalding_slope(up);
            up -= step;
            if step.abs() <= 1e-13 * up {
                break;
            }
        }
        up
    }

    fn friction_velocity(&self, u: f64, d: f64, nu: f64) -> f64 {
        friction_velocity(u, d, nu)
    }

    fn y_plus(&self, u_plus: f64) -> f64 {
        if u_plus.is_nan() || u_plus <= 0.0 {
            return 0.0;
        }
        spalding_y_plus(u_plus)
    }
}

/// How the models treat the layer next to a wall (STAR-CCM+ "wall treatment", Fluent
/// "near-wall treatment").
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum WallTreatment {
    /// Works for any first-cell height: resolves the viscous sublayer when the mesh does
    /// (y+ ≈ 1) and blends into the wall law when it does not.
    #[default]
    AllYPlus,
    /// The mesh resolves the viscous sublayer (y+ ≲ 1); no wall law.
    LowYPlus,
    /// High-y+ wall functions: the first cell centre in the log layer (30 < y+ < 300).
    WallFunctions,
}

/// Distance from each cell centre to the nearest wall face of `walls` (patch indices), from a
/// Poisson equation (Tucker 2003), with the exact normal distance in the cells next to walls;
/// [`NO_WALL`] everywhere without walls.
///
/// In a stack of crushed cells the equation can come out below zero, where it says nothing of the
/// distance. Such a cell gets the length of the shortest way from cell to cell to one that has
/// a distance. It used to get 1e-300 m, and one cell with that left the whole Spalart–Allmaras
/// equation, whose destruction goes like 1/d², without a solution.
pub fn wall_distance(m: &FvMesh, walls: &[usize]) -> Vec<f64> {
    let n = m.n_cells();
    if walls.is_empty() {
        return vec![NO_WALL; n];
    }
    let mut phi = ScalarField::uniform(m, "wall distance", 0.0, Bc::ZeroGradient);
    for &k in walls {
        phi.bcs[k] = Bc::Fixed;
    }
    let ones = ops::uniform_gamma(m, 1.0);
    for _ in 0..4 {
        let g = grad::least_squares(m, &phi);
        phi.update_boundary(m, Some(&g));
        let mut a = ops::laplacian(m, &ones, &phi, Some(&g));
        ops::add_source(m, &mut a, |_| 1.0);
        solve::pcg(
            &a,
            m,
            &mut phi.cells,
            &Controls {
                tolerance: 1e-12,
                rel_tol: 1e-6,
                max_iter: 2000,
            },
        );
    }
    let g = grad::least_squares(m, &phi);
    let mut d: Vec<f64> = (0..n)
        .map(|c| {
            let gg = dot(g[c], g[c]);
            (gg + 2.0 * phi.cells[c].max(0.0)).sqrt() - gg.sqrt()
        })
        .map(|d| if d > 0.0 { d } else { NO_WALL })
        .collect();
    let none: Vec<usize> = (0..n).filter(|&c| d[c] == NO_WALL).collect();
    let sf = m.mesh.face_areas();
    let own = m.mesh.owner();
    for &k in walls {
        for f in m.mesh.patches()[k].faces() {
            let dn = dot(m.delta[f], sf[f]) / norm(sf[f]);
            let c = own[f];
            d[c] = d[c].min(dn.abs());
        }
    }
    by_the_shortest_way(m, &none, &mut d);
    d
}

/// Give each cell of `none` the length of the shortest way from cell to cell to one with a
/// distance in `d`, or leave it its own if that is shorter.
fn by_the_shortest_way(m: &FvMesh, none: &[usize], d: &mut [f64]) {
    let (own, nei, x) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.cell_centres());
    let mut shorter = !none.is_empty();
    while shorter {
        shorter = false;
        for &c in none {
            let inner = m.mesh.cell_faces(c).iter().filter(|&&f| f < m.n_internal());
            let way = inner.map(|&f| own[f] + nei[f] - c).map(|o| d[o] + norm(sub(x[o], x[c]))).fold(d[c], f64::min);
            shorter |= way < d[c];
            d[c] = way;
        }
    }
}

/// The wall distance where there is no wall, m: so far off that no wall is felt, with a square that
/// 32-bit numbers hold.
pub const NO_WALL: f64 = 1e15;

/// One wall face with its owner cell.
#[derive(Clone, Copy, Debug)]
pub struct WallFace {
    pub face: usize,
    pub cell: usize,
    /// Wall-normal distance of the cell centre, m.
    pub d: f64,
    /// Unit normal, out of the fluid.
    pub n: V3,
    /// Tangential part of the face-centre-to-cell-centre vector, to move the cell value onto
    /// the wall normal through the face centre (skewed cells).
    pub t: V3,
}

impl WallFace {
    /// Whether the wall law on this face says what the turbulence of its cell is, with `y` the wall
    /// distance of every cell: not where another wall is less than half as far away. (`y` is an
    /// approximation, and in a corner it can be two thirds of the distance to the nearest wall.)
    ///
    /// Such a cell belongs to the wall layers on the other wall, which end on this one. The layers on
    /// a block that stands on the ground are cells some mm thick and 0.2 m high, with the block beside
    /// them and a strip of the ground under them. The ground's law gives the ω of a place 0.1 m from a
    /// wall, and held at that, 2 mm from the block, they had a hundredth of the ω of the cells above
    /// them. Their eddy viscosity was as many times too high, the turbulence of a run's first
    /// iterations did not die out in them, and a block on rough ground had 1700 m²/s² of it at its foot
    /// in a wind of 8 m/s, and a third more drag than without wall layers. The models solve such a cell
    /// like the rest of its layer. This wall still has its shear stress on it.
    pub fn governs(&self, y: &[f64]) -> bool {
        y[self.cell] >= 0.5 * self.d
    }
}

/// The wall faces and what the wall law says on each of them.
#[derive(Clone, Debug)]
pub struct WallState {
    pub treatment: WallTreatment,
    /// The law of the wall that gives u_τ with `AllYPlus` and `WallFunctions` ([`Spalding`]
    /// unless the model supplies its own).
    pub law: Arc<dyn WallLaw>,
    /// Wall patches.
    pub patches: Vec<usize>,
    pub faces: Vec<WallFace>,
    /// Speed of the fluid along the wall at the cell centre, relative to the wall, m/s.
    pub u_t: Vec<f64>,
    /// Friction velocity √(τ_w/ρ), m/s.
    pub u_tau: Vec<f64>,
    /// y+ of the cell centre, d u_τ / ν.
    pub y_plus: Vec<f64>,
    /// Viscosity of the momentum flux through the face, m²/s: ν with a resolved sublayer
    /// ([`WallTreatment::LowYPlus`]), u_τ² d / u_t from the wall law otherwise (ν y+/u+).
    pub nu_w: Vec<f64>,
    /// The molecular kinematic viscosity at the face, m²/s: the reference value, or the wall's
    /// own where it varies ([`super::LocalNu`]).
    pub nu_mol: Vec<f64>,
    /// Boundary face index → position in `faces` (usize::MAX for other faces).
    index: Vec<usize>,
    /// The rough wall patches with their roughness ([`super::rough`]).
    pub rough_patches: Vec<(usize, fluidcraft_case::roughness::WallRoughness)>,
    /// Roughness of each wall face; empty while every wall is smooth.
    pub roughness: Vec<Option<fluidcraft_case::roughness::WallRoughness>>,
    /// Virtual origin y₀ of each wall face, m: a rough wall's law is the smooth law of a wall
    /// y₀ lower. Empty while every wall is smooth.
    pub y0: Vec<f64>,
    /// u+ of the smooth law at the virtual origin, U(y₀+) of each face: the roughness function
    /// ΔB the rough wall takes off the log layer. Empty while every wall is smooth.
    pub du0: Vec<f64>,
    /// Each cell's nearest wall face (u32::MAX: none), with rough walls; empty otherwise.
    pub nearest: Vec<u32>,
    /// The virtual origin of each cell's nearest wall face, m; empty while every wall is
    /// smooth.
    pub cell_y0: Vec<f64>,
}

/// What [`WallState::update`] sets on the wall faces and their cells, for a time step redone
/// from where it started ([`WallState::values`], [`WallState::set_values`]).
#[derive(Clone, Debug)]
pub struct WallValues {
    u_t: Vec<f64>,
    u_tau: Vec<f64>,
    y_plus: Vec<f64>,
    nu_w: Vec<f64>,
    y0: Vec<f64>,
    du0: Vec<f64>,
    cell_y0: Vec<f64>,
}

impl WallState {
    /// What [`WallState::update`] has set.
    pub fn values(&self) -> WallValues {
        WallValues {
            u_t: self.u_t.clone(),
            u_tau: self.u_tau.clone(),
            y_plus: self.y_plus.clone(),
            nu_w: self.nu_w.clone(),
            y0: self.y0.clone(),
            du0: self.du0.clone(),
            cell_y0: self.cell_y0.clone(),
        }
    }

    /// Put back what [`WallState::values`] returned.
    pub fn set_values(&mut self, v: &WallValues) {
        self.u_t.clone_from(&v.u_t);
        self.u_tau.clone_from(&v.u_tau);
        self.y_plus.clone_from(&v.y_plus);
        self.nu_w.clone_from(&v.nu_w);
        self.y0.clone_from(&v.y0);
        self.du0.clone_from(&v.du0);
        self.cell_y0.clone_from(&v.cell_y0);
    }

    /// Write what [`WallState::update`] has set, for a restart file: worked out again from the velocity it can come out
    /// different where the viscosity has moved on since (a gas's follows the temperature solved after the turbulence).
    pub fn save(&self, w: &mut Writer) {
        for (name, v) in [
            ("u_t", &self.u_t),
            ("u_tau", &self.u_tau),
            ("y_plus", &self.y_plus),
            ("nu_w", &self.nu_w),
            ("nu_mol", &self.nu_mol),
            ("y0", &self.y0),
            ("du0", &self.du0),
            ("cell_y0", &self.cell_y0),
        ] {
            w.f64s(&format!("wall.{name}"), v);
        }
    }

    /// Read what [`WallState::save`] wrote, over the state worked out from the velocity (a file without it, or for
    /// other walls, leaves that).
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        let own = [&mut self.u_t, &mut self.u_tau, &mut self.y_plus, &mut self.nu_w, &mut self.nu_mol, &mut self.y0, &mut self.du0, &mut self.cell_y0];
        for (v, name) in own.into_iter().zip(["u_t", "u_tau", "y_plus", "nu_w", "nu_mol", "y0", "du0", "cell_y0"]) {
            let name = format!("wall.{name}");
            if r.has(&name) {
                let saved = r.f64s(&name)?;
                if saved.len() == v.len() {
                    *v = saved;
                }
            }
        }
        Ok(())
    }

    pub fn new(m: &FvMesh, patches: Vec<usize>, treatment: WallTreatment, nu: f64) -> WallState {
        let ni = m.n_internal();
        let sf = m.mesh.face_areas();
        let own = m.mesh.owner();
        let mut faces = Vec::new();
        let mut index = vec![usize::MAX; m.mesh.n_faces() - ni];
        for &p in &patches {
            for f in m.mesh.patches()[p].faces() {
                let area = norm(sf[f]);
                let n = [sf[f][0] / area, sf[f][1] / area, sf[f][2] / area];
                let dn = dot(m.delta[f], n);
                let t = [0, 1, 2].map(|i| m.delta[f][i] - dn * n[i]);
                index[f - ni] = faces.len();
                faces.push(WallFace {
                    face: f,
                    cell: own[f],
                    d: dn.abs().max(1e-300),
                    n,
                    t,
                });
            }
        }
        let nf = faces.len();
        WallState {
            treatment,
            law: Arc::new(Spalding),
            patches,
            faces,
            u_t: vec![0.0; nf],
            u_tau: vec![0.0; nf],
            y_plus: vec![0.0; nf],
            nu_w: vec![nu; nf],
            nu_mol: vec![nu; nf],
            index,
            rough_patches: Vec::new(),
            roughness: Vec::new(),
            y0: Vec::new(),
            du0: Vec::new(),
            nearest: Vec::new(),
            cell_y0: Vec::new(),
        }
    }

    /// Viscosity of the momentum flux through boundary face `b` (face index minus the number
    /// of internal faces); `nu` for faces that are not walls of this state.
    pub fn nu_wall(&self, b: usize, nu: f64) -> f64 {
        match self.index.get(b) {
            Some(&i) if i != usize::MAX => self.nu_w[i],
            _ => nu,
        }
    }

    /// The molecular viscosity at wall face number `i` of [`WallState::faces`] as of the last
    /// update; `nu` before any.
    #[inline]
    pub fn nu_mol_at(&self, i: usize, nu: f64) -> f64 {
        self.nu_mol.get(i).copied().unwrap_or(nu)
    }

    /// Position of boundary face `b` in [`WallState::faces`].
    pub fn position(&self, b: usize) -> Option<usize> {
        self.index.get(b).copied().filter(|&i| i != usize::MAX)
    }

    /// Friction velocity and y+ on every wall face from the current velocity, by the wall law
    /// [`WallState::law`] (by the sublayer's u+ = y+ with `LowYPlus`).
    ///
    /// `nu_b`: the molecular viscosity on every boundary face when it varies (a heated wall's
    /// μ(T_w)/ρ), else the scalar `nu` is every wall's.
    pub fn update(&mut self, m: &FvMesh, u: &[ScalarField; 3], grad_u: &[Vec<V3>], nu: f64, nu_b: Option<&[f64]>) {
        let ni = m.n_internal();
        for (i, w) in self.faces.iter().enumerate() {
            let nu = nu_b.map_or(nu, |b| b[w.face - ni]);
            self.nu_mol[i] = nu;
            let du: V3 = [0, 1, 2].map(|k| u[k].cells[w.cell] + dot(grad_u[k][w.cell], w.t) - u[k].boundary[w.face - ni]);
            let dn = dot(du, w.n);
            let ut = norm([0, 1, 2].map(|k| du[k] - dn * w.n[k]));
            // a rough face always takes its rough wall law, whatever the treatment
            let rough = self.roughness.get(i).copied().flatten();
            let u_tau = match (rough, self.treatment) {
                (Some(r), _) => {
                    let s = super::rough::friction_velocity(&*self.law, &r, ut, w.d, nu);
                    self.y0[i] = s.y0;
                    self.du0[i] = s.du0;
                    s.u_tau
                }
                (None, WallTreatment::LowYPlus) => (nu * ut / w.d).sqrt(),
                (None, WallTreatment::AllYPlus | WallTreatment::WallFunctions) => self.law.friction_velocity(ut, w.d, nu),
            };
            self.u_t[i] = ut;
            self.u_tau[i] = u_tau;
            self.y_plus[i] = w.d * u_tau / nu;
            // With the wall law the wall flux carries τ_w = u_τ²: ν_w = u_τ² d / u_t, which is
            // ν in the sublayer (u+ = y+) and grows through the buffer and log layers.
            self.nu_w[i] = match self.treatment {
                WallTreatment::LowYPlus if rough.is_none() => nu,
                _ if ut > 1e-300 => (u_tau * u_tau * w.d / ut).max(nu),
                _ => nu,
            };
        }
        if !self.nearest.is_empty() {
            for (c, &f) in self.nearest.iter().enumerate() {
                self.cell_y0[c] = self.y0.get(f as usize).copied().unwrap_or(0.0);
            }
        }
    }

    /// The largest, smallest and area-weighted mean y+ over the wall faces.
    pub fn y_plus_summary(&self, m: &FvMesh) -> Option<(f64, f64, f64)> {
        if self.faces.is_empty() {
            return None;
        }
        let sf = m.mesh.face_areas();
        let (mut lo, mut hi, mut sum, mut area) = (f64::INFINITY, 0.0f64, 0.0, 0.0);
        for (w, &yp) in self.faces.iter().zip(&self.y_plus) {
            let a = norm(sf[w.face]);
            lo = lo.min(yp);
            hi = hi.max(yp);
            sum += a * yp;
            area += a;
        }
        Some((lo, hi, sum / area.max(1e-300)))
    }
}

/// Spalding's law of the wall: y+ as a function of u+.
pub fn spalding_y_plus(u_plus: f64) -> f64 {
    let ku = KAPPA * u_plus;
    u_plus + (-KAPPA * B).exp() * (ku.exp() - 1.0 - ku - ku * ku / 2.0 - ku * ku * ku / 6.0)
}

/// d y+ / d u+ of Spalding's law.
pub fn spalding_slope(u_plus: f64) -> f64 {
    let ku = KAPPA * u_plus;
    1.0 + (-KAPPA * B).exp() * KAPPA * (ku.exp() - 1.0 - ku - ku * ku / 2.0)
}

/// Friction velocity (m/s) from the speed `u` along the wall at distance `d` from it, by
/// Spalding's law. u+ y+ = u d / ν is solved for u+ with Newton's method from a value above the
/// root; the function is convex and increasing, so the iteration falls monotonically onto it.
/// The start is the laminar value √(u d / ν) (always above the root, as y+ ≥ u+), or the
/// log-law estimate ln(u d / ν)/κ + B when that is lower and still above the root: far out in
/// the log layer each Newton step from the laminar value gains only about 1/κ in u+.
pub fn friction_velocity(u: f64, d: f64, nu: f64) -> f64 {
    let re = u * d / nu;
    if !re.is_finite() || re <= 0.0 {
        return 0.0;
    }
    let mut up = re.sqrt();
    let log = re.ln() / KAPPA + B;
    if log > 1.0 && log < up && log * spalding_y_plus(log) >= re {
        up = log;
    }
    for _ in 0..100 {
        let yp = spalding_y_plus(up);
        let g = up * yp - re;
        let dg = yp + up * spalding_slope(up);
        let step = g / dg;
        up -= step;
        if step.abs() <= 1e-12 * up {
            break;
        }
    }
    u / up
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spalding_spans_sublayer_and_log_layer() {
        // sublayer: u+ = y+
        let nu = 1e-6;
        let (u, d) = (0.01, 1e-5);
        let ut = friction_velocity(u, d, nu);
        let (up, yp) = (u / ut, d * ut / nu);
        assert!((up / yp - 1.0).abs() < 1e-3, "u+ {up} y+ {yp}");
        // log layer: u+ = ln(y+)/κ + B within 1 % at y+ ≈ 300
        let (u, d) = (5.0, 1e-3);
        let ut = friction_velocity(u, d, nu);
        let (up, yp) = (u / ut, d * ut / nu);
        assert!(yp > 100.0, "{yp}");
        assert!((up / (yp.ln() / KAPPA + B) - 1.0).abs() < 0.01, "u+ {up} y+ {yp}");
        // the solution satisfies the law
        assert!((spalding_y_plus(up) / yp - 1.0).abs() < 1e-9);
        assert_eq!(friction_velocity(0.0, d, nu), 0.0);
        // far out in the log layer (u d / ν up to 1e12, y+ up to about 2e10)
        for re in [1e3, 2e4, 1e6, 1e9, 1e12] {
            let ut = friction_velocity(re * nu / d, d, nu);
            let (up, yp) = (re * nu / d / ut, d * ut / nu);
            assert!(
                ut.is_finite() && (up * spalding_y_plus(up) / re - 1.0).abs() < 1e-9,
                "Re {re}: u+ {up}"
            );
            assert!((spalding_y_plus(up) / yp - 1.0).abs() < 1e-9, "Re {re}: y+ {yp}");
            // the law's u+(y+) gives the same u+
            assert!((Spalding.u_plus(yp) / up - 1.0).abs() < 1e-9, "Re {re}: u+ {up}");
            assert!((Spalding.friction_velocity(re * nu / d, d, nu) / ut - 1.0).abs() < 1e-15);
        }
        for yp in [1e-3, 0.5, 5.0, 11.0, 30.0, 1e3, 1e6, 1e10] {
            assert!(
                (spalding_y_plus(Spalding.u_plus(yp)) / yp - 1.0).abs() < 1e-11,
                "y+ {yp}"
            );
        }
    }

    /// A stack of crushed cells whose distance the equation did not give: only the cell on the wall has one.
    #[test]
    fn cells_without_a_distance_get_the_way_to_the_wall() {
        let mesh = fluidcraft_mesh::block::BlockMesh::new([3, 3, 12], [0.0; 3], [0.15, 0.15, 0.4]).grading([1.0, 1.0, 1e4]).build().unwrap();
        let m = FvMesh::new(mesh);
        let height: Vec<f64> = m.mesh.cell_centres().iter().map(|x| x[2]).collect();
        // the stack in the middle, without its lowest cell
        let none: Vec<usize> = (1..12).map(|k| 4 + 9 * k).collect();
        let mut d = height.clone();
        none.iter().for_each(|&c| d[c] = NO_WALL);
        by_the_shortest_way(&m, &none, &mut d);
        for (c, (d, h)) in d.iter().zip(&height).enumerate() {
            assert!((d / h - 1.0).abs() < 1e-9, "cell {c}: {d} m, {h} m above the wall");
        }
        // and without any wall there is none to be near
        assert!(wall_distance(&m, &[]).iter().all(|d| *d == NO_WALL));
    }

    /// In a closed box whose cells grow from three sides to the others: a wall is only let go where another is nearer.
    #[test]
    fn the_nearest_wall_governs_its_cells() {
        for (n, growth) in [(3, 10.0), (8, 1.0), (8, 10.0), (12, 100.0)] {
            let m = FvMesh::new(fluidcraft_mesh::block::BlockMesh::new([n; 3], [0.0; 3], [1.0; 3]).grading([growth; 3]).build().unwrap());
            let walls: Vec<usize> = (0..m.mesh.patches().len()).collect();
            let y = wall_distance(&m, &walls);
            let nearest: Vec<f64> = m.mesh.cell_centres().iter().map(|x| x.iter().map(|x| x.min(1.0 - x)).fold(1.0, f64::min)).collect();
            let faces = WallState::new(&m, walls, WallTreatment::AllYPlus, 1.5e-5).faces;
            let let_go: Vec<f64> = faces.iter().filter(|w| !w.governs(&y)).map(|w| nearest[w.cell] / w.d).collect();
            assert!(let_go.iter().all(|q| *q < 0.8), "{n} cells a side: {let_go:.2?}");
            // where the cells are alike no layer ends on another wall
            assert_eq!(let_go.is_empty(), growth == 1.0, "{n} cells a side");
        }
    }

    /// Wall layers whose foot the mesh leaves outside the wall lean over the ground they end on.
    #[test]
    fn the_ground_under_a_leaning_wall_layer_sees_no_more_wind_than_there_is() {
        // ten layers from 1.5 mm, 40 mm together, on a wall in x = 0; at the ground the wall
        // stands 160 mm further out, and the lowest cells (400 mm high) slope up to it
        let foot = |z: f64| 0.16 * (1.0 - z / 0.4).max(0.0);
        let mut mesh = fluidcraft_mesh::block::BlockMesh::new([10, 2, 3], [0.0; 3], [0.04, 0.8, 1.2]).grading([5.2, 1.0, 1.0]).build().unwrap();
        let points = mesh.points().iter().map(|p| [p[0] + foot(p[2]), p[1], p[2]]).collect();
        mesh.set_points(points);
        let m = FvMesh::new(mesh);
        // the wind along the wall, 8 m/s outside the layers and none on the wall and the ground
        let wind = |x: V3| 8.0 * ((x[0] - foot(x[2])) / 0.04).clamp(0.0, 1.0).powf(1.0 / 7.0);
        let mut u = ["Ux", "Uy", "Uz"].map(|n| ScalarField::uniform(&m, n, 0.0, Bc::Fixed));
        u[1].fix_all(&m, |x| if x[2] < 1e-9 { 0.0 } else { wind(x) });
        u[1].cells = m.mesh.cell_centres().iter().map(|&x| wind(x)).collect();
        let grad = [0, 1, 2].map(|k| grad::least_squares(&m, &u[k]));
        let ground = m.mesh.patches().iter().position(|p| p.name == "zmin").unwrap();
        let mut wall = WallState::new(&m, vec![ground], WallTreatment::AllYPlus, 1.5e-5);
        wall.update(&m, &u, &grad, 1.5e-5, None);
        // the gradient across the layers times the 80 mm from a cell's centre to the middle of its
        // face on the ground would be hundreds of m/s
        let w = wall.faces[0];
        let aside = m.mesh.face_centres()[w.face][0] - m.mesh.cell_centres()[w.cell][0];
        assert!((u[1].cells[w.cell] + grad[1][w.cell][0] * aside).abs() > 200.0, "{aside} {:?}", grad[1][w.cell]);
        for (w, &seen) in wall.faces.iter().zip(&wall.u_t) {
            let there = u[1].cells[w.cell];
            assert!((seen / there - 1.0).abs() < 0.05, "{seen} m/s at a face whose cell has {there} m/s");
        }
    }
}
