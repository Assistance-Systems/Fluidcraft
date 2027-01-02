// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat conduction in a solid on its own mesh:
//!
//! ```text
//! ρ c_p ∂T/∂t = ∇·(K ∇T) + q'''
//! ```
//!
//! with density ρ, specific heat c_p, a conductivity K that is the same in every direction or
//! different along x, y and z (orthotropic: K = diag(k_x, k_y, k_z)), and a heat source q'''
//! (W/m³). It is discretised with the fluid's finite-volume operators: [`ops::laplacian`] for
//! the conduction (implicit along the line between cell centres, with the explicit
//! non-orthogonal correction) and [`ops::ddt`] for the heat stored (Euler or BDF2). Units are
//! SI throughout: each row of the matrix is a heat balance of one cell in W.
//!
//! For an orthotropic solid each face uses the conductivity along its normal,
//! k_f = n·K n, and the rest of K S, (K S − k_f S)·∇T, is added explicitly from the face
//! gradient (zero on faces normal to x, y or z).
//!
//! Boundaries (each heat balance with the half cell between the centre and the face, so a
//! linear temperature profile is exact):
//!
//! * a given temperature: the face value, as in the fluid;
//! * a given heat flux into the solid q: q A added to the cell;
//! * convection to surroundings at T∞ with coefficient h: the series conductance
//!   U = 1/(1/h + d_n/k_n) of the film and the half cell, heat out U A (T_P − T∞), implicit in T_P;
//! * adiabatic: nothing;
//! * the fluid–solid interface: the same form as convection, with the conductance and the
//!   temperature the coupling ([`super::Cht`]) sets each outer iteration from the fluid's
//!   wall cells;
//! * another solid that touches it: the same again, with the other solid's wall cells
//!   ([`super::contact`]); and what touches nothing there has the solid's condition for the outside.
//!
//! The matrix stays symmetric, so the conjugate-gradient solver applies.
#![allow(clippy::needless_range_loop)]

use crate::field::{Bc, ScalarField};
use crate::matrix::LduMatrix;
use crate::ops::{self, TimeScheme};
use crate::solve::{self, Controls};
use crate::{grad, FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{dot, norm, scale, sub};

/// What one patch of a solid does with heat.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SolidBc {
    /// Given temperature, K.
    Temperature(f64),
    /// Given heat flux into the solid, W/m².
    HeatFlux(f64),
    /// Convection to `ambient` (K) with coefficient `h` (W/(m²·K)).
    Convection { h: f64, ambient: f64 },
    /// No heat through it (and the default of patches without a condition).
    Adiabatic,
    /// Exchanges heat with the fluid and with the solids that touch it: the coupling sets each
    /// face's conductance and temperature ([`SolidRegion::set_coupling`]).
    Interface,
}

/// A solid region with its temperature field.
pub struct SolidRegion {
    pub name: String,
    pub m: FvMesh,
    /// Temperature, K.
    pub t: ScalarField,
    /// ρ c_p, J/(m³·K).
    pub rho_cp: f64,
    /// Conductivity along x, y and z, W/(m·K).
    pub k: [f64; 3],
    /// Heat source, W/m³.
    pub source: f64,
    /// The condition of each patch.
    pub bcs: Vec<SolidBc>,
    /// The condition of what touches neither the fluid nor another solid on the patches that
    /// exchange heat (an interface counts as adiabatic).
    pub outside: SolidBc,
    /// Interface conductance (W/K) and conductance × temperature (W) of each boundary face
    /// (index face − n_internal), set by the coupling; zero elsewhere.
    coupled: Vec<(f64, f64)>,
    /// The same for the solids that touch each face ([`super::contact`]), which are solved for
    /// together with this one.
    contact: Vec<(f64, f64)>,
    /// The part of `coupled` that belongs to the outside, and the area of each face it is for, m².
    exposed: Vec<(f64, f64)>,
    bare: Vec<f64>,
    /// Time step and scheme of a transient run.
    pub time: Option<(f64, TimeScheme)>,
    /// Initial residual of the last solve.
    pub residual: f64,
    /// When the linear solves stop (to round-off by default; a steady coupled run may stop
    /// each outer iteration's solve earlier).
    pub controls: Controls,
}

impl SolidRegion {
    /// A solid on mesh `m` at uniform temperature `initial` (K), with the conditions `bcs` by
    /// patch name (patches not named are adiabatic; `Empty` patches of a 2D mesh carry nothing).
    pub fn new(
        name: &str,
        m: FvMesh,
        rho_cp: f64,
        k: [f64; 3],
        source: f64,
        initial: f64,
        bcs: &[(String, SolidBc)],
    ) -> Result<SolidRegion, String> {
        if !(rho_cp.is_finite() && rho_cp > 0.0) || !k.iter().all(|x| x.is_finite() && *x > 0.0) {
            return Err(format!(
                "solid {name}: ρ c_p and the conductivity must be above zero"
            ));
        }
        for (p, _) in bcs {
            if m.mesh.patch(p).is_none() {
                return Err(format!("solid {name}: its mesh has no surface {p}"));
            }
        }
        let mut t = ScalarField::uniform(&m, "T", initial, Bc::ZeroGradient);
        let ni = m.n_internal();
        let mut list = vec![SolidBc::Adiabatic; m.mesh.patches().len()];
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if patch.kind == PatchKind::Empty {
                continue;
            }
            if let Some((_, bc)) = bcs.iter().find(|(n, _)| *n == patch.name) {
                list[k] = *bc;
                if let SolidBc::Temperature(v) = bc {
                    t.bcs[k] = Bc::Fixed;
                    for f in patch.faces() {
                        t.boundary[f - ni] = *v;
                    }
                }
            }
        }
        let nb = m.mesh.n_faces() - ni;
        Ok(SolidRegion {
            name: name.into(),
            outside: SolidBc::Adiabatic,
            coupled: vec![(0.0, 0.0); nb],
            contact: vec![(0.0, 0.0); nb],
            exposed: vec![(0.0, 0.0); nb],
            bare: vec![0.0; nb],
            m,
            t,
            rho_cp,
            k,
            source,
            bcs: list,
            time: None,
            residual: 0.0,
            controls: Controls {
                tolerance: 1e-12,
                rel_tol: 0.0,
                max_iter: 2000,
            },
        })
    }

    /// Let the patches `names` exchange heat with whatever touches them.
    pub fn open(&mut self, names: &[String]) {
        for (k, p) in self.m.mesh.patches().iter().enumerate() {
            if names.contains(&p.name) {
                self.bcs[k] = SolidBc::Interface;
            }
        }
    }

    /// Indices of the patches that exchange heat with the fluid and the solids that touch them.
    pub fn interface_patches(&self) -> Vec<usize> {
        (0..self.bcs.len())
            .filter(|&k| self.bcs[k] == SolidBc::Interface)
            .collect()
    }

    /// Unit normal, normal distance from the cell centre and the tangential part of the
    /// centre-to-face vector of boundary face `f`.
    fn wall_geometry(&self, f: usize) -> (V3, f64, V3) {
        let s = self.m.mesh.face_areas()[f];
        let n = scale(s, 1.0 / norm(s));
        let d = self.m.delta[f];
        let dn = dot(d, n).max(1e-300);
        (n, dn, sub(d, scale(n, dn)))
    }

    /// Conductivity along unit normal `n`, W/(m·K).
    pub fn k_along(&self, n: V3) -> f64 {
        n[0] * n[0] * self.k[0] + n[1] * n[1] * self.k[1] + n[2] * n[2] * self.k[2]
    }

    /// Conductance of the half cell under boundary face `f`, k_n / d_n, W/(m²·K).
    pub fn wall_conductance(&self, f: usize) -> f64 {
        let (n, dn, _) = self.wall_geometry(f);
        self.k_along(n) / dn
    }

    /// The temperature of boundary face `f`'s cell extrapolated to the point under the face
    /// centre (T_P + ∇T·t, with t the tangential part of the centre-to-face vector), K.
    pub fn wall_cell_temperature(&self, f: usize, g: &[V3]) -> f64 {
        self.t.cells[self.m.mesh.owner()[f]] + self.shift(f, g)
    }

    /// The change of the temperature from the centre of boundary face `f`'s cell to the point
    /// under the face centre, K.
    pub(super) fn shift(&self, f: usize, g: &[V3]) -> f64 {
        let (_, _, tang) = self.wall_geometry(f);
        dot(g[self.m.mesh.owner()[f]], tang)
    }

    /// Set the interface conductance `c` (W/K) and conductance × temperature `ct` (W) of
    /// boundary face `f`: the heat out of the solid through it is c T_wall cell − ct. (What the
    /// face passes on to the outside comes on top.)
    pub fn set_coupling(&mut self, f: usize, c: f64, ct: f64) {
        let b = f - self.m.n_internal();
        let (e, et) = self.exposed[b];
        self.coupled[b] = (e + c, et + ct);
    }

    /// Clear the interface conductances.
    pub fn clear_coupling(&mut self) {
        self.coupled.copy_from_slice(&self.exposed);
    }

    /// Give the area `bare` (m²) of each of the boundary faces `faces` the condition of the
    /// outside ([`SolidRegion::outside`]): nothing else touches it.
    pub(super) fn expose(&mut self, faces: &[usize], bare: &[f64]) {
        let ni = self.m.n_internal();
        for (&f, &area) in faces.iter().zip(bare) {
            let wall = self.wall_conductance(f);
            self.bare[f - ni] = area;
            self.exposed[f - ni] = match self.outside {
                SolidBc::Temperature(v) => (wall * area, wall * area * v),
                SolidBc::Convection { h, ambient } => {
                    let u = convection_conductance(h, wall) * area;
                    (u, u * ambient)
                }
                SolidBc::HeatFlux(q) => (0.0, q * area),
                SolidBc::Adiabatic | SolidBc::Interface => (0.0, 0.0),
            };
        }
        self.clear_coupling();
    }

    /// The area that touches neither the fluid nor another solid, m².
    pub fn bare_area(&self) -> f64 {
        self.bare.iter().sum()
    }

    /// Forget what the solids that touch this one pass it.
    pub(super) fn clear_contact(&mut self) {
        self.contact.iter_mut().for_each(|x| *x = (0.0, 0.0));
    }

    /// Add the conductance `c` (W/K) to another solid through boundary face `f`, and that times
    /// the other's temperature, `ct` (W).
    pub(super) fn add_contact(&mut self, f: usize, c: f64, ct: f64) {
        let e = &mut self.contact[f - self.m.n_internal()];
        e.0 += c;
        e.1 += ct;
    }

    /// Switch to time stepping with step `dt`; BDF2 assumes a constant step, so a new one drops
    /// the older level.
    pub fn set_time_step(&mut self, dt: f64, scheme: TimeScheme) {
        if self.time.is_some_and(|(d, _)| d != dt) {
            self.t.old_old = None;
        }
        self.time = Some((dt, scheme));
    }

    /// Start a time step: the current temperatures become the old level.
    pub fn begin_step(&mut self) {
        self.t.store_old();
    }

    /// Face conductivities: along the normal of each face.
    fn face_k(&self) -> Vec<f64> {
        if self.k[0] == self.k[1] && self.k[1] == self.k[2] {
            return ops::uniform_gamma(&self.m, self.k[0]);
        }
        self.m
            .mesh
            .face_areas()
            .iter()
            .map(|&s| self.k_along(scale(s, 1.0 / norm(s))))
            .collect()
    }

    /// Heat out of the solid through boundary face `f`, W (positive leaving the solid), for
    /// the current temperatures and gradient `g`.
    fn heat_out(&self, f: usize, g: &[V3]) -> f64 {
        let ni = self.m.n_internal();
        let k = self.m.face_patch[f - ni];
        let a = norm(self.m.mesh.face_areas()[f]);
        let tp = self.wall_cell_temperature(f, g);
        match self.bcs[k] {
            SolidBc::Temperature(v) => self.wall_conductance(f) * a * (tp - v),
            SolidBc::HeatFlux(q) => -q * a,
            SolidBc::Convection { h, ambient } => {
                convection_conductance(h, self.wall_conductance(f)) * a * (tp - ambient)
            }
            SolidBc::Adiabatic => 0.0,
            SolidBc::Interface => {
                let ((c, ct), (cc, cct)) = (self.coupled[f - ni], self.contact[f - ni]);
                (c + cc) * tp - (ct + cct)
            }
        }
    }

    /// Bring the boundary temperatures of non-fixed patches up to date: the wall cell's
    /// temperature less the heat out over the half cell's conductance.
    pub(super) fn update_boundary(&mut self, g: &[V3]) {
        let ni = self.m.n_internal();
        let mut v: Vec<(usize, f64)> = vec![];
        for (k, patch) in self.m.mesh.patches().iter().enumerate() {
            if patch.kind == PatchKind::Empty || matches!(self.bcs[k], SolidBc::Temperature(_)) {
                continue;
            }
            for f in patch.faces() {
                let a = norm(self.m.mesh.face_areas()[f]);
                let tb = self.wall_cell_temperature(f, g)
                    - self.heat_out(f, g) / (a * self.wall_conductance(f));
                v.push((f - ni, tb));
            }
        }
        for (b, tb) in v {
            self.t.boundary[b] = tb;
        }
    }

    /// The heat balance of every cell as a matrix, with the explicit parts from gradient `g`; the
    /// solids that touch this one are left out.
    pub(super) fn assemble(&self, g: &[V3]) -> LduMatrix {
        self.assemble_with(g, &self.coupled)
    }

    /// [`SolidRegion::assemble`] with the fluid left out too: the shared faces have the condition of the outside alone.
    pub(super) fn assemble_apart(&self, g: &[V3]) -> LduMatrix {
        self.assemble_with(g, &self.exposed)
    }

    /// [`SolidRegion::assemble`] with what each boundary face passes where it is shared, as [`SolidRegion::set_coupling`] is
    /// given it.
    fn assemble_with(&self, g: &[V3], shared: &[(f64, f64)]) -> LduMatrix {
        let m = &self.m;
        let gamma = self.face_k();
        let mut a = ops::laplacian(m, &gamma, &self.t, Some(g));
        let vol = m.mesh.cell_volumes();
        for c in 0..m.n_cells() {
            a.source[c] += self.source * vol[c];
        }
        // the rest of an orthotropic conductivity, K S − k_f S, from the face gradient
        if !(self.k[0] == self.k[1] && self.k[1] == self.k[2]) {
            let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
            let ni = m.n_internal();
            for (f, &s) in m.mesh.face_areas().iter().enumerate() {
                let ks = [self.k[0] * s[0], self.k[1] * s[1], self.k[2] * s[2]];
                let rest = sub(ks, scale(s, gamma[f]));
                let p = own[f];
                if f < ni {
                    let n = nb[f];
                    let w = m.weight[f];
                    let gf = [0, 1, 2].map(|i| w * g[p][i] + (1.0 - w) * g[n][i]);
                    let q = dot(rest, gf);
                    a.source[p] += q;
                    a.source[n] -= q;
                } else if self.t.bc_of(m, f) != &Bc::Empty {
                    a.source[p] += dot(rest, g[p]);
                }
            }
        }
        // the boundary conditions that are not a fixed temperature
        let ni = m.n_internal();
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if patch.kind == PatchKind::Empty {
                continue;
            }
            for f in patch.faces() {
                let c = m.mesh.owner()[f];
                let area = norm(m.mesh.face_areas()[f]);
                let (_, _, tang) = self.wall_geometry(f);
                let shift = dot(g[c], tang);
                match self.bcs[k] {
                    SolidBc::HeatFlux(q) => a.source[c] += q * area,
                    SolidBc::Convection { h, ambient } => {
                        let u = convection_conductance(h, self.wall_conductance(f)) * area;
                        a.diag[c] += u;
                        a.source[c] += u * (ambient - shift);
                    }
                    SolidBc::Interface => {
                        let (cf, ct) = shared[f - ni];
                        a.diag[c] += cf;
                        a.source[c] += ct - cf * shift;
                    }
                    SolidBc::Temperature(_) | SolidBc::Adiabatic => {}
                }
            }
        }
        if let Some((dt, scheme)) = self.time {
            if self.t.old.is_some() {
                a.add(&ops::ddt(m, &self.t, dt, scheme, self.rho_cp));
            }
        }
        a
    }

    /// Solve the heat balance with the current conditions; `correctors` repeats the solve with
    /// the explicit parts (non-orthogonal and orthotropic corrections, the wall extrapolation)
    /// brought up to date. Returns the initial residual of the first solve.
    pub fn solve(&mut self, correctors: usize) -> f64 {
        let ctl = self.controls;
        let mut first = None;
        for _ in 0..correctors.max(1) {
            let g = grad::least_squares(&self.m, &self.t);
            self.update_boundary(&g);
            let g = grad::least_squares(&self.m, &self.t);
            let a = self.assemble(&g);
            let mut x = self.t.cells.clone();
            let info = solve::pcg(&a, &self.m, &mut x, &ctl);
            first.get_or_insert(info.initial_residual);
            self.t.cells = x;
        }
        let g = grad::least_squares(&self.m, &self.t);
        self.update_boundary(&g);
        self.residual = first.unwrap_or(0.0);
        self.residual
    }

    /// Bring the surface up to date with temperatures of the cells that were found without
    /// [`SolidRegion::solve`]. Returns the residual they were found from.
    pub(super) fn settle(&mut self) -> f64 {
        let g = grad::least_squares(&self.m, &self.t);
        self.update_boundary(&g);
        self.residual
    }

    /// Cell temperature gradients, K/m.
    pub fn gradient(&self) -> Vec<V3> {
        grad::least_squares(&self.m, &self.t)
    }

    /// Heat out of the solid through each boundary face of the patches `patches` (all patches
    /// when empty), W, as (face, heat).
    pub fn boundary_heat(&self, patches: &[usize]) -> Vec<(usize, f64)> {
        let g = self.gradient();
        let mut v = vec![];
        for (k, patch) in self.m.mesh.patches().iter().enumerate() {
            if patch.kind == PatchKind::Empty || (!patches.is_empty() && !patches.contains(&k)) {
                continue;
            }
            for f in patch.faces() {
                v.push((f, self.heat_out(f, &g)));
            }
        }
        v
    }

    /// Heat made in the solid, W.
    pub fn heat_generated(&self) -> f64 {
        self.source * self.m.mesh.volume()
    }

    /// Heat the solid is given through surfaces with a heat flux, W.
    pub fn heat_given(&self) -> f64 {
        let areas = self.m.mesh.face_areas();
        let own: f64 = self.m.mesh.patches().iter().zip(&self.bcs).filter(|(p, _)| p.kind != PatchKind::Empty).map(|(p, bc)| match bc {
            SolidBc::HeatFlux(q) => q * p.faces().map(|f| norm(areas[f])).sum::<f64>(),
            _ => 0.0,
        }).sum();
        own + match self.outside {
            SolidBc::HeatFlux(q) => q * self.bare_area(),
            _ => 0.0,
        }
    }

    /// The highest temperature in its cells and on its surfaces, K.
    pub fn hottest(&self) -> f64 {
        let ni = self.m.n_internal();
        let walls = self.m.mesh.patches().iter().filter(|p| p.kind != PatchKind::Empty).flat_map(|p| p.faces()).map(|f| self.t.boundary[f - ni]);
        self.t.cells.iter().copied().chain(walls).fold(f64::NEG_INFINITY, f64::max)
    }

    /// Volume-averaged temperature, K.
    pub fn mean_temperature(&self) -> f64 {
        let vol = self.m.mesh.cell_volumes();
        self.t
            .cells
            .iter()
            .zip(vol)
            .map(|(t, v)| t * v)
            .sum::<f64>()
            / vol.iter().sum::<f64>()
    }
}

/// Conductance (W/(m²·K)) of a film `h` in series with a half cell of conductance `wall`.
pub fn convection_conductance(h: f64, wall: f64) -> f64 {
    if h <= 0.0 {
        return 0.0;
    }
    1.0 / (1.0 / h + 1.0 / wall)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    fn slab(n: [usize; 3], max: V3) -> FvMesh {
        FvMesh::new(BlockMesh::new(n, [0.0; 3], max).build().unwrap())
    }

    #[test]
    fn a_wall_with_a_temperature_and_convection_is_exact() {
        // 1D wall 0.2 m thick, k = 2 W/(m·K), 400 K on one side and convection h = 25 to
        // 290 K on the other: q = ΔT / (L/k + 1/h)
        let mut s = SolidRegion::new(
            "wall",
            slab([8, 1, 1], [0.2, 1.0, 1.0]),
            2e6,
            [2.0; 3],
            0.0,
            300.0,
            &[
                ("xmin".into(), SolidBc::Temperature(400.0)),
                (
                    "xmax".into(),
                    SolidBc::Convection {
                        h: 25.0,
                        ambient: 290.0,
                    },
                ),
            ],
        )
        .unwrap();
        s.solve(3);
        let q = (400.0 - 290.0) / (0.2 / 2.0 + 1.0 / 25.0);
        let out: f64 = s.boundary_heat(&[1]).iter().map(|x| x.1).sum();
        assert!((out - q).abs() < 1e-8 * q, "{out} against {q}");
        let t_surface = 290.0 + q / 25.0;
        let ni = s.m.n_internal();
        let f = s.m.mesh.patch("xmax").unwrap().start;
        assert!(
            (s.t.boundary[f - ni] - t_surface).abs() < 1e-8,
            "{}",
            s.t.boundary[f - ni]
        );
    }

    #[test]
    fn a_heat_source_leaves_through_the_walls() {
        // uniform generation in a slab cooled at both faces at 300 K: T_max = 300 + q L²/(8k)
        let (q, l, k) = (1e5, 0.1, 5.0);
        let mut s = SolidRegion::new(
            "slab",
            slab([40, 1, 1], [l, 0.1, 0.1]),
            3e6,
            [k; 3],
            q,
            300.0,
            &[
                ("xmin".into(), SolidBc::Temperature(300.0)),
                ("xmax".into(), SolidBc::Temperature(300.0)),
            ],
        )
        .unwrap();
        s.solve(2);
        let tmax = s.t.cells.iter().copied().fold(0.0, f64::max);
        let exact = 300.0 + q * l * l / (8.0 * k);
        // the cell centres sit half a cell off the middle: within (Δx/L)² of the peak rise
        assert!(
            (tmax - exact).abs() < 2e-3 * (exact - 300.0),
            "{tmax} against {exact}"
        );
        let out: f64 = s.boundary_heat(&[]).iter().map(|x| x.1).sum();
        assert!((out / s.heat_generated() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn a_small_solid_cools_exponentially() {
        // a 1 cm copper cube in air: h = 10 W/(m²·K), Bi = h (V/A) / k ≈ 4e-5, so the lumped
        // model is exact enough: T − T∞ = (T₀ − T∞) exp(−t/τ), τ = ρ c_p V / (h A)
        let (rho, cp, k, h, l) = (8933.0, 385.0, 401.0, 10.0, 0.01);
        let walls: Vec<(String, SolidBc)> = fluidcraft_mesh::block::SIDE_NAMES
            .iter()
            .map(|n| (n.to_string(), SolidBc::Convection { h, ambient: 300.0 }))
            .collect();
        let mut s = SolidRegion::new(
            "cube",
            slab([4, 4, 4], [l; 3]),
            rho * cp,
            [k; 3],
            0.0,
            400.0,
            &walls,
        )
        .unwrap();
        let tau = rho * cp * l / (6.0 * h);
        let dt = tau / 100.0;
        s.set_time_step(dt, TimeScheme::Bdf2);
        let mut t = 0.0;
        for _ in 0..100 {
            s.begin_step();
            s.solve(1);
            t += dt;
        }
        let exact = 300.0 + 100.0 * (-t / tau).exp();
        let got = s.mean_temperature();
        // the film in series with the half cell lowers the rate by Bi-sized amounts only
        assert!((got - exact).abs() < 1e-3 * 100.0, "{got} against {exact}");
        // the decay rate itself: ln of the excess over one step
        s.begin_step();
        s.solve(1);
        let rate = ((got - 300.0) / (s.mean_temperature() - 300.0)).ln() / dt;
        assert!(
            (rate * tau - 1.0).abs() < 2e-3,
            "rate {rate} against {}",
            1.0 / tau
        );
    }

    #[test]
    fn an_orthotropic_solid_conducts_along_its_axes() {
        // k_x = 10, k_y = 1: the same temperature difference drives ten times the heat along x
        let make = |hot: &str, cold: &str| {
            let mut s = SolidRegion::new(
                "laminate",
                slab([6, 6, 1], [0.1, 0.1, 0.01]),
                1e6,
                [10.0, 1.0, 1.0],
                0.0,
                300.0,
                &[
                    (hot.into(), SolidBc::Temperature(310.0)),
                    (cold.into(), SolidBc::Temperature(300.0)),
                ],
            )
            .unwrap();
            s.solve(2);
            let k =
                s.m.mesh
                    .patches()
                    .iter()
                    .position(|p| p.name == cold)
                    .unwrap();
            s.boundary_heat(&[k]).iter().map(|x| x.1).sum::<f64>()
        };
        let (qx, qy) = (make("xmin", "xmax"), make("ymin", "ymax"));
        assert!((qx / qy - 10.0).abs() < 1e-8, "{qx} {qy}");
        assert!((qx - 10.0 * 10.0 * 0.1 * 0.01 / 0.1).abs() < 1e-9 * qx);
    }
}
