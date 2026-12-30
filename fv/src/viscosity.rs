// SPDX-License-Identifier: AGPL-3.0-or-later
//! Non-Newtonian (generalized Newtonian) viscosity in the pressure-based solver: a laminar
//! viscosity that follows the shear rate cell by cell, with the law, bounds and
//! regularisation of [`fluidcraft_case::rheology`].
//!
//! Each outer iteration, before the momentum equation is assembled ([`LaminarViscosity::update`]):
//!
//! 1. the shear rate γ̇ = √(2 S:S) in every cell from the least-squares velocity gradients
//!    (S = ½(∇u + ∇uᵀ); Bird, Armstrong & Hassager 1987, ch. 4), and the law's viscosity
//!    there: the field the user sees, and the one whose gradient enters step 4;
//! 2. the viscosity of the momentum flux through every internal face from the law at that
//!    face's own shear rate: the cell gradients interpolated to the face, with their component
//!    along the line between the two centres replaced by the compact difference that the
//!    diffusion flux itself uses (the face gradient of Ferziger & Perić 2002, ch. 8). Then the
//!    flux carries the law's stress at the face's rate of strain. Interpolating the cell
//!    viscosities instead (as Syrakos, Georgiou & Alexandrou 2013 do) overestimates the face
//!    value wherever the viscosity is singular, at the centreline of a shear-thinning fluid
//!    and at the edge of a plug, by a third in the cells next to it;
//! 3. on no-slip walls the same from the wall shear rate |Δu_t| / d_n, the tangential velocity
//!    difference over the wall distance that the wall flux uses, so that the wall shear stress
//!    is the law's at the wall rather than at the first cell centre; other boundary faces take
//!    their cell's value;
//! 4. the part of the viscous stress that a varying viscosity adds, ∇·(ν (∇u)ᵀ) = (∇u)ᵀ·∇ν
//!    for divergence-free flow (zero for a constant viscosity), as an explicit source of the
//!    momentum equation. It is written in this non-conservative form so that it vanishes
//!    exactly where the viscosity is uniform, instead of leaving the discretisation error of
//!    ∇(∇·u).
//!
//! The viscosities are under-relaxed in their logarithm, so that a viscosity that changes by
//! orders of magnitude (a power law near a centreline, the plug of a yield-stress fluid)
//! settles as fast going down as going up. The momentum equation's diffusion takes the face
//! viscosity of [`LaminarViscosity::replace`]. With a turbulence model the laminar part of
//! ν + ν_t is replaced; the turbulence model itself and its wall treatment keep the material's
//! reference viscosity.
#![allow(clippy::needless_range_loop)]

use crate::matrix::LduMatrix;
use crate::simple::Simple;
use crate::turbulence::TurbBc;
use crate::{grad, Bc, FvMesh, ScalarField, V3};
use fluidcraft_case::rheology::NonNewtonian;
use fluidcraft_mesh::geom::{dot, norm};
use rayon::prelude::*;

/// The laminar viscosity of a non-Newtonian fluid, cell by cell and face by face.
#[derive(Clone, Debug)]
pub struct LaminarViscosity {
    /// The law with its bounds and regularisation, in kinematic form.
    law: Law,
    /// Kinematic viscosity in every cell, m²/s: the law at the cell's shear rate.
    pub nu: Vec<f64>,
    /// Kinematic viscosity of the momentum flux through every face, m²/s: internal faces and
    /// no-slip walls from their own shear rate, other boundary faces their cell's value.
    pub nu_face: Vec<f64>,
    /// Shear rate γ̇ in every cell, 1/s, as the latest update found it.
    pub shear_rate: Vec<f64>,
    /// (∇u)ᵀ·∇ν in every cell, one vector per velocity component, m/s²: the force per unit mass
    /// a varying viscosity adds.
    pub transpose: [Vec<f64>; 3],
    /// Boundary faces on no-slip walls.
    walls: Vec<bool>,
}

/// The law in the solver's terms: kinematic viscosity at a shear rate, within the bounds, and
/// the relaxation. Copied into the parallel loops.
#[derive(Clone, Copy, Debug)]
struct Law {
    model: NonNewtonian,
    rho: f64,
    /// The regularisation exponent (s), the bounds of μ (Pa·s) and the relaxation factor,
    /// worked out once.
    m: f64,
    lo: f64,
    hi: f64,
    alpha: f64,
}

impl Law {
    fn nu(&self, g: f64) -> f64 {
        self.model.viscosity_within(g, self.m, self.lo, self.hi) / self.rho
    }

    /// Move `old` towards `target` by the relaxation factor, in the logarithm.
    fn relax(&self, old: f64, target: f64) -> f64 {
        if self.alpha >= 1.0 || !(old > 0.0 && old.is_finite()) {
            target
        } else {
            (old.ln() + self.alpha * (target.ln() - old.ln())).exp()
        }
    }
}

/// γ̇ = √(2 S:S) of the velocity gradient `g` (g[i][j] = ∂u_i/∂x_j).
fn shear_rate(g: &[V3; 3]) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let sij = 0.5 * (g[i][j] + g[j][i]);
            s += 2.0 * sij * sij;
        }
    }
    s.sqrt()
}

impl LaminarViscosity {
    /// Start from the kinematic viscosity `nu0` (the material's reference value, within the
    /// bounds) in every cell and on every face. `walls` are the no-slip wall patches.
    pub fn new(mesh: &FvMesh, model: NonNewtonian, rho: f64, nu0: f64, walls: &[usize]) -> LaminarViscosity {
        let (lo, hi) = model.bounds();
        let n = mesh.n_cells();
        let ni = mesh.n_internal();
        let nf = mesh.mesh.n_faces();
        let start = (nu0 * rho).max(lo).min(hi) / rho;
        let mut wall = vec![false; nf - ni];
        for &k in walls {
            if let Some(p) = mesh.mesh.patches().get(k) {
                for f in p.faces() {
                    wall[f - ni] = true;
                }
            }
        }
        LaminarViscosity {
            law: Law { model, rho, m: model.regularisation(), lo, hi, alpha: model.relaxation() },
            nu: vec![start; n],
            nu_face: vec![start; nf],
            shear_rate: vec![0.0; n],
            transpose: [vec![0.0; n], vec![0.0; n], vec![0.0; n]],
            walls: wall,
        }
    }

    /// The law with its bounds, regularisation and relaxation.
    pub fn model(&self) -> &NonNewtonian {
        &self.law.model
    }

    /// Density, kg/m³: the law gives μ, the solver works with ν = μ/ρ.
    pub fn rho(&self) -> f64 {
        self.law.rho
    }

    /// The law's kinematic viscosity at shear rate `g`, m²/s.
    pub fn law_nu(&self, g: f64) -> f64 {
        self.law.nu(g)
    }

    /// The bounds of the kinematic viscosity, m²/s.
    pub fn bounds_nu(&self) -> (f64, f64) {
        (self.law.lo / self.law.rho, self.law.hi / self.law.rho)
    }

    /// The boundary faces on no-slip walls (index: face minus the number of internal faces), where
    /// the face viscosity follows the wall shear rate.
    pub fn wall_faces(&self) -> &[bool] {
        &self.walls
    }

    /// The numbers the law is evaluated with, for the GPU solver that evaluates it on the device: the
    /// regularisation exponent m, the bounds of the viscosity (Pa·s), the density and the relaxation.
    pub fn law_constants(&self) -> (f64, f64, f64, f64, f64) {
        (self.law.m, self.law.lo, self.law.hi, self.law.rho, self.law.alpha)
    }

    /// The viscosity follows the velocity `u` (boundary values up to date as far as they go):
    /// shear rate and relaxed viscosity in the cells and on the faces, and the (∇u)ᵀ·∇ν source.
    /// `wall_spin`: the angular velocity of each boundary face's wall that turns as a rigid body
    /// ([`crate::simple::Simple::wall_spin`]), whose rigid rotation strains nothing.
    pub fn update(&mut self, mesh: &FvMesh, u: &[ScalarField; 3], wall_spin: Option<&[V3]>) {
        let n = mesh.n_cells();
        let ni = mesh.n_internal();
        let law = self.law;
        let gu = crate::periodic::velocity_gradients(mesh, u);
        let s2 = crate::turbulence::strain_rate_squared(&gu, n);
        self.nu.par_iter_mut().zip(self.shear_rate.par_iter_mut()).zip(s2.par_iter()).for_each(|((nu, g), s2)| {
            *g = s2.max(0.0).sqrt();
            *nu = law.relax(*nu, law.nu(*g));
        });
        // internal faces: the law at the face's shear rate, from the interpolated gradient with
        // its component along the centres' line from the compact difference
        let (own, nb) = (mesh.mesh.owner(), mesh.mesh.neighbour());
        self.nu_face[..ni].par_iter_mut().enumerate().for_each(|(f, nu)| {
            let (o, c) = (own[f], nb[f]);
            let d = mesh.delta[f];
            let l = norm(d);
            if l <= 0.0 {
                return;
            }
            let e = [d[0] / l, d[1] / l, d[2] / l];
            let w = mesh.weight[f];
            // (what the cell across a rotational period has, in the owner's frame)
            let (uc, gc) = (mesh.from_neighbour(f, [0, 1, 2].map(|i| u[i].cells[c])), mesh.tensor_from_neighbour(f, [0, 1, 2].map(|i| gu[i][c])));
            let g: [V3; 3] = [0, 1, 2].map(|i| {
                let gi: V3 = [0, 1, 2].map(|j| w * gu[i][o][j] + (1.0 - w) * gc[i][j]);
                let corr = (uc[i] - u[i].cells[o]) / l - dot(gi, e);
                [0, 1, 2].map(|j| gi[j] + corr * e[j])
            });
            *nu = law.relax(*nu, law.nu(shear_rate(&g)));
        });
        // wall faces: the law at the wall shear rate, the tangential velocity difference over
        // the wall distance (the owner value moved along the wall to the face's normal line);
        // other boundary faces: their cell's value
        let sf = mesh.mesh.face_areas();
        for b in 0..self.walls.len() {
            let f = ni + b;
            let c = own[f];
            if !self.walls[b] {
                self.nu_face[f] = self.nu[c];
                continue;
            }
            let s = sf[f];
            let a = norm(s);
            if a <= 0.0 {
                continue;
            }
            let nrm = [s[0] / a, s[1] / a, s[2] / a];
            let d = mesh.delta[f];
            let dn = dot(d, nrm);
            if dn <= 0.0 {
                continue;
            }
            let dt = [d[0] - dn * nrm[0], d[1] - dn * nrm[1], d[2] - dn * nrm[2]];
            // on a wall that turns, ∂(u − Ω × r)/∂n: the difference plus d_n Ω × n (as the
            // wall shear of [`crate::simple::Simple`]; −u_θ/r on a turning cylinder)
            let turn = wall_spin.map_or([0.0; 3], |w| fluidcraft_mesh::geom::cross(w[b], nrm));
            let du: V3 = [0, 1, 2].map(|i| u[i].cells[c] + dot(gu[i][c], dt) - u[i].boundary[b] + dn * turn[i]);
            let dun = dot(du, nrm);
            let ut = norm([du[0] - dun * nrm[0], du[1] - dun * nrm[1], du[2] - dun * nrm[2]]);
            self.nu_face[f] = law.relax(self.nu_face[f], law.nu(ut / dn));
        }
        // (∇u)ᵀ·∇ν: Σ_j ∂u_j/∂x_i ∂ν/∂x_j
        let mut field = ScalarField::uniform(mesh, "nu", 0.0, Bc::ZeroGradient);
        field.cells.copy_from_slice(&self.nu);
        field.boundary.copy_from_slice(&self.nu_face[ni..]);
        let gnu = grad::least_squares(mesh, &field);
        for (i, t) in self.transpose.iter_mut().enumerate() {
            t.par_iter_mut().enumerate().for_each(|(c, t)| *t = (0..3).map(|j| gu[j][c][i] * gnu[c][j]).sum());
        }
    }

    /// The kinematic viscosity of the momentum flux through every face, m²/s.
    pub fn face_nu(&self) -> &[f64] {
        &self.nu_face
    }

    /// The momentum equation's face viscosity `nu_f`, built for the constant viscosity `nu`
    /// (laminar: `nu` everywhere; turbulent: ν + ν_t, with the wall treatment's values on
    /// walls), with ν replaced face by face by this viscosity's.
    pub fn replace(&self, nu_f: Vec<f64>, nu: f64, laminar: bool) -> Vec<f64> {
        if laminar {
            return self.nu_face.clone();
        }
        nu_f.iter().zip(&self.nu_face).map(|(t, l)| t - nu + l).collect()
    }

    /// Add the (∇u)ᵀ·∇ν force of velocity component `i` to the momentum matrix `a`.
    pub fn add_transpose(&self, a: &mut LduMatrix, i: usize, vol: &[f64]) {
        for (c, s) in a.source.iter_mut().enumerate() {
            *s += vol[c] * self.transpose[i][c];
        }
    }

    /// The viscosity of the momentum flux through wall face `f`: `nuw`, the value for the
    /// constant viscosity `nu` (with a wall treatment's share), with ν replaced by this
    /// viscosity's wall value.
    pub fn at_wall(&self, f: usize, nu: f64, nuw: f64) -> f64 {
        nuw - nu + self.nu_face[f]
    }

    /// Dynamic viscosity in every cell, Pa·s.
    pub fn dynamic(&self) -> Vec<f64> {
        self.nu.iter().map(|v| v * self.law.rho).collect()
    }

    /// Share of the cells (by count) whose viscosity is at its lowest and at its highest bound
    /// (within 0.1 %).
    pub fn at_bounds(&self) -> (f64, f64) {
        let (lo, hi) = self.bounds_nu();
        let n = self.nu.len().max(1) as f64;
        let low = self.nu.iter().filter(|&&v| v <= lo * 1.001).count() as f64 / n;
        let high = self.nu.iter().filter(|&&v| v >= hi * 0.999).count() as f64 / n;
        (low, high)
    }
}

impl Simple {
    /// Make the laminar viscosity follow a non-Newtonian law, for a fluid of density `rho`
    /// (kg/m³). The run starts from the settings' viscosity (the material's reference value).
    pub fn set_non_newtonian(&mut self, model: NonNewtonian, rho: f64) {
        let walls: Vec<usize> = (0..self.kinds.len()).filter(|&k| self.kinds[k] == TurbBc::Wall).collect();
        let mut v = LaminarViscosity::new(&self.m, model, rho, self.settings.nu, &walls);
        v.update(&self.m, &self.u, self.wall_spin.as_deref());
        self.laminar_viscosity = Some(v);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simple::{FlowBc, Settings};
    use fluidcraft_case::rheology::ViscosityLaw;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// Simple shear u = (γ̇ y, 0, 0) between a fixed and a moving wall.
    fn couette(law: ViscosityLaw, rate: f64) -> Simple {
        let mesh = BlockMesh::new_2d(4, 8, [0.0, 0.0], [1.0, 1.0], 0.1)
            .side(0, "left", PatchKind::Patch)
            .side(1, "right", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Wall)
            .side(3, "top", PatchKind::Wall)
            .build()
            .unwrap();
        let bcs = [
            ("left", FlowBc::inlet(move |x| [rate * x[1], 0.0, 0.0])),
            ("right", FlowBc::Outlet(0.0)),
            ("bottom", FlowBc::Wall([0.0; 3])),
            ("top", FlowBc::Wall([rate, 0.0, 0.0])),
        ];
        let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-3, ..Default::default() }).unwrap();
        s.set_velocity(move |x| [rate * x[1], 0.0, 0.0]);
        let mut nn = NonNewtonian::new(law);
        nn.relaxation = Some(1.0);
        s.set_non_newtonian(nn, 1000.0);
        s
    }

    #[test]
    fn simple_shear_gives_the_law_in_cells_and_on_walls() {
        let law = ViscosityLaw::PowerLaw { consistency: 0.5, index: 0.6 };
        let s = couette(law, 3.0);
        let v = s.laminar_viscosity.as_ref().unwrap();
        let want = 0.5 * 3f64.powf(-0.4) / 1000.0;
        for c in 0..s.m.n_cells() {
            assert!((v.shear_rate[c] / 3.0 - 1.0).abs() < 1e-9, "shear rate {}", v.shear_rate[c]);
            assert!((v.nu[c] / want - 1.0).abs() < 1e-9);
        }
        for p in ["bottom", "top"] {
            for f in s.m.mesh.patch(p).unwrap().faces() {
                assert!((v.nu_face[f] / want - 1.0).abs() < 1e-9, "wall viscosity");
            }
        }
        for f in 0..s.m.n_internal() {
            assert!((v.nu_face[f] / want - 1.0).abs() < 1e-9, "face viscosity");
        }
        // uniform viscosity: no transpose force
        assert!(v.transpose.iter().flatten().all(|t| t.abs() < 1e-12));
    }

    #[test]
    fn relaxation_works_in_the_logarithm_and_bounds_hold() {
        let law = ViscosityLaw::PowerLaw { consistency: 0.5, index: 0.6 };
        let mut s = couette(law, 3.0);
        let v = s.laminar_viscosity.as_mut().unwrap();
        v.law.alpha = 0.5;
        let old = v.nu[0];
        v.nu[0] = old * 100.0;
        let u = s.u.clone();
        v.update(&s.m, &u, None);
        assert!((v.nu[0] / (old * 10.0) - 1.0).abs() < 1e-9, "half way in the logarithm: {}", v.nu[0] / old);
        // at rest: the highest viscosity
        let mut r = couette(law, 0.0);
        let v = r.laminar_viscosity.as_mut().unwrap();
        let (_, hi) = v.bounds_nu();
        assert!(v.nu.iter().all(|&x| x == hi));
        assert_eq!(v.at_bounds(), (0.0, 1.0));
        // a velocity field with its exact boundary values
        let set = |s: &mut Simple, f: fn(V3) -> V3| {
            s.set_velocity(f);
            let ni = s.m.n_internal();
            let fc = s.m.mesh.face_centres().to_vec();
            for b in 0..s.m.mesh.n_faces() - ni {
                let v = f(fc[ni + b]);
                for i in 0..3 {
                    s.u[i].boundary[b] = v[i];
                }
            }
            let u = s.u.clone();
            let v = s.laminar_viscosity.as_mut().unwrap();
            v.update(&s.m, &u, None);
        };
        // parallel shear with ν(y): (∇u)ᵀ·∇ν vanishes, as it does in a fully developed channel
        set(&mut r, |x| [x[1] * x[1], 0.0, 0.0]);
        let v = r.laminar_viscosity.as_ref().unwrap();
        assert!(v.nu.iter().any(|&x| x < hi), "the viscosity varies");
        assert!(v.transpose.iter().flatten().all(|t| t.abs() < 1e-9), "no force in parallel shear");
        // u = (x y, −y²/2): γ̇ = √(4y² + x²) varies along x, and the x force is y ∂ν/∂x
        set(&mut r, |x| [x[0] * x[1], -0.5 * x[1] * x[1], 0.0]);
        let v = r.laminar_viscosity.as_ref().unwrap();
        assert!(v.transpose[0].iter().any(|t| t.abs() > 1e-9), "the force of a varying viscosity");
    }

    #[test]
    fn the_newtonian_path_is_unchanged() {
        // the same run without and with a Newtonian-equivalent law set to nothing stays bit for
        // bit what it was: no laminar viscosity, no change
        let mesh = || {
            BlockMesh::new_2d(8, 4, [0.0, 0.0], [2.0, 1.0], 0.1)
                .side(0, "inlet", PatchKind::Patch)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "walls", PatchKind::Wall)
                .side(3, "walls", PatchKind::Wall)
                .build()
                .unwrap()
        };
        let bcs = [("inlet", FlowBc::inlet(|x| [4.0 * x[1] * (1.0 - x[1]), 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
        let run = |with: bool| {
            let mut s = Simple::new(FvMesh::new(mesh()), &bcs, Settings { nu: 0.1, ..Default::default() }).unwrap();
            if with {
                // a power law with n = 1 is Newtonian: same viscosity everywhere
                let mut nn = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 100.0, index: 1.0 });
                nn.relaxation = Some(1.0);
                s.set_non_newtonian(nn, 1000.0);
            }
            for _ in 0..20 {
                s.iterate();
            }
            (s.u[0].cells.clone(), s.p.cells.clone())
        };
        let (u0, p0) = run(false);
        let (u1, p1) = run(true);
        // the same physics through the non-Newtonian path agrees to round-off
        for (a, b) in u0.iter().zip(&u1).chain(p0.iter().zip(&p1)) {
            assert!((a - b).abs() <= 1e-9 * (1.0 + a.abs()), "{a} {b}");
        }
    }
}
