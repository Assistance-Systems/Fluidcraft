// SPDX-License-Identifier: AGPL-3.0-or-later
//! The quadratic constitutive relation (QCR; Spalart 2000): the turbulent stress of an
//! eddy-viscosity model gets a term quadratic in the velocity gradient,
//!
//! ```text
//! τ_ij,QCR = τ_ij − C_cr1 (O_ik τ_jk + O_jk τ_ik),   O_ik = 2 W_ik / √(∂u_m/∂x_n ∂u_m/∂x_n)
//! τ_ij = 2 ν_t S_ij,   W_ik = ½ (∂u_i/∂x_k − ∂u_k/∂x_i),   C_cr1 = 0.3
//! ```
//!
//! (kinematic, per unit density). The Boussinesq stress τ_ij makes the normal stresses equal in
//! a shear flow; the extra term makes them differ as measured (in simple shear u'² grows and v'²
//! shrinks by 2 C_cr1 ν_t ∂U/∂y), which drives the secondary flows of the second kind that a
//! linear model misses: the corner vortices of square ducts and wing–body junctions, and the
//! separation they delay or cause there. O is antisymmetric, so the isotropic part of a stress
//! (⅔ k δ_ij) adds nothing to the extra term.
//!
//! QCR2013 (Mani, Babcock, Winkler & Spalart 2013) adds −C_cr2 ν_t √(2 S*_mn S*_mn) δ_ij
//! (C_cr2 = 2.5), an estimate of the normal stress ⅔ k for models without k; QCR2013-V (Rumsey,
//! Lee & Pulliam 2020) takes the vorticity √(2 W_mn W_mn) instead. In the incompressible
//! pressure-based solver an isotropic stress only shifts the pressure inside the flow (the
//! solver's pressure already holds ⅔ ρ k of the two-equation models in the same way), and it
//! vanishes at walls with ν_t: the three forms give the same velocity field and the same wall
//! pressure here, so the run applies the deviatoric term of each and says so in its summary.
//!
//! # Discretisation
//!
//! The extra stress is explicit: computed in the cells from the velocity gradient and ν_t of
//! the outer iteration, its divergence (Gauss: the traction on each face, the mean of the two
//! cells' tensors times the face area vector, over the cell volume) is a force per unit mass on
//! the momentum equation. On no-slip walls the turbulent stress, extra term included, is zero;
//! other boundaries take the cell's value. With variable density the stress of a cell is
//! scaled by its ρ/ρ_ref.
//!
//! # Literature
//!
//! * P. R. Spalart (2000), Strategies for turbulence modelling and simulations, Int. J. Heat
//!   Fluid Flow 21(3), 252–263.
//! * M. Mani, D. A. Babcock, C. M. Winkler & P. R. Spalart (2013), Predictions of a supersonic
//!   turbulent flow in a square duct, AIAA Paper 2013-0860 (QCR2013).
//! * C. L. Rumsey, H.-C. Lee & T. H. Pulliam (2020), Reynolds-averaged Navier-Stokes computations
//!   of the NASA juncture flow model using FUN3D and OVERFLOW, AIAA Paper 2020-1304 (QCR2013-V).
//! * NASA Langley Turbulence Modeling Resource, the Spalart–Allmaras model page, "SA-QCR2000",
//!   "SA-QCR2013" and "SA-QCR2013-V" (equations and constants).

use super::{TurbBc, Turbulence};
use crate::field::ScalarField;
use crate::{FvMesh, V3};
use fluidcraft_case::turbulence_options::QcrVariant;

/// A symmetric tensor as a 3 × 3 array.
pub type M3 = [[f64; 3]; 3];

/// The quadratic constitutive relation of a run.
#[derive(Clone, Debug, PartialEq)]
pub struct Qcr {
    pub variant: QcrVariant,
    /// C_cr1 of the deviatoric term.
    pub c_cr1: f64,
}

impl Qcr {
    pub fn new(variant: QcrVariant) -> Qcr {
        Qcr {
            variant,
            c_cr1: variant.c_cr1(),
        }
    }

    /// The force per unit mass ∇·Δτ (m/s²) of the extra stress in every cell, from the velocity
    /// `u` and the eddy viscosity `nut`; `kinds` has the turbulence kind of every patch (the
    /// stress vanishes on walls), `density` the ratio ρ/ρ_ref of every cell with variable
    /// density.
    pub fn force(
        &self,
        m: &FvMesh,
        u: &[ScalarField; 3],
        nut: &[f64],
        kinds: &[TurbBc],
        density: Option<&[f64]>,
    ) -> Vec<V3> {
        let grad_u: Vec<Vec<V3>> = (0..3)
            .map(|i| crate::periodic::velocity_gradient(m, u, i))
            .collect();
        let n = m.n_cells();
        let stress: Vec<M3> = (0..n)
            .map(|c| {
                let g = [grad_u[0][c], grad_u[1][c], grad_u[2][c]];
                let r = density.map_or(1.0, |d| d[c]);
                let t = extra_stress(&g, nut[c], self.c_cr1);
                t.map(|row| row.map(|v| r * v))
            })
            .collect();
        divergence(m, &stress, kinds)
    }

    /// One line for the run's output: the form, its constant, and how large the extra normal
    /// stresses got against the Boussinesq shear stress.
    pub fn summary(&self, m: &FvMesh, u: &[ScalarField; 3], nut: &[f64]) -> String {
        let grad_u: Vec<Vec<V3>> = (0..3)
            .map(|i| crate::periodic::velocity_gradient(m, u, i))
            .collect();
        let (mut extra, mut boussinesq) = (0.0f64, 0.0f64);
        for c in 0..m.n_cells() {
            let g = [grad_u[0][c], grad_u[1][c], grad_u[2][c]];
            let t = extra_stress(&g, nut[c], self.c_cr1);
            for i in 0..3 {
                extra = extra.max(t[i][i].abs());
                for j in 0..3 {
                    boussinesq = boussinesq.max((nut[c] * (g[i][j] + g[j][i])).abs());
                }
            }
        }
        let share = if boussinesq > 0.0 {
            100.0 * extra / boussinesq
        } else {
            0.0
        };
        let isotropic = match self.variant {
            QcrVariant::Qcr2000 => "",
            _ => "; its isotropic stress only shifts the pressure in incompressible flow and is left to it",
        };
        format!(
            "quadratic constitutive relation {} (C_cr1 = {}): extra normal stresses up to {share:.0} % of the largest eddy-viscosity stress{isotropic}",
            self.variant.label(),
            self.c_cr1
        )
    }
}

/// The extra stress −C_cr1 (O_ik τ_jk + O_jk τ_ik) of one cell, with g[i][j] = ∂u_i/∂x_j and
/// τ_ij = ν_t (g_ij + g_ji). Zero where the velocity gradient is.
pub fn extra_stress(g: &[V3; 3], nut: f64, c_cr1: f64) -> M3 {
    let mut norm2 = 0.0;
    for row in g {
        for v in row {
            norm2 += v * v;
        }
    }
    let mut out = [[0.0; 3]; 3];
    if norm2.is_nan() || norm2 <= 0.0 || nut == 0.0 {
        return out;
    }
    let inv = 1.0 / norm2.sqrt();
    let mut o = [[0.0; 3]; 3];
    let mut tau = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = (g[i][j] - g[j][i]) * inv;
            tau[i][j] = nut * (g[i][j] + g[j][i]);
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                s += o[i][k] * tau[j][k] + o[j][k] * tau[i][k];
            }
            out[i][j] = -c_cr1 * s;
        }
    }
    out
}

fn times(t: &M3, s: V3) -> V3 {
    [0, 1, 2].map(|i| t[i][0] * s[0] + t[i][1] * s[1] + t[i][2] * s[2])
}

/// ∇·T per cell (Gauss) for the cell tensors `t`: the face traction is the mean (by the face
/// weight) of the two cells' tensors times the face area vector, in the owner's frame across a
/// rotational period; zero on walls and empty faces, the owner's tensor on other boundaries.
pub fn divergence(m: &FvMesh, t: &[M3], kinds: &[TurbBc]) -> Vec<V3> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let sf = m.mesh.face_areas();
    let ni = m.n_internal();
    let mut out = vec![[0.0; 3]; m.n_cells()];
    for f in 0..ni {
        let (p, q, w) = (own[f], nb[f], m.weight[f]);
        let tp = times(&t[p], sf[f]);
        // the neighbour's traction on the face, in its own frame, brought to the owner's
        let tq = m.from_neighbour(f, times(&t[q], m.from_owner(f, sf[f])));
        let tf = [0, 1, 2].map(|i| w * tp[i] + (1.0 - w) * tq[i]);
        let back = m.from_owner(f, tf);
        for i in 0..3 {
            out[p][i] += tf[i];
            out[q][i] -= back[i];
        }
    }
    for (k, patch) in m.mesh.patches().iter().enumerate() {
        if matches!(kinds.get(k), Some(TurbBc::Wall) | Some(TurbBc::Empty)) {
            continue;
        }
        for f in patch.faces() {
            let p = own[f];
            let tp = times(&t[p], sf[f]);
            for i in 0..3 {
                out[p][i] += tp[i];
            }
        }
    }
    let vol = m.mesh.cell_volumes();
    for (c, v) in out.iter_mut().enumerate() {
        for x in v.iter_mut() {
            *x /= vol[c];
        }
    }
    out
}

/// Switch the relation on for the RANS model of `flow` with the case's settings; nothing happens
/// without settings or without a model that takes it (SA and SST, also under a DES or SAS: the
/// case check says when it is left out).
pub fn attach(
    flow: &mut crate::simple::Simple,
    settings: Option<&fluidcraft_case::turbulence_options::Qcr>,
) {
    let (Some(q), Some(t)) = (settings, flow.turbulence.as_mut()) else {
        return;
    };
    if applies(t) {
        t.qcr = Some(Qcr::new(q.variant));
    }
}

/// Whether the model of `t` takes the relation: the linear eddy-viscosity models SA and SST
/// (with transition, under a DES and as SST-SAS).
pub fn applies(t: &Turbulence) -> bool {
    use super::Model;
    matches!(
        t.model.model(),
        Model::KOmegaSst
            | Model::KOmegaSstGamma
            | Model::KOmegaSstGammaReTheta
            | Model::SpalartAllmaras
            | Model::SstDes(_)
            | Model::SaDes(_)
            | Model::SstSas
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// Simple shear dU/dy = γ: the Boussinesq stress has only τ_xy = ν_t γ; the extra stress
    /// moves the normal stresses apart, τ_xx by −2 C_cr1 ν_t γ (u'² up), τ_yy by +2 C_cr1 ν_t γ
    /// (v'² down), and leaves the shear stress and τ_zz alone.
    #[test]
    fn simple_shear_splits_the_normal_stresses() {
        let (gamma, nut, c) = (40.0, 2e-3, 0.3);
        let g = [[0.0, gamma, 0.0], [0.0; 3], [0.0; 3]];
        let t = extra_stress(&g, nut, c);
        assert!((t[0][0] + 2.0 * c * nut * gamma).abs() < 1e-12);
        assert!((t[1][1] - 2.0 * c * nut * gamma).abs() < 1e-12);
        for (i, j) in [(0, 1), (1, 0), (2, 2), (0, 2), (1, 2)] {
            assert!(t[i][j].abs() < 1e-12, "{i}{j}: {}", t[i][j]);
        }
        // symmetric and trace-free, and nothing without a gradient
        let g = [[0.3, 1.2, -0.4], [0.7, -0.1, 0.5], [0.2, -0.9, -0.2]];
        let t = extra_stress(&g, 1.0, c);
        for i in 0..3 {
            for j in 0..3 {
                assert!((t[i][j] - t[j][i]).abs() < 1e-12);
            }
        }
        assert!((t[0][0] + t[1][1] + t[2][2]).abs() < 1e-12);
        assert_eq!(extra_stress(&[[0.0; 3]; 3], 1.0, c), [[0.0; 3]; 3]);
    }

    /// The stress turns with the flow: the extra stress of a rotated velocity gradient is the
    /// rotated extra stress (frame indifference of the relation).
    #[test]
    fn the_stress_turns_with_the_flow() {
        let g = [[0.3, 1.2, -0.4], [0.7, -0.1, 0.5], [0.2, -0.9, -0.2]];
        let (a, b) = (0.7f64, 0.3f64);
        let rz = [
            [a.cos(), -a.sin(), 0.0],
            [a.sin(), a.cos(), 0.0],
            [0.0, 0.0, 1.0],
        ];
        let rx = [
            [1.0, 0.0, 0.0],
            [0.0, b.cos(), -b.sin()],
            [0.0, b.sin(), b.cos()],
        ];
        let mul = |x: &M3, y: &M3| -> M3 {
            let mut z = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        z[i][j] += x[i][k] * y[k][j];
                    }
                }
            }
            z
        };
        let tr = |x: &M3| -> M3 { [0, 1, 2].map(|i| [0, 1, 2].map(|j| x[j][i])) };
        let r = mul(&rz, &rx);
        let gr = mul(&mul(&r, &g), &tr(&r));
        let t = extra_stress(&g, 0.5, 0.3);
        let tr_t = mul(&mul(&r, &t), &tr(&r));
        let t_of_rotated = extra_stress(&gr, 0.5, 0.3);
        for i in 0..3 {
            for j in 0..3 {
                assert!((tr_t[i][j] - t_of_rotated[i][j]).abs() < 1e-12);
            }
        }
    }

    /// A uniform stress exerts no force inside the flow; a stress that grows linearly along y
    /// pushes by its slope.
    #[test]
    fn the_force_is_the_divergence_of_the_stress() {
        let mesh = BlockMesh::new_2d(6, 8, [0.0, 0.0], [1.0, 2.0], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Wall)
            .side(3, "top", PatchKind::Patch)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let kinds: Vec<TurbBc> = m
            .mesh
            .patches()
            .iter()
            .map(|p| match p.kind {
                PatchKind::Empty => TurbBc::Empty,
                PatchKind::Wall => TurbBc::Wall,
                _ => TurbBc::ZeroGradient,
            })
            .collect();
        let cc = m.mesh.cell_centres().to_vec();
        let uniform = vec![[[1.0, 2.0, 0.0], [2.0, -1.0, 0.0], [0.0, 0.0, 0.5]]; m.n_cells()];
        let f = divergence(&m, &uniform, &kinds);
        for c in 0..m.n_cells() {
            let (x, y) = (cc[c][0], cc[c][1]);
            if y > 0.3 && x > 0.2 && x < 0.8 {
                assert!(f[c].iter().all(|v| v.abs() < 1e-9), "{c}: {:?}", f[c]);
            }
        }
        // T_xy = T_yx = 3 y: ∂T_xy/∂y = 3 along x
        let linear: Vec<M3> = cc
            .iter()
            .map(|p| [[0.0, 3.0 * p[1], 0.0], [3.0 * p[1], 0.0, 0.0], [0.0; 3]])
            .collect();
        let f = divergence(&m, &linear, &kinds);
        for c in 0..m.n_cells() {
            let (x, y) = (cc[c][0], cc[c][1]);
            if y > 0.3 && y < 1.7 && x > 0.2 && x < 0.8 {
                assert!(
                    (f[c][0] - 3.0).abs() < 1e-9 && f[c][1].abs() < 1e-9,
                    "{c}: {:?}",
                    f[c]
                );
            }
        }
        // the force of the relation itself in a uniform shear with uniform ν_t is zero inside
        let mut ux = ScalarField::uniform(&m, "u", 0.0, Bc::Fixed);
        let fc = m.mesh.face_centres();
        let ni = m.n_internal();
        for c in 0..m.n_cells() {
            ux.cells[c] = 5.0 * cc[c][1];
        }
        for fi in ni..m.mesh.n_faces() {
            ux.boundary[fi - ni] = 5.0 * fc[fi][1];
        }
        let zero = ScalarField::uniform(&m, "u", 0.0, Bc::Fixed);
        let u = [ux, zero.clone(), zero];
        let q = Qcr::new(QcrVariant::Qcr2000);
        let nut = vec![1e-3; m.n_cells()];
        let f = q.force(&m, &u, &nut, &kinds, None);
        for c in 0..m.n_cells() {
            let (x, y) = (cc[c][0], cc[c][1]);
            if y > 0.3 && y < 1.7 && x > 0.2 && x < 0.8 {
                assert!(f[c].iter().all(|v| v.abs() < 1e-9), "{c}: {:?}", f[c]);
            }
        }
        // next to the wall the normal stress −τ_yy (v'² lowered) falls to zero at the wall
        let wall_cell = (0..m.n_cells())
            .find(|&c| cc[c][1] < 0.2 && cc[c][0] > 0.4)
            .unwrap();
        assert!(f[wall_cell][1].abs() > 1e-6, "{:?}", f[wall_cell]);
        assert!(q.summary(&m, &u, &nut).contains("QCR2000"));
    }
}
