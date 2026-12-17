// SPDX-License-Identifier: AGPL-3.0-or-later
//! The full viscous stress at the free surface ([`super::Settings::full_viscous_stress`]): the part
//! ∇·(μ (∇u)ᵀ) of the divergence of the viscous stress that the momentum equation's Laplacian
//! ∇·(μ ∇u) leaves out.
//!
//! The viscous stress of an incompressible Newtonian fluid is τ = μ (∇u + (∇u)ᵀ) (Batchelor 1967,
//! §3.3; Landau and Lifshitz, *Fluid Mechanics*, §15), so its divergence is
//! ∇·(μ ∇u) + ∇·(μ (∇u)ᵀ), and with ∇·u = 0 the second part is (∇u)ᵀ·∇μ, component i
//! Σ_j ∂_j μ ∂_i u_j. Where the viscosity is uniform it is zero, which is why momentum equations
//! with the Laplacian alone are right inside each fluid. Across the free surface μ jumps by the
//! ratio of the two fluids' viscosities (a factor of some tens to some hundred thousand), and the
//! part is then half of the surface's normal viscous stress 2 μ ∂_n u_n and the term μ ∂_t u_n of
//! its tangential stress μ (∂_n u_t + ∂_t u_n): without it the interface of a wave sees only
//! μ ∂_n u, and the viscous damping of the wave comes out wrong (Lamb 1932, art. 349; the
//! standing wave of `validation/vof-standing-wave-viscous-decay`).
//!
//! # The discrete form
//!
//! Every face between two cells with different viscosities carries the vector
//! T_i = Σ_j (∂_i u_j) S_j, the flux of the transposed gradient through the face (area vector S).
//! Its velocity gradient is the face interpolation of the two cells' least-squares gradients, with
//! the derivative along the line between the cell centres replaced by the compact difference of
//! the two cells' velocities, (u_N − u_P)·d/|d|² along d, as in the Laplacian's own face
//! gradient: the wide cell gradients alone see a velocity profile through three cells and spread
//! the jump of μ over them with the cells' own gradients (a throw-away cell-centred form of the
//! term overshot the exact decay rate of the standing wave by +29 % at 32 cells per wavelength;
//! this form is within 3 %). A cell takes the difference form
//!
//! > Σ_f ± (μ_f − μ_c) T_f,
//!
//! over its internal faces (+ for the owner, − for the neighbour), with the Laplacian's own face
//! viscosities μ_f (arithmetic) and the cell's μ_c: a uniform viscosity gives exactly zero, and
//! so does a velocity field without strain (a rigid rotation, whose gradient is antisymmetric:
//! the term cancels the Laplacian's spurious part exactly as the frozen rotor's cell-centred form
//! does, [`TwoPhase::transpose_stress`], which this form replaces when both would apply). Faces
//! of the boundary add nothing: the wall conditions already set the wall's shear.
//!
//! The term is explicit (the velocity of the latest iteration), and the cell sums gather their
//! faces in face order, so the result does not depend on the number of threads ([`crate::par`]).

use super::TwoPhase;
use crate::grad;
use crate::{par, V3};

impl TwoPhase {
    /// ∇·(μ (∇u)ᵀ) per cell (N, one vector per velocity component) with the cells' viscosities
    /// `mu_cells` and the momentum equation's face viscosities `mu_f`, see the module's text.
    /// Zero in every cell whose faces all have the same viscosity on both sides.
    pub(super) fn interface_stress(&self, mu_f: &[f64], mu_cells: &[f64]) -> [Vec<f64>; 3] {
        let m = &self.m;
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        let (n, ni) = (m.n_cells(), m.n_internal());
        let gu: Vec<Vec<V3>> = (0..3).map(|j| grad::least_squares(m, &self.u[j])).collect();
        // the transposed flux T_i = Σ_j ∂_i u_j S_j of every face with a jump of μ across it
        let tf: Vec<V3> = par::map(ni, |f| {
            let (p, q) = (own[f], nb[f]);
            if mu_cells[p] == mu_cells[q] {
                return [0.0; 3];
            }
            let w = m.weight[f];
            let d = m.delta[f];
            let dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            // the neighbour's velocity and gradient (g[i][j] = ∂_i u_j) in the owner's frame
            let uq = m.from_neighbour(f, [self.u[0].cells[q], self.u[1].cells[q], self.u[2].cells[q]]);
            let mut gq = [[0.0; 3]; 3];
            for j in 0..3 {
                let gj = m.from_neighbour(f, gu[j][q]);
                for i in 0..3 {
                    gq[i][j] = gj[i];
                }
            }
            for row in gq.iter_mut() {
                *row = m.from_neighbour(f, *row);
            }
            // the face gradient: the cells' gradients interpolated, the derivative along d compact
            let mut g = [[0.0; 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    g[i][j] = w * gu[j][p][i] + (1.0 - w) * gq[i][j];
                }
            }
            for j in 0..3 {
                let along: f64 = (0..3).map(|k| d[k] * g[k][j]).sum();
                let corr = (uq[j] - self.u[j].cells[p] - along) / dd;
                for i in 0..3 {
                    g[i][j] += corr * d[i];
                }
            }
            let s = sf[f];
            [0, 1, 2].map(|i| (0..3).map(|j| g[i][j] * s[j]).sum())
        });
        let src: Vec<V3> = par::map(n, |c| {
            let mut a = [0.0; 3];
            for &f in m.mesh.cell_faces(c) {
                if f >= ni {
                    continue;
                }
                let (sign, other) = if own[f] == c { (1.0, nb[f]) } else { (-1.0, own[f]) };
                if mu_cells[other] == mu_cells[c] {
                    continue;
                }
                let k = sign * (mu_f[f] - mu_cells[c]);
                for i in 0..3 {
                    a[i] += k * tf[f][i];
                }
            }
            a
        });
        [0, 1, 2].map(|i| src.iter().map(|v| v[i]).collect())
    }
}
