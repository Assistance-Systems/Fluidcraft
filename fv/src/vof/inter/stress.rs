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
//! the jump of μ over them with the cells' own gradients (a cell-centred form of the term overshot the
//! exact decay rate of the standing wave by 29 % at 32 cells per wavelength). A cell takes the difference form
//!
//! > Σ_f ± (μ_f − μ_c) T_f,
//!
//! over its faces (+ for the owner, − for the neighbour), with the Laplacian's own face
//! viscosities μ_f (arithmetic) and μ_c, the cell's own where it is full of one fluid: a uniform
//! viscosity gives exactly zero, and so does a velocity field without strain (a rigid rotation, whose
//! gradient is antisymmetric: the term cancels the Laplacian's spurious part exactly as the frozen
//! rotor's cell-centred form does, [`TwoPhase::transpose_stress`], which this form replaces when both
//! would apply).
//!
//! Taking μ_c off is free as long as Σ_f ± T_f, which is ∇(∇·u), is nothing. Across the surface it is not:
//! the two fluids slip past each other there, and the gradient of a cell on the surface takes that slip for a
//! shear. So a cell that holds both fluids takes for μ_c the viscosity of the thinner one, that is, it feels the
//! stress of its faces as it is ([`TwoPhase::held_against`]). With the mixture's viscosity there the standing wave died
//! out 14, 11 and 9 % too slowly on 32, 64 and 128 cells to a wavelength. Now it is within 1.7 % on all of them, and on 16.
//!
//! The sum then has to go all the way round the cell, over the faces of the boundary too, with the cell's own viscosity as μ_f. In a cell
//! full of one fluid they add nothing, since μ_c is taken off. In one with both, a wall that turns drives the fluid beside it by μ ∂_n u, also
//! where the two turn as one body, and only the other half of the stress says that there is no strain. Without it the liquid in a tank that
//! turned with its whole mesh went faster than the tank, by 3 to 4 % beside the wall in cells with a trace of air in them.
//!
//! The term is explicit (the velocity of the latest iteration), and the cell sums gather their
//! faces in face order, so the result does not depend on the number of threads ([`crate::par`]).

use super::gravity::cut;
use super::TwoPhase;
use crate::field::Bc;
use crate::grad;
use crate::{par, V3};

impl TwoPhase {
    /// The viscosity that [`Self::interface_stress`] takes off that of a cell's faces: the cell's own (`mu_cells`) where one
    /// fluid fills it, and that of the thinnest of its fluids where it holds more.
    fn held_against(&self, mu_cells: &[f64]) -> Vec<f64> {
        let nut = self.turbulence.as_ref().map(|t| t.nut());
        let laws = self.heat.as_ref().and_then(|h| h.laws.as_ref().filter(|l| l.viscosity_acts()).map(|l| (l, &h.t.cells)));
        let ph = self.settings.phases;
        par::map(mu_cells.len(), |c| {
            let eddies = nut.map_or(0.0, |x| x[c]);
            if let Some(mp) = &self.multiphase {
                let there = || mp.fluids.iter().zip(&mp.fractions).filter(|(_, f)| f.cells[c] > 1e-10).map(|(fluid, _)| fluid);
                return if there().count() > 1 { there().map(|f| f.mu + f.rho * eddies).fold(f64::INFINITY, f64::min) } else { mu_cells[c] };
            }
            if !cut(self.alpha.cells[c]) {
                return mu_cells[c];
            }
            let (liquid, gas) = laws.map_or((ph.mu_water, ph.mu_air), |(l, t)| (l.viscosity(0, t[c]), l.viscosity(1, t[c])));
            (liquid + ph.rho_water * eddies).min(gas + ph.rho_air * eddies)
        })
    }

    /// ∇·(μ (∇u)ᵀ) per cell (N, one vector per velocity component) with the cells' viscosities
    /// `mu_cells` and the momentum equation's face viscosities `mu_f`, see the module's text.
    /// Zero in every cell that has one viscosity on both sides of all its faces.
    pub(super) fn interface_stress(&self, mu_f: &[f64], mu_cells: &[f64]) -> [Vec<f64>; 3] {
        let m = &self.m;
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        let (n, ni) = (m.n_cells(), m.n_internal());
        let gu: Vec<Vec<V3>> = (0..3).map(|j| grad::least_squares(m, &self.u[j])).collect();
        let against = self.held_against(mu_cells);
        let even = |f: usize| {
            if f >= ni {
                return against[own[f]] == mu_cells[own[f]] || *self.u[0].bc_of(m, f) == Bc::Empty;
            }
            let (mu, there) = (mu_cells[own[f]], [own[f], nb[f]]);
            there.iter().all(|&c| mu_cells[c] == mu && against[c] == mu)
        };
        // the transposed flux T_i = Σ_j ∂_i u_j S_j of every face with a jump of μ across it
        let tf: Vec<V3> = par::map(m.mesh.n_faces(), |f| {
            if even(f) {
                return [0.0; 3];
            }
            let p = own[f];
            let d = m.delta[f];
            let dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            // the velocity and the gradient (g[i][j] = ∂_i u_j) on the other side, in the owner's frame; a face of the boundary has the cell's gradient
            let mut gq = [[0.0; 3]; 3];
            let (w, uq) = if f < ni {
                let q = nb[f];
                for j in 0..3 {
                    let gj = m.from_neighbour(f, gu[j][q]);
                    for i in 0..3 {
                        gq[i][j] = gj[i];
                    }
                }
                for row in gq.iter_mut() {
                    *row = m.from_neighbour(f, *row);
                }
                (m.weight[f], m.from_neighbour(f, [self.u[0].cells[q], self.u[1].cells[q], self.u[2].cells[q]]))
            } else {
                (1.0, [0, 1, 2].map(|i| self.u[i].boundary[f - ni]))
            };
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
                if even(f) {
                    continue;
                }
                // (on a wall whose friction a law of the wall gives, the face has another viscosity than the fluid)
                let mu = if f < ni { mu_f[f] } else { mu_cells[c] };
                let k = if own[f] == c { mu - against[c] } else { against[c] - mu };
                for i in 0..3 {
                    a[i] += k * tf[f][i];
                }
            }
            a
        });
        [0, 1, 2].map(|i| src.iter().map(|v| v[i]).collect())
    }
}
