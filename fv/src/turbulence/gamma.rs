// SPDX-License-Identifier: AGPL-3.0-or-later
//! Menter's one-equation γ transition model (Menter, Smirnov, Liu & Avancha 2015), coupled to
//! k-ω SST ("SST-2003-Menter-gamma-2015" in the NASA Turbulence Modeling Resource, whose model
//! page these equations follow).
//!
//! The intermittency γ is 1 in turbulent flow and falls towards 1/c_e2 = 0.02 inside a laminar
//! boundary layer. It scales the production and destruction of k, so a boundary layer stays
//! laminar until a local correlation for the onset of transition lets γ grow:
//!
//!   ∂γ/∂t + ∇·(U γ) = P_γ − E_γ + ∇·((ν + ν_t/σ_γ) ∇γ)
//!   P_γ = F_length S γ (1 − γ) F_onset,    E_γ = c_a2 Ω γ F_turb (c_e2 γ − 1)
//!   F_onset = max(min(Re_v / (2.2 Re_θc), 2) − max(1 − (R_T/3.5)³, 0), 0)
//!   F_turb = exp(−(R_T/2)⁴),    Re_v = d² S / ν,    R_T = k / (ν ω)
//!   Re_θc = 100 + 1000 exp(−Tu_L F_PG(λ_θL)),    Tu_L = min(100 √(2k/3) / (ω d), 100)
//!   λ_θL = −7.57·10⁻³ (dV/dy) d² / ν + 0.0128, within ±1,    dV/dy = n·(∇U)·n
//!   F_PG = min(1 + 14.68 λ_θL, 1.5) for λ_θL ≥ 0, min(1 − 7.34 λ_θL, 3) below, at least 0
//!
//! with S and Ω the strain-rate and vorticity magnitudes, d the wall distance and n the unit
//! wall normal (∇d / |∇d|). The vorticity Reynolds number Re_v stands in for the momentum-
//! thickness Reynolds number (in a Blasius layer its maximum is 2.2 Re_θ), so all of it is local
//! and Galilean invariant. γ = 1 at inlets and zero-gradient at walls and outlets.
//!
//! SST's k equation becomes
//!
//!   ∂k/∂t + ∇·(U k) = γ P_k + P_k^lim − max(γ, 0.1) β* k ω + ∇·((ν + σ_k ν_t) ∇k)
//!   P_k^lim = 5 C_k max(γ − 0.2, 0) (1 − γ) F_on^lim max(3 C_sep ν − ν_t, 0) S Ω
//!   F_on^lim = min(max(Re_v / (2.2 · 1100) − 1, 0), 3),    C_k = C_sep = 1
//!
//! with P_k = ν_t S Ω (the Kato–Launder form, which keeps k from building up at stagnation
//! points) in both the k and the ω equation, and SST's F1 = max(F1, exp(−(d √k / (120 ν))⁸)),
//! so the laminar boundary layer stays in the k-ω branch. P_k^lim adds the k that a laminar
//! separation bubble needs to reattach at low free-stream turbulence.

use super::{solve_transport, FlowState, TurbBc};
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::dot;

const F_LENGTH: f64 = 100.0;
const C_E2: f64 = 50.0;
const C_A2: f64 = 0.06;
const SIGMA_GAMMA: f64 = 1.0;
const C_TU1: f64 = 100.0;
const C_TU2: f64 = 1000.0;
const C_TU3: f64 = 1.0;
const C_PG1: f64 = 14.68;
const C_PG1_LIM: f64 = 1.5;
const C_PG2: f64 = -7.34;
const C_PG2_LIM: f64 = 3.0;
const C_PG3: f64 = 0.0;
const RE_THETA_C_LIM: f64 = 1100.0;
const C_K: f64 = 1.0;
const C_SEP: f64 = 1.0;

/// Pressure-gradient function of the onset correlation, from the local pressure-gradient
/// parameter λ_θL.
pub fn f_pg(lambda: f64) -> f64 {
    let f = if lambda >= 0.0 {
        (1.0 + C_PG1 * lambda).min(C_PG1_LIM)
    } else {
        (1.0 + C_PG2 * lambda + C_PG3 * (lambda + 0.0681).min(0.0)).min(C_PG2_LIM)
    };
    f.max(0.0)
}

/// The critical momentum-thickness Reynolds number of the onset correlation, from the local
/// turbulence intensity `tu_l` (in %) and the pressure-gradient parameter `lambda`.
pub fn re_theta_c(tu_l: f64, lambda: f64) -> f64 {
    C_TU1 + C_TU2 * (-C_TU3 * tu_l * f_pg(lambda)).exp()
}

/// F3 of SST's modified F1 = max(F1, F3): 1 in a laminar boundary layer (small k near the wall).
pub fn f3(d: f64, k: f64, nu: f64) -> f64 {
    let r_y = d * k.max(0.0).sqrt() / nu;
    (-(r_y / 120.0).powi(8)).exp()
}

/// What γ does to the k equation, per cell.
pub struct Coupling {
    /// Factor on the production of k: γ.
    pub production: Vec<f64>,
    /// Factor on the destruction of k: max(γ, 0.1).
    pub destruction: Vec<f64>,
    /// Extra production P_k^lim, m²/s³.
    pub extra: Vec<f64>,
}

/// The intermittency equation.
pub struct Intermittency {
    pub gamma: ScalarField,
    /// Unit wall normal in each cell (∇d / |∇d|; zero where the wall distance has no
    /// gradient), made on the first update.
    normal: Vec<V3>,
    /// Initial residual of the last solve.
    pub residual: f64,
}

impl Intermittency {
    /// γ = 1 everywhere, fixed at 1 on inlets. `bcs` has one entry per patch, in patch order.
    pub fn new(m: &FvMesh, bcs: &[TurbBc]) -> Intermittency {
        let mut gamma = ScalarField::uniform(m, "intermittency", 1.0, Bc::ZeroGradient);
        for (p, bc) in bcs.iter().enumerate() {
            if let TurbBc::Inlet(_) = bc {
                gamma.bcs[p] = Bc::Fixed;
            }
        }
        Intermittency {
            gamma,
            normal: Vec::new(),
            residual: 0.0,
        }
    }

    /// The unit wall normal from the gradient of the wall distance (zero on walls).
    fn normals(flow: &FlowState) -> Vec<V3> {
        let m = flow.m;
        let mut d = ScalarField::uniform(m, "wall distance", 0.0, Bc::ZeroGradient);
        d.cells.copy_from_slice(flow.y);
        for &p in &flow.wall.patches {
            d.bcs[p] = Bc::Fixed;
        }
        let ni = m.n_internal();
        for w in &flow.wall.faces {
            d.boundary[w.face - ni] = 0.0;
        }
        let g = grad::least_squares(m, &d);
        d.update_boundary(m, Some(&g));
        grad::least_squares(m, &d)
            .into_iter()
            .map(|g| {
                let l = dot(g, g).sqrt();
                if l > 1e-12 {
                    [g[0] / l, g[1] / l, g[2] / l]
                } else {
                    [0.0; 3]
                }
            })
            .collect()
    }

    /// Solve the γ equation once from the current k, ω and ν_t, with S² and Ω² the squared
    /// strain-rate and vorticity magnitudes, and return what γ does to the k equation.
    #[allow(clippy::too_many_arguments)]
    pub fn update(
        &mut self,
        flow: &FlowState,
        k: &[f64],
        omega: &[f64],
        nut: &[f64],
        s2: &[f64],
        w2: &[f64],
        alpha: f64,
    ) -> Coupling {
        let m = flow.m;
        let n = m.n_cells();
        if self.normal.len() != n {
            self.normal = Intermittency::normals(flow);
        }
        let gu = flow.grad_u;
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        let mut re_v = vec![0.0; n];
        for c in 0..n {
            let (d, kc, w) = (flow.y[c], k[c].max(0.0), omega[c].max(1e-300));
            let nu = flow.nu_at(c);
            let (s, vort) = (s2[c].max(0.0).sqrt(), w2[c].max(0.0).sqrt());
            let nc = self.normal[c];
            let mut dvdy = 0.0;
            for i in 0..3 {
                dvdy += nc[i] * dot(gu[i][c], nc);
            }
            re_v[c] = d * d * s / nu;
            let r_t = kc / (nu * w);
            let tu_l = (100.0 * (2.0 * kc / 3.0).sqrt() / (w * d)).min(100.0);
            let lambda = (-7.57e-3 * dvdy * d * d / nu + 0.0128).clamp(-1.0, 1.0);
            let onset2 = (re_v[c] / (2.2 * re_theta_c(tu_l, lambda))).min(2.0);
            let onset3 = (1.0 - (r_t / 3.5).powi(3)).max(0.0);
            let onset = (onset2 - onset3).max(0.0);
            let f_turb = (-(r_t / 2.0).powi(4)).exp();
            // P_γ − E_γ = γ [A (1 − γ) + B (1 − c_e2 γ)]: the gains explicit in γ, the losses
            // implicit, so γ stays positive.
            let a = F_LENGTH * s * onset;
            let b = C_A2 * vort * f_turb;
            let g = self.gamma.cells[c].clamp(0.0, 1.0);
            su[c] = (a + b) * g;
            sp[c] = (a + C_E2 * b) * g;
        }
        let g0 = grad::least_squares(m, &self.gamma);
        self.gamma.update_boundary(m, Some(&g0));
        let gg = grad::least_squares(m, &self.gamma);
        let diff: Vec<f64> = (0..n).map(|c| flow.nu_at(c) + nut[c] / SIGMA_GAMMA).collect();
        let diff_f = ops::interpolate(m, &diff);
        self.residual = solve_transport(flow, &mut self.gamma, &gg, &diff_f, &su, &sp, alpha, None, 0.0);
        for v in self.gamma.cells.iter_mut() {
            *v = v.clamp(0.0, 1.0);
        }
        let mut coupling = Coupling {
            production: vec![0.0; n],
            destruction: vec![0.0; n],
            extra: vec![0.0; n],
        };
        for c in 0..n {
            let g = self.gamma.cells[c];
            coupling.production[c] = g;
            coupling.destruction[c] = g.max(0.1);
            let on_lim = (re_v[c] / (2.2 * RE_THETA_C_LIM) - 1.0).clamp(0.0, 3.0);
            let s = s2[c].max(0.0).sqrt();
            let vort = w2[c].max(0.0).sqrt();
            let nu = flow.nu_at(c);
            coupling.extra[c] =
                5.0 * C_K * (g - 0.2).max(0.0) * (1.0 - g) * on_lim * (3.0 * C_SEP * nu - nut[c]).max(0.0) * s * vort;
        }
        coupling
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_onset_correlation() {
        // zero pressure gradient (λ = 0): Re_θc = 100 + 1000 e^(−Tu)
        assert!((re_theta_c(0.0, 0.0) - 1100.0).abs() < 1e-9);
        assert!((re_theta_c(1.0, 0.0) - (100.0 + 1000.0 * (-1.0f64).exp())).abs() < 1e-9);
        // an adverse pressure gradient (λ < 0) and a favourable one (λ > 0) both scale Tu_L,
        // within their limits
        assert!((f_pg(-0.1) - 1.734).abs() < 1e-12);
        assert!((f_pg(-1.0) - 3.0).abs() < 1e-12);
        assert!((f_pg(0.02) - (1.0 + 14.68 * 0.02)).abs() < 1e-12);
        assert!((f_pg(1.0) - 1.5).abs() < 1e-12);
        assert!((f_pg(0.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn f3_keeps_a_laminar_layer_in_the_k_omega_branch() {
        let nu = 1.5e-5;
        assert!(f3(1e-3, 1e-6, nu) > 0.999);
        assert!(f3(1e-2, 1.0, nu) < 1e-6);
    }
}
