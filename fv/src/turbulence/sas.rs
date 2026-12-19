// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scale-adaptive simulation (SST-SAS; Menter & Egorov 2010): the k-ω SST model with one more
//! source in its ω equation, Q_SAS, which compares the model's turbulence length scale with
//! the von Kármán length of the resolved velocity field. In a steady boundary layer the second
//! derivative of the velocity is that of the log law and Q_SAS vanishes: the model is SST. In
//! a transient run where the flow becomes unsteady on its own (behind bluff bodies, in massive
//! separation, in jets and mixing layers) the resolved eddies shorten the von Kármán length,
//! Q_SAS raises ω, ν_t falls to what the mesh can no longer resolve, and the eddies down to the
//! mesh size survive. Unlike DES the switch depends on the flow, not on the cell size: a fine
//! mesh in an attached boundary layer leaves it RANS.
//!
//! # The source
//!
//! ```text
//! Q_SAS = max[ ζ2 κ S² (L/L_vK)² − C (2k/σ_Φ) max(|∇ω|²/ω², |∇k|²/k²), 0 ]
//! L = √k / (C_μ^(1/4) ω),   L_vK = max(κ S / |U''|, C_s √(κ ζ2 / (β/C_μ − α)) Δ)
//! |U''| = √(Σ_i (∇²u_i)²),   S = √(2 S_ij S_ij),   Δ = V^(1/3)
//! ζ2 = 3.51,   σ_Φ = 2/3,   C = 2,   C_s = 0.11,   κ = 0.41,   C_μ = β* = 0.09
//! ```
//!
//! (kinematic form, per unit density, added to the right-hand side of the ω equation). α and
//! β are the SST coefficients of the ω equation blended with F1. The lower limit of L_vK keeps
//! the model's damping of the smallest resolved eddies at that of a Smagorinsky model with
//! C_s = 0.11 at the grid limit (Egorov et al. 2010).
//!
//! In the log layer S = u_τ/(κ y), U'' = −u_τ/(κ y²), so L_vK = κ y = L; the first term is
//! ζ2 κ S² = 8.56 u_τ²/y², the second, with |∇ω|/ω = 1/y and k = u_τ²/√C_μ, 20 u_τ²/y²: Q_SAS = 0
//! and the boundary layer is that of SST.
//!
//! The Laplacian of each velocity component is the divergence of its face-normal gradient
//! (the compact form of the momentum equation's diffusion, with its non-orthogonal
//! correction and boundary values), divided by the cell volume.
//!
//! # Use
//!
//! A transient run with a time step at a Courant number of about 1 in the unsteady region and a
//! low-dissipation (bounded central) convection of momentum (an LES takes plain central
//! differencing; see `scale_resolving::convection`); in a steady run or with
//! upwind-biased convection the model stays SST. It needs an unsteady instability of the flow
//! to leave RANS (a "globally unstable" flow: wakes of bluff bodies, cavities, jets), and stays
//! RANS in mildly separated flows (a backward-facing step at low Reynolds number, a diffuser):
//! there it gives SST's answer at a transient run's cost.
//!
//! # Literature
//!
//! * F. R. Menter & Y. Egorov (2010), The scale-adaptive simulation method for unsteady
//!   turbulent flow predictions. Part 1: theory and model description, Flow Turbul. Combust.
//!   85(1), 113–138.
//! * Y. Egorov, F. R. Menter, R. Lechner & D. Cokljat (2010), The scale-adaptive simulation
//!   method for unsteady turbulent flow predictions. Part 2: application to complex flows,
//!   Flow Turbul. Combust. 85(1), 139–165.
//! * F. R. Menter (2012), Best practice: scale-resolving simulations in ANSYS CFD, ANSYS
//!   technical report (convection and time step of SAS runs).
//! * ANSYS Fluent Theory Guide, Scale-Adaptive Simulation (SAS) model (the constants).

use super::les::cell_sizes;
use super::{FlowState, BETA_STAR, KAPPA};
use crate::{ops, FvMesh, V3};
use fluidcraft_mesh::geom::dot;
use std::borrow::Cow;

/// ζ2 of the first term of Q_SAS.
pub const ZETA_2: f64 = 3.51;
/// σ_Φ of the second term.
pub const SIGMA_PHI: f64 = 2.0 / 3.0;
/// C of the second term.
pub const C: f64 = 2.0;
/// C_s of the lower limit of the von Kármán length.
pub const C_S: f64 = 0.11;
/// The largest von Kármán length shown in scenes (m); where the velocity has no second
/// derivative the length is infinite and Q_SAS's first term zero.
const L_VK_SHOWN: f64 = 1e3;

/// The SAS term of a k-ω SST model: the cell sizes and what the last update gave, for scenes.
#[derive(Clone, Debug)]
pub struct Sas {
    /// Δ = V^(1/3) of each cell (√(V / thickness) on a 2D mesh), m.
    pub delta: Vec<f64>,
    /// Q_SAS of each cell at the last update (per unit density), 1/s².
    pub source: Vec<f64>,
    /// The von Kármán length L_vK with its lower limit, m (at most 1 km).
    pub l_vk: Vec<f64>,
}

/// Q_SAS of one cell and its von Kármán length: `k`, `omega` the cell's values, `s` the strain
/// rate S, `u2` = |U''|, `grad_k2` = |∇k|²/k², `grad_w2` = |∇ω|²/ω², (`alpha`, `beta`) the
/// blended coefficients of the ω equation, `delta` the cell size.
#[allow(clippy::too_many_arguments)]
pub fn q_sas(
    k: f64,
    omega: f64,
    s: f64,
    u2: f64,
    grad_k2: f64,
    grad_w2: f64,
    alpha: f64,
    beta: f64,
    delta: f64,
) -> (f64, f64) {
    let k = k.max(0.0);
    let l = k.sqrt() / (BETA_STAR.powf(0.25) * omega.max(1e-300));
    let l_min = C_S * (KAPPA * ZETA_2 / (beta / BETA_STAR - alpha)).sqrt() * delta;
    let l_vk = if u2 > 0.0 {
        (KAPPA * s / u2).max(l_min)
    } else {
        f64::INFINITY
    };
    let first = ZETA_2 * KAPPA * s * s * (l / l_vk).powi(2);
    let second = C * 2.0 * k / SIGMA_PHI * grad_w2.max(grad_k2);
    ((first - second).max(0.0), l_vk)
}

/// |U''| = √(Σ_i (∇²u_i)²) in every cell: for each component the net face-normal gradient
/// flux (the momentum equation's diffusion with Γ = 1) over the cell volume.
pub fn velocity_laplacian(
    m: &FvMesh,
    u: &[crate::field::ScalarField; 3],
    grad_u: &[Vec<V3>],
) -> Vec<f64> {
    let ones = ops::uniform_gamma(m, 1.0);
    let vol = m.mesh.cell_volumes();
    let mut sum = vec![0.0; m.n_cells()];
    for i in 0..3 {
        let flux = ops::laplacian_flux(m, &ones, &u[i], Some(&grad_u[i]));
        // Σ_f ∇u_i·S_f over the cell's faces (S_f outward) = V ∇²u_i
        let lap = ops::divergence(m, &flux);
        for c in 0..m.n_cells() {
            let l = lap[c] / vol[c];
            sum[c] += l * l;
        }
    }
    sum.into_iter().map(f64::sqrt).collect()
}

impl Sas {
    pub fn new(m: &FvMesh) -> Sas {
        let n = m.n_cells();
        Sas {
            delta: cell_sizes(m).cube_root,
            source: vec![0.0; n],
            l_vk: vec![L_VK_SHOWN; n],
        }
    }

    /// Q_SAS of every cell from k, ω, S² = 2 S_ij S_ij and the gradients of k and ω;
    /// `coefficients(c)` gives the blended (α, β) of the ω equation in cell c.
    #[allow(clippy::too_many_arguments)]
    pub fn update(
        &mut self,
        flow: &FlowState,
        k: &[f64],
        omega: &[f64],
        s2: &[f64],
        grad_k: &[V3],
        grad_w: &[V3],
        coefficients: impl Fn(usize) -> (f64, f64),
    ) -> &[f64] {
        let u2 = velocity_laplacian(flow.m, flow.u, flow.grad_u);
        for c in 0..flow.m.n_cells() {
            let (kc, wc) = (k[c].max(1e-300), omega[c].max(1e-300));
            let (alpha, beta) = coefficients(c);
            let (q, l_vk) = q_sas(
                kc,
                wc,
                s2[c].max(0.0).sqrt(),
                u2[c],
                dot(grad_k[c], grad_k[c]) / (kc * kc),
                dot(grad_w[c], grad_w[c]) / (wc * wc),
                alpha,
                beta,
                self.delta[c],
            );
            self.source[c] = q;
            self.l_vk[c] = l_vk.min(L_VK_SHOWN);
        }
        &self.source
    }

    /// The SAS source and the von Kármán length, for scenes.
    pub fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        vec![
            ("SAS source", "1/s²", Cow::Borrowed(&self.source[..])),
            (
                "von Kármán length scale",
                "m",
                Cow::Borrowed(&self.l_vk[..]),
            ),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Bc, ScalarField};
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// SST's inner (k-ω) coefficients of the ω equation.
    const ALPHA_1: f64 = 5.0 / 9.0;
    const BETA_1: f64 = 0.075;

    /// In the log layer L = L_vK = κ y, and the second term (20 u_τ²/y²) outweighs the first
    /// (ζ2/κ u_τ²/y² = 8.56 u_τ²/y²): no source, the boundary layer stays SST.
    #[test]
    fn the_log_layer_gets_no_source() {
        let (u_tau, y) = (0.05, 0.01);
        let k = u_tau * u_tau / BETA_STAR.sqrt();
        let omega = u_tau / (BETA_STAR.sqrt() * KAPPA * y);
        let s = u_tau / (KAPPA * y);
        let u2 = u_tau / (KAPPA * y * y);
        // |∇ω|/ω = 1/y, ∇k = 0
        let (q, l_vk) = q_sas(k, omega, s, u2, 0.0, 1.0 / (y * y), ALPHA_1, BETA_1, 1e-4);
        assert_eq!(q, 0.0);
        assert!((l_vk / (KAPPA * y) - 1.0).abs() < 1e-12);
        let first = ZETA_2 * KAPPA * s * s;
        let second = C * 2.0 * k / SIGMA_PHI / (y * y);
        assert!((first / (u_tau * u_tau / (y * y)) - ZETA_2 / KAPPA).abs() < 1e-9);
        assert!((second / (u_tau * u_tau / (y * y)) - 20.0).abs() < 1e-9);
    }

    /// Resolved eddies make the von Kármán length short against the model's length L: the source
    /// rises as (L/L_vK)² until L_vK meets its lower limit C_s √(κ ζ2/(β/C_μ − α)) Δ.
    #[test]
    fn short_von_karman_lengths_raise_omega_down_to_the_limit() {
        let (k, omega, s) = (1.0f64, 10.0, 50.0);
        let l = k.sqrt() / (BETA_STAR.powf(0.25) * omega);
        let delta = 1e-3;
        let l_min = C_S * (KAPPA * ZETA_2 / (BETA_1 / BETA_STAR - ALPHA_1)).sqrt() * delta;
        assert!((l_min / delta - 0.2504).abs() < 1e-3, "{}", l_min / delta);
        let mut last = 0.0;
        for l_vk in [l, l / 2.0, l / 10.0] {
            let (q, got) = q_sas(
                k,
                omega,
                s,
                KAPPA * s / l_vk,
                0.0,
                0.0,
                ALPHA_1,
                BETA_1,
                delta,
            );
            assert!((got / l_vk - 1.0).abs() < 1e-12);
            assert!((q / (ZETA_2 * KAPPA * s * s * (l / l_vk).powi(2)) - 1.0).abs() < 1e-12);
            assert!(q > last);
            last = q;
        }
        // a far shorter length is cut at the limit
        let (q, got) = q_sas(
            k,
            omega,
            s,
            KAPPA * s / (0.01 * l_min),
            0.0,
            0.0,
            ALPHA_1,
            BETA_1,
            delta,
        );
        assert!((got / l_min - 1.0).abs() < 1e-12);
        assert!((q / (ZETA_2 * KAPPA * s * s * (l / l_min).powi(2)) - 1.0).abs() < 1e-12);
        // without curvature of the velocity profile (U'' = 0): nothing
        assert_eq!(
            q_sas(k, omega, s, 0.0, 0.0, 0.0, ALPHA_1, BETA_1, delta),
            (0.0, f64::INFINITY)
        );
    }

    /// The Laplacian of a parabolic profile u = y² is 2 in the cells away from the boundary.
    #[test]
    fn the_velocity_laplacian_of_a_parabola() {
        let mesh = BlockMesh::new_2d(4, 20, [0.0, 0.0], [1.0, 1.0], 0.1)
            .side(0, "inlet", PatchKind::Patch)
            .side(1, "outlet", PatchKind::Patch)
            .side(2, "bottom", PatchKind::Patch)
            .side(3, "top", PatchKind::Patch)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let cc = m.mesh.cell_centres().to_vec();
        let fc = m.mesh.face_centres();
        let ni = m.n_internal();
        let mut ux = ScalarField::uniform(&m, "u", 0.0, Bc::Fixed);
        for c in 0..m.n_cells() {
            ux.cells[c] = cc[c][1] * cc[c][1];
        }
        for f in ni..m.mesh.n_faces() {
            ux.boundary[f - ni] = fc[f][1] * fc[f][1];
        }
        let zero = ScalarField::uniform(&m, "u", 0.0, Bc::Fixed);
        let u = [ux, zero.clone(), zero];
        let grad_u: Vec<Vec<V3>> = (0..3)
            .map(|i| crate::grad::least_squares(&m, &u[i]))
            .collect();
        let lap = velocity_laplacian(&m, &u, &grad_u);
        for c in 0..m.n_cells() {
            if cc[c][1] > 0.1 && cc[c][1] < 0.9 {
                assert!((lap[c] - 2.0).abs() < 1e-6, "y {}: {}", cc[c][1], lap[c]);
            }
        }
    }
}
