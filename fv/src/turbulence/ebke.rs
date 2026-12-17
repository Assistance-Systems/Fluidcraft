// SPDX-License-Identifier: AGPL-3.0-or-later
//! The elliptic-blending k-ε model of Billard & Laurence (2012), "Elliptic Blending
//! K-Epsilon" in STAR-CCM+: a k-ε model that is resolved to the wall without damping functions.
//!
//! # The equations
//!
//! Besides k and ε the model carries the reduced wall-normal stress φ = v²/k (v² the normal
//! stress across the nearest wall, which the wall damps: it gives the eddy viscosity its
//! near-wall decay) and the elliptic blending coefficient α (0 at walls, 1 far from them),
//! which blends the near-wall and the homogeneous forms of the redistribution in the φ equation
//! (the elliptic blending of Manceau & Hanjalić 2002, after Durbin's elliptic relaxation):
//!
//! ```text
//! ∂k/∂t + ∇·(u k) = ∇·[(ν/2 + ν_t/σ_k) ∇k] + P − ε − E
//! ∂ε/∂t + ∇·(u ε) = ∇·[(ν/2 + ν_t/σ_ε) ∇ε] + (C_ε1 P − C_ε2 ε) / T
//! ∂φ/∂t + ∇·(u φ) = ∇·[(ν/2 + ν_t/σ_φ) ∇φ] − (φ/k) P + (1 − α³) f_w + α³ f_h
//!               α = 1 + ∇·(L² ∇α)
//!
//! f_w = −φ ε / (2k)                                (the wall limit of the redistribution)
//! f_h = −(C1 − 1 + C2 P/ε) (φ − 2/3) / T           (return to isotropy and isotropization of
//!                                                   production, the homogeneous form)
//! E   = 2 C_k (1 − α)³ ν ν_t (k/ε) |(n·∇)(2 S n)|²,   n = ∇α / |∇α|
//! ν_t = C_μ φ k min(T, C_lim / (√3 C_μ φ S))
//! T   = √((k/ε)² + C_T² ν/ε),   L = C_L √(k³/ε² + C_η² √(ν³/ε))
//! P   = ν_t S²,   S = √(2 S_ij S_ij)
//! ```
//!
//! C_μ = 0.22, C_ε1 = 1.44, C_ε2 = 1.83, C1 = 1.7, C2 = 0.9, C_k = 2.3, C_L = 0.164,
//! C_η = 75, C_T = 4, C_lim = 1, σ_k = 1, σ_ε = 1.5, σ_φ = 1 (the STAR-CCM+ guide's table for
//! its standard variant, Billard & Laurence's values).
//!
//! T is the turbulent time scale k/ε, bounded below by the Kolmogorov scale near the wall where
//! k → 0, and L the length scale of the blending (C_L times the turbulence's, bounded below by
//! the Kolmogorov length). E carries the second derivative of the mean velocity, (∂²U/∂y²)² in
//! a boundary layer, as Jones & Launder's (1972) extra term does; here it is a sink of k that
//! slows the growth of the turbulence in the buffer layer, active only near walls (where
//! α < 1). The eddy viscosity's time scale is
//! limited where the strain is large (Durbin 1996), so that a stagnation point does not
//! overproduce k. In the log layer α = 1 and P = ε; the φ equation then gives
//! φ = (2/3)(C1 + C2 − 1)/(C1 + C2) = 0.41, so that C_μ φ = 0.090 is the C_μ of the standard
//! model, and κ² = σ_ε (C_ε2 − C_ε1) √(C_μ φ) gives κ = 0.42.
//!
//! The molecular diffusion of all three equations is ν/2: the dissipation the model carries is
//! the modified ε − (ν/2) ∇²k, whose molecular diffusion in the k equation is halved, and the
//! same is done in the ε and φ equations (Billard & Laurence 2012; the STAR-CCM+ guide writes
//! μ/2 in all three). Away from walls it is ε.
//!
//! # Walls
//!
//! The model resolves the viscous sublayer: first cell at y+ ≈ 1 ("low y+"); it runs with that
//! wall treatment whatever is asked ([`super::Turbulence::new`]). On walls k = 0, φ = 0, α = 0
//! and ε = ν k_P / y_P² on each wall face (k_P the wall cell's k at distance y_P from the wall):
//! with k = a y² next to a wall the modified dissipation's wall value is (ν/2) ∂²k/∂y² = ν a.
//! Inflow (and the start): φ = 2/3, isotropic turbulence; ε from the inflow's k and ω so that
//! the eddy viscosity C_μ φ k²/ε is k/ω, the viscosity ratio the case asks for.
//!
//! # Numerics
//!
//! Each update solves α (a Helmholtz equation, conjugate gradients, with the length scale of
//! the last fields), then k, ε and φ in turn with bounded convection ([`super::solve_transport`],
//! the numerics' scheme), the sinks implicit, and last ν_t. φ is kept below 2 (v² ≤ 2k).
//!
//! # Choices made where the sources differ
//!
//! * E is a sink of k, as Billard & Laurence introduce it ("the second derivative of mean
//!   velocity is reintroduced as an extra sink term", their abstract), with the factor 2 C_k of
//!   Tunstall et al.'s (2014) statement of the model. The STAR-CCM+ guide moves E into the ε
//!   equation (as a source C_k (1 − α)³ ν ν_t |∇·(2 S n n)|²) "for stability"; Tunstall et al.
//!   write their 2 C_k term there too. In a 1-D channel at Re_τ = 395 (checked with a second,
//!   independent 1-D solver) the ε-equation placements give C_f 30–50 % above Dean's
//!   correlation and a log-law intercept of 1.3–2.5 with these coefficients; the sink of k
//!   gives C_f within 2 % and an intercept of 5.0 (fv/tests/ebke.rs).
//! * The ε equation divides by T, as Billard & Laurence do and the elliptic relaxation models
//!   before them; the STAR-CCM+ guide writes k/ε there, which makes the sink ε²/k singular at
//!   the wall where k → 0.
//! * Billard & Laurence's correction of the length scale where there is no production, C_ε2
//!   lowered towards 1 where the turbulent transport of k is large against ε (STAR-CCM+'s
//!   optional free-stream modification), is not built: C_ε2* = C_ε2. STAR-CCM+'s ambient
//!   sources (k₀, ε₀) and compressibility term are not included either.
//! * The second derivative is (n·∇)(2 S n), the derivative along n of the traction 2 S n on the
//!   α isolines: ∂²U/∂y² in a boundary layer, as Tunstall et al.'s ∂²u_i/∂x_j∂x_k and the
//!   STAR-CCM+ guide's ∇·(2 S n n) are; the term (2 S n)(∇·n) of the curvature of the
//!   isolines, zero at plane walls, is dropped.
//! * The φ equation has no cross-diffusion term (2/k)(ν_t/σ_k) ∇k·∇φ: the STAR-CCM+ guide
//!   drops it for robustness.
//! * The all-y+ wall treatment STAR-CCM+ offers for this model is not built.
//!
//! # Literature
//!
//! * F. Billard & D. Laurence (2012), A robust k–ε–v²/k elliptic blending turbulence model
//!   applied to near-wall, separated and buoyant flows, Int. J. Heat Fluid Flow 33, 45–58.
//! * R. Manceau & K. Hanjalić (2002), Elliptic blending model: a new near-wall Reynolds-stress
//!   turbulence closure, Phys. Fluids 14(2), 744–754.
//! * P. A. Durbin (1991), Near-wall turbulence closure modeling without "damping functions",
//!   Theor. Comput. Fluid Dyn. 3, 1–13; P. A. Durbin (1996), On the k-ε stagnation point
//!   anomaly, Int. J. Heat Fluid Flow 17, 89–90.
//! * D. R. Laurence, J. C. Uribe & S. V. Utyuzhnikov (2004), A robust formulation of the v2–f
//!   model, Flow Turbul. Combust. 73, 169–185 (the φ = v²/k form).
//! * W. P. Jones & B. E. Launder (1972), The prediction of laminarization with a two-equation
//!   model of turbulence, Int. J. Heat Mass Transfer 15, 301–314 (the E term).
//! * R. Tunstall, D. Laurence, R. Prosser & A. Skillen (2014), RANS studies of a T-junction: a
//!   comparison of turbulence models on low y+ meshes, 10th International ERCOFTAC Symposium on
//!   Engineering Turbulence Modelling and Measurements (ETMM10), Marbella (the model's
//!   equations and coefficients, as Billard & Laurence's group states them).
//! * Simcenter STAR-CCM+ User Guide, theory: Elliptic Blending K-Epsilon model (equations and
//!   the table of coefficients).

use super::{solve_transport, FlowState, Inflow, Model, RansModel, TurbBc};
use crate::field::{Bc, ScalarField};
use crate::solve::{self, Controls};
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};
use std::borrow::Cow;

/// C_μ of the eddy viscosity C_μ φ k T.
pub const C_MU: f64 = 0.22;
pub const C_EPS1: f64 = 1.44;
pub const C_EPS2: f64 = 1.83;
/// C1 and C2 of the homogeneous redistribution f_h.
pub const C1: f64 = 1.7;
pub const C2: f64 = 0.9;
/// Coefficient of the near-wall sink E of the k equation, E = 2 C_k (1 − α)³ ν ν_t (k/ε) |∂²U/∂n²|².
pub const C_K: f64 = 2.3;
/// C_L and C_η of the blending length L.
pub const C_L: f64 = 0.164;
pub const C_ETA: f64 = 75.0;
/// C_T of the Kolmogorov bound of the time scale T.
pub const C_T: f64 = 4.0;
/// The coefficient of the realizability limit of the eddy viscosity's time scale (STAR-CCM+'s
/// C_T).
pub const C_LIM: f64 = 1.0;
pub const SIGMA_K: f64 = 1.0;
pub const SIGMA_EPS: f64 = 1.5;
pub const SIGMA_PHI: f64 = 1.0;
/// φ = v²/k of isotropic turbulence, the free stream's.
pub const PHI_ISOTROPIC: f64 = 2.0 / 3.0;
/// The largest φ (v² ≤ 2k).
pub const PHI_MAX: f64 = 2.0;
const K_FLOOR: f64 = 1e-16;
const EPS_FLOOR: f64 = 1e-20;
const PHI_FLOOR: f64 = 1e-12;

/// T = √((k/ε)² + C_T² ν/ε), s.
pub fn time_scale(k: f64, eps: f64, nu: f64) -> f64 {
    let (k, e) = (k.max(0.0), eps.max(EPS_FLOOR));
    ((k / e).powi(2) + C_T * C_T * nu / e).sqrt()
}

/// L = C_L √(k³/ε² + C_η² √(ν³/ε)), m.
pub fn length_scale(k: f64, eps: f64, nu: f64) -> f64 {
    let (k, e) = (k.max(0.0), eps.max(EPS_FLOOR));
    C_L * (k * k * k / (e * e) + C_ETA * C_ETA * (nu * nu * nu / e).sqrt()).sqrt()
}

/// ν_t = C_μ φ k min(T, C_lim / (√3 C_μ φ S)), m²/s, with the strain rate `s` = √(2 S_ij S_ij).
pub fn eddy_viscosity(k: f64, eps: f64, phi: f64, s: f64, nu: f64) -> f64 {
    let (k, phi) = (k.max(0.0), phi.max(0.0));
    let t = time_scale(k, eps, nu);
    let limit = C_LIM / (3f64.sqrt() * C_MU * phi * s);
    C_MU * phi * k * if limit < t { limit } else { t }
}

/// ε of an inflow (or of the start) with the turbulence `t` in a fluid of kinematic viscosity
/// `nu`: the ε at which the eddy viscosity of isotropic turbulence (φ = 2/3, no strain),
/// C_μ φ k T, is the inflow's k/ω, the viscosity ratio the case asks for. With
/// T = √((k/ε)² + C_T² ν/ε) that is a quadratic equation in 1/ε; ε = C_μ φ k ω where the
/// turbulence Reynolds number is high.
pub fn inflow_epsilon(t: Inflow, nu: f64) -> f64 {
    let k = t.k.max(K_FLOOR);
    let nut = k / t.omega.max(1e-300);
    let c = C_MU * PHI_ISOTROPIC;
    // a x² + b x = ν_t², x = 1/ε
    let a = (c * k * k).powi(2);
    let b = (c * k * C_T).powi(2) * nu;
    let x = 2.0 * nut * nut / (b + (b * b + 4.0 * a * nut * nut).sqrt());
    (1.0 / x).max(EPS_FLOOR)
}

/// φ of an inflow: 2/3, isotropic turbulence.
pub fn inflow_phi(_t: Inflow, _nu: f64) -> f64 {
    PHI_ISOTROPIC
}

/// The elliptic-blending k-ε model.
pub struct EllipticBlending {
    pub k: ScalarField,
    /// The modified dissipation ε − (ν/2) ∇²k (ε away from walls), m²/s³.
    pub epsilon: ScalarField,
    /// The reduced wall-normal stress φ = v²/k.
    pub phi: ScalarField,
    /// The elliptic blending coefficient α, 0 on walls and 1 far from them (named
    /// "elliptic_blending").
    pub blending: ScalarField,
    /// Eddy viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    /// Under-relaxation of the k, ε and φ equations.
    pub relax: f64,
    /// Initial residuals of the last k, ε, φ and α solves.
    pub residuals: [f64; 4],
}

impl EllipticBlending {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field (k from it,
    /// ε = [`inflow_epsilon`], φ = 2/3, α = 1). `nu` is the kinematic viscosity, m²/s.
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow, nu: f64) -> EllipticBlending {
        let k0 = start.k.max(K_FLOOR);
        let e0 = inflow_epsilon(start, nu);
        let mut k = ScalarField::uniform(m, "k", k0, Bc::ZeroGradient);
        let mut epsilon = ScalarField::uniform(m, "epsilon", e0, Bc::ZeroGradient);
        let mut phi = ScalarField::uniform(m, "phi", PHI_ISOTROPIC, Bc::ZeroGradient);
        let mut blending = ScalarField::uniform(m, "elliptic_blending", 1.0, Bc::ZeroGradient);
        let ni = m.n_internal();
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            match *bc {
                TurbBc::Wall => {
                    for f in [&mut k, &mut epsilon, &mut phi, &mut blending] {
                        f.bcs[p] = Bc::Fixed;
                    }
                    for f in patch.faces() {
                        k.boundary[f - ni] = 0.0;
                        phi.boundary[f - ni] = 0.0;
                        blending.boundary[f - ni] = 0.0;
                    }
                }
                TurbBc::Inlet(t) => {
                    for f in [&mut k, &mut epsilon, &mut phi] {
                        f.bcs[p] = Bc::Fixed;
                    }
                    for f in patch.faces() {
                        k.boundary[f - ni] = t.k.max(K_FLOOR);
                        epsilon.boundary[f - ni] = inflow_epsilon(t, nu);
                        phi.boundary[f - ni] = PHI_ISOTROPIC;
                    }
                }
                TurbBc::ZeroGradient | TurbBc::Empty => {}
            }
        }
        let n = m.n_cells();
        EllipticBlending {
            k,
            epsilon,
            phi,
            blending,
            nut: vec![eddy_viscosity(k0, e0, PHI_ISOTROPIC, 0.0, nu); n],
            relax: 0.7,
            residuals: [0.0; 4],
        }
    }
}

/// Solve α − ∇·(L² ∇α) = 1 for the blending coefficient `alpha` (its boundary conditions: 0 on
/// walls, zero gradient elsewhere), `l2` the square of the length scale L in each cell; α is
/// kept in [0, 1]. Returns the initial residual.
pub fn solve_blending(m: &FvMesh, alpha: &mut ScalarField, l2: &[f64]) -> f64 {
    let vol = m.mesh.cell_volumes();
    let g0 = grad::least_squares(m, alpha);
    alpha.update_boundary(m, Some(&g0));
    let g = grad::least_squares(m, alpha);
    let l2f = ops::interpolate(m, l2);
    let mut a = ops::laplacian(m, &l2f, alpha, Some(&g));
    for c in 0..m.n_cells() {
        a.diag[c] += vol[c];
        a.source[c] += vol[c];
    }
    let ctl = Controls {
        tolerance: 1e-12,
        rel_tol: 1e-3,
        max_iter: 500,
    };
    let r = solve::pcg(&a, m, &mut alpha.cells, &ctl).initial_residual;
    for v in alpha.cells.iter_mut() {
        *v = v.clamp(0.0, 1.0);
    }
    let g1 = grad::least_squares(m, alpha);
    alpha.update_boundary(m, Some(&g1));
    r
}

/// |(n·∇)(2 S n)|² in every cell, n = ∇α/|∇α| the direction away from the nearest wall
/// (`grad_alpha` the gradient of α): (∂²U/∂y²)² in a boundary layer, the square in E.
fn normal_second_derivative_squared(flow: &FlowState, grad_alpha: &[V3]) -> Vec<f64> {
    let m = flow.m;
    let n = m.n_cells();
    let g = flow.grad_u;
    let normal: Vec<V3> = grad_alpha
        .iter()
        .map(|ga| {
            let a = norm(*ga);
            if a > 0.0 && a.is_finite() {
                [ga[0] / a, ga[1] / a, ga[2] / a]
            } else {
                [0.0; 3]
            }
        })
        .collect();
    let mut w = [0, 1, 2].map(|_| ScalarField::uniform(m, "2Sn", 0.0, Bc::ZeroGradient));
    for c in 0..n {
        for (i, wi) in w.iter_mut().enumerate() {
            wi.cells[c] = (0..3)
                .map(|j| (g[i][c][j] + g[j][c][i]) * normal[c][j])
                .sum();
        }
    }
    let gw: Vec<Vec<V3>> = w
        .iter_mut()
        .map(|f| {
            f.update_boundary(m, None);
            grad::least_squares(m, f)
        })
        .collect();
    (0..n)
        .map(|c| (0..3).map(|i| dot(gw[i][c], normal[c]).powi(2)).sum())
        .collect()
}

impl RansModel for EllipticBlending {
    fn model(&self) -> Model {
        Model::EllipticBlendingKEpsilon
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let nu = |c: usize| flow.nu_at(c);
        let n = m.n_cells();
        let ni = m.n_internal();
        let s2 = flow.strain_rate_squared();
        // production with the eddy viscosity of the last update
        let prod: Vec<f64> = (0..n).map(|c| self.nut[c] * s2[c]).collect();

        // α, with the length scale of the last fields
        let l2: Vec<f64> = (0..n)
            .map(|c| length_scale(self.k.cells[c], self.epsilon.cells[c], nu(c)).powi(2))
            .collect();
        let ra = solve_blending(m, &mut self.blending, &l2);
        let alpha = &self.blending.cells;
        let d2 = normal_second_derivative_squared(flow, &grad::least_squares(m, &self.blending));

        // k: production P; dissipation ε and the near-wall sink E, both linearised in k
        let gk0 = grad::least_squares(m, &self.k);
        self.k.update_boundary(m, Some(&gk0));
        let gk = grad::least_squares(m, &self.k);
        let gam_k: Vec<f64> = (0..n).map(|c| 0.5 * nu(c) + self.nut[c] / SIGMA_K).collect();
        let gam_kf = ops::interpolate(m, &gam_k);
        let sp_k: Vec<f64> = (0..n)
            .map(|c| {
                let (k, e) = (
                    self.k.cells[c].max(K_FLOOR),
                    self.epsilon.cells[c].max(EPS_FLOOR),
                );
                // E/k = 2 C_k (1 − α)³ ν ν_t |∂²U/∂n²|² / ε
                let near = (1.0 - alpha[c]).powi(3);
                e / k + 2.0 * C_K * near * nu(c) * self.nut[c] * d2[c] / e
            })
            .collect();
        let rk = solve_transport(
            flow,
            &mut self.k,
            &gk,
            &gam_kf,
            &prod,
            &sp_k,
            self.relax,
            None,
            K_FLOOR,
        );

        // ε: the wall value ν k_P / y_P² from the new k; source C_ε1 P/T, sink C_ε2 ε/T
        for (i, w) in flow.wall.faces.iter().enumerate() {
            self.epsilon.boundary[w.face - ni] =
                (flow.nu_wall(i) * self.k.cells[w.cell] / (w.d * w.d)).max(EPS_FLOOR);
        }
        let mut su_e = vec![0.0; n];
        let mut sp_e = vec![0.0; n];
        for c in 0..n {
            let t = time_scale(self.k.cells[c], self.epsilon.cells[c], nu(c));
            su_e[c] = C_EPS1 * prod[c] / t;
            sp_e[c] = C_EPS2 / t;
        }
        let ge0 = grad::least_squares(m, &self.epsilon);
        self.epsilon.update_boundary(m, Some(&ge0));
        let ge = grad::least_squares(m, &self.epsilon);
        let gam_e: Vec<f64> = (0..n).map(|c| 0.5 * nu(c) + self.nut[c] / SIGMA_EPS).collect();
        let gam_ef = ops::interpolate(m, &gam_e);
        let re = solve_transport(
            flow,
            &mut self.epsilon,
            &ge,
            &gam_ef,
            &su_e,
            &sp_e,
            self.relax,
            None,
            EPS_FLOOR,
        );

        // φ: −(φ/k) P + (1 − α³) f_w + α³ f_h, all implicit in φ but the 2/3 of f_h
        let mut su_p = vec![0.0; n];
        let mut sp_p = vec![0.0; n];
        for c in 0..n {
            let (k, e) = (
                self.k.cells[c].max(K_FLOOR),
                self.epsilon.cells[c].max(EPS_FLOOR),
            );
            let t = time_scale(k, e, nu(c));
            let a3 = alpha[c].powi(3);
            let homogeneous = (C1 - 1.0 + C2 * prod[c] / e) / t;
            su_p[c] = a3 * homogeneous * PHI_ISOTROPIC;
            sp_p[c] = prod[c] / k + (1.0 - a3) * 0.5 * e / k + a3 * homogeneous;
        }
        let gp0 = grad::least_squares(m, &self.phi);
        self.phi.update_boundary(m, Some(&gp0));
        let gp = grad::least_squares(m, &self.phi);
        let gam_p: Vec<f64> = (0..n).map(|c| 0.5 * nu(c) + self.nut[c] / SIGMA_PHI).collect();
        let gam_pf = ops::interpolate(m, &gam_p);
        let rp = solve_transport(
            flow,
            &mut self.phi,
            &gp,
            &gam_pf,
            &su_p,
            &sp_p,
            self.relax,
            None,
            PHI_FLOOR,
        );
        for v in self.phi.cells.iter_mut() {
            *v = v.min(PHI_MAX);
        }

        // eddy viscosity
        for c in 0..n {
            self.nut[c] = eddy_viscosity(
                self.k.cells[c],
                self.epsilon.cells[c],
                self.phi.cells[c],
                s2[c].max(0.0).sqrt(),
                nu(c),
            );
        }
        self.residuals = [rk, re, rp, ra];
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn residuals(&self) -> [f64; 2] {
        [self.residuals[0], self.residuals[1]]
    }

    fn equation_residuals(&self) -> Vec<(&str, f64)> {
        self.fields()
            .into_iter()
            .zip(self.residuals)
            .map(|(f, r)| (f.name.as_str(), r))
            .collect()
    }

    fn fields(&self) -> Vec<&ScalarField> {
        vec![&self.k, &self.epsilon, &self.phi, &self.blending]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![
            &mut self.k,
            &mut self.epsilon,
            &mut self.phi,
            &mut self.blending,
        ]
    }

    fn k(&self) -> Option<&[f64]> {
        Some(&self.k.cells)
    }

    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Borrowed(&self.epsilon.cells))
    }

    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        vec![
            (
                "Reduced wall-normal stress",
                "",
                Cow::Borrowed(&self.phi.cells),
            ),
            (
                "Elliptic blending factor",
                "",
                Cow::Borrowed(&self.blending.cells),
            ),
        ]
    }

    fn set_relaxation(&mut self, alpha: f64) {
        self.relax = alpha;
    }

    fn relaxation(&self) -> Option<f64> {
        Some(self.relax)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;

    /// The time and length scales: the turbulence's far from walls, Kolmogorov's where k → 0.
    #[test]
    fn time_and_length_scales_meet_kolmogorov_at_the_wall() {
        let (k, e, nu) = (0.5, 0.2, 1e-5);
        let t = time_scale(k, e, nu);
        assert!((t - ((k / e).powi(2) + 16.0 * nu / e).sqrt()).abs() < 1e-14);
        assert!((t / (k / e) - 1.0).abs() < 1e-3);
        let l = length_scale(k, e, nu);
        let want = 0.164 * (k.powi(3) / (e * e) + 75.0 * 75.0 * (nu.powi(3) / e).sqrt()).sqrt();
        assert!((l - want).abs() < 1e-14);
        // at the wall: T = 4 √(ν/ε), L = C_L C_η (ν³/ε)^(1/4)
        assert!((time_scale(0.0, e, nu) - 4.0 * (nu / e).sqrt()).abs() < 1e-14);
        assert!(
            (length_scale(0.0, e, nu) - 0.164 * 75.0 * (nu.powi(3) / e).powf(0.25)).abs() < 1e-14
        );
    }

    /// ν_t = C_μ φ k T in weak strain, k/(√3 S) (whatever φ) where the strain limit bites; the
    /// inflow's ε gives isotropic turbulence the viscosity ratio asked for.
    #[test]
    fn eddy_viscosity_with_its_realizability_limit() {
        let (k, e, nu) = (1.0, 1.0, 1e-6);
        let weak = eddy_viscosity(k, e, 0.4, 0.1, nu);
        assert!((weak - 0.22 * 0.4 * time_scale(k, e, nu)).abs() < 1e-12);
        let s = 100.0;
        for phi in [0.3, 0.6] {
            let strong = eddy_viscosity(k, e, phi, s, nu);
            assert!((strong - k / (3f64.sqrt() * s)).abs() < 1e-12, "{strong}");
        }
        // a low turbulence Reynolds number (ν_t/ν = 10, k²/(νε) = 61), where T is 11 % above
        // k/ε, and a high one, where ε = C_μ (2/3) k ω
        for ratio in [10.0, 1e4] {
            let inflow = Inflow::from_intensity(10.0, 0.05, ratio, 1.5e-5);
            let e = inflow_epsilon(inflow, 1.5e-5);
            let nut = eddy_viscosity(inflow.k, e, PHI_ISOTROPIC, 0.0, 1.5e-5);
            assert!(
                (nut / inflow.nut() - 1.0).abs() < 1e-9,
                "{nut} {}",
                inflow.nut()
            );
        }
        let inflow = Inflow::from_intensity(10.0, 0.05, 1e4, 1.5e-5);
        let high = C_MU * PHI_ISOTROPIC * inflow.k * inflow.omega;
        assert!((inflow_epsilon(inflow, 1.5e-5) / high - 1.0).abs() < 1e-3);
    }

    /// The log layer (α = 1, P = ε, T = k/ε, no transport): the φ equation's sources vanish at
    /// φ = (2/3)(C1 + C2 − 1)/(C1 + C2), where C_μ φ is the standard 0.09, and κ from the ε
    /// equation is 0.42.
    #[test]
    fn the_log_layer_has_the_standard_c_mu() {
        let phi = PHI_ISOTROPIC * (C1 + C2 - 1.0) / (C1 + C2);
        // sources per ε/k: −φ (P/ε) − (C1 − 1 + C2)(φ − 2/3)
        let sources = -phi - (C1 - 1.0 + C2) * (phi - PHI_ISOTROPIC);
        assert!(sources.abs() < 1e-14);
        assert!((C_MU * phi - 0.0903).abs() < 1e-3, "{}", C_MU * phi);
        let kappa = (SIGMA_EPS * (C_EPS2 - C_EPS1) * (C_MU * phi).sqrt()).sqrt();
        assert!((kappa - 0.419).abs() < 2e-3, "{kappa}");
    }

    /// α − ∇·(L² ∇α) = 1 with α = 0 at a wall and a uniform L: α = 1 − exp(−y/L) away from the
    /// far boundary.
    #[test]
    fn the_blending_coefficient_grows_from_the_wall_as_the_exact_solution() {
        let ny = 200;
        let mesh = BlockMesh::new_2d(1, ny, [0.0, 0.0], [0.1, 1.0], 0.1)
            .side(0, "left", PatchKind::Symmetry)
            .side(1, "right", PatchKind::Symmetry)
            .side(2, "wall", PatchKind::Wall)
            .side(3, "top", PatchKind::Symmetry)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let bcs: Vec<TurbBc> = m
            .mesh
            .patches()
            .iter()
            .map(|p| match p.kind {
                PatchKind::Wall => TurbBc::Wall,
                PatchKind::Empty => TurbBc::Empty,
                _ => TurbBc::ZeroGradient,
            })
            .collect();
        let start = Inflow {
            k: 1e-2,
            omega: 1.0,
        };
        let mut eb = EllipticBlending::new(&m, &bcs, start, 1e-5);
        let l = 0.05;
        let l2 = vec![l * l; m.n_cells()];
        for _ in 0..5 {
            solve_blending(&m, &mut eb.blending, &l2);
        }
        let cc = m.mesh.cell_centres();
        for (c, x) in cc.iter().enumerate() {
            let y = x[1];
            if y < 0.5 {
                let exact = 1.0 - (-y / l).exp();
                assert!(
                    (eb.blending.cells[c] - exact).abs() < 2e-3,
                    "y {y}: α {} against {exact}",
                    eb.blending.cells[c]
                );
            }
        }
    }
}
