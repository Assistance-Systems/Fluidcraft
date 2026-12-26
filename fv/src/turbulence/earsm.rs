// SPDX-License-Identifier: AGPL-3.0-or-later
//! The explicit algebraic Reynolds stress model (EARSM) of Hellsten (2005): the k-ω model of
//! Hellsten with the anisotropy of Wallin & Johansson (2000). The Reynolds stresses are an
//! explicit function of the velocity gradient and the turbulence time scale, the exact
//! solution of the weak-equilibrium form of a Reynolds stress transport model, so they differ
//! between the normal directions as measured and follow rotation and streamline curvature at
//! the cost of a two-equation model: the secondary flows of the second kind in the corners of
//! ducts, the swirl of vortices and the effect of system rotation that a linear eddy-viscosity
//! model misses.
//!
//! # Anisotropy (Wallin & Johansson 2000)
//!
//! With the turbulence time scale τ = 1/(β* ω), the normalised trace-free strain and rotation
//! rates S = τ (S_ij − ⅓ S_kk δ_ij), W = τ W_ij and their invariants II_S = tr S²,
//! II_W = tr W², IV = tr(S W²), the anisotropy a_ij = R_ij/k − ⅔ δ_ij is
//!
//! ```text
//! a = β1 S + β3 (W² − ⅓ II_W I) + β4 (SW − WS) + β6 (SW² + W²S − ⅔ IV I) + β9 (WSW² − W²SW)
//! Q = (5/6)(N² − 2 II_W)(2N² − II_W)
//! β1 = −N (2N² − 7 II_W)/Q,  β3 = −12 IV/(N Q),  β4 = −2 (N² − 2 II_W)/Q,
//! β6 = −6 N/Q,  β9 = 6/Q
//! ```
//!
//! the exact solution of N a = −(6/5) S + (a W − W a), the algebraic form of the
//! (recalibrated) LRR pressure–strain model with C2 = 5/9. N = C1' + (9/4) P/ε is the
//! production-to-dissipation ratio made self-consistent: in two-dimensional mean flows it is
//! the root of a cubic, which the model takes in three dimensions too,
//!
//! ```text
//! P1 = (C1'²/27 + (9/20) II_S − (2/3) II_W) C1',  P2 = P1² − (C1'²/9 + (9/10) II_S + (2/3) II_W)³
//! N = C1'/3 + (P1 + √P2)^⅓ + sign(P1 − √P2)|P1 − √P2|^⅓              (P2 ≥ 0)
//! N = C1'/3 + 2 (P1² − P2)^⅙ cos(⅓ arccos(P1/√(P1² − P2)))           (P2 < 0)
//! ```
//!
//! with C1' = 9/5 + (9/4) C_diff max(1 + β1,eq II_S, 0), β1,eq = −(6/5) N_eq/(N_eq² − 2 II_W),
//! N_eq = 81/20, C_diff = 2.2: Hellsten's correction for weak shear, where the diffusion the
//! algebraic approximation leaves out matters (P/ε well below 1, the outer part of a boundary
//! layer).
//!
//! # Stress and momentum (Hellsten 2005)
//!
//! The linear part of the anisotropy is an eddy viscosity, the rest the extra anisotropy:
//!
//! ```text
//! R_ij = ⅔ k δ_ij − 2 ν_t S*_ij + k a^ex_ij,   ν_t = C_μ k τ,   C_μ = −½ (β1 + II_W β6)
//! a^ex = β3 (W² − ⅓ II_W I) + β4 (SW − WS) + β6 (SW² + W²S − ⅔ IV I − II_W S) + β9 (WSW² − W²SW)
//! ```
//!
//! ν_t enters the momentum equation implicitly like any eddy viscosity; −k a^ex is an explicit
//! extra stress whose divergence is a force on the momentum equation, as the quadratic
//! constitutive relation's ([`super::qcr`], [`super::stress::divergence`]).
//!
//! # The k-ω model (Hellsten 2005)
//!
//! ```text
//! ∂k/∂t + ∇·(u k) = P − β* ω k + ∇·[(ν + σ_k ν_t) ∇k]
//! ∂ω/∂t + ∇·(u ω) = γ (ω/k) P − β ω² + ∇·[(ν + σ_ω ν_t) ∇ω] + (σ_d/ω) max(∇k·∇ω, 0)
//! P = −R_ij ∂u_i/∂x_j  (the full stress, not only its eddy-viscosity part)
//! ```
//!
//! Each coefficient φ is blended between an inner set φ1 and an outer set φ2,
//! φ = f_mix φ1 + (1 − f_mix) φ2, with f_mix = tanh(1.5 Γ⁴), Γ = min(max(Γ1, Γ2), Γ3),
//! Γ1 = √k/(β* ω y), Γ2 = 500 ν/(ω y²), Γ3 = 20 k/max(y² ∇k·∇ω/ω, 200 k_∞) (y the wall
//! distance, k_∞ the free-stream k):
//!
//! | | γ | β | σ_k | σ_ω | σ_d |
//! |---|---|---|---|---|---|
//! | inner | 0.518 | 0.0747 | 1.1 | 0.53 | 1.0 |
//! | outer | 0.44 | 0.0828 | 1.1 | 1.0 | 0.4 |
//!
//! and β* = 0.09. The model has no production limiter: the anisotropy is bounded, so the
//! production grows only linearly with the strain where the flow stagnates (C_μ falls like
//! 1/(τ S)). Choices made where the sources leave room, recorded for validation: the
//! diffusivities take σ ν_t with the model's own ν_t (the form of the TRACE user guide), τ has
//! no Kolmogorov bound, C_μ no upper limit, and C_diff = 2.2 is on (ANSYS CFX leaves it off by
//! default).
//!
//! # Wall treatments
//!
//! As k-ω SST ([`super::sst`]): ω held in the wall cells at 6 ν/(β1 d²) (β1 = 0.0747, the inner
//! β) with a resolved sublayer, blended with the log-layer value u_τ/(√β* κ d) for all y+,
//! 10 times the sublayer value on the wall face; k = 0 on the wall in the sublayer, no k flux
//! into the wall in the log layer, where the production is u_τ³/(κ d). The anisotropy of a
//! wall cell takes the wall law's shear by the same weight ([`super::stress::wall_gradients`]).
//!
//! # Rotating frames
//!
//! The anisotropy follows the rotation of the flow seen from a fixed frame. In a frozen-rotor
//! zone, where the flow is steady in the turning frame, Wallin & Johansson (2000) correct the
//! rotation rate for the frame's rotation; that correction is not in yet, and the case check
//! warns.
//!
//! # Literature
//!
//! * A. Hellsten (2005), "New advanced k-ω turbulence model for high-lift aerodynamics", AIAA
//!   J. 43(9), 1857–1869.
//! * S. Wallin, A. V. Johansson (2000), "An explicit algebraic Reynolds stress model for
//!   incompressible and compressible turbulent flows", J. Fluid Mech. 403, 89–132.
//! * DLR, TRACE user guide, "Explicit Algebraic Reynolds Stress Model" (equations and constants
//!   of Hellsten's model); ANSYS CFX-Solver Theory Guide, "Explicit Algebraic Reynolds Stress
//!   Model" (the same anisotropy).

use super::qcr::M3;
use super::stress::{self, combine, ddot, mul, trace, I3};
use super::{
    solve_transport, FlowState, Inflow, Model, RansModel, StressFlow, TurbBc, WallTreatment,
    BETA_STAR, KAPPA,
};
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, FvMesh, V3};
use fluidcraft_mesh::geom::dot;
use std::borrow::Cow;
use std::sync::Arc;

/// Hellsten's weak-shear (diffusion) correction of C1'.
pub const C_DIFF: f64 = 2.2;
/// N in equilibrium shear, P/ε = 1.
pub const N_EQ: f64 = 81.0 / 20.0;
// Inner (1) and outer (2) coefficients.
const GAMMA: [f64; 2] = [0.518, 0.44];
const BETA: [f64; 2] = [0.0747, 0.0828];
const SIGMA_K: [f64; 2] = [1.1, 1.1];
const SIGMA_W: [f64; 2] = [0.53, 1.0];
const SIGMA_D: [f64; 2] = [1.0, 0.4];
/// y+ where the sublayer's u+ = y+ meets the log law.
const Y_PLUS_LAM: f64 = 11.06;

/// The algebraic anisotropy of one point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Anisotropy {
    /// a_ij = R_ij/k − ⅔ δ_ij.
    pub a: M3,
    /// The extra anisotropy a^ex beyond the eddy-viscosity part −2 C_μ S.
    pub a_ex: M3,
    /// ν_t = C_μ k τ.
    pub c_mu: f64,
    /// N, (9/4) P/ε + C1' made self-consistent.
    pub n: f64,
}

/// N of Wallin & Johansson's model with Hellsten's C1', from the invariants II_S = tr S² and
/// II_W = tr W² (≤ 0) of the normalised strain and rotation.
pub fn wj_n(ii_s: f64, ii_w: f64) -> f64 {
    let beta1_eq = -1.2 * N_EQ / (N_EQ * N_EQ - 2.0 * ii_w);
    let c1 = 1.8 + 2.25 * C_DIFF * (1.0 + beta1_eq * ii_s).max(0.0);
    let p1 = (c1 * c1 / 27.0 + 0.45 * ii_s - 2.0 / 3.0 * ii_w) * c1;
    let p2 = p1 * p1 - (c1 * c1 / 9.0 + 0.9 * ii_s + 2.0 / 3.0 * ii_w).powi(3);
    if p2 >= 0.0 {
        let r = p2.sqrt();
        c1 / 3.0 + (p1 + r).cbrt() + (p1 - r).cbrt()
    } else {
        let q = (p1 * p1 - p2).sqrt();
        c1 / 3.0 + 2.0 * q.cbrt() * ((p1 / q).clamp(-1.0, 1.0).acos() / 3.0).cos()
    }
}

/// The anisotropy for normalised trace-free strain and rotation rates `s`, `w` and a given N.
pub fn anisotropy_with(s: &M3, w: &M3, n: f64) -> Anisotropy {
    let w2 = mul(w, w);
    let ii_w = trace(&w2);
    let iv = trace(&mul(s, &w2));
    let q = 5.0 / 6.0 * (n * n - 2.0 * ii_w) * (2.0 * n * n - ii_w);
    let b1 = -n * (2.0 * n * n - 7.0 * ii_w) / q;
    let b3 = -12.0 * iv / (n * q);
    let b4 = -2.0 * (n * n - 2.0 * ii_w) / q;
    let b6 = -6.0 * n / q;
    let b9 = 6.0 / q;
    let sw = mul(s, w);
    let ws = mul(w, s);
    let t3 = combine(&[(1.0, &w2), (-ii_w / 3.0, &I3)]);
    let t4 = combine(&[(1.0, &sw), (-1.0, &ws)]);
    let t6 = combine(&[
        (1.0, &mul(s, &w2)),
        (1.0, &mul(&w2, s)),
        (-2.0 / 3.0 * iv, &I3),
        (-ii_w, s),
    ]);
    let t9 = combine(&[(1.0, &mul(&ws, &w2)), (-1.0, &mul(&w2, &sw))]);
    let a_ex = combine(&[(b3, &t3), (b4, &t4), (b6, &t6), (b9, &t9)]);
    let c_mu = -0.5 * (b1 + ii_w * b6);
    let a = combine(&[(-2.0 * c_mu, s), (1.0, &a_ex)]);
    Anisotropy { a, a_ex, c_mu, n }
}

/// The anisotropy for the velocity gradient `g` (g_ij = ∂u_i/∂x_j, 1/s) and the time scale
/// `tau` = 1/(β* ω) (s).
pub fn anisotropy(g: &M3, tau: f64) -> Anisotropy {
    let (s0, w0) = stress::strain_rotation(g);
    let s = stress::deviator(&s0).map(|row| row.map(|v| v * tau));
    let w = w0.map(|row| row.map(|v| v * tau));
    let n = wj_n(trace(&mul(&s, &s)), trace(&mul(&w, &w)));
    anisotropy_with(&s, &w, n)
}

/// What the wall treatment sets in the cells next to walls.
struct NearWall {
    /// Cells held at `omega`.
    fixed: Vec<bool>,
    omega: Vec<f64>,
    /// Weight of the log-layer form of the k equation (0 in the sublayer, 1 in the log layer).
    weight: Vec<f64>,
    /// Log-layer production u_τ³ / (κ d), m²/s³.
    production: Vec<f64>,
}

/// Hellsten's EARSM k-ω model.
pub struct Earsm {
    pub k: ScalarField,
    pub omega: ScalarField,
    /// Eddy viscosity C_μ k/(β* ω) in the cells, m²/s.
    pub nut: Vec<f64>,
    /// C_μ of each cell at the last update.
    pub c_mu: Vec<f64>,
    /// The anisotropy a_ij of each cell at the last update.
    pub a: Vec<M3>,
    /// Blending function f_mix (1 near walls, 0 in the free stream).
    pub f_mix: Vec<f64>,
    pub alpha: f64,
    /// Residuals of the last k and ω solves.
    pub residuals: [f64; 2],
    /// Free-stream k, m²/s² (the floor of Γ3 is 200 k_∞).
    pub k_inf: f64,
    /// The plants that make and break up turbulence ([`RansModel::set_canopies`]).
    pub canopies: Vec<Arc<crate::vegetation::Canopy>>,
}

impl Earsm {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field and gives the
    /// free-stream k.
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow) -> Earsm {
        let mut k = ScalarField::uniform(m, "k", start.k, Bc::ZeroGradient);
        let mut omega = ScalarField::uniform(m, "omega", start.omega, Bc::ZeroGradient);
        let ni = m.n_internal();
        let mut k_inf = start.k;
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            match *bc {
                TurbBc::Wall => {
                    k.bcs[p] = Bc::Fixed;
                    omega.bcs[p] = Bc::Fixed;
                    for f in patch.faces() {
                        k.boundary[f - ni] = 0.0;
                    }
                }
                TurbBc::Inlet(t) => {
                    k.bcs[p] = Bc::Fixed;
                    omega.bcs[p] = Bc::Fixed;
                    for f in patch.faces() {
                        k.boundary[f - ni] = t.k;
                        omega.boundary[f - ni] = t.omega;
                    }
                    k_inf = k_inf.max(t.k);
                }
                TurbBc::ZeroGradient | TurbBc::Empty => {}
            }
        }
        let n = m.n_cells();
        let c_mu = anisotropy(&[[0.0; 3]; 3], 1.0).c_mu;
        let nut = (0..n)
            .map(|c| c_mu * k.cells[c] / (BETA_STAR * omega.cells[c]))
            .collect();
        Earsm {
            k,
            omega,
            nut,
            c_mu: vec![c_mu; n],
            a: vec![[[0.0; 3]; 3]; n],
            f_mix: vec![1.0; n],
            alpha: 0.7,
            residuals: [0.0; 2],
            k_inf: k_inf.max(1e-14),
            canopies: vec![],
        }
    }

    /// ω, k and the production next to walls, as k-ω SST's ([`super::sst`]) with the inner β of
    /// this model.
    fn near_wall(&mut self, flow: &FlowState) -> NearWall {
        let n = flow.m.n_cells();
        let ni = flow.m.n_internal();
        let mut nw = NearWall {
            fixed: vec![false; n],
            omega: vec![0.0; n],
            weight: vec![0.0; n],
            production: vec![0.0; n],
        };
        for (i, w) in flow.wall.faces.iter().enumerate() {
            let c = w.cell;
            let (d, y_plus) = flow.wall.effective(i, flow.nu);
            let w_vis = 6.0 * flow.nu_wall(i) / (BETA[0] * d * d);
            let u_tau = flow.wall.u_tau[i];
            let w_log = u_tau / (BETA_STAR.sqrt() * KAPPA * d);
            let (w_cell, w_face, g) = match flow.wall.treatment_at(i) {
                WallTreatment::LowYPlus => (w_vis, 10.0 * w_vis, 0.0),
                WallTreatment::AllYPlus => (
                    w_vis.hypot(w_log),
                    (10.0 * w_vis).hypot(w_log),
                    super::sst::wall_law_weight(y_plus),
                ),
                WallTreatment::WallFunctions if y_plus >= Y_PLUS_LAM => (w_log, w_log, 1.0),
                WallTreatment::WallFunctions => (w_vis, 10.0 * w_vis, 0.0),
            };
            if w.governs(flow.y) {
                nw.omega[c] = nw.omega[c].max(w_cell);
                nw.fixed[c] = true;
                nw.weight[c] = nw.weight[c].max(g);
                nw.production[c] = nw.production[c].max(u_tau.powi(3) / (KAPPA * d));
            }
            self.omega.boundary[w.face - ni] = w_face;
            self.k.boundary[w.face - ni] = g * self.k.cells[c].max(0.0);
        }
        nw
    }

    /// The velocity gradient of every cell, with the wall law's shear in the wall cells.
    fn gradients(
        m: &FvMesh,
        u: &[ScalarField; 3],
        grad_u: &[Vec<V3>],
        wall: &super::WallState,
        y: &[f64],
        nu: f64,
    ) -> Vec<M3> {
        let mut g = stress::cell_gradients(grad_u, m.n_cells());
        stress::wall_gradients(m, u, wall, y, nu, &mut g);
        g
    }
}

impl RansModel for Earsm {
    fn model(&self) -> Model {
        Model::Earsm
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let nu = |c: usize| flow.nu_at(c);
        let n = m.n_cells();
        let wall = self.near_wall(flow);
        for c in 0..n {
            if wall.fixed[c] {
                self.omega.cells[c] = wall.omega[c];
            }
        }
        let gk0 = grad::least_squares(m, &self.k);
        self.k.update_boundary(m, Some(&gk0));
        let gw0 = grad::least_squares(m, &self.omega);
        self.omega.update_boundary(m, Some(&gw0));
        let gk = grad::least_squares(m, &self.k);
        let gw = grad::least_squares(m, &self.omega);
        let g = Earsm::gradients(m, flow.u, flow.grad_u, flow.wall, flow.y, flow.nu);

        // Blending function, and the production per unit k from the anisotropy as it stands.
        let mut f = vec![0.0; n];
        let mut p_k = vec![0.0; n];
        for c in 0..n {
            let (k, w, y) = (self.k.cells[c].max(0.0), self.omega.cells[c], flow.y[c]);
            let kw = dot(gk[c], gw[c]);
            let g1 = k.sqrt() / (BETA_STAR * w * y);
            let g2 = 500.0 * nu(c) / (w * y * y);
            let g3 = 20.0 * k / (y * y * kw / w).max(200.0 * self.k_inf);
            let gam = g1.max(g2).min(g3);
            f[c] = (1.5 * gam.powi(4)).tanh();
            let an = anisotropy(&g[c], 1.0 / (BETA_STAR * w));
            // P = −R_ij ∂u_i/∂x_j = −k a_ij S_ij (incompressible)
            p_k[c] = -ddot(&an.a, &g[c]);
        }
        let blend = |f: f64, v: [f64; 2]| f * v[0] + (1.0 - f) * v[1];
        // production, in wall cells blended with the log layer's
        let prod: Vec<f64> = (0..n)
            .map(|c| {
                let wt = wall.weight[c];
                (1.0 - wt) * self.k.cells[c].max(0.0) * p_k[c] + wt * wall.production[c]
            })
            .collect();

        // k equation; a negative production (rare: strong rotation against the strain) is
        // implicit, so k stays positive.
        let gam_k: Vec<f64> = (0..n)
            .map(|c| nu(c) + blend(f[c], SIGMA_K) * self.nut[c])
            .collect();
        let gam_kf = ops::interpolate(m, &gam_k);
        let mut su_k: Vec<f64> = prod.iter().map(|p| p.max(0.0)).collect();
        let mut sp_k: Vec<f64> = (0..n)
            .map(|c| {
                BETA_STAR * self.omega.cells[c] + (-prod[c]).max(0.0) / self.k.cells[c].max(1e-30)
            })
            .collect();
        for p in &self.canopies {
            p.add_k(flow.u, &mut su_k, &mut sp_k);
        }
        let rk = solve_transport(
            flow,
            &mut self.k,
            &gk,
            &gam_kf,
            &su_k,
            &sp_k,
            self.alpha,
            None,
            1e-16,
        );

        // ω equation: γ (ω/k) P with P/k from the anisotropy (the log layer's in wall cells,
        // which are held anyway).
        let gam_w: Vec<f64> = (0..n)
            .map(|c| nu(c) + blend(f[c], SIGMA_W) * self.nut[c])
            .collect();
        let mut gam_wf = ops::interpolate(m, &gam_w);
        super::sst::near_wall_flux(m, flow.y, &self.omega.cells, &mut gam_wf);
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        for c in 0..n {
            let w = self.omega.cells[c];
            let pw = blend(f[c], GAMMA) * p_k[c];
            let cross = blend(f[c], SIGMA_D) / w * dot(gk[c], gw[c]).max(0.0);
            su[c] = w * pw.max(0.0) + cross;
            sp[c] = blend(f[c], BETA) * w + (-pw).max(0.0);
        }
        for p in &self.canopies {
            p.add_omega(flow.u, &self.k.cells, &self.omega.cells, &mut su, &mut sp);
        }
        let rw = solve_transport(
            flow,
            &mut self.omega,
            &gw,
            &gam_wf,
            &su,
            &sp,
            self.alpha,
            Some(&wall.fixed),
            1e-10,
        );

        // Eddy viscosity and anisotropy with the new k and ω.
        for c in 0..n {
            let (k, w) = (self.k.cells[c], self.omega.cells[c]);
            let tau = 1.0 / (BETA_STAR * w);
            let an = anisotropy(&g[c], tau);
            self.c_mu[c] = an.c_mu;
            self.a[c] = an.a;
            self.nut[c] = an.c_mu * k * tau;
        }
        self.f_mix = f;
        self.residuals = [rk, rw];
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn set_canopies(&mut self, canopies: Vec<Arc<crate::vegetation::Canopy>>) -> bool {
        self.canopies = canopies;
        true
    }

    fn residuals(&self) -> [f64; 2] {
        self.residuals
    }

    fn fields(&self) -> Vec<&ScalarField> {
        vec![&self.k, &self.omega]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![&mut self.k, &mut self.omega]
    }

    fn k(&self) -> Option<&[f64]> {
        Some(&self.k.cells)
    }

    fn omega(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Borrowed(&self.omega.cells))
    }

    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Owned(
            self.k
                .cells
                .iter()
                .zip(&self.omega.cells)
                .map(|(k, w)| BETA_STAR * k * w)
                .collect(),
        ))
    }

    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        let mut v = stress::stress_fields(&self.k.cells, &self.a);
        v.push(("EARSM coefficient C_mu", "", Cow::Borrowed(&self.c_mu[..])));
        v
    }

    fn stress_force(&self, s: &StressFlow) -> Option<Vec<V3>> {
        let m = s.m;
        let grad_u: Vec<Vec<V3>> = (0..3)
            .map(|i| crate::periodic::velocity_gradient(m, s.u, i))
            .collect();
        let g = Earsm::gradients(m, s.u, &grad_u, s.wall, s.y, s.nu);
        let sym = stress::symmetry_axes(m, s.u, s.kinds);
        let mut t: Vec<M3> = (0..m.n_cells())
            .map(|c| {
                let an = anisotropy(&g[c], 1.0 / (BETA_STAR * self.omega.cells[c]));
                let r = s.density.map_or(1.0, |d| d[c]) * self.k.cells[c];
                // the turbulent stress −R_ij beyond the eddy viscosity's: −k a^ex
                an.a_ex.map(|row| row.map(|v| -r * v))
            })
            .collect();
        // the wall-normal normal stress goes into the pressure
        stress::without_wall_normal_stress(&mut t, &stress::wall_normals(m, s.y, s.kinds));
        Some(stress::divergence(m, &t, s.kinds, &sym))
    }

    fn summary(&self) -> Option<String> {
        let (lo, hi) = self
            .c_mu
            .iter()
            .fold((f64::INFINITY, 0.0f64), |(lo, hi), v| {
                (lo.min(*v), hi.max(*v))
            });
        let normal = self.a.iter().fold(0.0f64, |s, a| {
            s.max(a[0][0].abs()).max(a[1][1].abs()).max(a[2][2].abs())
        });
        Some(format!(
            "EARSM (Hellsten 2005): C_μ from {lo:.3} to {hi:.3} (0.09 in a linear model), normal-stress anisotropy up to {normal:.2}"
        ))
    }

    fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn residual_of_the_algebraic_equation(s: &M3, w: &M3, n: f64) -> f64 {
        let a = anisotropy_with(s, w, n).a;
        // N a + (6/5) S − (a W − W a) = 0
        let aw = mul(&a, w);
        let wa = mul(w, &a);
        let mut worst = 0.0f64;
        for i in 0..3 {
            for j in 0..3 {
                worst = worst.max((n * a[i][j] + 1.2 * s[i][j] - (aw[i][j] - wa[i][j])).abs());
            }
        }
        worst
    }

    /// The anisotropy is the exact solution of the algebraic stress equation of Wallin &
    /// Johansson in three dimensions, for any strain and rotation and any N, and is symmetric
    /// and trace-free.
    #[test]
    fn anisotropy_solves_the_algebraic_equation_in_3d() {
        let gs = [
            [[0.3, 1.2, -0.4], [0.7, -0.1, 0.5], [0.2, -0.9, -0.2]],
            [[0.0, 2.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            [[1.0, 0.5, 0.0], [-0.5, -0.5, 0.3], [0.1, 0.0, -0.5]],
            [[-0.4, 3.1, 1.7], [0.2, 0.9, -2.2], [1.3, 0.6, -0.5]],
        ];
        for g in gs {
            let (s0, w) = stress::strain_rotation(&g);
            let s = stress::deviator(&s0);
            for n in [1.8, 4.05, 7.3] {
                let r = residual_of_the_algebraic_equation(&s, &w, n);
                assert!(r < 1e-12, "{g:?} N {n}: {r:e}");
                let a = anisotropy_with(&s, &w, n).a;
                assert!(trace(&a).abs() < 1e-12);
                for i in 0..3 {
                    for j in 0..3 {
                        assert!((a[i][j] - a[j][i]).abs() < 1e-12);
                    }
                }
            }
        }
    }

    /// The split into the eddy viscosity and the extra anisotropy gives the same tensor.
    #[test]
    fn eddy_viscosity_and_extra_anisotropy_add_up() {
        let g = [[0.3, 1.2, -0.4], [0.7, -0.1, 0.5], [0.2, -0.9, -0.2]];
        let an = anisotropy(&g, 2.0);
        let (s0, _) = stress::strain_rotation(&g);
        let s = stress::deviator(&s0);
        for i in 0..3 {
            for j in 0..3 {
                let v = -2.0 * an.c_mu * 2.0 * s[i][j] + an.a_ex[i][j];
                assert!((v - an.a[i][j]).abs() < 1e-12);
            }
        }
    }

    /// N solves the cubic of two-dimensional mean flows: N = C1' + (9/4) P/ε with
    /// P/ε = −a_ij S_ij of the anisotropy it gives.
    #[test]
    fn n_is_self_consistent_in_plane_shear() {
        for sigma in [0.5, 2.0, 3.3868, 7.0, 30.0] {
            let g = [[0.0, sigma, 0.0], [0.0; 3], [0.0; 3]];
            let an = anisotropy(&g, 1.0);
            let (s, w) = stress::strain_rotation(&g);
            let p = -ddot(&an.a, &s);
            let ii_s = trace(&mul(&s, &s));
            let ii_w = trace(&mul(&w, &w));
            let beta1_eq = -1.2 * N_EQ / (N_EQ * N_EQ - 2.0 * ii_w);
            let c1 = 1.8 + 2.25 * C_DIFF * (1.0 + beta1_eq * ii_s).max(0.0);
            assert!(
                (an.n - (c1 + 2.25 * p)).abs() < 1e-9 * an.n,
                "σ {sigma}: N {} P/ε {p}",
                an.n
            );
        }
    }

    /// The log layer (P/ε = 1): τ dU/dy = 3.3868, N = 81/20, a12 = −0.2953, a11 = −a22 =
    /// 0.2469, a33 = 0 and C_μ = 0.0872, the values the equations of Wallin & Johansson (2000)
    /// give for plane shear in equilibrium (their 2D formulas: β1 = −6N/(5(N² − 2 II_W)),
    /// a11 = (6/5) σ²/(2(N² + σ²)), a12 = β1 σ/2).
    #[test]
    fn log_layer_anisotropy() {
        let n: f64 = 4.05;
        let sigma = (n * n / (0.6 * n - 1.0)).sqrt();
        let g = [[0.0, sigma, 0.0], [0.0; 3], [0.0; 3]];
        let an = anisotropy(&g, 1.0);
        let (s, _) = stress::strain_rotation(&g);
        assert!((an.n - 4.05).abs() < 1e-9, "N {}", an.n);
        assert!((-ddot(&an.a, &s) - 1.0).abs() < 1e-9);
        let a = an.a;
        assert!((a[0][1] + 0.29527).abs() < 1e-4, "a12 {}", a[0][1]);
        assert!(
            (a[0][0] - 0.24691).abs() < 1e-4
                && (a[1][1] + 0.24691).abs() < 1e-4
                && a[2][2].abs() < 1e-12,
            "{a:?}"
        );
        assert!((an.c_mu - 0.08718).abs() < 1e-4, "C_mu {}", an.c_mu);
        // a12 = −1/σ: the shear stress carries the production
        assert!((a[0][1] + 1.0 / sigma).abs() < 1e-9);
    }

    /// Homogeneous shear: the k and ω equations settle where P/ε = β/(γ β*) (dk/dt over k
    /// equals dω/dt over ω), 2.09 with the outer coefficients; the anisotropy there, from the
    /// model's equations: N = 1.8 + (9/4) P/ε = 6.5045, a12 = −0.2992, a11 = −a22 = 0.3215,
    /// C_μ = 0.0428 (in plane shear this model puts no anisotropy in the spanwise stress).
    #[test]
    fn homogeneous_shear_equilibrium() {
        let target = BETA[1] / (GAMMA[1] * BETA_STAR);
        let pe = |sigma: f64| {
            let g = [[0.0, sigma, 0.0], [0.0; 3], [0.0; 3]];
            let an = anisotropy(&g, 1.0);
            let (s, _) = stress::strain_rotation(&g);
            (-ddot(&an.a, &s), an)
        };
        let (mut lo, mut hi) = (0.1, 50.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if pe(mid).0 < target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (p, an) = pe(0.5 * (lo + hi));
        assert!((p - 2.0909).abs() < 1e-3);
        assert!((an.n - 6.5045).abs() < 1e-3, "N {}", an.n);
        assert!((an.a[0][1] + 0.2992).abs() < 1e-3, "{:?}", an.a);
        assert!((an.a[0][0] - 0.3215).abs() < 1e-3 && (an.a[1][1] + 0.3215).abs() < 1e-3);
        assert!((an.c_mu - 0.0428).abs() < 1e-3, "C_mu {}", an.c_mu);
    }

    /// Without strain the anisotropy vanishes and C_μ = 3/(5 C1'), with C1' = 9/5 + (9/4) C_diff.
    #[test]
    fn no_strain_no_anisotropy() {
        let an = anisotropy(&[[0.0; 3]; 3], 1.0);
        let c1 = 1.8 + 2.25 * C_DIFF;
        assert!(
            (an.n - c1).abs() < 1e-9 && (an.c_mu - 0.6 / c1).abs() < 1e-12,
            "{an:?}"
        );
        assert!(an.a.iter().flatten().all(|v| v.abs() < 1e-15));
    }

    /// Frame indifference: turning the flow turns the anisotropy with it.
    #[test]
    fn anisotropy_turns_with_the_flow() {
        let g = [[0.3, 1.2, -0.4], [0.7, -0.1, 0.5], [0.2, -0.9, -0.2]];
        let (c, s) = (0.6f64, 0.8f64);
        let q = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let qt = [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]];
        let turned = mul(&mul(&q, &g), &qt);
        let a1 = anisotropy(&g, 1.3).a;
        let a2 = anisotropy(&turned, 1.3).a;
        let a1t = mul(&mul(&q, &a1), &qt);
        for i in 0..3 {
            for j in 0..3 {
                assert!((a1t[i][j] - a2[i][j]).abs() < 1e-12);
            }
        }
    }

    /// Rotation alone (solid-body rotation) leaves the turbulence isotropic.
    #[test]
    fn pure_rotation_is_isotropic() {
        let g = [[0.0, -2.0, 0.0], [2.0, 0.0, 0.0], [0.0; 3]];
        let an = anisotropy(&g, 1.0);
        assert!(an.a.iter().flatten().all(|v| v.abs() < 1e-14), "{an:?}");
    }
}
