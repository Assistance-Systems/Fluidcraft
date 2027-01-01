// SPDX-License-Identifier: AGPL-3.0-or-later
//! Realizable k-ε turbulence model (Shih, Liou, Shabbir, Yang & Zhu 1995) with the two-layer
//! treatment of walls of STAR-CCM+'s "Realizable K-Epsilon Two-Layer" model (Rodi 1991, with
//! Wolfstein's 1969 length scales and Jongen's 1998 blending).
//!
//! # The equations
//!
//! ```text
//! ∂k/∂t + ∇·(u k) = ∇·[(ν + ν_t/σ_k) ∇k] + P − ε
//! ∂ε/∂t + ∇·(u ε) = ∇·[(ν + ν_t/σ_ε) ∇ε] + C1 S ε − C2 ε² / (k + √(ν ε))
//! ν_t = C_μ k² / ε,   P = ν_t S²,   S = √(2 S_ij S_ij)
//! C1 = max(0.43, η / (η + 5)),   η = S k / ε,   C2 = 1.9,   σ_k = 1.0,   σ_ε = 1.2
//! ```
//!
//! The ε equation is not the standard one: its source C1 S ε follows from the transport of the
//! mean-square vorticity fluctuation, and its sink has k + √(νε) in place of k, so it stays
//! finite where k vanishes at a wall. "Realizable" refers to C_μ, which is not a constant:
//!
//! ```text
//! C_μ = 1 / (A0 + A_s U* k/ε),   U* = √(S_ij S_ij + Ω_ij Ω_ij),
//! A_s = √6 cos φ,   φ = ⅓ arccos(√6 W),   W = S_ij S_jk S_ki / (S_mn S_mn)^(3/2)
//! ```
//!
//! with S_ij and Ω_ij the strain-rate and rotation tensors (W from the trace-free strain).
//! It keeps the normal stresses positive and the shear stress within the Schwarz inequality
//! at any strain rate. A0 = 4.0 as in the paper and in STAR-CCM+ (Fluent uses 4.04). In an
//! equilibrium log layer (S k/ε = 3.3, W = 0) C_μ = 0.090, the standard value; in a free stream
//! without strain it is 1/A0 = 0.25; it falls as the strain grows, which keeps ν_t from growing
//! without bound at stagnation points, where the standard k-ε model overproduces k. The
//! constants satisfy the log law: κ² = σ_ε (C2 √C_μ − C1) = 0.168 with C1 = 0.43 there.
//!
//! # Walls: two layers (AllYPlus, LowYPlus)
//!
//! The k equation is solved everywhere. Near walls, where the turbulence Reynolds number
//! Re_y = √k y / ν is low (y the wall distance), ε and ν_t come from k and y instead
//! (Wolfstein's one-equation model, the two-layer approach of Rodi 1991):
//!
//! ```text
//! ε = k^(3/2) / l_ε,   l_ε = c_l y (1 − exp(−Re_y / A_ε))
//! ν_t = C_μ √k l_μ,    l_μ = c_l y (1 − exp(−Re_y / A_μ))
//! c_l = κ C_μ^(−3/4),  A_μ = 70,  A_ε = 2 c_l,  C_μ = 0.09
//! ```
//!
//! In the log layer these give ε = u_τ³/(κ y) and ν_t = κ u_τ y; in the viscous sublayer
//! ε = 2 ν k / y², the dissipation at a wall where k grows as y². The layers are blended with
//! λ = ½ [1 + tanh((Re_y − Re_y*)/A)], A = ΔRe_y / artanh(0.98) (Jongen 1998):
//! ν_t = λ C_μ k²/ε + (1 − λ) ν_t,2layer and ε = λ ε_transport + (1 − λ) ε_2layer. Re_y* = 60
//! and ΔRe_y = 10 are STAR-CCM+'s values (λ = 0.01 at Re_y = 50, 0.99 at 70; Fluent's enhanced
//! wall treatment uses Re_y* = 200). In an equilibrium boundary layer Re_y ≈ 1.8 y+, so ε is
//! algebraic below y+ ≈ 30 and comes from its transport equation above y+ ≈ 40.
//!
//! The blend sits in the matrix of the ε equation: the row of cell c becomes
//! λ_c (transport row) + (1 − λ_c) a_c (ε_c − ε_2layer,c), with a_c the row's diagonal, so the
//! converged ε is exactly λ ε_transport + (1 − λ) ε_2layer, ε_transport being what the
//! transport equation gives in the cell for the values around it. The cells next to walls are
//! held at ε_2layer, which also covers a coarse first cell in the log layer (there ε_2layer is
//! the wall-function value C_μ^(3/4) k^(3/2)/(κ y)); the ε equation needs no wall condition.
//!
//! k has no flux through the wall (∂k/∂n = 0, the condition of Fluent's enhanced wall
//! treatment, which uses the same two-layer model): the near-wall ε = 2 ν k / y² already
//! removes the k that viscous diffusion would carry to the wall, and k ∝ y² has no slope at the
//! wall. A fixed k = 0 on the face would remove it twice in the cell next to the wall.
//!
//! LowYPlus: the mesh resolves the sublayer; the velocity gradient of the cells is used
//! everywhere and the momentum wall flux has ν.
//!
//! AllYPlus: the same two-layer model, with the wall law in the cells next to walls. The
//! momentum flux follows Spalding's law ([`super::wall`]), and so does the production there:
//! P = τ_t ∂U/∂y, with ∂U/∂y = u_τ² / (ν dy+/du+) from Spalding's law at the cell centre and
//! τ_t = u_τ² − ν ∂U/∂y the turbulent part of the constant stress of the wall layer. As in the
//! standard wall function one u_τ is replaced by u* = C_μ^(1/4) √k, so that P grows with √k:
//!
//! ```text
//! P = (u* / u_τ) (u_τ² − ν ∂U/∂y) ∂U/∂y
//! ```
//!
//! It vanishes in the viscous sublayer, like the resolved production, peaks at du+/dy+ = ½
//! (y+ ≈ 10, P+ = ¼) and is the wall-function production τ_w u* / (κ y) in the log layer, so it
//! holds wherever the first cell centre lies. C_μ in those cells takes the wall law's ∂U/∂y as
//! simple shear. On a coarse mesh the cell's own velocity gradient, a difference across the
//! whole cell from the no-slip wall, would be several times too large. (ν_t (∂U/∂y)² with the
//! wall law's gradient, the form the Fluent theory guide describes for its enhanced wall
//! treatment, raised k in a wall cell at y+ 40 to 1.45 times its equilibrium value, gave C_f
//! 5 % low on the flat plate and did not converge there.)
//!
//! # Walls: wall functions (WallFunctions)
//!
//! Standard wall functions (Launder & Spalding 1974): no two-layer blend; in the cells next to
//! walls ε is held at C_μ^(3/4) k^(3/2) / (κ y) and the production is τ_w ∂U/∂y with the log
//! law's gradient u* / (κ y), P = τ_w C_μ^(1/4) √k / (κ y), τ_w = u_τ² from the wall law that
//! carries the momentum flux; ∂k/∂n = 0. C_μ there uses the wall law's velocity gradient, as
//! for AllYPlus. Meant for a first cell centre at 30 < y+ < 300.
//!
//! # What to expect
//!
//! At finite Reynolds numbers √(νε) in the sink of ε makes the log layer a little steeper:
//! √(νε)/k = √C_μ / √(κ y+), 5 % at y+ = 100, lowers the effective κ to about 0.37 there. On
//! the flat plate at Re_θ ≈ 8000 u+ lies up to 0.8 above the log law at y+ 300 and C_f is
//! about 3 % below the k-ω SST model's.
//!
//! In a free stream whose turbulence Reynolds number k² / (ν ε) is below 1 (0.1 in TMR's free
//! stream for the flat plate), √(νε) dominates the sink of ε: ε hardly decays while k decays at
//! the rate ε and reaches zero within a finite distance (0.1 m at 1 m/s there). The two-layer
//! blend then holds k where Re_y ≈ 20–60, since ε_2layer of so small a k is negligible, and
//! ν_t,2layer = C_μ √k l_μ, whose length grows with the wall distance, gives ν_t/ν ≈ 1–5 in
//! such a free stream instead of the inflow's value.
//!
//! # Numerics
//!
//! λ is under-relaxed between updates (factor ½). The dissipation in the k equation is
//! linearised about the current k, with the implicit coefficient max(ε/k, dε/dk) and dε/dk
//! including the change of λ and of ε_2layer with k: where the transported ε is far above
//! ε_2layer, a lagged ε/k made the cells around Re_y* oscillate.
//!
//! # Output
//!
//! The fields are k and ε ("k", "epsilon"). [`RansModel::omega`] gives ω = ε / (C_μ k) with the
//! constant C_μ = 0.09 (the ω a k-ω model would have for the same k and ε), for output and for
//! a restart with a k-ω model. The inflow's (k, ω) give ε = β* k ω.
//!
//! # Literature
//!
//! * T.-H. Shih, W. W. Liou, A. Shabbir, Z. Yang & J. Zhu (1995), A new k-ε eddy viscosity
//!   model for high Reynolds number turbulent flows, Computers & Fluids 24(3), 227–238.
//! * W. Rodi (1991), Experience with two-layer models combining the k-ε model with a
//!   one-equation model near the wall, AIAA Paper 91-0216.
//! * M. Wolfstein (1969), The velocity and temperature distribution in one-dimensional flow
//!   with turbulence augmentation and pressure gradient, Int. J. Heat Mass Transfer 12, 301–318.
//! * T. Jongen (1998), Simulation and modeling of turbulent incompressible fluid flows, PhD
//!   thesis, EPF Lausanne (the blending function λ).
//! * Simcenter STAR-CCM+ User Guide, theory: K-Epsilon model, Realizable K-Epsilon Two-Layer
//!   and Two-Layer models (Wolfstein variant, Re_y* = 60, ΔRe_y = 10).
//! * ANSYS Fluent Theory Guide, Realizable k-ε model (A0 = 4.04) and Enhanced Wall Treatment
//!   (the two-layer model: A_μ = 70, A_ε = 2 c_l, blending of ε and μ_t, ∂k/∂n = 0 at walls,
//!   production from the velocity gradient of the wall law).
//! * B. E. Launder & D. B. Spalding (1974), The numerical computation of turbulent flows,
//!   Comput. Methods Appl. Mech. Eng. 3, 269–289 (standard wall functions).
//! * D. B. Spalding (1961), A single formula for the "law of the wall", J. Appl. Mech. 28,
//!   455–458.

use super::wall::{spalding_slope, WallTreatment};
use super::{solve_transport, FlowState, Inflow, Model, RansModel, TurbBc, C_MU, KAPPA};
use crate::field::{Bc, ScalarField};
use crate::ops;
use crate::solve;
use crate::{grad, FvMesh, V3};
use std::borrow::Cow;
use std::sync::Arc;

/// A0 of C_μ (Shih et al. 1995 and STAR-CCM+; Fluent uses 4.04).
pub const A0: f64 = 4.0;
/// Lower bound of C1.
pub const C1_MIN: f64 = 0.43;
pub const C2: f64 = 1.9;
pub const SIGMA_K: f64 = 1.0;
pub const SIGMA_EPS: f64 = 1.2;
/// Damping constant of Wolfstein's eddy-viscosity length l_μ.
pub const A_MU: f64 = 70.0;
/// Re_y in the middle of the two-layer blend (STAR-CCM+).
pub const RE_Y_STAR: f64 = 60.0;
/// Width of the two-layer blend: λ goes from 0.01 to 0.99 over Re_y* ± ΔRe_y (STAR-CCM+).
pub const DELTA_RE_Y: f64 = 10.0;

/// Under-relaxation of λ between updates. λ(k) is steep (from 0.01 to 0.99 while √k changes
/// by a third), and a λ that follows k at once can make the cells around Re_y* alternate
/// between the two layers' ν_t from one iteration to the next.
const LAMBDA_RELAX: f64 = 0.5;
const SQRT_6: f64 = 2.449_489_742_783_178;
const K_FLOOR: f64 = 1e-16;
const EPS_FLOOR: f64 = 1e-20;

pub struct RealizableKEpsilon {
    pub k: ScalarField,
    pub epsilon: ScalarField,
    /// Eddy viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    /// The variable C_μ of the model in the cells, for output.
    pub c_mu: Vec<f64>,
    /// Two-layer blend λ: 0 near walls (ε and ν_t from k and the wall distance), 1 away from
    /// them (ε from its transport equation); 1 everywhere with wall functions.
    pub lambda: Vec<f64>,
    pub alpha: f64,
    /// Residuals of the last k and ε solves.
    pub residuals: [f64; 2],
    /// The plants that make and break up turbulence ([`RansModel::set_canopies`]).
    pub canopies: Vec<Arc<crate::vegetation::Canopy>>,
}

impl RealizableKEpsilon {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field.
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow) -> RealizableKEpsilon {
        let k0 = start.k.max(K_FLOOR);
        let e0 = start.epsilon().max(EPS_FLOOR);
        // Walls keep the zero gradient: no flux of k through them, and ε is held in the cells
        // next to them, so its face value only enters the gradients.
        let mut k = ScalarField::carried(m, "k", k0, Bc::ZeroGradient);
        let mut epsilon = ScalarField::carried(m, "epsilon", e0, Bc::ZeroGradient);
        let ni = m.n_internal();
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            if let TurbBc::Inlet(t) = *bc {
                k.bcs[p] = Bc::Fixed;
                epsilon.bcs[p] = Bc::Fixed;
                for f in patch.faces() {
                    k.boundary[f - ni] = t.k.max(K_FLOOR);
                    epsilon.boundary[f - ni] = t.epsilon().max(EPS_FLOOR);
                }
            }
        }
        let n = m.n_cells();
        RealizableKEpsilon {
            k,
            epsilon,
            nut: vec![C_MU * k0 * k0 / e0; n],
            c_mu: vec![C_MU; n],
            lambda: vec![1.0; n],
            alpha: 0.7,
            residuals: [0.0; 2],
            canopies: vec![],
        }
    }
}

impl RansModel for RealizableKEpsilon {
    fn model(&self) -> Model {
        Model::RealizableKEpsilon
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let n = m.n_cells();
        // rough walls take the wall law on any mesh: low y+ runs as all y+ (the same on a mesh
        // at y+ ≈ 1), and the wall distance counts from the virtual origin ([`super::rough`])
        let treatment = match flow.wall.treatment {
            WallTreatment::LowYPlus if flow.wall.has_roughness() => WallTreatment::AllYPlus,
            t => t,
        };
        let two_layer = treatment != WallTreatment::WallFunctions;
        let (mut s2, mut w2, mut w3) = invariants(flow);
        let wall = WallCells::new(flow);
        if treatment != WallTreatment::LowYPlus {
            // C_μ in the cells next to walls from the wall law's velocity gradient, as simple shear.
            for &c in &wall.cells {
                s2[c] = wall.shear[c] * wall.shear[c];
                w2[c] = s2[c];
                w3[c] = 0.0;
            }
        }

        // k equation. Production ν_t S², from the wall law in the cells next to walls (per √k
        // in `wall`, see the module doc).
        let mut su_k: Vec<f64> = (0..n).map(|c| self.nut[c] * s2[c]).collect();
        let wall_production = match treatment {
            WallTreatment::LowYPlus => None,
            WallTreatment::AllYPlus => Some(&wall.p_all),
            WallTreatment::WallFunctions => Some(&wall.p_log),
        };
        if let Some(p) = wall_production {
            for &c in &wall.cells {
                su_k[c] = p[c] * self.k.cells[c].max(0.0).sqrt();
            }
        }
        let gk0 = grad::least_squares(m, &self.k);
        flow.carry(&mut self.k, &gk0);
        let gk = grad::least_squares(m, &self.k);
        let gam_k: Vec<f64> = (0..n).map(|c| flow.nu_at(c) + self.nut[c] / SIGMA_K).collect();
        let gam_kf = ops::interpolate(m, &gam_k);
        // Dissipation ε(k) linearised about the current k: implicit coefficient
        // max(ε/k, dε/dk), the rest explicit. With two layers ε depends on k through λ and
        // ε_2layer; where the transported ε is far above ε_2layer (a free stream whose k has
        // decayed until Re_y ≈ Re_y*), the steep λ(k) makes a lagged ε/k oscillate.
        let mut sp_k = vec![0.0; n];
        for c in 0..n {
            let (k, e) = (self.k.cells[c].max(K_FLOOR), self.epsilon.cells[c]);
            let nu = flow.nu_at(c);
            let d = match (two_layer, wall.is_wall[c]) {
                // held at ε_2layer(k)
                (true, true) => two_layer_slope(k, e, flow.y[c] + flow.wall.cell_origin(c), nu, false).max(e / k),
                (true, false) => two_layer_slope(k, e, flow.y[c] + flow.wall.cell_origin(c), nu, true).max(e / k),
                // held at C_μ^(3/4) k^(3/2) / (κ y)
                (false, true) => 1.5 * e / k,
                (false, false) => e / k,
            };
            sp_k[c] = d;
            su_k[c] += d * k - e;
        }
        for p in &self.canopies {
            p.add_k(flow.u, &mut su_k, &mut sp_k);
        }
        let rk = solve_transport(flow, &mut self.k, &gk, &gam_kf, &su_k, &sp_k, self.alpha, None, K_FLOOR);

        // Two layers, from the new k.
        let mut lambda = vec![1.0; n];
        let mut eps_2l = vec![0.0; n];
        let mut nut_2l = vec![0.0; n];
        if two_layer {
            for c in 0..n {
                let (k, y) = (self.k.cells[c], flow.y[c] + flow.wall.cell_origin(c));
                let nu = flow.nu_at(c);
                let re_y = k.sqrt() * y / nu;
                lambda[c] = self.lambda[c] + LAMBDA_RELAX * (blend(re_y) - self.lambda[c]);
                eps_2l[c] = two_layer_epsilon(k, y, nu);
                nut_2l[c] = C_MU * k.sqrt() * length(y, re_y, A_MU);
            }
        }
        // The cells next to walls hold ε.
        let mut fixed = vec![false; n];
        for &c in &wall.cells {
            fixed[c] = true;
            let k = self.k.cells[c];
            self.epsilon.cells[c] = if two_layer {
                eps_2l[c]
            } else {
                C_MU.powf(0.75) * k * k.sqrt() * wall.inv_ky[c]
            };
        }

        // ε equation.
        let ge0 = grad::least_squares(m, &self.epsilon);
        flow.carry(&mut self.epsilon, &ge0);
        let ge = grad::least_squares(m, &self.epsilon);
        let gam_e: Vec<f64> = (0..n).map(|c| flow.nu_at(c) + self.nut[c] / SIGMA_EPS).collect();
        let gam_ef = ops::interpolate(m, &gam_e);
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        for c in 0..n {
            let (k, e) = (self.k.cells[c], self.epsilon.cells[c]);
            let nu = flow.nu_at(c);
            let s = s2[c].sqrt();
            let eta = s * k / e;
            su[c] = C1_MIN.max(eta / (eta + 5.0)) * s * e;
            sp[c] = C2 * e / (k + (nu * e).sqrt());
        }
        for p in &self.canopies {
            p.add_epsilon(flow.u, &self.k.cells, &self.epsilon.cells, &mut su, &mut sp);
        }
        let blend_to = two_layer.then_some((lambda.as_slice(), eps_2l.as_slice()));
        let re = solve_blended(
            flow,
            &mut self.epsilon,
            &ge,
            &gam_ef,
            &su,
            &sp,
            self.alpha,
            blend_to,
            &fixed,
        );

        // Eddy viscosity.
        for c in 0..n {
            let (k, e) = (self.k.cells[c], self.epsilon.cells[c]);
            let cmu = c_mu(s2[c], w2[c], w3[c], k, e);
            self.c_mu[c] = cmu;
            self.nut[c] = lambda[c] * cmu * k * k / e + (1.0 - lambda[c]) * nut_2l[c];
        }
        self.lambda = lambda;
        self.residuals = [rk, re];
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
        vec![&self.k, &self.epsilon]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![&mut self.k, &mut self.epsilon]
    }

    fn k(&self) -> Option<&[f64]> {
        Some(&self.k.cells)
    }

    fn epsilon(&self) -> Option<Cow<'_, [f64]>> {
        Some(Cow::Borrowed(&self.epsilon.cells))
    }

    /// The two-layer blend λ is under-relaxed from one update to the next.
    fn state(&self) -> Vec<(&'static str, &[f64])> {
        vec![("two_layer_blend", &self.lambda)]
    }

    fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        vec![("two_layer_blend", &mut self.lambda)]
    }

    fn set_relaxation(&mut self, alpha: f64) {
        self.alpha = alpha;
    }

    fn relaxation(&self) -> Option<f64> {
        Some(self.alpha)
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

/// C_μ = 1 / (A0 + A_s U* k/ε) from S² = 2 S_ij S_ij, Ω² = 2 Ω_ij Ω_ij and W
/// (U* = √((S² + Ω²)/2)).
pub fn c_mu(s2: f64, w2: f64, w: f64, k: f64, eps: f64) -> f64 {
    let u_star = (0.5 * (s2 + w2)).max(0.0).sqrt();
    let phi = (SQRT_6 * w).clamp(-1.0, 1.0).acos() / 3.0;
    let a_s = SQRT_6 * phi.cos();
    1.0 / (A0 + a_s * u_star * k.max(0.0) / eps.max(EPS_FLOOR))
}

/// The two-layer blend λ = ½ [1 + tanh((Re_y − Re_y*)/A)], A = ΔRe_y / artanh(0.98).
pub fn blend(re_y: f64) -> f64 {
    0.5 * (1.0 + ((re_y - RE_Y_STAR) * 0.98f64.atanh() / DELTA_RE_Y).tanh())
}

/// Wolfstein's length c_l y (1 − exp(−Re_y / a)), c_l = κ C_μ^(−3/4).
fn length(y: f64, re_y: f64, a: f64) -> f64 {
    KAPPA * C_MU.powf(-0.75) * y * -(-re_y / a).exp_m1()
}

/// ε of the near-wall layer, k^(3/2) / l_ε (A_ε = 2 c_l); 2 ν k / y² in the sublayer.
pub fn two_layer_epsilon(k: f64, y: f64, nu: f64) -> f64 {
    let k = k.max(K_FLOOR);
    let a_eps = 2.0 * KAPPA * C_MU.powf(-0.75);
    (k * k.sqrt() / length(y, k.sqrt() * y / nu, a_eps)).max(EPS_FLOOR)
}

/// dε/dk of the dissipation the k equation sees, for its linearisation. `blended`: ε =
/// λ ε_transport + (1 − λ) ε_2layer, with λ(k) and ε_2layer(k) and the transported part held,
/// which gives (1 − λ)/k [Re_y/A (ε − ε_2layer) + (3/2 − g/2) ε_2layer]; otherwise ε = ε_2layer(k),
/// (3/2 − g/2) ε/k. g = d ln l_ε / d ln Re_y = x/(eˣ − 1), x = Re_y/A_ε.
fn two_layer_slope(k: f64, eps: f64, y: f64, nu: f64, blended: bool) -> f64 {
    let re_y = k.sqrt() * y / nu;
    let x = re_y / (2.0 * KAPPA * C_MU.powf(-0.75));
    let g = if x > 1e-12 { x / x.exp_m1() } else { 1.0 };
    if !blended {
        return (1.5 - 0.5 * g) * eps / k;
    }
    let lambda = blend(re_y);
    let e2 = two_layer_epsilon(k, y, nu);
    let a = DELTA_RE_Y / 0.98f64.atanh();
    (1.0 - lambda) / k * (re_y / a * (eps - e2) + (1.5 - 0.5 * g) * e2)
}

/// Eddy viscosity of the near-wall layer, C_μ √k l_μ.
pub fn two_layer_nut(k: f64, y: f64, nu: f64) -> f64 {
    let k = k.max(0.0);
    C_MU * k.sqrt() * length(y, k.sqrt() * y / nu, A_MU)
}

/// S² = 2 S_ij S_ij, Ω² = 2 Ω_ij Ω_ij and W = S_ij S_jk S_ki / (S_mn S_mn)^(3/2) (of the
/// trace-free strain) in every cell.
fn invariants(flow: &FlowState) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let g = flow.grad_u;
    let n = flow.m.n_cells();
    let (mut s2, mut w2, mut w3) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for c in 0..n {
        let mut s = [[0.0f64; 3]; 3];
        let (mut ss, mut ww) = (0.0, 0.0);
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] = 0.5 * (g[i][c][j] + g[j][c][i]);
                let o = 0.5 * (g[i][c][j] - g[j][c][i]);
                ss += s[i][j] * s[i][j];
                ww += o * o;
            }
        }
        s2[c] = 2.0 * ss;
        w2[c] = 2.0 * ww;
        let tr = (s[0][0] + s[1][1] + s[2][2]) / 3.0;
        for (i, row) in s.iter_mut().enumerate() {
            row[i] -= tr;
        }
        let (mut dd, mut ddd) = (0.0, 0.0);
        for i in 0..3 {
            for j in 0..3 {
                dd += s[i][j] * s[i][j];
                for l in 0..3 {
                    ddd += s[i][j] * s[j][l] * s[l][i];
                }
            }
        }
        w3[c] = if dd > 1e-300 { ddd / (dd * dd.sqrt()) } else { 0.0 };
    }
    (s2, w2, w3)
}

/// The cells next to walls and what the wall law gives there, averaged over the wall faces that
/// govern each cell ([`super::wall::WallFace::governs`]; cells of other kinds keep zeros).
pub(super) struct WallCells {
    pub(super) cells: Vec<usize>,
    pub(super) is_wall: Vec<bool>,
    /// |dU/dy| of Spalding's law at the cell centre, 1/s.
    pub(super) shear: Vec<f64>,
    /// 1 / (κ y), 1/m.
    pub(super) inv_ky: Vec<f64>,
    /// Production per √k with the wall law through the whole wall layer (AllYPlus):
    /// C_μ^(1/4) (u_τ² − ν dU/dy) dU/dy / u_τ, 1/s².
    pub(super) p_all: Vec<f64>,
    /// Production per √k of the standard wall function (WallFunctions): C_μ^(1/4) u_τ² / (κ y).
    pub(super) p_log: Vec<f64>,
}

impl WallCells {
    pub(super) fn new(flow: &FlowState) -> WallCells {
        let n = flow.m.n_cells();
        let w = flow.wall;
        let mut count = vec![0usize; n];
        let (mut shear, mut inv_ky) = (vec![0.0; n], vec![0.0; n]);
        let (mut p_all, mut p_log) = (vec![0.0; n], vec![0.0; n]);
        let c_mu4 = C_MU.powf(0.25);
        for (i, f) in w.faces.iter().enumerate().filter(|(_, f)| f.governs(flow.y)) {
            let ut = w.u_tau[i];
            let c = f.cell;
            // rough faces: from the virtual origin (d + y₀, the speed u_P + u_τ ΔB)
            let (d, _) = w.effective(i, flow.nu);
            let nu = flow.nu_wall(i);
            count[c] += 1;
            inv_ky[c] += 1.0 / (KAPPA * d);
            if ut > 0.0 && ut.is_finite() {
                let g = ut * ut / (nu * spalding_slope(w.shifted_speed(i) / ut));
                shear[c] += g;
                p_all[c] += c_mu4 * (ut * ut - nu * g).max(0.0) * g / ut;
                p_log[c] += c_mu4 * ut * ut / (KAPPA * d);
            }
        }
        let cells: Vec<usize> = (0..n).filter(|&c| count[c] > 0).collect();
        for &c in &cells {
            let k = count[c] as f64;
            for v in [&mut shear, &mut inv_ky, &mut p_all, &mut p_log] {
                v[c] /= k;
            }
        }
        WallCells {
            cells,
            is_wall: count.iter().map(|&k| k > 0).collect(),
            shear,
            inv_ky,
            p_all,
            p_log,
        }
    }
}

/// Assemble and solve the ε equation like [`super::solve_transport`] (bounded limitedLinear
/// convection, the same operators), with the two-layer blend in the matrix when `blend_to` =
/// (λ, ε_2layer) is given: the row of cell c becomes λ_c (row) + (1 − λ_c) a_c (ε_c − ε_2layer,c),
/// a_c the row's diagonal. That keeps the diagonal, scales the couplings and the source by λ_c
/// and adds (1 − λ_c) a_c ε_2layer,c to the source. Cells marked in `fixed` keep their values.
/// Returns the initial residual.
#[allow(clippy::too_many_arguments)]
pub(super) fn solve_blended(
    flow: &FlowState,
    phi: &mut ScalarField,
    grad: &[V3],
    gamma_f: &[f64],
    su: &[f64],
    sp: &[f64],
    alpha: f64,
    blend_to: Option<(&[f64], &[f64])>,
    fixed: &[bool],
) -> f64 {
    let m = flow.m;
    let vol = m.mesh.cell_volumes();
    // (the thin cells of a layer that bends have slopes of their own)
    let along = crate::grad::unlimited_for_convection(m, phi, grad);
    let mut a = ops::convection(m, flow.flux, phi, flow.convection, Some(along.as_deref().unwrap_or(grad)));
    a.add(&ops::laplacian(m, gamma_f, phi, Some(grad)));
    let mut own_diag = a.diag.clone();
    if let Some((dt, sch)) = flow.time {
        super::add_ddt(&mut a, &mut own_diag, &ops::ddt_moving(m, phi, dt, sch, 1.0, flow.old_volumes.0, flow.old_volumes.1));
    }
    for c in 0..m.n_cells() {
        a.source[c] += vol[c] * su[c];
        a.diag[c] += vol[c] * sp[c];
    }
    if let Some((lambda, target)) = blend_to {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        for f in 0..m.n_internal() {
            a.upper[f] *= lambda[own[f]];
            a.lower[f] *= lambda[nb[f]];
        }
        for c in 0..m.n_cells() {
            a.source[c] = lambda[c] * a.source[c] + (1.0 - lambda[c]) * a.diag[c] * target[c];
        }
    }
    a.relax(m, &phi.cells, alpha);
    a.tame_rows(m, &own_diag, super::ROW_LIMIT);
    a.freeze(m, fixed, &phi.cells);
    let ctl = super::transport_controls();
    let r = solve::bicgstab(&a, m, &mut phi.cells, &ctl).initial_residual;
    for v in phi.cells.iter_mut() {
        *v = v.max(EPS_FLOOR);
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn c_mu_in_equilibrium_shear_and_in_a_free_stream() {
        // simple shear dU/dy = g: S² = Ω² = g², W = 0; log-layer equilibrium S k/ε = 1/√C_μ
        let (g, k) = (1.0, 1.0);
        let mut cmu: f64 = 0.09;
        for _ in 0..50 {
            cmu = c_mu(g * g, g * g, 0.0, k, g * k * cmu.sqrt());
        }
        assert!((cmu - 0.0905).abs() < 2e-4, "{cmu}");
        // no strain, no rotation: 1/A0
        assert!((c_mu(0.0, 0.0, 0.0, 1.0, 1.0) - 0.25).abs() < 1e-12);
        // strong strain: C_μ falls well below 0.09, and A_s stays within [√6/2, √6]
        assert!(c_mu(1e4, 0.0, 0.0, 1.0, 1.0) < 0.01);
        for w in [-1.0, -0.4, 0.0, 0.4, 1.0] {
            let v = c_mu(2.0, 0.0, w, 1.0, 1.0);
            assert!(
                v > 1.0 / (A0 + SQRT_6) - 1e-12 && v < 1.0 / (A0 + 0.5 * SQRT_6) + 1e-12,
                "{w}: {v}"
            );
        }
    }

    #[test]
    fn two_layer_limits() {
        let nu = 1e-6;
        let cl = KAPPA * C_MU.powf(-0.75);
        // log layer: k = u_τ²/√C_μ gives ε = u_τ³/(κ y) and ν_t = κ u_τ y far from the wall
        let (u_tau, y) = (0.05, 0.1);
        let k = u_tau * u_tau / C_MU.sqrt();
        assert!((k.sqrt() * y / nu) > 1e3);
        assert!((two_layer_epsilon(k, y, nu) / (u_tau.powi(3) / (KAPPA * y)) - 1.0).abs() < 1e-9);
        assert!((two_layer_nut(k, y, nu) / (KAPPA * u_tau * y) - 1.0).abs() < 1e-9);
        // sublayer: ε → 2 ν k / y², ν_t → C_μ c_l y² k / (A_μ ν)
        let (k, y) = (1e-6, 1e-6);
        assert!((two_layer_epsilon(k, y, nu) / (2.0 * nu * k / (y * y)) - 1.0).abs() < 1e-3);
        assert!((two_layer_nut(k, y, nu) / (C_MU * cl * y * y * k / (A_MU * nu)) - 1.0).abs() < 1e-3);
        // the blend: 1 % and 99 % at Re_y* ∓ ΔRe_y, ½ at Re_y*
        assert!((blend(RE_Y_STAR) - 0.5).abs() < 1e-12);
        assert!((blend(RE_Y_STAR - DELTA_RE_Y) - 0.01).abs() < 1e-9);
        assert!((blend(RE_Y_STAR + DELTA_RE_Y) - 0.99).abs() < 1e-9);
        assert!(blend(0.0) < 1e-10 && blend(1e3) > 1.0 - 1e-12);
    }
}
