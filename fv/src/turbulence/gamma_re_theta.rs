// SPDX-License-Identifier: AGPL-3.0-or-later
//! The γ-Re_θ transition model of Langtry & Menter (2009), coupled to k-ω SST: the
//! four-equation "transition SST" model ("SST-2003-LM2009" in the NASA Turbulence Modeling
//! Resource, whose model page these equations follow, with the correlations of the 2009 paper).
//!
//! Two more transport equations join k and ω: the intermittency γ, which switches the
//! production of k on where the boundary layer turns turbulent, and the transported transition
//! onset momentum-thickness Reynolds number R̃e_θt, which carries the free stream's empirical
//! onset correlation into the boundary layer, where the model can only see local quantities:
//!
//! ```text
//! ∂γ/∂t + ∇·(U γ) = P_γ − E_γ + ∇·((ν + ν_t/σ_f) ∇γ)
//! P_γ = F_length c_a1 S √(γ F_onset) (1 − c_e1 γ),     E_γ = c_a2 Ω γ F_turb (c_e2 γ − 1)
//! ∂R̃e_θt/∂t + ∇·(U R̃e_θt) = P_θt + ∇·(σ_θt (ν + ν_t) ∇R̃e_θt)
//! P_θt = c_θt / t (Re_θt − R̃e_θt) (1 − F_θt),          t = 500 ν / U²
//! ```
//!
//! with S and Ω the strain-rate and vorticity magnitudes and U the speed. The onset of
//! transition follows from the vorticity Reynolds number Re_V = y² S / ν, whose maximum across a
//! Blasius layer is 2.193 Re_θ, against the critical Re_θc:
//!
//! ```text
//! F_onset1 = Re_V / (2.193 Re_θc),   F_onset2 = min(max(F_onset1, F_onset1⁴), 2)
//! F_onset3 = max(1 − (R_T/2.5)³, 0),  F_onset = max(F_onset2 − F_onset3, 0)
//! F_turb = exp(−(R_T/4)⁴),   R_T = k / (ν ω)
//! F_length = F_length,1(R̃e_θt) (1 − F_sublayer) + 40 F_sublayer,   F_sublayer = exp(−(Re_ω/200)²)
//! F_θt = min(max(F_wake exp(−(y/δ)⁴), 1 − ((c_e2 γ − 1)/(c_e2 − 1))²), 1)
//! δ = 375 Ω ν R̃e_θt y / U²,   F_wake = exp(−(Re_ω/10⁵)²),   Re_ω = ω y² / ν
//! ```
//!
//! F_θt is 1 inside boundary layers and wakes, so there R̃e_θt is carried in from the free
//! stream unchanged, and 0 outside, where it relaxes to the local value of the correlation
//! (Tu in %, λ_θ the pressure-gradient parameter):
//!
//! ```text
//! Re_θt = (1173.51 − 589.428 Tu + 0.2196/Tu²) F(λ_θ)   for Tu ≤ 1.3
//! Re_θt = 331.50 (Tu − 0.5658)^(−0.671) F(λ_θ)          for Tu > 1.3
//! F(λ_θ) = 1 + (12.986 λ_θ + 123.66 λ_θ² + 405.689 λ_θ³) exp(−(Tu/1.5)^1.5)   for λ_θ ≤ 0
//! F(λ_θ) = 1 + 0.275 (1 − exp(−35 λ_θ)) exp(−Tu/0.5)                         for λ_θ > 0
//! Tu = 100 √(2k/3) / U,   λ_θ = θ² / ν dU/ds,   θ = Re_θt ν / U,   dU/ds = u_i u_j ∂u_i/∂x_j / U²
//! ```
//!
//! limited to Tu ≥ 0.027, −0.1 ≤ λ_θ ≤ 0.1 and Re_θt ≥ 20. As λ_θ depends on Re_θt itself the
//! correlation is solved for it in every cell ([`re_theta_t_equilibrium`]). The critical
//! Reynolds number Re_θc ([`re_theta_c`]) and the transition length F_length,1 ([`f_length`])
//! are the polynomial correlations published in the 2009 paper.
//!
//! A laminar separation bubble turns turbulent faster than the γ equation alone allows: where
//! Re_V exceeds the critical value by far, the separation-induced intermittency
//!
//! ```text
//! γ_sep = min(s1 max(0, Re_V/(3.235 Re_θc) − 1) F_reattach, 2) F_θt,   F_reattach = exp(−(R_T/20)⁴)
//! γ_eff = max(γ, γ_sep)
//! ```
//!
//! may exceed 1 and produces the k that makes the bubble reattach. SST's k equation becomes
//!
//! ```text
//! ∂k/∂t + ∇·(U k) = γ_eff P_k − min(max(γ_eff, 0.1), 1) β* k ω + ∇·((ν + σ_k ν_t) ∇k)
//! ```
//!
//! with SST's own (strain-rate) production P_k; the ω equation is unchanged, and SST's blending
//! function is F1 = max(F1, exp(−(y √k / (120 ν))⁸)) so that a laminar boundary layer stays in
//! the k-ω branch. Constants: c_a1 = 2, c_e1 = 1, c_a2 = 0.06, c_e2 = 50, c_θt = 0.03, s1 = 2,
//! σ_f = 1, σ_θt = 2.
//!
//! Boundary conditions: zero normal gradient of γ and R̃e_θt on walls and outlets; on inlets
//! γ = 1 and R̃e_θt from the correlation at the inlet's turbulence intensity (λ_θ = 0), from the
//! k and the velocity of each inlet face, so that it follows the inlet as it changes. The free
//! stream between the inlet and the body decays as SST's k and ω equations make it (dk/dt =
//! −β* k ω, dω/dt = −β ω²): the inlet's intensity and eddy-viscosity ratio have to be chosen so
//! that the intensity reaching the body is the intended one (Langtry & Menter 2009; Spalart &
//! Rumsey 2007).
//!
//! Numerics: the sources are split so that the gains are explicit and the losses implicit in
//! the cell value (P_γ = A √γ (1 − γ) with A √γ explicit and A √γ γ implicit, E_γ = B γ (c_e2 γ
//! − 1) with B γ explicit and c_e2 B γ γ implicit, P_θt implicit in R̃e_θt), γ is kept in
//! [0, 1] and R̃e_θt at 20 or more. R̃e_θt starts from the inlets' value (the mean over their
//! faces), or from the local correlation where there is no inlet.
//!
//! # Literature
//!
//! * R. B. Langtry & F. R. Menter (2009), Correlation-based transition modeling for
//!   unstructured parallelized computational fluid dynamics codes, AIAA J. 47(12), 2894–2906.
//! * F. R. Menter, R. B. Langtry, S. R. Likki, Y. B. Suzen, P. G. Huang & S. Völker (2006), A
//!   correlation-based transition model using local variables — Part I: model formulation,
//!   J. Turbomach. 128(3), 413–422.
//! * NASA Langley Turbulence Modeling Resource, "The Langtry-Menter 4-equation Transitional SST
//!   Model" (model page; SST-2003-LM2009).
//! * P. R. Spalart & C. L. Rumsey (2007), Effective inflow conditions for turbulence models in
//!   aerodynamic calculations, AIAA J. 45(10), 2544–2553 (the free-stream decay of k and ω).

use super::gamma::Coupling;
use super::{solve_transport, FlowState, TurbBc};
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, FvMesh};

/// c_a1 of the production of γ.
pub const C_A1: f64 = 2.0;
/// c_e1 of the production of γ.
pub const C_E1: f64 = 1.0;
/// c_a2 of the destruction of γ.
pub const C_A2: f64 = 0.06;
/// c_e2 of the destruction of γ: a laminar boundary layer keeps γ ≈ 1/c_e2.
pub const C_E2: f64 = 50.0;
/// c_θt of the source of R̃e_θt.
pub const C_THETA_T: f64 = 0.03;
/// s1 of the separation-induced intermittency.
pub const S1: f64 = 2.0;
/// σ_f of the diffusion of γ.
pub const SIGMA_F: f64 = 1.0;
/// σ_θt of the diffusion of R̃e_θt.
pub const SIGMA_THETA_T: f64 = 2.0;
/// Lowest turbulence intensity of the correlations, %.
pub const TU_MIN: f64 = 0.027;
/// Bound of the pressure-gradient parameter λ_θ (either way).
pub const LAMBDA_MAX: f64 = 0.1;
/// Lowest Re_θt of the correlation.
pub const RE_THETA_T_MIN: f64 = 20.0;

/// The pressure-gradient function F(λ_θ) of the onset correlation at turbulence intensity `tu`
/// (%); λ_θ is bounded to ±0.1.
pub fn f_lambda(tu: f64, lambda: f64) -> f64 {
    let l = lambda.clamp(-LAMBDA_MAX, LAMBDA_MAX);
    let tu = tu.max(TU_MIN);
    if l <= 0.0 {
        1.0 + (12.986 * l + 123.66 * l * l + 405.689 * l * l * l) * (-(tu / 1.5).powf(1.5)).exp()
    } else {
        1.0 + 0.275 * (1.0 - (-35.0 * l).exp()) * (-tu / 0.5).exp()
    }
}

/// The transition-onset momentum-thickness Reynolds number of the empirical correlation at the
/// free stream's turbulence intensity `tu` (%) and pressure-gradient parameter `lambda`, at least
/// 20.
pub fn re_theta_t_correlation(tu: f64, lambda: f64) -> f64 {
    let tu = tu.max(TU_MIN);
    let base = if tu <= 1.3 {
        1173.51 - 589.428 * tu + 0.2196 / (tu * tu)
    } else {
        331.50 * (tu - 0.5658).powf(-0.671)
    };
    (base * f_lambda(tu, lambda)).max(RE_THETA_T_MIN)
}

/// Re_θt of the correlation where the free stream at speed `speed` (m/s) and turbulence
/// intensity `tu` (%) accelerates at dU/ds = `du_ds` (1/s) along its streamlines, viscosity `nu`:
/// λ_θ = θ_t² dU/ds / ν with θ_t = Re_θt ν / U depends on the answer, so the correlation is solved
/// for Re_θt by bisection between its bounds at λ_θ = ∓0.1 (it rises with λ_θ, so the root is
/// unique).
pub fn re_theta_t_equilibrium(tu: f64, du_ds: f64, speed: f64, nu: f64) -> f64 {
    // λ_θ = a Re_θt²
    let a = if speed > 1e-12 {
        nu * du_ds / (speed * speed)
    } else {
        0.0
    };
    if !a.is_finite() || a.abs() < 1e-300 {
        return re_theta_t_correlation(tu, 0.0);
    }
    let h = |re: f64| re_theta_t_correlation(tu, a * re * re);
    let (mut lo, mut hi) = (
        re_theta_t_correlation(tu, -LAMBDA_MAX),
        re_theta_t_correlation(tu, LAMBDA_MAX),
    );
    if hi - lo <= 1e-9 * hi {
        return h(lo);
    }
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        if mid - h(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
        if hi - lo <= 1e-10 * hi {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// The critical momentum-thickness Reynolds number Re_θc, where the intermittency starts to grow,
/// from the transported R̃e_θt (Langtry & Menter 2009).
pub fn re_theta_c(re: f64) -> f64 {
    if re <= 1870.0 {
        re - (396.035e-2 - 120.656e-4 * re + 868.230e-6 * re * re - 696.506e-9 * re * re * re
            + 174.105e-12 * re * re * re * re)
    } else {
        re - (593.11 + (re - 1870.0) * 0.482)
    }
}

/// F_length,1, how fast the intermittency grows once transition starts, from the transported
/// R̃e_θt (Langtry & Menter 2009; before the sublayer correction).
pub fn f_length(re: f64) -> f64 {
    if re < 400.0 {
        398.189e-1 - 119.270e-4 * re - 132.567e-6 * re * re
    } else if re < 596.0 {
        263.404 - 123.939e-2 * re + 194.548e-5 * re * re - 101.695e-8 * re * re * re
    } else if re < 1200.0 {
        0.5 - (re - 596.0) * 3.0e-4
    } else {
        0.3188
    }
}

/// F_length with the correction of the viscous sublayer, from R̃e_θt and Re_ω = ω y² / ν:
/// F_length,1 (1 − F_sublayer) + 40 F_sublayer, F_sublayer = exp(−(Re_ω/200)²).
pub fn f_length_sublayer(re: f64, re_omega: f64) -> f64 {
    let sub = (-(re_omega / 200.0).powi(2)).exp();
    f_length(re) * (1.0 - sub) + 40.0 * sub
}

/// F_onset from the vorticity Reynolds number `re_v` = y² S / ν, the critical `re_theta_c` and
/// the viscosity ratio `r_t` = k / (ν ω).
pub fn f_onset(re_v: f64, re_theta_c: f64, r_t: f64) -> f64 {
    let f1 = re_v / (2.193 * re_theta_c.max(1e-12));
    let f2 = f1.max(f1.powi(4)).min(2.0);
    let f3 = (1.0 - (r_t / 2.5).powi(3)).max(0.0);
    (f2 - f3).max(0.0)
}

/// F_turb = exp(−(R_T/4)⁴): 1 in a laminar layer, 0 where it is turbulent.
pub fn f_turb(r_t: f64) -> f64 {
    (-(r_t / 4.0).powi(4)).exp()
}

/// F_θt, 1 inside boundary layers and wakes and 0 in the free stream, from the intermittency
/// `gamma`, Re_ω = ω y² / ν, the wall distance `y` (m) and the boundary-layer thickness `delta`
/// (m).
pub fn f_theta_t(gamma: f64, re_omega: f64, y: f64, delta: f64) -> f64 {
    let wake = (-(re_omega / 1e5).powi(2)).exp();
    let inside = if delta > 0.0 && delta.is_finite() {
        wake * (-(y / delta).powi(4)).exp()
    } else {
        wake
    };
    let g = (C_E2 * gamma - 1.0) / (C_E2 - 1.0);
    inside.max(1.0 - g * g).min(1.0)
}

/// The separation-induced intermittency γ_sep from Re_V, Re_θc, R_T and F_θt.
pub fn gamma_sep(re_v: f64, re_theta_c: f64, r_t: f64, f_theta_t: f64) -> f64 {
    let reattach = (-(r_t / 20.0).powi(4)).exp();
    (S1 * (re_v / (3.235 * re_theta_c.max(1e-12)) - 1.0).max(0.0) * reattach).min(2.0) * f_theta_t
}

/// The intermittency and onset-Reynolds-number equations of the model.
pub struct GammaReTheta {
    /// Intermittency γ, named "intermittency".
    pub gamma: ScalarField,
    /// Transported transition-onset momentum-thickness Reynolds number R̃e_θt, named
    /// "re_theta_t".
    pub re_theta: ScalarField,
    /// γ_eff = max(γ, γ_sep) of the last update, the factor on the production of k.
    pub gamma_eff: Vec<f64>,
    /// Initial residuals of the last γ and R̃e_θt solves.
    pub residuals: [f64; 2],
    /// The inlet patches, whose faces take R̃e_θt from the correlation.
    inlets: Vec<usize>,
}

/// The value R̃e_θt starts from in [`GammaReTheta::new`] until the first update finds the flow's
/// own; a field restored from a checkpoint differs from it.
const START: f64 = -1.0;

impl GammaReTheta {
    /// γ = 1 everywhere and on inlets; R̃e_θt set from the flow at the first update. `bcs` has
    /// one entry per patch, in patch order.
    pub fn new(m: &FvMesh, bcs: &[TurbBc]) -> GammaReTheta {
        let mut gamma = ScalarField::uniform(m, "intermittency", 1.0, Bc::ZeroGradient);
        let mut re_theta = ScalarField::uniform(m, "re_theta_t", START, Bc::ZeroGradient);
        let mut inlets = vec![];
        for (p, bc) in bcs.iter().enumerate() {
            if let TurbBc::Inlet(_) = bc {
                gamma.bcs[p] = Bc::Fixed;
                re_theta.bcs[p] = Bc::Fixed;
                inlets.push(p);
            }
        }
        GammaReTheta {
            gamma,
            re_theta,
            gamma_eff: vec![1.0; m.n_cells()],
            residuals: [0.0; 2],
            inlets,
        }
    }

    /// R̃e_θt on the inlet faces, from the turbulence intensity of their k and velocity
    /// (λ_θ = 0); returns their mean (None without inlet faces).
    fn inlet_values(&mut self, flow: &FlowState, k: &ScalarField) -> Option<f64> {
        let m = flow.m;
        let ni = m.n_internal();
        let (mut sum, mut count) = (0.0, 0usize);
        for &p in &self.inlets {
            for f in m.mesh.patches()[p].faces() {
                let b = f - ni;
                let u = [0, 1, 2].map(|i| flow.u[i].boundary[b]);
                let speed = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
                let re = re_theta_t_correlation(intensity(k.boundary[b], speed), 0.0);
                self.re_theta.boundary[b] = re;
                sum += re;
                count += 1;
            }
        }
        (count > 0).then(|| sum / count as f64)
    }

    /// Solve the R̃e_θt and γ equations once from k, ω and ν_t as they stand (`k` with its
    /// boundary values), with `s2` = S² and `w2` = Ω² the squared strain-rate and vorticity
    /// magnitudes, and return what γ_eff does to SST's k equation.
    #[allow(clippy::too_many_arguments)]
    pub fn update(
        &mut self,
        flow: &FlowState,
        k: &ScalarField,
        omega: &[f64],
        nut: &[f64],
        s2: &[f64],
        w2: &[f64],
        alpha: f64,
    ) -> Coupling {
        let m = flow.m;
        let n = m.n_cells();
        let gu = flow.grad_u;
        let inlet = self.inlet_values(flow, k);
        // speed, turbulence intensity and acceleration along the streamlines of every cell
        let mut speed = vec![0.0; n];
        let mut tu = vec![0.0; n];
        let mut du_ds = vec![0.0; n];
        for c in 0..n {
            let u = [0, 1, 2].map(|i| flow.u[i].cells[c]);
            let u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
            speed[c] = u2.sqrt();
            tu[c] = intensity(k.cells[c], speed[c]);
            if u2 > 1e-300 {
                let mut a = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        a += u[i] * u[j] * gu[i][c][j];
                    }
                }
                du_ds[c] = a / u2;
            }
        }
        // the first update: R̃e_θt from the inlets, or from the local correlation (a field
        // restored from a checkpoint is kept)
        if self.re_theta.cells.iter().all(|v| *v == START) {
            for c in 0..n {
                self.re_theta.cells[c] =
                    inlet.unwrap_or_else(|| re_theta_t_correlation(tu[c], 0.0));
            }
        }

        // R̃e_θt equation
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        for c in 0..n {
            let (y, w) = (flow.y[c], omega[c].max(1e-300));
            let nu = flow.nu_at(c);
            let re_omega = w * y * y / nu;
            let vort = w2[c].max(0.0).sqrt();
            let re = self.re_theta.cells[c];
            let delta = if speed[c] > 1e-12 {
                375.0 * vort * nu * re * y / (speed[c] * speed[c])
            } else {
                f64::INFINITY
            };
            let g = self.gamma.cells[c].clamp(0.0, 1.0);
            let ft = f_theta_t(g, re_omega, y, delta);
            // c_θt / t with t = 500 ν / U²
            let rate = C_THETA_T * speed[c] * speed[c] / (500.0 * nu) * (1.0 - ft);
            su[c] = rate * re_theta_t_equilibrium(tu[c], du_ds[c], speed[c], nu);
            sp[c] = rate;
        }
        let gr0 = grad::least_squares(m, &self.re_theta);
        self.re_theta.update_boundary(m, Some(&gr0));
        let gr = grad::least_squares(m, &self.re_theta);
        let diff: Vec<f64> = (0..n).map(|c| SIGMA_THETA_T * (flow.nu_at(c) + nut[c])).collect();
        let diff_f = ops::interpolate(m, &diff);
        let r_theta = solve_transport(
            flow,
            &mut self.re_theta,
            &gr,
            &diff_f,
            &su,
            &sp,
            alpha,
            None,
            RE_THETA_T_MIN,
        );

        // γ equation, with the new R̃e_θt
        let mut re_v = vec![0.0; n];
        let mut r_t = vec![0.0; n];
        let mut re_c = vec![0.0; n];
        for c in 0..n {
            let (y, kc, w) = (flow.y[c], k.cells[c].max(0.0), omega[c].max(1e-300));
            let (s, vort) = (s2[c].max(0.0).sqrt(), w2[c].max(0.0).sqrt());
            let nu = flow.nu_at(c);
            re_v[c] = y * y * s / nu;
            r_t[c] = kc / (nu * w);
            let re = self.re_theta.cells[c];
            re_c[c] = re_theta_c(re);
            let length = f_length_sublayer(re, w * y * y / nu);
            let onset = f_onset(re_v[c], re_c[c], r_t[c]);
            // P_γ − E_γ = A √γ (1 − c_e1 γ) − B γ (c_e2 γ − 1): the gains explicit, the losses
            // implicit, so γ stays positive
            let a = length * C_A1 * s * onset.sqrt();
            let b = C_A2 * vort * f_turb(r_t[c]);
            let g = self.gamma.cells[c].clamp(0.0, 1.0);
            su[c] = a * g.sqrt() + b * g;
            sp[c] = C_E1 * a * g.sqrt() + C_E2 * b * g;
        }
        let gg0 = grad::least_squares(m, &self.gamma);
        self.gamma.update_boundary(m, Some(&gg0));
        let gg = grad::least_squares(m, &self.gamma);
        let diff: Vec<f64> = (0..n).map(|c| flow.nu_at(c) + nut[c] / SIGMA_F).collect();
        let diff_f = ops::interpolate(m, &diff);
        let r_gamma = solve_transport(
            flow,
            &mut self.gamma,
            &gg,
            &diff_f,
            &su,
            &sp,
            alpha,
            None,
            0.0,
        );
        for v in self.gamma.cells.iter_mut() {
            *v = v.clamp(0.0, 1.0);
        }

        // separation-induced transition and the coupling to the k equation
        let mut coupling = Coupling {
            production: vec![0.0; n],
            destruction: vec![0.0; n],
            extra: vec![0.0; n],
        };
        for c in 0..n {
            let (y, w) = (flow.y[c], omega[c].max(1e-300));
            let nu = flow.nu_at(c);
            let vort = w2[c].max(0.0).sqrt();
            let re = self.re_theta.cells[c];
            let delta = if speed[c] > 1e-12 {
                375.0 * vort * nu * re * y / (speed[c] * speed[c])
            } else {
                f64::INFINITY
            };
            let g = self.gamma.cells[c];
            let ft = f_theta_t(g, w * y * y / nu, y, delta);
            let eff = g.max(gamma_sep(re_v[c], re_c[c], r_t[c], ft));
            self.gamma_eff[c] = eff;
            coupling.production[c] = eff;
            coupling.destruction[c] = eff.clamp(0.1, 1.0);
        }
        self.residuals = [r_gamma, r_theta];
        coupling
    }
}

/// The turbulence intensity Tu = 100 √(2k/3) / U in %, at least [`TU_MIN`] (a flow at rest:
/// the most turbulent).
pub fn intensity(k: f64, speed: f64) -> f64 {
    if speed > 1e-12 {
        (100.0 * (2.0 * k.max(0.0) / 3.0).sqrt() / speed).max(TU_MIN)
    } else {
        1e3
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The free-stream correlation at a few points, against the formulas of Langtry & Menter
    /// (2009) evaluated by hand: Tu = 1 % and 3 % without pressure gradient, its limits, and the
    /// pressure-gradient function either way.
    #[test]
    fn the_onset_correlation_of_the_paper() {
        // Tu ≤ 1.3: 1173.51 − 589.428 Tu + 0.2196/Tu²
        assert!((re_theta_t_correlation(1.0, 0.0) - (1173.51 - 589.428 + 0.2196)).abs() < 1e-9);
        // Tu = 0.5: 1173.51 − 294.714 + 0.8784 = 879.6744
        assert!((re_theta_t_correlation(0.5, 0.0) - 879.6744).abs() < 1e-9);
        // Tu > 1.3: 331.50 (Tu − 0.5658)^(−0.671); Tu = 3: 331.5 × 2.4342^(−0.671) = 182.5
        let t3 = 331.50 * (3.0f64 - 0.5658).powf(-0.671);
        assert!((re_theta_t_correlation(3.0, 0.0) - t3).abs() < 1e-9);
        assert!((t3 - 182.5).abs() < 0.1, "{t3}");
        // the two branches nearly meet at Tu = 1.3 (407.4 and 407.9)
        let (a, b) = (
            re_theta_t_correlation(1.3, 0.0),
            re_theta_t_correlation(1.3 + 1e-9, 0.0),
        );
        assert!((a / b - 1.0).abs() < 0.005, "{a} {b}");
        // Tu below 0.027 % counts as 0.027 %; the result is at least 20
        assert_eq!(
            re_theta_t_correlation(0.001, 0.0),
            re_theta_t_correlation(TU_MIN, 0.0)
        );
        assert_eq!(re_theta_t_correlation(1e6, 0.0), RE_THETA_T_MIN);
        // λ_θ < 0 (adverse) lowers it: at Tu = 1, λ = −0.05
        let l = -0.05f64;
        let f = 1.0
            + (12.986 * l + 123.66 * l * l + 405.689 * l * l * l)
                * (-(1.0f64 / 1.5).powf(1.5)).exp();
        assert!((f_lambda(1.0, l) - f).abs() < 1e-12 && f < 1.0);
        // λ_θ > 0 (favourable) raises it: at Tu = 1, λ = 0.05
        let f = 1.0 + 0.275 * (1.0 - (-35.0 * 0.05f64).exp()) * (-2.0f64).exp();
        assert!((f_lambda(1.0, 0.05) - f).abs() < 1e-12 && f > 1.0);
        // λ_θ is bounded to ±0.1
        assert_eq!(f_lambda(1.0, -0.5), f_lambda(1.0, -0.1));
        assert_eq!(f_lambda(1.0, 0.5), f_lambda(1.0, 0.1));
        assert_eq!(f_lambda(1.0, 0.0), 1.0);
    }

    /// Re_θc and F_length of the 2009 paper at points between their pieces, and their pieces
    /// meeting where they change.
    #[test]
    fn the_critical_reynolds_number_and_the_transition_length() {
        // Re_θc at 500: 500 − (3.96035 − 6.0328 + 217.0575 − 87.0633 + 10.8816)
        let r = 500.0f64;
        let poly = 3.96035 - 120.656e-4 * r + 868.230e-6 * r * r - 696.506e-9 * r.powi(3)
            + 174.105e-12 * r.powi(4);
        assert!((re_theta_c(r) - (r - poly)).abs() < 1e-9);
        assert!((re_theta_c(r) - 361.2).abs() < 0.1, "{}", re_theta_c(r));
        assert!((re_theta_c(2000.0) - (2000.0 - 593.11 - 130.0 * 0.482)).abs() < 1e-9);
        // continuous at 1870 within 0.1 %
        assert!((re_theta_c(1870.0) / re_theta_c(1870.0 + 1e-9) - 1.0).abs() < 1e-3);
        // F_length: its four pieces at 100, 500, 900, 1500
        assert!((f_length(100.0) - (39.8189 - 1.19270 - 1.32567)).abs() < 1e-9);
        let r = 500.0f64;
        assert!(
            (f_length(r) - (263.404 - 1.23939 * r + 194.548e-5 * r * r - 101.695e-8 * r.powi(3)))
                .abs()
                < 1e-9
        );
        assert!((f_length(900.0) - (0.5 - 304.0 * 3e-4)).abs() < 1e-12);
        assert_eq!(f_length(1500.0), 0.3188);
        for (a, b) in [(400.0, 1e-9), (596.0, 1e-9), (1200.0, 1e-9)] {
            let (lo, hi) = (f_length(a - b), f_length(a));
            assert!((lo - hi).abs() < 0.02, "F_length at {a}: {lo} {hi}");
        }
        // the sublayer correction: 40 at the wall, F_length,1 far from it
        assert!((f_length_sublayer(500.0, 0.0) - 40.0).abs() < 1e-12);
        assert!((f_length_sublayer(500.0, 1e4) - f_length(500.0)).abs() < 1e-12);
    }

    /// The onset functions: F_onset off at low Re_V or high R_T, on past the critical value;
    /// F_turb; γ_sep only past 3.235 Re_θc and at most 2; F_θt 1 in a laminar layer, 0 in a
    /// turbulent free stream.
    #[test]
    fn the_onset_and_separation_functions() {
        assert_eq!(f_onset(100.0, 300.0, 0.0), 0.0);
        // Re_V = 2.193 Re_θc and R_T = 0: F_onset2 = 1, F_onset3 = 1
        assert!(f_onset(2.193 * 300.0, 300.0, 0.0).abs() < 1e-12);
        // R_T = 2.5 switches F_onset3 off
        assert!((f_onset(2.193 * 300.0, 300.0, 2.5) - 1.0).abs() < 1e-12);
        assert_eq!(f_onset(1e6, 300.0, 10.0), 2.0);
        assert!((f_turb(4.0) - (-1.0f64).exp()).abs() < 1e-12);
        assert_eq!(gamma_sep(3.0 * 300.0, 300.0, 0.0, 1.0), 0.0);
        assert!((gamma_sep(3.235 * 300.0 * 1.5, 300.0, 0.0, 1.0) - 1.0).abs() < 1e-12);
        assert_eq!(gamma_sep(1e7, 300.0, 0.0, 1.0), 2.0);
        assert!(gamma_sep(1e7, 300.0, 100.0, 1.0) < 1e-12);
        // F_θt: γ = 1/c_e2 (laminar) gives 1, γ = 1 far from walls gives 0
        assert!((f_theta_t(1.0 / C_E2, 1e9, 1.0, 0.001) - 1.0).abs() < 1e-12);
        assert!(f_theta_t(1.0, 1e9, 1.0, 0.001) < 1e-12);
        // inside the boundary layer (y ≪ δ) of a turbulent flow it is 1
        assert!((f_theta_t(1.0, 1.0, 1e-4, 1e-2) - 1.0).abs() < 1e-6);
    }

    /// The equilibrium Re_θt satisfies the correlation with its own λ_θ, in accelerating and
    /// decelerating flow, and is the zero-gradient value without acceleration.
    #[test]
    fn the_equilibrium_solves_the_correlation_with_its_own_pressure_gradient() {
        let (u, nu) = (10.0, 1.5e-5);
        for tu in [0.1, 0.5, 1.0, 3.0] {
            assert_eq!(
                re_theta_t_equilibrium(tu, 0.0, u, nu),
                re_theta_t_correlation(tu, 0.0)
            );
            for du_ds in [-50.0, -5.0, 5.0, 50.0] {
                let re = re_theta_t_equilibrium(tu, du_ds, u, nu);
                let lambda = (re * nu / u).powi(2) * du_ds / nu;
                let back = re_theta_t_correlation(tu, lambda);
                assert!(
                    (re / back - 1.0).abs() < 1e-8,
                    "Tu {tu} dU/ds {du_ds}: {re} {back}"
                );
                if du_ds < 0.0 {
                    assert!(re < re_theta_t_correlation(tu, 0.0));
                } else {
                    assert!(re > re_theta_t_correlation(tu, 0.0));
                }
            }
        }
        assert!((intensity(1.5 * 0.01f64.powi(2), 1.0) - 1.0).abs() < 1e-12);
    }
}
