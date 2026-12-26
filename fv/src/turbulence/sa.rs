// SPDX-License-Identifier: AGPL-3.0-or-later
//! Spalart–Allmaras one-equation model (Spalart & Allmaras 1994), in the form the NASA
//! Turbulence Modeling Resource (TMR) calls "SA-noft2": the standard model without the trip
//! term f_t2, with the protection of S̃ against negative values from Allmaras, Johnson &
//! Spalart (2012). One transport equation for the working variable ν̃ (m²/s), which equals the
//! eddy viscosity away from walls:
//!
//!   ∂ν̃/∂t + ∇·(u ν̃) = c_b1 S̃ ν̃ − c_w1 f_w (ν̃/d)² + (1/σ) [∇·((ν + ν̃) ∇ν̃) + c_b2 |∇ν̃|²]
//!
//! with the eddy viscosity ν_t = ν̃ f_v1 and
//!
//! * χ = ν̃/ν, f_v1 = χ³/(χ³ + c_v1³), f_v2 = 1 − χ/(1 + χ f_v1),
//! * S̃ = Ω + S̄ where S̄ ≥ −c_v2 Ω, and S̃ = Ω + Ω (c_v2² Ω + c_v3 S̄)/((c_v3 − 2 c_v2) Ω − S̄)
//!   where S̄ < −c_v2 Ω, with S̄ = ν̃ f_v2/(κ² d²), Ω the vorticity magnitude and d the
//!   distance to the nearest wall (S̃ ≥ 0.1 Ω, never negative),
//! * r = min(ν̃/(S̃ κ² d²), 10) (r = 10 where S̃ = 0), g = r + c_w2 (r⁶ − r),
//!   f_w = g [(1 + c_w3⁶)/(g⁶ + c_w3⁶)]^(1/6),
//! * c_b1 = 0.1355, σ = 2/3, c_b2 = 0.622, κ = 0.41, c_w2 = 0.3, c_w3 = 2, c_v1 = 7.1,
//!   c_v2 = 0.7, c_v3 = 0.9 and c_w1 = c_b1/κ² + (1 + c_b2)/σ ≈ 3.239.
//!
//! How the equation is discretised:
//! * Convection is bounded (limitedLinear, [`super::solve_transport`]), like k and ω.
//! * Diffusion uses Γ = (ν + ν̃)/σ on the faces, interpolated between the cells; a boundary face
//!   takes its boundary value, so on a wall Γ = ν/σ (ν̃ = 0 there), which is the exact flux of
//!   the straight near-wall profile ν̃ = κ u_τ y.
//! * The c_b2 term is an explicit source c_b2 |∇ν̃|²/σ from the cell gradient, which is never
//!   negative. The conservative rearrangement (1 + c_b2)/σ ∇·((ν + ν̃)∇ν̃) − c_b2/σ (ν + ν̃) ∇²ν̃
//!   is not used: its second part is anti-diffusive.
//! * Production is explicit and destruction implicit, both linearised about the current ν̃
//!   with their slopes ([`sources`]): the destruction's full slope goes on the diagonal (at
//!   least c_w1 f_w ν̃/d²), and where production falls as ν̃ grows (f_v2 < 0 near walls) that
//!   slope goes there too. Every explicit part stays non-negative, so the source cannot drive
//!   ν̃ below zero; ν̃ is also floored at 0 after the solve. Lagging f_w instead (the plain
//!   implicit c_w1 f_w ν̃/d²) left the wall cells near the leading edge alternating by 40 %
//!   between outer iterations.
//!
//! The eddy viscosity on the faces of the momentum equation is the model's own
//! ([`RansModel::face_nut`]): the mean of ν + ν_t along the line between the two cell centres,
//! with ν̃ varying linearly along it, taken harmonically, ν (χ_N − χ_P)/(Φ(χ_N) − Φ(χ_P)) with
//! the Φ of the law of the wall below ([`SaWallLaw::mean_viscosity`]). This is the diffusivity
//! that gives the exact flux through a layer of constant flux whose diffusivity varies between
//! the nodes (Patankar 1980, §4.2-3, "The interface conductivity"). Next to a wall the shear
//! stress is constant and ν̃ = κ u_τ y is linear, so the discrete velocity differences there are
//! those of SA's own inner-layer solution; elsewhere ν̃ changes little from one cell to the next
//! and the mean is the value at the face. The mean of the two cells' ν_t, which other models
//! use, overstates it next to walls, where ν_t = ν̃ f_v1 grows like y⁴ while ν̃ grows like y.
//! The ν_t of the face's interpolated ν̃ is close where the cells are thin, but overstates it
//! where two cells span much of the buffer layer (by 27 % between cells at y+ 10 and 32). On
//! TMR's plate the mean of the cells' ν_t put C_f 1 % high at y+ 1 and 3 % at y+ 2 (0.6 % and
//! 1.4 % with the harmonic mean), and the face's ν̃ 9.5 % high at y+ 10 with all y+ (4.9 %).
//!
//! With [`SpalartAllmaras::with_des`] the model is the RANS part of a detached-eddy simulation
//! ([`super::des`]): the wall distance of the destruction and of S̃ becomes the hybrid length
//! d̃ (SA-DES, -DDES or -IDDES).
//!
//! Inflow: [`Inflow`] gives k and ω; the inflow ν̃ is the one whose eddy viscosity ν̃ f_v1
//! equals k/ω. TMR's free stream for SA is ν̃ = 3 ν (ν_t/ν ≈ 0.21).
//!
//! Walls, by [`WallTreatment`]:
//! * `LowYPlus`: ν̃ = 0 on the wall, the model's own condition; the mesh resolves the sublayer.
//! * `WallFunctions` and `AllYPlus`: ν̃ = 0 on the wall face and the wall cell held at
//!   ν̃ = κ u_τ d, with d its wall distance and u_τ the friction velocity at the cell from the
//!   model's own law of the wall ([`SaWallLaw`], supplied through [`RansModel::wall_law`]), which
//!   also gives the momentum wall flux ([`super::WallState`]). Spalart & Allmaras built f_v1 and
//!   f_v2 so that ν̃ = κ u_τ y holds from the wall through the viscous sublayer and the buffer
//!   layer into the log layer, with S̃ = u_τ/(κ y) and so a production c_b1 S̃ ν̃ = c_b1 u_τ²
//!   throughout (TMR's flat-plate solution at x = 0.97 follows it within 1.5 % up to y+ ≈ 50).
//!   With constant shear stress that ν̃ gives the velocity profile of [`SaWallLaw`], which TMR's
//!   solution follows within 0.05 % up to y+ 50. Spalding's law, which the other models use, lies
//!   up to 0.86 below it in u+ in the buffer layer; with it C_f was 4–9 % high at y+ 10–30. Taking
//!   the wall law from the model itself follows Kalitzin, Medic, Iaccarino & Durbin (2005), who
//!   tabulate each model's own inner-layer solution for its wall functions. The one formula
//!   ν̃ = κ u_τ d is the resolved value at small y+ and the log-layer value at large y+, so it
//!   needs no blending function and the two wall-law treatments coincide for this model.
//!   Holding the cell, rather than solving its equation, keeps it clear of its own badly
//!   resolved vorticity: at y+ = 50 the cell's velocity gradient is about three times the
//!   log-law u_τ/(κ d), and its production would be too. STAR-CCM+ takes a similar route:
//!   ν̃ = 0 on the wall, and in the wall cell the ν̃ equation is solved with an imposed
//!   production (Simcenter STAR-CCM+ user guide, "Wall Treatment for RANS and DES"). Holding
//!   ν_t = κ u_τ d instead of ν̃ would put the wall cell's ν_t 19 % above SA's own profile at
//!   y+ = 30 and would need a blend to the resolved form below that.
//!
//! Accuracy on TMR's flat plate and mesh layout (VALIDATION.md): C_f at x = 0.97 is within
//! 1.5 % of TMR's with the first cell at y+ ≤ 2 (low y+ or all y+), and within 1.5 % at
//! y+ 20–100 (all y+ or wall functions). In between it is high: 2 % at y+ 3, 8 % at y+ 5–7 and
//! 5 % at y+ 10. There the least-squares velocity gradient of the second cell, the mean of the
//! slopes below and above it, overstates the sharply bending profile (by 44–62 % for SA's exact
//! profile), S̃ passes that error on multiplied by χ/(1 + χ f_v1) (1.65 at y+ 16, where
//! f_v2 < 0), and ν̃ in that cell comes out 18–20 % high. Keep the first cell at y+ ≤ 2 or
//! y+ ≥ 10.
//!
//! Literature: P. R. Spalart & S. R. Allmaras, "A one-equation turbulence model for
//! aerodynamic flows", La Recherche Aérospatiale 1 (1994) 5–21 (AIAA-92-0439); S. R. Allmaras,
//! F. T. Johnson & P. R. Spalart, "Modifications and clarifications for the implementation of
//! the Spalart–Allmaras turbulence model", ICCFD7-1902 (2012); P. R. Spalart & C. L. Rumsey,
//! "Effective inflow conditions for turbulence models in aerodynamic calculations", AIAA J. 45
//! (2007) 2544–2553 (free-stream ν̃ = 3ν to 5ν); NASA TMR, "The Spalart-Allmaras Turbulence
//! Model", turbmodels.larc.nasa.gov/spalart.html (SA-noft2, Note 1(c) and the cap r ≤ 10);
//! G. Kalitzin, G. Medic, G. Iaccarino & P. Durbin, "Near-wall behavior of RANS turbulence
//! models and implications for wall functions", J. Comput. Phys. 204 (2005) 265–291 (wall
//! functions from the model's own inner-layer solution); S. V. Patankar, "Numerical Heat
//! Transfer and Fluid Flow", Hemisphere (1980), §4.2-3 (the harmonic interface diffusivity).

use super::des::{self, Des};
use super::{solve_transport, FlowState, Inflow, Model, RansModel, TurbBc, WallLaw, WallTreatment, KAPPA};
use std::borrow::Cow;
use crate::field::{Bc, ScalarField};
use crate::{grad, ops, FvMesh};
use fluidcraft_mesh::geom::dot;
use rayon::prelude::*;
use std::sync::Arc;

pub const CB1: f64 = 0.1355;
pub const SIGMA: f64 = 2.0 / 3.0;
pub const CB2: f64 = 0.622;
pub const CW2: f64 = 0.3;
pub const CW3: f64 = 2.0;
pub const CV1: f64 = 7.1;
/// Constants of the S̃ protection (Allmaras, Johnson & Spalart 2012).
pub const CV2: f64 = 0.7;
pub const CV3: f64 = 0.9;
/// c_w1 = c_b1/κ² + (1 + c_b2)/σ: the log-layer balance of production, destruction and
/// diffusion.
pub const CW1: f64 = CB1 / (KAPPA * KAPPA) + (1.0 + CB2) / SIGMA;
/// Largest r (TMR).
pub const R_MAX: f64 = 10.0;

/// f_v1 = χ³/(χ³ + c_v1³), with χ = ν̃/ν.
pub fn fv1(chi: f64) -> f64 {
    let c3 = chi * chi * chi;
    c3 / (c3 + CV1 * CV1 * CV1)
}

/// f_v2 = 1 − χ/(1 + χ f_v1).
pub fn fv2(chi: f64) -> f64 {
    1.0 - chi / (1.0 + chi * fv1(chi))
}

/// f_w(r) = g [(1 + c_w3⁶)/(g⁶ + c_w3⁶)]^(1/6), g = r + c_w2 (r⁶ − r). f_w(1) = 1.
pub fn fw(r: f64) -> f64 {
    let g = r + CW2 * (r.powi(6) - r);
    let c6 = CW3.powi(6);
    g * ((1.0 + c6) / (g.powi(6) + c6)).powf(1.0 / 6.0)
}

/// S̃ from the vorticity magnitude Ω and S̄ = ν̃ f_v2/(κ² d²), protected against negative
/// values (Allmaras, Johnson & Spalart 2012; TMR Note 1(c)): Ω + S̄ where S̄ ≥ −c_v2 Ω, a
/// smooth curve from 0.3 Ω down to 0.1 Ω below. Zero only where Ω = 0 and S̄ ≤ 0.
pub fn s_tilde(omega: f64, s_bar: f64) -> f64 {
    if s_bar >= -CV2 * omega {
        omega + s_bar
    } else {
        omega + omega * (CV2 * CV2 * omega + CV3 * s_bar) / ((CV3 - 2.0 * CV2) * omega - s_bar)
    }
}

/// r = min(ν̃/(S̃ κ² d²), 10), and 10 where S̃ = 0.
pub fn r_of(nu_tilde: f64, s_tilde: f64, d: f64) -> f64 {
    let den = s_tilde * KAPPA * KAPPA * d * d;
    if den > 0.0 {
        (nu_tilde / den).min(R_MAX)
    } else {
        R_MAX
    }
}

/// Production and destruction of ν̃ in a cell (per unit volume, m²/s²) and their derivatives
/// with respect to ν̃ at fixed vorticity and wall distance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sources {
    /// c_b1 S̃ ν̃.
    pub production: f64,
    /// c_w1 f_w (ν̃/d)².
    pub destruction: f64,
    pub d_production: f64,
    pub d_destruction: f64,
}

/// [`Sources`] for ν̃ in a cell with vorticity magnitude `omega` and wall distance `d`.
///
/// The derivatives make the linearisation of the solver robust. Near walls S̃ falls steeply
/// as ν̃ grows (f_v2 < 0), so r and f_w, and the destruction with them, rise like a high
/// power of ν̃ (about ν̃⁷ in the buffer layer near a leading edge). Lagging f_w (the plain
/// implicit c_w1 f_w ν̃/d²) then overshoots back and forth from one outer iteration to the
/// next and settles into a two-iteration cycle instead of converging.
pub fn sources(nu_tilde: f64, omega: f64, d: f64, nu: f64) -> Sources {
    let x = nu_tilde.max(0.0);
    let kd2 = KAPPA * KAPPA * d * d;
    let chi = x / nu;
    let c13 = CV1 * CV1 * CV1;
    let f1 = fv1(chi);
    let df1 = 3.0 * chi * chi * c13 / (chi * chi * chi + c13).powi(2);
    let q = 1.0 + chi * f1;
    let f2 = 1.0 - chi / q;
    let df2 = -(1.0 - chi * chi * df1) / (q * q);
    let s_bar = x * f2 / kd2;
    let ds_bar = (f2 + chi * df2) / kd2;
    // S̃ and its slope; the two branches meet with the same slope at S̄ = −c_v2 Ω.
    let (st, dst) = if s_bar >= -CV2 * omega {
        (omega + s_bar, ds_bar)
    } else {
        let den = (CV3 - 2.0 * CV2) * omega - s_bar;
        let st = omega + omega * (CV2 * CV2 * omega + CV3 * s_bar) / den;
        (st, (omega * (CV3 - CV2) / den).powi(2) * ds_bar)
    };
    let (r, dr) = if st * kd2 > 0.0 && x < R_MAX * st * kd2 {
        (x / (st * kd2), (1.0 - x * dst / st) / (st * kd2))
    } else {
        (R_MAX, 0.0)
    };
    let g = r + CW2 * (r.powi(6) - r);
    let dg = 1.0 + CW2 * (6.0 * r.powi(5) - 1.0);
    let c6 = CW3.powi(6);
    let f_w = g * ((1.0 + c6) / (g.powi(6) + c6)).powf(1.0 / 6.0);
    let df_w = dg * (1.0 + c6).powf(1.0 / 6.0) * c6 * (g.powi(6) + c6).powf(-7.0 / 6.0);
    Sources {
        production: CB1 * st * x,
        destruction: CW1 * f_w * x * x / (d * d),
        d_production: CB1 * (st + x * dst),
        d_destruction: CW1 * (df_w * dr * x * x + 2.0 * f_w * x) / (d * d),
    }
}

/// The ν̃ (m²/s) whose eddy viscosity ν̃ f_v1 is that of the inflow, k/ω.
pub fn inflow_nu_tilde(t: Inflow, nu: f64) -> f64 {
    let ratio = (t.nut() / nu).max(0.0);
    if !ratio.is_finite() {
        return 0.0;
    }
    fluidcraft_case::setup::sa_chi_for_ratio(ratio) * nu
}

/// One quadratic factor t² + a t + b of t⁴ + t³ + c_v1³, with the complex roots −a/2 ± i w, and
/// the integral of its partial fraction (λ t + β)/(t² + a t + b): (λ/2) ln(t² + a t + b) +
/// μ atan((t + a/2)/w), μ = (β − λ a/2)/w.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Factor {
    a: f64,
    b: f64,
    w: f64,
    lambda: f64,
    mu: f64,
}

/// Spalart–Allmaras' own law of the wall: the model's exact solution of the inner layer
/// (constant total shear stress, no convection), where ν̃ = κ u_τ y: Spalart & Allmaras built
/// f_v1 and f_v2 for it. With χ = ν̃/ν = κ y+ the eddy viscosity is ν_t/ν = χ f_v1(χ), and the
/// constant stress (1 + ν_t/ν) du+/dy+ = 1 gives
///
///   u+(y+) = Φ(κ y+)/κ,  Φ(χ) = ∫₀^χ dt/(1 + t f_v1(t)) = ∫₀^χ (t³ + c_v1³)/(t⁴ + t³ + c_v1³) dt.
///
/// It is u+ = y+ in the viscous sublayer and ln(y+)/κ + 5.03 in the log layer, and lies up to
/// 0.86 above Spalding's law (κ = 0.41, B = 5.2) in the buffer layer, at y+ ≈ 16. TMR's SA
/// solution of the flat plate at x = 0.97 follows it within 0.05 % up to y+ 50 and 0.2 % up to
/// y+ 100, beyond which its outer layer departs. Φ is in closed form: t⁴ + t³ + c_v1³ factors
/// into two quadratics with complex roots, and their partial fractions integrate to logarithms
/// and arctangents.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SaWallLaw {
    factors: [Factor; 2],
}

impl Default for SaWallLaw {
    fn default() -> SaWallLaw {
        SaWallLaw::new()
    }
}

impl SaWallLaw {
    pub fn new() -> SaWallLaw {
        let c3 = CV1 * CV1 * CV1;
        // t⁴ + t³ + c³ = (t² + (½ + e) t + b₁)(t² + (½ − e) t + b₂). Matching the coefficients
        // gives b₁ + b₂ = e² − ¼ = s, b₂ − b₁ = −s/(2e) and b₁ b₂ = c³, so z = e² solves
        // (z − ¼)³ = 4 c³ z; Newton's method from above its root, where the cubic is convex.
        let mut z = 2.0 * c3.sqrt() + 1.0;
        for _ in 0..50 {
            let step = ((z - 0.25).powi(3) - 4.0 * c3 * z) / (3.0 * (z - 0.25).powi(2) - 4.0 * c3);
            z -= step;
            if step.abs() <= 1e-15 * z {
                break;
            }
        }
        let e = z.sqrt();
        let s = z - 0.25;
        let a = [0.5 + e, 0.5 - e];
        let b = [0.5 * (s + 0.5 * s / e), 0.5 * (s - 0.5 * s / e)];
        let mul = |x: (f64, f64), y: (f64, f64)| (x.0 * y.0 - x.1 * y.1, x.0 * y.1 + x.1 * y.0);
        let factors = [0, 1].map(|k| {
            let j = 1 - k;
            let w = (b[k] - 0.25 * a[k] * a[k]).sqrt();
            // The partial fraction's numerator at the root r = −a/2 + i w of its own factor:
            // λ r + β = (r³ + c³)/(r² + a_j r + b_j), so λ = Im/w and β − λ a/2 = Re.
            let r = (-0.5 * a[k], w);
            let r2 = mul(r, r);
            let r3 = mul(r2, r);
            let (num, den) = ((r3.0 + c3, r3.1), (r2.0 + a[j] * r.0 + b[j], r2.1 + a[j] * r.1));
            let q = mul(num, (den.0, -den.1));
            let d2 = den.0 * den.0 + den.1 * den.1;
            Factor {
                a: a[k],
                b: b[k],
                w,
                lambda: q.1 / d2 / w,
                mu: q.0 / d2 / w,
            }
        });
        SaWallLaw { factors }
    }

    /// The constants of Φ's two partial fractions, `a, b, w, λ, μ` of each in turn: what the GPU solver's
    /// kernels ([`crate::gpu::GpuSa`]) evaluate Φ from.
    pub fn constants(&self) -> [f64; 10] {
        let [p, q] = self.factors;
        [p.a, p.b, p.w, p.lambda, p.mu, q.a, q.b, q.w, q.lambda, q.mu]
    }

    /// Φ(χ) = ∫₀^χ dt/(1 + t f_v1(t)), so that u+ = Φ(κ y+)/κ. Written with ln(1 + x) and the
    /// difference of two arctangents, so it has no cancellation at small χ.
    pub fn phi(&self, chi: f64) -> f64 {
        let chi = chi.max(0.0);
        self.factors
            .iter()
            .map(|q| {
                0.5 * q.lambda * (chi * (chi + q.a) / q.b).ln_1p()
                    + q.mu * (chi / q.w).atan2(1.0 + (chi + 0.5 * q.a) * 0.5 * q.a / (q.w * q.w))
            })
            .sum()
    }

    /// The mean of ν + ν_t (m²/s) along a line on which ν̃ goes linearly from `p` to `q`
    /// (m²/s), for a constant flux along it: the harmonic mean, ν (χ_q − χ_p)/(Φ(χ_q) − Φ(χ_p)).
    pub fn mean_viscosity(&self, p: f64, q: f64, nu: f64) -> f64 {
        let (x, y) = (p.max(0.0) / nu, q.max(0.0) / nu);
        nu * mean_ratio(x, y, self.phi(x), self.phi(y))
    }
}

/// (ν + ν_t)/ν averaged harmonically between χ = `x` and `y` (ν̃ linear between them), with
/// `phi_x` = Φ(x) and `phi_y` = Φ(y): (y − x)/(Φ(y) − Φ(x)), or Simpson's rule for the mean
/// of 1/(1 + χ f_v1) where the ends are so close that the difference of Φ would cancel.
fn mean_ratio(x: f64, y: f64, phi_x: f64, phi_y: f64) -> f64 {
    if (y - x).abs() <= 1e-3 * (1.0 + x.min(y)) {
        let g = |t: f64| 1.0 / (1.0 + t * fv1(t));
        6.0 / (g(x) + 4.0 * g(0.5 * (x + y)) + g(y))
    } else {
        (y - x) / (phi_y - phi_x)
    }
}

impl WallLaw for SaWallLaw {
    fn u_plus(&self, y_plus: f64) -> f64 {
        self.phi(KAPPA * y_plus) / KAPPA
    }

    /// The log layer's intercept, 5.03: u+ − ln(y+)/κ far out (Φ(χ) − ln χ falls off like 1/χ).
    fn intercept(&self) -> f64 {
        let y = 1e12;
        self.u_plus(y) - y.ln() / KAPPA
    }

    /// Newton's method on ln(y+ u+(y+)) = ln(u d/ν) in ln y+, from the laminar y+ = √(u d/ν),
    /// which lies at or below the root (u+ ≤ y+). That function of ln y+ rises with a slope
    /// 1 + d ln u+/d ln y+ that falls from 2 in the sublayer towards 1 in the log layer: it is
    /// concave, so each step stays below the root and the iteration rises monotonically onto
    /// it, within a few steps at any y+.
    fn friction_velocity(&self, u: f64, d: f64, nu: f64) -> f64 {
        let re = u * d / nu;
        if !re.is_finite() || re <= 0.0 {
            return 0.0;
        }
        let ln_re = re.ln();
        let mut s = 0.5 * ln_re;
        for _ in 0..100 {
            let yp = s.exp();
            let up = self.u_plus(yp);
            let chi = KAPPA * yp;
            let slope = 1.0 + yp / (up * (1.0 + chi * fv1(chi)));
            let step = (s + up.ln() - ln_re) / slope;
            s -= step;
            if step.abs() <= 1e-14 * s.abs().max(1.0) {
                break;
            }
        }
        s.exp() * nu / d
    }
}

/// The Spalart–Allmaras model (SA-noft2): the transported ν̃ and the eddy viscosity from it.
pub struct SpalartAllmaras {
    /// The working variable ν̃, m²/s.
    pub nu_tilde: ScalarField,
    /// Eddy viscosity in the cells, m²/s.
    pub nut: Vec<f64>,
    pub alpha: f64,
    /// Residual of the last ν̃ solve.
    pub residual: f64,
    /// The model's own law of the wall.
    pub law: SaWallLaw,
    /// The detached-eddy simulation built on the model, if any.
    pub des: Option<Des>,
}

impl SpalartAllmaras {
    /// `bcs` has one entry per patch, in patch order; `start` starts the field; `nu` is the
    /// kinematic viscosity (m²/s), needed to turn k/ω into ν̃.
    pub fn new(m: &FvMesh, bcs: &[TurbBc], start: Inflow, nu: f64) -> SpalartAllmaras {
        let mut nu_tilde = ScalarField::uniform(m, "nu_tilde", inflow_nu_tilde(start, nu), Bc::ZeroGradient);
        let ni = m.n_internal();
        for (p, (patch, bc)) in m.mesh.patches().iter().zip(bcs).enumerate() {
            match *bc {
                TurbBc::Wall => {
                    nu_tilde.bcs[p] = Bc::Fixed;
                    for f in patch.faces() {
                        nu_tilde.boundary[f - ni] = 0.0;
                    }
                }
                TurbBc::Inlet(t) => {
                    nu_tilde.bcs[p] = Bc::Fixed;
                    let v = inflow_nu_tilde(t, nu);
                    for f in patch.faces() {
                        nu_tilde.boundary[f - ni] = v;
                    }
                }
                TurbBc::ZeroGradient | TurbBc::Empty => {}
            }
        }
        let nut = nu_tilde.cells.iter().map(|&v| v * fv1(v / nu)).collect();
        SpalartAllmaras {
            nu_tilde,
            nut,
            alpha: 0.7,
            residual: 0.0,
            law: SaWallLaw::new(),
            des: None,
        }
    }

    /// The same model as the RANS part of a detached-eddy simulation (SA-DES, -DDES or
    /// -IDDES).
    pub fn with_des(mut self, m: &FvMesh, variant: des::Variant) -> SpalartAllmaras {
        self.des = Some(Des::new(m, variant, des::Base::SpalartAllmaras));
        self
    }

    /// With a wall law (`WallFunctions`, `AllYPlus`), the cells next to walls and their ν̃ =
    /// κ u_τ d, the mean over the cell's wall faces that govern it
    /// ([`super::wall::WallFace::governs`]); `None` with a resolved sublayer.
    /// Rough faces take the wall law on any mesh, with ν̃ = κ u_τ (d + y₀) from the virtual
    /// origin ([`super::rough`]).
    fn wall_cells(&self, flow: &FlowState) -> Option<(Vec<bool>, Vec<f64>)> {
        if (flow.wall.treatment == WallTreatment::LowYPlus && !flow.wall.has_roughness()) || flow.wall.faces.is_empty() {
            return None;
        }
        let n = flow.m.n_cells();
        let mut fixed = vec![false; n];
        let mut sum = vec![0.0f64; n];
        let mut count = vec![0usize; n];
        for (i, (w, &u_tau)) in flow.wall.faces.iter().zip(&flow.wall.u_tau).enumerate() {
            if flow.wall.treatment_at(i) == WallTreatment::LowYPlus || !w.governs(flow.y) {
                continue;
            }
            fixed[w.cell] = true;
            sum[w.cell] += KAPPA * u_tau * (w.d + flow.wall.origin(i));
            count[w.cell] += 1;
        }
        let value = (0..n)
            .map(|c| if count[c] > 0 { sum[c] / count[c] as f64 } else { 0.0 })
            .collect();
        Some((fixed, value))
    }
}

impl RansModel for SpalartAllmaras {
    fn model(&self) -> Model {
        match &self.des {
            Some(d) => Model::SaDes(d.variant),
            None => Model::SpalartAllmaras,
        }
    }

    fn update(&mut self, flow: &FlowState) {
        let m = flow.m;
        let n = m.n_cells();
        let ni = m.n_internal();
        let wall = self.wall_cells(flow);
        if let Some((fixed, value)) = &wall {
            for c in 0..n {
                if fixed[c] {
                    self.nu_tilde.cells[c] = value[c];
                }
            }
        }
        // a rough wall face holds ν̃ = κ u_τ y₀ (the Robin condition of Aupoix & Spalart 2003)
        if flow.wall.has_roughness() {
            for (i, w) in flow.wall.faces.iter().enumerate() {
                if flow.wall.is_rough(i) {
                    self.nu_tilde.boundary[w.face - ni] = KAPPA * flow.wall.u_tau[i] * flow.wall.origin(i);
                }
            }
        }
        let g0 = grad::least_squares(m, &self.nu_tilde);
        self.nu_tilde.update_boundary(m, Some(&g0));
        let g = grad::least_squares(m, &self.nu_tilde);

        // Diffusivity (ν + ν̃)/σ on the faces, boundary faces at their boundary value.
        let mut gamma = ops::interpolate(m, &self.nu_tilde.cells);
        let nf = m.mesh.n_faces();
        gamma[ni..nf].copy_from_slice(&self.nu_tilde.boundary[..nf - ni]);
        // ν on the faces: the reference value, or the cells' molecular viscosity interpolated
        let nu_f: Option<Vec<f64>> = flow.nu_cells.map(|v| ops::interpolate(m, v));
        for (f, v) in gamma.iter_mut().enumerate() {
            *v = (nu_f.as_ref().map_or(flow.nu, |a| a[f]) + v.max(0.0)) / SIGMA;
        }

        // Sources, linearised about the current ν̃ with non-negative parts only: production and
        // the c_b2 term explicit, except where production falls as ν̃ grows (that slope goes to
        // the diagonal); destruction implicit with its full slope, at least c_w1 f_w ν̃/d².
        let w2 = flow.vorticity_squared();
        // detached-eddy simulation: the hybrid length d̃ in place of the wall distance
        let d_des = self.des.as_mut().map(|d| {
            let s2 = flow.strain_rate_squared();
            d.sa(flow, &self.nu_tilde.cells, &self.nut, &s2, &w2)
        });
        let mut su = vec![0.0; n];
        let mut sp = vec![0.0; n];
        for c in 0..n {
            let nt = self.nu_tilde.cells[c].max(0.0);
            // near a rough wall the distance from its virtual origin (Aupoix & Spalart's d + d₀)
            let d = d_des.as_ref().map_or(flow.y[c], |v| v[c]) + flow.wall.cell_origin(c);
            let mut s = sources(nt, w2[c].max(0.0).sqrt(), d, flow.nu_at(c));
            // curvature correction (Shur et al. 2000): f_r1 on the production c_b1 S̃ ν̃
            if let Some(f) = flow.curvature {
                s.production *= f[c];
                s.d_production *= f[c];
            }
            let sp_d = if nt > 0.0 {
                s.d_destruction.max(s.destruction / nt)
            } else {
                s.d_destruction.max(0.0)
            };
            let sp_p = (-s.d_production).max(0.0);
            su[c] = s.production + sp_p * nt + (sp_d * nt - s.destruction) + CB2 / SIGMA * dot(g[c], g[c]);
            sp[c] = sp_d + sp_p;
        }
        let fixed = wall.as_ref().map(|(f, _)| &f[..]);
        self.residual = solve_transport(flow, &mut self.nu_tilde, &g, &gamma, &su, &sp, self.alpha, fixed, 0.0);

        for c in 0..n {
            let nt = self.nu_tilde.cells[c];
            self.nut[c] = nt * fv1(nt / flow.nu_at(c));
        }
    }

    fn nut(&self) -> &[f64] {
        &self.nut
    }

    fn nut_mut(&mut self) -> &mut Vec<f64> {
        &mut self.nut
    }

    fn residuals(&self) -> [f64; 2] {
        [self.residual, 0.0]
    }

    fn fields(&self) -> Vec<&ScalarField> {
        vec![&self.nu_tilde]
    }

    fn fields_mut(&mut self) -> Vec<&mut ScalarField> {
        vec![&mut self.nu_tilde]
    }

    fn nu_tilde(&self) -> Option<&[f64]> {
        Some(&self.nu_tilde.cells)
    }

    /// On an internal face, the mean of ν + ν_t along the line between the two cell centres
    /// with ν̃ linear along it ([`SaWallLaw::mean_viscosity`]), less ν; on a boundary face, the
    /// owner cell's ν_t.
    fn face_nut(&self, m: &FvMesh, nu: f64, nu_cells: Option<&[f64]>) -> Option<Vec<f64>> {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        let nu_at = |c: usize| nu_cells.map_or(nu, |v| v[c]);
        let chi: Vec<f64> = self.nu_tilde.cells.iter().enumerate().map(|(c, v)| v.max(0.0) / nu_at(c)).collect();
        let phi: Vec<f64> = chi.par_iter().map(|&x| self.law.phi(x)).collect();
        let nut_f = (0..m.mesh.n_faces())
            .map(|f| {
                if f < ni {
                    let (p, n) = (own[f], nb[f]);
                    // with a varying ν the face takes the mean of the two cells'
                    let nu_face = if nu_cells.is_some() { 0.5 * (nu_at(p) + nu_at(n)) } else { nu };
                    nu_face * (mean_ratio(chi[p], chi[n], phi[p], phi[n]) - 1.0).max(0.0)
                } else {
                    self.nut[own[f]]
                }
            })
            .collect();
        Some(nut_f)
    }

    fn wall_law(&self) -> Arc<dyn WallLaw> {
        Arc::new(self.law)
    }

    fn output_fields(&self) -> Vec<(&'static str, &'static str, Cow<'_, [f64]>)> {
        self.des.as_ref().map(|d| d.output_fields()).unwrap_or_default()
    }

    fn state(&self) -> Vec<(&'static str, &[f64])> {
        self.des.as_ref().map(|d| d.state()).unwrap_or_default()
    }

    fn state_mut(&mut self) -> Vec<(&'static str, &mut Vec<f64>)> {
        self.des.as_mut().map(|d| d.state_mut()).unwrap_or_default()
    }

    fn convection_blend(&self) -> Option<&[f64]> {
        self.des.as_ref().map(|d| &d.blend[..])
    }

    fn configure(&mut self, settings: &super::ScaleResolvingSettings) {
        if let (Some(d), Some(t)) = (self.des.as_mut(), settings.time_scale.filter(|t| t.is_finite() && *t > 0.0)) {
            d.time_scale = t;
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn functions_of_the_model() {
        // the log-layer balance c_w1 = c_b1/κ² + (1 + c_b2)/σ
        assert!((CW1 - 3.239067817).abs() < 1e-8, "{CW1}");
        // f_w(1) = 1: r = 1 in the log layer
        assert!((fw(1.0) - 1.0).abs() < 1e-14);
        // f_w tends to (1 + c_w3⁶)^(1/6) at the cap
        assert!((fw(R_MAX) - 65f64.powf(1.0 / 6.0)).abs() < 1e-6, "{}", fw(R_MAX));
        // TMR's free stream χ = 3 has ν_t/ν = 0.210438
        assert!((3.0 * fv1(3.0) - 0.210438).abs() < 1e-6);
        let nu = 2e-7;
        let t = Inflow {
            k: 1e-6,
            omega: 1e-6 / (3.0 * fv1(3.0) * nu),
        };
        assert!(
            (inflow_nu_tilde(t, nu) / nu - 3.0).abs() < 1e-6,
            "{}",
            inflow_nu_tilde(t, nu) / nu
        );
    }

    #[test]
    fn s_tilde_is_protected() {
        let w = 2.0;
        // continuous where the branches meet, at S̄ = −c_v2 Ω
        let sb = -CV2 * w;
        assert!((s_tilde(w, sb) - s_tilde(w, sb - 1e-12)).abs() < 1e-9);
        assert!((s_tilde(w, sb) - 0.3 * w).abs() < 1e-12);
        // positive for any S̄, tending to 0.1 Ω
        for k in 0..60 {
            let sb = -(1.1f64).powi(k) * w;
            let s = s_tilde(w, sb);
            assert!(
                s > 0.0 && s >= 0.1 * w * (1.0 - 1e-9) && s <= 0.3 * w + 1e-12,
                "{sb}: {s}"
            );
        }
        assert!((s_tilde(w, -1e9 * w) / w - 0.1).abs() < 1e-6);
        // no vorticity and S̄ < 0: S̃ = 0 and r at its cap
        assert_eq!(s_tilde(0.0, -1.0), 0.0);
        assert_eq!(r_of(1e-6, 0.0, 0.1), R_MAX);
        assert_eq!(r_of(1.0, 1e-30, 1e-3), R_MAX);
    }

    #[test]
    fn source_slopes_match_differences() {
        let nu = 2e-7;
        for &(chi, omega, d) in &[
            (0.3, 1e4, 1e-5),
            (1.7, 1.2e4, 1.7e-5),
            (3.0, 1e-3, 0.3),
            (3.0, 5.0, 0.01),
            (40.0, 30.0, 2e-3),
            (400.0, 2.0, 0.02),
            (2.0, 1e3, 1e-4),
        ] {
            let x = chi * nu;
            let s = sources(x, omega, d, nu);
            let h = 1e-6 * x;
            let (a, b) = (sources(x - h, omega, d, nu), sources(x + h, omega, d, nu));
            let dp = (b.production - a.production) / (2.0 * h);
            let dd = (b.destruction - a.destruction) / (2.0 * h);
            let scale_p = s.production / x + 1e-300;
            let scale_d = s.destruction / x + 1e-300;
            assert!(
                (s.d_production - dp).abs() < 1e-5 * scale_p.max(dp.abs()),
                "χ {chi}: P' {} vs {dp}",
                s.d_production
            );
            assert!(
                (s.d_destruction - dd).abs() < 1e-5 * scale_d.max(dd.abs()),
                "χ {chi}: D' {} vs {dd}",
                s.d_destruction
            );
            // the source terms are the model's
            let st = s_tilde(omega, x * fv2(chi) / (KAPPA * KAPPA * d * d));
            assert!((s.production - CB1 * st * x).abs() <= 1e-12 * s.production);
            assert!((s.destruction - CW1 * fw(r_of(x, st, d)) * x * x / (d * d)).abs() <= 1e-12 * s.destruction);
        }
    }

    /// Φ(χ) = ∫₀^χ dt/(1 + t f_v1(t)) by Simpson's rule in ln t (and t − t⁵/(5 c_v1³) below 1e-3).
    fn phi_by_quadrature(chi: f64) -> f64 {
        let a = chi.min(1e-3);
        let head = a - a.powi(5) / (5.0 * CV1.powi(3));
        if chi <= a {
            return head;
        }
        let n = 20000;
        let (l0, l1) = (a.ln(), chi.ln());
        let h = (l1 - l0) / n as f64;
        let g = |l: f64| {
            let t = l.exp();
            t / (1.0 + t * fv1(t))
        };
        let mut s = g(l0) + g(l1);
        for i in 1..n {
            s += if i % 2 == 1 { 4.0 } else { 2.0 } * g(l0 + i as f64 * h);
        }
        head + s * h / 3.0
    }

    #[test]
    fn law_of_the_wall() {
        let law = SaWallLaw::new();
        // the factors of t⁴ + t³ + c_v1³
        for t in [0.0, 0.5, 3.0, 10.0, 100.0] {
            let p = t * t * t * t + t * t * t + CV1.powi(3);
            let q: f64 = law.factors.iter().map(|f| t * t + f.a * t + f.b).product();
            assert!((q / p - 1.0).abs() < 1e-13, "t {t}: {q} vs {p}");
        }
        // the closed form against quadrature, from the sublayer to far out in the log layer
        for chi in [1e-6, 0.01, 0.41, 2.0, 4.1, 8.2, 41.0, 410.0, 4.1e4, 4.1e9] {
            let (a, b) = (law.phi(chi), phi_by_quadrature(chi));
            assert!((a / b - 1.0).abs() < 1e-11, "χ {chi}: {a} vs {b}");
        }
        // u+ = y+ in the sublayer; the log law with B = 5.03 far out; TMR's SA profile at
        // x = 0.97 in the buffer layer (y+ 9.984: u+ 8.9428; y+ 19.846: 12.1598)
        assert!((law.u_plus(0.5) / 0.5 - 1.0).abs() < 1e-6);
        let yp = 1e8;
        assert!(
            (law.u_plus(yp) - yp.ln() / KAPPA - 5.0334).abs() < 1e-3,
            "{}",
            law.u_plus(yp)
        );
        assert!((law.u_plus(9.984) / 8.9428 - 1.0).abs() < 5e-4);
        assert!((law.u_plus(19.846) / 12.1598 - 1.0).abs() < 5e-4);
        // above Spalding's law in the buffer layer: 8.95 against 8.36 at y+ 10
        assert!(law.u_plus(10.0) - super::super::Spalding.u_plus(10.0) > 0.55);
        // the friction velocity satisfies the law, from u d/ν = 1e-8 to 1e12
        let (nu, d) = (1e-6, 1e-3);
        assert_eq!(law.friction_velocity(0.0, d, nu), 0.0);
        for re in [1e-8, 1e-2, 1.0, 30.0, 1e3, 2e4, 1e6, 1e9, 1e12] {
            let u = re * nu / d;
            let ut = law.friction_velocity(u, d, nu);
            let (up, yp) = (u / ut, d * ut / nu);
            assert!(
                ut.is_finite() && (law.u_plus(yp) / up - 1.0).abs() < 1e-12,
                "Re {re}: u+ {up}, y+ {yp}"
            );
        }
    }

    #[test]
    fn mean_viscosity_of_a_linear_nu_tilde() {
        let law = SaWallLaw::new();
        let nu = 2e-7;
        // equal ends: ν + ν_t of that ν̃, on both branches
        for chi in [0.0, 1.0, 7.1, 300.0] {
            let v = chi * nu;
            let exact = nu + v * fv1(chi);
            assert!((law.mean_viscosity(v, v, nu) / exact - 1.0).abs() < 1e-12);
            let w = v * (1.0 + 2e-3) + 2e-3 * nu;
            assert!((law.mean_viscosity(v, w, nu) / law.mean_viscosity(w, v, nu) - 1.0).abs() < 1e-12);
        }
        // the constant-stress layer of the wall law: between y+ 5 and 17 the mean viscosity
        // carries u_τ² across exactly u+(17) − u+(5)
        let (a, b) = (5.0, 17.0);
        let mean = law.mean_viscosity(KAPPA * a * nu, KAPPA * b * nu, nu) / nu;
        let du = law.u_plus(b) - law.u_plus(a);
        assert!((mean * du / (b - a) - 1.0).abs() < 1e-12, "{mean} {du}");
        // both branches (Simpson's rule for close ends, the closed form otherwise) against a
        // fine quadrature of the mean of 1/(1 + χ f_v1)
        let fine = |x: f64, y: f64| {
            let n = 400;
            let h = (y - x) / n as f64;
            let g = |t: f64| 1.0 / (1.0 + t * fv1(t));
            let mut s = g(x) + g(y);
            for i in 1..n {
                s += if i % 2 == 1 { 4.0 } else { 2.0 } * g(x + i as f64 * h);
            }
            nu * 3.0 * n as f64 / s
        };
        for x in [0.5, 4.0, 40.0] {
            for rel in [1e-6, 0.999e-3, 1.001e-3, 0.1, 3.0] {
                let y = x + rel * (1.0 + x);
                let (a, b) = (law.mean_viscosity(x * nu, y * nu, nu), fine(x, y));
                assert!((a / b - 1.0).abs() < 1e-9, "χ {x} to {y}: {a} vs {b}");
            }
        }
    }

    #[test]
    fn inner_layer_solution() {
        // ν̃ = κ u_τ y makes S̃ = u_τ/(κ y) in the viscous sublayer (du/dy = u_τ²/ν), the design
        // of f_v2, and r = 1 there.
        let (nu, u_tau) = (1e-6, 0.05);
        for yp in [0.05, 0.2, 0.5, 1.0] {
            let y = yp * nu / u_tau;
            let nt = KAPPA * u_tau * y;
            let omega = u_tau * u_tau / nu;
            let st = s_tilde(omega, nt * fv2(nt / nu) / (KAPPA * KAPPA * y * y));
            let target = u_tau / (KAPPA * y);
            assert!(
                (st / target - 1.0).abs() < 0.02 * yp.max(0.1),
                "y+ {yp}: {st} vs {target}"
            );
            assert!((r_of(nt, st, y) - 1.0).abs() < 0.02 * yp.max(0.1));
        }
        // and in the log layer (du/dy = u_τ/(κ y), f_v2 → 0)
        let y = 1000.0 * nu / u_tau;
        let nt = KAPPA * u_tau * y;
        let st = s_tilde(u_tau / (KAPPA * y), nt * fv2(nt / nu) / (KAPPA * KAPPA * y * y));
        assert!((st / (u_tau / (KAPPA * y)) - 1.0).abs() < 0.01);
    }
}
