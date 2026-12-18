// SPDX-License-Identifier: AGPL-3.0-or-later
//! The coalescence kernel of Prince & Blanch (1990, *Bubble coalescence and break-up in air-sparged bubble columns*, AIChE J. 36(10),
//! 1485–1499) of the population balance against its published formula, one number at a time.
//!
//! Two bubbles of diameters d_j and d_k in turbulence of dissipation rate ε merge at the rate h = θ λ per pair of bubbles per volume: the
//! turbulent collision rate θ = (π/4)(d_j + d_k)² (u_j² + u_k²)^½ with u = 1.4 ε^⅓ d^⅓, times the efficiency λ = exp(−t/τ), where
//! t = (r³ρ_c/(16σ))^½ ln(h₀/h_f) is the time the liquid film between them needs to drain (Kirkpatrick & Lockett 1974), τ = r^⅔/ε^⅓ the time
//! they stay in contact and r = ½(1/r_j + 1/r_k)⁻¹ their equivalent radius, r_j = d_j/2. The efficiency is the plain exponential of the ratio
//! of the two times: an earlier version of the code took the square root of the ratio (a pair of 4 mm bubbles at 1 W/kg then merged 19 %
//! less often than published), which the kernel's own documentation and the paper do not have.
//!
//! The rate is found from the sources of one very short step: from a cell that holds only the first of three classes whose volumes double,
//! two bubbles of the first class make exactly one of the second, so the second class's volume fraction grows by ½ h₀₀ n₀² x₁ Δt (n₀ the
//! number of bubbles of the first class per m³, x₁ the volume of the second class's bubble). The expected rate is written out below from the
//! formulas above, not taken from the code.

use fluidcraft_case::eulerian_pop::{Breakup, Coalescence};
use fluidcraft_fv::eulerian::popbal::{PopBal, PopSettings};
use std::f64::consts::PI;

const RHO_C: f64 = 998.0;
const NU_C: f64 = 1.0e-6;
const SIGMA: f64 = 0.072;
/// Film thicknesses of the paper, m.
const FILMS: (f64, f64) = (1e-4, 1e-8);

/// The rate of two bubbles of the first class of three whose volumes double, from `PopBal::cell_sources` over a step of 1 ns.
fn measured_pair_rate(eps: f64, scale: f64, d0: f64, factor: f64, films: (f64, f64)) -> f64 {
    let diameters: Vec<f64> = (0..3).map(|i| d0 * 2f64.powf(i as f64 / 3.0)).collect();
    let coalescence = Coalescence::PrinceBlanch { initial_film: films.0, final_film: films.1, factor };
    let settings = PopSettings { diameters: diameters.clone(), breakup: Breakup::None, coalescence, eps_floor: 0.0, diameter: d0 };
    let alpha = 0.05;
    let pop = PopBal::new(settings, &[alpha], 0);
    let dt = 1e-9;
    let out = pop.cell_sources(vec![alpha, 0.0, 0.0], dt, eps, scale, alpha, RHO_C, NU_C, SIGMA);
    // the volume of a bubble of class i at this scale
    let x = |i: usize| PI / 6.0 * diameters[i].powi(3) * scale;
    let n0 = alpha / x(0);
    // class 1 gains r x_1 dt with r = ½ h n_0²
    2.0 * out[1] / (dt * n0 * n0 * x(1))
}

/// The collision rate θ, the efficiency λ and the ratio t/τ of two bubbles of the same diameter, from the formulas of the paper.
fn published_pair(eps: f64, scale: f64, d0: f64, films: (f64, f64)) -> (f64, f64, f64) {
    let d = d0 * scale.cbrt();
    let u = 1.4 * eps.cbrt() * d.cbrt();
    let theta = PI / 4.0 * (2.0 * d).powi(2) * (2.0 * u * u).sqrt();
    // r = ½ (2/d + 2/d)⁻¹ = d/8
    let r = d / 8.0;
    let t = (r.powi(3) * RHO_C / (16.0 * SIGMA)).sqrt() * (films.0 / films.1).ln();
    let tau = r.powf(2.0 / 3.0) / eps.cbrt();
    let ratio = t / tau;
    (theta, (-ratio).exp(), ratio)
}

#[test]
fn the_efficiency_of_prince_and_blanch_is_the_exponential_of_minus_the_drainage_time_over_the_contact_time() {
    // (dissipation rate W/kg, volume scale of the bubbles, diameter of the first class m, factor, film thicknesses): the ratio of the times
    // runs from 0.06 to 3.2, so both a long and a short contact against the drainage are met
    let cases = [
        (0.01, 1.0, 2e-3, 1.0, FILMS),
        (1.0, 1.0, 4e-3, 1.0, FILMS),
        (50.0, 1.0, 8e-3, 1.0, FILMS),
        (1.0, 0.8, 4e-3, 1.0, FILMS),
        (10.0, 1.25, 1e-3, 3.0, FILMS),
        (1e-3, 1.0, 6e-3, 1.0, FILMS),
        (200.0, 1.0, 3e-3, 0.5, FILMS),
        (1.0, 1.0, 4e-3, 1.0, (1e-5, 1e-8)),
    ];
    for &(eps, scale, d0, factor, films) in &cases {
        let measured = measured_pair_rate(eps, scale, d0, factor, films);
        let (theta, lambda, ratio) = published_pair(eps, scale, d0, films);
        let expected = factor * theta * lambda;
        let err = (measured / expected - 1.0).abs();
        assert!(
            err < 1e-6,
            "eps {eps}, scale {scale}, d {d0}, factor {factor}, films {films:?}: rate {measured:.6e} against the published {expected:.6e} (relative {err:.2e}), t/tau {ratio:.3}"
        );
        // the test can tell the plain ratio from its square root: they differ by more than 10 % of the efficiency in every case above
        let root = (-ratio.sqrt()).exp();
        assert!((lambda - root).abs() > 0.1 * lambda, "the case does not tell the two forms apart: t/tau {ratio:.3}, {lambda:.4} against {root:.4}");
    }
}
