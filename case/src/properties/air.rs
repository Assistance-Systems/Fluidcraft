// SPDX-License-Identifier: AGPL-3.0-or-later
//! Air: the reference correlations of its viscosity and thermal conductivity by Lemmon &
//! Jacobsen (2004), "Viscosity and thermal conductivity equations for nitrogen, oxygen, argon,
//! and air", Int. J. Thermophys. 25(1), 21–69, and its specific heat as the ideal-gas mixture of
//! nitrogen, oxygen and argon from their NASA polynomials.
//!
//! ```text
//! η⁰(T)   = 0.0266958 √(M T) / (σ² Ω(T*)),  ln Ω = Σ_{i=0}^{4} b_i (ln T*)^i   μPa·s (eqs. 2–4)
//! η       = η⁰(T) + η^r(τ, δ)                                                 (eq. 1)
//! λ⁰(T)   = N₁ η⁰(T)/(1 μPa·s) + N₂ τ^t₂ + N₃ τ^t₃                       mW/(m·K) (eq. 5)
//! λ       = λ⁰(T) + λ^r(τ, δ)          (critical enhancement λ^c left out)    (eq. 6)
//! η^r, λ^r = Σ N_i τ^t_i δ^d_i exp(−γ_i δ^l_i),  γ_i = 0 if l_i = 0, else 1   (eqs. 7, 8)
//! τ = T_c/T,  δ = ρ/ρ_c
//! ```
//!
//! with the parameters of air from the paper's Tables I–IV: M = 28.9586 g/mol, σ = 0.360 nm,
//! ε/k = 103.3 K, T_c = 132.6312 K and ρ_c = 10.4477 mol/dm³ (the maxcondentherm point of the
//! mixture's equation of state). The critical enhancement only matters within some kelvin of
//! that point; at 1 atm and above 100 K it is below 0.1 %. The flow solvers take air at
//! 1 atm, its molar density p/(R T).
//!
//! The composition for the specific heat: 78.12 % N₂, 20.96 % O₂ and 0.92 % Ar by mole
//! (Lemmon, Jacobsen, Penoncello & Friend 2000, J. Phys. Chem. Ref. Data 29, 331–385), N₂ and
//! O₂ from the NASA polynomials of [`crate::combustion::thermo`], argon monatomic
//! (c_p = 5/2 R).
//!
//! Written from the paper cited, not from any CFD code.

use crate::combustion::thermo;
use crate::gas::R_UNIVERSAL;

/// Molar mass of air, g/mol (Lemmon et al. 2000).
pub const MOLAR_MASS: f64 = 28.9586;
/// Lennard-Jones σ of air, nm, and ε/k, K (Lemmon & Jacobsen 2004, Table I).
pub const SIGMA: f64 = 0.360;
pub const EPSILON: f64 = 103.3;
/// Reducing temperature (K) and molar density (mol/dm³) of air.
pub const T_C: f64 = 132.6312;
pub const RHO_C: f64 = 10.4477;
/// The temperatures (K) the paper's equations are fitted over for air: 70–2000 K; the flow
/// solvers hold the values beyond.
pub const RANGE: (f64, f64) = (70.0, 2000.0);

const B: [f64; 5] = [0.431, -0.4623, 0.084_06, 0.005_341, -0.003_31];
/// (N, t, d, l) of the residual viscosity of air (Table II).
const ETA_R: [(f64, f64, i32, i32); 5] = [(10.72, 0.2, 1, 0), (1.122, 0.05, 4, 0), (0.002_019, 2.4, 9, 0), (-8.876, 0.6, 1, 1), (-0.029_16, 3.6, 8, 1)];
/// N₁, N₂, t₂, N₃, t₃ of the dilute-gas conductivity of air (Table III).
const LAMBDA_0: (f64, f64, f64, f64, f64) = (1.308, 1.405, -1.1, -1.036, -0.3);
/// (N, t, d, l) of the residual conductivity of air (Table III).
const LAMBDA_R: [(f64, f64, i32, i32); 6] = [(8.743, 0.1, 1, 0), (14.76, 0.0, 2, 0), (-16.62, 0.5, 3, 2), (3.793, 2.7, 7, 2), (-6.142, 0.3, 7, 2), (-0.3778, 1.3, 11, 2)];

/// Mole fractions of N₂, O₂ and Ar in air.
pub const COMPOSITION: [f64; 3] = [0.7812, 0.2096, 0.0092];

fn residual(terms: &[(f64, f64, i32, i32)], tau: f64, delta: f64) -> f64 {
    terms.iter().map(|&(n, t, d, l)| n * tau.powf(t) * delta.powi(d) * if l == 0 { 1.0 } else { (-delta.powi(l)).exp() }).sum()
}

/// Dilute-gas viscosity of air, μPa·s.
fn eta0(t: f64) -> f64 {
    let ls = (t / EPSILON).ln();
    let omega = B.iter().rev().fold(0.0, |acc, b| acc * ls + b).exp();
    0.026_695_8 * (MOLAR_MASS * t).sqrt() / (SIGMA * SIGMA * omega)
}

/// Viscosity of air, Pa·s, at temperature `t` (K) and molar density `rho` (mol/dm³).
pub fn viscosity(t: f64, rho: f64) -> f64 {
    let t = t.max(1.0);
    1e-6 * (eta0(t) + residual(&ETA_R, T_C / t, rho / RHO_C))
}

/// Thermal conductivity of air, W/(m·K), at temperature `t` (K) and molar density `rho`
/// (mol/dm³), without the critical enhancement.
pub fn conductivity(t: f64, rho: f64) -> f64 {
    let t = t.max(1.0);
    let tau = T_C / t;
    let (n1, n2, t2, n3, t3) = LAMBDA_0;
    let l0 = n1 * eta0(t) + n2 * tau.powf(t2) + n3 * tau.powf(t3);
    1e-3 * (l0 + residual(&LAMBDA_R, tau, rho / RHO_C))
}

/// Molar density of air at 1 atm as an ideal gas, mol/dm³.
pub fn molar_density(t: f64) -> f64 {
    1e-3 * 101_325.0 / (R_UNIVERSAL * t.max(1.0))
}

/// Viscosity of air at 1 atm, Pa·s.
pub fn viscosity_1atm(t: f64) -> f64 {
    viscosity(t, molar_density(t))
}

/// Thermal conductivity of air at 1 atm, W/(m·K).
pub fn conductivity_1atm(t: f64) -> f64 {
    conductivity(t, molar_density(t))
}

/// Specific heat of air as an ideal gas, J/(kg·K).
pub fn specific_heat(t: f64) -> f64 {
    let (n2, o2) = (thermo::thermo("n2").expect("nitrogen"), thermo::thermo("o2").expect("oxygen"));
    let cp = COMPOSITION[0] * n2.cp_molar(t) + COMPOSITION[1] * o2.cp_molar(t) + COMPOSITION[2] * 2.5 * R_UNIVERSAL;
    cp / (1e-3 * MOLAR_MASS)
}

/// Sensible enthalpy of air as an ideal gas, h(T) − h(298.15 K), J/kg.
pub fn enthalpy(t: f64) -> f64 {
    let (n2, o2) = (thermo::thermo("n2").expect("nitrogen"), thermo::thermo("o2").expect("oxygen"));
    let t0 = thermo::T_STANDARD;
    let h = COMPOSITION[0] * (n2.h_molar(t) - n2.h_molar(t0)) + COMPOSITION[1] * (o2.h_molar(t) - o2.h_molar(t0)) + COMPOSITION[2] * 2.5 * R_UNIVERSAL * (t - t0);
    h / (1e-3 * MOLAR_MASS)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Lemmon & Jacobsen (2004), Table V: the check values of air, (T K, ρ mol/dm³, η μPa·s,
    /// λ mW/(m·K)). The viscosity to the six figures the table gives. The conductivity of the
    /// dilute gas too; the dense points hold the critical enhancement, which is left out here
    /// (it vanishes in the dilute gas): within 0.5 % in the liquid at 100 K and in the gas at
    /// 300 K, and up to 5 % below the table at 200 K and 10 mol/dm³, the critical density. The
    /// table's point at 132.64 K and 10.4 mol/dm³, at the critical point itself, is left out.
    #[test]
    fn air_matches_the_check_values_of_lemmon_and_jacobsen() {
        let table =
            [(100.0, 0.0, 7.095_59, 9.359_02), (300.0, 0.0, 18.5230, 26.3529), (100.0, 28.0, 107.923, 119.221), (200.0, 10.0, 21.1392, 35.3185), (300.0, 5.0, 21.3241, 32.6062)];
        for (t, rho, eta, lambda) in table {
            let (e, l) = (1e6 * viscosity(t, rho), 1e3 * conductivity(t, rho));
            assert!((e - eta).abs() < 2e-5 * eta, "T {t} K, ρ {rho}: η {e} against {eta}");
            let tol = match rho {
                0.0 => 2e-5,
                10.0 => 5e-2,
                _ => 5e-3,
            };
            assert!((l - lambda).abs() < tol * lambda && l <= lambda * (1.0 + 2e-5), "T {t} K, ρ {rho}: λ {l} against {lambda}");
        }
    }

    /// Air at 1 atm against Incropera & DeWitt, Table A.4 (μ 184.6, 270.1, 424.4 μPa·s and
    /// λ 26.3, 40.7, 66.7 mW/(m·K) at 300, 500 and 1000 K): within 3 %.
    #[test]
    fn air_at_one_atmosphere_against_the_handbook() {
        for (t, mu, k) in [(300.0, 184.6e-7, 26.3e-3), (500.0, 270.1e-7, 40.7e-3), (1000.0, 424.4e-7, 66.7e-3)] {
            let (m, l) = (viscosity_1atm(t), conductivity_1atm(t));
            assert!((m - mu).abs() < 0.03 * mu, "μ({t} K) = {m}");
            assert!((l - k).abs() < 0.03 * k, "λ({t} K) = {l}");
        }
    }

    /// The ideal-gas specific heat of air: 1.007 kJ/(kg·K) at 300 K and 1.141 at 1000 K
    /// (Incropera & DeWitt, Table A.4), within 0.5 %; the enthalpy is its integral.
    #[test]
    fn specific_heat_and_enthalpy_of_air() {
        assert!((specific_heat(300.0) - 1007.0).abs() < 5.0, "{}", specific_heat(300.0));
        assert!((specific_heat(1000.0) - 1141.0).abs() < 6.0, "{}", specific_heat(1000.0));
        assert!(enthalpy(298.15).abs() < 1e-9);
        let (a, b) = (500.0, 501.0);
        assert!(((enthalpy(b) - enthalpy(a)) - specific_heat(500.5)).abs() < 1e-3 * specific_heat(500.5));
    }
}
