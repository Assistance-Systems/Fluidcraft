// SPDX-License-Identifier: AGPL-3.0-or-later
//! The reference correlations of the material properties against the check values their
//! authors publish, for the validation cases `props-air-transport` and `props-water-viscosity`
//! (their `reference.csv` holds the same numbers):
//!
//! * air: Lemmon & Jacobsen (2004), Viscosity and thermal conductivity equations for nitrogen,
//!   oxygen, argon, and air, Int. J. Thermophys. 25, 21–69, Table V;
//! * water: IAPWS R12-08 (2008), Release on the IAPWS Formulation 2008 for the Viscosity of
//!   Ordinary Water Substance, Table 4 (no critical enhancement, μ₂ = 1).
//!
//! `cargo test -p fluidcraft-case --test property_correlations` (well under a second).

use fluidcraft_case::properties::{air, water, Fluid, Property};

/// Lemmon & Jacobsen (2004), Table V: the viscosity of air at five (T, ρ) points, to the six
/// figures the table gives, and the conductivity of the dilute gas (the dense points hold the
/// critical enhancement, which FluidCraft leaves out; it vanishes in the dilute gas).
#[test]
fn air_transport_against_lemmon_and_jacobsen() {
    // (T K, ρ mol/dm³, η μPa·s)
    for (t, rho, eta) in [(100.0, 0.0, 7.095_59), (300.0, 0.0, 18.5230), (100.0, 28.0, 107.923), (200.0, 10.0, 21.1392), (300.0, 5.0, 21.3241)] {
        let e = 1e6 * air::viscosity(t, rho);
        println!("air viscosity at {t} K, {rho} mol/dm3: {e:.6} uPa s (Table V: {eta})");
        assert!((e - eta).abs() < 2e-5 * eta, "η({t} K, {rho} mol/dm³) = {e} μPa·s, Table V {eta}");
    }
    // (T K, λ mW/(m·K)) at ρ = 0
    for (t, lambda) in [(100.0, 9.359_02), (300.0, 26.3529)] {
        let l = 1e3 * air::conductivity(t, 0.0);
        println!("air conductivity at {t} K, dilute: {l:.5} mW/(m K) (Table V: {lambda})");
        assert!((l - lambda).abs() < 2e-5 * lambda, "λ({t} K) = {l} mW/(m·K), Table V {lambda}");
    }
    // what a material with air's reference correlation takes: the gas at 1 atm
    let mu = Fluid::Air.value(Property::Viscosity, 300.0);
    assert!((mu - 18.5e-6).abs() < 0.1e-6, "{mu}");
}

/// IAPWS R12-08, Table 4: the viscosity of water and steam at eleven (T, ρ) points, to the
/// table's 1e-6 μPa·s; and liquid water at 20 °C and 1 atm, 1001.6 μPa·s, as a material with
/// water's reference correlation takes it (at Kell's density).
#[test]
fn water_viscosity_against_iapws() {
    // (T K, ρ kg/m³, μ μPa·s)
    let table = [
        (298.15, 998.0, 889.735_100),
        (298.15, 1200.0, 1_437.649_467),
        (373.15, 1000.0, 307.883_622),
        (433.15, 1.0, 14.538_324),
        (433.15, 1000.0, 217.685_358),
        (873.15, 1.0, 32.619_287),
        (873.15, 100.0, 35.802_262),
        (873.15, 600.0, 77.430_195),
        (1173.15, 1.0, 44.217_245),
        (1173.15, 100.0, 47.640_433),
        (1173.15, 400.0, 64.154_608),
    ];
    for (t, rho, mu) in table {
        let v = 1e6 * water::viscosity(t, rho);
        println!("water viscosity at {t} K, {rho} kg/m3: {v:.6} uPa s (Table 4: {mu})");
        assert!((v - mu).abs() < 1e-6, "μ({t} K, {rho} kg/m³) = {v} μPa·s, Table 4 {mu}");
    }
    let l = 1e6 * Fluid::Water.value(Property::Viscosity, 293.15);
    assert!((l - 1001.6).abs() < 0.002 * 1001.6, "liquid water at 20 °C: {l} μPa·s");
}
