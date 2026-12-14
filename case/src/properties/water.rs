// SPDX-License-Identifier: AGPL-3.0-or-later
//! Water and steam: the reference correlations of their viscosity and thermal conductivity
//! (IAPWS), the density of liquid water at 1 atm (Kell 1975) and its specific heat
//! (Incropera & DeWitt).
//!
//! * Viscosity: IAPWS R12-08 (2008), "Release on the IAPWS Formulation 2008 for the Viscosity
//!   of Ordinary Water Substance"; Huber, Perkins, Laesecke, Friend, Sengers, Assael, Metaxa,
//!   Vogel, Mareš & Miyagawa (2009), J. Phys. Chem. Ref. Data 38, 101–125. μ = μ₀(T) μ₁(T, ρ)
//!   in reduced form (T* = 647.096 K, ρ* = 322 kg/m³, μ* = 1 μPa·s), without the critical
//!   enhancement μ₂ (= 1 for industrial use, the release says).
//! * Thermal conductivity: IAPWS R15-11 (2011), "Release on the IAPWS Formulation 2011 for the
//!   Thermal Conductivity of Ordinary Water Substance"; Huber, Perkins, Friend, Sengers,
//!   Assael, Metaxa, Miyagawa, Hellmann & Vogel (2012), J. Phys. Chem. Ref. Data 41, 033102.
//!   λ = λ₀(T) λ₁(T, ρ) (λ* = 1 mW/(m·K)); the critical enhancement λ₂ is left out: it matters
//!   only near the critical point (647 K, 22 MPa), far from water at 1 atm.
//! * Density of liquid water at 1 atm, 0–150 °C: Kell (1975), "Density, thermal expansivity,
//!   and compressibility of liquid water from 0° to 150 °C", J. Chem. Eng. Data 20, 97–105,
//!   eq. (16): ρ = (a₀ + a₁ t + … + a₅ t⁵)/(1 + b t), t in °C.
//! * Specific heat of liquid water: Incropera & DeWitt, *Fundamentals of Heat and Mass
//!   Transfer*, Table A.6 (saturated water), 273.15–400 K, linear between the rows.
//!
//! Steam at 1 atm takes the same IAPWS correlations at its ideal-gas density p M/(R T).
//!
//! Written from the releases and papers cited, not from any CFD code.

use crate::gas::R_UNIVERSAL;

/// Critical temperature of water, K (the IAPWS reducing temperature).
pub const T_CRITICAL: f64 = 647.096;
/// The IAPWS reducing density, kg/m³.
pub const RHO_REDUCING: f64 = 322.0;
/// Molar mass of water, kg/mol (IAPWS-95).
pub const MOLAR_MASS: f64 = 0.018_015_268;
/// Standard atmosphere, Pa.
pub const ATMOSPHERE: f64 = 101_325.0;

const H0: [f64; 4] = [1.677_52, 2.204_62, 0.636_656_4, -0.241_605];

/// H_ij of the IAPWS 2008 viscosity, i = 0…5 (rows) and j = 0…6 (columns).
const H1: [[f64; 7]; 6] = [
    [5.200_94e-1, 2.225_31e-1, -2.813_78e-1, 1.619_13e-1, -3.253_72e-2, 0.0, 0.0],
    [8.508_95e-2, 9.991_15e-1, -9.068_51e-1, 2.573_99e-1, 0.0, 0.0, 0.0],
    [-1.083_74, 1.887_97, -7.724_79e-1, 0.0, 0.0, 0.0, 0.0],
    [-2.895_55e-1, 1.266_13, -4.898_37e-1, 0.0, 6.984_52e-2, 0.0, -4.356_73e-3],
    [0.0, 0.0, -2.570_40e-1, 0.0, 0.0, 8.721_02e-3, 0.0],
    [0.0, 1.205_73e-1, 0.0, 0.0, 0.0, 0.0, -5.932_64e-4],
];

const L0: [f64; 5] = [2.443_221e-3, 1.323_095e-2, 6.770_357e-3, -3.454_586e-3, 4.096_266e-4];

/// L_ij of the IAPWS 2011 thermal conductivity, i = 0…4 (rows) and j = 0…5 (columns).
const L1: [[f64; 6]; 5] = [
    [1.603_973_57, -0.646_013_523, 0.111_443_906, 0.102_997_357, -0.050_412_363_4, 0.006_098_592_58],
    [2.337_718_42, -2.788_437_78, 1.536_161_67, -0.463_045_512, 0.083_282_701_9, -0.007_192_012_45],
    [2.196_505_29, -4.545_807_85, 3.557_772_44, -1.409_449_78, 0.275_418_278, -0.020_593_881_6],
    [-1.210_513_78, 1.608_129_89, -0.621_178_141, 0.071_637_322_4, 0.0, 0.0],
    [-2.720_337_0, 4.575_863_31, -3.183_692_45, 1.116_834_8, -0.192_683_05, 0.012_913_842],
];

/// Viscosity of water or steam, Pa·s, at temperature `t` (K) and density `rho` (kg/m³), by the
/// IAPWS 2008 formulation (μ₂ = 1).
pub fn viscosity(t: f64, rho: f64) -> f64 {
    let tb = t.max(1.0) / T_CRITICAL;
    let rb = rho.max(0.0) / RHO_REDUCING;
    let mu0 = 100.0 * tb.sqrt() / H0.iter().enumerate().map(|(i, h)| h / tb.powi(i as i32)).sum::<f64>();
    let (x, y) = (1.0 / tb - 1.0, rb - 1.0);
    let mut sum = 0.0;
    for (i, row) in H1.iter().enumerate() {
        let inner: f64 = row.iter().rev().fold(0.0, |acc, h| acc * y + h);
        sum += x.powi(i as i32) * inner;
    }
    1e-6 * mu0 * (rb * sum).exp()
}

/// Thermal conductivity of water or steam, W/(m·K), at temperature `t` (K) and density `rho`
/// (kg/m³), by the IAPWS 2011 formulation without its critical enhancement.
pub fn conductivity(t: f64, rho: f64) -> f64 {
    let tb = t.max(1.0) / T_CRITICAL;
    let rb = rho.max(0.0) / RHO_REDUCING;
    let l0 = tb.sqrt() / L0.iter().enumerate().map(|(k, l)| l / tb.powi(k as i32)).sum::<f64>();
    let (x, y) = (1.0 / tb - 1.0, rb - 1.0);
    let mut sum = 0.0;
    for (i, row) in L1.iter().enumerate() {
        let inner: f64 = row.iter().rev().fold(0.0, |acc, l| acc * y + l);
        sum += x.powi(i as i32) * inner;
    }
    1e-3 * l0 * (rb * sum).exp()
}

/// The temperatures (K) of Kell's density of liquid water: 0–150 °C.
pub const KELL_RANGE: (f64, f64) = (273.15, 423.15);

/// Density of liquid water at 1 atm, kg/m³, by Kell (1975), eq. (16), held at the ends of its
/// range, 0–150 °C.
pub fn liquid_density(t: f64) -> f64 {
    let c = t.clamp(KELL_RANGE.0, KELL_RANGE.1) - 273.15;
    let num = 999.839_52 + c * (16.945_176 + c * (-7.987_040_1e-3 + c * (-46.170_461e-6 + c * (105.563_02e-9 + c * -280.542_53e-12))));
    num / (1.0 + 16.879_850e-3 * c)
}

/// Viscosity of liquid water at 1 atm, Pa·s: IAPWS 2008 at Kell's density.
pub fn liquid_viscosity(t: f64) -> f64 {
    let t = t.clamp(KELL_RANGE.0, KELL_RANGE.1);
    viscosity(t, liquid_density(t))
}

/// Thermal conductivity of liquid water at 1 atm, W/(m·K): IAPWS 2011 at Kell's density.
pub fn liquid_conductivity(t: f64) -> f64 {
    let t = t.clamp(KELL_RANGE.0, KELL_RANGE.1);
    conductivity(t, liquid_density(t))
}

/// Specific heat of saturated liquid water, (K, J/(kg·K)): Incropera & DeWitt, Table A.6.
pub const LIQUID_SPECIFIC_HEAT: [(f64, f64); 13] = [
    (273.15, 4217.0),
    (280.0, 4198.0),
    (290.0, 4184.0),
    (300.0, 4179.0),
    (310.0, 4178.0),
    (320.0, 4180.0),
    (330.0, 4184.0),
    (340.0, 4188.0),
    (350.0, 4195.0),
    (360.0, 4203.0),
    (370.0, 4214.0),
    (380.0, 4226.0),
    (400.0, 4256.0),
];

/// The temperatures (K) of the IAPWS correlations for steam at 1 atm: from the boiling point
/// to the formulations' upper limit, 1173.15 K.
pub const STEAM_RANGE: (f64, f64) = (373.15, 1173.15);

/// Density of steam at 1 atm as an ideal gas, kg/m³.
pub fn steam_density(t: f64) -> f64 {
    ATMOSPHERE * MOLAR_MASS / (R_UNIVERSAL * t.max(1.0))
}

/// Viscosity of steam at 1 atm, Pa·s: IAPWS 2008 at the ideal-gas density.
pub fn steam_viscosity(t: f64) -> f64 {
    viscosity(t, steam_density(t))
}

/// Thermal conductivity of steam at 1 atm, W/(m·K): IAPWS 2011 at the ideal-gas density.
pub fn steam_conductivity(t: f64) -> f64 {
    conductivity(t, steam_density(t))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs()
    }

    /// IAPWS R12-08, Table 4: the check values of the formulation (μ₂ = 1), μPa·s.
    #[test]
    fn viscosity_matches_the_iapws_check_values() {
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
            let v = 1e6 * viscosity(t, rho);
            assert!((v - mu).abs() < 1e-6, "T {t} K, ρ {rho} kg/m³: {v} μPa·s against {mu}");
        }
    }

    /// IAPWS R15-11, Table 4: the check values of the formulation without the critical
    /// enhancement (λ̄₂ = 0), mW/(m·K).
    #[test]
    fn conductivity_matches_the_iapws_check_values() {
        let table = [(298.15, 0.0, 18.434_188_3), (298.15, 998.0, 607.712_868), (298.15, 1200.0, 799.038_144), (873.15, 0.0, 79.103_465_9)];
        for (t, rho, k) in table {
            let v = 1e3 * conductivity(t, rho);
            assert!((v - k).abs() < 1e-6, "T {t} K, ρ {rho} kg/m³: {v} mW/(m·K) against {k}");
        }
    }

    /// Kell (1975): the density maximum, 999.972 kg/m³ near 4 °C, and 998.20 kg/m³ at 20 °C.
    #[test]
    fn kell_density_of_liquid_water() {
        assert!((liquid_density(277.13) - 999.972).abs() < 2e-3, "{}", liquid_density(277.13));
        assert!((liquid_density(293.15) - 998.20).abs() < 0.01, "{}", liquid_density(293.15));
        assert!(liquid_density(277.13) > liquid_density(273.15) && liquid_density(277.13) > liquid_density(281.15));
        assert!(liquid_density(373.15) < 960.0 && liquid_density(373.15) > 957.0, "{}", liquid_density(373.15));
    }

    /// Liquid water at 1 atm against Incropera & DeWitt, Table A.6 (saturated liquid): μ at
    /// 300 K 855 μPa·s and at 350 K 365 μPa·s, λ at 300 K 0.613 and at 350 K 0.668 W/(m·K),
    /// within 1.5 %.
    #[test]
    fn liquid_water_at_one_atmosphere() {
        assert!(near(liquid_viscosity(300.0), 855e-6, 0.015), "{}", liquid_viscosity(300.0));
        assert!(near(liquid_viscosity(350.0), 365e-6, 0.015), "{}", liquid_viscosity(350.0));
        assert!(near(liquid_conductivity(300.0), 0.613, 0.015), "{}", liquid_conductivity(300.0));
        assert!(near(liquid_conductivity(350.0), 0.668, 0.015), "{}", liquid_conductivity(350.0));
    }
}
