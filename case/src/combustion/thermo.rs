// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thermodynamics of the gases that react: their elements, molar masses, heats of formation and
//! specific heats as functions of temperature (NASA 7-coefficient polynomials), and what follows
//! for a mixture: its enthalpy and specific heat, the temperature of a given enthalpy, the
//! elements it holds, the heat a fuel gives, and the adiabatic flame temperature.
//!
//! The polynomials (McBride, Gordon & Reno 1993, NASA TM-4513, for the form):
//!
//! ```text
//! c_p/R = a₁ + a₂ T + a₃ T² + a₄ T³ + a₅ T⁴
//! h/(R T) = a₁ + a₂ T/2 + a₃ T²/3 + a₄ T³/4 + a₅ T⁴/5 + a₆/T
//! s°/R = a₁ ln T + a₂ T + a₃ T²/2 + a₄ T³/3 + a₅ T⁴/4 + a₇
//! ```
//!
//! with one set of a₁…a₇ below 1000 K and one above. h is the absolute (standard) enthalpy: at
//! 298.15 K it is the heat of formation, so the heat a reaction gives follows from the same
//! numbers, with no table of heats of reaction. The coefficients are those of the
//! thermodynamic data of GRI-Mech 3.0 (Smith, Golden, Frenklach et al. 1999, Gas Research
//! Institute; http://combustion.berkeley.edu/gri-mech/), which take them from the NASA
//! Lewis/Glenn fits (McBride et al.) and from the TPIS tables (Gurvich, Veyts & Alcock 1989–91)
//! by way of Burcat's database (Burcat & Ruscic 2005, ANL-05/20). The tests check them against
//! the NIST-JANAF tables (Chase 1998): c_p, h_f and s° at 298.15 K, h − h(298.15) up to 2400 K,
//! and that the two ranges meet at 1000 K.
//!
//! Below or above a fit's range the specific heat is held at its value at the end of the range
//! and the enthalpy goes on linearly.
//!
//! Molar masses come from the atoms (IUPAC 2001 standard atomic weights, those of the gas
//! library), so that a balanced reaction conserves mass to round-off.

use crate::gas::R_UNIVERSAL;

/// The elements, in the order of every element array: carbon, hydrogen, oxygen, nitrogen.
pub const ELEMENTS: [&str; 4] = ["C", "H", "O", "N"];
/// Standard atomic weights of C, H, O and N, kg/mol (IUPAC 2001: 12.0107, 1.00794, 15.9994,
/// 14.0067 g/mol; the gas library's molar masses use the same).
pub const ATOMIC_WEIGHTS: [f64; 4] = [0.012_010_7, 0.001_007_94, 0.015_999_4, 0.014_006_7];
/// The reference temperature of heats of formation and of sensible enthalpies, K.
pub const T_STANDARD: f64 = 298.15;
/// The oxygen in air by mole, O₂ : N₂ = 1 : 3.76 (air as 21 % oxygen and 79 % nitrogen, the
/// argon counted as nitrogen; Turns, *An Introduction to Combustion*, 3rd ed., 2012, §2.4).
pub const AIR_N2_PER_O2: f64 = 3.76;

/// The mass fraction of oxygen in air of [`AIR_N2_PER_O2`]: 0.2330.
pub fn air_oxygen() -> f64 {
    let o2 = 2.0 * ATOMIC_WEIGHTS[2];
    let n2 = 2.0 * ATOMIC_WEIGHTS[3];
    o2 / (o2 + AIR_N2_PER_O2 * n2)
}

/// NASA 7-coefficient thermodynamics of one gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Thermo {
    /// The gas library's id ("ch4").
    pub id: &'static str,
    /// Atoms of C, H, O and N in one molecule.
    pub atoms: [f64; 4],
    /// The fit's lowest, middle and highest temperature, K.
    pub range: [f64; 3],
    /// a₁…a₇ from the lowest to the middle temperature.
    pub low: [f64; 7],
    /// a₁…a₇ from the middle to the highest temperature.
    pub high: [f64; 7],
    /// Where the fit comes from (the GRI-Mech 3.0 record's tag).
    pub fit: &'static str,
}

/// The gases with thermodynamics: the fuels, the oxidiser and the products of the global
/// mechanisms ([`super::MECHANISMS`]).
pub const THERMO: [Thermo; 8] = [
    Thermo {
        id: "ch4",
        atoms: [1.0, 4.0, 0.0, 0.0],
        range: [200.0, 1000.0, 3500.0],
        low: [5.149_876_13, -1.367_097_88e-2, 4.918_005_99e-5, -4.847_430_26e-8, 1.666_939_56e-11, -1.024_664_76e4, -4.641_303_76],
        high: [7.485_149_50e-2, 1.339_094_67e-2, -5.732_858_09e-6, 1.222_925_35e-9, -1.018_152_30e-13, -9.468_344_59e3, 1.843_731_80e1],
        fit: "NASA Lewis (L 8/88)",
    },
    Thermo {
        id: "c3h8",
        atoms: [3.0, 8.0, 0.0, 0.0],
        range: [300.0, 1000.0, 5000.0],
        low: [0.933_553_81, 2.642_457_9e-2, 6.105_972_7e-6, -2.197_749_9e-8, 9.514_925_3e-12, -1.395_852_0e4, 1.920_169_1e1],
        high: [7.534_136_8, 1.887_223_9e-2, -6.271_849_1e-6, 9.147_564_9e-10, -4.783_806_9e-14, -1.646_751_6e4, -1.789_234_9e1],
        fit: "NASA Lewis (L 4/85)",
    },
    Thermo {
        id: "h2",
        atoms: [0.0, 2.0, 0.0, 0.0],
        range: [200.0, 1000.0, 3500.0],
        low: [2.344_331_12, 7.980_520_75e-3, -1.947_815_10e-5, 2.015_720_94e-8, -7.376_117_61e-12, -9.179_351_73e2, 6.830_102_38e-1],
        high: [3.337_279_20, -4.940_247_31e-5, 4.994_567_78e-7, -1.795_663_94e-10, 2.002_553_76e-14, -9.501_589_22e2, -3.205_023_31],
        fit: "TPIS (1978)",
    },
    Thermo {
        id: "o2",
        atoms: [0.0, 0.0, 2.0, 0.0],
        range: [200.0, 1000.0, 3500.0],
        low: [3.782_456_36, -2.996_734_16e-3, 9.847_302_01e-6, -9.681_295_09e-9, 3.243_728_37e-12, -1.063_943_56e3, 3.657_675_73],
        high: [3.282_537_84, 1.483_087_54e-3, -7.579_666_69e-7, 2.094_705_55e-10, -2.167_177_94e-14, -1.088_457_72e3, 5.453_231_29],
        fit: "TPIS (1989)",
    },
    Thermo {
        id: "n2",
        atoms: [0.0, 0.0, 0.0, 2.0],
        range: [300.0, 1000.0, 5000.0],
        low: [3.298_677, 1.408_240_4e-3, -3.963_222e-6, 5.641_515e-9, -2.444_854e-12, -1.020_899_9e3, 3.950_372],
        high: [2.926_64, 1.487_976_8e-3, -5.684_76e-7, 1.009_703_8e-10, -6.753_351e-15, -9.227_977e2, 5.980_528],
        fit: "NASA Lewis (121286)",
    },
    Thermo {
        id: "co2",
        atoms: [1.0, 0.0, 2.0, 0.0],
        range: [200.0, 1000.0, 3500.0],
        low: [2.356_773_52, 8.984_596_77e-3, -7.123_562_69e-6, 2.459_190_22e-9, -1.436_995_48e-13, -4.837_196_97e4, 9.901_052_22],
        high: [3.857_460_29, 4.414_370_26e-3, -2.214_814_04e-6, 5.234_901_88e-10, -4.720_841_64e-14, -4.875_916_60e4, 2.271_638_06],
        fit: "NASA Lewis (L 7/88)",
    },
    Thermo {
        id: "h2o",
        atoms: [0.0, 2.0, 1.0, 0.0],
        range: [200.0, 1000.0, 3500.0],
        low: [4.198_640_56, -2.036_434_10e-3, 6.520_402_11e-6, -5.487_970_62e-9, 1.771_978_17e-12, -3.029_372_67e4, -8.490_322_08e-1],
        high: [3.033_992_49, 2.176_918_04e-3, -1.640_725_18e-7, -9.704_198_70e-11, 1.682_009_92e-14, -3.000_429_71e4, 4.966_770_10],
        fit: "NASA Lewis (L 8/89)",
    },
    Thermo {
        id: "co",
        atoms: [1.0, 0.0, 1.0, 0.0],
        range: [200.0, 1000.0, 3500.0],
        low: [3.579_533_47, -6.103_536_80e-4, 1.016_814_33e-6, 9.070_058_84e-10, -9.044_244_99e-13, -1.434_408_60e4, 3.508_409_28],
        high: [2.715_185_61, 2.062_527_43e-3, -9.988_257_71e-7, 2.300_530_08e-10, -2.036_477_16e-14, -1.415_187_24e4, 7.818_687_72],
        fit: "TPIS (1979)",
    },
];

/// The thermodynamics of gas `name` (any name of the gas library: "CH4", "methane", "ch4"),
/// None for a gas without them.
pub fn thermo(name: &str) -> Option<&'static Thermo> {
    let g = crate::species::library_gas(name)?;
    THERMO.iter().find(|t| t.id == g.id)
}

/// The formula of a gas from its atoms ("CH4", "CO2"), for the reaction equations.
pub fn formula(atoms: &[f64; 4]) -> String {
    let mut s = String::new();
    for (k, e) in ELEMENTS.iter().enumerate() {
        let n = atoms[k];
        if n > 0.0 {
            s.push_str(e);
            if n != 1.0 {
                s.push_str(&trim(n));
            }
        }
    }
    s
}

/// A coefficient without needless decimals: 2, 1.5, 0.25.
pub fn trim(x: f64) -> String {
    let s = format!("{x:.4}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

impl Thermo {
    /// Molar mass from the atoms, kg/mol.
    pub fn molar_mass(&self) -> f64 {
        self.atoms.iter().zip(ATOMIC_WEIGHTS).map(|(n, w)| n * w).sum()
    }

    /// The coefficients at `t` and `t` itself kept within the fit's range.
    fn at(&self, t: f64) -> (&[f64; 7], f64) {
        let tc = t.clamp(self.range[0], self.range[2]);
        (if tc < self.range[1] { &self.low } else { &self.high }, tc)
    }

    /// Molar specific heat c_p, J/(mol·K).
    pub fn cp_molar(&self, t: f64) -> f64 {
        let (a, t) = self.at(t);
        R_UNIVERSAL * (a[0] + t * (a[1] + t * (a[2] + t * (a[3] + t * a[4]))))
    }

    /// Molar enthalpy, J/mol, the heat of formation included (zero for the elements, O₂, N₂
    /// and H₂, at 298.15 K).
    pub fn h_molar(&self, t: f64) -> f64 {
        let (a, tc) = self.at(t);
        let h = R_UNIVERSAL * (tc * (a[0] + tc * (a[1] / 2.0 + tc * (a[2] / 3.0 + tc * (a[3] / 4.0 + tc * a[4] / 5.0)))) + a[5]);
        h + self.cp_molar(tc) * (t - tc)
    }

    /// Molar entropy at 1 bar, J/(mol·K).
    pub fn s_molar(&self, t: f64) -> f64 {
        let (a, tc) = self.at(t);
        let s = R_UNIVERSAL * (a[0] * tc.ln() + tc * (a[1] + tc * (a[2] / 2.0 + tc * (a[3] / 3.0 + tc * a[4] / 4.0))) + a[6]);
        s + self.cp_molar(tc) * (t.max(1e-9) / tc).ln()
    }

    /// Heat of formation at 298.15 K, J/mol.
    pub fn heat_of_formation(&self) -> f64 {
        self.h_molar(T_STANDARD)
    }

    /// Specific heat c_p per mass, J/(kg·K).
    pub fn cp(&self, t: f64) -> f64 {
        self.cp_molar(t) / self.molar_mass()
    }

    /// Enthalpy per mass with the heat of formation, J/kg.
    pub fn h(&self, t: f64) -> f64 {
        self.h_molar(t) / self.molar_mass()
    }

    /// Heat of formation per mass, J/kg.
    pub fn formation(&self) -> f64 {
        self.heat_of_formation() / self.molar_mass()
    }

    /// Sensible enthalpy per mass, h(T) − h(298.15 K), J/kg.
    pub fn h_sensible(&self, t: f64) -> f64 {
        (self.h_molar(t) - self.heat_of_formation()) / self.molar_mass()
    }

    /// The chemical formula.
    pub fn formula(&self) -> String {
        formula(&self.atoms)
    }
}

/// Specific heat of a mixture of `gases` with mass fractions `y` at `t` K, J/(kg·K):
/// c_p = Σ Y_k c_p,k.
pub fn mixture_cp(gases: &[&Thermo], y: &[f64], t: f64) -> f64 {
    gases.iter().zip(y).map(|(g, y)| y * g.cp(t)).sum()
}

/// Enthalpy of a mixture with the heats of formation, J/kg: h = Σ Y_k h_k(T).
pub fn mixture_enthalpy(gases: &[&Thermo], y: &[f64], t: f64) -> f64 {
    gases.iter().zip(y).map(|(g, y)| y * g.h(t)).sum()
}

/// Sensible enthalpy of a mixture, Σ Y_k (h_k(T) − h_k(298.15)), J/kg.
pub fn mixture_sensible(gases: &[&Thermo], y: &[f64], t: f64) -> f64 {
    gases.iter().zip(y).map(|(g, y)| y * g.h_sensible(t)).sum()
}

/// The temperature at which the mixture `y` has enthalpy `h` (J/kg, with the heats of
/// formation), K: Newton's method from `guess`, kept between 50 and 6000 K by bisection.
pub fn temperature_of(gases: &[&Thermo], y: &[f64], h: f64, guess: f64) -> f64 {
    let (mut lo, mut hi) = (50.0, 6000.0);
    let mut t = guess.clamp(lo, hi);
    for _ in 0..100 {
        let f = mixture_enthalpy(gases, y, t) - h;
        if f > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
        let cp = mixture_cp(gases, y, t).max(1e-9);
        let mut next = t - f / cp;
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        if (next - t).abs() < 1e-10 * t {
            return next;
        }
        t = next;
    }
    t
}

/// Mass fractions of the elements C, H, O and N in a mixture of `gases` with mass fractions `y`.
pub fn element_fractions(gases: &[&Thermo], y: &[f64]) -> [f64; 4] {
    let mut z = [0.0; 4];
    for (g, y) in gases.iter().zip(y) {
        let m = g.molar_mass();
        for k in 0..4 {
            z[k] += y * g.atoms[k] * ATOMIC_WEIGHTS[k] / m;
        }
    }
    z
}

/// Bilger's coupling function of the elements, β = 2 Z_C/W_C + Z_H/(2 W_H) − Z_O/W_O (mol/kg):
/// the oxygen atoms the carbon and hydrogen need to burn to CO₂ and H₂O, less those there are.
/// Reactions do not change it (Bilger, Stårner & Kee 1990, Combust. Flame 80, 135–149).
pub fn bilger_beta(z: &[f64; 4]) -> f64 {
    2.0 * z[0] / ATOMIC_WEIGHTS[0] + z[1] / (2.0 * ATOMIC_WEIGHTS[1]) - z[2] / ATOMIC_WEIGHTS[2]
}

/// The equivalence ratio of the elements: the oxygen atoms that C and H need to burn to CO₂
/// and H₂O over those there are, (2 n_C + n_H/2)/n_O. The same before and after burning;
/// 1 is stoichiometric. Capped at 1000 (fuel without oxygen).
pub fn equivalence_ratio(z: &[f64; 4]) -> f64 {
    let need = 2.0 * z[0] / ATOMIC_WEIGHTS[0] + z[1] / (2.0 * ATOMIC_WEIGHTS[1]);
    let have = z[2] / ATOMIC_WEIGHTS[2];
    if need <= 0.0 {
        0.0
    } else {
        (need / have.max(1e-300)).min(1e3)
    }
}

/// The lower heating value of fuel `fuel` (burnt to CO₂ and H₂O vapour at 298.15 K), J/kg,
/// from the heats of formation. None for a fuel with nitrogen or without carbon and hydrogen.
pub fn lower_heating_value(fuel: &Thermo) -> Option<f64> {
    let [c, h, o, n] = fuel.atoms;
    if n != 0.0 || c + h <= 0.0 {
        return None;
    }
    let co2 = thermo("co2")?;
    let h2o = thermo("h2o")?;
    let o2 = thermo("o2")?;
    let o2_need = c + h / 4.0 - o / 2.0;
    let dh = c * co2.heat_of_formation() + h / 2.0 * h2o.heat_of_formation() - fuel.heat_of_formation() - o2_need * o2.heat_of_formation();
    Some(-dh / fuel.molar_mass())
}

/// The adiabatic flame temperature at constant pressure of the mixture `y_unburnt` of `gases`
/// at `t0` K once it has burnt to `y_burnt`: the temperature at which the burnt gas has the
/// unburnt gas's enthalpy, K.
pub fn adiabatic_flame_temperature(gases: &[&Thermo], y_unburnt: &[f64], t0: f64, y_burnt: &[f64]) -> f64 {
    let h = mixture_enthalpy(gases, y_unburnt, t0);
    temperature_of(gases, y_burnt, h, 2000.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn t(id: &str) -> &'static Thermo {
        thermo(id).unwrap()
    }

    /// c_p, heat of formation and entropy at 298.15 K against the NIST-JANAF tables (Chase
    /// 1998, J. Phys. Chem. Ref. Data Monograph 9; propane, which JANAF does not hold, against
    /// the TRC values of the NIST Chemistry WebBook): within 0.6 % (c_p; propane's fit is 0.5 %
    /// high), 0.3 % (s°) and 0.3 kJ/mol (h_f; the fits keep the heats of formation of their
    /// time, CH₄ −74.6 against JANAF's −74.87 kJ/mol).
    #[test]
    fn standard_state_values_match_janaf() {
        // (gas, c_p J/(mol·K), h_f kJ/mol, s° J/(mol·K))
        let janaf = [
            ("ch4", 35.69, -74.87, 186.25),
            ("o2", 29.38, 0.0, 205.15),
            ("n2", 29.12, 0.0, 191.61),
            ("co2", 37.12, -393.52, 213.79),
            ("h2o", 33.59, -241.83, 188.83),
            ("co", 29.14, -110.53, 197.66),
            ("h2", 28.84, 0.0, 130.68),
            ("c3h8", 73.6, -103.85, 269.91),
        ];
        for (id, cp, hf, s) in janaf {
            let g = t(id);
            assert!((g.cp_molar(T_STANDARD) / cp - 1.0).abs() < 6e-3, "{id} c_p {}", g.cp_molar(T_STANDARD));
            assert!((g.heat_of_formation() / 1e3 - hf).abs() < 0.3, "{id} h_f {}", g.heat_of_formation());
            assert!((g.s_molar(T_STANDARD) / s - 1.0).abs() < 3e-3, "{id} s {}", g.s_molar(T_STANDARD));
        }
    }

    /// The two ranges of each fit meet at 1000 K, and h − h(298.15) at 2000 K matches JANAF
    /// (CO₂ 91.44, H₂O 72.79, N₂ 56.14, O₂ 59.18 kJ/mol) to 0.5 %.
    #[test]
    fn fits_are_continuous_and_match_janaf_when_hot() {
        for g in THERMO {
            let below = 1000.0 - 1e-9;
            let (a, b) = (g.low, g.high);
            let cp = |c: &[f64; 7], t: f64| c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4])));
            assert!((cp(&a, below) - cp(&b, 1000.0)).abs() < 1e-3 * cp(&b, 1000.0), "{}", g.id);
            assert!((g.h_molar(below) - g.h_molar(1000.0)).abs() < 1.0, "{} h", g.id);
        }
        for (id, hs) in [("co2", 91.44), ("h2o", 72.79), ("n2", 56.14), ("o2", 59.18)] {
            let g = t(id);
            let ours = (g.h_molar(2000.0) - g.heat_of_formation()) / 1e3;
            assert!((ours / hs - 1.0).abs() < 5e-3, "{id}: {ours}");
        }
        // beyond the range: c_p held, h linear
        let n2 = t("n2");
        assert_eq!(n2.cp_molar(6000.0), n2.cp_molar(5000.0));
        assert!((n2.h_molar(6000.0) - n2.h_molar(5000.0) - 1000.0 * n2.cp_molar(5000.0)).abs() < 1e-6);
    }

    #[test]
    fn molar_masses_from_atoms_match_the_library() {
        for g in THERMO {
            let lib = crate::species::library_gas(g.id).unwrap().properties.molar_mass;
            assert!((g.molar_mass() / lib - 1.0).abs() < 5e-6, "{}: {} against {lib}", g.id, g.molar_mass());
        }
        assert_eq!(t("ch4").formula(), "CH4");
        assert_eq!(t("co2").formula(), "CO2");
        assert_eq!(t("co").formula(), "CO");
        assert!((air_oxygen() - 0.2330).abs() < 1e-4);
    }

    /// Methane's lower heating value is 50.0 MJ/kg (802.3 kJ/mol; Turns 2012, Table B.1:
    /// 50 016 kJ/kg); propane 46.4 MJ/kg (46 357 kJ/kg) and hydrogen 120 MJ/kg (119 950 kJ/kg).
    #[test]
    fn lower_heating_values() {
        for (id, lhv) in [("ch4", 50.016e6), ("c3h8", 46.357e6), ("h2", 119.95e6)] {
            let v = lower_heating_value(t(id)).unwrap();
            assert!((v / lhv - 1.0).abs() < 3e-3, "{id}: {v}");
        }
    }

    /// The temperature of an enthalpy inverts the enthalpy, and the elements and Bilger's β
    /// of a mixture do not change when it burns.
    #[test]
    fn enthalpy_inversion_and_elements() {
        let gases = [t("ch4"), t("o2"), t("co2"), t("h2o"), t("n2")];
        let y = [0.05, 0.2, 0.05, 0.04, 0.66];
        for temp in [250.0, 300.0, 999.0, 1000.0, 1700.0, 2600.0, 4000.0] {
            let h = mixture_enthalpy(&gases, &y, temp);
            assert!((temperature_of(&gases, &y, h, 1000.0) - temp).abs() < 1e-6, "{temp}");
        }
        // CH4 + 2 O2 → CO2 + 2 H2O, burning 0.01 kg/kg of methane
        let m: Vec<f64> = gases.iter().map(|g| g.molar_mass()).collect();
        let xi = 0.01 / m[0];
        let burnt = [y[0] - xi * m[0], y[1] - 2.0 * xi * m[1], y[2] + xi * m[2], y[3] + 2.0 * xi * m[3], y[4]];
        let (z0, z1) = (element_fractions(&gases, &y), element_fractions(&gases, &burnt));
        for k in 0..4 {
            assert!((z0[k] - z1[k]).abs() < 1e-15, "{}", ELEMENTS[k]);
        }
        assert!((bilger_beta(&z0) - bilger_beta(&z1)).abs() < 1e-12);
        assert!((equivalence_ratio(&z0) - equivalence_ratio(&z1)).abs() < 1e-12);
        // stoichiometric methane–air: φ = 1
        let air_o2 = air_oxygen();
        let y_st = 1.0 / (1.0 + 2.0 * m[1] / m[0] / air_o2);
        let mix = [y_st, (1.0 - y_st) * air_o2, 0.0, 0.0, (1.0 - y_st) * (1.0 - air_o2)];
        assert!((equivalence_ratio(&element_fractions(&gases, &mix)) - 1.0).abs() < 1e-12);
        assert!((y_st - 0.05519).abs() < 1e-4, "{y_st}");
    }
}
