// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thermal comfort and moist air: the equations behind the ventilation and comfort results
//! ([`crate::ventilation`]). Written from the published equations of the standards and papers
//! cited at each function, not from any comfort calculator's code.
//!
//! * **PMV and PPD** (predicted mean vote and predicted percentage dissatisfied): Fanger's heat
//!   balance of a person in light clothing (Fanger 1970, *Thermal Comfort*, Danish Technical
//!   Press), as ISO 7730:2005 gives it. PMV is the mean vote of a large group on the seven-point
//!   scale from −3 (cold) through 0 (neutral) to +3 (hot); PPD the share who would be
//!   dissatisfied, 5 % at best.
//! * **Draught rate** DR: the share dissatisfied with draught at the neck (Fanger, Melikov,
//!   Hanzawa & Ring 1988, *Air turbulence and sensation of draught*, Energy and Buildings 12,
//!   21–39; ISO 7730:2005).
//! * **Operative temperature**: the air and mean radiant temperatures weighted by how a person
//!   exchanges heat with them (ASHRAE Standard 55; ISO 7726:1998).
//! * **Moist air**: the saturation vapour pressure over water in the Magnus form of Alduchov &
//!   Eskridge (1996, *Improved Magnus form approximation of saturation vapor pressure*, J. Appl.
//!   Meteorol. 35, 601–609: within 0.4 % of the IAPWS values from −40 to 50 °C), with the
//!   relative humidity, the dew point (its exact inverse) and the humidity ratio from it.
//!
//! Temperatures are in °C here, as in the standards; the solver converts from kelvin.

use serde::{Deserialize, Serialize};

/// Heat output of a seated person at rest per unit skin area, W/m², for one met. ISO 7730
/// rounds it to 58.2; its PMV equation's sweating threshold is 58.15.
pub const MET: f64 = 58.15;
/// Thermal insulation of one clo, m²·K/W (ISO 7730: 1 clo = 0.155 m²·K/W).
pub const CLO: f64 = 0.155;
/// Stefan–Boltzmann constant, W/(m²·K⁴).
pub const SIGMA: f64 = crate::radiation::STEFAN_BOLTZMANN;
/// 0 °C in kelvin.
pub const ZERO_CELSIUS: f64 = 273.15;

/// ISO 7730:2005's ranges of the six inputs for which PMV is to be used, and of PMV itself.
pub mod range {
    /// Metabolic rate, met (46 to 232 W/m²).
    pub const MET: (f64, f64) = (0.8, 4.0);
    /// Clothing insulation, clo (0 to 0.310 m²·K/W).
    pub const CLO: (f64, f64) = (0.0, 2.0);
    /// Air temperature, °C.
    pub const AIR_TEMPERATURE: (f64, f64) = (10.0, 30.0);
    /// Mean radiant temperature, °C.
    pub const RADIANT_TEMPERATURE: (f64, f64) = (10.0, 40.0);
    /// Relative air velocity, m/s.
    pub const AIR_SPEED: (f64, f64) = (0.0, 1.0);
    /// Water vapour partial pressure, Pa.
    pub const VAPOUR_PRESSURE: (f64, f64) = (0.0, 2700.0);
    /// PMV.
    pub const PMV: (f64, f64) = (-2.0, 2.0);
    /// The draught model's air temperature (°C), mean air speed (below, m/s) and turbulence
    /// intensity (%).
    pub const DRAUGHT_TEMPERATURE: (f64, f64) = (20.0, 26.0);
    pub const DRAUGHT_SPEED: f64 = 0.5;
    pub const DRAUGHT_TURBULENCE: (f64, f64) = (10.0, 60.0);
}

/// Turbulence intensity the draught model takes where it is not known, % (ISO 7730:2005).
pub const DEFAULT_TURBULENCE_INTENSITY: f64 = 40.0;

/// What PMV is worked out from, in the standard's units.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ComfortInput {
    /// Air temperature, °C.
    pub air_temperature: f64,
    /// Mean radiant temperature, °C.
    pub radiant_temperature: f64,
    /// Air speed relative to the person, m/s.
    pub air_speed: f64,
    /// Partial pressure of water vapour, Pa.
    pub vapour_pressure: f64,
    /// Metabolic rate, met.
    pub metabolic_rate: f64,
    /// Effective mechanical power, met (0 for almost all activities).
    pub external_work: f64,
    /// Clothing insulation, clo.
    pub clothing: f64,
}

/// Clothing surface temperature t_cl (°C) and convective heat transfer coefficient h_c
/// (W/(m²·K)) of Fanger's model: the root of
///
/// ```text
/// t_cl = 35.7 − 0.028 (M − W) − I_cl {3.96·10⁻⁸ f_cl [(t_cl + 273)⁴ − (t_r + 273)⁴] + f_cl h_c (t_cl − t_a)}
/// h_c  = max(2.38 |t_cl − t_a|^0.25, 12.1 √v_ar)
/// ```
///
/// found by bisection: the right-hand side falls as t_cl rises, so the root lies between the
/// coldest and the warmest of the air, the surroundings and the skin.
fn clothing_surface(i: &ComfortInput, mw: f64, icl: f64, fcl: f64) -> (f64, f64) {
    let (ta, tr) = (i.air_temperature, i.radiant_temperature);
    let tr4 = (tr + 273.0).powi(4);
    let v = i.air_speed.max(0.0);
    let hc = |tcl: f64| (2.38 * (tcl - ta).abs().powf(0.25)).max(12.1 * v.sqrt());
    let skin = 35.7 - 0.028 * mw;
    let g = |tcl: f64| {
        tcl - (skin
            - icl * (3.96e-8 * fcl * ((tcl + 273.0).powi(4) - tr4) + fcl * hc(tcl) * (tcl - ta)))
    };
    let mut lo = ta.min(tr).min(skin) - 1.0;
    let mut hi = ta.max(tr).max(skin) + 1.0;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if g(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let tcl = 0.5 * (lo + hi);
    (tcl, hc(tcl))
}

/// Predicted mean vote, Fanger (1970) as in ISO 7730:2005:
///
/// ```text
/// PMV = [0.303 e^(−0.036 M) + 0.028] {(M − W) − 3.05·10⁻³ [5733 − 6.99 (M − W) − p_a]
///        − 0.42 [(M − W) − 58.15] − 1.7·10⁻⁵ M (5867 − p_a) − 0.0014 M (34 − t_a)
///        − 3.96·10⁻⁸ f_cl [(t_cl + 273)⁴ − (t_r + 273)⁴] − f_cl h_c (t_cl − t_a)}
/// f_cl = 1.00 + 1.290 I_cl (I_cl ≤ 0.078 m²·K/W), 1.05 + 0.645 I_cl above
/// ```
///
/// with M and W in W/m², I_cl in m²·K/W and t_cl, h_c from [`clothing_surface`]. The terms are
/// the heat lost by diffusion through the skin, by sweating (only above 58.15 W/m², none
/// below), by latent and dry respiration, by radiation and by convection. Valid within
/// [`range`]; outside it the number is still computed, and the run's notes say where.
pub fn pmv(i: &ComfortInput) -> f64 {
    let m = i.metabolic_rate * MET;
    let mw = m - i.external_work * MET;
    let icl = i.clothing.max(0.0) * CLO;
    let fcl = if icl <= 0.078 {
        1.0 + 1.290 * icl
    } else {
        1.05 + 0.645 * icl
    };
    let (tcl, hc) = clothing_surface(i, mw, icl, fcl);
    let (ta, tr, pa) = (i.air_temperature, i.radiant_temperature, i.vapour_pressure);
    let skin_diffusion = 3.05e-3 * (5733.0 - 6.99 * mw - pa);
    let sweating = if mw > 58.15 { 0.42 * (mw - 58.15) } else { 0.0 };
    let latent_respiration = 1.7e-5 * m * (5867.0 - pa);
    let dry_respiration = 0.0014 * m * (34.0 - ta);
    let radiation = 3.96e-8 * fcl * ((tcl + 273.0).powi(4) - (tr + 273.0).powi(4));
    let convection = fcl * hc * (tcl - ta);
    let sensitivity = 0.303 * (-0.036 * m).exp() + 0.028;
    sensitivity
        * (mw
            - skin_diffusion
            - sweating
            - latent_respiration
            - dry_respiration
            - radiation
            - convection)
}

/// Predicted percentage dissatisfied for a PMV, %: 100 − 95 exp(−0.03353 PMV⁴ − 0.2179 PMV²)
/// (ISO 7730:2005). 5 % at PMV 0, 26 % at ±1, 77 % at ±2.
pub fn ppd(pmv: f64) -> f64 {
    100.0 - 95.0 * (-0.03353 * pmv.powi(4) - 0.2179 * pmv * pmv).exp()
}

/// Draught rate, the percentage of people dissatisfied by draught (ISO 7730:2005, after Fanger
/// et al. 1988):
///
/// ```text
/// DR = (34 − t_a) (v − 0.05)^0.62 (0.37 v Tu + 3.14)
/// ```
///
/// with the local air temperature t_a (°C), mean air speed v (m/s; below 0.05 taken as 0.05)
/// and turbulence intensity Tu (%), and DR at most 100 %. Made for people at light, mainly
/// sedentary activity near thermal neutrality, at 20 to 26 °C, below 0.5 m/s and Tu 10 to 60 %.
// 3.14 is the model's constant, not π
#[allow(clippy::approx_constant)]
pub fn draught_rate(air_temperature: f64, air_speed: f64, turbulence_intensity: f64) -> f64 {
    let v = air_speed.max(0.05);
    let dr =
        (34.0 - air_temperature) * (v - 0.05).powf(0.62) * (0.37 * v * turbulence_intensity + 3.14);
    dr.clamp(0.0, 100.0)
}

/// Local turbulence intensity for the draught rate, %: the standard deviation of the air
/// speed over its mean, 100 √(2k/3) / v from the turbulent kinetic energy k (m²/s²) of a RANS
/// model (isotropic fluctuations), with v at least 0.05 m/s as in the draught model, and kept
/// within the model's 10 to 60 %.
pub fn turbulence_intensity(k: f64, air_speed: f64) -> f64 {
    let tu = 100.0 * (2.0 * k.max(0.0) / 3.0).sqrt() / air_speed.max(0.05);
    tu.clamp(range::DRAUGHT_TURBULENCE.0, range::DRAUGHT_TURBULENCE.1)
}

/// The air temperature's weight A in the operative temperature at air speed `v` (m/s): 0.5
/// below 0.2 m/s, 0.6 to 0.6 m/s and 0.7 above (ASHRAE Standard 55, operative temperature;
/// ISO 7726:1998 gives the same weighting as h_c / (h_c + h_r)).
pub fn operative_weight(air_speed: f64) -> f64 {
    if air_speed < 0.2 {
        0.5
    } else if air_speed < 0.6 {
        0.6
    } else {
        0.7
    }
}

/// Operative temperature, t_o = A t_a + (1 − A) t_r with A from [`operative_weight`]: the
/// temperature of a uniform black enclosure in which a person would exchange the same heat by
/// radiation and convection as in the real one. Same units as the temperatures given.
pub fn operative_temperature(
    air_temperature: f64,
    radiant_temperature: f64,
    air_speed: f64,
) -> f64 {
    let a = operative_weight(air_speed);
    a * air_temperature + (1.0 - a) * radiant_temperature
}

/// Mean radiant temperature (K) from the incident radiation G (W/m²) at a point: a small black
/// sphere there absorbs G/4 per unit area, as much as it would in a black enclosure at
/// (G / 4σ)^¼.
pub fn radiant_temperature_from_incident(g: f64) -> f64 {
    (g.max(0.0) / (4.0 * SIGMA)).powf(0.25)
}

/// Saturation vapour pressure over liquid water at `t` °C, Pa: 610.94 exp(17.625 t / (t +
/// 243.04)) (Alduchov & Eskridge 1996, their recommended form over water, −40 to 50 °C).
pub fn saturation_pressure(t: f64) -> f64 {
    610.94 * (17.625 * t / (t + 243.04)).exp()
}

/// Dew point (°C) of air whose water vapour has partial pressure `p_v` (Pa): the temperature
/// at which that is the saturation pressure, the exact inverse of [`saturation_pressure`].
pub fn dew_point(p_v: f64) -> f64 {
    let l = (p_v.max(1e-9) / 610.94).ln();
    243.04 * l / (17.625 - l)
}

/// Relative humidity (%) of air at `t` °C with vapour pressure `p_v` (Pa).
pub fn relative_humidity(p_v: f64, t: f64) -> f64 {
    100.0 * p_v / saturation_pressure(t)
}

/// Vapour pressure (Pa) of air at `t` °C and relative humidity `rh` (%).
pub fn vapour_pressure(rh: f64, t: f64) -> f64 {
    rh / 100.0 * saturation_pressure(t)
}

/// Humidity ratio (moisture content), kg of water vapour per kg of dry air, of air with vapour
/// pressure `p_v` at total pressure `p` (Pa): 0.621945 p_v / (p − p_v), the ratio of the molar
/// masses of water and dry air (ASHRAE Handbook of Fundamentals, psychrometrics).
pub fn humidity_ratio(p_v: f64, p: f64) -> f64 {
    0.621_945 * p_v / (p - p_v).max(1e-9)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(ta: f64, tr: f64, v: f64, rh: f64, met: f64, clo: f64) -> ComfortInput {
        ComfortInput {
            air_temperature: ta,
            radiant_temperature: tr,
            air_speed: v,
            vapour_pressure: vapour_pressure(rh, ta),
            metabolic_rate: met,
            external_work: 0.0,
            clothing: clo,
        }
    }

    #[test]
    fn ppd_follows_from_pmv() {
        // ISO 7730:2005: PPD = 100 − 95 exp(−0.03353 PMV⁴ − 0.2179 PMV²)
        assert!((ppd(0.0) - 5.0).abs() < 1e-12);
        for (p, want) in [(0.5, 10.225), (1.0, 26.12), (2.0, 76.76), (3.0, 99.12)] {
            assert!((ppd(p) - want).abs() < 0.01, "PPD({p}) = {}", ppd(p));
            assert!((ppd(-p) - ppd(p)).abs() < 1e-12);
        }
    }

    #[test]
    fn pmv_matches_the_comfort_envelope_of_ashrae_55() {
        // ANSI/ASHRAE Standard 55-2017 Addendum d (2020), Normative Appendix B: the values used
        // to generate the comfort envelope of its Figure 5.3.1 (air and radiant temperature °C,
        // relative humidity %, air speed m/s, met, clo; PMV and PPD as printed, to one decimal
        // and whole per cent)
        let rows = [
            (19.6, 86.0, 0.10, 1.1, 1.0, -0.5),
            (23.9, 66.0, 0.10, 1.1, 1.0, 0.5),
            (25.7, 15.0, 0.10, 1.1, 1.0, 0.5),
            (21.2, 20.0, 0.10, 1.1, 1.0, -0.5),
            (23.6, 67.0, 0.10, 1.1, 0.5, -0.5),
            (26.8, 56.0, 0.10, 1.1, 0.5, 0.5),
            (27.9, 13.0, 0.10, 1.1, 0.5, 0.5),
            (24.7, 16.0, 0.10, 1.1, 0.5, -0.5),
        ];
        for (t, rh, v, met, clo, want) in rows {
            let p = pmv(&input(t, t, v, rh, met, clo));
            println!("{t} °C, {rh} %, {met} met, {clo} clo: PMV {p:.3} (printed {want})");
            // printed to one decimal; temperatures to 0.1 K (about 0.03 in PMV)
            assert!(
                (p - want).abs() < 0.08,
                "{t} °C {rh} % {clo} clo: PMV {p} against {want}"
            );
            assert!((ppd(p) - 10.0).abs() < 1.6, "PPD {}", ppd(p));
        }
    }

    #[test]
    fn pmv_responds_as_it_should() {
        let base = input(22.0, 22.0, 0.1, 50.0, 1.2, 1.0);
        let p0 = pmv(&base);
        // warmer air, warmer walls, more clothing, more activity: warmer; more air speed: cooler
        assert!(
            pmv(&ComfortInput {
                air_temperature: 24.0,
                ..base
            }) > p0
        );
        assert!(
            pmv(&ComfortInput {
                radiant_temperature: 26.0,
                ..base
            }) > p0
        );
        assert!(
            pmv(&ComfortInput {
                clothing: 1.3,
                ..base
            }) > p0
        );
        assert!(
            pmv(&ComfortInput {
                metabolic_rate: 1.6,
                ..base
            }) > p0
        );
        assert!(
            pmv(&ComfortInput {
                air_speed: 0.5,
                ..base
            }) < p0
        );
        // radiation and air count about equally in still air (operative temperature)
        let air = pmv(&ComfortInput {
            air_temperature: 23.0,
            ..base
        }) - p0;
        let rad = pmv(&ComfortInput {
            radiant_temperature: 23.0,
            ..base
        }) - p0;
        assert!((air / rad - 1.0).abs() < 0.35, "{air} {rad}");
    }

    #[test]
    fn draught_rate_formula() {
        // DR = (34 − t)(v − 0.05)^0.62 (0.37 v Tu + 3.14), worked by hand
        assert!((draught_rate(22.0, 0.2, 40.0) - 12.0 * 0.15f64.powf(0.62) * 6.10).abs() < 1e-9);
        assert!((draught_rate(22.0, 0.2, 40.0) - 22.578).abs() < 1e-3);
        assert!((draught_rate(24.0, 0.15, 20.0) - 10.195).abs() < 1e-3);
        // still air: no draught; very fast cold air: capped at 100 %
        assert_eq!(draught_rate(20.0, 0.03, 40.0), 0.0);
        assert_eq!(draught_rate(10.0, 3.0, 60.0), 100.0);
        // turbulence intensity from k: 10 % at 0.2 m/s needs √(2k/3) = 0.02
        let k = 1.5 * 0.02f64.powi(2);
        assert!((turbulence_intensity(k, 0.2) - 10.0).abs() < 1e-9);
        assert_eq!(turbulence_intensity(1.0, 0.2), 60.0);
    }

    #[test]
    fn operative_temperature_weights() {
        assert_eq!(operative_temperature(20.0, 26.0, 0.1), 23.0);
        assert!((operative_temperature(20.0, 26.0, 0.3) - 22.4).abs() < 1e-12);
        assert!((operative_temperature(20.0, 26.0, 0.8) - 21.8).abs() < 1e-12);
        // a black enclosure at 300 K sends G = 4σT⁴ to a point inside
        let g = 4.0 * SIGMA * 300f64.powi(4);
        assert!((radiant_temperature_from_incident(g) - 300.0).abs() < 1e-9);
    }

    #[test]
    fn saturation_pressure_and_dew_point() {
        // IAPWS values (Wagner & Pruß 2002, J. Phys. Chem. Ref. Data 31; the triple point
        // 611.657 Pa is exact by definition; 2339 Pa at 20 °C and 7385 Pa at 40 °C as in the
        // steam tables of the CRC Handbook and of Çengel & Boles, Table A-4)
        for (t, p) in [(0.01, 611.657), (20.0, 2339.2), (40.0, 7384.9)] {
            let e = saturation_pressure(t);
            assert!((e / p - 1.0).abs() < 0.005, "{t} °C: {e} Pa against {p}");
        }
        // the dew point of saturated air is its temperature; of air at 20 °C and 50 % about
        // 9.3 °C (ASHRAE Handbook of Fundamentals, psychrometric tables)
        for t in [-10.0, 0.0, 12.5, 30.0] {
            assert!((dew_point(saturation_pressure(t)) - t).abs() < 1e-9);
        }
        assert!((dew_point(vapour_pressure(50.0, 20.0)) - 9.3).abs() < 0.1);
        assert!((relative_humidity(vapour_pressure(37.0, 21.0), 21.0) - 37.0).abs() < 1e-9);
        // 20 °C, 50 %, sea level: 7.3 g of water per kg of dry air
        let w = humidity_ratio(vapour_pressure(50.0, 20.0), 101_325.0);
        assert!((w - 0.0073).abs() < 2e-4, "{w}");
    }
}
