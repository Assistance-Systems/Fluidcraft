// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat, evaporation and icing of liquid wall films (STAR-CCM+: fluid film "Energy" and
//! "Evaporation" with the "Fluid Film Freezing" option; Fluent: Eulerian wall film "Energy",
//! "Vaporization–Condensation" and "Solidification" options; aircraft icing codes: the Messinger
//! model).
//!
//! * [`FilmHeat`] – the film exchanges heat with its wall (the wall's own thermal condition: a
//!   temperature, a heat flux or none) and with the gas over its surface; its temperature is
//!   solved. On by itself, or with evaporation or icing.
//! * [`FilmEvaporation`] – the film evaporates into the gas (and the gas's vapour condenses on
//!   it) by the analogy of heat and mass transfer (Chilton and Colburn 1934); with water vapour
//!   in the physics' gas mixture the vapour goes into it, otherwise the gas has a fixed humidity.
//! * [`FilmIcing`] – the film freezes where its heat runs out: the Messinger (1953) balance on
//!   each wall face, with the heat the ice conducts to the wall (Myers 2001), rime (all the
//!   water freezes where it lands) and glaze (part of it runs on), and sea spray: salt lowers the
//!   freezing point and brine is trapped in the ice (Makkonen 1987; Horjen 2015).
//!
//! The equations and their discretisation are in `fluidcraft_fv::film::heat`; this module has
//! the settings, the checks and commands, the results, and the closed-form balances the solver
//! is tested against ([`messinger`]).
//!
//! ## The Messinger balance
//!
//! Messinger (1953, "Equilibrium temperature of an unheated icing surface as a function of air
//! speed", J. Aeronaut. Sci. 20, 29–42) balances the heat of a surface on which water ṁ_w
//! (kg/(m² s)) arrives at T_d with speed V: a share n (the freezing fraction) freezes, the rest
//! runs on or evaporates. Per unit area and time, with the surface at the freezing point T_m:
//!
//! ```text
//! n ṁ_w L_f + ṁ_w V²/2 + h r V∞²/(2 c_p)          (freezing, the droplets' kinetic energy, kinetic heating)
//!   = h (T_m − T_a) + L_v ṁ_e + ṁ_w c_w (T_m − T_d) + q_k
//! ṁ_e = h_m (ρ_v,s(T_m) − ρ_v,∞),   h_m = h / (ρ c_p Le^(2/3))      (Chilton and Colburn 1934)
//! q_k = k_i (T_m − T_w) / B                                      (into the wall through the ice, Myers 2001)
//! ```
//!
//! n ≤ 0: the surface is wet and above freezing; 0 < n < 1: glaze (the surface at T_m, part of
//! the water runs back); n ≥ 1: rime (all of it freezes where it lands, the surface below T_m,
//! found from the same balance with n = 1, the ice's sensible heat c_i (T_m − T_s) and
//! sublimation instead of evaporation). With salt water, the brine left unfrozen grows saltier,
//! S_b = S_w / (1 − n (1 − k)) with k = S_ice/S_brine the share of brine trapped in the ice,
//! the freezing point falls with S_b (UNESCO 1983), and only the pure ice gives latent heat,
//! (1 − k) L_f per kg of accretion (Makkonen 1987; Horjen 2015).
//!
//! Units are SI: temperatures in K, salinity in g/kg (g of salt per kg of water).

use crate::droplets::{Liquid, VapourPressure, GAS_CONSTANT};
use crate::issue::{Issue, NodePath};
use crate::setup::{BoundaryKind, Continuum, Setup, ThermalBc, Time};
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

// ------------------------------------------------------------------ properties

/// Freezing point of fresh water at atmospheric pressure, K.
pub const FREEZING_POINT: f64 = 273.15;
/// Density of glaze ice, kg/m³ (Myers 2001, Table 1).
pub const GLAZE_DENSITY: f64 = 917.0;
/// Density of rime ice, kg/m³ (Myers 2001, Table 1).
pub const RIME_DENSITY: f64 = 880.0;
/// Thermal conductivity of ice, W/(m K) (Myers 2001, Table 1).
pub const ICE_CONDUCTIVITY: f64 = 2.18;
/// Specific heat of ice, J/(kg K) (Myers 2001, Table 1).
pub const ICE_SPECIFIC_HEAT: f64 = 2050.0;
/// Latent heat of fusion of water, J/kg (Myers 2001, Table 1).
pub const FUSION_HEAT: f64 = 3.344e5;
/// Thermal conductivity of liquid water, W/(m K): 0.574 at 275 K and 0.613 at 300 K
/// (Incropera, DeWitt, Bergman and Lavine 2007, "Fundamentals of Heat and Mass Transfer", 6th
/// ed., Table A.6); 0.6 between them.
pub const WATER_CONDUCTIVITY: f64 = 0.6;
/// The share of brine trapped in spray ice, k = S_ice / S_brine (Makkonen 1987, "Salinity and
/// growth rate of ice formed by sea spray", Cold Reg. Sci. Technol. 14, 163–171; Horjen 2015,
/// "Offshore drilling rig ice accretion modeling including a surficial brine film", Cold Reg.
/// Sci. Technol. 119, 84–110).
pub const BRINE_ENTRAPMENT: f64 = 1.0 / 3.0;
/// Salinity of the open ocean, g/kg (the standard sea water of the UNESCO equations).
pub const SEA_SALINITY: f64 = 35.0;
/// Relative humidity of the gas far from the film when the case does not give it and there is
/// no water vapour in the gas: inside a cloud or spray the air is saturated (Messinger 1953;
/// ISO 12494:2017), elsewhere half (FluidCraft's choice; set the real one).
pub const ICING_HUMIDITY: f64 = 1.0;
pub const DRY_HUMIDITY: f64 = 0.5;
/// Steady runs: how long icing conditions last by default, s (one hour, the time base of the
/// icing intensity of ISO 12494:2017).
pub const ICING_DURATION: f64 = 3600.0;
/// Molar mass of water, kg/mol.
pub const WATER_MOLAR_MASS: f64 = 0.018_015_28;

/// The ice of an icing film. The defaults are Myers's (2001, Table 1).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct IceProperties {
    /// Freezing point of the fresh liquid, K (salt lowers it).
    #[serde(default = "IceProperties::freezing_point")]
    pub freezing_point: f64,
    /// Latent heat of fusion, J/kg.
    #[serde(default = "IceProperties::latent_heat")]
    pub latent_heat: f64,
    /// Density of glaze ice (water that froze as it ran), kg/m³.
    #[serde(default = "IceProperties::glaze_density")]
    pub glaze_density: f64,
    /// Density of rime ice (droplets that froze where they landed, with air in it), kg/m³.
    #[serde(default = "IceProperties::rime_density")]
    pub rime_density: f64,
    /// Thermal conductivity, W/(m K).
    #[serde(default = "IceProperties::conductivity")]
    pub conductivity: f64,
    /// Specific heat, J/(kg K).
    #[serde(default = "IceProperties::specific_heat")]
    pub specific_heat: f64,
}

impl Default for IceProperties {
    fn default() -> Self {
        IceProperties {
            freezing_point: FREEZING_POINT,
            latent_heat: FUSION_HEAT,
            glaze_density: GLAZE_DENSITY,
            rime_density: RIME_DENSITY,
            conductivity: ICE_CONDUCTIVITY,
            specific_heat: ICE_SPECIFIC_HEAT,
        }
    }
}

impl IceProperties {
    fn freezing_point() -> f64 {
        FREEZING_POINT
    }
    fn latent_heat() -> f64 {
        FUSION_HEAT
    }
    fn glaze_density() -> f64 {
        GLAZE_DENSITY
    }
    fn rime_density() -> f64 {
        RIME_DENSITY
    }
    fn conductivity() -> f64 {
        ICE_CONDUCTIVITY
    }
    fn specific_heat() -> f64 {
        ICE_SPECIFIC_HEAT
    }
    fn is_default(&self) -> bool {
        *self == IceProperties::default()
    }

    /// What is wrong with the numbers, in plain words.
    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if !pos(self.freezing_point) {
            return Some("the ice's freezing point is in kelvin and must be above zero (water 273.15 K)".into());
        }
        if !pos(self.latent_heat) {
            return Some("the ice's latent heat of fusion must be above zero, J/kg (water 3.344e5)".into());
        }
        if !pos(self.glaze_density) || !pos(self.rime_density) {
            return Some("the densities of glaze and rime ice must be above zero, kg/m³ (917 and 880)".into());
        }
        if !pos(self.conductivity) || !pos(self.specific_heat) {
            return Some("the ice's conductivity and specific heat must be above zero (2.18 W/(m K), 2050 J/(kg K))".into());
        }
        None
    }
}

// ------------------------------------------------------------------ settings

/// Heat exchange of a liquid film with its wall and the gas: the film's temperature is solved
/// (STAR-CCM+: fluid film energy; Fluent: Eulerian wall film energy equation).
///
/// The wall under the film keeps its own thermal condition: held at a temperature, the heat
/// goes through the film by conduction; with a heat flux, that flux goes into the film; an
/// adiabatic wall (the default of walls) lets none through. Over its surface the film exchanges
/// heat with the gas by the heat transfer coefficient of the gas's wall treatment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmHeat {
    /// Thermal conductivity of the liquid, W/(m K) (water 0.6).
    #[serde(default = "FilmHeat::water_conductivity")]
    pub conductivity: f64,
}

impl Default for FilmHeat {
    fn default() -> Self {
        FilmHeat { conductivity: WATER_CONDUCTIVITY }
    }
}

impl FilmHeat {
    fn water_conductivity() -> f64 {
        WATER_CONDUCTIVITY
    }

    pub fn problem(&self) -> Option<String> {
        if !(self.conductivity.is_finite() && self.conductivity > 0.0) {
            return Some("the film liquid's thermal conductivity must be above zero, W/(m K) (water 0.6)".into());
        }
        None
    }
}

/// Evaporation of the film into the gas and condensation of the gas's vapour on it (STAR-CCM+:
/// fluid film evaporation/condensation; Fluent: wall film vaporization–condensation).
///
/// The mass flux is ṁ″ = h_m (ρ_v,s − ρ_v,∞): the vapour density at the film's surface (the
/// liquid's vapour pressure at the surface temperature) against the gas's next to the wall, with
/// the mass-transfer coefficient of the Chilton–Colburn analogy, h_m = h / (ρ c_p Le^(2/3))
/// (Chilton and Colburn 1934; Incropera et al. 2007, eq. 6.92). With water vapour in the
/// physics' gas mixture the gas's own vapour is used and the evaporated mass goes into it; without
/// it the gas has the humidity given here and the vapour leaves the run.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmEvaporation {
    /// Relative humidity of the gas over the film, 0 to 1, where the gas carries no water vapour
    /// of its own (None: automatic, saturated with icing on, 0.5 otherwise).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relative_humidity: Option<f64>,
}

impl FilmEvaporation {
    /// The relative humidity to use, and whether it is automatic.
    pub fn humidity(&self, icing: bool) -> (f64, bool) {
        match self.relative_humidity {
            Some(h) => (h, false),
            None if icing => (ICING_HUMIDITY, true),
            None => (DRY_HUMIDITY, true),
        }
    }

    pub fn problem(&self) -> Option<String> {
        if let Some(h) = self.relative_humidity {
            if !(h.is_finite() && (0.0..=1.0).contains(&h)) {
                return Some("the gas's relative humidity over the film is a share from 0 (dry) to 1 (saturated)".into());
            }
        }
        None
    }
}

/// Freezing of the film into ice (STAR-CCM+: fluid film freezing / "Icing"; Fluent: wall film
/// solidification; FENSAP-ICE, LEWICE: the Messinger model with runback).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmIcing {
    /// Salinity of the water that reaches the walls, g/kg (0: fresh water; sea spray 35).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub salinity: f64,
    /// Speed of the air far upstream, m/s, for the kinetic heating of the surface, r V²/(2 c_p)
    /// (None: automatic, the fastest inlet's speed; 0 leaves it out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub airspeed: Option<f64>,
    /// Steady runs: how long the icing conditions last, s: the ice is the settled rate times this
    /// (0: automatic, one hour).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub duration: f64,
    /// Salt water: the share of brine trapped in the ice, S_ice / S_brine, 0 to 1 (0: automatic,
    /// 1/3).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub brine_entrapment: f64,
    /// The ice (Myers 2001 by default).
    #[serde(default, skip_serializing_if = "IceProperties::is_default")]
    pub ice: IceProperties,
}

impl FilmIcing {
    /// Sea spray: water of the open ocean (35 g/kg).
    pub fn sea_spray() -> FilmIcing {
        FilmIcing { salinity: SEA_SALINITY, ..FilmIcing::default() }
    }

    pub fn duration_value(&self) -> f64 {
        if self.duration > 0.0 && self.duration.is_finite() {
            self.duration
        } else {
            ICING_DURATION
        }
    }

    pub fn entrapment_value(&self) -> f64 {
        if self.brine_entrapment > 0.0 && self.brine_entrapment < 1.0 {
            self.brine_entrapment
        } else {
            BRINE_ENTRAPMENT
        }
    }

    /// Freezing point of the water reaching the walls, K.
    pub fn freezing_point(&self) -> f64 {
        freezing_point(self.ice.freezing_point, self.salinity)
    }

    pub fn problem(&self) -> Option<String> {
        if !(self.salinity.is_finite() && (0.0..=SALINITY_LIMIT).contains(&self.salinity)) {
            return Some(format!("the salinity of the water reaching the walls is in g/kg, from 0 (fresh) to {SALINITY_LIMIT} (sea water 35)"));
        }
        if let Some(v) = self.airspeed {
            if !(v.is_finite() && v >= 0.0) {
                return Some("the airspeed for the kinetic heating must be zero or more, m/s".into());
            }
        }
        if !(self.duration.is_finite() && self.duration >= 0.0) {
            return Some("how long the icing lasts must be zero (automatic, one hour) or more, s".into());
        }
        if !(self.brine_entrapment.is_finite() && (0.0..1.0).contains(&self.brine_entrapment)) {
            return Some("the share of brine trapped in the ice is from 0 (automatic, 1/3) to below 1".into());
        }
        self.ice.problem()
    }
}

/// Above this salinity (g/kg) the brine relations are far outside their range (FluidCraft's
/// limit; the open ocean is about 35).
pub const SALINITY_LIMIT: f64 = 100.0;

// ------------------------------------------------------------------ relations

/// Freezing point of water of salinity `s` (g/kg) at the sea surface, as an offset below the
/// fresh liquid's `fresh` (K): t_f = −0.0575 S + 1.710523·10⁻³ S^1.5 − 2.154996·10⁻⁴ S² °C
/// (UNESCO 1983: Fofonoff and Millard, "Algorithms for computation of fundamental properties of
/// seawater", UNESCO Technical Papers in Marine Science 44; fitted for 4 to 40 g/kg, extended
/// beyond as is). −1.922 °C at 35 g/kg.
pub fn freezing_point(fresh: f64, s: f64) -> f64 {
    let s = s.clamp(0.0, 3.0 * SALINITY_LIMIT);
    fresh + (-0.0575 * s + 1.710523e-3 * s.powf(1.5) - 2.154996e-4 * s * s)
}

/// Saturation vapour pressure over ice at `t` K, Pa: Murphy and Koop (2005), "Review of the
/// vapour pressures of ice and supercooled water for atmospheric applications", Q. J. R.
/// Meteorol. Soc. 131, 1539–1565, eq. 7 (for T above 110 K).
pub fn ice_vapour_pressure(t: f64) -> f64 {
    let t = t.clamp(110.0, 273.16);
    (9.550426 - 5723.265 / t + 3.53068 * t.ln() - 0.00728332 * t).exp()
}

/// Saturation vapour pressure of `liquid` at `t` K, with salt of salinity `s` g/kg in water,
/// Pa: the liquid's own law ([`VapourPressure`]; water by Wagner and Pruss 1993, which holds for
/// supercooled water too), times the lowering by salt of Nayar, Sharqawy, Banchik and Lienhard
/// (2016), Desalination 390, 1–24, eq. 5 ([`crate::cavitation::sea_water_vapour_pressure`]).
pub fn liquid_vapour_pressure(liquid: &Liquid, t: f64, s: f64) -> f64 {
    let p = liquid.vapour_pressure.at(t);
    if s > 0.0 && liquid.vapour_pressure == VapourPressure::Water {
        p * (-4.5818e-4 * s - 2.0443e-6 * s * s).exp()
    } else {
        p
    }
}

/// Density of a vapour of molar mass `molar_mass` (kg/mol) at partial pressure `p` (Pa) and
/// temperature `t` (K), kg/m³ (ideal gas).
pub fn vapour_density(p: f64, t: f64, molar_mass: f64) -> f64 {
    p * molar_mass / (GAS_CONSTANT * t.max(1.0))
}

/// Latent heat of vaporisation of `liquid` at `t` K, J/kg: water from the IAPWS saturation
/// equations and the Clapeyron equation ([`crate::evaporation::water_latent_heat`], at 273.16 K
/// for colder water), other liquids by Watson's law ([`Liquid::latent_heat_at`]).
pub fn latent_heat(liquid: &Liquid, t: f64) -> f64 {
    if liquid.vapour_pressure == VapourPressure::Water {
        crate::evaporation::water_latent_heat(t.max(273.16))
    } else {
        liquid.latent_heat_at(t)
    }
}

/// The mass-transfer coefficient h_m (m/s) of a heat transfer coefficient `h` (W/(m² K)) by
/// the Chilton–Colburn analogy, h / h_m = ρ c_p Le^(2/3): Chilton and Colburn (1934), "Mass
/// transfer (absorption) coefficients: prediction from data on heat transfer and fluid
/// friction", Ind. Eng. Chem. 26, 1183–1187; Incropera et al. (2007), eq. 6.92. `rho_cp` is
/// the gas's ρ c_p (J/(m³ K)), `lewis` = α/D_AB.
pub fn mass_transfer_coefficient(h: f64, rho_cp: f64, lewis: f64) -> f64 {
    h / (rho_cp * lewis.max(1e-12).powf(2.0 / 3.0))
}

/// Recovery factor of a boundary layer: Pr^(1/2) laminar, Pr^(1/3) turbulent (Incropera et al.
/// 2007, §7.2.3; Schlichting and Gersten 2017, "Boundary-Layer Theory", 9th ed., §10.4).
pub fn recovery_factor(prandtl: f64, turbulent: bool) -> f64 {
    if turbulent {
        prandtl.cbrt()
    } else {
        prandtl.sqrt()
    }
}

/// Kinetic heating of a surface in a gas at `speed` (m/s): r V² / (2 c_p), K (the adiabatic
/// wall temperature above the static one).
pub fn kinetic_heating(speed: f64, specific_heat: f64, recovery: f64) -> f64 {
    recovery * speed * speed / (2.0 * specific_heat.max(1e-9))
}

/// Salinity of the unfrozen brine when a share `n` of salt water of salinity `s` freezes and
/// `k` = S_ice/S_brine of the brine is trapped in the ice: S_b = S / (1 − n (1 − k)), g/kg
/// (the salt balance S = n k S_b + (1 − n) S_b; Makkonen 1987).
pub fn brine_salinity(s: f64, n: f64, k: f64) -> f64 {
    s / (1.0 - n.clamp(0.0, 1.0) * (1.0 - k)).max(1e-9)
}

/// Latent heat set free per kg of accretion, J/kg: L_f for fresh water, (1 − k) L_f for salt
/// water, whose trapped brine does not freeze (Makkonen 1987).
pub fn accretion_heat(ice: &IceProperties, salinity: f64, k: f64) -> f64 {
    if salinity > 0.0 {
        (1.0 - k) * ice.latent_heat
    } else {
        ice.latent_heat
    }
}

/// Where an icing surface is: wet above freezing, glaze (part of the water freezes, the rest
/// runs on), rime (all of it freezes where it lands).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum IceRegime {
    Wet,
    Glaze,
    Rime,
}

impl IceRegime {
    pub fn label(self) -> &'static str {
        match self {
            IceRegime::Wet => "wet (no ice)",
            IceRegime::Glaze => "glaze",
            IceRegime::Rime => "rime",
        }
    }
}

/// A point of a surface in icing conditions, for [`messinger`].
#[derive(Clone, Debug, PartialEq)]
pub struct IcingPoint {
    /// Water reaching the surface, kg/(m² s) (collection efficiency × LWC × airspeed, and any
    /// runback).
    pub water: f64,
    /// Its temperature, K, and its speed, m/s (kinetic energy V²/2 per kg).
    pub water_temperature: f64,
    pub water_speed: f64,
    /// Static temperature of the air, K, and its kinetic heating r V∞²/(2 c_p), K.
    pub air_temperature: f64,
    pub kinetic_heating: f64,
    /// Heat transfer coefficient, W/(m² K).
    pub htc: f64,
    /// Mass-transfer coefficient, m/s (0: no evaporation), and the air's vapour density, kg/m³.
    pub mass_transfer: f64,
    pub vapour_density: f64,
    /// Myers's substrate: the conductance from the freezing front into the wall, k_i/B (W/(m² K)),
    /// and the wall's temperature, K (None: an adiabatic wall, Messinger's).
    pub substrate: Option<(f64, f64)>,
    /// The liquid (water; its specific heat c_w, vapour pressure and latent heat) and its salinity,
    /// g/kg.
    pub liquid: Liquid,
    pub salinity: f64,
    /// k = S_ice/S_brine.
    pub brine_entrapment: f64,
    pub ice: IceProperties,
}

/// The Messinger balance of an [`IcingPoint`].
#[derive(Clone, Debug, PartialEq)]
pub struct IcingBalance {
    pub regime: IceRegime,
    /// Share of the water that freezes, 0 to 1.
    pub freezing_fraction: f64,
    /// Surface temperature, K.
    pub surface_temperature: f64,
    /// Ice that grows, kg/(m² s) (frozen water less the ice that sublimates).
    pub ice_rate: f64,
    /// Water that evaporates (or ice that sublimates), kg/(m² s).
    pub evaporation_rate: f64,
    /// Salinity of the unfrozen brine, g/kg.
    pub brine_salinity: f64,
}

/// Find the root of the decreasing function `f` in [lo, hi] (bisection with secant steps), to
/// 1e-10 K.
fn root(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let (mut flo, mut fhi) = (f(lo), f(hi));
    if flo <= 0.0 {
        return lo;
    }
    if fhi >= 0.0 {
        return hi;
    }
    for _ in 0..200 {
        // a secant step, kept well inside the bracket
        let mut x = lo + flo * (hi - lo) / (flo - fhi);
        let w = hi - lo;
        if !(x > lo + 0.01 * w && x < hi - 0.01 * w) {
            x = 0.5 * (lo + hi);
        }
        let fx = f(x);
        if fx > 0.0 {
            lo = x;
            flo = fx;
        } else {
            hi = x;
            fhi = fx;
        }
        if hi - lo < 1e-10 {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// The Messinger (1953) balance of a surface in icing conditions, with the conduction into the
/// substrate of Myers (2001) and the brine of salt water (Makkonen 1987): the freezing fraction,
/// the regime and the surface temperature (see the module's documentation).
pub fn messinger(p: &IcingPoint) -> IcingBalance {
    let cw = p.liquid.specific_heat;
    let k = p.brine_entrapment;
    let lf = accretion_heat(&p.ice, p.salinity, k);
    let mw = p.water.max(0.0);
    let ta = p.air_temperature + p.kinetic_heating;
    let rho_inf = p.vapour_density;
    let m = p.liquid.molar_mass;
    let evaporation = |t: f64, s: f64| p.mass_transfer * (vapour_density(liquid_vapour_pressure(&p.liquid, t, s), t, m) - rho_inf);
    let sublimation = |t: f64| p.mass_transfer * (vapour_density(ice_vapour_pressure(t), t, m) - rho_inf);
    let conduction = |t: f64| p.substrate.map_or(0.0, |(g, tw)| g * (tw - t));
    let kinetic = mw * 0.5 * p.water_speed * p.water_speed;
    // glaze: the freezing fraction at the freezing point of the brine it leaves
    let mut n: f64 = 0.5;
    let mut sb = p.salinity;
    let mut tm = freezing_point(p.ice.freezing_point, sb);
    for _ in 0..100 {
        sb = if p.salinity > 0.0 { brine_salinity(p.salinity, n.clamp(0.0, 1.0), k) } else { 0.0 };
        tm = freezing_point(p.ice.freezing_point, sb);
        let lv = latent_heat(&p.liquid, tm);
        let gain = kinetic + p.htc * (ta - tm) - lv * evaporation(tm, sb) + mw * cw * (p.water_temperature - tm) + conduction(tm);
        let next = if mw > 0.0 {
            -gain / (mw * lf)
        } else if gain < 0.0 {
            1.0
        } else {
            0.0
        };
        let done = (next - n).abs() < 1e-14;
        n = next;
        if done {
            break;
        }
    }
    if n <= 0.0 {
        // wet: the surface above freezing, from the same balance without ice
        let f = |t: f64| kinetic + p.htc * (ta - t) - latent_heat(&p.liquid, t) * evaporation(t, p.salinity) + mw * cw * (p.water_temperature - t) + conduction(t);
        let ts = root(f, tm, tm + 200.0);
        return IcingBalance {
            regime: IceRegime::Wet,
            freezing_fraction: 0.0,
            surface_temperature: ts,
            ice_rate: 0.0,
            evaporation_rate: evaporation(ts, p.salinity),
            brine_salinity: p.salinity,
        };
    }
    if n < 1.0 {
        let ev = evaporation(tm, sb);
        return IcingBalance { regime: IceRegime::Glaze, freezing_fraction: n, surface_temperature: tm, ice_rate: n * mw, evaporation_rate: ev, brine_salinity: sb };
    }
    // rime: all of it freezes; the surface cools below the freezing point
    let tm = freezing_point(p.ice.freezing_point, if p.salinity > 0.0 { p.salinity / k } else { 0.0 });
    let ls = latent_heat(&p.liquid, 273.16) + p.ice.latent_heat;
    let ci = p.ice.specific_heat;
    let f = |t: f64| mw * (cw * (p.water_temperature - tm) + lf + ci * (tm - t)) + kinetic + p.htc * (ta - t) - ls * sublimation(t) + conduction(t);
    let ts = root(f, tm - 250.0, tm);
    let sub = sublimation(ts);
    IcingBalance {
        regime: IceRegime::Rime,
        freezing_fraction: 1.0,
        surface_temperature: ts,
        ice_rate: mw - sub,
        evaporation_rate: sub,
        brine_salinity: if p.salinity > 0.0 { p.salinity / k } else { 0.0 },
    }
}

// ------------------------------------------------------------------ the film's settings together

/// Whether the film of `f` solves its temperature with heat exchange (heat, evaporation or icing
/// on).
pub fn thermal(f: &crate::film::LiquidFilm) -> bool {
    f.heat.is_some() || f.evaporation.is_some() || f.icing.is_some()
}

/// The heat settings of film `f` (the defaults when only evaporation or icing switched it on).
pub fn heat_of(f: &crate::film::LiquidFilm) -> FilmHeat {
    f.heat.clone().unwrap_or_default()
}

/// What is wrong with the film's heat, evaporation and icing settings, in plain words.
pub fn problem(f: &crate::film::LiquidFilm) -> Option<String> {
    f.heat.as_ref().and_then(|h| h.problem()).or_else(|| f.evaporation.as_ref().and_then(|e| e.problem())).or_else(|| f.icing.as_ref().and_then(|i| i.problem()))
}

// ------------------------------------------------------------------ commands

fn film_of<'a>(setup: &'a mut Setup, physics: &str) -> Result<&'a mut Continuum, String> {
    let c = setup.physics.0.iter_mut().find(|c| c.name == physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    if c.film.is_none() {
        return Err(format!("physics {physics} has no liquid film: tick Liquid film on a wall first (boundary.film)"));
    }
    Ok(c)
}

/// `film.heat`: switch the heat exchange of physics `physics`'s film on with `heat`, or off
/// (None; evaporation and icing keep it on with the defaults).
pub fn set_heat(setup: &mut Setup, physics: &str, heat: Option<FilmHeat>) -> Result<NodePath, String> {
    if let Some(p) = heat.as_ref().and_then(|h| h.problem()) {
        return Err(p);
    }
    let c = film_of(setup, physics)?;
    c.film.as_mut().unwrap().heat = heat;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "film"]))
}

/// `film.evaporation`: let physics `physics`'s film evaporate (and the gas's vapour condense on
/// it), or no longer (None).
pub fn set_evaporation(setup: &mut Setup, physics: &str, evaporation: Option<FilmEvaporation>) -> Result<NodePath, String> {
    if let Some(p) = evaporation.as_ref().and_then(|e| e.problem()) {
        return Err(p);
    }
    let c = film_of(setup, physics)?;
    c.film.as_mut().unwrap().evaporation = evaporation;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "film"]))
}

/// `film.icing`: let physics `physics`'s film freeze into ice (`{}`: fresh water, Myers's ice;
/// `{"salinity": 35}`: sea spray), or no longer (None).
pub fn set_icing(setup: &mut Setup, physics: &str, icing: Option<FilmIcing>) -> Result<NodePath, String> {
    if let Some(p) = icing.as_ref().and_then(|i| i.problem()) {
        return Err(p);
    }
    let c = film_of(setup, physics)?;
    c.film.as_mut().unwrap().icing = icing;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "film"]))
}

// ------------------------------------------------------------------ checks

/// The temperatures a physics' gas, walls and liquid start at or are held at, K: what decides
/// whether a film can freeze anywhere.
fn temperatures(setup: &Setup, c: &Continuum) -> Vec<f64> {
    let mut v = vec![];
    if let Some(e) = &c.energy {
        v.push(e.initial_temperature);
    }
    if let Some(f) = &c.film {
        v.push(f.liquid.temperature);
    }
    for r in setup.regions.iter().filter(|r| r.physics == c.name) {
        for b in r.boundaries.iter() {
            if let Some(ThermalBc::Temperature { value }) = b.heat_condition() {
                v.push(value);
            }
            if let BoundaryKind::FreeStream { temperature, .. } = b.kind {
                v.push(temperature);
            }
        }
    }
    v
}

/// The fastest inlet of the regions of physics `c`, m/s (the airspeed of the kinetic heating).
pub fn fastest_inlet(setup: &Setup, c: &Continuum) -> f64 {
    let mut v: f64 = 0.0;
    for r in setup.regions.iter().filter(|r| r.physics == c.name) {
        for b in r.boundaries.iter() {
            if let BoundaryKind::Inlet { speed, .. } = b.kind {
                v = v.max(speed.abs());
            }
        }
    }
    v
}

/// Whether the gas mixture of physics `c` carries water vapour.
pub fn gas_has_vapour(c: &Continuum) -> bool {
    c.species.as_ref().is_some_and(|s| s.components.iter().any(|g| g.is("h2o")))
}

/// Problems with the heat, evaporation and icing of the film of physics `c` (`node`: its film).
pub fn issues(setup: &Setup, c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let Some(f) = c.film.as_ref() else { return v };
    if !thermal(f) {
        return v;
    }
    if let Some(p) = problem(f) {
        let mut fixed = f.clone();
        fixed.heat = f.heat.as_ref().map(|_| FilmHeat::default());
        fixed.evaporation = f.evaporation.as_ref().map(|_| FilmEvaporation::default());
        fixed.icing = f.icing.as_ref().map(|i| FilmIcing { salinity: i.salinity.clamp(0.0, SALINITY_LIMIT), ..FilmIcing::default() });
        v.push(Issue::error(node.clone(), p).rule("film.heat_settings").fix(
            "Use the automatic heat, evaporation and icing settings",
            "film.set",
            json!({"physics": c.name, "film": fixed}),
        ));
    }
    let what = match (f.icing.is_some(), f.evaporation.is_some()) {
        (true, _) => "icing",
        (false, true) => "evaporation",
        _ => "heat exchange",
    };
    if c.energy.is_none() {
        let t = setup_temperature(c);
        v.push(
            Issue::error(
                node.clone(),
                format!("the liquid film's {what} needs heat: switch heat (the energy equation) on in the physics, which gives the gas's temperature next to the film"),
            )
            .rule("film.heat_no_energy")
            .fix("Switch heat on", "energy.set", json!({"physics": c.name, "energy": crate::thermal::Energy::at(t)})),
        );
    }
    if let Some(evaporation) = &f.evaporation {
        let icing = f.icing.is_some();
        let (rh, auto) = evaporation.humidity(icing);
        match &c.species {
            Some(s) if !gas_has_vapour(c) => v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "the film evaporates, but the gas mixture of {} has no water vapour to take it: the vapour leaves the run, and the gas over the film counts as {:.0} % humid",
                        c.name,
                        100.0 * rh
                    ),
                )
                .rule("film.evaporation_vapour")
                .fix("Add water vapour to the gas mixture", "species.add", json!({"physics": c.name, "component": crate::species::Component::of("H2O")}))
                .hint(format!("the mixture's carrier is {}; with water vapour in it the film's vapour goes into the gas and its humidity comes from the flow", s.carrier)),
            ),
            Some(_) => {}
            None => v.push(
                Issue::info(
                    node.clone(),
                    format!(
                        "the film evaporates into a gas of fixed humidity ({:.0} %{}): the vapour leaves the run and does not change the gas; add water vapour to a gas mixture to carry it",
                        100.0 * rh,
                        if auto { ", automatic" } else { "" }
                    ),
                )
                .rule("film.evaporation_no_species"),
            ),
        }
        if !matches!(f.liquid.vapour_pressure, VapourPressure::Water) && gas_has_vapour(c) {
            v.push(
                Issue::warning(node.clone(), format!("the film's liquid is {}, but its vapour goes into the gas's water vapour", f.liquid.name))
                    .rule("film.evaporation_vapour")
                    .hint("give the gas mixture the liquid's own vapour, or use a water film"),
            );
        }
    }
    if let Some(ice) = &f.icing {
        if !matches!(f.liquid.vapour_pressure, VapourPressure::Water) {
            v.push(
                Issue::warning(node.clone(), format!("the film's liquid is {}, but the ice, its freezing point and the brine are water's", f.liquid.name))
                    .rule("film.icing_liquid")
                    .hint("use a water film for icing, or give the ice the liquid's own freezing point and latent heat"),
            );
        }
        let tm = ice.freezing_point();
        let temps = temperatures(setup, c);
        if !temps.is_empty() && temps.iter().all(|t| *t > tm) {
            v.push(
                Issue::info(
                    node.clone(),
                    format!(
                        "icing is on, but the gas, the walls and the liquid all start or are held above the freezing point ({:.2}): no ice forms unless evaporation cools the film below it",
                        In(tm, "K")
                    ),
                )
                .rule("film.icing_no_freezing"),
            );
        }
    }
    if c.time == Time::Steady {
        v.push(
            Issue::info(
                node.clone(),
                "a steady run settles the film's heat at the end of the run, under the gas's flow: the film's heat and vapour do not go back into the gas (run in time for that)",
            )
            .rule("film.heat_steady"),
        );
    }
    v
}

/// A starting temperature for a physics whose energy is switched on by a fix, K: its film
/// liquid's, or 15 °C.
fn setup_temperature(c: &Continuum) -> f64 {
    c.film.as_ref().map_or(crate::thermal::Energy::STANDARD_TEMPERATURE, |f| f.liquid.temperature)
}

// ------------------------------------------------------------------ results

/// The film's heat, vapour and ice on one wall.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmWallHeat {
    pub boundary: String,
    /// The wall's area, m².
    pub area: f64,
    /// Mean temperature of the film over its wet area, K (0: dry).
    pub temperature: f64,
    /// Liquid evaporated from it, kg (steady: kg/s; negative: condensed).
    pub evaporated: f64,
    /// Ice on it, kg, and the thickest ice, m.
    pub ice_mass: f64,
    pub max_ice: f64,
    /// Area with ice on it, m².
    pub iced_area: f64,
    /// Area where the ice is rime (frozen where it landed) at the end, m².
    pub rime_area: f64,
}

/// The heat budget of a run's films, J since the start (steady: W in the settled film), and the
/// liquid they lost to the gas and the ice.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FilmHeatResults {
    pub steady: bool,
    pub walls: Vec<FilmWallHeat>,
    /// Heat from the walls into the films (and their ice).
    pub from_walls: f64,
    /// Heat from the gas over the films' surfaces (with the kinetic heating).
    pub from_gas: f64,
    /// Heat the droplets and the liquid fed in brought (their enthalpy above 0 K, and the
    /// droplets' kinetic energy).
    pub brought: f64,
    /// Heat carried off by the vapour (its enthalpy: the latent heat and the liquid's).
    pub vapour: f64,
    /// Heat carried into the ice (the enthalpy of the ice formed, less what melted).
    pub ice: f64,
    /// Heat that left with the liquid at the films' edges.
    pub left: f64,
    /// Heat in the films now and at the start (transient runs).
    pub stored: f64,
    pub initial: f64,
    /// Liquid evaporated, kg (steady: kg/s).
    pub evaporated: f64,
    /// Ice formed, kg (steady: kg/s), and the ice on the walls now (steady: after `duration`).
    pub frozen: f64,
    pub ice_mass: f64,
    /// Steady runs: how long the icing lasts, s.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub duration: f64,
    /// The vapour went into the gas's water vapour, the gas's temperature took the film's.
    #[serde(default)]
    pub two_way: bool,
}

impl FilmHeatResults {
    /// stored − (initial + in − out): zero when the budget closes, J (steady: W, without the
    /// stored heat).
    pub fn imbalance(&self) -> f64 {
        let change = self.from_walls + self.from_gas + self.brought - self.vapour - self.ice - self.left;
        if self.steady {
            change
        } else {
            self.stored - self.initial - change
        }
    }

    /// One line per wall and one for the heat budget, for the run's notes.
    pub fn lines(&self) -> Vec<String> {
        let (e, m) = if self.steady { ("W", "kg/s") } else { ("J", "kg") };
        let mut v = vec![];
        for w in &self.walls {
            let mut s = format!("film heat on {}: ", w.boundary);
            if w.temperature > 0.0 {
                s.push_str(&format!("mean film temperature {:.2} K", w.temperature));
            } else {
                s.push_str("dry");
            }
            if w.evaporated != 0.0 {
                s.push_str(&format!(", evaporated {} {m}", sig(w.evaporated)));
            }
            if w.ice_mass > 0.0 {
                s.push_str(&format!(
                    ", ice {} kg on {:.0} % of it, thickest {} mm{}",
                    sig(w.ice_mass),
                    100.0 * w.iced_area / w.area.max(1e-300),
                    sig(w.max_ice * 1e3),
                    if w.rime_area > 0.0 { format!(" (rime on {} m²)", sig(w.rime_area)) } else { String::new() }
                ));
                if self.steady {
                    s.push_str(&format!(" after {} s of icing", sig(self.duration)));
                }
            }
            v.push(s);
        }
        let mut s = format!(
            "film heat budget: from the walls {} {e}, from the gas {} {e}, brought by droplets and feeds {} {e}; carried off by the vapour {} {e}, into the ice {} {e}, left at the edges {} {e}",
            sig(self.from_walls),
            sig(self.from_gas),
            sig(self.brought),
            sig(self.vapour),
            sig(self.ice),
            sig(self.left)
        );
        if !self.steady {
            s.push_str(&format!("; stored {} J (at the start {} J)", sig(self.stored), sig(self.initial)));
        }
        s.push_str(&format!("; evaporated {} {m}, frozen {} {m}", sig(self.evaporated), sig(self.frozen)));
        if !self.two_way {
            s.push_str(if self.steady { " (the gas does not feel the film's heat and vapour in a steady run)" } else { " (the vapour leaves the run)" });
        }
        v.push(s);
        v
    }
}

/// A number with three significant digits.
fn sig(x: f64) -> String {
    let a = x.abs();
    if a == 0.0 || !a.is_finite() {
        return format!("{x}");
    }
    if !(1e-3..1e6).contains(&a) {
        return format!("{x:.2e}");
    }
    let digits = (2 - a.log10().floor() as i32).max(0) as usize;
    format!("{x:.digits$}")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sea_water_freezes_lower() {
        // UNESCO (1983): −1.922 °C at 35 g/kg
        assert!((freezing_point(273.15, 35.0) - (273.15 - 1.9223)).abs() < 1e-3, "{}", freezing_point(273.15, 35.0));
        assert_eq!(freezing_point(273.15, 0.0), 273.15);
        assert!(freezing_point(273.15, 70.0) < freezing_point(273.15, 35.0));
    }

    #[test]
    fn vapour_over_ice_is_lower_than_over_supercooled_water() {
        // Murphy and Koop (2005): 259.9 Pa over ice at −10 °C; over supercooled water 286.5 Pa
        let pi = ice_vapour_pressure(263.15);
        assert!((pi - 259.9).abs() < 0.5, "{pi}");
        let pw = liquid_vapour_pressure(&Liquid::water(), 263.15, 0.0);
        assert!((pw - 286.5).abs() < 1.0, "{pw}");
        // at the triple point they agree (611.657 Pa)
        assert!((ice_vapour_pressure(273.16) - 611.657).abs() < 0.5);
        // salt lowers it
        assert!(liquid_vapour_pressure(&Liquid::water(), 280.0, 35.0) < liquid_vapour_pressure(&Liquid::water(), 280.0, 0.0));
    }

    #[test]
    fn brine_balance_keeps_the_salt() {
        let (s, k) = (35.0, BRINE_ENTRAPMENT);
        for n in [0.0, 0.3, 0.7, 1.0] {
            let sb = brine_salinity(s, n, k);
            // the salt in the ice and in the brine that runs on is the salt that came
            assert!((n * k * sb + (1.0 - n) * sb - s).abs() < 1e-12, "{n}");
        }
    }

    fn water_at(t: f64) -> Liquid {
        Liquid { temperature: t, ..Liquid::water() }
    }

    /// The point of the hand calculation: 15 m/s air at −10 °C, h = 50 W/(m² K), 0.01 kg/(m² s)
    /// of droplets at the air's temperature, no evaporation, an adiabatic wall.
    fn point() -> IcingPoint {
        IcingPoint {
            water: 0.01,
            water_temperature: 263.15,
            water_speed: 15.0,
            air_temperature: 263.15,
            kinetic_heating: 0.0,
            htc: 50.0,
            mass_transfer: 0.0,
            vapour_density: 0.0,
            substrate: None,
            liquid: Liquid { specific_heat: 4218.0, ..water_at(263.15) },
            salinity: 0.0,
            brine_entrapment: BRINE_ENTRAPMENT,
            ice: IceProperties::default(),
        }
    }

    #[test]
    fn messinger_by_hand() {
        // n ṁ L_f = h (T_m − T_a) + ṁ c_w (T_m − T_d) − ṁ V²/2
        //   = 50·10 + 0.01·4218·10 − 0.01·112.5 = 500 + 421.8 − 1.125 = 920.675 W/m²
        // n = 920.675 / (0.01 · 3.344e5) = 0.275321...
        let b = messinger(&point());
        assert_eq!(b.regime, IceRegime::Glaze);
        assert!((b.freezing_fraction - 920.675 / 3344.0).abs() < 1e-12, "{}", b.freezing_fraction);
        assert_eq!(b.surface_temperature, 273.15);
        assert!((b.ice_rate - 0.01 * 920.675 / 3344.0).abs() < 1e-14);
        // colder air: all of it freezes (rime), the surface below freezing; the balance
        // ṁ (c_w (T_d − T_m) + L_f + c_i (T_m − T_s) + V²/2) + h (T_a − T_s) = 0
        let cold = IcingPoint { air_temperature: 233.15, water_temperature: 233.15, ..point() };
        let r = messinger(&cold);
        assert_eq!(r.regime, IceRegime::Rime);
        let ts = r.surface_temperature;
        let residual = 0.01 * (4218.0 * (233.15 - 273.15) + 3.344e5 + 2050.0 * (273.15 - ts) + 112.5) + 50.0 * (233.15 - ts);
        assert!(residual.abs() < 1e-6, "{residual}");
        // by hand: T_s = (0.01 (−168 720 + 334 400 + 2050·273.15 + 112.5) + 50·233.15) / (0.01·2050 + 50)
        let by_hand = (0.01 * (-168_720.0 + 334_400.0 + 2050.0 * 273.15 + 112.5) + 50.0 * 233.15) / (0.01 * 2050.0 + 50.0);
        assert!((ts - by_hand).abs() < 1e-8, "{ts} {by_hand}");
        assert_eq!(r.ice_rate, 0.01);
        // warm air: no ice
        let warm = IcingPoint { air_temperature: 280.0, water_temperature: 280.0, ..point() };
        assert_eq!(messinger(&warm).regime, IceRegime::Wet);
    }

    #[test]
    fn myers_substrate_freezes_more() {
        // a wall at −20 °C under 1 mm of ice takes k_i ΔT / B more heat away: more freezes
        let g = ICE_CONDUCTIVITY / 1e-3;
        let p = IcingPoint { substrate: Some((g, 253.15)), ..point() };
        let b = messinger(&p);
        let expect = (920.675 + g * 20.0) / 3344.0;
        assert!(expect >= 1.0 && b.regime == IceRegime::Rime || (b.freezing_fraction - expect).abs() < 1e-12, "{b:?}");
        // a thicker ice insulates: glaze again
        let thick = IcingPoint { substrate: Some((ICE_CONDUCTIVITY / 0.05, 253.15)), ..point() };
        let t = messinger(&thick);
        assert_eq!(t.regime, IceRegime::Glaze);
        assert!((t.freezing_fraction - (920.675 + ICE_CONDUCTIVITY / 0.05 * 20.0) / 3344.0).abs() < 1e-12);
    }

    #[test]
    fn sea_spray_freezes_less() {
        let fresh = messinger(&point());
        let salt = messinger(&IcingPoint { salinity: SEA_SALINITY, ..point() });
        assert_eq!(salt.regime, IceRegime::Glaze);
        // the brine freezes lower and its ice sets less latent heat free per kg: more of it
        // accretes for the same heat, below a lower surface temperature
        assert!(salt.surface_temperature < fresh.surface_temperature - 1.9);
        let sb = brine_salinity(SEA_SALINITY, salt.freezing_fraction, BRINE_ENTRAPMENT);
        assert!((salt.brine_salinity - sb).abs() < 1e-9);
        assert!((salt.surface_temperature - freezing_point(273.15, sb)).abs() < 1e-9);
        // the balance holds at the brine's freezing point
        let tm = salt.surface_temperature;
        let gain = 0.01 * 112.5 + 50.0 * (263.15 - tm) + 0.01 * 4218.0 * (263.15 - tm);
        assert!((salt.freezing_fraction * 0.01 * (1.0 - BRINE_ENTRAPMENT) * FUSION_HEAT + gain).abs() < 1e-6);
    }

    #[test]
    fn chilton_colburn_and_kinetic_heating() {
        // h = 50 W/(m² K), air ρ c_p = 1.2 × 1005, Le = 0.85: h_m = 50 / (1206 × 0.85^(2/3))
        let hm = mass_transfer_coefficient(50.0, 1206.0, 0.85);
        assert!((hm - 50.0 / (1206.0 * 0.85f64.powf(2.0 / 3.0))).abs() < 1e-15);
        // 90 m/s, c_p 1005, turbulent Pr 0.71: r = 0.892, ΔT = 3.6 K
        let r = recovery_factor(0.71, true);
        assert!((kinetic_heating(90.0, 1005.0, r) - r * 8100.0 / 2010.0).abs() < 1e-12);
    }

    #[test]
    fn settings_read_with_defaults() {
        let i: FilmIcing = serde_json::from_str("{}").unwrap();
        assert_eq!(i, FilmIcing::default());
        assert_eq!(i.freezing_point(), 273.15);
        assert_eq!(i.duration_value(), ICING_DURATION);
        assert!((i.entrapment_value() - 1.0 / 3.0).abs() < 1e-15);
        assert!(i.problem().is_none());
        assert!(FilmIcing { salinity: -1.0, ..i.clone() }.problem().is_some());
        let e: FilmEvaporation = serde_json::from_str("{}").unwrap();
        assert_eq!(e.humidity(true), (1.0, true));
        assert_eq!(e.humidity(false), (0.5, true));
        assert!(FilmEvaporation { relative_humidity: Some(1.5) }.problem().is_some());
        let h: FilmHeat = serde_json::from_str("{}").unwrap();
        assert_eq!(h.conductivity, WATER_CONDUCTIVITY);
        // written back without the defaults
        assert_eq!(serde_json::to_value(FilmIcing::sea_spray()).unwrap(), json!({"salinity": 35.0}));
    }
}
