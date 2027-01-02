// SPDX-License-Identifier: AGPL-3.0-or-later
//! Liquid droplets: the particles of an injector made of a liquid break up in the gas stream and
//! heat up and evaporate (STAR-CCM+: "Droplet breakup" and "Evaporation" of a Lagrangian
//! phase with a liquid material; Fluent: "droplet" particles with "Breakup" and
//! "Vaporization" laws).
//!
//! * [`Liquid`] – the droplets' liquid: surface tension, viscosity, heat capacity, latent heat,
//!   boiling point and vapour pressure (water built in).
//! * [`Breakup`] – droplets torn apart by the gas: TAB (O'Rourke and Amsden 1987) for sprays
//!   at moderate Weber numbers, KH-RT (Reitz 1987; Patterson and Reitz 1998; Beale and Reitz
//!   1999) for high-speed injection.
//! * [`Evaporation`] – droplets heat up and evaporate in the gas: one temperature per droplet,
//!   Ranz–Marshall heat and mass transfer, the Spalding mass transfer number and the film
//!   corrections of Abramzon and Sirignano (1989). With the energy equation on, the heat goes
//!   back to the gas; the vapour can be carried by a passive scalar (the gas density does not
//!   change with it until a species model comes).

use crate::issue::{Issue, NodePath};
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;

fn yes() -> bool {
    true
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_zero_u32(x: &u32) -> bool {
    *x == 0
}

/// Universal gas constant, J/(mol K).
pub const GAS_CONSTANT: f64 = 8.314_462_618;
/// Standard atmospheric pressure, Pa.
pub const ATMOSPHERE: f64 = 101_325.0;
/// Molar mass of dry air, kg/mol.
pub const AIR_MOLAR_MASS: f64 = 0.028_965;

/// How the liquid's vapour pressure depends on the temperature.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum VapourPressure {
    /// Water: Wagner and Pruss (1993), "International equations for the saturation properties of
    /// ordinary water substance", J. Phys. Chem. Ref. Data 22, 783–787 (the IAPWS equation).
    Water,
    /// Antoine's equation log10(p / Pa) = a − b / (c + T / K), with the liquid's own constants
    /// (fitted over a temperature range: stay inside it).
    Antoine { a: f64, b: f64, c: f64 },
}

impl VapourPressure {
    /// Saturation pressure at temperature `t` (K), Pa.
    pub fn at(&self, t: f64) -> f64 {
        match *self {
            VapourPressure::Water => {
                // Wagner and Pruss (1993), Eq. 1: ln(p/pc) = Tc/T (a1 τ + a2 τ^1.5 + a3 τ³ + a4 τ^3.5 + a5 τ⁴ + a6 τ^7.5)
                const TC: f64 = 647.096;
                const PC: f64 = 22.064e6;
                const A: [f64; 6] = [-7.859_517_83, 1.844_082_59, -11.786_649_7, 22.680_741_1, -15.961_871_9, 1.801_225_02];
                let t = t.clamp(200.0, TC);
                let tau = 1.0 - t / TC;
                let s = A[0] * tau + A[1] * tau.powf(1.5) + A[2] * tau.powi(3) + A[3] * tau.powf(3.5) + A[4] * tau.powi(4) + A[5] * tau.powf(7.5);
                PC * (TC / t * s).exp()
            }
            VapourPressure::Antoine { a, b, c } => 10f64.powf(a - b / (c + t)),
        }
    }
}

/// The liquid of an injector's droplets. The droplets' density is the injector's.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Liquid {
    pub name: String,
    /// Surface tension against the gas, N/m.
    pub surface_tension: f64,
    /// Dynamic viscosity, Pa s.
    pub viscosity: f64,
    /// Specific heat, J/(kg K).
    pub specific_heat: f64,
    /// Latent heat of vaporisation at the boiling point, J/kg (scaled to other temperatures with
    /// Watson's law).
    pub latent_heat: f64,
    /// Boiling point at atmospheric pressure, K.
    pub boiling_point: f64,
    /// Critical temperature, K (Watson's law).
    pub critical_temperature: f64,
    /// Molar mass, kg/mol.
    pub molar_mass: f64,
    /// Diffusivity of the vapour in the gas at 298.15 K, m²/s (scaled with T^1.75).
    pub diffusivity: f64,
    pub vapour_pressure: VapourPressure,
    /// Temperature of the droplets as they are injected, K.
    pub temperature: f64,
}

impl Liquid {
    /// Water at 20 °C: surface tension 0.0728 N/m, viscosity 1.0e-3 Pa s, specific heat
    /// 4182 J/(kg K) (property tables, e.g. Incropera et al. 2007, Table A.6, interpolated);
    /// latent heat 2.2564e6 J/kg at 373.15 K and critical temperature 647.096 K (IAPWS; Wagner
    /// and Pruss 1993); vapour diffusivity in air 2.60e-5 m²/s at 298.2 K (Cussler 2009,
    /// "Diffusion", 3rd ed., Table 5.1-1).
    pub fn water() -> Liquid {
        Liquid {
            name: "Water".into(),
            surface_tension: 0.0728,
            viscosity: 1.0e-3,
            specific_heat: 4182.0,
            latent_heat: 2.2564e6,
            boiling_point: 373.124,
            critical_temperature: 647.096,
            molar_mass: 0.018_015,
            diffusivity: 2.60e-5,
            vapour_pressure: VapourPressure::Water,
            temperature: 293.15,
        }
    }

    /// Latent heat at temperature `t` (K), J/kg: Watson (1943), "Thermodynamics of the liquid
    /// state", Ind. Eng. Chem. 35, 398–406: L = L_b ((T_c − T)/(T_c − T_b))^0.38.
    pub fn latent_heat_at(&self, t: f64) -> f64 {
        let r = ((self.critical_temperature - t) / (self.critical_temperature - self.boiling_point).max(1e-9)).max(0.0);
        self.latent_heat * r.powf(0.38)
    }

    /// Vapour diffusivity at temperature `t` and pressure `p`, m²/s: T^1.75 / p (Fuller, Schettler
    /// and Giddings 1966, Ind. Eng. Chem. 58(5), 18–27).
    pub fn diffusivity_at(&self, t: f64, p: f64) -> f64 {
        self.diffusivity * (t / 298.15).max(0.0).powf(1.75) * ATMOSPHERE / p.max(1.0)
    }

    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        let all = [
            self.surface_tension,
            self.viscosity,
            self.specific_heat,
            self.latent_heat,
            self.boiling_point,
            self.critical_temperature,
            self.molar_mass,
            self.diffusivity,
            self.temperature,
        ];
        if !all.iter().all(|x| pos(*x)) {
            return Some(format!("liquid {}: surface tension, viscosity, specific heat, latent heat, boiling and critical temperature, molar mass, diffusivity and temperature must all be above zero (water: Liquid::water)", self.name));
        }
        if self.critical_temperature <= self.boiling_point {
            return Some(format!("liquid {}: the critical temperature must be above the boiling point", self.name));
        }
        if let VapourPressure::Antoine { a, b, c } = self.vapour_pressure {
            if ![a, b, c].iter().all(|x| x.is_finite()) || !pos(self.vapour_pressure.at(self.boiling_point)) {
                return Some(format!("liquid {}: the Antoine constants give no vapour pressure at the boiling point", self.name));
            }
        }
        None
    }
}

/// Which breakup model.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BreakupModel {
    /// Taylor analogy breakup (O'Rourke and Amsden 1987, SAE 872089): the droplet's distortion as
    /// a damped spring driven by the gas; it breaks when the distortion reaches half its radius.
    /// For sprays at moderate Weber numbers (bag and stripping breakup).
    #[default]
    Tab,
    /// Kelvin–Helmholtz / Rayleigh–Taylor (Reitz 1987; Patterson and Reitz 1998; Beale and
    /// Reitz 1999): small droplets stripped off the surface by shear waves, and the whole droplet
    /// shattered by its deceleration. For high-speed injection (fuel sprays).
    KhRt,
}

impl BreakupModel {
    pub fn label(self) -> &'static str {
        match self {
            BreakupModel::Tab => "TAB",
            BreakupModel::KhRt => "KH-RT",
        }
    }
}

/// Droplet breakup, part of a physics' particle model.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Breakup {
    #[serde(default)]
    pub model: BreakupModel,
    /// KH-RT: the breakup time constant B1, 0 = automatic (40, Beale and Reitz 1999; 10 to 60 are
    /// used).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub b1: f64,
    /// KH-RT: the Rayleigh–Taylor size constant C_RT, 0 = automatic (0.1, Beale and Reitz 1999).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub c_rt: f64,
    /// Most parcels in the flow, children included: 0 = automatic (ten times the parcels the
    /// injectors release at once). Above it, stripped droplets stay in their parcel.
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub max_parcels: u32,
}

impl Breakup {
    pub const B0: f64 = 0.61;
    pub const B1: f64 = 40.0;
    pub const C_RT: f64 = 0.1;
    pub const C_TAU: f64 = 1.0;

    pub fn b1_value(&self) -> f64 {
        if self.b1 > 0.0 && self.b1.is_finite() {
            self.b1
        } else {
            Self::B1
        }
    }

    pub fn c_rt_value(&self) -> f64 {
        if self.c_rt > 0.0 && self.c_rt.is_finite() {
            self.c_rt
        } else {
            Self::C_RT
        }
    }

    /// The most parcels, for injectors releasing `released` parcels at once.
    pub fn parcel_limit(&self, released: usize) -> usize {
        if self.max_parcels > 0 {
            self.max_parcels as usize
        } else {
            (10 * released).max(1000)
        }
    }

    pub fn problem(&self) -> Option<String> {
        if self.b1 < 0.0 || self.c_rt < 0.0 || !self.b1.is_finite() || !self.c_rt.is_finite() {
            return Some("the breakup constants must be zero (automatic) or above".into());
        }
        None
    }
}

/// Droplet heating and evaporation, part of a physics' particle model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Evaporation {
    /// The film corrections of Abramzon and Sirignano (1989) to the heat and mass transfer (on
    /// by default); off: the classic Ranz–Marshall correlations with the Spalding number only.
    #[serde(default = "yes")]
    pub film: bool,
    /// The gas temperature when the energy equation is off, K; 0 = automatic (293.15 K).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub gas_temperature: f64,
    /// Relative humidity of the gas (0 to 1) when no passive scalar carries the vapour; 0 = dry.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub humidity: f64,
    /// Gas pressure, Pa; 0 = automatic (101 325 Pa).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub pressure: f64,
    /// The passive scalar of the physics that carries the vapour as a mass fraction (kg/kg):
    /// the droplets read the humidity from it and put the evaporated mass into it. Empty: the
    /// vapour is not followed.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub vapour_scalar: String,
}

impl Default for Evaporation {
    fn default() -> Self {
        Evaporation { film: true, gas_temperature: 0.0, humidity: 0.0, pressure: 0.0, vapour_scalar: String::new() }
    }
}

impl Evaporation {
    pub const GAS_TEMPERATURE: f64 = 293.15;

    pub fn gas_temperature_value(&self) -> f64 {
        if self.gas_temperature > 0.0 && self.gas_temperature.is_finite() {
            self.gas_temperature
        } else {
            Self::GAS_TEMPERATURE
        }
    }

    pub fn pressure_value(&self) -> f64 {
        if self.pressure > 0.0 && self.pressure.is_finite() {
            self.pressure
        } else {
            ATMOSPHERE
        }
    }

    pub fn problem(&self) -> Option<String> {
        if !(0.0..=1.0).contains(&self.humidity) {
            return Some("the relative humidity goes from 0 (dry) to 1 (saturated)".into());
        }
        if self.gas_temperature < 0.0 || self.pressure < 0.0 || !self.gas_temperature.is_finite() || !self.pressure.is_finite() {
            return Some("the gas temperature (K) and pressure (Pa) must be zero (automatic) or above".into());
        }
        None
    }
}

/// Mass fraction of vapour in a gas of molar mass `gas` at partial pressure `pv` of a total `p`.
pub fn vapour_mass_fraction(pv: f64, p: f64, liquid_molar_mass: f64, gas_molar_mass: f64) -> f64 {
    let x = (pv / p).clamp(0.0, 1.0);
    x * liquid_molar_mass / (x * liquid_molar_mass + (1.0 - x) * gas_molar_mass).max(1e-300)
}

/// Problems with the droplet settings of `setup` (the breakup and evaporation settings themselves
/// are checked with the particle model, rule `particles.settings`).
pub fn issues(setup: &crate::setup::Setup) -> Vec<Issue> {
    let mut v = vec![];
    for c in setup.physics.iter() {
        let Some(m) = c.particles.as_ref() else { continue };
        let node = NodePath::new(&["physics", &c.name, "particles"]);
        if (m.breakup.is_some() || m.evaporation.is_some()) && !setup.injectors.is_empty() && setup.injectors.iter().all(|i| i.liquid.is_none()) {
            let first = setup.injectors.iter().next().expect("not empty");
            let fix = crate::particles::Injector { liquid: Some(Liquid::water()), density: 998.0, ..first.clone() };
            v.push(
                Issue::warning(node.clone(), "breakup and evaporation act on droplets, but no injector releases a liquid: give an injector its liquid")
                    .rule("droplets.no_liquid")
                    .fix("Make the first injector's particles water droplets", "injector.set", json!({"injector": fix})),
            );
        }
        if let Some(e) = m.evaporation.as_ref() {
            if !e.vapour_scalar.is_empty() && !c.scalars.iter().any(|s| s.name == e.vapour_scalar) {
                v.push(
                    Issue::error(node.clone(), format!("the vapour goes into passive scalar \"{}\", which physics {} does not have", e.vapour_scalar, c.name))
                        .rule("evaporation.vapour_scalar")
                        .fix("Add it", "scalar.add", json!({"physics": c.name, "scalar": crate::thermal::PassiveScalar::gas(&e.vapour_scalar)})),
                );
            }
            if c.energy.is_none() {
                v.push(
                    Issue::info(
                        node.clone(),
                        format!(
                            "the energy equation is off: droplets heat and evaporate in gas at a fixed {:.1} and the gas does not cool; switch energy on for two-way heat transfer",
                            In(e.gas_temperature_value(), "K")
                        ),
                    )
                    .rule("evaporation.no_energy"),
                );
            }
        }
    }
    for inj in setup.injectors.iter() {
        if let Some(p) = inj.liquid.as_ref().and_then(|l| l.problem()) {
            v.push(Issue::error(NodePath::new(&["injectors", &inj.name]), p).rule("droplets.liquid"));
        }
    }
    v
}

// ------------------------------------------------------------------ results

/// A value in one cell (cells without droplets are left out).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct CellValue {
    pub cell: u32,
    pub value: f64,
}

/// What the droplets did: breakups, evaporation, and the cell fields for scenes.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct DropletResults {
    /// Breakup and evaporation settings, in one line.
    pub method: String,
    /// Breakups (TAB breakups, KH stripping and RT shattering events).
    pub breakups: u64,
    /// Child parcels made by breakup.
    pub children: u64,
    /// Mass evaporated, kg/s (steady) or kg (transient).
    pub evaporated: f64,
    /// Sauter mean diameter D32 of the droplets in each cell they pass, m.
    pub sauter: Vec<CellValue>,
    /// Vapour put into each cell, kg/(m³ s).
    pub vapour: Vec<CellValue>,
    /// Heat taken from the gas in each cell, W/m³ (negative: the droplets heat the gas).
    pub heat: Vec<CellValue>,
    /// Overall D32 of the droplets injected, and of those at their end (escaped, stuck, in flow), m.
    pub injected_d32: f64,
    pub final_d32: f64,
}

impl DropletResults {
    /// One line for a run note.
    pub fn summary(&self) -> String {
        let mut s = format!("droplets: D32 {:.1} µm injected, {:.1} µm at the end", self.injected_d32 * 1e6, self.final_d32 * 1e6);
        if self.breakups > 0 {
            s.push_str(&format!(", {} breakups ({} child parcels)", self.breakups, self.children));
        }
        if self.evaporated > 0.0 {
            s.push_str(&format!(", {:.3e} kg/s evaporated", self.evaporated));
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_properties() {
        let w = Liquid::water();
        assert!(w.problem().is_none());
        // normal boiling point: 101.325 kPa (IAPWS)
        let p = w.vapour_pressure.at(373.124);
        assert!((p - ATMOSPHERE).abs() < 50.0, "{p}");
        // 20 °C: 2.339 kPa (IAPWS-95 tables)
        let p20 = w.vapour_pressure.at(293.15);
        assert!((p20 - 2339.0).abs() < 3.0, "{p20}");
        assert!((w.latent_heat_at(w.boiling_point) - w.latent_heat).abs() < 1e-6);
        // 25 °C: 2442 kJ/kg (steam tables); Watson's law within 2 %
        assert!((w.latent_heat_at(298.15) / 2.4417e6 - 1.0).abs() < 0.02);
        let e: Evaporation = serde_json::from_str("{}").unwrap();
        assert_eq!(e, Evaporation::default());
        assert!(e.film);
        let b: Breakup = serde_json::from_str("{}").unwrap();
        assert_eq!(b.model, BreakupModel::Tab);
        assert_eq!(b.b1_value(), 40.0);
    }
}
