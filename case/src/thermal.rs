// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat and transported scalars in the run model: the energy equation of a physics
//! ("Segregated fluid temperature" in STAR-CCM+, "Energy" in Fluent), buoyancy from temperature
//! and concentration differences (Boussinesq), passive scalars ("Passive scalar", "User-defined
//! scalar"), and what boundaries do with them.
//!
//! Temperatures are in kelvin, heat fluxes in W/m² into the fluid. The flow stays
//! incompressible: the density changes only in the buoyancy force, which holds while the
//! temperature differences are small against the absolute temperature (β ΔT ≲ 0.1, about 30 K
//! in air) — beyond that the physics needs a variable density model (an ideal gas at low Mach
//! number, [`crate::species::DensityModel`]).

use serde::{Deserialize, Serialize};

/// The energy equation of a physics.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Energy {
    /// Temperature everywhere at the start, and at inlets that do not give their own, K.
    pub initial_temperature: f64,
    /// Buoyancy from temperature differences (Boussinesq): warm fluid rises. Needs gravity.
    #[serde(default)]
    pub buoyancy: bool,
    /// Temperature at which the fluid has the material's density, K (default: the initial
    /// temperature). The buoyancy force is −g β (T − T_ref).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_temperature: Option<f64>,
    /// Turbulent Prandtl number (0.85 for air and water).
    #[serde(default = "Energy::default_prandtl_t")]
    pub turbulent_prandtl: f64,
    /// Thermal radiation through the fluid and between walls (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radiation: Option<crate::radiation::Radiation>,
}

impl Energy {
    pub const PRANDTL_T: f64 = 0.85;
    /// Sea-level temperature of the standard atmosphere, K (15 °C).
    pub const STANDARD_TEMPERATURE: f64 = 288.15;

    fn default_prandtl_t() -> f64 {
        Energy::PRANDTL_T
    }

    /// Energy at `t` K, without buoyancy.
    pub fn at(t: f64) -> Energy {
        Energy { initial_temperature: t, buoyancy: false, reference_temperature: None, turbulent_prandtl: Energy::PRANDTL_T, radiation: None }
    }

    pub fn reference(&self) -> f64 {
        self.reference_temperature.unwrap_or(self.initial_temperature)
    }
}

/// A scalar carried by the flow: a gas concentration, smoke, dye, the age of the air.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PassiveScalar {
    pub name: String,
    /// Unit to show ("", "kg/kg", "ppm", "s").
    #[serde(default)]
    pub unit: String,
    /// Molecular diffusivity, m²/s (gases in air about 1e-5 to 2e-5, salts in water 1e-9).
    pub diffusivity: f64,
    /// Turbulent Schmidt number (0.7 by default).
    #[serde(default = "PassiveScalar::default_schmidt_t")]
    pub turbulent_schmidt: f64,
    /// Value everywhere at the start, and at inlets that do not give their own.
    #[serde(default)]
    pub initial: f64,
    /// Keep the value between 0 and 1 (a mass or volume fraction).
    #[serde(default)]
    pub fraction: bool,
    /// Buoyancy from this scalar: ρ/ρ₀ − 1 = −expansion · (value − initial). Negative for a
    /// heavier-than-air gas; None: the scalar does not change the density.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expansion: Option<f64>,
}

impl PassiveScalar {
    pub const SCHMIDT_T: f64 = 0.7;

    fn default_schmidt_t() -> f64 {
        PassiveScalar::SCHMIDT_T
    }

    /// A mass fraction of a gas in air (diffusivity 2e-5 m²/s), starting at zero.
    pub fn gas(name: &str) -> PassiveScalar {
        PassiveScalar {
            name: name.into(),
            unit: "kg/kg".into(),
            diffusivity: 2e-5,
            turbulent_schmidt: PassiveScalar::SCHMIDT_T,
            initial: 0.0,
            fraction: true,
            expansion: None,
        }
    }
}

impl crate::objects::Named for PassiveScalar {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, n: String) {
        self.name = n;
    }
}

/// What a boundary does with heat.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ThermalBc {
    /// Given temperature, K (a heated wall, the temperature of an inflow).
    Temperature { value: f64 },
    /// Given heat flux into the fluid, W/m² (negative: the wall cools the fluid).
    HeatFlux { value: f64 },
    /// No heat through it (walls without a condition are adiabatic).
    Adiabatic,
    /// Convection to the surroundings ("Convection" in STAR-CCM+ and Fluent): the wall gives
    /// the heat flux q = h (T_ambient − T_wall) into the fluid, with `htc` the heat transfer
    /// coefficient of the outside, W/(m²·K), and `ambient` the temperature of the surroundings, K.
    /// The wall temperature is that of the fluid next to it; a [`ThinWall`] adds its resistance.
    Convection { htc: f64, ambient: f64 },
}

impl ThermalBc {
    /// The wall as one convection condition `(h_eff, T_ambient)`, W/(m²·K) and K, when its heat
    /// goes through a resistance outside the fluid: a convection, or a temperature behind a
    /// thin wall. The resistances add in series, 1/h_eff = 1/h + t/k. None for the conditions
    /// that give the heat directly (a temperature on the wall's fluid side, a heat flux, adiabatic).
    pub fn outside_resistance(self, thin: Option<ThinWall>) -> Option<(f64, f64)> {
        let r = thin.map_or(0.0, |t| t.resistance());
        match self {
            ThermalBc::Convection { htc, ambient } => Some((1.0 / (1.0 / htc + r), ambient)),
            ThermalBc::Temperature { value } if r > 0.0 => Some((1.0 / r, value)),
            _ => None,
        }
    }
}

/// A thin wall: a layer of solid that is not meshed and adds a thermal resistance in series
/// with a wall's heat condition ("Thin wall" in STAR-CCM+, "Wall Thickness" with a material in
/// Fluent). It acts on a temperature or a convection condition; a given heat flux passes through
/// it unchanged.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ThinWall {
    /// Thickness of the layer, m.
    pub thickness: f64,
    /// Thermal conductivity of its material, W/(m·K) (steel about 45, glass 1, brick 0.7,
    /// wood 0.15, mineral wool 0.04).
    pub conductivity: f64,
}

impl ThinWall {
    /// The thermal resistance per unit area, m²·K/W: t / k.
    pub fn resistance(&self) -> f64 {
        self.thickness / self.conductivity
    }

    /// Whether both numbers are usable (above zero).
    pub fn valid(&self) -> bool {
        self.thickness.is_finite() && self.thickness > 0.0 && self.conductivity.is_finite() && self.conductivity > 0.0
    }
}

/// What a boundary does with one passive scalar.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ScalarCondition {
    /// The scalar's name.
    pub scalar: String,
    /// The value (at inlets and walls), or the flux into the fluid per unit area and time with
    /// `flux` (a wall that releases a gas, in unit·m/s).
    pub value: f64,
    #[serde(default)]
    pub flux: bool,
}

/// Fluid properties for heat, at the material's temperature.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ThermalProperties {
    /// Specific heat at constant pressure, J/(kg·K).
    pub specific_heat: f64,
    /// Thermal conductivity, W/(m·K).
    pub conductivity: f64,
    /// Thermal expansion coefficient, 1/K (1/T for an ideal gas).
    pub expansion: f64,
}

/// Buoyancy-driven flow regimes, from the Rayleigh number Ra = g β ΔT L³ / (ν α) of a heated
/// surface or cavity: laminar natural convection below about 10⁸ (vertical plates and
/// cavities), transitional to 10⁹ and turbulent above (Incropera & DeWitt, ch. 9).
pub fn rayleigh(g: f64, beta: f64, delta_t: f64, length: f64, nu: f64, alpha: f64) -> f64 {
    g * beta * delta_t.abs() * length.powi(3) / (nu * alpha)
}

/// Richardson number Ri = g β ΔT L / U²: buoyancy against inertia. Below about 0.1 forced
/// convection dominates and buoyancy can be left out; above about 10 natural convection
/// dominates; in between both matter (mixed convection).
pub fn richardson(g: f64, beta: f64, delta_t: f64, length: f64, speed: f64) -> f64 {
    g * beta * delta_t.abs() * length / (speed * speed).max(1e-300)
}

/// How much warmer than the still fluid round it (K) a part gets that gives off `flux` (W/m²), by the flow that its own warmth
/// sets up along it ([`crate::radiation::h_natural`]), under gravity `g` (m/s²) in a fluid of expansion `beta` (1/K),
/// kinematic viscosity `nu`, thermal diffusivity `alpha` (m²/s) and `conductivity` (W/(m·K)). `length` (m) is how far the
/// fluid goes along the part, from under it to where it leaves it: with that one law serves bodies of any shape (Lienhard
/// 1973, Int. J. Heat Mass Transfer 16, 2121). That is the height of a plate on edge, and the height and the width of a block.
pub fn warmth_in_still_fluid(g: f64, beta: f64, flux: f64, length: f64, nu: f64, alpha: f64, conductivity: f64) -> f64 {
    let carried = |dt: f64| crate::radiation::h_natural(rayleigh(g, beta, dt, length, nu, alpha), nu / alpha, conductivity, length);
    // what is carried off per kelvin goes as the third root of the warmth at most, so this closes in threefold each time
    (0..40).fold(1.0, |dt, _| flux / carried(dt))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_warm_surface_in_still_fluid() {
        // 10 W off a plate 150 mm high with 0.051 m² of surface, in air at 20 °C
        let (beta, nu, alpha, k) = (3.41e-3, 1.51e-5, 2.11e-5, 0.0257);
        let over = |watts: f64| warmth_in_still_fluid(9.81, beta, watts / 0.051, 0.15, nu, alpha, k);
        let t = over(10.0);
        let h = crate::radiation::h_natural(rayleigh(9.81, beta, t, 0.15, nu, alpha), nu / alpha, k, 0.15);
        assert!((h * t * 0.051 - 10.0).abs() < 1e-9 && (34.0..39.0).contains(&t), "{t} K at {h} W/(m² K)");
        // what the runs of such parts gave: on edge, lying flat, and a block of 30 × 30 × 10 mm with 2 W. What lies flat gets
        // warmer than the law says, since the air under it has to find its way out
        for (flux, length, run) in [(10.0 / 0.051, 0.15 + 0.01, 37.3), (10.0 / 0.051, 0.01 + 0.15, 43.4), (2.0 / 0.003, 0.01 + 0.03, 78.1)] {
            let t = warmth_in_still_fluid(9.81, beta, flux, length, nu, alpha, k);
            assert!((0.7..1.05).contains(&(t / run)), "{t} K, and {run} K in the run");
        }
        // the more it makes the faster the air rises, so ten times the heat is less than ten times the warmth
        assert!((5.5..7.0).contains(&(over(100.0) / t)), "{}", over(100.0) / t);
        assert_eq!(over(0.0), 0.0);
    }

    #[test]
    fn energy_reads_with_defaults() {
        let e: Energy = serde_json::from_str(r#"{"initial_temperature": 293.15}"#).unwrap();
        assert_eq!(e.reference(), 293.15);
        assert!(!e.buoyancy);
        assert_eq!(e.turbulent_prandtl, 0.85);
        let t: ThermalBc = serde_json::from_str(r#"{"type": "heat_flux", "value": 500}"#).unwrap();
        assert_eq!(t, ThermalBc::HeatFlux { value: 500.0 });
    }

    #[test]
    fn resistances_add_in_series() {
        let c: ThermalBc = serde_json::from_str(r#"{"type": "convection", "htc": 10, "ambient": 300}"#).unwrap();
        assert_eq!(c.outside_resistance(None), Some((10.0, 300.0)));
        // 1/h_eff = 1/10 + 0.01/0.1 = 0.2
        let thin = ThinWall { thickness: 0.01, conductivity: 0.1 };
        let (h, t) = c.outside_resistance(Some(thin)).unwrap();
        assert!((h - 5.0).abs() < 1e-12 && t == 300.0);
        // a temperature behind a thin wall is a convection with h = k/t; alone it is not
        assert_eq!(ThermalBc::Temperature { value: 320.0 }.outside_resistance(Some(thin)), Some((10.0, 320.0)));
        assert_eq!(ThermalBc::Temperature { value: 320.0 }.outside_resistance(None), None);
        // a given flux or an adiabatic wall passes through unchanged
        assert_eq!(ThermalBc::HeatFlux { value: 5.0 }.outside_resistance(Some(thin)), None);
        assert_eq!(ThermalBc::Adiabatic.outside_resistance(Some(thin)), None);
        assert!(thin.valid() && !ThinWall { thickness: 0.0, conductivity: 1.0 }.valid());
    }

    #[test]
    fn rayleigh_and_richardson() {
        // air at 15 °C, 1 m tall wall 10 K warmer
        let (nu, alpha) = (1.46e-5, 2.05e-5);
        let ra = rayleigh(9.81, 1.0 / 288.15, 10.0, 1.0, nu, alpha);
        assert!(ra > 1e9 && ra < 2e9, "{ra}");
        assert!((richardson(9.81, 1.0 / 288.15, 10.0, 1.0, 1.0) - 0.34).abs() < 0.01);
    }
}
