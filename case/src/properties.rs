// SPDX-License-Identifier: AGPL-3.0-or-later
//! Temperature-dependent material properties, the part beyond the laws themselves
//! ([`crate::property_law`]): the reference correlations of air, water and water vapour
//! ([`air`], [`water`]), the kinetic theory of dilute gases ([`kinetic`]), a material's
//! properties at a temperature with the laws that follow other properties ([`State`]), its
//! sensible enthalpy ([`enthalpy`]), the mixture-averaged transport of gas mixtures
//! ([`mixture`]) and the case checks of all this ([`checks`]).
//!
//! The energy equation keeps the enthalpy consistent with the specific heat,
//! h(T) = ∫_{T°}^{T} c_p dT with T° = 298.15 K: every law of the specific heat has its
//! integral ([`crate::property_law::PropertyLaw::enthalpy`]).
//!
//! Written from the textbooks, papers and releases cited, not from any CFD code.

pub mod air;
pub mod checks;
pub mod kinetic;
pub mod mixture;
pub mod water;

use crate::combustion::thermo;
use crate::property_law::PropertyLaw;
use crate::setup::Material;
use serde::{Deserialize, Serialize};

pub use crate::property_law::Property;
pub use mixture::{Diffusion, MixtureTransport};

/// The temperature the sensible enthalpy counts from, K (that of the NASA polynomials' heats
/// of formation).
pub const T_REFERENCE: f64 = thermo::T_STANDARD;

/// A fluid with reference correlations of its properties.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Fluid {
    /// Dry air at 1 atm.
    Air,
    /// Liquid water at 1 atm.
    Water,
    /// Steam at 1 atm.
    WaterVapour,
}

impl Fluid {
    pub const ALL: [Fluid; 3] = [Fluid::Air, Fluid::Water, Fluid::WaterVapour];

    pub fn id(self) -> &'static str {
        match self {
            Fluid::Air => "air",
            Fluid::Water => "water",
            Fluid::WaterVapour => "water_vapour",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Fluid::Air => "Air",
            Fluid::Water => "Water",
            Fluid::WaterVapour => "Water vapour",
        }
    }

    /// Whether the fluid has a correlation of property `p`.
    pub fn has(self, p: Property) -> bool {
        !matches!((self, p), (Fluid::Air | Fluid::WaterVapour, Property::Density))
    }

    /// What it has correlations of, for messages.
    pub fn offers(self) -> &'static str {
        match self {
            Fluid::Water => "it has the density, viscosity, conductivity and specific heat",
            _ => "it has the viscosity, conductivity and specific heat (its density follows the ideal gas)",
        }
    }

    /// The reference fluid of a built-in material's name (Air, Water, Water vapour and their
    /// boiling forms), for the advice on constant properties.
    pub fn of_material(name: &str) -> Option<Fluid> {
        let n = name.trim().to_lowercase();
        if n == "air" || n.starts_with("air ") {
            return Some(Fluid::Air);
        }
        if n == "water" || n.starts_with("water ") && !n.starts_with("water vapour") || n == crate::evaporation::BOILING_WATER.to_lowercase() {
            return Some(Fluid::Water);
        }
        if n.starts_with(&crate::setup::WATER_VAPOUR.to_lowercase()) || n == crate::evaporation::STEAM.to_lowercase() {
            return Some(Fluid::WaterVapour);
        }
        None
    }

    /// Where its correlation of property `p` comes from.
    pub fn source(self, p: Property) -> &'static str {
        match (self, p) {
            (Fluid::Air, Property::Viscosity | Property::Conductivity) => {
                "Lemmon & Jacobsen (2004), Viscosity and thermal conductivity equations for nitrogen, oxygen, argon, and air, Int. J. Thermophys. 25, 21–69"
            }
            (Fluid::Air, _) => "NASA polynomials of N₂ and O₂ (GRI-Mech 3.0 thermodynamic data; McBride, Gordon & Reno 1993) with argon, in the air of Lemmon et al. (2000)",
            (Fluid::Water, Property::Density) => "Kell (1975), Density, thermal expansivity, and compressibility of liquid water from 0° to 150 °C, J. Chem. Eng. Data 20, 97–105",
            (Fluid::Water, Property::Viscosity) => "IAPWS R12-08 (2008); Huber et al. (2009), J. Phys. Chem. Ref. Data 38, 101–125; at Kell's (1975) density",
            (Fluid::Water, Property::Conductivity) => "IAPWS R15-11 (2011); Huber et al. (2012), J. Phys. Chem. Ref. Data 41, 033102; at Kell's (1975) density",
            (Fluid::Water, Property::SpecificHeat) => "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, Table A.6 (saturated water)",
            (Fluid::WaterVapour, Property::Viscosity) => "IAPWS R12-08 (2008); Huber et al. (2009), J. Phys. Chem. Ref. Data 38, 101–125; ideal-gas density at 1 atm",
            (Fluid::WaterVapour, Property::Conductivity) => "IAPWS R15-11 (2011); Huber et al. (2012), J. Phys. Chem. Ref. Data 41, 033102; ideal-gas density at 1 atm",
            (Fluid::WaterVapour, _) => "NASA polynomial of H₂O (GRI-Mech 3.0 thermodynamic data; McBride, Gordon & Reno 1993)",
        }
    }

    /// The temperatures (K) its correlation of property `p` holds over.
    pub fn range(self, p: Property) -> (f64, f64) {
        match (self, p) {
            (Fluid::Air, Property::SpecificHeat) => (200.0, 3500.0),
            (Fluid::Air, _) => air::RANGE,
            (Fluid::Water, Property::SpecificHeat) => (273.15, 400.0),
            (Fluid::Water, _) => water::KELL_RANGE,
            (Fluid::WaterVapour, Property::SpecificHeat) => (300.0, 3500.0),
            (Fluid::WaterVapour, _) => water::STEAM_RANGE,
        }
    }

    /// The value of property `p` at `t` K.
    pub fn value(self, p: Property, t: f64) -> f64 {
        match (self, p) {
            (Fluid::Air, Property::Viscosity) => air::viscosity_1atm(t),
            (Fluid::Air, Property::Conductivity) => air::conductivity_1atm(t),
            (Fluid::Air, _) => air::specific_heat(t),
            (Fluid::Water, Property::Density) => water::liquid_density(t),
            (Fluid::Water, Property::Viscosity) => water::liquid_viscosity(t),
            (Fluid::Water, Property::Conductivity) => water::liquid_conductivity(t),
            (Fluid::Water, Property::SpecificHeat) => crate::property_law::interpolate(&water::LIQUID_SPECIFIC_HEAT, t),
            (Fluid::WaterVapour, Property::Viscosity) => water::steam_viscosity(t),
            (Fluid::WaterVapour, Property::Conductivity) => water::steam_conductivity(t),
            (Fluid::WaterVapour, _) => thermo::thermo("h2o").expect("water vapour").cp(t),
        }
    }

    /// ∫_{T°}^{T} c_p dT, J/kg.
    pub fn enthalpy(self, t: f64) -> f64 {
        match self {
            Fluid::Air => air::enthalpy(t),
            Fluid::Water => crate::property_law::table_integral(&water::LIQUID_SPECIFIC_HEAT, T_REFERENCE, t),
            Fluid::WaterVapour => thermo::thermo("h2o").expect("water vapour").h_sensible(t),
        }
    }
}

/// A material's properties at one temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    /// kg/m³
    pub density: f64,
    /// Pa·s (the Newtonian viscosity; a non-Newtonian law acts on top of it)
    pub viscosity: f64,
    /// W/(m·K) (zero without heat properties)
    pub conductivity: f64,
    /// J/(kg·K) (zero without heat properties)
    pub specific_heat: f64,
}

impl State {
    /// The properties of material `m` at `t` K: its laws ([`Material::laws`], Sutherland's law
    /// for the viscosity), or its constants.
    pub fn at(m: &Material, t: f64) -> State {
        let viscosity = m.viscosity_law().at(t);
        let (conductivity, specific_heat) = match m.thermal {
            Some(th) => {
                let cp = law_value(m.laws.specific_heat.as_ref(), Property::SpecificHeat, t, th.specific_heat);
                (conductivity(m, t, viscosity, cp, th.conductivity), cp)
            }
            None => (0.0, 0.0),
        };
        State { density: law_value(m.laws.density.as_ref(), Property::Density, t, m.density), viscosity, conductivity, specific_heat }
    }

    /// Prandtl number μ c_p / λ (NaN without heat properties).
    pub fn prandtl(&self) -> f64 {
        self.viscosity * self.specific_heat / self.conductivity
    }
}

fn law_value(law: Option<&PropertyLaw>, p: Property, t: f64, constant: f64) -> f64 {
    law.map_or(constant, |l| l.value(p, t, constant))
}

/// The conductivity of `m` at `t` K with its viscosity `mu` and specific heat `cp` there.
fn conductivity(m: &Material, t: f64, mu: f64, cp: f64, constant: f64) -> f64 {
    match &m.laws.conductivity {
        Some(PropertyLaw::Prandtl { prandtl }) => mu * cp / prandtl,
        Some(PropertyLaw::Eucken { molar_mass }) => kinetic::modified_eucken(mu, cp, crate::gas::R_UNIVERSAL / molar_mass),
        l => law_value(l.as_ref(), Property::Conductivity, t, constant),
    }
}

/// Property `p` of material `m` at `t` K (None: the material has no heat properties for the
/// conductivity or the specific heat).
pub fn value(m: &Material, p: Property, t: f64) -> Option<f64> {
    match p {
        Property::Density => Some(law_value(m.laws.density.as_ref(), p, t, m.density)),
        Property::Viscosity => Some(m.viscosity_law().at(t)),
        Property::SpecificHeat => m.thermal.map(|th| law_value(m.laws.specific_heat.as_ref(), p, t, th.specific_heat)),
        Property::Conductivity => {
            let th = m.thermal?;
            let cp = law_value(m.laws.specific_heat.as_ref(), Property::SpecificHeat, t, th.specific_heat);
            Some(conductivity(m, t, m.viscosity_law().at(t), cp, th.conductivity))
        }
    }
}

/// The sensible enthalpy of material `m` at `t` K, ∫_{T°}^{T} c_p dT, J/kg: by its law of the
/// specific heat, or c_p (T − T°) with its constant one.
pub fn enthalpy(m: &Material, t: f64) -> f64 {
    let cp = m.thermal.map_or(0.0, |th| th.specific_heat);
    m.laws.specific_heat.as_ref().and_then(|l| l.enthalpy(t, cp)).unwrap_or(cp * (t - T_REFERENCE))
}

/// The largest relative change of property `p` of material `m` between temperatures `a` and
/// `b` (K) by its laws, or, for a built-in fluid without laws of its own, by its reference
/// correlation (zero when neither is known): |v(b) − v(a)| / v(a), for the advice on constant
/// properties.
pub fn spread(m: &Material, p: Property, a: f64, b: f64) -> f64 {
    let own = m.laws.law(p).is_some_and(|l| *l != PropertyLaw::Constant) || (p == Property::Viscosity && m.sutherland.is_some());
    let v = |t: f64| -> f64 {
        if own {
            value(m, p, t).unwrap_or(f64::NAN)
        } else {
            Fluid::of_material(&m.name).filter(|f| f.has(p)).map_or(f64::NAN, |f| f.value(p, t))
        }
    };
    let (va, vb) = (v(a), v(b));
    if !(va.is_finite() && vb.is_finite() && va.abs() > 0.0) {
        return 0.0;
    }
    ((vb - va) / va).abs()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::property_law::PropertyLaws;
    use crate::setup::material;

    /// A material with laws takes them, the Prandtl and Eucken laws follow the viscosity and
    /// specific heat, and one without keeps its constants.
    #[test]
    fn state_of_a_material() {
        let mut air = material("Air").unwrap();
        air.sutherland = None;
        let c = State::at(&air, 600.0);
        assert_eq!((c.viscosity, c.conductivity), (1.789e-5, 0.0253));
        air.laws = PropertyLaws {
            viscosity: Some(PropertyLaw::Sutherland { temperature: 273.15, constant: 110.4 }),
            conductivity: Some(PropertyLaw::Prandtl { prandtl: 0.7 }),
            ..Default::default()
        };
        air.viscosity = 1.716e-5;
        let s = State::at(&air, 600.0);
        assert!(s.viscosity > 2.9e-5 && s.viscosity < 3.1e-5, "{}", s.viscosity);
        assert!((s.prandtl() - 0.7).abs() < 1e-12);
        assert_eq!(value(&air, Property::Conductivity, 600.0), Some(s.conductivity));
        assert!((enthalpy(&air, 398.15) - 100.0 * 1005.0).abs() < 1e-9);
        // kinetic theory with Eucken and NASA: nitrogen at 300 K within 3 % of Incropera &
        // DeWitt, Table A.4 (μ 178.2 μPa·s, λ 25.9 mW/(m·K), c_p 1041 J/(kg·K))
        let mut n2 = air.clone();
        n2.laws = PropertyLaws {
            viscosity: Some(PropertyLaw::KineticTheory { molar_mass: 0.028_013_4, sigma: 3.667, epsilon: 99.8 }),
            conductivity: Some(PropertyLaw::Eucken { molar_mass: 0.028_013_4 }),
            specific_heat: Some(PropertyLaw::Nasa { gas: "n2".into() }),
            ..Default::default()
        };
        let s = State::at(&n2, 300.0);
        for (v, r) in [(s.viscosity, 178.2e-7), (s.conductivity, 25.9e-3), (s.specific_heat, 1041.0)] {
            assert!((v - r).abs() < 0.03 * r, "{v} against {r}");
        }
        assert!((enthalpy(&n2, 400.0) - crate::combustion::thermo::thermo("n2").unwrap().h_sensible(400.0)).abs() < 1e-9);
    }

    /// Water by its reference correlations: 998.2 kg/m³, 1.0016 mPa·s, 0.598 W/(m·K) at 20 °C.
    #[test]
    fn water_by_its_reference_correlations() {
        let mut w = material("Water").unwrap();
        let r = PropertyLaw::Reference { fluid: Fluid::Water };
        w.laws = PropertyLaws { density: Some(r.clone()), viscosity: Some(r.clone()), conductivity: Some(r.clone()), specific_heat: Some(r) };
        let s = State::at(&w, 293.15);
        assert!((s.density - 998.2).abs() < 0.1, "{}", s.density);
        assert!((s.viscosity - 1.0016e-3).abs() < 2e-6, "{}", s.viscosity);
        assert!((s.conductivity - 0.598).abs() < 0.003, "{}", s.conductivity);
        assert!((w.viscosity_at_temperature(353.15) - 0.3544e-3).abs() < 2e-6);
        assert!((w.density_at_temperature(353.15) - 971.8).abs() < 0.2);
    }

    /// The spread of a property over a temperature range: air's viscosity rises by about a
    /// quarter from 300 to 400 K; water's falls by more than half from 293 to 353 K.
    #[test]
    fn spread_over_a_temperature_range() {
        let air = material("Air").unwrap();
        let s = spread(&air, Property::Viscosity, 300.0, 400.0);
        assert!(s > 0.2 && s < 0.3, "{s}");
        let water = material("Water").unwrap();
        assert!(spread(&water, Property::Viscosity, 293.15, 353.15) > 0.5);
        assert_eq!(spread(&material("Sea water").unwrap(), Property::Viscosity, 293.15, 353.15), 0.0);
    }
}
