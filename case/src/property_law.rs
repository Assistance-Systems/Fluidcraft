// SPDX-License-Identifier: AGPL-3.0-or-later
//! How a material property follows the temperature (STAR-CCM+ "Property Method": Constant,
//! Polynomial in T, Table(T), Sutherland's Law, Power Law, Kinetic Theory; Fluent: constant,
//! polynomial, piecewise-linear, sutherland, power-law, kinetic-theory, nasa-9-piecewise-
//! polynomial). A [`PropertyLaw`] is optional on each property of a [`crate::setup::Material`]:
//! without one the property is the material's constant value (the viscosity of a material with
//! Sutherland's law follows that law, as before).
//!
//! The laws from the temperature alone ([`PropertyLaw::at`]), and those that need more:
//!
//! ```text
//! power law       v = v₀ (T/T₀)^n                                (White 2006, eq. 1-35)
//! kinetic theory  μ = 2.6693·10⁻⁶ √(M T) / (σ² Ω_μ(T*))          (BSL eq. 1.4-14; [`crate::properties::kinetic`])
//! Eucken          λ = μ (1.32 c_v + 1.77 R/M), c_v = c_p − R/M    (Poling et al. 2001, eq. 10-3.3)
//! Prandtl         λ = μ c_p / Pr
//! NASA            c_p of a gas from its 7-coefficient polynomials  ([`crate::combustion::thermo`])
//! reference       the property's correlation for air, water or water vapour ([`crate::properties::Fluid`])
//! ```
//!
//! Eucken's and the Prandtl law follow the material's viscosity and specific heat at the same
//! temperature, and a reference correlation gives the property it stands for: they are worked
//! out through the material ([`crate::properties::State::at`], `Material::*_at_temperature`).
//! Every law of the specific heat has its integral, the sensible enthalpy
//! ([`PropertyLaw::enthalpy`]), so that the energy equation stays consistent with it.

use crate::properties::{kinetic, Fluid};
use crate::units::In;
use serde::{Deserialize, Serialize};

/// Most coefficients of a polynomial and most points of a table the finite-volume solvers carry
/// in their fixed-size laws ([`crate::gas::Viscosity`]).
pub const MAX_COEFFICIENTS: usize = 8;
pub const MAX_POINTS: usize = 16;

/// A property of a material that can follow the temperature.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Property {
    Density,
    Viscosity,
    Conductivity,
    SpecificHeat,
}

impl Property {
    pub const ALL: [Property; 4] = [Property::Density, Property::Viscosity, Property::Conductivity, Property::SpecificHeat];

    /// The key in case files (`laws.<id>`).
    pub fn id(self) -> &'static str {
        match self {
            Property::Density => "density",
            Property::Viscosity => "viscosity",
            Property::Conductivity => "conductivity",
            Property::SpecificHeat => "specific_heat",
        }
    }

    /// The name in messages ([`PropertyLaw::problem`]'s `what`).
    pub fn what(self) -> &'static str {
        match self {
            Property::SpecificHeat => "specific heat",
            p => p.id(),
        }
    }

    /// The SI unit of its values.
    pub fn unit(self) -> &'static str {
        match self {
            Property::Density => "kg/m³",
            Property::Viscosity => "Pa·s",
            Property::Conductivity => "W/(m·K)",
            Property::SpecificHeat => "J/(kg·K)",
        }
    }

    /// The property `what` names ("specific heat" or "specific_heat").
    pub fn parse(what: &str) -> Option<Property> {
        let w = what.trim().replace(' ', "_");
        Property::ALL.into_iter().find(|p| p.id() == w)
    }
}

/// A property as a function of the temperature T (kelvin).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "method")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PropertyLaw {
    /// The material's constant value at every temperature.
    Constant,
    /// Sutherland's law through the material's value (viscosity only): μ = μ₀ (T/T₀)^{3/2} (T₀ + S)/(T + S).
    Sutherland { temperature: f64, constant: f64 },
    /// Σ coefficients[i] Tⁱ (ascending powers of T in kelvin, in the property's SI unit), used for T between `t_min` and
    /// `t_max`; outside the range the value at the nearest end holds.
    Polynomial { coefficients: Vec<f64>, t_min: f64, t_max: f64 },
    /// Points (T in kelvin, value in the property's SI unit) with linear interpolation between
    /// them; the first and last values hold outside the table.
    Table { points: Vec<(f64, f64)> },
    /// Power law through the material's value at `temperature` (K): v = v₀ (T/T₀)^n (White,
    /// *Viscous Fluid Flow*, 3rd ed., eq. 1-35 and Tables 1-2, 1-3: air's viscosity n = 0.666,
    /// its conductivity n = 0.81).
    PowerLaw { temperature: f64, exponent: f64 },
    /// The viscosity of a dilute gas by Chapman–Enskog kinetic theory from its molar mass
    /// (kg/mol) and Lennard-Jones parameters σ (Å) and ε/k (K) (Bird, Stewart & Lightfoot
    /// 2002, eq. 1.4-14 and Table E.1; viscosity only).
    KineticTheory { molar_mass: f64, sigma: f64, epsilon: f64 },
    /// The conductivity of a dilute gas from its viscosity and specific heat at the same
    /// temperature by the modified Eucken relation λ = μ (1.32 c_v + 1.77 R/M), c_v = c_p − R/M
    /// (Poling, Prausnitz & O'Connell 2001, eq. 10-3.3; molar mass in kg/mol; conductivity only).
    Eucken { molar_mass: f64 },
    /// The conductivity from the viscosity and the specific heat at the same temperature at a
    /// constant Prandtl number: λ = μ c_p / Pr (conductivity only).
    Prandtl { prandtl: f64 },
    /// The specific heat of a gas from its NASA 7-coefficient polynomials in the program's
    /// thermodynamic data (`gas`: "n2", "o2", "h2o", "co2", "co", "ch4", "c3h8", "h2"; McBride,
    /// Gordon & Reno 1993), the enthalpy their integral (specific heat only).
    Nasa { gas: String },
    /// The reference correlation of `fluid` for the property it stands for: air (viscosity and
    /// conductivity of Lemmon & Jacobsen 2004, ideal-gas specific heat of N₂, O₂ and Ar), water
    /// (density of Kell 1975, viscosity IAPWS 2008, conductivity IAPWS 2011, specific heat of
    /// Incropera & DeWitt), water vapour (IAPWS 2008 and 2011 at 1 atm, NASA specific heat).
    Reference { fluid: Fluid },
}

impl PropertyLaw {
    /// The method's name as the UI shows it.
    pub fn label(&self) -> &'static str {
        match self {
            PropertyLaw::Constant => "Constant",
            PropertyLaw::Sutherland { .. } => "Sutherland's law",
            PropertyLaw::Polynomial { .. } => "Polynomial in T",
            PropertyLaw::Table { .. } => "Table in T",
            PropertyLaw::PowerLaw { .. } => "Power law in T",
            PropertyLaw::KineticTheory { .. } => "Kinetic theory",
            PropertyLaw::Eucken { .. } => "Kinetic theory (Eucken)",
            PropertyLaw::Prandtl { .. } => "Constant Prandtl number",
            PropertyLaw::Nasa { .. } => "NASA polynomials",
            PropertyLaw::Reference { .. } => "Reference correlation",
        }
    }

    /// Where the law comes from, for property `p` (a tooltip's citation).
    pub fn source(&self, p: Property) -> String {
        match self {
            PropertyLaw::Constant => "the material's constant value".into(),
            PropertyLaw::Sutherland { .. } => "Sutherland (1893), Phil. Mag. 36, 507–531; White, Viscous Fluid Flow, 3rd ed. (2006), eq. 1-36".into(),
            PropertyLaw::Polynomial { .. } | PropertyLaw::Table { .. } => "your own data".into(),
            PropertyLaw::PowerLaw { .. } => "White, Viscous Fluid Flow, 3rd ed. (2006), eq. 1-35, Tables 1-2 and 1-3".into(),
            PropertyLaw::KineticTheory { .. } => {
                "Chapman–Enskog theory: Bird, Stewart & Lightfoot, Transport Phenomena, 2nd ed. (2002), eq. 1.4-14 and Table E.1; collision integral of Neufeld, Janzen & Aziz (1972), J. Chem. Phys. 57, 1100".into()
            }
            PropertyLaw::Eucken { .. } => "modified Eucken relation: Poling, Prausnitz & O'Connell, The Properties of Gases and Liquids, 5th ed. (2001), eq. 10-3.3".into(),
            PropertyLaw::Prandtl { .. } => "λ = μ c_p / Pr, the definition of the Prandtl number".into(),
            PropertyLaw::Nasa { .. } => "NASA 7-coefficient polynomials: McBride, Gordon & Reno (1993), NASA TM-4513; GRI-Mech 3.0 thermodynamic data".into(),
            PropertyLaw::Reference { fluid } => fluid.source(p).into(),
        }
    }

    /// The temperatures (K) the law is meant for, for property `p` (None: any).
    pub fn range(&self, p: Property) -> Option<(f64, f64)> {
        match self {
            PropertyLaw::Polynomial { t_min, t_max, .. } => Some((*t_min, *t_max)),
            PropertyLaw::Table { points } if !points.is_empty() => Some((points[0].0, points[points.len() - 1].0)),
            PropertyLaw::KineticTheory { epsilon, .. } => Some(kinetic::range(kinetic::LennardJones { sigma: 1.0, epsilon: *epsilon })),
            PropertyLaw::Nasa { gas } => crate::combustion::thermo::thermo(gas).map(|t| (t.range[0], t.range[2])),
            PropertyLaw::Reference { fluid } => Some(fluid.range(p)),
            _ => None,
        }
    }

    /// A polynomial through the constant `value` (a starting point for editing).
    pub fn polynomial_from(value: f64) -> PropertyLaw {
        PropertyLaw::Polynomial { coefficients: vec![value], t_min: 250.0, t_max: 400.0 }
    }

    /// A table of the constant `value` at two temperatures.
    pub fn table_from(value: f64) -> PropertyLaw {
        PropertyLaw::Table { points: vec![(273.15, value), (373.15, value)] }
    }

    /// The property at `t` K; `constant` is the material's value, which `Constant`,
    /// Sutherland's law and the power law start from. Eucken's and the Prandtl law (which
    /// follow the viscosity and the specific heat) and a reference correlation (which gives the
    /// property it stands for) give `constant` here: [`PropertyLaw::value`] and
    /// [`crate::properties::State::at`] work them out.
    pub fn at(&self, t: f64, constant: f64) -> f64 {
        match self {
            PropertyLaw::Constant | PropertyLaw::Eucken { .. } | PropertyLaw::Prandtl { .. } | PropertyLaw::Reference { .. } => constant,
            PropertyLaw::Sutherland { temperature, constant: s } => constant * (t / temperature).powf(1.5) * (temperature + s) / (t + s),
            PropertyLaw::Polynomial { coefficients, t_min, t_max } => {
                let t = t.clamp(*t_min, *t_max);
                coefficients.iter().rev().fold(0.0, |acc, c| acc * t + c)
            }
            PropertyLaw::Table { points } => interpolate(points, t),
            PropertyLaw::PowerLaw { temperature, exponent } => constant * (t.max(1.0) / temperature).powf(*exponent),
            PropertyLaw::KineticTheory { molar_mass, sigma, epsilon } => kinetic::viscosity(kinetic::LennardJones { sigma: *sigma, epsilon: *epsilon }, *molar_mass, t),
            PropertyLaw::Nasa { gas } => crate::combustion::thermo::thermo(gas).map_or(constant, |th| th.cp(t)),
        }
    }

    /// Property `p` at `t` K by this law: [`PropertyLaw::at`], with a reference correlation's
    /// value of `p`. (Eucken's and the Prandtl law still give `constant`: they need the
    /// material's viscosity and specific heat, [`crate::properties::State::at`].)
    pub fn value(&self, p: Property, t: f64, constant: f64) -> f64 {
        match self {
            PropertyLaw::Reference { fluid } if fluid.has(p) => fluid.value(p, t),
            _ => self.at(t, constant),
        }
    }

    /// The sensible enthalpy of the law as a specific heat, ∫_{T°}^{T} c_p dT (J/kg) with
    /// T° = 298.15 K, exact for each law (`constant`: the material's specific heat). None for
    /// the laws that cannot be a specific heat.
    pub fn enthalpy(&self, t: f64, constant: f64) -> Option<f64> {
        let t0 = crate::properties::T_REFERENCE;
        Some(match self {
            PropertyLaw::Constant => constant * (t - t0),
            PropertyLaw::PowerLaw { temperature, exponent } => {
                let n1 = exponent + 1.0;
                let f = |x: f64| if n1.abs() < 1e-12 { constant * temperature * (x / temperature).ln() } else { constant * temperature / n1 * (x.max(1.0) / temperature).powf(n1) };
                f(t) - f(t0)
            }
            PropertyLaw::Polynomial { coefficients, t_min, t_max } => {
                // held at the ends beyond the range
                let poly = |x: f64| coefficients.iter().rev().fold(0.0, |acc, c| acc * x + c);
                let anti = |x: f64| coefficients.iter().enumerate().map(|(i, a)| a / (i as f64 + 1.0) * x.powi(i as i32 + 1)).sum::<f64>();
                let f = |x: f64| {
                    if x < *t_min {
                        poly(*t_min) * (x - t_min)
                    } else if x > *t_max {
                        anti(*t_max) - anti(*t_min) + poly(*t_max) * (x - t_max)
                    } else {
                        anti(x) - anti(*t_min)
                    }
                };
                f(t) - f(t0)
            }
            PropertyLaw::Table { points } => table_integral(points, t0, t),
            PropertyLaw::Nasa { gas } => crate::combustion::thermo::thermo(gas)?.h_sensible(t),
            PropertyLaw::Reference { fluid } => fluid.enthalpy(t),
            PropertyLaw::Sutherland { .. } | PropertyLaw::KineticTheory { .. } | PropertyLaw::Eucken { .. } | PropertyLaw::Prandtl { .. } => return None,
        })
    }

    /// What is wrong with the law, if anything. `what` names the property ("viscosity").
    pub fn problem(&self, what: &str) -> Option<String> {
        match self {
            PropertyLaw::Constant => None,
            PropertyLaw::Sutherland { temperature, constant } => {
                if what != "viscosity" && what != "conductivity" {
                    return Some(format!("Sutherland's law is for the viscosity and the conductivity of a gas: give the {what} a constant, a polynomial or a table"));
                }
                if !(temperature.is_finite() && *temperature > 0.0) || !(constant.is_finite() && *constant > 0.0) {
                    return Some("the temperature and the constant of Sutherland's law must be above 0 K".into());
                }
                None
            }
            PropertyLaw::Polynomial { coefficients, t_min, t_max } => {
                if coefficients.is_empty() {
                    return Some(format!("the polynomial of the {what} has no coefficients: give at least the constant term"));
                }
                if coefficients.len() > MAX_COEFFICIENTS {
                    return Some(format!("the polynomial of the {what} has {} coefficients, at most {MAX_COEFFICIENTS} (degree {})", coefficients.len(), MAX_COEFFICIENTS - 1));
                }
                if coefficients.iter().any(|c| !c.is_finite()) {
                    return Some(format!("a coefficient of the {what} polynomial is not a number"));
                }
                if !(t_min.is_finite() && t_max.is_finite() && *t_min > 0.0 && t_min < t_max) {
                    return Some(format!(
                        "the temperature range of the {what} polynomial must be above 0 K with the lowest temperature below the highest (got {} to {})",
                        In(*t_min, "K"),
                        In(*t_max, "K")
                    ));
                }
                // the value must stay positive over the range (sampled)
                let worst = (0..=20).map(|i| self.at(t_min + (t_max - t_min) * f64::from(i) / 20.0, 0.0)).fold(f64::INFINITY, f64::min);
                if worst <= 0.0 {
                    return Some(format!(
                        "the {what} polynomial is zero or negative within {} to {}: check the coefficients (ascending powers of T in kelvin)",
                        In(*t_min, "K"),
                        In(*t_max, "K")
                    ));
                }
                None
            }
            PropertyLaw::Table { points } => {
                if points.is_empty() {
                    return Some(format!("the table of the {what} is empty: add at least one (temperature, value) point"));
                }
                if points.len() > MAX_POINTS {
                    return Some(format!("the table of the {what} has {} points, at most {MAX_POINTS}", points.len()));
                }
                if points.iter().any(|(t, v)| !t.is_finite() || !v.is_finite()) {
                    return Some(format!("a point of the {what} table is not a number"));
                }
                if points.iter().any(|(t, v)| *t <= 0.0 || *v <= 0.0) {
                    return Some(format!("the temperatures (K) and values of the {what} table must be above zero"));
                }
                if points.windows(2).any(|w| w[1].0 <= w[0].0) {
                    return Some(format!("the temperatures of the {what} table must rise from point to point (no repeats)"));
                }
                None
            }
            PropertyLaw::PowerLaw { temperature, exponent } => {
                if !(temperature.is_finite() && *temperature > 0.0) || !(exponent.is_finite() && exponent.abs() <= 10.0) {
                    return Some(format!("the power law of the {what} needs a temperature above 0 K and an exponent between −10 and 10 (air's viscosity: 0.666 at 273.15 K)"));
                }
                None
            }
            PropertyLaw::KineticTheory { molar_mass, sigma, epsilon } => {
                if what != "viscosity" {
                    return Some(format!("kinetic theory gives the viscosity; for the {what} pick Eucken's relation (conductivity) or NASA polynomials (specific heat)"));
                }
                if !(molar_mass.is_finite() && *molar_mass > 1e-4 && *molar_mass < 1.0) {
                    return Some(format!("the molar mass of kinetic theory is in kg/mol, between 0.0001 and 1 (nitrogen 0.028; got {molar_mass})"));
                }
                if !(sigma.is_finite() && *sigma > 0.5 && *sigma < 20.0) || !(epsilon.is_finite() && *epsilon > 0.0) {
                    return Some("the Lennard-Jones σ is in ångström (0.5 to 20; nitrogen 3.667) and ε/k in kelvin, above 0 (nitrogen 99.8)".into());
                }
                None
            }
            PropertyLaw::Eucken { molar_mass } => {
                if what != "conductivity" {
                    return Some(format!("Eucken's relation gives the conductivity, not the {what}"));
                }
                if !(molar_mass.is_finite() && *molar_mass > 1e-4 && *molar_mass < 1.0) {
                    return Some(format!("the molar mass of Eucken's relation is in kg/mol, between 0.0001 and 1 (nitrogen 0.028; got {molar_mass})"));
                }
                None
            }
            PropertyLaw::Prandtl { prandtl } => {
                if what != "conductivity" {
                    return Some(format!("a constant Prandtl number gives the conductivity, not the {what}"));
                }
                if !(prandtl.is_finite() && *prandtl > 0.0) {
                    return Some("the Prandtl number must be above zero (air 0.71, water 7)".into());
                }
                None
            }
            PropertyLaw::Nasa { gas } => {
                if what != "specific heat" {
                    return Some(format!("NASA polynomials give the specific heat, not the {what}"));
                }
                if crate::combustion::thermo::thermo(gas).is_none() {
                    let known: Vec<String> = crate::combustion::thermo::THERMO.iter().map(|t| t.formula()).collect();
                    return Some(format!("there are NASA polynomials for {}; not for \"{gas}\"", known.join(", ")));
                }
                None
            }
            PropertyLaw::Reference { fluid } => match Property::parse(what) {
                Some(p) if fluid.has(p) => None,
                _ => Some(format!("{} has no reference correlation of the {what}: {}", fluid.label(), fluid.offers())),
            },
        }
    }
}

/// ∫_{a}^{b} v dT of a table held beyond its ends (exact for the piecewise-linear v).
pub fn table_integral(points: &[(f64, f64)], a: f64, b: f64) -> f64 {
    if b < a {
        return -table_integral(points, b, a);
    }
    if points.len() < 2 {
        return points.first().map_or(0.0, |p| p.1) * (b - a);
    }
    // break points: the table's temperatures within (a, b)
    let mut xs = vec![a];
    xs.extend(points.iter().map(|p| p.0).filter(|&x| x > a && x < b));
    xs.push(b);
    xs.windows(2).map(|w| 0.5 * (interpolate(points, w[0]) + interpolate(points, w[1])) * (w[1] - w[0])).sum()
}

/// Linear interpolation in `points` (T ascending), clamped to the first and last value.
pub fn interpolate(points: &[(f64, f64)], t: f64) -> f64 {
    let (Some(first), Some(last)) = (points.first(), points.last()) else { return 0.0 };
    if t <= first.0 {
        return first.1;
    }
    if t >= last.0 {
        return last.1;
    }
    let i = points.partition_point(|p| p.0 <= t);
    let (a, b) = (points[i - 1], points[i]);
    a.1 + (b.1 - a.1) * (t - a.0) / (b.0 - a.0)
}

/// The laws of a material's properties (each None: constant, or Sutherland's law through
/// `Material::sutherland` for the viscosity).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PropertyLaws {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density: Option<PropertyLaw>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viscosity: Option<PropertyLaw>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<PropertyLaw>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat: Option<PropertyLaw>,
}

impl PropertyLaws {
    pub fn is_empty(&self) -> bool {
        *self == PropertyLaws::default()
    }

    /// The law of property `p`, if any.
    pub fn law(&self, p: Property) -> Option<&PropertyLaw> {
        match p {
            Property::Density => self.density.as_ref(),
            Property::Viscosity => self.viscosity.as_ref(),
            Property::Conductivity => self.conductivity.as_ref(),
            Property::SpecificHeat => self.specific_heat.as_ref(),
        }
    }

    /// The law of property `p`, to change.
    pub fn law_mut(&mut self, p: Property) -> &mut Option<PropertyLaw> {
        match p {
            Property::Density => &mut self.density,
            Property::Viscosity => &mut self.viscosity,
            Property::Conductivity => &mut self.conductivity,
            Property::SpecificHeat => &mut self.specific_heat,
        }
    }

    /// Whether a property follows the temperature by a law other than `Constant`.
    pub fn any(&self) -> bool {
        Property::ALL.iter().any(|p| self.law(*p).is_some_and(|l| *l != PropertyLaw::Constant))
    }

    /// The first problem among the laws.
    pub fn problem(&self) -> Option<String> {
        [("density", &self.density), ("viscosity", &self.viscosity), ("conductivity", &self.conductivity), ("specific heat", &self.specific_heat)]
            .into_iter()
            .find_map(|(what, l)| l.as_ref().and_then(|l| l.problem(what)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomial_in_ascending_powers_clamped_to_its_range() {
        let l = PropertyLaw::Polynomial { coefficients: vec![1.0, 0.01, 1e-5], t_min: 300.0, t_max: 400.0 };
        assert!((l.at(350.0, 9.9) - (1.0 + 3.5 + 1.225)).abs() < 1e-12);
        assert_eq!(l.at(100.0, 0.0), l.at(300.0, 0.0));
        assert_eq!(l.at(900.0, 0.0), l.at(400.0, 0.0));
        assert!(l.problem("density").is_none());
    }

    #[test]
    fn table_interpolates_and_clamps() {
        let l = PropertyLaw::Table { points: vec![(280.0, 1.0), (300.0, 3.0), (340.0, 3.0)] };
        assert_eq!(l.at(290.0, 0.0), 2.0);
        assert_eq!(l.at(200.0, 0.0), 1.0);
        assert_eq!(l.at(1000.0, 0.0), 3.0);
        assert_eq!(l.at(320.0, 0.0), 3.0);
    }

    #[test]
    fn bad_laws_are_refused_with_a_reason() {
        assert!(PropertyLaw::Table { points: vec![] }.problem("viscosity").unwrap().contains("empty"));
        assert!(PropertyLaw::Polynomial { coefficients: vec![], t_min: 280.0, t_max: 300.0 }.problem("density").unwrap().contains("no coefficients"));
        assert!(PropertyLaw::Polynomial { coefficients: vec![1.0], t_min: 300.0, t_max: 280.0 }.problem("density").unwrap().contains("range"));
        assert!(PropertyLaw::Table { points: vec![(300.0, 1.0), (300.0, 2.0)] }.problem("density").unwrap().contains("rise"));
        assert!(PropertyLaw::Polynomial { coefficients: vec![-1.0], t_min: 280.0, t_max: 300.0 }.problem("density").is_some());
        assert!(PropertyLaw::Sutherland { temperature: 288.0, constant: 110.0 }.problem("density").is_some());
        assert!(PropertyLaw::Sutherland { temperature: 288.0, constant: 110.0 }.problem("viscosity").is_none());
    }

    #[test]
    fn sutherland_matches_the_gas_law() {
        let l = PropertyLaw::Sutherland { temperature: 288.15, constant: 110.4 };
        let g = crate::gas::Viscosity::Sutherland { mu_ref: 1.789e-5, t_ref: 288.15, s: 110.4 };
        assert!((l.at(500.0, 1.789e-5) - g.at(500.0)).abs() < 1e-18);
    }

    /// The power law is v₀ at T₀ and (T/T₀)^n beyond; kinetic theory gives nitrogen's 178.2
    /// μPa·s at 300 K within 2 % (Incropera & DeWitt, Table A.4); NASA polynomials give CO₂'s
    /// 851 J/(kg·K) at 300 K within 1 % (Table A.4); a reference correlation gives the property
    /// it stands for.
    #[test]
    fn the_laws_beyond_polynomials_and_tables() {
        let p = PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.7 };
        assert_eq!(p.at(300.0, 2.0), 2.0);
        assert!((p.at(600.0, 2.0) - 2.0 * 2f64.powf(0.7)).abs() < 1e-12);
        let k = PropertyLaw::KineticTheory { molar_mass: 0.028_013_4, sigma: 3.667, epsilon: 99.8 };
        assert!((k.at(300.0, 0.0) - 1.782e-5).abs() < 0.02 * 1.782e-5, "{}", k.at(300.0, 0.0));
        let n = PropertyLaw::Nasa { gas: "co2".into() };
        assert!((n.at(300.0, 0.0) - 851.0).abs() < 8.5, "{}", n.at(300.0, 0.0));
        let r = PropertyLaw::Reference { fluid: Fluid::Water };
        assert!((r.value(Property::Viscosity, 293.15, 0.0) - 1.0016e-3).abs() < 2e-6);
        assert!((r.value(Property::Density, 277.13, 0.0) - 999.97).abs() < 0.01);
        // the laws that need the material give the constant on their own
        assert_eq!(PropertyLaw::Prandtl { prandtl: 0.7 }.at(500.0, 0.03), 0.03);
        // Sutherland's law of the conductivity (White, Table 1-3: air S = 194 K)
        assert!(PropertyLaw::Sutherland { temperature: 273.15, constant: 194.0 }.problem("conductivity").is_none());
    }

    /// The enthalpy of every law of the specific heat is its integral from 298.15 K: zero there,
    /// and its derivative is the specific heat (also beyond a polynomial's range and a table's
    /// ends, where the end values hold).
    #[test]
    fn enthalpy_is_the_integral_of_the_specific_heat() {
        let laws = [
            PropertyLaw::Constant,
            PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.1 },
            PropertyLaw::Polynomial { coefficients: vec![1000.0, 0.1, 1e-4], t_min: 280.0, t_max: 700.0 },
            PropertyLaw::Table { points: vec![(280.0, 4200.0), (320.0, 4180.0), (400.0, 4260.0)] },
            PropertyLaw::Nasa { gas: "co2".into() },
            PropertyLaw::Reference { fluid: Fluid::Air },
            PropertyLaw::Reference { fluid: Fluid::Water },
            PropertyLaw::Reference { fluid: Fluid::WaterVapour },
        ];
        let cp0 = 1005.0;
        for law in &laws {
            assert!(law.enthalpy(crate::properties::T_REFERENCE, cp0).unwrap().abs() < 1e-9, "{law:?}");
            for t in [250.0, 290.0, 330.0, 360.0, 900.0] {
                let dh = (law.enthalpy(t + 0.01, cp0).unwrap() - law.enthalpy(t - 0.01, cp0).unwrap()) / 0.02;
                let cp = law.value(Property::SpecificHeat, t, cp0);
                assert!((dh - cp).abs() < 1e-4 * cp, "{law:?} at {t} K: dh/dT {dh}, c_p {cp}");
            }
        }
        assert!(PropertyLaw::Prandtl { prandtl: 0.7 }.enthalpy(400.0, cp0).is_none());
        // a piecewise-linear table integrates exactly
        let tab = [(300.0, 1.0), (400.0, 3.0)];
        assert!((table_integral(&tab, 300.0, 400.0) - 200.0).abs() < 1e-12);
        assert!((table_integral(&tab, 200.0, 300.0) - 100.0).abs() < 1e-12);
    }

    /// Laws that cannot give a property, and bad numbers, are refused with a reason.
    #[test]
    fn the_new_laws_are_refused_where_they_do_not_apply() {
        assert!(PropertyLaw::Nasa { gas: "n2".into() }.problem("viscosity").is_some());
        assert!(PropertyLaw::Nasa { gas: "unobtainium".into() }.problem("specific heat").unwrap().contains("NASA"));
        assert!(PropertyLaw::Prandtl { prandtl: 0.7 }.problem("viscosity").is_some());
        assert!(PropertyLaw::Prandtl { prandtl: 0.0 }.problem("conductivity").is_some());
        assert!(PropertyLaw::Eucken { molar_mass: 28.0 }.problem("conductivity").unwrap().contains("kg/mol"));
        assert!(PropertyLaw::KineticTheory { molar_mass: 0.028, sigma: 3.667, epsilon: 99.8 }.problem("conductivity").is_some());
        assert!(PropertyLaw::Reference { fluid: Fluid::Air }.problem("density").is_some());
        assert!(PropertyLaw::Reference { fluid: Fluid::Water }.problem("density").is_none());
        assert!(PropertyLaw::PowerLaw { temperature: 0.0, exponent: 0.7 }.problem("viscosity").is_some());
        // case files: the method's name and its numbers
        let j = serde_json::to_value(PropertyLaw::Reference { fluid: Fluid::WaterVapour }).unwrap();
        assert_eq!(j, serde_json::json!({"method": "reference", "fluid": "water_vapour"}));
        let k: PropertyLaw = serde_json::from_value(serde_json::json!({"method": "kinetic_theory", "molar_mass": 0.002016, "sigma": 2.915, "epsilon": 38.0})).unwrap();
        assert!(matches!(k, PropertyLaw::KineticTheory { .. }));
    }
}
