// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Method of a material's properties (STAR-CCM+ "Property Method", Fluent's property
//! methods): constant, Sutherland's law, power law in T, kinetic theory, Eucken's relation, a
//! constant Prandtl number, NASA polynomials, the reference correlations of air, water and
//! water vapour, polynomial in T or table in T, for the density, viscosity, thermal
//! conductivity and specific heat. Shown when a physics has heat (or the material has a law
//! already). Each change is a `material.set` of the whole material, as the panel's other rows.
//!
//! Keys: `law.<property>` (the method: constant, sutherland, power_law, kinetic_theory,
//! eucken, prandtl, nasa, reference.<fluid>, polynomial, table), and `law.<property>.<field>`
//! for the method's numbers: `temperature` and `constant` (Sutherland's law), `temperature`
//! and `exponent` (power law), `molar_mass`, `sigma` and `epsilon` (kinetic theory; Eucken's
//! `molar_mass`), `prandtl`, `gas` (NASA polynomials), `coefficients`, `t_min` and `t_max`
//! (polynomial), `points` (table, as "T:value; T:value", kelvin and the property's SI unit).

use super::{text, Panel};
use crate::setuptree::phase_materials;
use eframe::egui;
use fluidcraft_case::combustion::thermo::{self, THERMO};
use fluidcraft_case::properties::{kinetic, Fluid, Property};
use fluidcraft_case::setup::{Material, PropertyLaw, Sutherland};
use fluidcraft_case::species::{library_gas, LibraryGas};
use fluidcraft_case::units::{range, Dim};
use serde_json::{json, Value};

/// (key, JSON key of `laws`, label, unit, dim)
pub(super) const PROPERTIES: [(&str, &str, &str, &str, Dim); 4] = [
    ("density", "density", "Density method", "kg/m³", Dim::DENSITY),
    ("viscosity", "viscosity", "Viscosity method", "Pa·s", Dim::DYNAMIC_VISCOSITY),
    ("conductivity", "conductivity", "Conductivity method", "W/(m·K)", Dim::CONDUCTIVITY),
    ("specific_heat", "specific_heat", "Specific heat method", "J/(kg·K)", Dim::SPECIFIC_HEAT),
];

/// The methods each property offers, before the reference correlations of the fluids that have
/// one of it.
fn methods(p: Property) -> &'static [&'static str] {
    match p {
        Property::Density => &["constant", "polynomial", "table"],
        Property::Viscosity => &["constant", "sutherland", "power_law", "kinetic_theory", "polynomial", "table"],
        Property::Conductivity => &["constant", "sutherland", "power_law", "eucken", "prandtl", "polynomial", "table"],
        Property::SpecificHeat => &["constant", "nasa", "polynomial", "table"],
    }
}

/// The constant value of property `p` of `m`.
fn constant(m: &Material, p: Property) -> f64 {
    match p {
        Property::Density => m.density,
        Property::Viscosity => m.viscosity,
        Property::Conductivity => m.thermal.map_or(m.viscosity, |t| t.conductivity),
        Property::SpecificHeat => m.thermal.map_or(1000.0, |t| t.specific_heat),
    }
}

/// The library gas material `m` stands for ("Nitrogen", "CO2", "Air 20 °C"), for the starting
/// values of kinetic theory, Eucken's relation and NASA polynomials.
fn gas_of(m: &Material) -> Option<&'static LibraryGas> {
    library_gas(&m.name).or_else(|| m.name.split_whitespace().next().and_then(library_gas))
}

/// The method's id of a law (`law.<property>`'s value).
fn method_id(l: &PropertyLaw) -> String {
    match l {
        PropertyLaw::Reference { fluid } => format!("reference.{}", fluid.id()),
        other => serde_json::to_value(other).ok().and_then(|j| j["method"].as_str().map(String::from)).unwrap_or_else(|| "constant".into()),
    }
}

/// The law method `id` of property `p` starts from on material `m` (None: no such method):
/// through the material's own value where the law has one, with the numbers of the gas the
/// material stands for (else air's) where it needs a gas's.
fn start(m: &Material, p: Property, id: &str) -> Option<PropertyLaw> {
    let gas = gas_of(m);
    let air_molar_mass = library_gas("air").map_or(0.028_964_7, |g| g.properties.molar_mass);
    // the temperature the material's values hold at: its Sutherland's law's, else 20 °C
    let at = m.sutherland.map_or(293.15, |s| s.temperature);
    Some(match id {
        "constant" => PropertyLaw::Constant,
        "sutherland" => {
            let s = m.sutherland.unwrap_or(Sutherland::AIR);
            // air's conductivity: S = 194 K (White 2006, Table 1-3)
            PropertyLaw::Sutherland { temperature: s.temperature, constant: if p == Property::Viscosity { s.constant } else { 194.0 } }
        }
        // air: n = 0.666 for the viscosity, 0.81 for the conductivity (White 2006, Tables 1-2, 1-3)
        "power_law" => PropertyLaw::PowerLaw { temperature: at, exponent: if p == Property::Conductivity { 0.81 } else { 0.666 } },
        "kinetic_theory" => {
            let (gid, molar_mass) = gas.filter(|g| kinetic::lennard_jones(g.id).is_some()).map_or(("air", air_molar_mass), |g| (g.id, g.properties.molar_mass));
            let lj = kinetic::lennard_jones(gid)?;
            PropertyLaw::KineticTheory { molar_mass, sigma: lj.sigma, epsilon: lj.epsilon }
        }
        "eucken" => PropertyLaw::Eucken {
            molar_mass: match &m.laws.viscosity {
                Some(PropertyLaw::KineticTheory { molar_mass, .. }) => *molar_mass,
                _ => gas.map_or(air_molar_mass, |g| g.properties.molar_mass),
            },
        },
        "prandtl" => PropertyLaw::Prandtl { prandtl: m.prandtl().filter(|p| p.is_finite() && *p > 0.0).unwrap_or(0.71) },
        "nasa" => PropertyLaw::Nasa { gas: gas.and_then(|g| thermo::thermo(g.id)).map_or("n2", |t| t.id).to_string() },
        "polynomial" => PropertyLaw::polynomial_from(constant(m, p)),
        "table" => PropertyLaw::table_from(constant(m, p)),
        r => {
            let f = r.strip_prefix("reference.")?;
            PropertyLaw::Reference { fluid: Fluid::ALL.into_iter().find(|x| x.id() == f)? }
        }
    })
}

/// The label of method `id` of property `p` in the drop-down.
fn method_label(m: &Material, p: Property, id: &str) -> String {
    match start(m, p, id) {
        Some(PropertyLaw::Reference { fluid }) => format!("Reference: {}", fluid.label().to_lowercase()),
        Some(l) => l.label().to_string(),
        None => id.to_string(),
    }
}

/// Parse "T:value; T:value" into points.
pub(super) fn parse_points(t: &str) -> Result<Vec<(f64, f64)>, String> {
    let mut v = vec![];
    for part in t.split([';', '\n']).map(str::trim).filter(|p| !p.is_empty()) {
        let (a, b) = part.split_once(':').ok_or_else(|| format!("\"{part}\": write temperature:value, e.g. 300:0.001"))?;
        let n = |s: &str| s.trim().parse::<f64>().map_err(|_| format!("\"{}\" is not a number", s.trim()));
        v.push((n(a)?, n(b)?));
    }
    Ok(v)
}

fn parse_coefficients(t: &str) -> Result<Vec<f64>, String> {
    t.split([',', ';', ' ']).map(str::trim).filter(|p| !p.is_empty()).map(|s| s.parse::<f64>().map_err(|_| format!("\"{s}\" is not a number"))).collect()
}

fn show_points(p: &[(f64, f64)]) -> String {
    p.iter().map(|(t, v)| format!("{t}:{v}")).collect::<Vec<_>>().join("; ")
}

/// Set `key` (`law.<property>[.<field>]`) of material `j` (its JSON) to `new`. None when it is
/// not a setting of the laws.
pub(super) fn set(m: &Material, j: &mut Value, key: &str, new: Value) -> Option<()> {
    let k = key.strip_prefix("law.")?;
    let (prop, rest) = match k.split_once('.') {
        Some((p, r)) => (p, Some(r)),
        None => (k, None),
    };
    let (_, jk, ..) = PROPERTIES.iter().find(|p| p.0 == prop)?;
    let p = Property::parse(prop)?;
    let law: Option<PropertyLaw> = match rest {
        None => match new.as_str()? {
            "constant" => {
                // a constant viscosity drops the material's own Sutherland's law too
                if p == Property::Viscosity {
                    j["sutherland"] = Value::Null;
                }
                None
            }
            id => Some(start(m, p, id)?),
        },
        // a number of the current law: the field of its JSON
        Some("method") => return None,
        Some(field) => {
            let mut l = serde_json::to_value(m.laws.law(p)?).ok()?;
            l.get(field)?;
            l[field] = match field {
                "coefficients" => json!(parse_coefficients(new.as_str()?).ok()?),
                "points" => json!(parse_points(new.as_str()?).ok()?),
                _ => new,
            };
            Some(serde_json::from_value(l).ok()?)
        }
    };
    if !j["laws"].is_object() {
        j["laws"] = json!({});
    }
    match law {
        Some(l) => j["laws"][jk] = serde_json::to_value(l).ok()?,
        None => {
            j["laws"].as_object_mut()?.remove(*jk);
        }
    }
    Some(())
}

impl Panel<'_> {
    /// The method rows of the material, for physics with heat.
    pub(super) fn property_methods(&mut self, ui: &mut egui::Ui, m: &Material) {
        // the density-based solver takes the material's own Sutherland's law when its
        // viscosity has no method
        let density_based = self.s.physics.iter().any(|c| !c.equation_of_state.is_constant_density() && phase_materials(&c.phases).contains(&m.name.as_str()));
        for (prop, _, label, unit, _) in PROPERTIES {
            let Some(p) = Property::parse(prop) else { continue };
            if matches!(p, Property::Conductivity | Property::SpecificHeat) && m.thermal.is_none() {
                continue;
            }
            let law = m.laws.law(p);
            let current = match law {
                Some(l) => method_id(l),
                None if p == Property::Viscosity && density_based && m.sutherland.is_some() => "sutherland".into(),
                None => "constant".into(),
            };
            let references = Fluid::ALL.into_iter().filter(|f| f.has(p)).map(|f| format!("reference.{}", f.id()));
            let options: Vec<(String, String, Option<String>)> =
                methods(p).iter().map(|id| id.to_string()).chain(references).map(|id| (id.clone(), method_label(m, p, &id), None)).collect();
            self.pick(ui, &format!("law.{prop}"), label, &current, &options);
            let key = |f: &str| format!("law.{prop}.{f}");
            match law {
                Some(PropertyLaw::Sutherland { temperature, constant }) => {
                    self.num(ui, &key("temperature"), "   Value holds at T₀", *temperature, "K", Dim::TEMPERATURE);
                    self.num(ui, &key("constant"), "   Sutherland's constant S", *constant, "K", Dim::TEMPERATURE);
                }
                Some(PropertyLaw::PowerLaw { temperature, exponent }) => {
                    self.num(ui, &key("temperature"), "   Value holds at T₀", *temperature, "K", Dim::TEMPERATURE);
                    self.num(ui, &key("exponent"), "   Exponent n", *exponent, "", Dim::NONE);
                }
                Some(PropertyLaw::KineticTheory { molar_mass, sigma, epsilon }) => {
                    self.num(ui, &key("molar_mass"), "   Molar mass", *molar_mass, "kg/mol", Dim::MOLAR_MASS);
                    self.num(ui, &key("sigma"), "   Collision diameter σ", *sigma, "Å", Dim::NONE);
                    self.num(ui, &key("epsilon"), "   Well depth ε/k", *epsilon, "K", Dim::TEMPERATURE);
                }
                Some(PropertyLaw::Eucken { molar_mass }) => self.num(ui, &key("molar_mass"), "   Molar mass", *molar_mass, "kg/mol", Dim::MOLAR_MASS),
                Some(PropertyLaw::Prandtl { prandtl }) => self.num(ui, &key("prandtl"), "   Prandtl number", *prandtl, "", Dim::NONE),
                Some(PropertyLaw::Nasa { gas }) => {
                    let gases: Vec<(String, String, Option<String>)> = THERMO.iter().map(|t| (t.id.to_string(), t.formula(), None)).collect();
                    self.pick(ui, &key("gas"), "   NASA gas", gas, &gases);
                }
                Some(PropertyLaw::Polynomial { coefficients, t_min, t_max }) => {
                    let shown = coefficients.iter().map(|c| format!("{c}")).collect::<Vec<_>>().join(", ");
                    self.text_row_checked(ui, &key("coefficients"), "Coefficients (ascending powers of T)", &shown, "a0, a1, a2 (T in K)", &|t| {
                        parse_coefficients(t).and_then(|c| if c.is_empty() { Err("give at least the constant term".into()) } else { Ok(()) })
                    });
                    self.num(ui, &key("t_min"), "Lowest temperature", *t_min, "K", Dim::TEMPERATURE);
                    self.num(ui, &key("t_max"), "Highest temperature", *t_max, "K", Dim::TEMPERATURE);
                    text(ui, "Unit of the result", unit);
                }
                Some(PropertyLaw::Table { points }) => {
                    self.text_row_checked(ui, &key("points"), "Table (T in K : value)", &show_points(points), "280:1.5e-3; 300:1.0e-3", &|t| {
                        parse_points(t).and_then(|p| if p.is_empty() { Err("the table is empty".into()) } else { Ok(()) })
                    });
                    text(ui, "Unit of the values", unit);
                }
                _ => {}
            }
            // where a published law comes from, and the temperatures it is meant for
            if let Some(l) = law.filter(|l| !matches!(l, PropertyLaw::Constant | PropertyLaw::Polynomial { .. } | PropertyLaw::Table { .. })) {
                let range = l.range(p).map(|(a, b)| format!(" (for {})", range(a, "to", b, "K", |x| format!("{x:.0}")))).unwrap_or_default();
                crate::app::field(ui, "   Source");
                ui.add(egui::Label::new(egui::RichText::new(format!("{}{range}", l.source(p))).small()).wrap());
                ui.end_row();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every method of every property starts from a law its property takes, and its id is the
    /// one the drop-down shows for it.
    #[test]
    fn every_method_starts_from_a_law_its_property_takes() {
        let s = fluidcraft_case::setup::Setup::default();
        for name in ["Air", "Water"] {
            let m = s.material(name).unwrap();
            for p in Property::ALL {
                let ids = methods(p).iter().map(|id| id.to_string()).chain(Fluid::ALL.into_iter().filter(|f| f.has(p)).map(|f| format!("reference.{}", f.id())));
                for id in ids {
                    let l = start(&m, p, &id).unwrap_or_else(|| panic!("{name}: no law for {id}"));
                    assert_eq!(l.problem(p.what()), None, "{name} {id} of the {}", p.what());
                    assert_eq!(method_id(&l), id);
                }
            }
        }
        // air's kinetic theory and NASA polynomials start from nitrogen's and air's numbers
        let n2 = Material { name: "Nitrogen".into(), ..s.material("Air").unwrap() };
        assert!(matches!(start(&n2, Property::Viscosity, "kinetic_theory"), Some(PropertyLaw::KineticTheory { sigma, .. }) if sigma == 3.667));
        assert!(matches!(start(&n2, Property::SpecificHeat, "nasa"), Some(PropertyLaw::Nasa { gas }) if gas == "n2"));
    }
}
