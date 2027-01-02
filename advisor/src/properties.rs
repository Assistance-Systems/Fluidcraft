// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules on temperature-dependent material properties and the gases' transport
//! (`bp.properties.*`, `bp.species.single_lewis_hydrogen`, `bp.reactions.constant_transport`):
//! a property kept constant over temperatures that change it by more than 10 to 20 %, a law
//! used beyond the temperatures it holds for, one Lewis or Schmidt number for every gas of a
//! mixture with hydrogen, and a resolved flame whose transport stays at its cold values. The
//! catalog entries are in `rules.rs`.
//!
//! How much a property changes over the case's temperatures comes from the material's own law
//! where it has one, and otherwise from the reference correlation of the fluid it is (air:
//! Lemmon & Jacobsen 2004; water: IAPWS 2008 and 2011) or its Sutherland's law
//! ([`fluidcraft_case::properties::spread`]).

use crate::{Facts, SolverKind};
use fluidcraft_case::properties::{self, Diffusion, Fluid, MixtureTransport, Property};
use fluidcraft_case::property_law::PropertyLaw;
use fluidcraft_case::setup::{Continuum, Material, Phases, Setup, Turbulence};
use fluidcraft_case::species::library_gas;
use fluidcraft_case::units::range;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

/// The material properties and the gases' transport of the physics the flow is in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PropertyFacts {
    /// Physics name.
    pub physics: String,
    /// The physics' material (None with two phases: the free surface takes constant
    /// properties, which the case checks say).
    pub material: Option<Material>,
    /// One fluid of constant density without a gas mixture or a second fluid mixed into it: the
    /// pressure-based solver takes the material's own laws of the temperature, and keeps the
    /// others constant.
    pub single_fluid: bool,
    /// Heat is on.
    pub energy: bool,
    /// The gas mixture's transport (None: constant properties and diffusivities).
    pub transport: Option<MixtureTransport>,
    /// The gases of the mixture, the carrier last, by their library id or own name.
    pub gases: Vec<String>,
    /// The mixture reacts in laminar flow: a flame the mesh resolves.
    pub laminar_flame: bool,
}

impl PropertyFacts {
    /// The facts of physics `p` of setup `s` (None without heat or a gas mixture).
    pub fn of(s: &Setup, p: &Continuum) -> Option<PropertyFacts> {
        if p.energy.is_none() && p.species.is_none() {
            return None;
        }
        let sp = p.species.as_ref();
        Some(PropertyFacts {
            physics: p.name.clone(),
            material: match &p.phases {
                Phases::Single { material } => s.material(material),
                Phases::FreeSurface { .. } => None,
            },
            single_fluid: p.equation_of_state.is_constant_density() && !p.free_surface() && p.eulerian.is_none() && sp.is_none(),
            energy: p.energy.is_some(),
            transport: sp.and_then(|s| s.transport),
            gases: sp.map(|s| s.components.iter().map(|g| g.gas.clone()).chain(std::iter::once(s.carrier.clone())).collect()).unwrap_or_default(),
            laminar_flame: sp.is_some_and(|s| s.reactions.is_some()) && p.turbulence == Turbulence::Laminar,
        })
    }
}

/// A relative change of a property over the case's temperatures above which keeping it
/// constant is worth a note, and above which a warning.
pub const NOTE: f64 = 0.10;
pub const WARN: f64 = 0.20;

/// Hydrogen's Lewis number in air, λ/(ρ c_p D) ≈ 0.3, and its Schmidt number ν/D ≈ 0.2 (D ≈
/// 7.8·10⁻⁵ m²/s at 298 K: Chapman–Enskog, Bird, Stewart & Lightfoot 2002, eq. 17.3-12).
pub const HYDROGEN_LEWIS: f64 = 0.3;
pub const HYDROGEN_SCHMIDT: f64 = 0.2;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.properties else { return };
    if f.solver == SolverKind::Lbm {
        return;
    }
    // the lowest and highest temperature the start and the boundaries give
    let range = f.heat.as_ref().filter(|h| h.physics == x.physics).and_then(|h| h.t_range);
    if let (Some(m), Some((lo, hi)), true, true) = (&x.material, range, x.single_fluid, x.energy) {
        constant_over_range(m, lo, hi, v);
        law_range(m, lo, hi, v);
    }
    hydrogen_lewis(x, v);
    flame_transport(x, v);
}

/// The material's JSON for `material.set` (without its provenance).
fn material_set(m: &Material) -> Value {
    let mut j = serde_json::to_value(m).unwrap_or(Value::Null);
    if let Some(o) = j.as_object_mut() {
        o.remove("provenance");
    }
    json!({ "material": j })
}

fn percent(d: f64) -> String {
    format!("{:.0} %", d * 100.0)
}

/// A viscosity, conductivity or specific heat kept constant while the case's temperatures
/// change it by more than [`NOTE`]: the fix gives those properties the fluid's reference
/// correlation (or the viscosity its Sutherland's law).
fn constant_over_range(m: &Material, lo: f64, hi: f64, v: &mut Vec<Issue>) {
    let fluid = Fluid::of_material(&m.name);
    let mut changed: Vec<(Property, f64)> = vec![];
    let mut fixed = m.clone();
    for p in [Property::Viscosity, Property::Conductivity, Property::SpecificHeat] {
        if m.laws.law(p).is_some_and(|l| *l != PropertyLaw::Constant) || (p != Property::Viscosity && m.thermal.is_none()) {
            continue;
        }
        let law = match (fluid.filter(|f| f.has(p)), m.sutherland) {
            (Some(f), _) => PropertyLaw::Reference { fluid: f },
            (None, Some(s)) if p == Property::Viscosity => PropertyLaw::Sutherland { temperature: s.temperature, constant: s.constant },
            _ => continue,
        };
        // what the property does over the range, by that law
        let mut probe = m.clone();
        probe.sutherland = None;
        *probe.laws.law_mut(p) = Some(law.clone());
        let d = properties::spread(&probe, p, lo, hi);
        if d > NOTE {
            changed.push((p, d));
            *fixed.laws.law_mut(p) = Some(law);
        }
    }
    if changed.is_empty() {
        return;
    }
    let what: Vec<String> = changed
        .iter()
        .enumerate()
        .map(|(i, (p, d))| if i == 0 { format!("{}'s {} changes by {}", m.name, p.what(), percent(*d)) } else { format!("its {} by {}", p.what(), percent(*d)) })
        .collect();
    let text = format!(
        "{} between {}, but the run keeps {}: the friction, the heat transfer and the temperatures come out off",
        join(&what),
        range(lo, "and", hi, "K", |x| format!("{x:.0}")),
        if changed.len() > 1 { "them constant" } else { "it constant" }
    );
    let worst = changed.iter().map(|c| c.1).fold(0.0, f64::max);
    let node = NodePath::new(&["materials", &m.name]);
    let i = if worst > WARN { Issue::warning(node, text) } else { Issue::info(node, text) };
    v.push(i.rule("bp.properties.constant_over_range").fix("Let the properties follow the temperature", "material.set", material_set(&fixed)));
}

/// "a, b and c".
pub(crate) fn join(v: &[String]) -> String {
    match v {
        [] => String::new(),
        [one] => one.clone(),
        [rest @ .., last] => format!("{} and {last}", rest.join(", ")),
    }
}

/// A law used beyond the temperatures it holds for (a polynomial's or table's own range, a
/// correlation's published one).
fn law_range(m: &Material, lo: f64, hi: f64, v: &mut Vec<Issue>) {
    let kelvin = |a: f64, b: f64| range(a, "to", b, "K", |x| format!("{x:.0}"));
    for p in Property::ALL {
        let Some(l) = m.laws.law(p) else { continue };
        let Some((a, b)) = l.range(p) else { continue };
        if lo >= a - 1.0 && hi <= b + 1.0 {
            continue;
        }
        let beyond = match l {
            PropertyLaw::Polynomial { .. } | PropertyLaw::Table { .. } => "beyond it the value at the nearest end holds",
            _ => "beyond it the law is extrapolated",
        };
        v.push(
            Issue::info(
                NodePath::new(&["materials", &m.name]),
                format!("the {} of {} ({}) holds from {}, but the case's temperatures reach from {}: {beyond}", p.what(), m.name, l.label(), kelvin(a, b), kelvin(lo, hi)),
            )
            .rule("bp.properties.law_range"),
        );
    }
}

/// One Lewis or Schmidt number for every gas while hydrogen is one of them.
fn hydrogen_lewis(x: &PropertyFacts, v: &mut Vec<Issue>) {
    let Some(t) = x.transport else { return };
    let (what, value, own) = match t.diffusion {
        Diffusion::Lewis { lewis } => ("Lewis", lewis, HYDROGEN_LEWIS),
        Diffusion::Schmidt { schmidt } => ("Schmidt", schmidt, HYDROGEN_SCHMIDT),
        _ => return,
    };
    if !x.gases.iter().any(|g| library_gas(g).is_some_and(|l| l.id == "h2")) || value < 1.5 * own {
        return;
    }
    v.push(
        Issue::warning(
            NodePath::new(&["physics", &x.physics, "species", "transport"]),
            format!(
                "every gas diffuses at {what} number {value}, hydrogen too, whose own is about {own} in air: hydrogen spreads about {:.0} times faster than that, which decides how a lean hydrogen flame burns and how a leak mixes",
                value / own
            ),
        )
        .rule("bp.species.single_lewis_hydrogen")
        .fix(
            "Give each gas its own diffusivity",
            "species.transport",
            json!({"physics": x.physics, "transport": MixtureTransport { diffusion: Diffusion::MixtureAveraged, enthalpy_flux: t.enthalpy_flux }}),
        ),
    );
}

/// A laminar flame with the constant transport of the cold gas.
fn flame_transport(x: &PropertyFacts, v: &mut Vec<Issue>) {
    if !x.laminar_flame || !x.energy || x.transport.is_some() {
        return;
    }
    v.push(
        Issue::info(
            NodePath::new(&["physics", &x.physics, "species", "transport"]),
            "the conductivity and the gases' diffusivities stay at their cold values, while through a flame they grow several times over: a laminar flame burns too slowly (a methane flame at about half its speed in FluidCraft's flame-speed test)",
        )
        .rule("bp.reactions.constant_transport")
        .fix("Use mixture-averaged transport", "species.transport", json!({"physics": x.physics, "transport": MixtureTransport::default()})),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, HeatFacts};

    fn setup(physics: Value) -> Setup {
        let mut s: Setup = serde_json::from_value(json!({"physics": [physics], "regions": []})).unwrap();
        s.resolve();
        s
    }

    fn facts(s: &Setup, t_range: Option<(f64, f64)>) -> Facts {
        let p = &s.physics.0[0];
        Facts {
            solver: SolverKind::Fv,
            heat: Some(HeatFacts {
                made_warmer: None,
                let_in_for_nothing: None,
                physics: p.name.clone(),
                energy: p.energy.clone(),
                g: None,
                beta: None,
                nu: 1e-6,
                alpha: None,
                t_range,
                heated_walls: vec![],
                length: 1.0,
                speed: 1.0,
                scalars_without_source: vec![],
                scalars: vec![],
                even: false,
            }),
            properties: PropertyFacts::of(s, p),
            ..Default::default()
        }
    }

    fn heated(material: &str) -> Value {
        json!({"name": "Fluid", "phases": {"type": "single", "material": material}, "time": "steady", "turbulence": "laminar", "energy": {"initial_temperature": 293.15}, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}})
    }

    /// Water heated from 20 to 80 °C keeps a viscosity that falls by two thirds: a warning whose
    /// fix gives it IAPWS's viscosity and conductivity; with the laws there is no advice, and a
    /// small temperature difference gives none either.
    #[test]
    fn constant_properties_over_a_large_temperature_range() {
        let s = setup(heated("Water"));
        let issues = advise(&facts(&s, Some((293.15, 353.15))));
        let i = issues.iter().find(|i| i.rule == "bp.properties.constant_over_range").expect("advice on constant properties");
        assert_eq!(i.severity, fluidcraft_case::Severity::Warning);
        assert!(i.message.contains("Water's viscosity changes by 6") && i.message.contains("its conductivity by 1"), "{}", i.message);
        let fix = i.fix.as_ref().unwrap();
        assert_eq!(fix.command, "material.set");
        let m: Material = serde_json::from_value(fix.params["material"].clone()).unwrap();
        assert_eq!(m.laws.viscosity, Some(PropertyLaw::Reference { fluid: Fluid::Water }));
        assert!(m.laws.specific_heat.is_none(), "water's specific heat changes by less than 1 %");
        // with the laws the advice is gone; over 2 K there is none (water's viscosity changes by
        // about 2 % per kelvin at 20 °C: 5 K already make 11 %)
        let mut s2 = s.clone();
        s2.apply(fluidcraft_case::setup::SetupEdit::AddMaterial { material: m }).unwrap();
        assert!(!advise(&facts(&s2, Some((293.15, 353.15)))).iter().any(|i| i.rule == "bp.properties.constant_over_range"));
        assert!(!advise(&facts(&s, Some((293.15, 295.15)))).iter().any(|i| i.rule.starts_with("bp.properties.")));
        // air from 15 to 115 °C: its own Sutherland's law and Lemmon & Jacobsen's conductivity
        let air = advise(&facts(&setup(heated("Air")), Some((288.15, 388.15))));
        let i = air.iter().find(|i| i.rule == "bp.properties.constant_over_range").expect("air");
        let m: Material = serde_json::from_value(i.fix.as_ref().unwrap().params["material"].clone()).unwrap();
        assert_eq!(m.laws.conductivity, Some(PropertyLaw::Reference { fluid: Fluid::Air }));
    }

    /// A polynomial used beyond its range is noted.
    #[test]
    fn a_law_beyond_its_range_is_noted() {
        let mut s = setup(heated("Water"));
        let mut w = s.material("Water").unwrap();
        w.laws.viscosity = Some(PropertyLaw::Polynomial { coefficients: vec![1.0e-3], t_min: 280.0, t_max: 330.0 });
        s.apply(fluidcraft_case::setup::SetupEdit::AddMaterial { material: w }).unwrap();
        let issues = advise(&facts(&s, Some((293.15, 353.15))));
        let i = issues.iter().find(|i| i.rule == "bp.properties.law_range").expect("law beyond its range");
        assert!(i.message.contains("280 to 330 K") && i.message.contains("nearest end"), "{}", i.message);
    }

    /// Hydrogen with one Lewis number for every gas is warned of, with the fix to the
    /// mixture-averaged diffusion; a resolved flame with constant transport is noted.
    #[test]
    fn hydrogen_with_a_single_lewis_number_and_a_flame_with_cold_transport() {
        use fluidcraft_case::setup::SetupEdit;
        let lewis = |le: f64| {
            let mut s = setup(heated("Air"));
            s.apply(SetupEdit::AddSpecies { physics: "Fluid".into(), component: fluidcraft_case::species::Component::of("h2") }).unwrap();
            let t = MixtureTransport { diffusion: Diffusion::Lewis { lewis: le }, enthalpy_flux: true };
            s.apply(SetupEdit::SetSpeciesTransport { physics: "Fluid".into(), transport: Some(t) }).unwrap();
            s
        };
        let s = lewis(1.0);
        let issues = advise(&facts(&s, None));
        let i = issues.iter().find(|i| i.rule == "bp.species.single_lewis_hydrogen").expect("hydrogen at Le = 1");
        assert_eq!(i.fix.as_ref().unwrap().command, "species.transport");
        assert_eq!(i.fix.as_ref().unwrap().params["transport"]["diffusion"]["model"], "mixture_averaged");
        // its own Lewis number is fine
        assert!(!advise(&facts(&lewis(0.3), None)).iter().any(|i| i.rule == "bp.species.single_lewis_hydrogen"));
        // a laminar flame without mixture transport
        let air = setup(heated("Air"));
        let mut x = PropertyFacts::of(&air, &air.physics.0[0]).unwrap();
        x.laminar_flame = true;
        let f = Facts { solver: SolverKind::Fv, properties: Some(x), ..Default::default() };
        assert!(advise(&f).iter().any(|i| i.rule == "bp.reactions.constant_transport"));
        for i in advise(&facts(&s, None)) {
            assert!(crate::RULES.iter().any(|r| r.id == i.rule), "{} is not in the catalog", i.rule);
        }
    }
}
