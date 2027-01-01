// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case checks of temperature-dependent material properties and mixture transport, and the
//! work of the `species.transport` command. (The laws themselves are set with `material.set`.)

use super::MixtureTransport;
use crate::issue::{Issue, NodePath};
use crate::property_law::{Property, PropertyLaw};
use crate::setup::{Continuum, Material, Phases, Setup};
use crate::species::DensityModel;
use serde_json::{json, Value};

/// All four properties that can have a law of the temperature.
const ALL: [Property; 4] = [Property::Density, Property::Viscosity, Property::Conductivity, Property::SpecificHeat];

/// The `material.set` arguments that give material `m` constant properties again: the laws of
/// `which` dropped.
fn constant_again(m: &Material, which: &[Property]) -> Value {
    let mut c = m.clone();
    for &p in which {
        *c.laws.law_mut(p) = None;
    }
    let mut j = serde_json::to_value(&c).unwrap_or(Value::Null);
    if let Some(o) = j.as_object_mut() {
        o.remove("provenance");
    }
    json!({ "material": j })
}

/// What a run whose solver (`by`, its name in a sentence) has one value for each property of the fluid says of a material `m` whose
/// properties follow the temperature.
pub fn laws_left_out(m: &Material, by: &str) -> Option<Issue> {
    let has = |p: Property| m.laws.law(p).is_some_and(|l| *l != PropertyLaw::Constant);
    (m.laws.problem().is_none() && ALL.into_iter().any(has)).then(|| {
        Issue::warning(
            NodePath::new(&["materials", &m.name]),
            format!("{}'s laws of the temperature are left out of the run: {by} takes the material's constant values, warm or cold", m.name),
        )
        .rule("properties.laws_left_out")
        .fix("Make the properties constant again", "material.set", constant_again(m, &ALL))
    })
}

/// `species.transport`: give the mixture of physics `physics` mixture-averaged transport, or
/// its constant diffusivities again (None).
pub fn set_transport(s: &mut Setup, physics: &str, transport: Option<MixtureTransport>) -> Result<NodePath, String> {
    if let Some(p) = transport.as_ref().and_then(|t| t.problem()) {
        return Err(p);
    }
    let c = s.physics.0.iter_mut().find(|c| c.name == physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    let sp = c.species.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no gas mixture: add a gas first (species.add)"))?;
    sp.transport = transport;
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "species", "transport"]))
}

/// The case checks of physics `c`'s material laws and mixture transport.
pub fn issues(s: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    let names: Vec<&str> = match &c.phases {
        Phases::Single { material } => vec![material.as_str()],
        Phases::FreeSurface { liquid, gas, .. } => vec![liquid.as_str(), gas.as_str()],
    };
    let mixture = c.species.as_ref().and_then(|sp| sp.transport);
    for name in names {
        let Some(m) = s.material(name) else { continue };
        if !m.laws.any() || m.laws.problem().is_some() {
            continue;
        }
        let node = NodePath::new(&["materials", &m.name]);
        let has = |p: Property| m.laws.law(p).is_some_and(|l| *l != PropertyLaw::Constant);
        if c.free_surface() {
            // the free-surface solver takes the viscosity, conductivity and specific heat laws of
            // both fluids with heat; the densities stay constant
            if c.energy.is_none() {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!("{}'s properties follow the temperature, but this free-surface physics has no heat: they stay at the material's constant values", m.name),
                    )
                    .rule("properties.no_energy")
                    .fix("Switch heat on", "energy.set", json!({"physics": c.name, "energy": {"initial_temperature": 293.15}})),
                );
            } else if has(Property::Density) {
                v.push(
                    Issue::info(node.clone(), format!("a free-surface run keeps {}'s density constant; its laws of the viscosity, conductivity and specific heat act with heat", m.name))
                        .rule("properties.free_surface_density")
                        .fix("Drop the law of the density", "material.set", constant_again(&m, &[Property::Density])),
                );
            }
            continue;
        }
        if c.eulerian.is_some() {
            v.push(
                Issue::warning(node.clone(), format!("a run of two fluids mixed in each other keeps {}'s properties constant: its laws of the temperature are not used", m.name))
                    .rule("properties.two_fluid_unused")
                    .fix("Make the properties constant again", "material.set", constant_again(&m, &ALL)),
            );
            continue;
        }
        if !c.equation_of_state.is_constant_density() {
            if has(Property::Density) || has(Property::Conductivity) || has(Property::SpecificHeat) {
                v.push(
                    Issue::info(
                        node.clone(),
                        format!(
                            "an ideal gas takes only {}'s law of the viscosity: its density follows the pressure and the temperature, its specific heat is constant, and its conductivity follows the viscosity",
                            m.name
                        ),
                    )
                    .rule("properties.compressible")
                    .fix("Drop the laws that are not used", "material.set", constant_again(&m, &[Property::Density, Property::Conductivity, Property::SpecificHeat])),
                );
            }
            continue;
        }
        if mixture.is_some() && (has(Property::Viscosity) || has(Property::Conductivity) || has(Property::SpecificHeat)) {
            v.push(
                Issue::info(
                    node.clone(),
                    format!("the mixture's transport gives the viscosity, conductivity and specific heat from its gases; {}'s own laws of them are not used", m.name),
                )
                .rule("properties.mixture_overrides"),
            );
        }
        if c.energy.is_none() {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("{}'s properties follow the temperature, but this physics has no heat: they stay at their values at the reference temperature", m.name),
                )
                .rule("properties.no_energy")
                .fix("Switch heat on", "energy.set", json!({"physics": c.name, "energy": {"initial_temperature": 293.15}})),
            );
        }
        if has(Property::Viscosity) && m.non_newtonian.is_some() {
            v.push(
                Issue::warning(node.clone(), format!("{}'s non-Newtonian law gives its viscosity; the viscosity's law of the temperature is not used", m.name))
                    .rule("properties.non_newtonian")
                    .fix("Make the viscosity constant again", "material.set", constant_again(&m, &[Property::Viscosity])),
            );
        }
        if m.phase_change.is_some() {
            v.push(
                Issue::warning(node.clone(), format!("{} melts and solidifies, which takes its constant properties; its laws of the temperature are not used", m.name))
                    .rule("properties.phase_change")
                    .fix("Make the properties constant again", "material.set", constant_again(&m, &ALL)),
            );
        }
        if has(Property::Density) {
            match &c.density {
                DensityModel::Constant if m.non_newtonian.is_none() && m.phase_change.is_none() => {}
                DensityModel::Constant => {}
                DensityModel::Boussinesq => v.push(
                    Issue::info(
                        node.clone(),
                        format!("Boussinesq buoyancy takes {}'s constant density and expansion coefficient; its density law acts with the constant density model", m.name),
                    )
                    .rule("properties.density_model"),
                ),
                other => v.push(
                    Issue::info(node.clone(), format!("the physics' density model ({}) gives the density; {}'s density law is not used", other.label(), m.name))
                        .rule("properties.density_model"),
                ),
            }
        }
    }
    if let (Some(sp), Some(t)) = (c.species.as_ref(), mixture) {
        let node = NodePath::new(&["physics", &c.name, "species", "transport"]);
        if let Some(e) = t.problem() {
            v.push(Issue::error(node.clone(), e).rule("species.transport").fix(
                "Use the constant diffusivities",
                "species.transport",
                json!({"physics": c.name, "transport": null}),
            ));
        }
        let own: Vec<String> = sp
            .components
            .iter()
            .filter(|g| g.properties.is_some() || crate::species::library_gas(&g.gas).and_then(|l| super::kinetic::lennard_jones(l.id)).is_none())
            .map(|g| g.label())
            .collect();
        if !own.is_empty() {
            v.push(
                Issue::info(node.clone(), format!("{} has no Lennard-Jones parameters: its viscosity follows T^0.7 and its diffusivities Fuller's correlation", own.join(", ")))
                    .rule("species.transport_fuller"),
            );
        }
        if c.energy.is_none() {
            v.push(
                Issue::info(node.clone(), "without heat the mixture's transport is worked out at the reference temperature everywhere").rule("species.transport_no_energy").fix(
                    "Switch heat on",
                    "energy.set",
                    json!({"physics": c.name, "energy": {"initial_temperature": 293.15}}),
                ),
            );
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::property_law::PropertyLaws;
    use crate::setup::SetupEdit;

    fn room(material: &str, energy: bool) -> Setup {
        let mut physics = json!({"name": "Fluid", "phases": {"type": "single", "material": material}, "time": "steady", "turbulence": "laminar", "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}});
        if energy {
            physics["energy"] = json!({"initial_temperature": 300.0});
        }
        let mut s: Setup = serde_json::from_value(json!({"physics": [physics], "regions": []})).unwrap();
        s.resolve();
        s
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues().into_iter().map(|i| i.rule).collect()
    }

    /// Water with its reference correlations, as the case's own material.
    fn water_with_laws(s: &mut Setup) {
        let mut w = s.material("Water").unwrap();
        let r = PropertyLaw::Reference { fluid: super::super::Fluid::Water };
        w.laws = PropertyLaws { viscosity: Some(r.clone()), conductivity: Some(r.clone()), specific_heat: Some(r.clone()), density: Some(r) };
        s.apply(SetupEdit::AddMaterial { material: w }).unwrap();
    }

    /// Laws without heat are flagged with the fix that switches heat on; with heat a
    /// single-phase water has no property issue; the new laws round-trip through case files and
    /// a law that cannot give its property is refused.
    #[test]
    fn checks_of_material_laws() {
        let mut s = room("Water", false);
        water_with_laws(&mut s);
        let issues = s.issues();
        let i = issues.iter().find(|i| i.rule == "properties.no_energy").expect("no-energy issue");
        assert_eq!(i.fix.as_ref().unwrap().command, "energy.set");
        let mut s = room("Water", true);
        water_with_laws(&mut s);
        assert!(!rules(&s).iter().any(|r| r.starts_with("properties.")), "{:?}", rules(&s));
        let w = s.material("Water").unwrap();
        let back: crate::setup::Material = serde_json::from_value(serde_json::to_value(&w).unwrap()).unwrap();
        assert_eq!(back.laws, w.laws);
        let mut bad = w.clone();
        bad.laws.density = Some(PropertyLaw::Nasa { gas: "n2".into() });
        assert!(s.apply(SetupEdit::AddMaterial { material: bad }).is_err());
        // the fix's material.set takes the laws away
        let fix = constant_again(&w, &ALL);
        assert!(fix["material"].get("laws").is_none(), "{fix}");
    }

    /// What a run takes of the laws is said for a gas, for a free surface and for two fluids mixed in each other, and the fix
    /// leaves only the laws that act.
    #[test]
    fn laws_that_a_run_leaves_out_are_said() {
        let left = |s: &Setup, rule: &str| {
            let i = s.issues().into_iter().find(|i| i.rule == rule).unwrap_or_else(|| panic!("{rule}: {:?}", rules(s)));
            let mut s = s.clone();
            let fix = i.fix.unwrap();
            assert_eq!(fix.command, "material.set");
            let m: Material = serde_json::from_value(fix.params["material"].clone()).unwrap();
            let at = s.materials.find(&m.name).unwrap();
            *s.materials.get_mut(at).unwrap() = m.clone();
            assert!(!rules(&s).iter().any(|r| r == rule), "the fix of {rule} leaves it");
            ALL.map(|p| m.laws.law(p).is_some())
        };
        let laws = PropertyLaws {
            density: Some(PropertyLaw::PowerLaw { temperature: 300.0, exponent: -1.0 }),
            viscosity: Some(PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.7 }),
            conductivity: Some(PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.8 }),
            specific_heat: Some(PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.1 }),
        };
        let with_laws = |name: &str, more: Value| {
            let mut s = room(name, true);
            let mut physics = serde_json::to_value(&s.physics.0[0]).unwrap();
            physics.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
            s.physics.0[0] = serde_json::from_value(physics).unwrap();
            s.resolve();
            let m = Material { laws: laws.clone(), ..s.material(name).unwrap() };
            s.apply(SetupEdit::AddMaterial { material: m }).unwrap();
            s
        };
        let gas = with_laws("Air", json!({"equation_of_state": {"type": "ideal_gas", "reference_pressure": 101325.0}}));
        assert_eq!(left(&gas, "properties.compressible"), [false, true, false, false]);
        let surface = with_laws("Water", json!({"phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}}));
        assert_eq!(left(&surface, "properties.free_surface_density"), [false, true, true, true]);
        let mut bubbles = with_laws("Water", json!({}));
        bubbles.physics.0[0].eulerian = Some(serde_json::from_value(json!({"phases": [{"name": "Bubbles", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003}]})).unwrap());
        assert_eq!(left(&bubbles, "properties.two_fluid_unused"), [false; 4]);
    }

    /// A solver that has one value for each property says so of a material with laws, and only of one: constant properties are what it takes.
    #[test]
    fn a_solver_without_laws_says_so() {
        let mut m = crate::setup::material("Air").unwrap();
        assert!(laws_left_out(&m, "the lattice Boltzmann solver").is_none());
        m.laws.density = Some(PropertyLaw::Constant);
        assert!(laws_left_out(&m, "the lattice Boltzmann solver").is_none());
        for p in ALL {
            let mut m = crate::setup::material("Air").unwrap();
            *m.laws.law_mut(p) = Some(PropertyLaw::PowerLaw { temperature: 300.0, exponent: 0.7 });
            let i = laws_left_out(&m, "the lattice Boltzmann solver").unwrap_or_else(|| panic!("{p:?}"));
            assert!(i.rule == "properties.laws_left_out" && i.message.contains("the lattice Boltzmann solver"), "{i:?}");
            let fixed: Material = serde_json::from_value(i.fix.unwrap().params["material"].clone()).unwrap();
            assert!(laws_left_out(&fixed, "").is_none() && fixed.density == m.density);
        }
    }

    /// A mixture's transport needs a mixture, and overrides the material's laws.
    #[test]
    fn transport_command() {
        let mut s = room("Air", true);
        let mut air = s.material("Air").unwrap();
        air.laws.conductivity = Some(PropertyLaw::Prandtl { prandtl: 0.71 });
        s.apply(SetupEdit::AddMaterial { material: air }).unwrap();
        let t = SetupEdit::SetSpeciesTransport { physics: "Fluid".into(), transport: Some(MixtureTransport::default()) };
        assert_eq!(t.id(), "species.transport");
        assert!(s.apply(t.clone()).unwrap_err().contains("species.add"));
        s.apply(SetupEdit::AddSpecies { physics: "Fluid".into(), component: crate::species::Component::of("h2") }).unwrap();
        s.apply(t).unwrap();
        assert!(rules(&s).contains(&"properties.mixture_overrides".to_string()));
        let bad = SetupEdit::SetSpeciesTransport {
            physics: "Fluid".into(),
            transport: Some(MixtureTransport { diffusion: super::super::Diffusion::Lewis { lewis: 0.0 }, enthalpy_flux: true }),
        };
        assert!(s.apply(bad).is_err());
    }
}
