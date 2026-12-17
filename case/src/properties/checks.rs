// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case checks of temperature-dependent material properties and mixture transport, and the
//! work of the `species.transport` command. (The laws themselves are set with `material.set`.)

use super::MixtureTransport;
use crate::issue::{Issue, NodePath};
use crate::property_law::{Property, PropertyLaw};
use crate::setup::{Continuum, Material, Phases, Setup};
use crate::species::DensityModel;
use serde_json::{json, Value};

/// The `material.set` arguments that give material `m` constant properties again (its laws
/// dropped, or only the law of `only`).
fn constant_again(m: &Material, only: Option<Property>) -> Value {
    let mut c = m.clone();
    match only {
        Some(p) => *c.laws.law_mut(p) = None,
        None => c.laws = Default::default(),
    }
    let mut j = serde_json::to_value(&c).unwrap_or(Value::Null);
    if let Some(o) = j.as_object_mut() {
        o.remove("provenance");
    }
    json!({ "material": j })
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
                        .rule("properties.free_surface_density"),
                );
            }
            continue;
        }
        if !c.equation_of_state.is_constant_density() {
            if has(Property::Density) || has(Property::Conductivity) || has(Property::SpecificHeat) {
                v.push(
                    Issue::info(
                        node.clone(),
                        format!(
                            "the density-based solver takes {}'s viscosity law; its laws of the density, conductivity and specific heat act in the pressure-based solver",
                            m.name
                        ),
                    )
                    .rule("properties.compressible"),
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
                    .fix("Make the viscosity constant again", "material.set", constant_again(&m, Some(Property::Viscosity))),
            );
        }
        if m.phase_change.is_some() {
            v.push(
                Issue::warning(node.clone(), format!("{} melts and solidifies, which takes its constant properties; its laws of the temperature are not used", m.name))
                    .rule("properties.phase_change")
                    .fix("Make the properties constant again", "material.set", constant_again(&m, None)),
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
        let fix = constant_again(&w, None);
        assert!(fix["material"].get("laws").is_none(), "{fix}");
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
