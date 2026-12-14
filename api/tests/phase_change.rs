// SPDX-License-Identifier: AGPL-3.0-or-later
//! Melting and solidification through the command layer: a phase change on a material, the
//! checks with fixes that work, the fields a run will show, the glossary and the advisor.

use fluidcraft_api::{execute, registry, Session};
use serde_json::json;

fn phase_change_rule(rule: &str) -> bool {
    rule.starts_with("phase_change.")
        || rule.starts_with("material.phase_change")
        || rule == "solver.phase_change_fv"
}

#[test]
fn a_material_melts_through_commands_and_the_fixes_make_it_runnable() {
    assert!(registry().iter().any(|c| c.id == "material.phase_change"));
    let mut s = Session::default();
    // water that freezes, a pure substance: the case gets its own copy
    let ice = json!({"solidus": 273.15, "liquidus": 273.15, "latent_heat": 334000.0});
    let r = execute(
        &mut s,
        "material.phase_change",
        json!({"material": "Water", "phase_change": ice}),
    )
    .unwrap()
    .json;
    assert_eq!(r["node"], "materials/Water");
    assert!(s
        .case
        .setup
        .materials
        .by_name("Water")
        .unwrap()
        .phase_change
        .unwrap()
        .is_pure());
    // numbers that cannot be are refused, saying why
    let e = execute(&mut s, "material.phase_change", json!({"material": "Water", "phase_change": {"solidus": 273.15, "liquidus": 273.15, "latent_heat": -1.0}})).unwrap_err();
    assert!(e.message.contains("latent heat"), "{}", e.message);
    let wrong = json!({"name": "Water", "density": 998.2, "viscosity": 1e-3, "phase_change": {"solidus": 280.0, "liquidus": 270.0, "latent_heat": 334000.0}});
    assert!(execute(&mut s, "material.set", json!({"material": wrong})).is_err());

    // the physics takes the water: the checks ask for heat, a transient run and the
    // finite-volume solver, each with a fix that works
    let physics = s.case.setup.physics.0[0].name.clone();
    execute(
        &mut s,
        "physics.set",
        json!({"name": physics, "phases": {"type": "single", "material": "Water"}}),
    )
    .unwrap();
    let mut fixed = vec![];
    for _ in 0..6 {
        let Some(i) = s
            .issues()
            .into_iter()
            .find(|i| i.is_error() && phase_change_rule(&i.rule))
        else {
            break;
        };
        let fix = i
            .fix
            .unwrap_or_else(|| panic!("{} comes without a fix", i.rule));
        execute(&mut s, &fix.command, fix.params.clone()).unwrap();
        fixed.push(i.rule);
    }
    assert!(
        fixed.contains(&"phase_change.needs_energy".to_string()),
        "{fixed:?}"
    );
    let left: Vec<String> = s
        .issues()
        .into_iter()
        .filter(|i| i.is_error() && phase_change_rule(&i.rule))
        .map(|i| i.rule)
        .collect();
    assert!(left.is_empty(), "{left:?} after fixing {fixed:?}");
    let p = s.case.setup.physics.0[0].clone();
    assert!(p.energy.is_some() && p.time == fluidcraft_case::setup::Time::Transient);
    assert!(matches!(
        s.case.solver.method,
        fluidcraft::case::SolverMethod::FvRans { .. }
    ));

    // the run will show the liquid and solid fractions, and the glossary explains them
    let fields = fluidcraft_api::scenes::planned_fields(&s.case);
    for f in ["Liquid fraction", "Solid fraction"] {
        assert!(fields.iter().any(|x| x.0 == f), "{f} in {fields:?}");
        assert!(fluidcraft_api::glossary::lookup(f).is_some());
    }
    // the advisor knows the material, and explains a pure substance's melting range
    let facts = s.advice_facts();
    let pc = facts.phase_change.expect("phase change facts");
    assert_eq!(pc.material.name, "Water");
    assert!(pc.transient && pc.energy.is_some());
    assert!(s
        .issues()
        .iter()
        .any(|i| i.rule == "bp.phase_change.pure_substance"));

    // and back to plain water
    execute(
        &mut s,
        "material.phase_change",
        json!({"material": "Water", "phase_change": null}),
    )
    .unwrap();
    assert!(s
        .case
        .setup
        .material("Water")
        .unwrap()
        .phase_change
        .is_none());
    assert!(!fluidcraft_api::scenes::planned_fields(&s.case)
        .iter()
        .any(|x| x.0 == "Liquid fraction"));
    assert!(s.advice_facts().phase_change.is_none());
}
