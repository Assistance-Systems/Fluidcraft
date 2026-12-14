// SPDX-License-Identifier: AGPL-3.0-or-later
//! Non-Newtonian materials through the command layer: a viscosity law on a material, the
//! checks with fixes that work, and the fields a run will show.

use fluidcraft_api::{execute, registry, Session};
use serde_json::json;

#[test]
fn a_material_takes_a_viscosity_law_through_commands() {
    assert!(registry().iter().any(|c| c.id == "material.non_newtonian"));
    let mut s = Session::default();
    // the library has non-Newtonian fluids
    assert!(s.case.setup.material("Blood").unwrap().non_newtonian.is_some());
    // water made shear-thinning: the case gets its own copy
    let r = execute(&mut s, "material.non_newtonian", json!({"material": "Water", "non_newtonian": {"law": "power_law", "consistency": 0.5, "index": 0.6}})).unwrap().json;
    assert_eq!(r["node"], "materials/Water");
    let water = s.case.setup.materials.by_name("Water").unwrap().clone();
    let law = water.non_newtonian.unwrap();
    assert_eq!(law.law.id(), "power_law");
    assert!((water.viscosity_at(4.0) - 0.5 * 4f64.powf(-0.4)).abs() < 1e-12);
    // a law that cannot be is refused, saying why
    let e = execute(&mut s, "material.non_newtonian", json!({"material": "Water", "non_newtonian": {"law": "power_law", "consistency": -1.0, "index": 0.6}})).unwrap_err();
    assert!(e.message.contains("onsistency"), "{}", e.message);
    // material.set carries the law too, and refuses a wrong one
    let bingham = json!({"name": "Mortar", "density": 2100.0, "viscosity": 10.0, "non_newtonian": {"law": "bingham", "yield_stress": 50.0, "plastic_viscosity": 10.0}});
    execute(&mut s, "material.add", json!({"material": bingham})).unwrap();
    let wrong = json!({"name": "Mortar", "density": 2100.0, "viscosity": 10.0, "non_newtonian": {"law": "bingham", "yield_stress": -5.0, "plastic_viscosity": 10.0}});
    assert!(execute(&mut s, "material.set", json!({"material": wrong})).is_err());
    // and Newtonian again
    execute(&mut s, "material.non_newtonian", json!({"material": "Water", "non_newtonian": null})).unwrap();
    assert!(s.case.setup.material("Water").unwrap().non_newtonian.is_none());
}

#[test]
fn the_check_asks_for_the_finite_volume_solver_and_the_fields_follow() {
    let mut s = Session::default();
    let physics = s.case.setup.physics.0[0].name.clone();
    execute(&mut s, "physics.set", json!({"name": physics, "phases": {"type": "single", "material": "Blood"}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "solver.non_newtonian_lbm").cloned();
    if matches!(s.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. }) {
        let issue = issue.unwrap_or_else(|| panic!("blood on the lattice Boltzmann solver: {check}"));
        let fix = &issue["fix"];
        execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    }
    assert!(matches!(s.case.solver.method, fluidcraft::case::SolverMethod::FvRans { .. }));
    let fields = fluidcraft_api::scenes::planned_fields(&s.case);
    for f in ["Viscosity", "Shear rate"] {
        assert!(fields.iter().any(|x| x.0 == f), "{f} in {fields:?}");
        assert!(fluidcraft_api::glossary::lookup(f).is_some());
    }
    // a Newtonian fluid has no such fields
    execute(&mut s, "physics.set", json!({"name": physics, "phases": {"type": "single", "material": "Water"}})).unwrap();
    assert!(!fluidcraft_api::scenes::planned_fields(&s.case).iter().any(|x| x.0 == "Viscosity"));
}

#[test]
fn advice_on_a_non_newtonian_fluid_comes_with_fixes_that_work() {
    let mut s = Session::default();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    let physics = s.case.setup.physics.0[0].name.clone();
    execute(&mut s, "physics.set", json!({"name": physics, "phases": {"type": "single", "material": "Drilling mud"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": physics, "turbulence": "k_omega_sst", "wall_treatment": "wall_functions"})).unwrap();
    let rule = "bp.physics.non_newtonian_wall_functions";
    let i = s.issues().into_iter().find(|i| i.rule == rule).unwrap_or_else(|| panic!("no {rule} in {:?}", s.issues().iter().map(|i| &i.rule).collect::<Vec<_>>()));
    let fix = i.fix.unwrap();
    execute(&mut s, &fix.command, fix.params.clone()).unwrap();
    assert!(!s.issues().iter().any(|i| i.rule == rule));
    // the advisor knows the fluid
    let f = s.advice_facts();
    assert_eq!(f.rheology.unwrap().material.name, "Drilling mud");
}
