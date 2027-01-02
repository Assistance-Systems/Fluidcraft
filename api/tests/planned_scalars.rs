// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scalars, gas mixtures and cavitation fields before a run. A case's passive scalars, the gases
//! of its mixture and the cavitation model name fields that a finite-volume run writes; pickers,
//! reports, exports and field functions know them from the case now, without a run. The names,
//! units and kinds are the ones the solver gives (the last tests run each kind of case for ten
//! steps and compare), and a report on one of them is accepted before the first run with the right
//! unit, where it was refused with "the case has no field".

use fluidcraft_api::fields::FieldSet;
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::scenes::catalog;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::PassiveScalar;
use fluidcraft_case::species::{Component, Species};
use fluidcraft_post::{FieldInfo, FieldKind, Origin};
use serde_json::json;
use std::sync::{Arc, Mutex};

/// The fields the case offers before a run.
fn known(s: &Session) -> Vec<FieldInfo> {
    catalog(&s.case, None)
}

fn names(s: &Session) -> Vec<String> {
    known(s).into_iter().map(|f| f.name).collect()
}

/// The solver field `name` of the catalog: its unit, if the case offers it.
fn unit_of(s: &Session, name: &str) -> Option<String> {
    let all = known(s);
    let mut found = all.iter().filter(|f| f.name == name);
    let first = found.next()?;
    assert!(found.next().is_none(), "{name} is listed twice");
    assert_eq!((first.kind, first.origin, first.error.as_ref()), (FieldKind::Scalar, Origin::Solver, None), "{name}");
    Some(first.unit.clone())
}

/// A finite-volume case on the pressure-based solver.
fn fv_case() -> Session {
    let mut s = Session::default();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    s
}

fn add_scalar(s: &mut Session, name: &str, unit: &str) {
    execute(s, "scalar.add", json!({"physics": "Fluid", "scalar": {"name": name, "unit": unit, "diffusivity": 1e-5}})).unwrap();
}

fn add_gas(s: &mut Session, gas: &str) {
    execute(s, "species.add", json!({"physics": "Fluid", "component": {"gas": gas}})).unwrap();
}

/// The fields a gas of the mixture brings: its transported mass fraction and the three ways to
/// say how much of it there is.
fn gas_fields(label: &str) -> [(String, &'static str); 4] {
    [
        (format!("{label} mass fraction"), "kg/kg"),
        (format!("{label} mole fraction"), "mol/mol"),
        (format!("{label} concentration"), "ppm"),
        (format!("{label} volume percent"), "vol-%"),
    ]
}

#[test]
fn a_passive_scalar_is_known_before_a_run_with_its_unit() {
    let mut s = fv_case();
    assert!(unit_of(&s, "Dye").is_none());
    add_scalar(&mut s, "Dye", "kg/kg");
    add_scalar(&mut s, "Tracer", "");
    assert_eq!(unit_of(&s, "Dye").as_deref(), Some("kg/kg"));
    assert_eq!(unit_of(&s, "Tracer").as_deref(), Some(""));
    // a scalar is not a gas: nothing else came with it
    assert!(!names(&s).iter().any(|n| n.ends_with("mass fraction") || n == "Specific heat"), "{:?}", names(&s));
    // taken out, it is gone again
    execute(&mut s, "scalar.remove", json!({"physics": "Fluid", "name": "Dye"})).unwrap();
    assert!(unit_of(&s, "Dye").is_none() && unit_of(&s, "Tracer").is_some());
}

#[test]
fn the_fields_of_a_gas_mixture_are_known_before_a_run() {
    let mut s = fv_case();
    for gas in ["H2", "CO2"] {
        add_gas(&mut s, gas);
    }
    for label in ["H2", "CO2"] {
        for (name, unit) in gas_fields(label) {
            assert_eq!(unit_of(&s, &name).as_deref(), Some(unit), "{name}");
        }
    }
    // the mixture's specific heat, and with a flammable gas (hydrogen) how close it is to burning
    assert_eq!(unit_of(&s, "Specific heat").as_deref(), Some("J/(kg·K)"));
    assert_eq!(unit_of(&s, "Fraction of LFL").as_deref(), Some(""));
    assert_eq!(unit_of(&s, "Flammable cloud").as_deref(), Some(""));
    // carbon dioxide alone does not burn
    execute(&mut s, "species.remove", json!({"physics": "Fluid", "gas": "H2"})).unwrap();
    assert!(unit_of(&s, "H2 mass fraction").is_none() && unit_of(&s, "H2 concentration").is_none());
    assert_eq!(unit_of(&s, "CO2 concentration").as_deref(), Some("ppm"));
    assert!(unit_of(&s, "Specific heat").is_some());
    assert!(unit_of(&s, "Fraction of LFL").is_none() && unit_of(&s, "Flammable cloud").is_none(), "{:?}", names(&s));
    // a mixture with only its carrier has no gas to show
    execute(&mut s, "species.remove", json!({"physics": "Fluid", "gas": "CO2"})).unwrap();
    assert!(unit_of(&s, "CO2 mass fraction").is_none() && unit_of(&s, "Specific heat").is_none(), "{:?}", names(&s));
}

#[test]
fn a_density_that_follows_the_gases_is_a_field_and_a_viscosity_that_varies_too() {
    let mut s = fv_case();
    add_gas(&mut s, "CO2");
    assert!(unit_of(&s, "Density").is_none() && unit_of(&s, "Viscosity").is_none(), "constant density is no field");
    execute(&mut s, "density.set", json!({"physics": "Fluid", "density": {"type": "ideal_gas"}})).unwrap();
    assert_eq!(unit_of(&s, "Density").as_deref(), Some("kg/m³"));
    assert_eq!(unit_of(&s, "Viscosity").as_deref(), Some("Pa·s"));
    // the polynomial of a liquid follows the temperature: heat comes on with it, and its density is a field
    execute(&mut s, "density.set", json!({"physics": "Fluid", "density": {"type": "polynomial", "coefficients": [1000.0, -0.2]}})).unwrap();
    assert!(s.case.setup.physics.0[0].energy.is_some(), "the case turns heat on for it");
    assert_eq!(unit_of(&s, "Density").as_deref(), Some("kg/m³"));
    assert!(unit_of(&s, "Viscosity").is_none(), "the polynomial's viscosity is constant");
    // (without heat the run does not start, and lists no density)
    s.case.setup.physics.0[0].energy = None;
    assert!(unit_of(&s, "Density").is_none() && unit_of(&s, "Viscosity").is_none());
}

#[test]
fn the_cavitation_fields_are_known_before_a_run() {
    let mut s = fv_case();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": {"type": "single", "material": "Water"}})).unwrap();
    for f in ["Vapour fraction", "Mass transfer rate", "Absolute pressure"] {
        assert!(unit_of(&s, f).is_none(), "{f} without cavitation");
    }
    execute(&mut s, "cavitation.set", json!({"physics": "Fluid", "cavitation": {"model": {"type": "kunz"}}})).unwrap();
    assert_eq!(unit_of(&s, "Vapour fraction").as_deref(), Some(""));
    assert_eq!(unit_of(&s, "Mass transfer rate").as_deref(), Some("kg/(m³·s)"));
    assert_eq!(unit_of(&s, "Absolute pressure").as_deref(), Some("Pa"));
    // the free surface's own fields are still there, once
    assert_eq!(unit_of(&s, "Water fraction").as_deref(), Some(""));
    // switched off, the water is a single fluid again
    execute(&mut s, "cavitation.set", json!({"physics": "Fluid", "cavitation": null})).unwrap();
    assert!(unit_of(&s, "Vapour fraction").is_none() && unit_of(&s, "Absolute pressure").is_none(), "{:?}", names(&s));
}

/// The names a case of another kind must not list, with scalars, gases and cavitation in its
/// physics: what the solver it runs on does not write.
const FIELDS_OF_THE_PRESSURE_BASED_SOLVER: [&str; 8] = ["Dye", "H2 mass fraction", "H2 concentration", "Specific heat", "Flammable cloud", "Vapour fraction", "Mass transfer rate", "Absolute pressure"];

/// A case on solver `method` (the new case's lattice solver for None) whose physics holds a
/// scalar, a gas mixture and cavitation.
fn crowded(method: Option<serde_json::Value>) -> Session {
    let mut s = Session::default();
    if let Some(method) = method {
        execute(&mut s, "solver.set", json!({ "method": method })).unwrap();
    }
    let p = &mut s.case.setup.physics.0[0];
    p.scalars.push(PassiveScalar::gas("Dye"));
    let mut species = Species::default();
    species.components.push(Component::of("H2"));
    p.species = Some(species);
    p.cavitation = Some(fluidcraft_case::setup::Cavitation::default());
    s
}

/// The names of the pressure-based solver's fields that case `s` lists.
fn listed(s: &Session) -> Vec<String> {
    names(s).into_iter().filter(|n| FIELDS_OF_THE_PRESSURE_BASED_SOLVER.contains(&n.as_str())).collect()
}

#[test]
fn the_lattice_solver_lists_the_scalar_and_the_gas_but_no_cavitation() {
    let s = crowded(None);
    assert!(matches!(s.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. }));
    let mut listed = listed(&s);
    listed.sort();
    // (the air has one specific heat there, whatever is mixed into it, and no liquid that boils)
    assert_eq!(listed, ["Dye", "Flammable cloud", "H2 concentration", "H2 mass fraction"]);
}

#[test]
fn the_density_based_solver_and_the_eulerian_model_list_none_of_them() {
    // the density-based solver has no scalars, gases or cavitation: its own fields, with the absolute total pressure
    let s = crowded(Some(json!({"method": "fv_density", "flux": "hlle"})));
    assert!(!s.case.setup.physics.0[0].free_surface());
    let own: Vec<String> = listed(&s).into_iter().filter(|n| n != "Absolute pressure").collect();
    assert!(own.is_empty(), "density-based: {own:?}");
    assert_eq!(unit_of(&s, "Absolute total pressure").as_deref(), Some("Pa"));
    assert_eq!(unit_of(&s, "Absolute pressure").as_deref(), Some("Pa"));
    // the Eulerian solver takes neither scalars nor gases
    let mut s = crowded(Some(json!({"method": "fv_rans", "time": "transient", "turbulence": "laminar"})));
    let p = &mut s.case.setup.physics.0[0];
    p.cavitation = None;
    p.phases = fluidcraft_case::setup::Phases::Single { material: "Water".into() };
    assert!(names(&s).iter().any(|n| n == "Dye"), "without the model they are listed");
    s.case.setup.physics.0[0].eulerian = Some(fluidcraft_case::eulerian::Eulerian::air_bubbles());
    assert!(names(&s).iter().any(|n| n == "Slip velocity"), "the model's own fields are still listed");
    assert!(listed(&s).is_empty(), "Eulerian: {:?}", listed(&s));
}

#[test]
fn a_free_surface_without_cavitation_lists_neither_cavitation_scalars_nor_gases() {
    let mut s = fv_case();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.0}})).unwrap();
    assert!(s.case.setup.physics.0[0].free_surface());
    // (a gas mixture and scalars are not available with a free surface: they are not fields of its run)
    let p = &mut s.case.setup.physics.0[0];
    p.scalars.push(PassiveScalar::gas("Dye"));
    let mut species = Species::default();
    species.components.push(Component::of("H2"));
    p.species = Some(species);
    assert_eq!(unit_of(&s, "Water fraction").as_deref(), Some(""));
    assert!(listed(&s).is_empty(), "free surface: {:?}", listed(&s));
}

/// A probe and a volume report on the case's own fields are accepted before a run and keep the
/// field's unit; a field it does not have is refused with the closest name.
#[test]
fn reports_on_scalars_gases_and_the_flammable_cloud_are_accepted_before_a_run() {
    let mut s = fv_case();
    add_scalar(&mut s, "Dye", "kg/kg");
    add_gas(&mut s, "H2");
    let region = s.case.setup.regions.0[0].name.clone();
    let add = |s: &mut Session, name: &str, mut r: serde_json::Value| {
        r["name"] = json!(name);
        execute(s, "report.add", json!({ "report": r }))
    };
    add(&mut s, "Dye here", json!({"type": "probe", "at": [0.0, 0.0, 0.0], "field": "Dye"})).unwrap();
    add(&mut s, "Hydrogen here", json!({"type": "probe", "at": [0.0, 0.0, 0.0], "field": "H2 concentration"})).unwrap();
    add(&mut s, "Cloud volume", json!({"type": "volume", "statistic": "volume_integral", "field": "Flammable cloud", "parts": [region]})).unwrap();
    add(&mut s, "Mean hydrogen", json!({"type": "volume", "statistic": "volume_average", "field": "H2 mass fraction", "parts": [region]})).unwrap();
    let unit = |s: &Session, n: &str| s.case.reports.by_name(n).unwrap().unit().into_owned();
    assert_eq!(unit(&s, "Dye here"), "kg/kg");
    assert_eq!(unit(&s, "Hydrogen here"), "ppm");
    assert_eq!(unit(&s, "Cloud volume"), "m³");
    assert_eq!(unit(&s, "Mean hydrogen"), "kg/kg");
    // a misspelt name is still refused, with the right one
    let e = add(&mut s, "Typo", json!({"type": "probe", "at": [0.0, 0.0, 0.0], "field": "H2 mas fraction"})).unwrap_err();
    let e = format!("{e:?}");
    assert!(e.contains("the case has no field") && e.contains("did you mean") && e.contains("H2 mass fraction"), "{e}");
    // and so is the field of a gas that is not in the mixture
    let e = add(&mut s, "Methane", json!({"type": "probe", "at": [0.0, 0.0, 0.0], "field": "CH4 concentration"})).unwrap_err();
    assert!(format!("{e:?}").contains("the case has no field"), "{e:?}");
}

// ---------------------------------------------------------------------------------------------
// The guard: what the lists plan is what a run writes.

/// A 1 m ball in a block-meshed tunnel on solver `method`, ten steps (the physics is set by the caller).
fn ball(name: &str, method: serde_json::Value) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-planned-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({ "method": method })).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    (s, dir)
}

/// Run `s` to its end and return the run's last fields.
fn run(s: &mut Session) -> Arc<FieldSet> {
    let last: Arc<Mutex<Option<Arc<FieldSet>>>> = Arc::default();
    let l = last.clone();
    s.tap = Some(Arc::new(move |_: u64, e: RunEvent| {
        if let RunEvent::Fields(f) = e {
            *l.lock().unwrap() = Some(f);
        }
    }));
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let fields = last.lock().unwrap().take();
    fields.expect("the run's fields")
}

/// The fields of no-slip walls, which a laminar case offers and a run writes where there is a
/// wall: the block mesh of these runs has none (it is a box of cells; the part is not cut out).
const WALL_FIELDS: [&str; 3] = ["Wall distance", "Wall y+", "Wall shear stress"];

/// The fields the case offers before the run against the fields the run wrote: every solver
/// field offered is written, with the unit and kind offered, except `not_written` (names that
/// need a feature of the mesh), and the run wrote nothing else except `unplanned` (names the
/// lists leave out on purpose).
fn assert_the_plan_is_what_the_run_wrote(s: &Session, set: &FieldSet, not_written: &[&str], unplanned: &[&str]) {
    let offered: Vec<FieldInfo> = known(s).into_iter().filter(|f| f.origin == Origin::Solver).collect();
    let written = set.field_names();
    for f in offered.iter().filter(|f| !not_written.contains(&f.name.as_str())) {
        let Some((_, unit, kind)) = written.iter().find(|(n, _, _)| *n == f.name) else {
            panic!("offered before the run but not written: {} ({}); written: {:?}", f.name, f.unit, written.iter().map(|w| w.0.as_str()).collect::<Vec<_>>());
        };
        assert_eq!((unit.as_str(), *kind), (f.unit.as_str(), f.kind), "{}: the run's unit and kind against the offered ones", f.name);
    }
    let rest: Vec<&str> = written.iter().map(|w| w.0.as_str()).filter(|n| !offered.iter().any(|f| f.name == *n) && !unplanned.contains(n)).collect();
    assert!(rest.is_empty(), "written by the run but not offered before it: {rest:?}");
}

#[test]
fn a_run_with_scalars_and_a_gas_mixture_writes_the_fields_offered_before_it() {
    let (mut s, dir) = ball("gases", json!({"method": "fv_rans", "time": "steady", "turbulence": "laminar"}));
    add_scalar(&mut s, "Dye", "kg/kg");
    add_gas(&mut s, "H2");
    add_gas(&mut s, "CO2");
    let before = names(&s);
    let set = run(&mut s);
    assert_the_plan_is_what_the_run_wrote(&s, &set, &WALL_FIELDS, &[]);
    for n in ["Dye", "H2 mass fraction", "CO2 volume percent", "Specific heat", "Fraction of LFL", "Flammable cloud"] {
        assert!(before.iter().any(|b| b == n) && set.field_names().iter().any(|w| w.0 == n), "{n}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_run_of_a_mixture_that_cannot_burn_writes_no_flammable_cloud() {
    let (mut s, dir) = ball("co2", json!({"method": "fv_rans", "time": "steady", "turbulence": "laminar"}));
    add_gas(&mut s, "CO2");
    let set = run(&mut s);
    assert_the_plan_is_what_the_run_wrote(&s, &set, &WALL_FIELDS, &[]);
    assert!(!set.field_names().iter().any(|w| w.0 == "Flammable cloud" || w.0 == "Fraction of LFL"));
    assert!(set.field_names().iter().any(|w| w.0 == "CO2 mole fraction"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_run_with_a_density_that_follows_the_gases_writes_the_fields_offered_before_it() {
    let (mut s, dir) = ball("ideal-gas", json!({"method": "fv_rans", "time": "steady", "turbulence": "laminar"}));
    add_scalar(&mut s, "Dye", "kg/kg");
    add_gas(&mut s, "H2");
    execute(&mut s, "density.set", json!({"physics": "Fluid", "density": {"type": "ideal_gas"}})).unwrap();
    let set = run(&mut s);
    assert_the_plan_is_what_the_run_wrote(&s, &set, &WALL_FIELDS, &[]);
    assert!(set.field_names().iter().any(|w| w.0 == "Density") && set.field_names().iter().any(|w| w.0 == "Viscosity"));
    std::fs::remove_dir_all(&dir).ok();
}

/// A gas that lets itself be compressed: its Mach number, density and total pressures can be reported on before the first run,
/// and the total pressure is measured from the reference pressure, as the pressure is.
#[test]
fn a_run_of_a_gas_on_the_pressure_based_solver_writes_the_fields_offered_before_it() {
    let (mut s, dir) = ball("gas", json!({"method": "fv_rans", "time": "steady", "turbulence": "laminar"}));
    execute(&mut s, "case.set", json!({"speed": 100.0})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "equation_of_state": {"type": "ideal_gas"}})).unwrap();
    for (name, unit) in [("Mach number", ""), ("Density", "kg/m³"), ("Total pressure", "Pa"), ("Absolute total pressure", "Pa"), ("Total temperature", "K")] {
        assert_eq!(unit_of(&s, name).as_deref(), Some(unit), "{name}");
    }
    let set = run(&mut s);
    assert_the_plan_is_what_the_run_wrote(&s, &set, &WALL_FIELDS, &[]);
    let field = |name: &str| set.zones[0].field(name).unwrap_or_else(|| panic!("no {name}")).values.clone();
    let (gauge, absolute) = (field("Total pressure"), field("Absolute total pressure"));
    let (p, p_absolute) = (field("Pressure"), field("Absolute pressure"));
    for c in 0..p.len() {
        assert!((absolute[c] - gauge[c] - (p_absolute[c] - p[c])).abs() < 1e-3, "cell {c}: {} and {} Pa", gauge[c], absolute[c]);
        assert!(gauge[c] > p[c] && gauge[c] < p[c] + 20_000.0, "cell {c}: a total pressure of {} Pa over a pressure of {} Pa", gauge[c], p[c]);
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_cavitating_run_writes_the_fields_offered_before_it() {
    let (mut s, dir) = ball("cavitation", json!({"method": "fv_rans", "time": "transient", "turbulence": "laminar"}));
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": {"type": "single", "material": "Water"}})).unwrap();
    execute(&mut s, "cavitation.set", json!({"physics": "Fluid", "cavitation": {"model": {"type": "kunz"}}})).unwrap();
    let set = run(&mut s);
    assert_the_plan_is_what_the_run_wrote(&s, &set, &[], &[]);
    for n in ["Vapour fraction", "Mass transfer rate", "Absolute pressure"] {
        assert!(set.field_names().iter().any(|w| w.0 == n), "{n}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_density_based_run_writes_the_fields_offered_before_it_with_the_absolute_total_pressure() {
    let (mut s, dir) = ball("density-based", json!({"method": "fv_density", "flux": "hlle"}));
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "free_stream", "mach": 2.0, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    let set = run(&mut s);
    assert_the_plan_is_what_the_run_wrote(&s, &set, &[], &[]);
    assert!(set.field_names().iter().any(|w| w.0 == "Absolute total pressure"));
    std::fs::remove_dir_all(&dir).ok();
}
