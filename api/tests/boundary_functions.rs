// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Given as: Function" through the commands (`boundary.function`): a boundary's number that follows a
//! function of the position and the time, what is refused and why, how a function, a table and a
//! profile replace one another, the parameters in a function, undo, the case file, what Check says,
//! and a run that follows one.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::issue::Severity;
use fluidcraft_case::setup::{Boundary, BoundaryKind};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn refused(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).err().unwrap_or_else(|| panic!("{id} should be refused")).to_string()
}

fn boundary(s: &Session, name: &str) -> Boundary {
    s.case.setup.regions.get(0).unwrap().boundaries.by_name(name).unwrap().clone()
}

/// The functions of boundary `name`: the field and the expression of each.
fn functions(s: &Session, name: &str) -> Vec<(String, String)> {
    boundary(s, name).functions.iter().map(|f| (f.field.clone(), f.expression.clone())).collect()
}

fn speed(s: &Session) -> f64 {
    match boundary(s, "Inlet").kind {
        BoundaryKind::Inlet { speed, .. } => speed,
        other => panic!("{other:?}"),
    }
}

/// The parameters of `boundary.function` for the field `field` of `name`.
fn on(name: &str, field: &str, expression: impl Into<Value>) -> Value {
    json!({"region": "Tunnel", "name": name, "field": field, "expression": expression.into()})
}

/// The wind tunnel with the finite-volume solver.
fn tunnel(time: &str) -> Session {
    let mut s = Session::default();
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": time, "turbulence": "laminar"}}));
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": time, "turbulence": "laminar"}));
    s
}

/// The checks about functions: rule, whether it is an error, and what it says.
fn issues(s: &Session) -> Vec<(String, bool, String)> {
    s.case.issues().into_iter().filter(|i| i.rule.starts_with("boundary.function")).map(|i| (i.rule.to_string(), i.severity == Severity::Error, i.message)).collect()
}

const WIND: &str = "value * (max(z + 3 m, 0 m) / 10 m)^0.16";

#[test]
fn an_inlets_speed_follows_a_function_and_undo_takes_it_back() {
    let mut s = tunnel("steady");
    let before = speed(&s);
    let out = ok(&mut s, "boundary.function", on("Inlet", "speed", WIND));
    assert_eq!(out["node"], "regions/Tunnel/Inlet", "{out}");
    assert_eq!(functions(&s, "Inlet"), [("speed".to_string(), WIND.to_string())]);
    assert_eq!(speed(&s), before, "the number stays: it is the function's value");
    assert!(issues(&s).is_empty(), "{:?}", issues(&s));
    // the case file keeps it, and a run reads it
    let mut back = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    back.read_functions().unwrap();
    let b = back.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().clone();
    let place = fluidcraft_case::function::Place { at: [0.0, 0.0, 7.0], ..Default::default() };
    assert_eq!(b.function_of("speed").unwrap().function().unwrap().at(&place, 0.0), before);
    // another number keeps the function; another way to give it does not
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 8.0, "direction": [1.0, 0.0, 0.0]}}));
    assert_eq!((speed(&s), functions(&s, "Inlet").len()), (8.0, 1));
    ok(&mut s, "case.undo", json!({}));
    let undone = ok(&mut s, "case.undo", json!({}));
    assert!(undone["undone"].as_str().unwrap().contains("Inlet"), "{undone}");
    assert!(functions(&s, "Inlet").is_empty());
    ok(&mut s, "case.redo", json!({}));
    assert_eq!(functions(&s, "Inlet").len(), 1);
    // null takes it off, and a boundary of another type has no speed to follow one
    ok(&mut s, "boundary.function", on("Inlet", "speed", Value::Null));
    assert!(functions(&s, "Inlet").is_empty());
    ok(&mut s, "boundary.function", on("Inlet", "speed", WIND));
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "outlet"}));
    assert!(functions(&s, "Inlet").is_empty());
}

#[test]
fn every_number_a_boundary_can_vary_takes_a_function() {
    let mut s = tunnel("transient");
    ok(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
    ok(&mut s, "scalar.add", json!({"physics": "Fluid", "scalar": {"name": "Smoke", "diffusivity": 1e-5, "initial": 0.0}}));
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Inlet", "thermal": {"type": "temperature", "value": 293.15}}));
    ok(&mut s, "boundary.scalar", json!({"region": "Tunnel", "name": "Inlet", "scalar": "Smoke", "value": 1.0}));
    ok(&mut s, "boundary.function", on("Inlet", "thermal.value", "value + 5 K * sin(2 * pi * t / 1 min)"));
    ok(&mut s, "boundary.function", on("Inlet", "scalars.Smoke.value", "radius < 10 cm ? value : 0"));
    ok(&mut s, "boundary.function", on("Outlet", "pressure", "value + 1.2 kg/m3 * 9.81 m/s2 * (1 m - z)"));
    for (kind, field, f) in [
        (json!({"type": "mass_flow_inlet", "mass_flow_rate": 2.0}), "mass_flow_rate", "value * min(t / 1 s, 1)"),
        (json!({"type": "volume_flow_inlet", "volume_flow_rate": 2.0}), "volume_flow_rate", "t < 1 s ? value : 0 m3/s"),
        (json!({"type": "total_pressure_inlet", "total_pressure": 50.0}), "total_pressure", "value - 1 Pa * (y / 1 m)^2"),
    ] {
        ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": kind}));
        ok(&mut s, "boundary.function", on("Inlet", field, f));
        assert_eq!(boundary(&s, "Inlet").function_of(field).unwrap().expression, f);
        assert!(issues(&s).is_empty(), "{field}: {:?}", issues(&s));
    }
    // the scalar's function goes with the scalar, and with nothing else
    let fields = |s: &Session| functions(s, "Inlet").into_iter().map(|f| f.0).collect::<Vec<_>>();
    assert_eq!(fields(&s), ["thermal.value", "scalars.Smoke.value", "total_pressure"]);
    ok(&mut s, "boundary.scalar", json!({"region": "Tunnel", "name": "Inlet", "scalar": "Smoke", "value": null}));
    assert_eq!(fields(&s), ["thermal.value", "total_pressure"]);
}

#[test]
fn what_makes_no_value_is_refused_with_the_reason() {
    let mut s = tunnel("transient");
    let mut why = |name: &str, field: &str, f: &str| refused(&mut s, "boundary.function", on(name, field, f));
    let e = why("Inlet", "speed", "value * height / 10 m");
    assert!(e.contains("height"), "a name nobody knows: {e}");
    let e = why("Inlet", "speed", "value * z");
    assert!(e.contains("speed"), "the units are no speed: {e}");
    let e = why("Inlet", "speed", "value * (1 +");
    assert!(e.contains("value * (1 +"), "{e}");
    let e = why("Outlet", "speed", "value");
    assert!(e.contains("speed") && e.contains("pressure"), "says what it can give a function: {e}");
    let e = why("Tunnel sides", "thermal.value", "300 K");
    assert!(e.contains("thermal.value"), "{e}");
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "mass_flow_inlet", "mass_flow_rate": 2.0}}));
    let e = refused(&mut s, "boundary.function", on("Inlet", "mass_flow_rate", "value * z / 1 m"));
    assert!(e.contains("one number for all of it"), "{e}");
    let e = refused(&mut s, "boundary.function", json!({"region": "Tunnel", "name": "Nowhere", "field": "speed", "expression": "value"}));
    assert!(e.contains("Nowhere"), "{e}");
    assert!(functions(&s, "Inlet").is_empty() && functions(&s, "Outlet").is_empty());
    // an expression of the parameters that asks for the position is no number, and holds as a function
    let mut s = tunnel("steady");
    let e = refused(&mut s, "value.bind", json!({"node": "regions/Tunnel/Outlet", "field": "pressure", "expression": "1 Pa * z / 1 m"}));
    assert!(e.contains("boundary.function") && e.contains("\"field\": \"pressure\""), "{e}");
    let e = refused(&mut s, "value.bind", json!({"node": "regions/Tunnel/Outlet", "field": "pressure", "expression": "1 Pa * heigth"}));
    assert!(!e.contains("boundary.function"), "{e}");
}

#[test]
fn a_function_a_table_a_profile_and_a_wind_replace_one_another() {
    let mut s = tunnel("transient");
    let csv = std::env::temp_dir().join(format!("fluidcraft-boundary-functions-{}.csv", std::process::id()));
    std::fs::write(&csv, "t [s],U [m/s]\n0,5\n2,15\n").unwrap();
    ok(&mut s, "table.import", json!({"path": csv, "name": "Ramp"}));
    let table = json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": {"name": "Ramp", "time": "t", "value": "U"}});
    ok(&mut s, "boundary.function", on("Inlet", "speed", WIND));
    ok(&mut s, "boundary.table", table.clone());
    assert!(functions(&s, "Inlet").is_empty() && boundary(&s, "Inlet").tables.speed.is_some());
    ok(&mut s, "boundary.function", on("Inlet", "speed", WIND));
    assert!(!functions(&s, "Inlet").is_empty() && boundary(&s, "Inlet").tables.speed.is_none());
    ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.03}}));
    assert!(functions(&s, "Inlet").is_empty() && boundary(&s, "Inlet").wind.is_some());
    ok(&mut s, "boundary.function", on("Inlet", "speed", WIND));
    assert!(!functions(&s, "Inlet").is_empty() && boundary(&s, "Inlet").wind.is_none());
    // the conditions copied onto another boundary have the function with them
    ok(&mut s, "boundary.copy_conditions", json!({"region": "Tunnel", "from": "Inlet", "to": ["Outlet"]}));
    assert_eq!(functions(&s, "Outlet"), functions(&s, "Inlet"));
}

#[test]
fn a_function_follows_the_parameters_and_their_names() {
    let mut s = tunnel("steady");
    ok(&mut s, "parameter.add", json!({"name": "alpha", "value": "0.16"}));
    ok(&mut s, "parameter.add", json!({"name": "U_inf", "value": "9 m/s"}));
    ok(&mut s, "value.bind", json!({"node": "regions/Tunnel/Inlet", "field": "speed", "expression": "${U_inf}"}));
    ok(&mut s, "boundary.function", on("Inlet", "speed", "value * (max(z + 3 m, 0 m) / 10 m)^alpha"));
    assert_eq!((speed(&s), s.case.bindings.len()), (9.0, 1), "the number may follow an expression of its own");
    // a parameter keeps its functions when it gets another name
    ok(&mut s, "object.rename", json!({"kind": "parameter", "name": "alpha", "new_name": "shear"}));
    assert!(functions(&s, "Inlet")[0].1.contains("shear") && !functions(&s, "Inlet")[0].1.contains("alpha"), "{:?}", functions(&s, "Inlet"));
    assert!(issues(&s).is_empty(), "{:?}", issues(&s));
    // one that is gone is an error at the boundary, which offers the number
    s.case.parameters.0.retain(|p| p.name != "shear");
    let found = issues(&s);
    assert!(matches!(found.as_slice(), [(rule, true, m)] if rule == "boundary.function" && m.contains("shear") && m.contains("Inlet")), "{found:?}");
    assert!(s.case.read_functions().unwrap_err().contains("shear"));
    let fix = s.case.issues().into_iter().find(|i| i.rule == "boundary.function").unwrap().fix.unwrap();
    ok(&mut s, &fix.command, fix.params);
    assert!(functions(&s, "Inlet").is_empty() && issues(&s).is_empty());
}

#[test]
fn check_says_who_does_not_follow_a_function() {
    let mut s = tunnel("steady");
    ok(&mut s, "boundary.function", on("Inlet", "speed", "value * min(t / 1 s, 1)"));
    let found = issues(&s);
    assert!(matches!(found.as_slice(), [(rule, false, m)] if rule == "boundary.function_steady" && m.contains("time 0")), "{found:?}");
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"}));
    assert!(issues(&s).is_empty(), "{:?}", issues(&s));
    // an outlet that is to let a mass flow out sets its pressure itself
    ok(&mut s, "boundary.function", on("Outlet", "pressure", "value + 1 Pa * z / 1 m"));
    ok(&mut s, "boundary.target_mass_flow", json!({"region": "Tunnel", "name": "Outlet", "target_mass_flow": 0.5}));
    let found = issues(&s);
    assert!(matches!(found.as_slice(), [(rule, true, m)] if rule == "boundary.function_ignored" && m.contains("target mass flow")), "{found:?}");
    ok(&mut s, "boundary.target_mass_flow", json!({"region": "Tunnel", "name": "Outlet", "target_mass_flow": null}));
    // the lattice solver runs the inlet at one speed
    ok(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "trt"}}));
    let found = issues(&s);
    assert!(found.len() == 2 && found.iter().all(|(rule, error, m)| rule == "boundary.function_ignored" && *error && m.contains("lattice Boltzmann")), "{found:?}");
}

#[test]
fn a_run_follows_the_functions_and_says_what_they_came_to() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-boundary-functions-run-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    ok(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
    ok(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")}));
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}}));
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    ok(&mut s, "solver.use_mesh", json!({"mesh": "Block"}));
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
    ok(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"}));
    ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 3}}));
    ok(&mut s, "parameter.add", json!({"name": "swing", "value": "0.1"}));
    ok(&mut s, "boundary.function", on("Inlet", "speed", "value * (1 + ${swing} * y / 1 m)"));
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let notes: Vec<&str> = st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str()).collect();
    let l = notes.iter().find(|l| l.contains("the function of speed")).unwrap_or_else(|| panic!("{notes:#?}"));
    assert!(l.contains("Inlet") && l.contains("mean 1 m/s"), "{l}");
}
