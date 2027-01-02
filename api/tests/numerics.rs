// SPDX-License-Identifier: AGPL-3.0-or-later
//! The finite-volume numerics as optional values on the solver (`value.*` on solvers/solver),
//! as the under-relaxation factors on the solver nodes of STAR-CCM+: automatic, the solver's
//! own, until you set one, which locks it; a run takes what you set and keeps its own numbers
//! for the rest.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A laminar steady finite-volume case around a ball on an 8 × 4 × 4 block mesh, stopping at
/// `steps` iterations, results in `dir`.
fn steady_ball(dir: &std::path::Path, steps: usize) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": steps}})).unwrap();
    s
}

/// The numerics rows of `value.list`, in the panel's order.
fn numerics(s: &mut Session) -> Vec<Value> {
    let list = execute(s, "value.list", json!({})).unwrap().json;
    list["values"].as_array().unwrap().iter().filter(|r| r["node"] == "solvers/solver" && fluidcraft_case::numerics::FIELDS.contains(&r["field"].as_str().unwrap_or(""))).cloned().collect()
}

/// The numerics row of `field`.
fn row(s: &mut Session, field: &str) -> Value {
    numerics(s).into_iter().find(|r| r["field"] == field).unwrap_or_else(|| panic!("no row {field}"))
}

fn set(s: &mut Session, field: &str, value: Value) -> Result<Value, String> {
    execute(s, "value.set", json!({"node": "solvers/solver", "field": field, "value": value})).map(|o| o.json).map_err(|e| e.message)
}

/// Run the case to its end; the forces of every iteration and the run's notes.
fn run(s: &mut Session) -> (Value, Value) {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let g = execute(s, "results.get", json!({"samples": true, "max_rows": 5000})).unwrap().json;
    (g["rows"].clone(), st["notes"].clone())
}

/// Every numerics value is automatic, with the solver's own numbers and why, until you set it;
/// a value is checked, locks once set, and Reset hands it back. The case file keeps only what
/// you set.
#[test]
fn the_numerics_are_the_solvers_own_until_you_set_them() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-numerics-values-{}", std::process::id()));
    let mut s = steady_ball(&dir, 3);
    let rows = numerics(&mut s);
    let fields: Vec<&str> = rows.iter().map(|r| r["field"].as_str().unwrap()).collect();
    assert_eq!(fields, fluidcraft_case::numerics::FIELDS.to_vec());
    let values: Vec<&Value> = rows.iter().map(|r| &r["value"]).collect();
    let second = json!("second");
    assert_eq!(
        values,
        [&second, &second, &second, &json!(0.6), &json!(1.0), &json!(0.7), &json!(1.0), &json!(1), &json!(60), &json!(0.01), &json!(0.1), &json!(1000), &json!(200)],
        "{rows:?}"
    );
    assert!(rows.iter().all(|r| r["auto"] == true && r["locked"] == false), "{rows:?}");
    // laminar, steady, without heat: neither the turbulence values nor the time discretisation
    // nor the energy relaxation is used, and they say so
    let used: Vec<&str> = rows.iter().filter(|r| r["used"] == false).map(|r| r["field"].as_str().unwrap()).collect();
    assert_eq!(used, ["turbulence_convection", "time_order", "turbulence_relaxation", "energy_relaxation"]);
    let t = row(&mut s, "turbulence_relaxation");
    assert!(t["explain"].as_str().unwrap().contains("no RANS turbulence model"), "{t}");
    let m = row(&mut s, "momentum_relaxation");
    assert!(m["explain"].as_str().unwrap().contains("is automatic"), "{m}");
    // an order gives its choices
    let c = row(&mut s, "momentum_convection");
    assert_eq!((&c["value_label"], &c["choices"][0]["id"], &c["choices"][0]["label"]), (&json!("Second order (accurate)"), &json!("first"), &json!("First order (robust)")), "{c}");
    assert!(serde_json::to_value(&s.case.solver).unwrap().get("numerics").is_none(), "nothing set, nothing written");

    // set: locked, with your value; the case file keeps it
    let r = set(&mut s, "momentum_relaxation", json!(0.5)).unwrap();
    assert_eq!((&r["value"], &r["locked"], &r["auto"]), (&json!(0.5), &json!(true), &json!(false)), "{r}");
    set(&mut s, "mesh_correction_passes", json!("2")).unwrap();
    assert_eq!(serde_json::to_value(&s.case.solver).unwrap()["numerics"], json!({"momentum_relaxation": 0.5, "mesh_correction_passes": 2}));
    let back = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(back.solver.numerics, s.case.solver.numerics, "the case file keeps them");
    let changed = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    let mine: Vec<&str> = changed["values"].as_array().unwrap().iter().filter(|r| r["node"] == "solvers/solver").map(|r| r["field"].as_str().unwrap()).collect();
    assert_eq!(mine, ["momentum_relaxation", "mesh_correction_passes"]);

    // checked: nothing is set from a value out of range
    for (field, bad) in [
        ("momentum_relaxation", json!(1.5)),
        ("pressure_relaxation", json!(0)),
        ("mesh_correction_passes", json!(1.5)),
        ("mesh_correction_passes", json!(6)),
        ("start_iterations", json!(-1)),
        ("energy_relaxation", json!("fast")),
        ("momentum_convection", json!("third")),
        ("time_order", json!(3)),
    ] {
        assert!(set(&mut s, field, bad.clone()).is_err(), "{field} = {bad}");
    }
    let e = set(&mut s, "momentum_relaxation", json!(1.5)).unwrap_err();
    assert!(e.contains("above 0 and at most 1"), "{e}");
    assert_eq!(row(&mut s, "momentum_relaxation")["value"], json!(0.5));

    // undo takes a change back; Reset hands the value back to the solver
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(row(&mut s, "mesh_correction_passes")["value"], json!(1));
    let r = execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "momentum_relaxation"})).unwrap().json;
    assert_eq!((&r["value"], &r["auto"]), (&json!(0.6), &json!(true)), "{r}");
    assert!(serde_json::to_value(&s.case.solver).unwrap().get("numerics").is_none());

    // a run in time: momentum 0.9, no robust start; with SST the turbulence relaxation counts
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "k_omega_sst"})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}})).unwrap();
    let used = |s: &mut Session, f: &str| row(s, f)["used"].clone();
    assert_eq!(row(&mut s, "momentum_relaxation")["value"], json!(0.9));
    assert_eq!([used(&mut s, "turbulence_relaxation"), used(&mut s, "turbulence_convection"), used(&mut s, "time_order"), used(&mut s, "start_iterations")], [json!(true), json!(true), json!(true), json!(false)]);
    // an order by its label, as the panel's list gives it
    let r = set(&mut s, "time_order", json!("First order (Euler implicit)")).unwrap();
    assert_eq!((&r["value"], &r["value_label"], &r["locked"]), (&json!("first"), &json!("First order (Euler implicit)"), &json!(true)), "{r}");
    assert_eq!(s.case.solver.numerics.time_order, Some(fluidcraft_case::numerics::Order::First));

    // the lattice Boltzmann solver keeps its own numerics
    execute(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "trt"}})).unwrap();
    assert!(numerics(&mut s).is_empty());
    let e = set(&mut s, "momentum_relaxation", json!(0.5)).unwrap_err();
    assert!(e.contains("pressure-based finite-volume solver"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A run takes the numerics you set and says so; the automatic ones are the solver's own
/// numbers: setting every value to its automatic number gives the same run to the last digit.
#[test]
fn a_run_takes_the_numerics_you_set() {
    let base = std::env::temp_dir().join(format!("fluidcraft-numerics-run-{}", std::process::id()));
    let mut auto = steady_ball(&base.join("auto"), 4);
    let (a, notes) = run(&mut auto);
    assert!(!notes.to_string().contains("numerics you set"), "{notes}");

    let mut same = steady_ball(&base.join("same"), 4);
    for (field, v) in [
        ("momentum_convection", json!("second")),
        ("momentum_relaxation", json!(0.6)),
        ("pressure_relaxation", json!(1.0)),
        ("mesh_correction_passes", json!(1)),
        ("start_iterations", json!(60)),
    ] {
        set(&mut same, field, v).unwrap();
    }
    let (b, _) = run(&mut same);
    assert_eq!(a, b, "the automatic numbers are the solver's own");

    // first-order (upwind) convection of momentum is another run
    let mut upwind = steady_ball(&base.join("upwind"), 4);
    set(&mut upwind, "momentum_convection", json!("first")).unwrap();
    let (d, notes) = run(&mut upwind);
    assert!(notes.to_string().contains("numerics you set: Momentum convection First order (robust)"), "{notes}");
    assert_ne!(a, d, "upwind convection changes the iterations");

    let mut mine = steady_ball(&base.join("mine"), 4);
    set(&mut mine, "momentum_relaxation", json!(0.3)).unwrap();
    let (c, notes) = run(&mut mine);
    assert!(notes.to_string().contains("numerics you set: Momentum under-relaxation 0.3"), "{notes}");
    assert_ne!(a, c, "a lower momentum under-relaxation changes the iterations");
    std::fs::remove_dir_all(&base).ok();
}

/// In time the second-order time discretisation (BDF2) is automatic; first order (implicit
/// Euler) is another run from its second time step on (the first is first order either way).
#[test]
fn first_order_in_time_is_another_run() {
    let base = std::env::temp_dir().join(format!("fluidcraft-numerics-time-{}", std::process::id()));
    let in_time = |dir: &std::path::Path| {
        let mut s = steady_ball(dir, 3);
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar"})).unwrap();
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
        s
    };
    let mut bdf2 = in_time(&base.join("bdf2"));
    let (a, _) = run(&mut bdf2);
    let mut euler = in_time(&base.join("euler"));
    set(&mut euler, "time_order", json!("first")).unwrap();
    let (b, notes) = run(&mut euler);
    assert!(notes.to_string().contains("Time discretization First order (Euler implicit)"), "{notes}");
    assert_eq!(a.as_array().map(Vec::len), Some(3), "{a}");
    assert_eq!(a[0], b[0], "the first time step");
    assert_ne!(a, b, "first order in time is another run");
    std::fs::remove_dir_all(&base).ok();
}

/// Numerics changed while a run waits with its solution count from its next iteration when it
/// goes on, as an ordinary value.set: the iterations before stay as they were.
#[test]
fn numerics_changed_between_stretches_count_from_the_next_iteration() {
    let base = std::env::temp_dir().join(format!("fluidcraft-numerics-more-{}", std::process::id()));
    let mut whole = steady_ball(&base.join("whole"), 6);
    let (a, _) = run(&mut whole);
    let mut parts = steady_ball(&base.join("parts"), 3);
    run(&mut parts);
    let r = set(&mut parts, "momentum_relaxation", json!(0.3)).unwrap();
    assert!(r["takes_effect"].as_str().unwrap_or("").contains("run 1 takes it from its first iteration when Run or Step goes on"), "{r}");
    execute(&mut parts, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 6}})).unwrap();
    execute(&mut parts, "run.more", json!({})).unwrap();
    let st = execute(&mut parts, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["notes"].to_string().contains("numerics from iteration 4: Momentum under-relaxation 0.3"), "{}", st["notes"]);
    let b = execute(&mut parts, "results.get", json!({"samples": true, "max_rows": 5000})).unwrap().json["rows"].clone();
    let (a, b) = (a.as_array().unwrap(), b.as_array().unwrap());
    assert_eq!((a.len(), b.len()), (6, 6));
    assert_eq!(a[..3], b[..3], "the iterations before the change");
    assert_ne!(a[3..], b[3..], "the iterations after it");
    std::fs::remove_dir_all(&base).ok();
}

/// A running case takes changed numerics from its next iteration and says so.
#[test]
fn numerics_changed_while_a_run_goes_count_from_its_next_iteration() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-numerics-live-{}", std::process::id()));
    let mut s = steady_ball(&dir, 100_000);
    execute(&mut s, "run.start", json!({})).unwrap();
    let mut st = json!({});
    for _ in 0..200 {
        st = execute(&mut s, "run.status", json!({"wait_s": 10})).unwrap().json;
        if st["step"].as_u64().unwrap_or(0) >= 2 {
            break;
        }
    }
    assert_eq!(st["state"], "running", "{st}");
    let r = set(&mut s, "momentum_relaxation", json!(0.4)).unwrap();
    assert!(r["takes_effect"].as_str().unwrap_or("").contains("run 1 takes it from its next iteration"), "{r}");
    let mut told = false;
    for _ in 0..200 {
        st = execute(&mut s, "run.status", json!({"wait_s": 10})).unwrap().json;
        told = st["notes"].to_string().contains("Momentum under-relaxation 0.4");
        if told || st["state"] != "running" {
            break;
        }
    }
    execute(&mut s, "run.stop", json!({})).unwrap();
    assert!(told, "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// The expert linear-solver values are numerics values too: checked, locking once set, handed back by Reset.
#[test]
fn the_linear_solver_values_are_set_through_the_command_layer() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-numerics-linear-{}", std::process::id()));
    let mut s = steady_ball(&dir, 3);
    let r = set(&mut s, "pressure_tolerance", json!(0.001)).unwrap();
    assert_eq!((&r["value"], &r["locked"]), (&json!(0.001), &json!(true)), "{r}");
    set(&mut s, "momentum_max_iterations", json!(50)).unwrap();
    assert_eq!(serde_json::to_value(&s.case.solver).unwrap()["numerics"], json!({"pressure_tolerance": 0.001, "momentum_max_iterations": 50}));
    assert!(set(&mut s, "pressure_tolerance", json!(2)).is_err());
    assert!(set(&mut s, "momentum_max_iterations", json!(0)).is_err());
    execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "pressure_tolerance"})).unwrap();
    assert_eq!(row(&mut s, "pressure_tolerance")["value"], json!(0.01));
    assert_eq!(row(&mut s, "pressure_tolerance")["auto"], json!(true));
}

/// CPU threads are a value of the solver: automatic (all the cores) until set, checked, reset.
/// A job takes its own number, checked too.
#[test]
fn cpu_threads_are_a_solver_value() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-numerics-threads-{}", std::process::id()));
    let mut s = steady_ball(&dir, 3);
    let list = execute(&mut s, "value.list", json!({})).unwrap().json;
    let t = list["values"].as_array().unwrap().iter().find(|r| r["node"] == "solvers/solver" && r["field"] == "threads").cloned().expect("a threads row");
    assert_eq!(t["auto"], true, "{t}");
    let r = set(&mut s, "threads", json!(2)).unwrap();
    assert_eq!((&r["value"], &r["locked"]), (&json!(2), &json!(true)), "{r}");
    assert!(set(&mut s, "threads", json!(0)).is_err());
    assert!(set(&mut s, "threads", json!(1.5)).is_err());
    execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "threads"})).unwrap();
    assert!(serde_json::to_value(&s.case.solver).unwrap().get("numerics").is_none());
    let e = execute(&mut s, "job.submit", json!({"threads": 0})).unwrap_err();
    assert!(e.message.contains("threads"), "{}", e.message);
    // a run on two threads still finishes
    set(&mut s, "threads", json!(2)).unwrap();
    let (_, notes) = run(&mut s);
    assert!(notes.to_string().contains("2 CPU thread"), "{notes}");
}

/// Equations can be frozen with `value.set` on the solver's `frozen`: the ones the run has, never
/// all of them, with the reason when refused; the case file keeps only what is frozen.
#[test]
fn equations_are_frozen_with_value_set_and_not_all_of_them() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-numerics-frozen-{}", std::process::id()));
    let mut s = steady_ball(&dir, 3);
    let get = |s: &mut Session| execute(s, "value.explain", json!({"node": "solvers/solver", "field": "frozen"})).unwrap().json;
    let g = get(&mut s);
    assert_eq!((g["value"].clone(), g["auto"].clone()), (json!([]), json!(true)), "{g}");
    assert_eq!(g["equations"], json!([{"id": "flow", "label": "Flow", "frozen": false}]));
    // a laminar run without heat has only its flow: freezing it leaves nothing to solve
    let e = set(&mut s, "frozen", json!(["flow"])).unwrap_err();
    assert!(e.contains("nothing to solve"), "{e}");
    let e = set(&mut s, "frozen", json!(["turbulence"])).unwrap_err();
    assert!(e.contains("no RANS turbulence model"), "{e}");
    assert!(set(&mut s, "frozen", json!(["heat"])).unwrap_err().contains("not an equation"));
    assert!(s.case.solver.numerics.frozen.is_empty());
    // with a turbulence model the turbulence can be frozen alone, as a list or as words
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "k_omega_sst"})).unwrap();
    set(&mut s, "frozen", json!("Turbulence")).unwrap();
    let g = get(&mut s);
    assert_eq!((g["value"].clone(), g["locked"].clone()), (json!(["turbulence"]), json!(true)), "{g}");
    assert!(s.case.to_toml().unwrap().contains("frozen = [\"turbulence\"]"));
    let e = set(&mut s, "frozen", json!(["flow", "turbulence"])).unwrap_err();
    assert!(e.contains("nothing to solve"), "{e}");
    assert_eq!(s.case.solver.numerics.frozen.len(), 1, "a refused setting changes nothing");
    // value.list has the row, reset solves everything again, undo brings it back
    let l = execute(&mut s, "value.list", json!({})).unwrap().json;
    assert!(l["values"].as_array().unwrap().iter().any(|r| r["field"] == "frozen"));
    execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "frozen"})).unwrap();
    assert!(s.case.solver.numerics.frozen.is_empty());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.solver.numerics.frozen.len(), 1);
    std::fs::remove_dir_all(&dir).ok();
}
