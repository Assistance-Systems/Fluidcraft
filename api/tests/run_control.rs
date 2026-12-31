// SPDX-License-Identifier: AGPL-3.0-or-later
//! Run control of finite-volume runs through the commands: the rules a run stops at are
//! stopping criteria you can see and change (a residual limit and maximum steps for steady
//! runs), and criteria a kind of run does not use say so.

use fluidcraft::case::{converged_default, Basis, RunKind, StopKind};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A laminar steady finite-volume case around a ball on an 8 × 4 × 4 block mesh, results in
/// `dir`.
fn steady_ball(dir: &std::path::Path) -> Session {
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
    s
}

fn names(s: &Session) -> Vec<String> {
    s.case.stopping.iter().map(|c| c.name.clone()).collect()
}

fn finish(s: &mut Session) -> Value {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    st
}

/// A steady case gets a residual limit and maximum steps when its solver is set; the run
/// stops at the residual limit with that criterion's name, and the residuals it ends with are
/// below the limit.
#[test]
fn a_steady_run_stops_at_its_residual_limit() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-residual-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    assert_eq!(names(&s), ["Flow-throughs", "Residual limit", "Maximum steps"]);
    let unused =
        |check: &Value| -> Vec<Value> { check["issues"].as_array().unwrap().iter().filter(|i| i["rule"] == "stopping.not_applicable").map(|i| i["node"].clone()).collect() };
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(unused(&check), Vec::<Value>::new(), "nobody asked for the flow-throughs that every case has from its start");
    execute(&mut s, "case.set", json!({"flow_throughs": 5.0})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(unused(&check), ["stopping/Flow-throughs"], "{check}");
    assert_eq!(check["status"]["stopping"], "ok", "a tip, not a warning: {check}");

    // a limit this coarse case reaches in a few iterations
    let limit = 0.05;
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Residual limit", "object": {"name": "Residual limit", "type": "residual", "below": limit}})).unwrap();
    let st = finish(&mut s);
    assert_eq!(st["reason"], "Residual limit", "{st}");
    let step = st["step"].as_u64().unwrap();
    assert!(step > 1 && step < 2000, "{st}");
    let last = st["residuals"]["values"].as_object().unwrap();
    assert!(last.values().all(|v| v.as_f64().unwrap() < limit), "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// Steady runs count iterations: a physical time does not stop them (it stopped them after
/// one iteration), maximum steps does; a residual limit of one equation watches that one.
#[test]
fn a_steady_run_does_not_use_time_limits() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-time-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Half a second", "type": "physical_time", "seconds": 0.5}})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 4}})).unwrap();
    // without a name a criterion takes its kind's; this one watches the continuity residual
    let r = execute(&mut s, "stopping.add", json!({"criterion": {"type": "residual", "equations": ["continuity"], "below": 1e-12}})).unwrap().json;
    assert_eq!(r["touched"]["name"], "Residual limit 2", "{r}");
    let st = finish(&mut s);
    assert_eq!(st["reason"], "Maximum steps", "{st}");
    assert_eq!(st["step"], 4, "{st}");
    assert_eq!(st["step_limit"], 4, "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A finite-volume run tells how it goes as STAR-CCM+ and Fluent do, not in a lattice's MLUPS:
/// the wall-clock time per iteration and the memory of its process; a steady one counts
/// iterations, with no simulated time.
#[test]
fn a_steady_run_tells_its_iterations_time_per_iteration_and_memory() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-status-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 3}})).unwrap();
    let st = finish(&mut s);
    assert_eq!((&st["step"], &st["steps_are"]), (&json!(3), &json!("iterations")), "{st}");
    assert!(st["simulated_time_s"].is_null() && st["mlups"].is_null() && st["time_step_s"].is_null(), "{st}");
    assert!(st["seconds_per_step"].as_f64().is_some_and(|x| x > 0.0 && x < 60.0), "{st}");
    if cfg!(target_os = "linux") {
        assert!(st["memory_bytes"].as_u64().is_some_and(|b| b > 1_000_000), "{st}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// Without maximum steps (or a wall-clock limit) a steady run stops at a safety limit: the case
/// check says so with a fix that adds maximum steps, and the run says so when it starts.
#[test]
fn a_steady_run_without_a_limit_is_told_about_the_safety_limit() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-cap-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Maximum steps"})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    let w = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "stopping.no_limit").unwrap_or_else(|| panic!("{check}")).clone();
    assert!(w["message"].as_str().unwrap().contains("2000"), "{w}");
    assert_eq!(w["fix"]["label"], "Also stop after 2000 iterations", "{w}");
    assert_eq!(check["status"]["stopping"], "warning");
    // the run tells it too, and has the safety limit as its step limit (stopped here at once)
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.stop", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({})).unwrap().json;
    assert!(st["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("stops after 2000 at the latest")), "{st}");
    assert_eq!(st["step_limit"], 2000, "{st}");
    // the fix adds the criterion
    execute(&mut s, w["fix"]["command"].as_str().unwrap(), w["fix"]["params"].clone()).unwrap();
    assert!(names(&s).contains(&"Maximum steps".to_string()), "{:?}", names(&s));
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(!check["issues"].as_array().unwrap().iter().any(|i| i["rule"] == "stopping.no_limit"), "{check}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A case file from before the steady rules were criteria: opening it adds them and says so in
/// the notes; saving and opening it again adds nothing.
#[test]
fn an_old_steady_case_file_shows_its_hidden_rules_when_opened() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-old-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    // as it was saved before: the tunnel's flow-throughs only, and no mark
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Maximum steps"})).unwrap();
    let path = dir.join("old.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": path})).unwrap();
    let text = std::fs::read_to_string(&path).unwrap().replace("criteria_shown = true\n", "");
    std::fs::write(&path, text).unwrap();

    let mut t = Session::default();
    let r = execute(&mut t, "case.open", json!({"path": path})).unwrap().json;
    let notes: Vec<&str> = r["notes"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
    assert!(notes.iter().any(|n| n.contains("\"Residual limit\" (every residual below 1e-5)") && n.contains("\"Maximum steps\" (2000 steps)")), "{notes:?}");
    assert_eq!(names(&t), ["Flow-throughs", "Residual limit", "Maximum steps"]);
    execute(&mut t, "case.save", json!({})).unwrap();
    let mut u = Session::default();
    let r = execute(&mut u, "case.open", json!({"path": path})).unwrap().json;
    assert!(r["notes"].as_array().unwrap().is_empty(), "{r}");
    assert_eq!(names(&u), ["Flow-throughs", "Residual limit", "Maximum steps"]);
    std::fs::remove_dir_all(&dir).ok();
}

/// "Stop when converged" on a steady run judges the report over iterations, every one sampled:
/// added without a window it takes the steady default (within 0.2 % over 100 iterations, from
/// iteration 200); the run stops once the report has stayed within its window.
#[test]
fn a_steady_run_stops_when_its_report_has_converged_over_iterations() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-converged-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    let r = execute(&mut s, "stopping.add", json!({"criterion": {"type": "asymptotic", "report": "Drag coefficient"}})).unwrap().json;
    let name = r["touched"]["name"].as_str().unwrap().to_string();
    assert_eq!(s.case.stopping.by_name(&name).unwrap().kind, converged_default("Drag coefficient", RunKind::Steady, None), "{r}");
    // judged sooner for this small case, on the drag alone
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    let c = json!({"name": name, "type": "asymptotic", "report": "Drag coefficient", "window": 20, "start": 30, "tolerance": 0.001, "relative": true, "basis": "iterations"});
    execute(&mut s, "object.set", json!({"kind": "stop", "name": name, "object": c})).unwrap();
    let st = finish(&mut s);
    assert_eq!(st["reason"], name.as_str(), "{st}");
    let step = st["step"].as_u64().unwrap();
    assert!((30..2000).contains(&step), "{st}");
    // a sample every iteration; the last 21 (the window) within 0.1 % of their mean
    let g = execute(&mut s, "results.get", json!({"samples": true, "max_rows": 5000})).unwrap().json;
    let rows = g["rows"].as_array().unwrap();
    assert_eq!(rows.len() as u64, step, "{}", g["columns"]);
    let col = g["columns"].as_array().unwrap().iter().position(|c| c.as_str().is_some_and(|c| c.starts_with("Cd "))).unwrap_or_else(|| panic!("{}", g["columns"]));
    let cd: Vec<f64> = rows[rows.len() - 21..].iter().map(|r| r[col].as_f64().unwrap()).collect();
    let mean = cd.iter().sum::<f64>() / cd.len() as f64;
    let (lo, hi) = cd.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(*v), b.max(*v)));
    assert!((hi - lo) <= 0.001 * mean.abs() + 1e-12, "{cd:?}");
    std::fs::remove_dir_all(&dir).ok();
}

/// On a finite-volume run in time a convergence criterion added without a window judges the
/// report over half a flow-through of the domain made around the part, after the first one.
#[test]
fn a_converged_criterion_in_time_takes_half_a_flow_through() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-pass-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"})).unwrap();
    let r = execute(&mut s, "stopping.add", json!({"criterion": {"type": "asymptotic", "report": "Drag coefficient"}})).unwrap().json;
    // the ball, about 1 m across, in a domain about 8 m long, at 1 m/s
    let (_, pass) = s.timing().expect("a run in time");
    assert!((pass - 8.0).abs() < 0.5, "{pass}");
    let StopKind::Asymptotic { window, start, tolerance, relative, basis, .. } = s.case.stopping.by_name(r["touched"]["name"].as_str().unwrap()).unwrap().kind.clone() else {
        panic!("{r}")
    };
    assert_eq!((tolerance, relative, basis), (0.01, true, Basis::Time));
    assert!((window / (0.5 * pass) - 1.0).abs() < 0.05 && (start / pass - 1.0).abs() < 0.05, "{window} {start} of {pass}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A finite-volume run in time without a time step of yours picks Courant number 1 on its
/// cell smallest along the flow (it took 1 ms whatever the mesh), keeps it as the physics'
/// automatic time step with its rule and inputs, and tells the Courant numbers of its steps.
/// Adaptive time steps you choose follow those; an LES takes its own rule, far-field noise a
/// step short enough for its highest frequency.
#[test]
fn a_run_in_time_picks_its_time_step_from_the_mesh() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-dt-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Three steps", "type": "steps", "steps": 3}})).unwrap();
    let explain = |s: &mut Session, field: &str| execute(s, "value.explain", json!({"node": "physics/Fluid", "field": field})).unwrap().json;
    assert_eq!(explain(&mut s, "time_step")["value"], 0.0, "not chosen before a run");
    let st = finish(&mut s);
    assert_eq!(st["step"], 3, "{st}");
    // the block's cells are about 1 m along X, the inflow 1 m/s
    let dt = st["time_step_s"].as_f64().unwrap();
    assert!((dt - 1.0).abs() < 0.05, "{st}");
    assert!(st["mlups"].is_null(), "a lattice speed: {st}");
    assert_eq!(st["steps_are"], "time steps", "{st}");
    assert!(st["simulated_time_s"].as_f64().is_some_and(|t| (t - 3.0 * dt).abs() < 1e-9 * dt.max(1.0)), "{st}");
    assert!(st["seconds_per_step"].as_f64().is_some_and(|x| x > 0.0), "{st}");
    let (max, mean) = (st["courant_max"].as_f64().unwrap(), st["courant_mean"].as_f64().unwrap());
    assert!(max > 0.0 && mean > 0.0 && mean <= max, "{st}");
    let e = explain(&mut s, "time_step");
    assert_eq!((e["auto"].as_bool(), e["value"].as_f64()), (Some(true), Some(dt)), "{e}");
    let why = e["explain"].as_str().unwrap();
    assert!(why.contains("Courant number 1 on the cell smallest along the flow") && why.contains("smallest cell along the flow = 1.0") && why.contains("= 1 m/s"), "{why}");
    assert!(s.run_is_current(), "the run's own choice keeps it the run of the setup");

    // adaptive time steps you choose, by their kind's name and then one of their values
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_stepping", "value": "Adaptive (Courant)"})).unwrap();
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_stepping", "value": {"target_max_courant": 1.0}})).unwrap();
    let ts = explain(&mut s, "time_stepping");
    assert_eq!(ts["locked"], true, "{ts}");
    assert_eq!(ts["value"], json!({"type": "adaptive", "target_mean_courant": 0.5, "target_max_courant": 1.0, "min_dt": 0.0, "max_dt": 0.0, "max_change_factor": 1.2, "max_alpha_substeps": 1}), "{ts}");
    let st = finish(&mut s);
    assert!(st["summary"].as_str().unwrap().contains("adaptive time step, first"), "{st}");
    let last = st["time_step_s"].as_f64().unwrap();
    assert!((last - dt).abs() > 1e-3 * dt, "the step follows the Courant numbers: {st}");

    // an LES steps by its own rule: Courant number ½ on its smallest cell (the cube root of
    // its volume)
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "time_stepping"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "les"})).unwrap();
    let st = finish(&mut s);
    let les = st["time_step_s"].as_f64().unwrap();
    assert!((les - 0.5).abs() < 0.05, "{st}");
    let e = explain(&mut s, "time_step");
    assert_eq!(e["value"].as_f64(), Some(les), "{e}");
    assert!(e["explain"].as_str().unwrap().contains("an LES steps at its own Courant number"), "{e}");

    // far-field noise up to 5 Hz: the automatic time step resolves it, 20 time steps a period
    // (0.01 s), and the advice already counts on that, not on the step the LES picked
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "acoustics.source", json!({"name": "Sphere", "source": {"type": "sphere", "center": [0.0, 0.0, 0.0], "radius": 1.0}})).unwrap();
    execute(&mut s, "acoustics.set", json!({"acoustics": {"max_frequency": 5.0}})).unwrap();
    let advice = execute(&mut s, "advice.list", json!({})).unwrap().json;
    assert!(!advice["advice"].as_array().unwrap().iter().any(|i| i["rule"] == "bp.acoustics.time_step"), "{advice}");
    let st = finish(&mut s);
    assert!((st["time_step_s"].as_f64().unwrap() - 0.01).abs() < 1e-12, "{st}");
    let e = explain(&mut s, "time_step");
    let why = e["explain"].as_str().unwrap();
    assert!(why.contains("far-field noise's highest frequency") && why.contains("= 5 Hz"), "{why}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A sliding mesh's automatic time step turns its fastest rotor 1° (as the physics shows it
/// before a run), not Courant number 1 on the flow; an LES keeps its own step when that is the
/// shorter, and far-field noise takes a shorter one when it needs it.
#[test]
fn a_sliding_rotor_sets_the_automatic_time_step() {
    use fluidcraft_api::fv::automatic_time_step;
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-sliding-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"})).unwrap();
    let shape = json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.8, "length": 0.4});
    let rotor = json!({"type": "rotating", "rpm": 300.0, "mode": "sliding_mesh"});
    execute(&mut s, "zone.add", json!({"region": "Tunnel", "zone": {"name": "Rotor", "shape": shape, "model": rotor}})).unwrap();
    // the cells along the flow are about 1 m and the flow 1 m/s: Courant number 1 would take 1 s
    let step = |s: &Session, own: Option<f64>| automatic_time_step(&s.case.setup, s.case.setup.physics.by_name("Fluid").unwrap(), own, Some(1.0)).unwrap();
    let dt = step(&s, None);
    assert!((dt.value - 1.0 / 1800.0).abs() < 1e-15, "300 rpm turns 1° in 1/1800 s: {dt:?}");
    assert_eq!(dt, s.case.setup.physics.by_name("Fluid").unwrap().time_step, "as the physics shows it");
    // an LES: its own step when shorter (the solver gives the shorter of both), else the rotor's
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "les"})).unwrap();
    let les = step(&s, Some(1e-4));
    assert!(les.value == 1e-4 && les.explain("time step").contains("an LES steps at its own Courant number"), "{les:?}");
    let turn = step(&s, Some(1.0 / 1800.0));
    assert!(turn.explain("time step").contains("1° per time step"), "{turn:?}");
    // far-field noise up to 1 kHz: 5e-5 s, shorter than the rotor's step
    execute(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "acoustics.source", json!({"name": "Sphere", "source": {"type": "sphere", "center": [0.0, 0.0, 0.0], "radius": 1.0}})).unwrap();
    execute(&mut s, "acoustics.set", json!({"acoustics": {"max_frequency": 1000.0}})).unwrap();
    let noise = step(&s, None);
    assert!((noise.value - 5e-5).abs() < 1e-15 && noise.explain("time step").contains("far-field noise"), "{noise:?}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A finite-volume case in time shows the rules its time steps end at as criteria: at most 20
/// inner iterations, or residuals below 1e-5. A maximum you lower holds every time step to it,
/// `run.status` tells how many inner iterations each took, and when every step runs out of
/// them the advice says the time step is too large; a loose residual limit ends them early.
#[test]
fn time_steps_end_at_their_inner_iteration_criteria() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-control-inner-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"})).unwrap();
    assert_eq!(names(&s), ["Flow-throughs", "Maximum inner iterations", "Inner residuals below"]);
    let set = |s: &mut Session, name: &str, object: Value| {
        let mut o = object;
        o["name"] = json!(name);
        execute(s, "object.set", json!({"kind": "stop", "name": name, "object": o})).unwrap();
    };
    set(&mut s, "Maximum inner iterations", json!({"type": "max_inner_iterations", "iterations": 3}));
    set(&mut s, "Inner residuals below", json!({"type": "inner_residuals", "below": 1e-30}));
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Six steps", "type": "steps", "steps": 6}})).unwrap();
    let st = finish(&mut s);
    assert_eq!(st["step"], 6, "{st}");
    assert_eq!((&st["inner_iterations"], &st["max_inner_iterations"], &st["time_steps_at_max_inner_iterations"]), (&json!(3), &json!(3), &json!(6)), "{st}");
    let rules = |s: &mut Session| {
        let check = execute(s, "case.check", json!({})).unwrap().json;
        check["issues"].as_array().unwrap().iter().map(|i| i["rule"].as_str().unwrap_or("").to_string()).collect::<Vec<_>>()
    };
    assert!(rules(&mut s).contains(&"bp.convergence.inner_iterations".to_string()), "{:?}", rules(&mut s));
    // a limit every step's first inner iteration is below
    set(&mut s, "Inner residuals below", json!({"type": "inner_residuals", "below": 1e3}));
    let st = finish(&mut s);
    assert_eq!((&st["inner_iterations"], &st["time_steps_at_max_inner_iterations"]), (&json!(1), &json!(0)), "{st}");
    assert!(!rules(&mut s).contains(&"bp.convergence.inner_iterations".to_string()));
    std::fs::remove_dir_all(&dir).ok();
}
