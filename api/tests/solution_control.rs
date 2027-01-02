// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solution control as in STAR-CCM+, through the commands: a run that has ended keeps its
//! solution in memory, Run goes on with it (run.more) until the stopping criteria say so, Step
//! (run.step) runs a few steps whatever they say, and both count on in the same result folder.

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
    // the iterations alone end these runs
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    max_steps(&mut s, steps);
    s
}

fn max_steps(s: &mut Session, steps: usize) {
    execute(s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": steps}})).unwrap();
}

/// Wait for the run to end; its status.
fn until_end(s: &mut Session) -> Value {
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" || st["state"] == "stopped", "{st}");
    st
}

fn samples(s: &mut Session) -> Value {
    execute(s, "results.get", json!({"samples": true, "max_rows": 5000})).unwrap().json
}

/// Run goes on with the solution of a run that has ended, in the same result folder, counting
/// on from its last iteration; Maximum steps counts them all, so a run that stopped there goes
/// on only once it is raised. Step runs its iterations whatever the criteria say.
#[test]
fn run_and_step_go_on_with_the_solution_in_the_same_run() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-solution-more-{}", std::process::id()));
    let mut s = steady_ball(&dir, 3);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"], &st["can_go_on"]), (&json!(3), &json!("Maximum steps"), &json!(true)), "{st}");

    // Maximum steps is a total: met already, so Run says so and does nothing
    let e = execute(&mut s, "run.more", json!({})).unwrap_err();
    assert!(e.message.contains("\"Maximum steps\" is met already") && e.message.contains("run.step"), "{e}");
    assert_eq!(fluidcraft_api::run::met_in(&e.message), Some("Maximum steps"), "Studio asks what to do instead");
    assert_eq!(execute(&mut s, "run.status", json!({})).unwrap().json["state"], "finished");

    // raised, the run goes on to it
    max_steps(&mut s, 5);
    let r = execute(&mut s, "run.more", json!({})).unwrap().json;
    assert_eq!((&r["from_step"], &r["step_limit"], &r["run"]), (&json!(3), &json!(5), &json!(1)), "{r}");
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"], &st["went_on_from_step"]), (&json!(5), &json!("Maximum steps"), &json!(3)), "{st}");

    // Step: two iterations past Maximum steps
    let r = execute(&mut s, "run.step", json!({"n": 2})).unwrap().json;
    assert_eq!((&r["initialized"], &r["from_step"]), (&json!(false), &json!(5)), "{r}");
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(7), &json!("Step: 2 iterations done")), "{st}");

    // run.more with steps: at most that many more
    max_steps(&mut s, 100);
    execute(&mut s, "run.more", json!({"steps": 2})).unwrap();
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(9), &json!("2 more iterations done")), "{st}");

    // all in one run folder, a sample per iteration
    let list = execute(&mut s, "results.list", json!({})).unwrap().json;
    assert_eq!(list["runs"].as_array().map(Vec::len), Some(1), "{list}");
    let g = samples(&mut s);
    let steps: Vec<u64> = g["rows"].as_array().unwrap().iter().map(|r| r[0].as_f64().unwrap() as u64).collect();
    assert_eq!(steps, (1..=9).collect::<Vec<u64>>(), "{g}");
    assert_eq!((&g["manifest"]["state"], &g["manifest"]["steps"]), (&json!("finished"), &json!(9)), "{}", g["manifest"]);
    std::fs::remove_dir_all(&dir).ok();
}

/// A run that goes on in memory gives the same numbers as one that never stopped.
#[test]
fn a_run_that_goes_on_gives_the_same_numbers_as_one_that_did_not_stop() {
    let base = std::env::temp_dir().join(format!("fluidcraft-solution-same-{}", std::process::id()));
    let mut a = steady_ball(&base.join("a"), 6);
    execute(&mut a, "run.start", json!({})).unwrap();
    until_end(&mut a);
    let ga = samples(&mut a);

    let mut b = steady_ball(&base.join("b"), 3);
    execute(&mut b, "run.start", json!({})).unwrap();
    until_end(&mut b);
    max_steps(&mut b, 6);
    execute(&mut b, "run.more", json!({})).unwrap();
    until_end(&mut b);
    let gb = samples(&mut b);
    assert_eq!(ga["rows"], gb["rows"], "the forces of every iteration");
    std::fs::remove_dir_all(&base).ok();
}

/// Step on a case without a solution initializes it and runs its steps as a new run; the Step
/// count is a solver value (value.set), one unless set.
#[test]
fn step_initializes_a_case_without_a_solution() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-solution-step-{}", std::process::id()));
    let mut s = steady_ball(&dir, 2000);
    let row = execute(&mut s, "value.explain", json!({"node": "solvers/solver", "field": "step_size"})).unwrap().json;
    assert_eq!((&row["value"], &row["auto"]), (&json!(1), &json!(true)), "{row}");
    let r = execute(&mut s, "run.step", json!({})).unwrap().json;
    assert_eq!((&r["initialized"], &r["steps"], &r["run"]), (&json!(true), &json!(1), &json!(1)), "{r}");
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(1), &json!("Step: 1 iteration done")), "{st}");

    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "step_size", "value": 3})).unwrap();
    assert!(execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json["values"].as_array().unwrap().iter().any(|v| v["field"] == "step_size" && v["value"] == 3));
    assert!(execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "step_size", "value": 0})).is_err());
    execute(&mut s, "run.step", json!({})).unwrap();
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(4), &json!("Step: 3 iterations done")), "{st}");
    execute(&mut s, "value.reset", json!({"node": "solvers/solver", "field": "step_size"})).unwrap();
    assert_eq!(s.case.solver.step_size(), 1);
    std::fs::remove_dir_all(&dir).ok();
}

/// A solution goes on only with the case it was made from: a changed setup is named, and
/// Step then starts a new run from the initial conditions.
#[test]
fn a_changed_setup_needs_a_new_run() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-solution-changed-{}", std::process::id()));
    let mut s = steady_ball(&dir, 2);
    execute(&mut s, "run.start", json!({})).unwrap();
    until_end(&mut s);
    max_steps(&mut s, 4);
    // changes to criteria, reports and plots are fine
    execute(&mut s, "report.add", json!({"report": {"name": "Lift", "type": "force", "direction": [0.0, 0.0, 1.0]}})).unwrap();
    assert!(s.solution_outdated().is_none(), "{:?}", s.solution_outdated());
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": true}})).unwrap();
    let e = execute(&mut s, "run.more", json!({})).unwrap_err();
    assert!(e.message.contains("the setup") && e.message.contains("changed since run 1") && e.message.contains("run.clear"), "{e}");
    let r = execute(&mut s, "run.step", json!({"n": 1})).unwrap().json;
    assert_eq!((&r["initialized"], &r["run"]), (&json!(true), &json!(2)), "{r}");
    assert!(r["note"].as_str().unwrap().contains("a new run starts from the initial conditions"), "{r}");
    let st = until_end(&mut s);
    assert_eq!(st["step"], 1, "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A lattice Boltzmann run goes on in time too, in the same result folder.
#[test]
fn a_lattice_run_goes_on_with_its_solution() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-solution-lbm-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.1, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let first = until_end(&mut s);
    let n = first["step"].as_u64().unwrap();
    assert!(n > 0, "{first}");
    assert!(execute(&mut s, "run.more", json!({})).unwrap_err().message.contains("\"Flow-throughs\" is met already"));
    execute(&mut s, "case.set", json!({"flow_throughs": 0.2})).unwrap();
    let r = execute(&mut s, "run.more", json!({})).unwrap().json;
    assert_eq!(r["from_step"].as_u64(), Some(n), "{r}");
    let st = until_end(&mut s);
    let m = st["step"].as_u64().unwrap();
    assert!(m > n + n / 2, "{st}");
    assert_eq!(st["reason"], "Flow-throughs", "{st}");
    execute(&mut s, "run.step", json!({"n": 5})).unwrap();
    let st = until_end(&mut s);
    assert_eq!(st["step"].as_u64(), Some(m + 5), "{st}");
    let g = samples(&mut s);
    assert_eq!(g["manifest"]["steps"].as_u64(), Some(m + 5), "{}", g["manifest"]);
    assert_eq!(execute(&mut s, "results.list", json!({})).unwrap().json["runs"].as_array().map(Vec::len), Some(1));
    std::fs::remove_dir_all(&dir).ok();
}

/// A stop can come while a run is on its way to its end, or writes its files there: it has nothing
/// left to stop then, and the run keeps its solution.
#[test]
fn a_stop_that_comes_as_a_run_ends_leaves_its_solution() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-solution-late-stop-{}", std::process::id()));
    for lattice in [false, true] {
        let mut s = steady_ball(&dir, 1_000_000);
        if lattice {
            execute(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "trt", "gpu": false}})).unwrap();
            execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 1000, "device": "cpu"})).unwrap();
        }
        execute(&mut s, "run.start", json!({})).unwrap();
        while execute(&mut s, "run.status", json!({"wait_s": 1})).unwrap().json["step"].as_u64().unwrap_or(0) == 0 {}
        // the first ends the run, and the second is there before the run has come to its end
        let run = s.run.as_ref().unwrap();
        (0..2).for_each(|_| run.request(fluidcraft_api::run::RunRequest::Stop));
        let st = until_end(&mut s);
        let n = st["step"].as_u64().unwrap();
        assert!(st["state"] == "stopped" && n > 0, "{st}");
        let r = execute(&mut s, "run.step", json!({"n": 2})).unwrap().json;
        assert_eq!((&r["initialized"], r["from_step"].as_u64()), (&json!(false), Some(n)), "{r}");
        assert_eq!(until_end(&mut s)["step"].as_u64(), Some(n + 2));
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// Clear solution: the flow goes with its history, so the next run starts afresh as a new run,
/// and the run's folder stays; the history alone goes and the run goes on with its flow.
#[test]
fn clear_solution_forgets_the_flow_or_only_its_history() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-solution-clear-{}", std::process::id()));
    let mut s = steady_ball(&dir, 3);
    assert!(execute(&mut s, "run.clear", json!({})).unwrap_err().message.contains("no solution to clear"));
    execute(&mut s, "run.start", json!({})).unwrap();
    until_end(&mut s);
    assert!(execute(&mut s, "report.get", json!({})).is_ok());

    // the fields without their history: refused
    let e = execute(&mut s, "run.clear", json!({"history": false})).unwrap_err();
    assert!(e.message.contains("goes with the flow"), "{e}");
    assert!(execute(&mut s, "run.clear", json!({"fields": false, "history": false})).unwrap_err().message.contains("nothing to clear"));

    // the history only: the plots start again and the run goes on with its flow from its step
    let r = execute(&mut s, "run.clear", json!({"fields": false})).unwrap().json;
    assert_eq!((&r["run"], &r["cleared"]["fields"]), (&json!(1), &json!(false)), "{r}");
    let g = execute(&mut s, "report.get", json!({})).unwrap().json;
    assert_eq!((&g["step"], &g["reports"]["Drag force"]["samples"], &g["reports"]["Drag force"]["latest"]), (&json!(null), &json!(0), &json!(null)), "{g}");
    assert_eq!(execute(&mut s, "run.status", json!({})).unwrap().json["can_go_on"], true);
    execute(&mut s, "run.step", json!({"n": 2})).unwrap();
    let st = until_end(&mut s);
    assert_eq!(st["step"], 5, "{st}");
    assert_eq!(execute(&mut s, "report.get", json!({})).unwrap().json["step"], 5);

    // everything: no solution to go on with, its folder stays, and Step starts run 2
    let folder = s.run_dir.clone().unwrap();
    let r = execute(&mut s, "run.clear", json!({})).unwrap().json;
    assert_eq!(r["folder_kept"], json!(folder), "{r}");
    assert!(folder.join("run.json").is_file());
    assert!(!s.live_solution());
    assert!(execute(&mut s, "run.more", json!({})).unwrap_err().message.contains("no solution to go on with"));
    let r = execute(&mut s, "run.step", json!({"n": 1})).unwrap().json;
    assert_eq!((&r["initialized"], &r["run"]), (&json!(true), &json!(2)), "{r}");
    assert_eq!(until_end(&mut s)["step"], 1);
    std::fs::remove_dir_all(&dir).ok();
}

/// Initialize sets the solution up at iteration 0 without running it, and Run goes on from there
/// as the same run, with the numbers of a run started at once. How the flow starts is an
/// automatic value of the physics: potential flow for a steady run, the starting velocity in time.
#[test]
fn initialize_sets_up_the_solution_and_run_goes_on_from_it() {
    let base = std::env::temp_dir().join(format!("fluidcraft-solution-init-{}", std::process::id()));
    // (from half the speed that comes in: an even flow at the full speed is the potential flow of this straight tunnel)
    let slow = |tag: &str| {
        let mut s = steady_ball(&base.join(tag), 3);
        execute(&mut s, "initial.set", json!({"physics": "Fluid", "initial": {"type": "uniform", "velocity": [0.5, 0.0, 0.0]}})).unwrap();
        s
    };
    let mut s = slow("a");
    let row = execute(&mut s, "value.explain", json!({"node": "physics/Fluid", "field": "start"})).unwrap().json;
    assert_eq!((&row["value"], &row["auto"]), (&json!("potential_flow"), &json!(true)), "{row}");
    assert!(row["explain"].as_str().unwrap().contains("potential flow"), "{row}");

    let r = execute(&mut s, "run.initialize", json!({})).unwrap().json;
    assert_eq!(r["run"], 1, "{r}");
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"], &st["can_go_on"]), (&json!(0), &json!("initialised"), &json!(true)), "{st}");
    assert!(execute(&mut s, "run.initialize", json!({})).unwrap_err().message.contains("clear it first"));
    let r = execute(&mut s, "run.more", json!({})).unwrap().json;
    assert_eq!((&r["from_step"], &r["run"]), (&json!(0), &json!(1)), "{r}");
    let st = until_end(&mut s);
    assert_eq!((&st["step"], &st["reason"]), (&json!(3), &json!("Maximum steps")), "{st}");
    let initialized = samples(&mut s);

    let mut b = slow("b");
    execute(&mut b, "run.start", json!({})).unwrap();
    until_end(&mut b);
    assert_eq!(initialized["rows"], samples(&mut b)["rows"], "the forces of every iteration");

    // the uniform start, chosen: other numbers; in time the uniform start is the automatic one
    execute(&mut b, "value.set", json!({"node": "physics/Fluid", "field": "start", "value": "Uniform velocity"})).unwrap();
    assert_eq!(b.case.setup.physics.0[0].flow_start(), fluidcraft_case::setup::FlowStart::UniformVelocity);
    execute(&mut b, "run.start", json!({})).unwrap();
    until_end(&mut b);
    assert_ne!(initialized["rows"], samples(&mut b)["rows"]);
    execute(&mut b, "value.reset", json!({"node": "physics/Fluid", "field": "start"})).unwrap();
    execute(&mut b, "physics.set", json!({"name": "Fluid", "time": "transient"})).unwrap();
    let row = execute(&mut b, "value.explain", json!({"node": "physics/Fluid", "field": "start"})).unwrap().json;
    assert_eq!((&row["value"], &row["auto"]), (&json!("uniform_velocity"), &json!(true)), "{row}");
    std::fs::remove_dir_all(&base).ok();
}
