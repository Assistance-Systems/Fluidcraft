// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Courant number of a finite-volume run in time as a field of every cell and as two reports
//! (largest and mean over the cells) that plots and stopping criteria read, also from the stored
//! run.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A laminar transient finite-volume case around a ball on an 8 × 4 × 4 block mesh, 3 steps.
fn transient_ball(tag: &str) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-courant-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Three steps", "type": "steps", "steps": 3}})).unwrap();
    (s, dir)
}

fn finish(s: &mut Session) -> Value {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    st
}

#[test]
fn courant_reports_follow_the_steps_of_a_run_in_time() {
    let (mut s, dir) = transient_ball("reports");
    execute(&mut s, "report.add", json!({"report": {"name": "Maximum Courant number", "type": "courant_max"}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Mean Courant number", "type": "courant_mean"}})).unwrap();
    let st = finish(&mut s);
    let table = execute(&mut s, "report.get", json!({})).unwrap().json;
    let value = |name: &str| table["reports"][name]["latest"].as_f64().unwrap_or(f64::NAN);
    let (max, mean) = (value("Maximum Courant number"), value("Mean Courant number"));
    assert!(max > 0.0 && mean > 0.0 && mean <= max, "{table}");
    // the status gives the same numbers as the reports of the last step
    assert!((max - st["courant_max"].as_f64().unwrap()).abs() < 1e-9 * max, "{st} {table}");
    assert!((mean - st["courant_mean"].as_f64().unwrap()).abs() < 1e-9 * mean, "{st} {table}");
    // a stopping criterion can watch one
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Courant limit", "type": "report_limit", "report": "Maximum Courant number", "value": 1000.0, "above": false}})).unwrap();
    // the stored run gives them back
    let run = execute(&mut s, "report.compute", json!({"names": ["Maximum Courant number"]})).unwrap().json;
    assert!(run.to_string().contains("Maximum Courant number"), "{run}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn courant_number_is_a_saved_field_of_a_run_in_time() {
    let (mut s, dir) = transient_ball("field");
    finish(&mut s);
    let fields = execute(&mut s, "results.fields", json!({})).unwrap().json;
    let names: Vec<&str> = fields["fields"].as_array().unwrap().iter().filter_map(|f| f["name"].as_str()).collect();
    assert!(names.contains(&"Courant number"), "{names:?}");
    std::fs::remove_dir_all(&dir).ok();
}

fn rule_issue(s: &mut Session, rule: &str) -> Option<Value> {
    let a = execute(s, "advice.list", json!({})).unwrap().json;
    ["issues", "advice", "accepted"].iter().filter_map(|k| a[k].as_array()).flatten().find(|i| i["rule"] == rule).cloned()
}

/// Before the run: a time step you fixed, on an automated mesh of 2 cm cells at 1 m/s, is
/// Courant 5; the advisor says so, and its fix hands the time step back to FluidCraft.
#[test]
fn advice_warns_of_a_fixed_time_step_above_the_courant_limit_before_the_run() {
    let (mut s, _dir) = transient_ball("advice");
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Two inner iterations", "type": "max_inner_iterations", "iterations": 2}})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.32}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    // the automatic time step has nothing to say
    assert!(rule_issue(&mut s, "bp.time.courant").is_none());
    // surface cells of base/16 = 2 cm
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 0.1})).unwrap();
    let i = rule_issue(&mut s, "bp.time.courant").expect("a Courant warning for a time step of 0.1 s");
    assert!(i["message"].as_str().unwrap().contains("Courant number of about 5"), "{i}");
    let fix = &i["fix"];
    assert_eq!(fix["command"], "value.reset", "{i}");
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(rule_issue(&mut s, "bp.time.courant").is_none());
    // adaptive limits raised above 1
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_stepping", "value": {"type": "adaptive", "target_max_courant": 4.0}})).unwrap();
    let i = rule_issue(&mut s, "bp.time.courant_limit").expect("a warning for a Courant limit of 4");
    let fix = &i["fix"];
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(rule_issue(&mut s, "bp.time.courant_limit").is_none());
}

/// The time step FluidCraft chooses goes by the cells away from walls, and so do the Courant number a run shows, its advice afterwards and
/// adaptive time steps. The thin cells on the ball have a far higher one, which is no fault of the run.
#[test]
fn the_thin_cells_on_a_part_neither_set_the_time_step_nor_raise_a_warning() {
    let (mut s, dir) = transient_ball("thin");
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.8}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    let st = finish(&mut s);
    let number = |st: &Value, name: &str| st[name].as_f64().unwrap_or(f64::NAN);
    let (all, away, dt) = (number(&st, "courant_max"), number(&st, "courant_away_from_walls"), number(&st, "time_step_s"));
    // (2.0 against 1.1 with the layers the mesher makes round this ball: they are thinner on a finer mesh. It was 3.1 against 0.87 while the
    // ball kept stacks a few hundredths as high as the cell over them, which the mesher leaves out since: `fluidcraft_mesh::layers::crushed`)
    assert!(away > 0.3 && away < 5.0 && all > 1.5 * away, "{st}");
    assert!(rule_issue(&mut s, "bp.run.courant").is_none(), "{all} {away}");
    // adaptive time steps come to the same cells' targets, not to a small fraction of the step
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_stepping", "value": {"type": "adaptive", "target_max_courant": 1.0, "target_mean_courant": 1.0}}))
        .unwrap();
    let st = finish(&mut s);
    assert!(number(&st, "time_step_s") > 0.2 * dt, "{dt} {st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// After the run: a time step far above the Courant limit makes the run report the Courant
/// number, where it was largest, and the advisor names it with a fix that halves the time step.
#[test]
fn advice_reports_where_a_run_went_above_the_courant_limit() {
    let (mut s, _dir) = transient_ball("after");
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Two inner iterations", "type": "max_inner_iterations", "iterations": 2}})).unwrap();
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 1.0})).unwrap();
    let st = finish(&mut s);
    assert!(st["courant_max"].as_f64().unwrap() > 1.0, "{st}");
    let i = rule_issue(&mut s, "bp.run.courant").expect("a Courant warning after the run");
    let m = i["message"].as_str().unwrap();
    // (the tunnel's sides are walls)
    assert!(m.contains("the Courant number away from walls reached") && m.contains("near ["), "{m}");
    assert_eq!(i["fix"]["params"]["field"], "time_step", "{i}");
    assert_eq!(i["fix"]["params"]["value"], 0.5, "{i}");
}
