// SPDX-License-Identifier: AGPL-3.0-or-later
//! The run's output as the Output window shows it, for agents (`run.log`): its notes, how it
//! ended, and the iteration table, a row of residuals about once a second under a header.

use fluidcraft_api::{execute, Session};
use serde_json::json;

#[test]
fn run_log_gives_the_iteration_table_and_what_is_new() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-run-log-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    assert!(execute(&mut s, "run.log", json!({})).is_err(), "nothing has been run");
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 3}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap();

    let log = execute(&mut s, "run.log", json!({})).unwrap().json;
    let lines: Vec<&str> = log["lines"].as_array().unwrap().iter().map(|l| l.as_str().unwrap()).collect();
    // the header names the column of iterations and the equations; the first row is iteration 1
    let h = lines.iter().position(|l| l.trim_start().starts_with("Iteration")).unwrap_or_else(|| panic!("{lines:#?}"));
    assert!(lines[h].contains("continuity"), "{}", lines[h]);
    assert!(lines[h + 1].trim_start().starts_with("1 "), "{}", lines[h + 1]);
    assert_eq!(lines.last().copied(), Some("finished at step 3: Maximum steps"), "{lines:#?}");
    assert_eq!(log["next"], json!(lines.len()));
    // since the last answer: nothing new
    let again = execute(&mut s, "run.log", json!({"since": log["next"]})).unwrap().json;
    assert_eq!((&again["lines"], &again["next"]), (&json!([]), &log["next"]));
    std::fs::remove_dir_all(&dir).ok();
}
