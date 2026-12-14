// SPDX-License-Identifier: AGPL-3.0-or-later
//! A session without a window (the MCP server's headless one, the command line) keeps the fields
//! a run ends with, as Studio's does: the advisor's checks of a finished run (the wall y+, the
//! laminar share of a transition run, the age of the air) read them. Before, only a session with
//! live scenes kept them, so `advice.list` after a run through MCP had none of those checks.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn last_fields(s: &Session) -> Vec<String> {
    let set = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("the session kept the fields the run ended with");
    set.zones.iter().flat_map(|z| z.fields.iter().map(|f| f.name.clone())).collect()
}

#[test]
fn a_lattice_run_without_a_window_keeps_its_last_fields() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-headless-lbm-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    assert!(s.tap.is_none(), "a headless session has no live scenes");
    // not even a results folder: the fields are still kept for the advisor
    s.record_results = false;
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let names = last_fields(&s);
    assert!(names.iter().any(|n| n == "Velocity"), "{names:?}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_finite_volume_run_without_a_window_keeps_its_last_fields() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-headless-fv-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Three", "type": "steps", "steps": 3}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    // the wall fields the advisor's wall y+ check reads
    let names = last_fields(&s);
    assert!(names.iter().any(|n| n == "Velocity") && names.iter().any(|n| n == "Wall y+"), "{names:?}");
    std::fs::remove_dir_all(&dir).ok();
}
