// SPDX-License-Identifier: AGPL-3.0-or-later
//! Checks before a finite-volume run that look at its mesh: the generated mesh being out of date
//! (it is made first) and a fixed time step that gives a high Courant number on the smallest
//! cells. Each is a case issue with a rule and a fix command, in `run.preflight` and `case.check`.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A laminar transient finite-volume case around a ball on an 8 × 4 × 4 block mesh (cells about
/// 1 m across) with a generated mesh kept.
fn ball(tag: &str) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-prerun-{tag}-{}", std::process::id()));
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
    execute(&mut s, "mesh.make", json!({"mesh": "Block", "wait_s": 60})).unwrap();
    (s, dir)
}

fn issue(v: &Value, rule: &str) -> Option<Value> {
    v["issues"].as_array().unwrap().iter().find(|i| i["rule"] == rule).cloned()
}

#[test]
fn a_mesh_out_of_date_says_it_is_made_first() {
    let (mut s, dir) = ball("stale");
    let p = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert!(issue(&p, "mesh.out_of_date").is_none(), "{p}");
    // a change to the mesh's cells makes the kept mesh out of date
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Block", "object": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [10, 4, 4]}})).unwrap();
    let p = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    let i = issue(&p, "mesh.out_of_date").unwrap_or_else(|| panic!("{p}"));
    let m = i["message"].as_str().unwrap();
    assert!(m.contains("out of date") && m.contains("made first") && m.contains("about"), "{m}");
    assert_eq!(i["fix"]["command"], "mesh.make");
    assert_eq!(p["can_run"], true, "a tip does not block: {p}");
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(issue(&c, "mesh.out_of_date").is_some(), "{c}");
    // the fix makes it again
    execute(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()).unwrap();
    let p = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert!(issue(&p, "mesh.out_of_date").is_none(), "{p}");
    std::fs::remove_dir_all(&dir).ok();
}

/// That a computer has too little memory for a run was found out only when its mesh had been made.
#[test]
fn a_mesh_too_large_for_the_memory_cannot_run() {
    let (mut s, dir) = ball("memory");
    let block = |cells: [usize; 3]| json!({"kind": "mesh", "name": "Block", "object": {"name": "Block", "type": "polyhedral", "source": "block", "cells": cells}});
    assert!(issue(&execute(&mut s, "run.preflight", json!({})).unwrap().json, "mesh.memory").is_none());
    execute(&mut s, "object.set", block([2_000, 1_000, 1_000])).unwrap();
    for id in ["run.preflight", "case.check"] {
        let p = execute(&mut s, id, json!({})).unwrap().json;
        let i = issue(&p, "mesh.memory").unwrap_or_else(|| panic!("{p}"));
        assert!(i["message"].as_str().is_some_and(|m| m.starts_with("too little memory to run 2000.00 M cells: it takes about 9800 GB")), "{i}");
        assert_eq!((&p["can_run"], &i["fix"]), (&json!(false), &Value::Null), "{p}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_fixed_time_step_that_gives_a_high_courant_number_has_a_fix() {
    let (mut s, dir) = ball("courant");
    // 1 m cells, 1 m/s: a step of 1 s is Courant number 1, nothing to say
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 1.0})).unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(issue(&c, "dt.courant_high").is_none(), "{c}");
    // 20 s on the smallest cells (they are a bit smaller than the block's)
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": 20.0})).unwrap();
    let p = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    let i = issue(&p, "dt.courant_high").unwrap_or_else(|| panic!("{p}"));
    assert_eq!(i["severity"], "warning", "{i}");
    assert!(i["message"].as_str().unwrap().contains("Courant number of about"), "{i}");
    assert_eq!(i["fix"]["command"], "value.set");
    assert!(issue(&execute(&mut s, "case.check", json!({})).unwrap().json, "dt.courant_high").is_some());
    // the cells that count are those away from walls, as for the automatic time step
    assert!(i["message"].as_str().unwrap().contains("away from walls"), "{i}");
    let free = s.case.meshes.by_name("Block").unwrap().generated.as_ref().unwrap().quality.iter().find(|q| q.field == "free_cell_size").unwrap().value;
    assert!((0.5..1.5).contains(&free), "{free} m");
    // the fix switches to adaptive time steps, and the warning goes
    execute(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()).unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(issue(&c, "dt.courant_high").is_none(), "{c}");
    // an automatic time step (the run's own) is never judged
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "time_stepping"})).unwrap();
    execute(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "time_step"})).unwrap();
    assert!(issue(&execute(&mut s, "case.check", json!({})).unwrap().json, "dt.courant_high").is_none());
    std::fs::remove_dir_all(&dir).ok();
}
