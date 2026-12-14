// SPDX-License-Identifier: AGPL-3.0-or-later
//! Stopping criteria on a report beside "converged": below or above a value, its standard
//! deviation, its relative change; the run says which criteria it meets, and the folder's
//! Enable all / Disable all switch them all as one undo step.

use fluidcraft_api::{execute, Session};
use serde_json::json;

/// A laminar steady finite-volume case around a ball on an 8 × 4 × 4 block mesh, stopping at
/// 30 iterations unless another criterion says so, results in `dir`.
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
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 30}})).unwrap();
    s
}

/// A report above a value stops the run as soon as it is checked from its start on, and
/// run.status lists it among the criteria met; Disable all and Enable all switch every criterion,
/// one undo step each.
#[test]
fn a_report_above_a_value_stops_the_run_and_is_ticked() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-criteria-{}", std::process::id()));
    let mut s = steady_ball(&dir);
    let report = s.case.reports.iter().next().expect("a report").name.clone();
    let limit = json!({"name": "Past it", "type": "report_limit", "report": report, "value": -1e30, "above": true, "start": 3, "basis": "iterations"});
    execute(&mut s, "stopping.add", json!({"criterion": limit})).unwrap();
    let c = s.case.stopping.by_name("Past it").expect("added");
    assert!(c.kind.describe().contains("above -1"), "{}", c.kind.describe());
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!((&st["state"], &st["reason"], &st["step"]), (&json!("finished"), &json!("Past it"), &json!(3)), "{st}");
    assert_eq!(st["criteria_met"], json!(["Past it"]), "{st}");

    // the folder's Disable all / Enable all
    let n = s.case.stopping.iter().count();
    execute(&mut s, "stopping.enable_all", json!({"enabled": false})).unwrap();
    assert!(s.case.stopping.iter().all(|c| !c.enabled));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.stopping.iter().all(|c| c.enabled));
    assert_eq!(s.case.stopping.iter().count(), n);
    std::fs::remove_dir_all(&dir).ok();
}
