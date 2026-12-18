// SPDX-License-Identifier: AGPL-3.0-or-later
//! Dynamic (lumped-mass) mooring lines through the commands, end to end: a quasi-static line made
//! dynamic with `body.mooring_make_dynamic` and a clump weight added with
//! `body.mooring_clump_add` hold the floating body of a free-surface finite-volume run; the
//! record has the line's rise-rate column at the end, and the notes say its segments and its
//! snap loads.
//!
//! `cargo test -p fluidcraft-api --profile fast --test mooring_dynamic_run`

use fluidcraft_api::{execute, Session};
use fluidcraft_case::mooring::Sea;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

/// The lifeboat template on a ball 1 m across, in a 6 × 6 × 6 block: three time steps from its
/// hand-off at the water, results in `dir`.
fn ball_at_sea(dir: &Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let hull = dir.join("hull.stl");
    fluidcraft::stl::write_stl(&hull, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": hull, "scale": 1.0, "mass": 400.0, "cg": [0.0, 0.0, 0.0], "inertia": [50.0, 50.0, 50.0], "drop_height": 2.0, "ramp_angle": 0.61, "slide_length": 1.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [6, 6, 6]}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Three", "type": "steps", "steps": 3}})).unwrap();
    s
}

/// Run the case into `out`; its status at the end and its result folder.
fn run(s: &mut Session, out: PathBuf) -> (Value, PathBuf) {
    execute(s, "case.set", json!({"out": out})).unwrap();
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let g = execute(s, "results.get", json!({})).unwrap().json;
    (st, PathBuf::from(g["folder"].as_str().unwrap()))
}

fn notes(st: &Value) -> Vec<String> {
    st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str().map(String::from)).collect()
}

/// The rows of a CSV record: (header, numbers of each row).
fn csv(path: &Path) -> (Vec<String>, Vec<Vec<f64>>) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let head = lines.next().unwrap().split(',').map(String::from).collect();
    (head, lines.map(|l| l.split(',').map(|x| x.parse().unwrap()).collect()).collect())
}

#[test]
fn a_dynamic_line_holds_the_body_and_the_run_records_its_snap_loads() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mooring-dyn-{}", std::process::id()));
    let mut s = ball_at_sea(&dir);
    let level = Sea::of(&s.case.setup).level.expect("the sea has a level");
    // a light chain out to an anchor 60 m away on the seabed, part of it lying there
    let chain = json!({"name": "Chain", "type": "catenary", "anchor": [60.0, 0.0, level - 15.0], "fairlead": [0.5, 0.0, 0.0], "length": 66.0, "weight": 50.0, "ea": 1.0e7, "diameter": 0.03});
    execute(&mut s, "body.mooring_add", json!({"body": "Lifeboat", "line": chain})).unwrap();
    // the quasi-static line made dynamic, with 12 segments and a clump weight 20 m from the anchor
    execute(&mut s, "body.mooring_make_dynamic", json!({"body": "Lifeboat", "line": "Chain", "segments": 12})).unwrap();
    execute(&mut s, "body.mooring_clump_add", json!({"body": "Lifeboat", "line": "Chain", "clump": {"name": "Clump", "distance": 20.0, "mass": 30.0}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    let curve = execute(&mut s, "body.mooring_curve", json!({"body": "Lifeboat"})).unwrap().json;
    assert_eq!(curve["summary"]["lines"][0]["kind"], "dynamic line", "{curve}");
    assert_eq!(curve["summary"]["shapes"][0]["points"].as_array().unwrap().len(), 41);

    let (st, folder) = run(&mut s, dir.join("out"));
    let notes = notes(&st);
    println!("{}", notes.join("\n"));
    assert!(notes.iter().any(|n| n.contains("dynamic line \"Chain\": 12 segments") && n.contains("1 clump weight or buoy")), "{notes:?}");
    assert!(notes.iter().any(|n| n.starts_with("mooring line \"Chain\" (dynamic line): largest tension") && n.contains("snap load: tension rose by up to")), "{notes:?}");
    // the existing columns first, the rise rate at the end
    let (head, rows) = csv(&folder.join("mooring.csv"));
    assert_eq!(head.len(), 1 + 9 + 1, "{head:?}");
    assert_eq!((head[1].as_str(), head[10].as_str()), ("Chain tension [N]", "Chain tension rise rate [N/s]"));
    assert_eq!(rows.len(), 4);
    assert!(rows.iter().all(|r| r[1] > 0.0 && r[1].is_finite()), "{rows:?}");
    // the facts the advisor reads include the run's snap rate
    let after = execute(&mut s, "advice.list", json!({})).unwrap().json;
    println!("{after}");
    std::fs::remove_dir_all(&dir).ok();
}
