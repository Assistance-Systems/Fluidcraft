// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mooring lines through the commands, end to end: lines added with `body.mooring_add` hold the
//! floating body of a free-surface finite-volume run; the run records them in `mooring.csv`, each
//! tension the one the line gives with the body where `body.csv` says it was, and ends with each
//! line's largest tension; the advisor then judges the run's largest tension against the
//! breaking load. A line that pulls nothing leaves the run's motion exactly as it is without
//! lines, and a case without lines writes no record of them.
//!
//! `cargo test -p fluidcraft-api --test mooring_run`

use fluidcraft_api::{execute, Session};
use fluidcraft_case::mooring::Sea;
use fluidcraft_motion::Kinematics;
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
fn lines_hold_the_body_and_the_run_records_them() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mooring-run-{}", std::process::id()));
    let mut s = ball_at_sea(&dir);
    let level = Sea::of(&s.case.setup).level.expect("the sea has a level");
    // a rope from 20 m below the water to the bottom of the ball, stretched a few metres, and a
    // light chain out to an anchor 60 m away on the seabed, part of it lying there
    let rope = json!({"name": "Rope", "type": "spring", "anchor": [0.0, 0.0, level - 20.0], "fairlead": [0.0, 0.0, -0.5], "length": 15.0, "stiffness": 100.0, "tension_only": true, "mbl": 500.0});
    let chain = json!({"name": "Chain", "type": "catenary", "anchor": [60.0, 0.0, level - 15.0], "fairlead": [0.5, 0.0, 0.0], "length": 66.0, "weight": 50.0, "ea": 1.0e7});
    for line in [rope, chain] {
        execute(&mut s, "body.mooring_add", json!({"body": "Lifeboat", "line": line})).unwrap();
    }
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // before the run the advisor judges the rope's pretension
    let before = execute(&mut s, "advice.list", json!({})).unwrap().json.to_string();
    assert!(before.contains("its pretension is"), "{before}");

    let (st, folder) = run(&mut s, dir.join("out"));
    let notes = notes(&st);
    println!("{}", notes.join("\n"));
    assert!(notes.iter().any(|n| n.starts_with("body \"Lifeboat\" is held by 2 mooring lines (tension at the start: Rope ")), "{notes:?}");
    assert!(notes.iter().any(|n| n.starts_with("mooring line \"Rope\" (spring): largest tension") && n.contains("% of its breaking load (500.0 N)")), "{notes:?}");
    assert!(notes.iter().any(|n| n.starts_with("mooring line \"Chain\" (catenary line): largest tension")), "{notes:?}");

    // a row at the start and one a time step; every tension is the one the line gives with the
    // body where its own record says it was
    let (head, rows) = csv(&folder.join("mooring.csv"));
    assert_eq!(head.len(), 1 + 2 * 9, "{head:?}");
    assert_eq!((head[1].as_str(), head[10].as_str()), ("Rope tension [N]", "Chain tension [N]"));
    assert_eq!(rows.len(), 4, "{rows:?}");
    let body = fluidcraft_case::results::read_body(&folder).unwrap();
    assert_eq!(body.len(), 3);
    let b = s.case.setup.bodies.by_name("Lifeboat").unwrap();
    let mut lines = fluidcraft_motion::mooring::setup::system(&s.case.setup, b).unwrap().unwrap();
    for ((t, state), row) in body.iter().zip(&rows[1..]) {
        assert_eq!(*t, row[0]);
        // the record holds the committed motion; the catenary is quasi-static and the rope has
        // no damping, so the tensions do not depend on the velocities
        lines.static_loads(&Kinematics::from(*state));
        for (k, l) in lines.states().iter().enumerate() {
            let c = &row[1 + 9 * k..1 + 9 * (k + 1)];
            assert!((c[0] - l.tension).abs() <= 1e-6 * l.tension.abs().max(1.0), "t = {t}: line {k}: recorded {} N, the line gives {} N", c[0], l.tension);
            for (i, x) in [l.fairlead.x, l.fairlead.y, l.fairlead.z].into_iter().enumerate() {
                assert!((c[2 + i] - x).abs() < 1e-9, "t = {t}: line {k}: fairlead {:?}", &c[2..5]);
            }
        }
        // the rope stretched: tension k (ℓ − ℓ₀); the chain lying partly on the seabed
        assert!(row[1] > 0.0 && row[8] == 0.0, "{row:?}");
        assert!(row[10] > 0.0 && row[16] > 0.0 && row[17] == 0.0 && row[18] == 0.0, "{row:?}");
    }
    // after it, the advisor judges the run's largest tension: about 560 N on a rope of 500 N is
    // more than it has, let alone with DNV-OS-E301's factor of 1.7 for a quasi-static analysis
    let after = execute(&mut s, "advice.list", json!({})).unwrap().json;
    let mbl = after.to_string();
    assert!(mbl.contains("bp.mooring.mbl") && mbl.contains("its largest tension in the latest run"), "{after}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_line_that_pulls_nothing_leaves_the_run_exactly_as_it_was() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mooring-same-{}", std::process::id()));
    let mut s = ball_at_sea(&dir);
    let (st, plain) = run(&mut s, dir.join("plain"));
    assert!(!plain.join("mooring.csv").exists(), "no lines, no record of them");
    assert!(notes(&st).iter().all(|n| !n.contains("mooring")), "{st}");
    // a rope far longer than the distance to its anchor: slack all the time
    let level = Sea::of(&s.case.setup).level.unwrap();
    let rope = json!({"name": "Loose rope", "type": "spring", "anchor": [0.0, 0.0, level - 20.0], "fairlead": [0.0, 0.0, -0.5], "length": 100.0, "stiffness": 100.0, "tension_only": true});
    execute(&mut s, "body.mooring_add", json!({"body": "Lifeboat", "line": rope})).unwrap();
    let (_, moored) = run(&mut s, dir.join("moored"));
    let (_, rows) = csv(&moored.join("mooring.csv"));
    assert!(rows.iter().all(|r| r[1] == 0.0 && r[8] == 1.0), "{rows:?}");
    // the body's motion, number for number
    let (head, a) = csv(&plain.join("body.csv"));
    let (_, b) = csv(&moored.join("body.csv"));
    assert_eq!(a.len(), 3);
    assert_eq!(a, b, "{head:?}");
    std::fs::remove_dir_all(&dir).ok();
}
