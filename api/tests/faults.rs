// SPDX-License-Identifier: AGPL-3.0-or-later
//! A fault of the program itself (a panic) in a run costs that run and nothing else: it has failed,
//! with the reason in its folder too, and the next one runs. The fault comes from whoever listens to
//! the run here, which the solver's thread calls.

use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-faults-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A ball in the wind tunnel that runs a few steps, results in `dir`.
fn ball(dir: &Path, fv: bool) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    let mut run = |id: &str, p: Value| execute(&mut s, id, p).unwrap();
    run("geometry.import", json!({"path": stl, "unit": "m"}));
    run("case.set", json!({"speed": 1.0, "cells": 8, "nu": 0.01, "out": dir.join("out")}));
    if fv {
        run("mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}}));
        run("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
        run("solver.use_mesh", json!({"mesh": "Block"}));
        run("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
    } else {
        run("case.set", json!({"device": "cpu"}));
    }
    run("stopping.add", json!({"criterion": {"name": "A few", "type": "steps", "steps": 6}}));
    s
}

fn finish(s: &mut Session) -> Value {
    execute(s, "run.start", json!({})).unwrap();
    execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json
}

fn a_fault_costs_the_run_it_is_in(name: &str, fv: bool) {
    let dir = temp(name);
    let mut s = ball(&dir, fv);
    s.tap = Some(Arc::new(|run, e| assert!(run != 1 || !matches!(e, RunEvent::Sample { .. }), "the first run's sample")));
    let st = finish(&mut s);
    assert_eq!(st["state"], "failed", "{st}");
    let why = st["error"].as_str().unwrap();
    assert!(why.starts_with("FluidCraft hit an internal error: the first run's sample") && why.contains("Report a problem"), "{why}");
    let m = fluidcraft_case::results::read_manifest(&dir.join("out/runs/001")).unwrap();
    assert_eq!((m.state.as_str(), m.reason.as_deref()), ("failed", Some(why)));
    assert!(m.finished_ms.is_some());
    // it has no solution any more, which its commands say
    assert!(execute(&mut s, "run.more", json!({"steps": 2})).is_err());

    let st = finish(&mut s);
    assert_eq!(st["state"], "finished", "{st}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_fault_in_a_finite_volume_run_costs_that_run() {
    a_fault_costs_the_run_it_is_in("fv", true);
}

#[test]
fn a_fault_in_a_lattice_run_costs_that_run() {
    a_fault_costs_the_run_it_is_in("lbm", false);
}

/// One that ends before its first step is kept as a run of the solver it was for. (It was said to be the lattice's.)
#[test]
fn a_run_that_never_started_says_which_solver_it_was_for() {
    let dir = temp("early");
    let mut s = ball(&dir, true);
    s.tap = Some(Arc::new(|_, e| assert!(!matches!(e, RunEvent::Ready { .. }), "before the first step")));
    let st = finish(&mut s);
    assert_eq!(st["state"], "failed", "{st}");
    let m = fluidcraft_case::results::read_manifest(&dir.join("out/runs/001")).unwrap();
    assert_eq!((m.solver.as_str(), m.state.as_str(), m.steps), ("fv_rans", "failed", 0));
    let _ = std::fs::remove_dir_all(&dir);
}
