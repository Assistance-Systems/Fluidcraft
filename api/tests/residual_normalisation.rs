// SPDX-License-Identifier: AGPL-3.0-or-later
//! How a residual plot scales the residuals (STAR-CCM+'s Normalization of a residual monitor,
//! Fluent's Normalize), and a steady run's Residual limit reading them as the plot shows them:
//! the numbers you see are the numbers that stop the run.

use fluidcraft::case::Normalisation;
use fluidcraft_api::run::ResidualRow;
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
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": steps}})).unwrap();
    s
}

/// Run the case to its end: its status, and every iteration's residuals as the run kept them.
fn run(s: &mut Session) -> (Value, Vec<ResidualRow>) {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let rows = s.run.as_ref().unwrap().progress(|p| p.residuals.clone());
    (st, rows)
}

/// The first iteration at which every residual, as a plot normalised by `n` shows it, is below
/// `limit`.
fn below(rows: &[ResidualRow], n: Normalisation, limit: f64) -> Option<usize> {
    rows.iter().find(|r| (0..r.values.len()).all(|k| r.value(k, n).unwrap() < limit)).map(|r| r.step)
}

/// First 5 iterations divides each equation's residual by its largest value over the run's
/// first 5 iterations, in the plot and in the Residual limit alike: a limit the solver's own
/// residuals reach at one iteration stops the run at another once the plot is normalised so,
/// and back again with undo. Solver, the default, keeps the run as it was.
#[test]
fn first_5_iterations_changes_the_plot_and_the_residual_limit_together() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-residual-normalisation-{}", std::process::id()));
    let mut s = steady_ball(&dir, 40);
    assert_eq!(s.case.residual_plot().map(|m| m.name.as_str()), Some("Residuals"));
    assert_eq!(s.case.residual_normalisation(), Normalisation::Solver);
    let (st, rows) = run(&mut s);
    assert_eq!(rows.len(), 40);
    assert_eq!(st["residuals"]["normalisation"], "solver", "{st}");
    // what the plot shows in each normalisation: the finite-volume solver measures its residuals
    // scaled, so Off shows them as Solver does
    let last = &rows[39];
    for (k, r) in last.values.iter().enumerate() {
        let largest = rows[..5].iter().map(|x| x.values[k].value).fold(0.0, f64::max);
        assert!(largest > 0.0, "{}", r.field);
        assert_eq!(last.value(k, Normalisation::First5), Some(r.value / largest), "{}", r.field);
        assert_eq!(last.value(k, Normalisation::Off), Some(r.value), "{}", r.field);
        assert_eq!(st["residuals"]["values"][&r.field], json!(r.value), "{st}");
    }
    // a limit the two normalisations reach at different iterations
    let limit = rows
        .iter()
        .map(|r| r.values.iter().map(|x| x.value).fold(0.0, f64::max) * 1.0001)
        .find(|l| matches!((below(&rows, Normalisation::Solver, *l), below(&rows, Normalisation::First5, *l)), (Some(a), Some(b)) if a != b))
        .expect("a limit the solver's residuals and the first-5 ones reach at different iterations");
    let (at_solver, at_first) = (below(&rows, Normalisation::Solver, limit).unwrap(), below(&rows, Normalisation::First5, limit).unwrap());
    execute(&mut s, "stopping.add", json!({"criterion": {"type": "residual", "below": limit}})).unwrap();

    // Solver, the default: the run stops where the solver's own residuals pass the limit
    let (st, rows) = run(&mut s);
    assert_eq!(st["step"], at_solver, "{st}");
    assert!(st["reason"].as_str().unwrap().contains("Residual limit"), "{st}");
    assert_eq!(rows.len(), at_solver);

    // First 5 iterations: the plot and the limit read the residuals over their first-5 largest
    let r = execute(&mut s, "monitor.normalisation", json!({"name": "Residuals", "normalisation": "first_5"})).unwrap().json;
    assert_eq!(r["touched"]["name"], "Residuals", "{r}");
    assert_eq!(s.case.residual_normalisation(), Normalisation::First5);
    let (st, rows) = run(&mut s);
    assert_eq!(st["step"], at_first, "{st}");
    assert!(st["reason"].as_str().unwrap().contains("Residual limit"), "{st}");
    assert_eq!(st["residuals"]["normalisation"], "first_5", "{st}");
    let end = rows.last().unwrap();
    for (k, r) in end.values.iter().enumerate() {
        let shown = end.value(k, Normalisation::First5).unwrap();
        assert!(shown < limit, "{}: {shown} not below {limit}", r.field);
        assert_eq!(st["residuals"]["values"][&r.field], json!(shown), "{st}");
    }
    // the iteration table prints them as the plot shows them
    let log = execute(&mut s, "run.log", json!({})).unwrap().json;
    let lines: Vec<&str> = log["lines"].as_array().unwrap().iter().filter_map(|l| l.as_str()).collect();
    let first_row = lines.iter().find(|l| l.trim_start().starts_with("1 ")).unwrap_or_else(|| panic!("no row of iteration 1 in {lines:?}"));
    assert!(first_row.contains(&format!("{:.4e}", rows[0].value(0, Normalisation::First5).unwrap())), "{first_row}");

    // the case file keeps it; undo hands the plot back to the solver's scaling, and the run too
    let toml = s.case.to_toml().unwrap();
    assert!(toml.contains("normalisation = \"first_5\""), "{toml}");
    assert_eq!(fluidcraft::case::Case::from_toml(&toml).unwrap().residual_normalisation(), Normalisation::First5);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.residual_normalisation(), Normalisation::Solver);
    assert!(!s.case.to_toml().unwrap().contains("normalisation ="), "the default is not written");
    let (st, _) = run(&mut s);
    assert_eq!(st["step"], at_solver, "{st}");

    // only a residual plot normalises its residuals
    let e = execute(&mut s, "monitor.normalisation", json!({"name": "Force monitor", "normalisation": "off"})).unwrap_err();
    assert!(e.message.contains("only a residual plot"), "{}", e.message);
    let _ = std::fs::remove_dir_all(&dir);
}
