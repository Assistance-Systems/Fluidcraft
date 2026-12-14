// SPDX-License-Identifier: AGPL-3.0-or-later
//! Expression reports: `${Report}` and `${Parameter}` in an expression with units, worked out at
//! every sample after the other reports, through report.add, a run, report.history, the table,
//! the HTML report's goals and a stopping criterion; units, unknown names and loops are refused
//! with where and why, and renames follow.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::PathBuf;

/// A ball of diameter 1 m on a coarse lattice, with the case's own reports (Drag force, …) and
/// two parameters.
fn ball(tag: &str) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-expressions-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "parameter.add", json!({"name": "k", "value": "2"})).unwrap();
    execute(&mut s, "parameter.add", json!({"name": "A_ref", "value": "0.5 m^2"})).unwrap();
    (s, dir)
}

fn add(s: &mut Session, r: serde_json::Value) -> Result<serde_json::Value, String> {
    execute(s, "report.add", json!({ "report": r })).map(|o| o.json).map_err(|e| e.to_string())
}

fn get(s: &mut Session, name: &str) -> serde_json::Value {
    execute(s, "object.get", json!({"kind": "report", "name": name})).unwrap().json["object"].clone()
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1e-12) + 1e-12
}

#[test]
fn expressions_follow_the_reports_and_parameters_they_use() {
    let (mut s, dir) = ball("follow");
    add(&mut s, json!({"name": "Drag per area", "type": "expression", "expression": "${Drag force} / A_ref"})).unwrap();
    add(&mut s, json!({"name": "Twice the drag", "type": "expression", "expression": "k * ${Drag force}"})).unwrap();
    // of another expression, and of the sample's step; a unit of the same kind is its display unit
    add(&mut s, json!({"name": "Drag in kN", "type": "expression", "expression": "${Twice the drag} / 2 + 0 N * Step", "unit": "kN"})).unwrap();
    // its unit comes from what it uses
    assert_eq!(get(&mut s, "Drag per area")["unit"], "Pa");
    assert_eq!(get(&mut s, "Twice the drag")["unit"], "N");
    let kn = get(&mut s, "Drag in kN");
    assert_eq!((kn["unit"].as_str(), kn["display_unit"].as_str()), (Some("N"), Some("kN")), "{kn}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    let h = execute(&mut s, "report.history", json!({"max_points": 1_000_000})).unwrap().json;
    let cols: Vec<&str> = h["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
    let col = |name: &str| -> Vec<f64> {
        let k = cols.iter().position(|c| *c == name).unwrap_or_else(|| panic!("{name} in {cols:?}"));
        h["rows"].as_array().unwrap().iter().map(|r| r[k].as_f64().unwrap_or(f64::NAN)).collect()
    };
    let (drag, per_area, twice, kn) = (col("Drag force [N]"), col("Drag per area [Pa]"), col("Twice the drag [N]"), col("Drag in kN [kN]"));
    assert!(drag.len() >= 5);
    for i in 0..drag.len() {
        assert!(near(per_area[i], drag[i] / 0.5), "{i}: {} vs {}", per_area[i], drag[i]);
        assert!(near(twice[i], 2.0 * drag[i]), "{i}");
        assert!(near(kn[i] * 1000.0, drag[i]), "{i}");
    }
    let g = execute(&mut s, "report.get", json!({})).unwrap().json;
    assert!(near(g["reports"]["Twice the drag"]["latest"].as_f64().unwrap(), 2.0 * drag[drag.len() - 1]), "{g}");
    // the HTML report's goals (and a parameter study's) take it like any report
    let r = execute(&mut s, "report.html", json!({"path": dir.join("r.html")})).unwrap().json;
    assert!(r["goals"]["Drag per area"]["mean"].as_f64().unwrap().is_finite(), "{r}");

    // it stops a run like any report: settled (within a generous tolerance) over half the run,
    // which takes the parameter's value in the run
    let time = col("time [s]");
    let half = 0.5 * (time[time.len() - 1] - time[0]);
    let settled = json!({"name": "Settled", "type": "asymptotic", "report": "Twice the drag", "window": half, "tolerance": 1e9, "relative": false, "start": 0.0, "basis": "time"});
    execute(&mut s, "stopping.add", json!({ "criterion": settled })).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["reason"], "Settled", "{st}");

    // renames follow; a parameter in use cannot go
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag force", "new_name": "Drag"})).unwrap();
    execute(&mut s, "object.rename", json!({"kind": "parameter", "name": "A_ref", "new_name": "Area"})).unwrap();
    assert_eq!(get(&mut s, "Drag per area")["expression"], "${Drag} / Area");
    let e = execute(&mut s, "object.delete", json!({"kind": "parameter", "name": "k"})).unwrap_err().to_string();
    assert!(e.contains("report \"Twice the drag\""), "{e}");
    let p = execute(&mut s, "parameter.list", json!({})).unwrap().json;
    assert!(p.to_string().contains("report \\\"Twice the drag\\\""), "{p}");
    // a parameter of another kind now: the case check says the unit has changed, and its fix takes the new one
    execute(&mut s, "parameter.set", json!({"name": "Area", "value": "0.5"})).unwrap();
    let issues = execute(&mut s, "case.check", json!({})).unwrap().json.to_string();
    assert!(issues.contains("report.expression_unit"), "{issues}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn expressions_that_do_not_work_out_are_refused_with_where_and_why() {
    let (mut s, dir) = ball("refused");
    let e = add(&mut s, json!({"name": "X", "type": "expression", "expression": "${Drag forse} * 2"})).unwrap_err();
    assert!(e.contains("there is no report or parameter \"Drag forse\"") && e.contains("did you mean ${Drag force}?"), "{e}");
    let e = add(&mut s, json!({"name": "X", "type": "expression", "expression": "${Drag force} + A_ref"})).unwrap_err();
    assert!(e.contains("cannot add a force"), "{e}");
    let e = add(&mut s, json!({"name": "X", "type": "expression", "expression": "${Drag force}", "unit": "m/s"})).unwrap_err();
    assert!(e.contains("the expression gives a force (N), not a speed (m/s)"), "{e}");
    let e = add(&mut s, json!({"name": "X", "type": "expression", "expression": "(${Drag force}"})).unwrap_err();
    assert!(e.contains("report \"X\": missing \")\""), "{e}");
    // a loop through two expressions, and one of itself
    add(&mut s, json!({"name": "A", "type": "expression", "expression": "${Drag force}"})).unwrap();
    add(&mut s, json!({"name": "B", "type": "expression", "expression": "2 * ${A}"})).unwrap();
    let mut a = get(&mut s, "A");
    a["expression"] = json!("${B} / 2");
    let e = execute(&mut s, "object.set", json!({"kind": "report", "name": "A", "object": a})).unwrap_err().to_string();
    assert!(e.contains("a loop: \"A\" uses \"B\", which uses \"A\""), "{e}");
    a["expression"] = json!("${A} + 1 N");
    let e = execute(&mut s, "object.set", json!({"kind": "report", "name": "A", "object": a})).unwrap_err().to_string();
    assert!(e.contains("it uses itself"), "{e}");
    // nothing changed
    assert_eq!(get(&mut s, "A")["expression"], "${Drag force}");
    std::fs::remove_dir_all(&dir).ok();
}
