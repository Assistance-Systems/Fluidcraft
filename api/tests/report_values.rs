// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reading report values: the CSV of every report's history (export.forces, Studio's File >
//! Export reports), the table of every report's latest value and statistics (report.get, the
//! Report values tab), and reports that need no run (report.compute).

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::PathBuf;

/// A session with a ball of diameter 1 m, the case's own reports (Drag force, Drag coefficient,
/// Lift force, Side force) and a Frontal area X, not run yet.
fn ball(tag: &str) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-values-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Frontal area X", "type": "frontal_area", "normal": [1.0, 0.0, 0.0]}})).unwrap();
    (s, dir)
}

/// [`ball`], run briefly on the CPU.
fn ran(tag: &str) -> (Session, PathBuf) {
    let (mut s, dir) = ball(tag);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    (s, dir)
}

#[test]
fn exported_reports_carry_their_units() {
    let (mut s, dir) = ran("export");
    // the drag in kN: its column too
    let mut o = execute(&mut s, "object.get", json!({"kind": "report", "name": "Drag force"})).unwrap().json["object"].clone();
    o["display_unit"] = json!("kN");
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Drag force", "object": o})).unwrap();
    let path = dir.join("reports.csv");
    execute(&mut s, "export.forces", json!({ "path": path })).unwrap();
    let csv = std::fs::read_to_string(&path).unwrap();
    let head: Vec<&str> = csv.lines().next().unwrap().split(',').collect();
    assert_eq!(head[..5], ["step", "time [s]", "Fx [N]", "Fy [N]", "Fz [N]"]);
    for want in ["Drag coefficient [-]", "Drag force [kN]", "Frontal area X [m²]"] {
        assert!(head.contains(&want), "{want} in {head:?}");
    }
    // the last row's drag is the force along X, in kN
    let last: Vec<f64> = csv.lines().last().unwrap().split(',').map(|x| x.parse().unwrap()).collect();
    let k = head.iter().position(|h| *h == "Drag force [kN]").unwrap();
    assert!(near(last[k] * 1000.0, last[2], 1e-5), "{} kN, Fx {} N", last[k], last[2]);
    let rows = csv.lines().skip(1).count();
    assert_eq!(rows, s.run.as_ref().unwrap().progress(|p| p.samples.len()), "a row per sample");
    // report.history has the same headings
    let h = execute(&mut s, "report.history", json!({"max_points": 3})).unwrap().json;
    assert_eq!(h["columns"].as_array().unwrap().len(), head.len());
    assert_eq!(h["columns"][2], "Fx [N]");
    std::fs::remove_dir_all(&dir).ok();
}

/// Within `tol` (relative) of `want`.
fn near(v: f64, want: f64, tol: f64) -> bool {
    (v / want - 1.0).abs() < tol
}

#[test]
fn before_a_run_only_reports_that_need_no_run_have_values() {
    let (mut s, dir) = ball("before");
    let g = execute(&mut s, "report.get", json!({})).unwrap().json;
    assert_eq!(g["state"], "no run", "{g}");
    let names: Vec<&str> = g["table"].as_array().unwrap().iter().map(|r| r["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Drag force", "Drag coefficient", "Lift force", "Side force", "Frontal area X"], "every report, in the case's order");
    let area = &g["reports"]["Frontal area X"];
    // the shadow of the ball: a circle of diameter 1 m
    assert!(near(area["latest"].as_f64().unwrap(), std::f64::consts::PI / 4.0, 0.05), "{area}");
    assert_eq!((area["source"].as_str(), area["unit"].as_str()), (Some("geometry"), Some("m²")));
    assert!(g["reports"]["Drag force"]["latest"].is_null(), "{g}");

    let c = execute(&mut s, "report.compute", json!({})).unwrap().json;
    let lines: Vec<&str> = c["lines"].as_array().unwrap().iter().map(|l| l.as_str().unwrap()).collect();
    assert_eq!(lines[0], "Drag force: no value yet (run the case)");
    assert!(lines[4].starts_with("Frontal area X = 0.7") && lines[4].ends_with(" m² (from the geometry)"), "{lines:?}");
    assert!(c["note"].is_string(), "{c}");
    let c = execute(&mut s, "report.compute", json!({"names": ["Frontal area X"]})).unwrap().json;
    assert_eq!(c["reports"].as_array().unwrap().len(), 1, "{c}");
    assert_eq!(execute(&mut s, "report.compute", json!({"names": ["Nope"]})).unwrap_err().code, "bad_params");
    assert!(execute(&mut s, "report.compute", json!({"run": 1})).is_err(), "no stored run yet");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_report_values_table_is_the_same_everywhere() {
    let (mut s, dir) = ran("table");
    let g = execute(&mut s, "report.get", json!({})).unwrap().json;
    assert_eq!(g["state"], "finished", "{g}");
    let drag = &g["reports"]["Drag force"];
    let (latest, mean, min, max) = (drag["latest"].as_f64().unwrap(), drag["mean_last_quarter"].as_f64().unwrap(), drag["min_last_quarter"].as_f64().unwrap(), drag["max_last_quarter"].as_f64().unwrap());
    assert!(min <= mean && mean <= max && min <= latest && latest <= max, "{drag}");
    let n = s.run.as_ref().unwrap().progress(|p| p.samples.len());
    assert_eq!(drag["samples"].as_u64(), Some((n - n * 3 / 4) as u64), "the last quarter of {n} samples: {drag}");
    assert_eq!(drag["source"], "run 1");
    assert_eq!(g["table"][0]["latest"], drag["latest"], "the table and the map agree");
    assert!(g["reports"]["Drag coefficient"]["reference"]["area_from"].is_string(), "{g}");
    // run.status shows the same
    let st = execute(&mut s, "run.status", json!({})).unwrap().json;
    assert_eq!(st["reports"]["Drag force"], *drag);

    // report.compute: the same line Studio prints for Show value
    let c = execute(&mut s, "report.compute", json!({"names": ["Drag force"]})).unwrap().json;
    let step = drag["step"].as_u64().unwrap();
    let want = format!("Drag force = {} N (run 1, step {step})", fluidcraft_api::report_table::number(latest));
    assert_eq!(c["lines"], json!([want]));
    // from the stored run, as results.list numbers it: the same values
    let c = execute(&mut s, "report.compute", json!({"names": ["Drag force"], "run": 1})).unwrap().json;
    let stored = c["reports"][0]["latest"].as_f64().unwrap();
    assert!(near(stored, latest, 1e-12), "{stored} against {latest}");
    // at an earlier step: the last sample at or before it
    let h = execute(&mut s, "report.history", json!({})).unwrap().json;
    let rows = h["rows"].as_array().unwrap();
    let middle = &rows[rows.len() / 2];
    let at = middle[0].as_f64().unwrap() as u64;
    let c = execute(&mut s, "report.compute", json!({"names": ["Drag force"], "step": at})).unwrap().json;
    assert_eq!(c["reports"][0]["step"].as_u64(), Some(at), "{c}");
    let col = h["columns"].as_array().unwrap().iter().position(|c| c == "Drag force [N]").unwrap();
    assert_eq!(c["reports"][0]["latest"], middle[col], "{c}");

    // report.export: the table as CSV, a line per report
    let path = dir.join("values.csv");
    execute(&mut s, "report.export", json!({ "path": path })).unwrap();
    let csv = std::fs::read_to_string(&path).unwrap();
    let lines: Vec<&str> = csv.lines().collect();
    assert_eq!(lines[0], fluidcraft_api::report_table::HEADINGS.join(","));
    assert_eq!(lines.len(), 6, "a line per report: {csv}");
    assert!(lines[5].starts_with("Frontal area X,") && lines[5].contains(",m²,") && lines[5].contains(",geometry,"), "{csv}");
    assert!(lines[2].starts_with("Drag coefficient,") && lines[2].contains("frontal area along X"), "a coefficient's reference values: {csv}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_display_unit_shows_values_in_it_wherever_they_are_shown() {
    let (mut s, dir) = ball("display-unit");
    let get = |s: &mut Session| execute(s, "report.get", json!({})).unwrap().json["reports"]["Frontal area X"].clone();
    let m2 = get(&mut s)["latest"].as_f64().unwrap();
    // in cm²: report.get, its table, report.compute's line, a plot of it
    let mut o = execute(&mut s, "object.get", json!({"kind": "report", "name": "Frontal area X"})).unwrap().json["object"].clone();
    o["display_unit"] = json!("cm²");
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Frontal area X", "object": o})).unwrap();
    let r = get(&mut s);
    assert_eq!((r["unit"].as_str(), r["si_unit"].as_str()), (Some("cm²"), Some("m²")), "{r}");
    assert!(near(r["latest"].as_f64().unwrap(), m2 * 1e4, 1e-12), "{r}");
    let row = execute(&mut s, "report.get", json!({})).unwrap().json["table"].as_array().unwrap().iter().find(|x| x["name"] == "Frontal area X").cloned().unwrap();
    assert_eq!(row["unit"], "cm²", "{row}");
    let c = execute(&mut s, "report.compute", json!({"names": ["Frontal area X"]})).unwrap().json;
    assert!(c.to_string().contains("cm²"), "{c}");
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Area", "reports": ["Frontal area X"]}})).unwrap();
    let p = execute(&mut s, "plot.render", json!({"name": "Area"})).unwrap().json;
    assert_eq!((p["series"][0]["unit"].as_str(), p["first_axis"].as_str()), (Some("cm²"), Some("Frontal area X [cm²]")), "{p}");
    // the values stay in SI: back to m², the same number
    o["display_unit"] = json!(null);
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Frontal area X", "object": o.clone()})).unwrap();
    let r = get(&mut s);
    assert_eq!((r["latest"].as_f64(), r.get("si_unit")), (Some(m2), None), "{r}");

    // a unit of another kind is refused, and nothing changes
    o["display_unit"] = json!("m/s");
    let e = execute(&mut s, "object.set", json!({"kind": "report", "name": "Frontal area X", "object": o.clone()})).unwrap_err();
    assert!(e.code == "bad_params" && e.message.contains("a speed") && e.message.contains("an area"), "{}", e.message);
    assert_eq!(get(&mut s)["unit"], "m²");
    // one a case file has already is a warning, and other changes go on
    let i = s.case.reports.find("Frontal area X").unwrap();
    s.case.reports.get_mut(i).unwrap().display_unit = Some("m/s".into());
    o["normal"] = json!([0.0, 1.0, 0.0]);
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Frontal area X", "object": o})).unwrap();
    assert!(s.case.issues().iter().any(|i| i.rule == "report.display_unit"));
    let e = execute(&mut s, "report.add", json!({"report": {"name": "Drag in bar", "type": "force", "direction": [1.0, 0.0, 0.0], "display_unit": "bar"}})).unwrap_err();
    assert!(e.message.contains("a pressure"), "{}", e.message);
    execute(&mut s, "report.add", json!({"report": {"name": "Drag in kN", "type": "force", "direction": [1.0, 0.0, 0.0], "display_unit": "kN"}})).unwrap();
    std::fs::remove_dir_all(&dir).ok();
}
