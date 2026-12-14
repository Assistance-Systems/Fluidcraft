// SPDX-License-Identifier: AGPL-3.0-or-later
//! One reference-area rule for every solver: coefficients divide by the part's frontal area
//! along X (its shadow, not its bounding box) on the lattice and the finite-volume solvers alike.
//! A Frontal area report gives a projected area without a run, coefficients can take their area
//! from it, a value or the part, and a run keeps the reference values it used.

use fluidcraft::case::{RefArea, ReportKind};
use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::f64::consts::PI;
use std::path::PathBuf;

/// A session with a ball of diameter 1 m, its results in a fresh folder.
fn ball(tag: &str) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-reference-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    (s, dir)
}

/// Within `tol` (relative) of `want`.
fn near(v: f64, want: f64, tol: f64) -> bool {
    (v / want - 1.0).abs() < tol
}

#[test]
fn both_solvers_divide_by_the_balls_shadow() {
    let (mut s, dir) = ball("solvers");
    let lbm = s.report_context().unwrap();
    assert!(near(lbm.frontal_area, PI / 4.0, 0.02), "a circle of diameter 1 m: {lbm:?}");
    assert!(near(lbm.length, 1.0, 0.02), "{lbm:?}");

    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let fv = s.report_context().unwrap();
    assert_eq!((fv.frontal_area, fv.length), (lbm.frontal_area, lbm.length), "the same rule on both solvers");
    // what a finite-volume run takes: before, the bounding box's Y × Z rectangle (1 m², 27 % more)
    let run = fluidcraft_api::fields::fv_reference(&s.case, s.part_box());
    assert_eq!((run.area, run.length), (lbm.frontal_area, lbm.length));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_frontal_area_report_needs_no_run_and_coefficients_take_their_area_from_it() {
    let (mut s, dir) = ball("report");
    execute(&mut s, "report.add", json!({"report": {"name": "Shadow Z", "type": "frontal_area", "normal": [0.0, 0.0, 1.0]}})).unwrap();
    let cd = json!({"name": "Cd", "type": "force_coefficient", "direction": [1.0, 0.0, 0.0], "reference_area": {"report": "Shadow Z"}, "reference_speed": 10.0});
    execute(&mut s, "report.add", json!({ "report": cd })).unwrap();
    let ctx = s.report_context().unwrap();
    let z = ctx.statics.get("Shadow Z").unwrap();
    assert!(near(z, PI / 4.0, 0.02), "{z}");
    let refs = s.case.reports.by_name("Cd").unwrap().reference(&ctx).unwrap();
    assert_eq!((refs.area, refs.area_from.as_str()), (z, "from report \"Shadow Z\""));
    assert_eq!((refs.speed, refs.speed_from.as_str()), (10.0, "set"));
    assert_eq!(refs.density_from, "fluid");

    // back to the part's frontal area through object.set, one undo step
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Cd", "object": {"name": "Cd", "type": "force_coefficient", "direction": [1.0, 0.0, 0.0]}})).unwrap();
    let auto = ReportKind::ForceCoefficient { direction: [1.0, 0.0, 0.0], reference_area: RefArea::Auto, reference_speed: None, reference_density: None };
    assert_eq!(s.case.reports.by_name("Cd").unwrap().kind, auto);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(matches!(&s.case.reports.by_name("Cd").unwrap().kind, ReportKind::ForceCoefficient { reference_area: RefArea::Report { report }, .. } if report == "Shadow Z"));

    // a renamed area report is followed; a deleted one leaves a warning whose fix goes back to the part's area
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Shadow Z", "new_name": "Top view"})).unwrap();
    assert_eq!(s.case.reports.by_name("Cd").unwrap().area_report(), Some("Top view"));
    execute(&mut s, "object.delete", json!({"kind": "report", "name": "Top view"})).unwrap();
    let issue = s.case.issues().into_iter().find(|i| i.rule == "report.reference_area_report").expect("a warning on the coefficient");
    assert!(issue.message.contains("does not exist"), "{}", issue.message);
    let fix = issue.fix.unwrap();
    execute(&mut s, &fix.command, fix.params).unwrap();
    let set = ReportKind::ForceCoefficient { direction: [1.0, 0.0, 0.0], reference_area: RefArea::Auto, reference_speed: Some(10.0), reference_density: None };
    assert_eq!(s.case.reports.by_name("Cd").unwrap().kind, set);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn case_files_from_before_keep_their_reference_area() {
    let old = "name = \"Lift\"\ntype = \"force_coefficient\"\ndirection = [0.0, 0.0, 1.0]\nreference_area = 0.5\n";
    let r: fluidcraft::case::Report = toml::from_str(old).unwrap();
    assert_eq!(r.kind, ReportKind::ForceCoefficient { direction: [0.0, 0.0, 1.0], reference_area: RefArea::Value(0.5), reference_speed: None, reference_density: None });
    let none: fluidcraft::case::Report = serde_json::from_value(json!({"name": "M", "type": "moment_coefficient", "axis": [0.0, 1.0, 0.0], "about": [0.0, 0.0, 0.0], "reference_area": null})).unwrap();
    assert!(matches!(none.kind, ReportKind::MomentCoefficient { reference_area: RefArea::Auto, reference_length: None, .. }));
    // and an automatic one is still written without it
    assert!(!toml::to_string(&none).unwrap().contains("reference"));
    // a case file with an area from a report, as the user guide shows it, reads back the same
    let mut case = fluidcraft::case::Case::default();
    case.reports.add(fluidcraft::case::Report::frontal_area("Frontal area Z", [0.0, 0.0, 1.0]));
    let guide = "name = \"Lift coefficient\"\ntype = \"force_coefficient\"\ndirection = [0.0, 0.0, 1.0]\nreference_area = { report = \"Frontal area Z\" }\nreference_speed = 20.0\n";
    let lift: fluidcraft::case::Report = toml::from_str(guide).unwrap();
    assert_eq!(lift.area_report(), Some("Frontal area Z"));
    case.reports.add(lift);
    let back = fluidcraft::case::Case::from_toml(&case.to_toml().unwrap()).unwrap();
    assert_eq!(back.reports, case.reports);
}

#[test]
fn a_run_keeps_the_reference_values_it_used() {
    let (mut s, dir) = ball("run");
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu"})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Shadow X", "type": "frontal_area", "normal": [1.0, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Cm", "type": "moment_coefficient", "axis": [0.0, 1.0, 0.0], "about": [0.0, 0.0, 0.0], "reference_area": {"report": "Shadow X"}}})).unwrap();
    let before = s.report_context().unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    // the run's own context: the lattice's area is the session's, to the last bit
    let ctx = s.run.as_ref().unwrap().progress(|p| p.ctx).unwrap();
    assert_eq!(ctx, before);
    let reports = &st["reports"];
    assert_eq!(reports["Shadow X"]["latest"].as_f64(), Some(before.frontal_area), "{reports}");
    assert_eq!(reports["Cm"]["reference"]["area_from"], "from report \"Shadow X\"", "{reports}");
    assert_eq!(reports["Cm"]["reference"]["length"].as_f64(), Some(before.length), "{reports}");

    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    let m = &g["manifest"]["reference"];
    assert_eq!(m["area"].as_f64(), Some(before.frontal_area), "{m}");
    assert_eq!(m["reports"]["Shadow X"].as_f64(), Some(before.frontal_area), "{m}");
    // read back: no more guessing the length from the area
    let stored = fluidcraft_api::report::StoredRun::find(&dir.join("out"), None).unwrap();
    assert_eq!(stored.ctx, Some(before));
    std::fs::remove_dir_all(&dir).ok();
}
