// SPDX-License-Identifier: AGPL-3.0-or-later
//! Stored runs read back once the case is reopened, as STAR-CCM+ and Fluent show a saved
//! simulation's plots: the residuals a run kept (`residuals.csv`), drawn again by its residual
//! plot in each normalisation and in the HTML report; and the plots, Report values, report
//! histories and exports of a case opened again, from its newest run until it runs.

use fluidcraft::case::Normalisation;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A laminar steady finite-volume case around a ball on an 8 × 4 × 4 block mesh, stopping at
/// `steps` iterations, results in `dir/out`.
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
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": steps}})).unwrap();
    s
}

fn numbers(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap_or(f64::NAN)).collect()
}

#[test]
fn a_runs_residuals_are_kept_and_plotted_again_after_reopening() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-stored-residuals-{}", std::process::id()));
    let mut s = steady_ball(&dir, 12);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let rows = s.run.as_ref().unwrap().progress(|p| p.residuals.clone());
    assert_eq!(rows.len(), 12);
    let live = execute(&mut s, "plot.data", json!({"name": "Residuals"})).unwrap().json;
    assert!(live["series"].as_array().unwrap().len() >= 4, "{live}");
    // the run folder says it kept them
    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    assert_eq!(g["residuals"], true, "{g}");
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();

    // reopened, with no run in the session: the stored run's residual plot is the one the run drew
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({ "path": path })).unwrap();
    assert!(t.run.is_none());
    let back = execute(&mut t, "plot.data", json!({"name": "Residuals", "run": 1})).unwrap().json;
    assert_eq!(back["series"], live["series"], "the residuals read back are the ones the run measured");
    // and in each normalisation the plot can be set to afterwards
    for (n, word) in [(Normalisation::First5, "first_5"), (Normalisation::Off, "off")] {
        execute(&mut t, "monitor.normalisation", json!({"name": "Residuals", "normalisation": word})).unwrap();
        let d = execute(&mut t, "plot.data", json!({"name": "Residuals", "run": 1})).unwrap().json;
        for series in d["series"].as_array().unwrap() {
            let name = series["name"].as_str().unwrap();
            let want: Vec<f64> = rows.iter().map(|r| r.value(r.values.iter().position(|x| x.field == name).unwrap(), n).unwrap()).collect();
            assert_eq!(numbers(&series["y"]), want, "{word}: {name}");
        }
    }

    // the HTML report of the stored run draws them
    let html = dir.join("report.html");
    execute(&mut t, "report.html", json!({"path": html, "run": 1, "scenes": false})).unwrap();
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("aria-label=\"Residuals\"") && !page.contains("Residuals: no data"), "the residual plot has its curves");
    let _ = std::fs::remove_dir_all(&dir);
}

fn close(a: &Value, b: &Value) -> bool {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => (x - y).abs() <= 1e-12 * x.abs().max(y.abs()).max(1e-300),
        _ => a == b,
    }
}

#[test]
fn a_case_opened_again_shows_its_newest_run_in_plots_report_values_and_exports() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-stored-history-{}", std::process::id()));
    let mut s = steady_ball(&dir, 10);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let live = execute(&mut s, "report.get", json!({})).unwrap().json;
    assert_eq!(live["from_run"], json!({"run": 1, "stored": false}), "{live}");
    let history = execute(&mut s, "report.history", json!({})).unwrap().json;
    let forces = execute(&mut s, "plot.data", json!({"name": "Force monitor"})).unwrap().json;
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();

    // opened again: the Report values, the plots and the exports read run 1 and say so
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({ "path": path })).unwrap();
    assert!(t.reads_stored_run());
    let g = execute(&mut t, "report.get", json!({})).unwrap().json;
    assert_eq!((&g["from_run"]["run"], &g["from_run"]["stored"], &g["state"], &g["step"]), (&json!(1), &json!(true), &json!("finished"), &json!(10)), "{g}");
    for (a, b) in live["table"].as_array().unwrap().iter().zip(g["table"].as_array().unwrap()) {
        assert_eq!(a["name"], b["name"]);
        assert_eq!(b["source"], if a["source"] == "geometry" { "geometry" } else { "run 1" }, "{b}");
        for k in ["latest", "mean", "min", "max", "samples"] {
            assert!(close(&a[k], &b[k]), "{}: {k} {} live, {} stored", a["name"], a[k], b[k]);
        }
    }
    let h = execute(&mut t, "report.history", json!({})).unwrap().json;
    assert_eq!((&h["columns"], &h["total_samples"], &h["from_run"]["run"]), (&history["columns"], &history["total_samples"], &json!(1)), "{h}");
    for (a, b) in history["rows"].as_array().unwrap().iter().zip(h["rows"].as_array().unwrap()) {
        assert!(a.as_array().unwrap().iter().zip(b.as_array().unwrap()).all(|(x, y)| close(x, y)), "{a} live, {b} stored");
    }
    let p = execute(&mut t, "plot.data", json!({"name": "Force monitor"})).unwrap().json;
    assert_eq!(p["from_run"], json!({"run": 1, "stored": true}), "{p}");
    for (a, b) in forces["series"].as_array().unwrap().iter().zip(p["series"].as_array().unwrap()) {
        assert_eq!((&a["name"], &a["points"]), (&b["name"], &b["points"]));
        assert!(numbers(&a["y"]).iter().zip(numbers(&b["y"])).all(|(x, y)| (x - y).abs() <= 1e-12 * x.abs().max(1e-300)), "{a} live, {b} stored");
    }
    let csv = dir.join("forces.csv");
    let e = execute(&mut t, "export.forces", json!({ "path": csv })).unwrap().json;
    assert_eq!(e["from_run"]["run"], 1, "{e}");
    let text = std::fs::read_to_string(&csv).unwrap();
    assert!(text.lines().next().unwrap().contains("Drag force [N]") && text.lines().count() == 11, "{text}");
    let e = execute(&mut t, "report.export", json!({"path": dir.join("values.csv")})).unwrap().json;
    assert_eq!(e["from_run"]["run"], 1, "{e}");
    let c = execute(&mut t, "report.compute", json!({"names": ["Drag force"]})).unwrap().json;
    assert!(c["lines"][0].as_str().unwrap().contains("(run 1, step 10)"), "{c}");
    // a run that is not there
    let e = execute(&mut t, "report.get", json!({"run": 7})).unwrap_err();
    assert!(e.message.contains("no run 7"), "{}", e.message);

    // once it runs, the plots and values are its own run's
    execute(&mut t, "run.start", json!({})).unwrap();
    execute(&mut t, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap();
    assert!(!t.reads_stored_run());
    let g = execute(&mut t, "report.get", json!({})).unwrap().json;
    assert_eq!(g["from_run"], json!({"run": 2, "stored": false}), "{g}");
    // and once its solution is cleared they start again, without going back to a stored run
    execute(&mut t, "run.clear", json!({})).unwrap();
    let g = execute(&mut t, "report.get", json!({})).unwrap().json;
    assert_eq!(g["state"], "no run", "{g}");
    let p = execute(&mut t, "plot.data", json!({"name": "Force monitor"})).unwrap().json;
    assert!(p["series"].as_array().unwrap().iter().all(|x| x["points"] == 0), "{p}");
    // run 1 can still be asked for
    let g = execute(&mut t, "report.history", json!({"run": 1})).unwrap().json;
    assert_eq!(g["total_samples"], 10, "{g}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_reopened_cases_report_draws_the_stored_runs_plots_and_leaves_out_the_unticked_ones() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-plots-{}", std::process::id()));
    let mut s = steady_ball(&dir, 10);
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();

    // reopened with no run in the session and no run named: the newest stored run's residuals
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({ "path": path })).unwrap();
    assert!(t.run.is_none());
    let html = dir.join("report.html");
    execute(&mut t, "report.html", json!({"path": html, "scenes": false})).unwrap();
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("aria-label=\"Residuals\"") && !page.contains("Residuals: no data"), "the residual plot has its curves");

    // every plot is in the report until it is unticked; a histogram plot is drawn from the run's fields
    assert!(t.case.monitors.iter().all(|m| m.in_report));
    let region = t.case.setup.regions.iter().next().map(|r| r.name.clone()).unwrap();
    execute(&mut t, "plot.add", json!({"type": "histogram", "name": "Sizes", "field": "Cell size", "parts": [region], "bins": 6})).unwrap();
    execute(&mut t, "report.html", json!({"path": html, "scenes": false})).unwrap();
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("aria-label=\"Sizes\""), "the histogram is drawn");

    // unticked: left out, residuals and histograms alike; kept with the case only when off
    for name in ["Residuals", "Sizes"] {
        let mut m = execute(&mut t, "object.get", json!({"kind": "monitor", "name": name})).unwrap().json["object"].clone();
        m["in_report"] = json!(false);
        execute(&mut t, "object.set", json!({"kind": "monitor", "name": name, "object": m})).unwrap();
    }
    execute(&mut t, "report.html", json!({"path": html, "scenes": false})).unwrap();
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(!page.contains("aria-label=\"Residuals\"") && !page.contains("aria-label=\"Sizes\""), "unticked plots stay out");
    let toml = t.case.to_toml().unwrap();
    assert_eq!(toml.matches("in_report = false").count(), 2, "{toml}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_report_has_a_run_section_with_the_mesh_numerics_timing_ending_and_residual_falls() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-run-{}", std::process::id()));
    let mut s = steady_ball(&dir, 10);
    // one number of the numerics is yours, the rest automatic; a step time report measures the time
    execute(&mut s, "value.set", json!({"node": "solver", "field": "momentum_relaxation", "value": 0.5})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Step time", "type": "system", "quantity": "step_time"}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();

    // reopened with no run in memory: the section is read from the stored run
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({ "path": path })).unwrap();
    let html = dir.join("report.html");
    execute(&mut t, "report.html", json!({"path": html, "scenes": false})).unwrap();
    let page = std::fs::read_to_string(&html).unwrap();
    for want in ["id=\"run\"", "<h3>Mesh</h3>", "<h3>Numerics</h3>", "Momentum under-relaxation", "<h3>Time and memory</h3>", "Iterations", "Wall time per iteration", "mean of the step time report", "<h3>How the run ended</h3>", "<h3>Residuals: how far they fell</h3>", "orders of magnitude"] {
        assert!(page.contains(want), "the Run section lacks \"{want}\"");
    }
    // memory was not measured (no memory report): said so, no number made up
    assert!(page.contains("Peak memory") && page.contains("not measured"));
    // the value set by hand is marked yours, an automatic one automatic
    let row = |label: &str| page.split(label).nth(1).and_then(|r| r.split("</tr>").next()).unwrap_or_default().to_string();
    assert!(row("Momentum under-relaxation").contains(">yours<"), "{}", row("Momentum under-relaxation"));
    assert!(row("Pressure under-relaxation").contains(">automatic<"), "{}", row("Pressure under-relaxation"));
    // the same in Norwegian
    execute(&mut t, "report.html", json!({"path": html, "scenes": false, "lang": "nb"})).unwrap();
    let nb = std::fs::read_to_string(&html).unwrap();
    assert!(nb.contains("Klokketid per iterasjon") && nb.contains("ikke målt") && nb.contains("størrelsesordener"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A case opened again stands on the validity ladder where its newest run left it, for as long as
/// it is as that run was made.
#[test]
fn a_case_opened_again_is_judged_by_its_newest_run() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-stored-checks-{}", std::process::id()));
    let mut s = steady_ball(&dir, 60);
    execute(&mut s, "report.add", json!({"report": {"name": "Speed ahead", "type": "probe", "at": [-1.0, 0.0, 0.0], "quantity": "velocity_x"}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap();
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();
    let judged = |s: &mut Session| execute(s, "advice.list", json!({})).unwrap().json;
    let live = judged(&mut s);
    assert_eq!(live["run_checked"], true, "{live}");
    let ran = s.advice_facts().run.unwrap();

    let open = || {
        let mut t = Session::default();
        execute(&mut t, "case.open", json!({ "path": path })).unwrap();
        assert!(t.reads_stored_run());
        t
    };
    let mut t = open();
    let again = judged(&mut t);
    assert_eq!((&again["verdict"], &again["run_checked"]), (&live["verdict"], &json!(true)), "{again}");
    let kept = t.advice_facts().run.unwrap();
    assert_eq!((kept.finished, kept.steady, kept.steps), (true, ran.steady, 60));
    assert!(!ran.settled.is_empty() && kept.settled == ran.settled, "{:?} {:?}", kept.settled, ran.settled);
    assert!(ran.residual_drop.is_some() && kept.residual_drop.map(|d| d.0) == ran.residual_drop.map(|d| d.0));

    // whether its answer has settled is judged again from the values it stored, as the table of values
    // does, also where another version of the program found something else
    let checks = dir.join("out/runs/001/checks.json");
    let mut other: Value = serde_json::from_str(&std::fs::read_to_string(&checks).unwrap()).unwrap();
    other["settled"] = json!([{"report": "Drag force: Part/Wheel", "mean": 38.0, "spread": 0.06, "drift": 0.01}]);
    std::fs::write(&checks, other.to_string()).unwrap();
    assert_eq!(open().advice_facts().run.unwrap().settled, ran.settled);

    // with another speed it is a case that has not run; with other criteria, one that may go on
    execute(&mut t, "case.set", json!({"speed": 2.0})).unwrap();
    assert_eq!((t.advice_facts().run, judged(&mut t)["run_checked"].clone()), (None, json!(false)));
    execute(&mut t, "case.undo", json!({})).unwrap();
    execute(&mut t, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 90}})).unwrap();
    assert!(t.advice_facts().run.is_some());

    // one that went on and was cut short
    let file = dir.join("out/runs/001/run.json");
    let ended = std::fs::read_to_string(&file).unwrap();
    let mut going: Value = serde_json::from_str(&ended).unwrap();
    going["finished_ms"] = json!(null);
    std::fs::write(&file, going.to_string()).unwrap();
    assert_eq!(open().advice_facts().run, None);
    std::fs::write(&file, ended).unwrap();
    assert!(open().advice_facts().run.is_some());

    // a run made before the checks were kept
    std::fs::remove_file(checks).unwrap();
    assert_eq!(open().advice_facts().run, None);
    let _ = std::fs::remove_dir_all(&dir);
}
