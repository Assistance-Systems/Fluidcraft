// SPDX-License-Identifier: AGPL-3.0-or-later
//! The HTML report and a parameter study, driven through the command layer as an agent would.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-report-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn setup(dir: &std::path::Path) -> Session {
    let p = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&p, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    // runs are stored under the test's own folder
    s.case.tunnel.out = dir.join("out");
    execute(&mut s, "geometry.import", json!({"path": p, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 2.0, "cells": 8, "flow_throughs": 0.1, "device": "cpu"})).unwrap();
    s
}

#[test]
fn report_before_and_after_a_run() {
    let dir = tmp("html");
    let mut s = setup(&dir);
    // before a run: settings and preflight only
    let r = execute(&mut s, "report.html", json!({"path": dir.join("before.html")})).unwrap().json;
    let page = std::fs::read_to_string(dir.join("before.html")).unwrap();
    assert!(page.starts_with("<!doctype html>") && page.contains("not run"), "{r}");

    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap();
    let r = execute(&mut s, "report.html", json!({"path": dir.join("after.html"), "lang": "nb"})).unwrap().json;
    assert_eq!(r["fidelity"], "preview", "8 cells across the part is a preview: {r}");
    assert!(r["goals"]["Drag coefficient"]["mean"].as_f64().unwrap().is_finite(), "{r}");
    assert_eq!(r["input_hash"].as_str().unwrap().len(), 64);
    let page = std::fs::read_to_string(dir.join("after.html")).unwrap();
    for want in ["Resultater", "Tidssteg", "auto", "data:image/png;base64,", "<svg", "Kvalitetssikring", "Lagret kjøring", "Målt over cellene"] {
        assert!(page.contains(want), "missing {want}");
    }
    // the measured resolution from the run's own fields: Δx/η per grid level
    let res = execute(&mut s, "resolution.check", json!({})).unwrap().json;
    let f = &res["field"];
    assert!(f["levels"].as_array().is_some_and(|l| !l.is_empty()), "{res}");
    assert!(f["overall"][1].as_f64().unwrap() > 0.0, "{res}");
    // the report reads the run back from its run folder: the same numbers as the live run
    assert_eq!(r["run"], 1, "{r}");
    let live = r["goals"]["Drag coefficient"]["mean"].as_f64().unwrap();
    // a fresh session (nothing in memory) reports on the stored run alone
    let mut fresh = Session::default();
    fresh.case.tunnel.out = dir.join("out");
    let r2 = execute(&mut fresh, "report.html", json!({"path": dir.join("stored.html"), "run": 1})).unwrap().json;
    assert_eq!(r2["run"], 1);
    let stored = r2["goals"]["Drag coefficient"]["mean"].as_f64().unwrap();
    assert!((stored - live).abs() <= 1e-9 * live.abs().max(1.0), "stored {stored} vs live {live}");
    assert!(execute(&mut fresh, "report.html", json!({"path": dir.join("x.html"), "run": 99})).is_err());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn plan_and_run_a_study() {
    let dir = tmp("study");
    let mut s = setup(&dir);
    let bad = execute(&mut s, "study.plan", json!({"parameters": [{"key": "colour", "values": [1]}]})).unwrap_err();
    assert!(bad.message.contains("speed"), "the error lists the keys that can vary: {}", bad.message);
    let bad = execute(&mut s, "study.plan", json!({"parameters": [{"key": "cells", "values": [8.5]}]})).unwrap_err();
    assert!(bad.message.contains("whole"));

    let params = json!([{"key": "speed", "values": {"from": 1.0, "to": 3.0, "count": 3}}, {"key": "cells", "values": [8, 10]}]);
    let plan = execute(&mut s, "study.plan", json!({"parameters": params})).unwrap().json;
    assert_eq!(plan["count"], 6, "{plan}");
    assert_eq!(plan["invalid"], 0, "{plan}");
    assert_eq!(plan["variants"][1]["settings"]["cells"], 10);
    let one = execute(&mut s, "study.plan", json!({"parameters": params, "design": "one_at_a_time"})).unwrap().json;
    assert_eq!(one["count"], 4, "{one}");

    let speed = json!([{"key": "speed", "values": [1.0, 3.0]}]);
    // load cases, of which the one with the largest force governs the design
    execute(&mut s, "study.start", json!({"parameters": speed, "name": "Speed sweep", "worst": {"Drag force": "max"}})).unwrap();
    // a run cannot start while the study has the solver
    assert!(execute(&mut s, "run.start", json!({})).is_err());
    let mut st = json!(null);
    for _ in 0..60 {
        st = execute(&mut s, "study.status", json!({"wait_s": 10})).unwrap().json;
        if st["state"] != "running" {
            break;
        }
    }
    assert_eq!(st["state"], "finished", "{st}");
    assert_eq!(st["done"], 2);
    // drag grows with speed: the faster variant is the worst for drag force
    let env = &st["envelope"]["goals"];
    let drag = env.as_array().unwrap().iter().find(|g| g["goal"] == "Drag force").unwrap();
    assert_eq!(drag["worst_variant"], "V02", "{st}");
    // the speed leaves the part's area as it is, so the coefficient the run settles on goes first
    assert_eq!(st["goals"], json!(["Drag coefficient", "Drag force"]), "{st}");
    // every variant's goals come from its own stored run
    let runs: Vec<u64> = st["outcomes"].as_array().unwrap().iter().map(|o| o["run"].as_u64().expect("stored run")).collect();
    assert_eq!(runs.len(), 2);
    assert_ne!(runs[0], runs[1]);
    // the session's own case is untouched
    assert_eq!(execute(&mut s, "case.get", json!({})).unwrap().json["tunnel"]["speed_m_s"], 2.0);

    execute(&mut s, "study.report", json!({"path": dir.join("study.html")})).unwrap();
    let page = std::fs::read_to_string(dir.join("study.html")).unwrap();
    assert!(page.contains("Speed sweep") && page.contains("Governing variant") && page.contains("<svg"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn resolution_check() {
    let dir = tmp("res");
    let mut s = setup(&dir);
    let r = execute(&mut s, "resolution.check", json!({})).unwrap().json;
    let ids: Vec<&str> = r["criteria"].as_array().unwrap().iter().map(|c| c["id"].as_str().unwrap()).collect();
    for want in ["res.dns", "res.les", "res.taylor", "res.wall", "res.boundary_layer", "res.cells_on_body"] {
        assert!(ids.contains(&want), "{want} missing: {r}");
    }
    // 8 cells across a 1 m ball at 2 m/s in air: far from DNS
    let dns = r["criteria"].as_array().unwrap().iter().find(|c| c["id"] == "res.dns").unwrap();
    assert!(dns["ratio"].as_f64().unwrap() > 100.0, "{dns}");
    // an override shows up as a user value
    let r = execute(&mut s, "resolution.check", json!({"dissipation": 1.0, "lang": "nb"})).unwrap().json;
    assert!(r["scales"].as_array().unwrap().iter().any(|x| x["value"]["source"]["kind"] == "user"), "{r}");
    assert!(r["verdict"].as_str().unwrap().contains("gitteret"), "{r}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn uncertainty_from_a_grid_family() {
    let dir = tmp("unc");
    let mut s = setup(&dir);
    assert!(execute(&mut s, "uncertainty.estimate", json!({})).is_err());
    execute(&mut s, "study.start", json!({"parameters": [{"key": "cells", "values": [8, 10, 12]}]})).unwrap();
    for _ in 0..60 {
        if execute(&mut s, "study.status", json!({"wait_s": 10})).unwrap().json["state"] != "running" {
            break;
        }
    }
    let u = execute(&mut s, "uncertainty.estimate", json!({})).unwrap().json;
    let est = u["estimates"].as_array().unwrap();
    assert!(!est.is_empty(), "{u}");
    for e in est {
        assert!(["monotonic", "oscillatory", "divergent", "converged"].contains(&e["convergence"].as_str().unwrap()), "{e}");
        assert!(!e["rule"].as_str().unwrap().is_empty());
    }
    let r = execute(&mut s, "report.html", json!({"path": dir.join("r.html")})).unwrap();
    assert!(r.json["wrote"].is_string());
    assert!(std::fs::read_to_string(dir.join("r.html")).unwrap().contains("Numerical uncertainty"));
    std::fs::remove_dir_all(&dir).ok();
}
