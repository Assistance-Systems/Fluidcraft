// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs a small sphere case and a speed study on the CPU and writes their HTML pages:
//! `cargo run --release -p fluidcraft-api --example report_demo -- <folder>`.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn main() {
    let dir = std::path::PathBuf::from(std::env::args().nth(1).unwrap_or_else(|| "report-demo".into()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("sphere.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.05, 3)).unwrap();
    let mut s = Session::default();
    let ok = |r: Result<fluidcraft_api::Output, fluidcraft_api::ApiError>| r.unwrap_or_else(|e| panic!("{}", e.message)).json;
    ok(execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})));
    ok(execute(&mut s, "case.set", json!({"speed": 1.0, "cells": 16, "flow_throughs": 2.0, "device": "cpu"})));
    ok(execute(&mut s, "case.save", json!({"path": dir.join("sphere.fluidcraft.toml")})));
    ok(execute(&mut s, "run.start", json!({})));
    ok(execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})));
    for lang in ["en", "nb"] {
        let r = ok(execute(&mut s, "report.html", json!({"path": dir.join(format!("report_{lang}.html")), "lang": lang})));
        println!("{r}");
    }
    ok(execute(
        &mut s,
        "study.start",
        json!({"name": "Sphere: speed sweep", "parameters": [{"key": "speed", "values": {"from": 0.5, "to": 2.0, "count": 4}}], "worst": {"Lift force": "abs_max"}}),
    ));
    while ok(execute(&mut s, "study.status", json!({"wait_s": 30})))["state"] == "running" {}
    for lang in ["en", "nb"] {
        println!("{}", ok(execute(&mut s, "study.report", json!({"path": dir.join(format!("study_{lang}.html")), "lang": lang}))));
    }
}
