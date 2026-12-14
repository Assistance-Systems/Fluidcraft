// SPDX-License-Identifier: AGPL-3.0-or-later
//! A refined sphere run and its report with the measured resolution per grid level.
//! `cargo run --release -p fluidcraft-api --example resolution_field_demo -- <dir> [nb]`

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn main() {
    let dir = std::path::PathBuf::from(std::env::args().nth(1).unwrap_or_else(|| "resolution-demo".into()));
    let lang = std::env::args().nth(2).unwrap_or_else(|| "en".into());
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "cells": 24, "flow_throughs": 1.0, "device": "cpu", "refinement": {"mode": "fixed", "levels": 2, "wake": 1.0}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 1800, "until_end": true})).unwrap();
    let r = execute(&mut s, "report.html", json!({"path": dir.join(format!("report_{lang}.html")), "lang": lang})).unwrap().json;
    println!("{r}");
    let res = execute(&mut s, "resolution.check", json!({})).unwrap().json;
    println!("{}", serde_json::to_string_pretty(&res["field"]).unwrap());
}
