// SPDX-License-Identifier: AGPL-3.0-or-later
//! Statistics of reports over a window of samples: statistic reports (mean, maximum, … of another
//! report over all samples, the last N, the last T seconds, or from a step or a time on) and
//! `average_over` on any report, through report.add, a run, report.history, report.get and the
//! plots; renames follow, and a statistic of itself is refused with the loop named.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::PathBuf;

/// A ball of diameter 1 m on a coarse lattice, with the case's own reports (Drag force, …).
fn ball(tag: &str) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-statistics-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    (s, dir)
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1e-12) + 1e-12
}

#[test]
fn statistics_of_a_report_follow_its_samples() {
    let (mut s, dir) = ball("follow");
    let add = |s: &mut Session, r: serde_json::Value| execute(s, "report.add", json!({ "report": r })).unwrap();
    add(&mut s, json!({"name": "Mean drag", "type": "statistic", "of": "Drag force", "statistic": "mean"}));
    add(&mut s, json!({"name": "Largest drag", "type": "statistic", "of": "Drag force", "statistic": "maximum", "window": {"last_samples": 3}}));
    add(&mut s, json!({"name": "Drag, averaged", "type": "force", "direction": [1.0, 0.0, 0.0], "average_over": {"last_samples": 4}}));
    // a statistic of a statistic, in kN
    add(&mut s, json!({"name": "Spread of the mean", "type": "statistic", "of": "Mean drag", "statistic": "standard_deviation", "display_unit": "kN"}));
    // the unit comes from the report it is taken of
    let o = execute(&mut s, "object.get", json!({"kind": "report", "name": "Mean drag"})).unwrap().json["object"].clone();
    assert_eq!((o["type"].as_str(), o["unit"].as_str(), o["window"].as_str()), (Some("statistic"), Some("N"), Some("all")), "{o}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    // every sample's values, as report.history (and export.forces) give them
    let h = execute(&mut s, "report.history", json!({"max_points": 1_000_000})).unwrap().json;
    let cols: Vec<&str> = h["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
    let col = |name: &str| -> Vec<f64> {
        let k = cols.iter().position(|c| *c == name).unwrap_or_else(|| panic!("{name} in {cols:?}"));
        h["rows"].as_array().unwrap().iter().map(|r| r[k].as_f64().unwrap_or(f64::NAN)).collect()
    };
    let drag = col("Drag force [N]");
    let n = drag.len();
    assert!(n >= 5, "{n} samples");
    let (mean, largest, averaged, spread) = (col("Mean drag [N]"), col("Largest drag [N]"), col("Drag, averaged [N]"), col("Spread of the mean [kN]"));
    for i in 0..n {
        let all = &drag[..=i];
        let m = all.iter().sum::<f64>() / all.len() as f64;
        assert!(near(mean[i], m), "mean at {i}: {} vs {m}", mean[i]);
        let last3 = &drag[i.saturating_sub(2)..=i];
        assert!(near(largest[i], last3.iter().copied().fold(f64::MIN, f64::max)), "max at {i}");
        let last4 = &drag[i.saturating_sub(3)..=i];
        assert!(near(averaged[i], last4.iter().sum::<f64>() / last4.len() as f64), "running mean at {i}");
    }
    // the spread of the running mean, in kN
    let m = mean.iter().sum::<f64>() / n as f64;
    let sd = (mean.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / n as f64).sqrt();
    assert!((spread[n - 1] * 1000.0 - sd).abs() < 1e-6 * sd.max(1e-9), "{} kN vs {sd} N", spread[n - 1]);

    // the table: a statistic's latest value is its value over its window at the last sample;
    // a report averaged over a window takes its mean, minimum and maximum over that window
    let g = execute(&mut s, "report.get", json!({})).unwrap().json;
    let row = |name: &str| g["reports"][name].clone();
    assert!(near(row("Mean drag")["latest"].as_f64().unwrap(), mean[n - 1]), "{}", row("Mean drag"));
    let a = row("Drag, averaged");
    let last4 = &drag[n - 4..];
    assert!(near(a["latest"].as_f64().unwrap(), last4.iter().sum::<f64>() / 4.0), "{a}");
    assert!(near(a["mean_over_window"].as_f64().unwrap(), last4.iter().sum::<f64>() / 4.0), "{a}");
    assert!(near(a["max_over_window"].as_f64().unwrap(), last4.iter().copied().fold(f64::MIN, f64::max)), "{a}");
    assert!(near(a["min_over_window"].as_f64().unwrap(), last4.iter().copied().fold(f64::MAX, f64::min)), "{a}");
    assert_eq!((a["samples"].as_u64(), a["window"].as_str()), (Some(4), Some("the last 4 samples")), "{a}");
    assert!(a.get("mean_last_quarter").is_none(), "{a}");

    // plotted beside the drag: its latest value is the mean of every sample
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Drag and its mean", "reports": ["Drag force", "Mean drag"]}})).unwrap();
    let p = execute(&mut s, "plot.render", json!({"name": "Drag and its mean", "width": 400, "height": 300})).unwrap().json;
    let series = p["series"].as_array().unwrap();
    assert_eq!(series[1]["name"], "Mean drag");
    assert!(near(series[1]["latest"].as_f64().unwrap(), mean[n - 1]), "{p}");
    assert_eq!(series[1]["points"], n);

    // a window from a step on: nothing before it
    let mid = h["rows"][n / 2][0].as_f64().unwrap() as u64;
    add(&mut s, json!({"name": "Mean since the middle", "type": "statistic", "of": "Drag force", "statistic": "mean", "window": {"since_step": mid}}));
    let c = execute(&mut s, "report.compute", json!({"names": ["Mean since the middle"]})).unwrap().json;
    let tail = &drag[n / 2..];
    assert!(near(c["reports"][0]["latest"].as_f64().unwrap(), tail.iter().sum::<f64>() / tail.len() as f64), "{c}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn statistics_follow_renames_and_refuse_loops() {
    let (mut s, dir) = ball("loops");
    let add = |s: &mut Session, r: serde_json::Value| execute(s, "report.add", json!({ "report": r }));
    let e = add(&mut s, json!({"name": "Odd", "type": "statistic", "of": "Nothing", "statistic": "mean"})).unwrap_err().to_string();
    assert!(e.contains("\"Nothing\", which is not a report of the case") && e.contains("\"Drag force\""), "{e}");
    add(&mut s, json!({"name": "A", "type": "statistic", "of": "Drag force", "statistic": "mean"})).unwrap();
    add(&mut s, json!({"name": "B", "type": "statistic", "of": "A", "statistic": "rms", "window": {"last_time": 0.5}})).unwrap();
    // A of B, which is of A: refused, the loop named
    let mut a = execute(&mut s, "object.get", json!({"kind": "report", "name": "A"})).unwrap().json["object"].clone();
    a["of"] = json!("B");
    let e = execute(&mut s, "object.set", json!({"kind": "report", "name": "A", "object": a})).unwrap_err().to_string();
    assert!(e.contains("a loop: \"A\" uses \"B\", which uses \"A\""), "{e}");
    // and of itself
    a["of"] = json!("A");
    let e = execute(&mut s, "object.set", json!({"kind": "report", "name": "A", "object": a})).unwrap_err().to_string();
    assert!(e.contains("which is not a report of the case"), "{e}");
    // the case is as it was
    let a = execute(&mut s, "object.get", json!({"kind": "report", "name": "A"})).unwrap().json["object"].clone();
    assert_eq!(a["of"], "Drag force");

    // renames follow; a statistic takes the unit of the report it is set to
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag force", "new_name": "Drag"})).unwrap();
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "A", "new_name": "Mean drag"})).unwrap();
    let b = execute(&mut s, "object.get", json!({"kind": "report", "name": "B"})).unwrap().json["object"].clone();
    assert_eq!((b["of"].as_str(), b["unit"].as_str()), (Some("Mean drag"), Some("N")), "{b}");
    let mut m = execute(&mut s, "object.get", json!({"kind": "report", "name": "Mean drag"})).unwrap().json["object"].clone();
    assert_eq!(m["of"], "Drag");
    m["of"] = json!("Drag coefficient");
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Mean drag", "object": m})).unwrap();
    let m = execute(&mut s, "object.get", json!({"kind": "report", "name": "Mean drag"})).unwrap().json["object"].clone();
    assert!(m["unit"].is_null(), "a coefficient has no unit: {m}");
    // undo puts it back on the drag
    execute(&mut s, "case.undo", json!({})).unwrap();
    let m = execute(&mut s, "object.get", json!({"kind": "report", "name": "Mean drag"})).unwrap().json["object"].clone();
    assert_eq!((m["of"].as_str(), m["unit"].as_str()), (Some("Drag"), Some("N")), "{m}");
    // a statistic of a report that is deleted has no value; the case check says why
    execute(&mut s, "object.delete", json!({"kind": "report", "name": "Drag"})).unwrap();
    let issues = execute(&mut s, "case.check", json!({})).unwrap().json.to_string();
    assert!(issues.contains("report.statistic_of_missing"), "{issues}");
    std::fs::remove_dir_all(&dir).ok();
}
