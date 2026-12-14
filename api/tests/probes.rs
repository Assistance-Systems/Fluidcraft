// SPDX-License-Identifier: AGPL-3.0-or-later
//! Point probe and moment reports through a whole run: the values come with every sample,
//! go into samples.csv and read back from a stored run.

use fluidcraft_api::{execute, Session};
use serde_json::json;

#[test]
fn probes_and_moments_follow_the_run_and_read_back() {
    run("cpu");
}

/// On the GPU the probe cells come back with each chunk (a machine without one runs on the CPU).
#[test]
fn probes_on_the_gpu() {
    run("gpu");
}

fn run(device: &str) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-probes-api-{device}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.5, "device": device, "out": dir.join("out"), "speed": 10.0})).unwrap();
    // well to the side of the ball (free stream), and just in front of it (slowed down)
    for (name, at, q) in [("Side", [0.0, 1.5, 0.0], "velocity_x"), ("Front", [-0.65, 0.0, 0.0], "velocity_x"), ("Front p", [-0.65, 0.0, 0.0], "pressure")] {
        execute(&mut s, "report.add", json!({"report": {"name": name, "type": "probe", "at": at, "quantity": q}})).unwrap();
    }
    execute(&mut s, "report.add", json!({"report": {"name": "Mz", "type": "moment", "axis": [0, 0, 1], "about": [0, 1, 0]}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Drag", "type": "force", "direction": [1, 0, 0]}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN);
    println!(
        "probes ({device}, ran on {}): side {:.3} m/s, front {:.3} m/s, front p {:.3} Pa; Mz {:.4} N m, drag {:.4} N",
        st["device"],
        v("Side"),
        v("Front"),
        v("Front p"),
        v("Mz"),
        v("Drag")
    );
    assert!((v("Side") - 10.0).abs() < 2.0, "beside the ball the flow is near the free stream: {}", v("Side"));
    assert!(v("Front") < 0.8 * v("Side"), "in front of the ball the flow slows: {} vs {}", v("Front"), v("Side"));
    assert!(v("Front p") > 0.0, "and the pressure rises: {}", v("Front p"));
    // drag through the origin, 1 m below the axis point on Y: M_z = −(0 − 1) F_x = F_x
    assert!((v("Mz") - v("Drag")).abs() < 0.05 * v("Drag").abs() + 1e-9, "Mz {} against drag {}", v("Mz"), v("Drag"));

    // stored: the columns are there and the report of the stored run reads the same values
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let cols: Vec<String> = g["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap().to_string()).collect();
    for c in ["Mx [N m]", "Side [m/s]", "Front [m/s]", "Front p [Pa]"] {
        assert!(cols.iter().any(|x| x == c), "column {c} in {cols:?}");
    }
    let run = fluidcraft_api::report::StoredRun::load(std::path::Path::new(g["folder"].as_str().unwrap())).unwrap();
    let last = run.samples.last().unwrap();
    let ctx = run.ctx.unwrap();
    for name in ["Side", "Front p", "Mz"] {
        let rep = run.case.reports.iter().find(|x| x.name == name).unwrap();
        let stored = rep.value(last, &ctx);
        assert!((stored - v(name)).abs() <= 1e-6 * v(name).abs().max(1.0), "{name}: stored {stored} live {}", v(name));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
