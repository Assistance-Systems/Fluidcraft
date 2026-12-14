// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reports added while a run goes, or while it waits with its solution: a finite-volume run
//! samples point probes, surface statistics and statistics of them from its next sample on, so
//! their values and curves start there; until then, and where the running solver cannot take a
//! report as it goes, report.get says when it gets values.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A ball of diameter 1 m in a steady laminar finite-volume run on a coarse mesh, `steps`
/// iterations long.
fn ball(tag: &str, steps: usize) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-reports-during-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.5e-3, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { base_size, prism_layers, .. } } = &mut m.kind {
            *base_size = 0.5;
            *prism_layers = 1;
        }
    }
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": steps}})).unwrap();
    (s, dir)
}

fn add(s: &mut Session, r: Value) {
    execute(s, "report.add", json!({ "report": r })).unwrap_or_else(|e| panic!("{r}: {e}"));
}

/// The values of every report through the run, by column name ("Wake speed [m/s]").
fn history(s: &mut Session) -> impl Fn(&str) -> Vec<f64> {
    let h = execute(s, "report.history", json!({"max_points": 1_000_000})).unwrap().json;
    move |name: &str| {
        let cols: Vec<&str> = h["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
        let k = cols.iter().position(|c| *c == name).unwrap_or_else(|| panic!("{name} in {cols:?}"));
        h["rows"].as_array().unwrap().iter().map(|r| r[k].as_f64().unwrap_or(f64::NAN)).collect()
    }
}

fn pending(s: &mut Session, name: &str) -> Value {
    execute(s, "report.get", json!({})).unwrap().json["reports"][name]["pending"].clone()
}

#[test]
fn reports_added_while_the_run_waits_start_when_it_goes_on() {
    let (mut s, dir) = ball("waits", 10);
    let inlet = s.case.setup.regions.0[0].boundaries.iter().find(|b| format!("{:?}", b.kind).starts_with("Inlet")).map(|b| b.name.clone()).expect("an inlet");
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" && st["can_go_on"] == true, "{st}");

    // added while the run waits with its solution
    add(&mut s, json!({"name": "Wake speed", "type": "probe", "at": [1.0, 0.0, 0.0], "quantity": "speed"}));
    add(&mut s, json!({"name": "Inlet mass flow", "type": "surface", "statistic": "mass_flow", "parts": [inlet]}));
    add(&mut s, json!({"name": "Mean wake speed", "type": "statistic", "of": "Wake speed", "statistic": "mean"}));
    // on a derived part made since the run started: the run has the parts it started with
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Wake plane", "shape": {"type": "plane", "origin": [1.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}}})).unwrap();
    add(&mut s, json!({"name": "Wake flow", "type": "surface", "statistic": "mass_flow", "parts": ["Wake plane"]}));
    for n in ["Wake speed", "Inlet mass flow", "Mean wake speed"] {
        assert_eq!(pending(&mut s, n), "starts at the next sample", "{n}");
    }
    assert_eq!(pending(&mut s, "Wake flow"), "takes effect when the run restarts or resumes");
    // the force on the whole part has values at every sample
    assert!(pending(&mut s, "Drag force").is_null());

    // Run goes on: from its next sample on they have values, and their curves start there
    let r = execute(&mut s, "run.step", json!({"n": 5})).unwrap().json;
    assert_eq!(r["initialized"], false, "{r}");
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let col = history(&mut s);
    let (speed, flow, mean) = (col("Wake speed [m/s]"), col("Inlet mass flow [kg/s]"), col("Mean wake speed [m/s]"));
    assert_eq!(speed.len(), 15, "{speed:?}");
    for (name, v) in [("speed", &speed), ("flow", &flow), ("mean", &mean)] {
        assert!(v[..10].iter().all(|x| x.is_nan()) && v[10..].iter().all(|x| x.is_finite()), "{name}: {v:?}");
    }
    assert!(flow[14] < 0.0, "what comes in through the inlet is negative: {flow:?}");
    // the mean over all samples is over those that have values
    let m = speed[10..].iter().sum::<f64>() / 5.0;
    assert!((mean[14] - m).abs() <= 1e-9 * m.abs(), "{} vs {m}", mean[14]);
    for n in ["Wake speed", "Inlet mass flow", "Mean wake speed"] {
        assert!(pending(&mut s, n).is_null(), "{n}");
    }
    assert_eq!(pending(&mut s, "Wake flow"), "takes effect when the run restarts or resumes");
    // a plot of the probe starts at its first value
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Wake", "reports": ["Wake speed"], "x_axis": "step"}})).unwrap();
    let p = execute(&mut s, "plot.render", json!({"name": "Wake", "width": 400, "height": 300})).unwrap().json;
    let first = execute(&mut s, "report.history", json!({"max_points": 1_000_000})).unwrap().json["rows"][10][0].clone();
    assert_eq!(p["series"][0]["starts_at"], first, "{p}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn reports_added_while_the_run_goes_are_sampled_from_the_next_step() {
    let (mut s, dir) = ball("goes", 400);
    execute(&mut s, "run.start", json!({})).unwrap();
    let step = |s: &mut Session| execute(s, "run.status", json!({"wait_s": 30})).unwrap().json["step"].as_u64().unwrap_or(0);
    let t0 = std::time::Instant::now();
    while step(&mut s) < 3 {
        assert!(t0.elapsed().as_secs() < 300, "the run did not get going");
    }
    add(&mut s, json!({"name": "Wake speed", "type": "probe", "at": [1.0, 0.0, 0.0], "quantity": "speed"}));
    let added = step(&mut s);
    while step(&mut s) < added + 5 {
        assert!(t0.elapsed().as_secs() < 300, "the run stopped going");
    }
    execute(&mut s, "run.stop", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "stopped", "{st}");
    let col = history(&mut s);
    let speed = col("Wake speed [m/s]");
    let n = speed.len();
    // none before it was added, every one from the step after the run took it
    assert!(speed[..3].iter().all(|v| v.is_nan()), "{speed:?}");
    let from = speed.iter().position(|v| v.is_finite()).expect("values");
    assert!(speed[from..].iter().all(|v| v.is_finite()) && n - from >= 4, "{speed:?}");
    assert!(pending(&mut s, "Wake speed").is_null());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_lattice_says_when_it_takes_reports_added_as_it_goes() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-reports-during-lattice-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" && st["can_go_on"] == true, "{st}");
    // a probe from the next sample; a force on named surfaces needs the part's surfaces, which
    // a lattice run finds as it starts when it has reports on them
    add(&mut s, json!({"name": "Probe", "type": "probe", "at": [1.5, 0.0, 0.0], "quantity": "speed"}));
    add(&mut s, json!({"name": "Front force", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": ["*"]}));
    assert_eq!(pending(&mut s, "Probe"), "starts at the next sample");
    assert_eq!(pending(&mut s, "Front force"), "takes effect when the run restarts or resumes");
    // a surface statistic needs the finite-volume solver, which its panel says
    add(&mut s, json!({"name": "Area", "type": "surface", "statistic": "area", "parts": ["Inlet"]}));
    assert!(pending(&mut s, "Area").is_null());
    std::fs::remove_dir_all(&dir).ok();
}
