// SPDX-License-Identifier: AGPL-3.0-or-later
//! Physics zones in a lattice Boltzmann run through the commands (what Studio and an agent do), on the CPU: a
//! hedge and a fan act in the flow and say what they did, and what the lattice leaves out is said before the run.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A ball of 1 m in a new case's wind tunnel at 5 m/s, on a small lattice.
fn tunnel(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "device": "cpu", "speed": 5.0, "flow_throughs": 100.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Few hundred", "type": "steps", "steps": 400}})).unwrap();
    s
}

fn add(s: &mut Session, name: &str, shape: Value, model: Value) {
    execute(s, "zone.add", json!({"region": "Tunnel", "zone": {"name": name, "shape": shape, "model": model}})).unwrap();
}

/// Rules of the case's problems and of the advice on it, with the node each is at.
fn said(s: &mut Session) -> Vec<(String, String)> {
    let issues = execute(s, "case.check", json!({})).unwrap().json["issues"].clone();
    let advice = execute(s, "advice.list", json!({})).unwrap().json["advice"].clone();
    let of = |v: &Value| v.as_array().unwrap().iter().map(|i| (i["rule"].as_str().unwrap_or("").to_string(), i["node"].to_string())).collect::<Vec<_>>();
    [of(&issues), of(&advice)].concat()
}

#[test]
fn a_hedge_and_a_fan_act_in_a_lattice_run() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-zones-{}", std::process::id()));
    let mut s = tunnel(&dir);
    // a hedge 0.3 m thick before the ball, and a fan 1.2 m across behind it that would move 20 m³/s against nothing
    add(&mut s, "Hedge", json!({"type": "box", "min": [-1.6, -1.0, -1.0], "max": [-1.3, 1.0, 0.0]}), json!({"type": "vegetation", "plant": "hedge"}));
    let round = |x: f64| json!({"type": "cylinder", "centre": [x, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.6, "length": 0.2});
    add(&mut s, "Fan", round(2.0), json!({"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 60.0}, {"flow": 20.0, "pressure_rise": 0.0}]}));
    let v = said(&mut s);
    let has = |v: &[(String, String)], rule: &str, zone: &str| v.iter().any(|(r, n)| r == rule && n.contains(zone));
    // they act: only their cells are few
    assert!(!v.iter().any(|(r, _)| r == "bp.vegetation.solver" || r == "solver.zone_lattice"), "{v:?}");
    assert!(has(&v, "bp.disk.cells", "Fan") && has(&v, "bp.vegetation.cells_across", "Hedge"), "{v:?}");
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let notes: Vec<&str> = st["notes"].as_array().unwrap().iter().filter_map(|n| n.as_str()).collect();
    let line = |zone: &str| *notes.iter().find(|n| n.starts_with(&format!("Zone {zone}: "))).unwrap_or_else(|| panic!("nothing of {zone} in {notes:?}"));
    println!("{}\n{}", line("Hedge"), line("Fan"));
    let number = |line: &str, label: &str| line.split_once(&format!("{label} ")).unwrap_or_else(|| panic!("no {label} in {line}")).1.split_whitespace().next().unwrap().parse::<f64>().unwrap();
    assert!(number(line("Hedge"), "force x") > 0.5 && line("Hedge").ends_with("(mean over the last quarter of the run)"), "{}", line("Hedge"));
    // the fan runs on its curve
    let (flow, rise) = (number(line("Fan"), "Volume flow"), number(line("Fan"), "Pressure rise"));
    assert!((rise - 3.0 * (20.0 - flow)).abs() < 0.3 && flow > 5.0 * 1.13, "{}", line("Fan"));
    // the start of the run says that its cells are few
    assert!(notes.iter().any(|n| n.starts_with("fan \"Fan\" has about 5 cells along its radius")), "{notes:?}");

    // blades that make a disk's load, and blades that turn, are left out of a lattice run, which says so
    add(&mut s, "Rotor", round(3.0), json!({"type": "actuator_disk", "mode": "blade_element", "rpm": 300.0}));
    let v = said(&mut s);
    assert!(has(&v, "solver.zone_lattice", "Rotor") && !has(&v, "solver.zone_lattice", "Fan"), "{v:?}");
    // the zones are part of what a solution is made of
    let st = execute(&mut s, "run.status", json!({})).unwrap().json;
    assert!(s.solution_outdated().is_some_and(|w| w.contains("the setup")), "{st}");
    let _ = std::fs::remove_dir_all(&dir);
}
