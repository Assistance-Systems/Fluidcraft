// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotors on their blade elements through the commands (what an agent does over MCP): a
//! propeller disk on its blade elements and an actuator line added with `zone.add`, their blades
//! started from a published rotor with `zone.blade_preset`, their settings checked by
//! `case.check` (with a fix for a steady actuator line), the advisor's `bp.blade.*` and
//! `bp.line.*` rules, the glossary.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A ball in a finite-volume tunnel at 2 m/s of air, on an automated mesh of 0.05 m cells.
fn tunnel(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 2.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.05}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    s
}

/// A zone as `zone.add` takes it, refining no cells of its own ("Refine the mesh here" off), so
/// the advice sees the mesh's 0.05 m cells.
fn zone(name: &str, model: Value) -> Value {
    json!({"region": "Tunnel", "zone": {"name": name, "shape": {"type": "cylinder", "centre": [1.5, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.4, "length": 0.1}, "model": model, "refine": "off"}})
}

fn issues(s: &mut Session) -> Vec<Value> {
    execute(s, "case.check", json!({})).unwrap().json["issues"].as_array().cloned().unwrap_or_default()
}

fn advice(s: &mut Session, rule: &str) -> Vec<Value> {
    let a = execute(s, "advice.list", json!({})).unwrap().json;
    a["advice"].as_array().unwrap().iter().filter(|i| i["rule"] == rule).cloned().collect()
}

#[test]
fn blade_element_rotors_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-blade-element-{}", std::process::id()));
    let mut s = tunnel(&dir);
    // a disk on its blade elements needs its blades
    execute(&mut s, "zone.add", zone("Rotor", json!({"type": "actuator_disk", "mode": "blade_element", "rpm": 300.0}))).unwrap();
    let text = serde_json::to_string(&issues(&mut s)).unwrap();
    assert!(text.contains("needs its blades"), "{text}");
    // started from the NTNU turbine, scaled to the zone: its sections are set, its polars
    // still to type, and the check says where they come from
    let r = execute(&mut s, "zone.blade_preset", json!({"region": "Tunnel", "zone": "Rotor", "preset": "ntnu_blind_test_1"})).unwrap().json;
    assert_eq!(r["preset"], "NTNU Blind test 1", "{r}");
    assert_eq!(r["polars_to_type"].as_array().unwrap().len(), 2, "{r}");
    let z = &execute(&mut s, "setup.get", json!({})).unwrap().json;
    let text = z.to_string();
    assert!(text.contains("\"blade_element\"") && text.contains("S826"), "{text}");
    let text = serde_json::to_string(&issues(&mut s)).unwrap();
    assert!(text.contains("polar \\\"Cylinder\\\" needs at least two rows"), "{text}");
    // an unknown rotor is refused with the ones there are
    let e = execute(&mut s, "zone.blade_preset", json!({"region": "Tunnel", "zone": "Rotor", "preset": "kp505"})).err().unwrap();
    assert!(e.message.contains("nrel_5mw"), "{}", e.message);
    // an actuator line in a steady run: an error whose fix makes the physics transient
    let blades = json!({"count": 3, "kind": "turbine", "sections": [{"r": 0.1, "chord": 0.1, "twist": 5.0}, {"r": 1.0, "chord": 0.05, "twist": 0.0}]});
    execute(&mut s, "zone.add", zone("Line", json!({"type": "actuator_line", "rpm": 300.0, "hub_radius": 0.04, "blades": blades}))).unwrap();
    let all = issues(&mut s);
    let steady = all.iter().find(|i| i["rule"] == "zone.actuator_line_steady").unwrap_or_else(|| panic!("{all:?}"));
    let fix = &steady["fix"];
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(!issues(&mut s).iter().any(|i| i["rule"] == "zone.actuator_line_steady"));
    // the advisor: 0.05 m cells give the 0.4 m rotor 8 along its radius, and the thin-aerofoil
    // default is flagged; a time step of 20 ms takes its tips (12.6 m/s) five cells
    let a = advice(&mut s, "bp.line.cells");
    assert!(a.len() == 1 && a[0]["message"].as_str().unwrap().contains("about 8 along its radius"), "{a:?}");
    assert!(advice(&mut s, "bp.blade.polar_default").iter().any(|i| i["message"].as_str().unwrap().contains("actuator line \"Line\"")));
    let physics = steady["fix"]["params"]["name"].as_str().unwrap().to_string();
    execute(&mut s, "value.set", json!({"node": format!("physics/{physics}"), "field": "time_step", "value": 0.02})).unwrap();
    let a = advice(&mut s, "bp.line.time_step");
    assert!(a.len() == 1 && a[0]["fix"]["command"] == "value.set", "{a:?}");
    // the words, with what STAR-CCM+ and Fluent call them
    let g = execute(&mut s, "help.glossary", json!({"term": "virtual blade model"})).unwrap().json;
    assert_eq!(g["terms"][0]["term"], "Blade elements", "{g}");
    for w in [
        "actuator line",
        "tip loss",
        "angle of attack",
        "polar",
        "rotor solidity",
        "tip speed ratio",
        "power coefficient cp",
        "thrust coefficient ct",
        "blade sections",
        "gaussian width ε",
    ] {
        let g = execute(&mut s, "help.glossary", json!({"term": w})).unwrap().json;
        assert!(g["terms"].as_array().is_some_and(|t| !t.is_empty()), "{w}: {g}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
