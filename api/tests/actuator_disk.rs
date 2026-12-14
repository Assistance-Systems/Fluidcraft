// SPDX-License-Identifier: AGPL-3.0-or-later
//! Propeller disks and fans through the commands (what an agent does over MCP): zones added with
//! `zone.add`, their settings checked by `case.check`, the advisor's disk rules, the glossary.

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
    json!({"region": "Tunnel", "zone": {"name": name, "shape": {"type": "cylinder", "centre": [1.5, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.2, "length": 0.05}, "model": model, "refine": "off"}})
}

fn advice(s: &mut Session, rule: &str) -> Vec<Value> {
    let a = execute(s, "advice.list", json!({})).unwrap().json;
    a["advice"].as_array().unwrap().iter().filter(|i| i["rule"] == rule).cloned().collect()
}

#[test]
fn disks_and_fans_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-actuator-disk-{}", std::process::id()));
    let mut s = tunnel(&dir);
    // a propeller on its open-water curve at 3600 rpm: J = 2/(60 × 0.4) = 0.083, below the curve
    let curve = json!([{"j": 0.1, "kt": 0.482, "kq": 0.0678}, {"j": 0.8, "kt": 0.137, "kq": 0.0247}]);
    let prop = json!({"type": "actuator_disk", "thrust": 0.0, "mode": "open_water", "rpm": 3600.0, "open_water": curve, "rotation": "clockwise", "distribution": "optimum"});
    execute(&mut s, "zone.add", zone("Prop", prop.clone())).unwrap();
    let a = advice(&mut s, "bp.disk.advance_ratio");
    assert!(a.len() == 1 && a[0]["message"].as_str().unwrap().contains("J = 0.083"), "{a:?}");
    // the automated mesh's 0.05 m cells: 4 along the 0.2 m radius, 1 through the thickness
    let a = advice(&mut s, "bp.disk.cells");
    assert!(a.iter().any(|i| i["message"].as_str().unwrap().contains("about 4 along its radius")), "{a:?}");
    // left automatic, the disk refines the mesh to an eighth of the base size: 32 cells along
    // its radius, 8 through its thickness
    let mut auto = zone("Prop", prop);
    auto["zone"]["refine"] = json!("auto");
    execute(&mut s, "zone.set", auto).unwrap();
    let a = advice(&mut s, "bp.disk.cells");
    assert!(a.is_empty(), "{a:?}");
    // a braking disk taking 0.5 N out of 2 m/s of air over 0.126 m²: C_T ≈ 1.6
    execute(&mut s, "zone.add", zone("Screen", json!({"type": "actuator_disk", "thrust": -0.5}))).unwrap();
    let a = advice(&mut s, "bp.disk.momentum_theory");
    assert!(a.len() == 1 && a[0]["message"].as_str().unwrap().contains("Screen"), "{a:?}");
    // a fan needs its curve, and a cylinder
    execute(&mut s, "zone.add", zone("Fan", json!({"type": "fan", "curve": []}))).unwrap();
    let issues = execute(&mut s, "case.check", json!({})).unwrap().json["issues"].to_string();
    assert!(issues.contains("at least one row"), "{issues}");
    let mut fan = zone("Fan", json!({"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 50.0}]}));
    fan["zone"]["shape"] = json!({"type": "sphere", "centre": [1.5, 0.0, 0.0], "radius": 0.2});
    execute(&mut s, "zone.set", fan).unwrap();
    let issues = execute(&mut s, "case.check", json!({})).unwrap().json["issues"].to_string();
    assert!(issues.contains("a fan needs a cylinder"), "{issues}");
    // the words, with what STAR-CCM+ and Fluent call them
    let g = execute(&mut s, "help.glossary", json!({"term": "virtual disk"})).unwrap().json;
    assert_eq!(g["terms"][0]["term"], "Propeller disk", "{g}");
    assert!(g["terms"][0]["star_ccm"].as_str().unwrap().contains("virtual disk"), "{g}");
    let _ = std::fs::remove_dir_all(&dir);
}
