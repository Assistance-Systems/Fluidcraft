// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall roughness through the commands: `boundary.roughness` and its checks, the advisor's
//! ground rule with fixes that work one step after another, a finite-volume run over a rough
//! part with the first-cell check after it, and the glossary; and a rough part on the lattice,
//! which feels its roughness where its walls take the friction of the law of the wall.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A 1 m ball in a block-meshed tunnel with no-slip sides, k-ω SST at all y+, ten iterations.
fn ball(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(
        &mut s,
        "case.set",
        json!({"speed": 10.0, "out": dir.join("out")}),
    )
    .unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}),
    )
    .unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst", "wall_treatment": "all_y_plus"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(
        &mut s,
        "stopping.add",
        json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}}),
    )
    .unwrap();
    s
}

fn advice(s: &mut Session) -> Value {
    execute(s, "advice.list", json!({})).unwrap().json
}

fn find<'a>(a: &'a Value, rule: &str) -> Option<&'a Value> {
    a["advice"]
        .as_array()
        .unwrap()
        .iter()
        .find(|i| i["rule"] == rule)
}

/// Run the fix of advice `rule`, which must be there.
fn apply_fix(s: &mut Session, rule: &str) -> Value {
    let a = advice(s);
    let fix = find(&a, rule).unwrap_or_else(|| panic!("{rule}: {a}"))["fix"].clone();
    execute(s, fix["command"].as_str().unwrap(), fix["params"].clone())
        .unwrap_or_else(|e| panic!("{rule}: {fix}: {e:?}"));
    fix
}

#[test]
fn roughness_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-roughness-{}", std::process::id()));
    let mut s = ball(&dir);
    // a sand-grain ball
    let out = execute(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": "Part surface", "roughness": {"type": "sand_grain", "height": 0.5}})).unwrap().json;
    assert_eq!(out["node"], "regions/Tunnel/Part surface", "{out}");
    let b = s
        .case
        .setup
        .regions
        .get(0)
        .unwrap()
        .boundaries
        .by_name("Part surface")
        .unwrap()
        .clone();
    assert_eq!(
        b.roughness,
        Some(fluidcraft_case::roughness::WallRoughness::sand_grain(0.5))
    );
    // only on no-slip walls, and never below zero
    let e = execute(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": "Inlet", "roughness": {"type": "sand_grain", "height": 1e-4}})).unwrap_err();
    assert!(format!("{e:?}").contains("wall"), "{e:?}");
    assert!(execute(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": "Part surface", "roughness": {"type": "sand_grain", "height": -1.0}})).is_err());

    // a wind over the sides, which include the ground: split it off, then give it the wind's z₀
    execute(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.03}})).unwrap();
    assert_eq!(
        apply_fix(&mut s, "bp.boundary.ground_roughness")["command"],
        "boundary.split"
    );
    let fix = apply_fix(&mut s, "bp.boundary.ground_roughness");
    assert_eq!(
        fix["params"]["roughness"],
        json!({"type": "roughness_length", "length": 0.03}),
        "{fix}"
    );
    let a = advice(&mut s);
    assert!(find(&a, "bp.boundary.ground_roughness").is_none(), "{a}");
    let ground = fix["params"]["name"].as_str().unwrap().to_string();

    // a coarse sand on the side at +y: the centres of its cells (about 0.6 m off) lie inside it
    let side = s
        .case
        .setup
        .regions
        .get(0)
        .unwrap()
        .boundaries
        .iter()
        .find(|b| b.surfaces == ["domain/y+"])
        .unwrap()
        .name
        .clone();
    execute(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": side, "roughness": {"type": "sand_grain", "height": 2.0}})).unwrap();
    // the run: the solver takes the roughness, and the run's wall distance shows the cells inside
    // it (the run keeps its last fields for a listener, as for Studio's scenes)
    s.tap = Some(std::sync::Arc::new(
        |_: u64, _: fluidcraft_api::run::RunEvent| {},
    ));
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(
        &mut s,
        "run.status",
        json!({"wait_s": 300, "until_end": true}),
    )
    .unwrap()
    .json;
    assert_eq!(st["state"], "finished", "{st}");
    let a = advice(&mut s);
    let c = find(&a, "bp.mesh.roughness_first_cell")
        .unwrap_or_else(|| panic!("first cells checked: {a}"));
    assert_eq!(c["node"], format!("regions/Tunnel/{side}"), "{c}");
    assert!(c["fix"].is_null(), "a side is no ground: {c}");
    // the ground's roughness length holds at every height
    assert!(
        a["advice"]
            .as_array()
            .unwrap()
            .iter()
            .all(|i| i["node"] != format!("regions/Tunnel/{ground}")
                || i["rule"] != "bp.mesh.roughness_first_cell"),
        "{a}"
    );

    // the glossary knows the words, with the other programs' names
    let g = execute(&mut s, "help.glossary", json!({"term": "k_s"}))
        .unwrap()
        .json;
    assert_eq!(g["terms"][0]["term"], "Sand-grain height", "{g}");
    let g = execute(&mut s, "help.glossary", json!({"term": "z0"}))
        .unwrap()
        .json;
    assert_eq!(g["terms"][0]["term"], "Roughness length", "{g}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A boat along x, 3 m long, with a point at each end and flat lids: 0.5 m wide and high. The air goes along the lids without
/// leaving them.
fn boat(path: &std::path::Path) {
    use std::fmt::Write;
    let outline = [[-1.5, 0.0], [-0.5, -0.25], [0.5, -0.25], [1.5, 0.0], [0.5, 0.25], [-0.5, 0.25]];
    let at = |k: usize, z: f64| [outline[k % 6][0], outline[k % 6][1], z];
    let (low, high) = (-0.25, 0.25);
    let lids = (1..5).flat_map(|k| [[at(0, high), at(k, high), at(k + 1, high)], [at(0, low), at(k + 1, low), at(k, low)]]);
    let hull = (0..6).flat_map(|k| [[at(k, low), at(k + 1, low), at(k + 1, high)], [at(k, low), at(k + 1, high), at(k, high)]]);
    let mut stl = String::new();
    for (name, triangles) in [("Lids", lids.collect::<Vec<_>>()), ("Hull", hull.collect())] {
        writeln!(stl, "solid {name}").unwrap();
        for t in triangles {
            writeln!(stl, "facet normal 0 0 0\nouter loop").unwrap();
            for [x, y, z] in t {
                writeln!(stl, "vertex {x} {y} {z}").unwrap();
            }
            writeln!(stl, "endloop\nendfacet").unwrap();
        }
        writeln!(stl, "endsolid {name}").unwrap();
    }
    std::fs::write(path, stl).unwrap();
}

/// On the lattice a rough part is run as a smooth one until its walls take the friction of the law of the wall. The advice says
/// so, its fix lets them, and then the part feels how rough it is.
#[test]
fn a_rough_part_on_the_lattice() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-rough-lattice-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("boat.stl");
    boat(&stl);
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    // a Reynolds number of some 170 000, where the walls of a lattice hold the air by themselves
    execute(&mut s, "case.set", json!({"speed": 5.0, "cells": 10, "device": "cpu", "flow_throughs": 100.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": 200}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Friction", "type": "force", "direction": [1, 0, 0], "surfaces": ["Part/Lids"]}})).unwrap();
    let rough = |s: &mut Session, r: Value| execute(s, "boundary.roughness", json!({"region": "Tunnel", "name": "Part surface", "roughness": r})).unwrap();
    let friction = |s: &mut Session| {
        execute(s, "run.start", json!({})).unwrap();
        let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
        assert_eq!(st["state"], "finished", "{st}");
        let r = execute(s, "report.get", json!({})).unwrap().json;
        (r["reports"]["Friction"]["latest"].as_f64().unwrap(), st["notes"].to_string())
    };

    rough(&mut s, json!({"type": "sand_grain", "height": 0.02}));
    let (_, notes) = friction(&mut s);
    assert!(notes.contains("the rough walls are run as smooth ones"), "{notes}");
    assert!(s.case.issues().iter().all(|i| i.rule != "boundary.roughness_unused"), "that is for the finite volumes: {:?}", s.case.issues());
    let fix = apply_fix(&mut s, "bp.physics.roughness_solver");
    assert_eq!((&fix["command"], &fix["params"]["wall_treatment"]), (&json!("physics.set"), &json!("wall_functions")), "{fix}");
    assert!(find(&advice(&mut s), "bp.physics.roughness_solver").is_none());
    let (sand, notes) = friction(&mut s);
    assert!(!notes.contains("run as smooth ones"), "{notes}");

    // by the law of the wall sand of 2 cm takes 0.32 N more than a smooth wall from 5 m/s of air along 2 m² of lids. The
    // difference tells that: the pressure at the edges between the lids and the hull is in both
    rough(&mut s, Value::Null);
    let (smooth, _) = friction(&mut s);
    println!("a rough part on the lattice: {sand:.4} N along the lids, and {smooth:.4} N when it is smooth");
    assert!((0.2..0.45).contains(&(sand - smooth)), "{sand} N, and {smooth} N when it is smooth");
    let _ = std::fs::remove_dir_all(&dir);
}
