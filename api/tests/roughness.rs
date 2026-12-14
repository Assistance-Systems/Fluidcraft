// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall roughness through the commands: `boundary.roughness` and its checks, the advisor's
//! ground rule with fixes that work one step after another, a finite-volume run over a rough
//! part with the first-cell check after it, and the glossary.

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
