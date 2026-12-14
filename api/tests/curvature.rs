// SPDX-License-Identifier: AGPL-3.0-or-later
//! The curvature correction through the commands: the advisor suggests it where a rotating
//! zone turns the flow and its fix switches it on, `curvature_correction.set` and `value.reset`
//! set its strength, a run shows the factor as a field and names the form in its notes, the
//! case check flags a model that does not take it with a fix that switches it off, and the
//! glossary knows the words.

use fluidcraft_api::fields::FieldSet;
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::sync::{Arc, Mutex};

const RULE: &str = "bp.physics.curvature_correction";

/// A 1 m ball in a block-meshed tunnel, k-ω SST at all y+, ten iterations.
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
    execute(
        &mut s,
        "stopping.add",
        json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}}),
    )
    .unwrap();
    s
}

/// The entry of list `key` of `v` raised by `rule`.
fn find<'a>(v: &'a Value, key: &str, rule: &str) -> Option<&'a Value> {
    v[key]
        .as_array()
        .unwrap()
        .iter()
        .find(|i| i["rule"] == rule)
}

fn advice(s: &mut Session) -> Value {
    execute(s, "advice.list", json!({})).unwrap().json
}

/// Run the fix of entry `i`.
fn run_fix(s: &mut Session, i: &Value) {
    let fix = &i["fix"];
    execute(s, fix["command"].as_str().unwrap(), fix["params"].clone())
        .unwrap_or_else(|e| panic!("{fix}: {e:?}"));
}

fn correction(s: &Session) -> Option<fluidcraft_case::curvature::CurvatureCorrection> {
    s.case
        .setup
        .physics
        .by_name("Fluid")
        .unwrap()
        .curvature_correction
        .clone()
}

#[test]
fn curvature_correction_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-curvature-{}", std::process::id()));
    let mut s = ball(&dir);
    assert!(
        find(&advice(&mut s), "advice", RULE).is_none(),
        "nothing turns the flow yet"
    );

    // a rotating zone around the ball turns the flow: the advisor suggests the correction, and
    // its fix switches it on
    let zone = json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.8, "length": 1.2},
                      "model": {"type": "rotating", "rpm": 30.0}});
    execute(
        &mut s,
        "zone.add",
        json!({"region": "Tunnel", "zone": zone}),
    )
    .unwrap();
    let a = advice(&mut s);
    let tip = find(&a, "advice", RULE)
        .unwrap_or_else(|| panic!("{a}"))
        .clone();
    assert_eq!(tip["node"], "physics/Fluid", "{tip}");
    assert!(
        tip["message"]
            .as_str()
            .unwrap()
            .contains("rotating zone \"Rotor\""),
        "{tip}"
    );
    assert_eq!(tip["fix"]["command"], "curvature_correction.set", "{tip}");
    run_fix(&mut s, &tip);
    assert_eq!(correction(&s).map(|c| c.scale()), Some(1.0));
    assert!(find(&advice(&mut s), "advice", RULE).is_none());

    // the strength: the user's, refused when not above zero, handed back to the published 1
    execute(
        &mut s,
        "curvature_correction.set",
        json!({"physics": "Fluid", "scale": 0.5}),
    )
    .unwrap();
    assert_eq!(
        correction(&s).map(|c| (c.scale(), c.scale.is_auto())),
        Some((0.5, false))
    );
    assert!(execute(
        &mut s,
        "curvature_correction.set",
        json!({"physics": "Fluid", "scale": 0.0})
    )
    .is_err());
    execute(
        &mut s,
        "value.reset",
        json!({"node": "physics/Fluid/curvature_correction", "field": "scale"}),
    )
    .unwrap();
    assert_eq!(
        correction(&s).map(|c| (c.scale(), c.scale.is_auto())),
        Some((1.0, true))
    );
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(
        c["issues"].as_array().unwrap().iter().all(|i| !i["rule"]
            .as_str()
            .unwrap_or("")
            .starts_with("physics.curvature_correction")),
        "{c}"
    );

    // a run: the factor is a field of the run, and the notes name the form
    let notes: Arc<Mutex<Vec<String>>> = Arc::default();
    let last: Arc<Mutex<Option<Arc<FieldSet>>>> = Arc::default();
    let (n, l) = (notes.clone(), last.clone());
    s.tap = Some(Arc::new(move |_: u64, e: RunEvent| match e {
        RunEvent::Note(t) => n.lock().unwrap().push(t),
        RunEvent::Fields(f) => *l.lock().unwrap() = Some(f),
        _ => {}
    }));
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(
        &mut s,
        "run.status",
        json!({"wait_s": 300, "until_end": true}),
    )
    .unwrap()
    .json;
    assert_eq!(st["state"], "finished", "{st}");
    let notes = notes.lock().unwrap().clone();
    assert!(
        notes
            .iter()
            .any(|t| t.starts_with("curvature correction SST-CC")),
        "{notes:?}"
    );
    let f = last.lock().unwrap().clone().expect("the run's fields");
    let factor = f
        .zones
        .iter()
        .flat_map(|z| z.fields.iter())
        .find(|x| x.name == "Curvature correction factor")
        .expect("the factor field");
    assert!(
        !factor.values.is_empty() && factor.values.iter().all(|v| (0.0..=1.25).contains(v)),
        "{:?}",
        factor.values
    );

    // a model that does not take it: the case check says the run goes without it, and its fix
    // switches it off
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "turbulence": "realizable_k_epsilon"}),
    )
    .unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    let i = find(&c, "issues", "physics.curvature_correction_unused")
        .unwrap_or_else(|| panic!("{c}"))
        .clone();
    assert_eq!(i["node"], "physics/Fluid/curvature_correction", "{i}");
    run_fix(&mut s, &i);
    assert!(correction(&s).is_none());

    // the glossary knows the words, with the other programs' names
    for (word, term) in [
        ("SST-CC", "Curvature correction"),
        (
            "Curvature Correction Coefficient",
            "Curvature correction strength",
        ),
        ("f_r1", "Curvature correction factor"),
    ] {
        let g = execute(&mut s, "help.glossary", json!({"term": word}))
            .unwrap()
            .json;
        assert_eq!(g["terms"][0]["term"], term, "{word}: {g}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
