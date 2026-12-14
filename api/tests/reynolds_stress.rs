// SPDX-License-Identifier: AGPL-3.0-or-later
//! The EARSM and the SSG/LRR-ω Reynolds stress model through the commands: `physics.set`
//! picks them by their ids, a run names the model, reports its anisotropy in its notes and
//! shows the six Reynolds stresses as fields, the case check flags the Reynolds stress model
//! with wall functions with a fix that resolves the sublayer and says that it is experimental,
//! and the glossary knows the words.

use fluidcraft_api::fields::FieldSet;
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::sync::{Arc, Mutex};

const STRESSES: [&str; 6] = [
    "Reynolds stress xx",
    "Reynolds stress yy",
    "Reynolds stress zz",
    "Reynolds stress xy",
    "Reynolds stress xz",
    "Reynolds stress yz",
];

/// A 1 m ball in a block-meshed tunnel, turbulence model `turbulence` at all y+, steady, ten
/// iterations.
fn ball(dir: &std::path::Path, turbulence: &str) -> Session {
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
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": turbulence, "wall_treatment": "all_y_plus"})).unwrap();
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

fn check(s: &mut Session) -> Value {
    execute(s, "case.check", json!({})).unwrap().json
}

/// Run the fix of entry `i`.
fn run_fix(s: &mut Session, i: &Value) {
    let fix = &i["fix"];
    execute(s, fix["command"].as_str().unwrap(), fix["params"].clone())
        .unwrap_or_else(|e| panic!("{fix}: {e:?}"));
}

fn physics(s: &Session) -> &fluidcraft_case::setup::Continuum {
    s.case.setup.physics.by_name("Fluid").unwrap()
}

/// Run `s` to its end: the run's summary, its notes and its last fields.
fn run(s: &mut Session) -> (String, Vec<String>, Arc<FieldSet>) {
    let notes: Arc<Mutex<Vec<String>>> = Arc::default();
    let summary: Arc<Mutex<String>> = Arc::default();
    let last: Arc<Mutex<Option<Arc<FieldSet>>>> = Arc::default();
    let (n, m, l) = (notes.clone(), summary.clone(), last.clone());
    s.tap = Some(Arc::new(move |_: u64, e: RunEvent| match e {
        RunEvent::Ready { summary, .. } => *m.lock().unwrap() = summary,
        RunEvent::Note(t) => n.lock().unwrap().push(t),
        RunEvent::Fields(f) => *l.lock().unwrap() = Some(f),
        _ => {}
    }));
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true}))
        .unwrap()
        .json;
    assert_eq!(st["state"], "finished", "{st}");
    let fields = last.lock().unwrap().clone().expect("the run's fields");
    let summary = summary.lock().unwrap().clone();
    let notes = notes.lock().unwrap().clone();
    (summary, notes, fields)
}

/// The values of field `name` of a run.
fn field<'a>(f: &'a FieldSet, name: &str) -> &'a [f64] {
    f.zones
        .iter()
        .flat_map(|z| z.fields.iter())
        .find(|x| x.name == name)
        .map(|x| x.values.as_slice())
        .unwrap_or_else(|| panic!("no field {name}"))
}

/// The six stresses of a run: finite, the normal ones not negative.
fn stresses_are_sound(f: &FieldSet, what: &str) {
    for (i, name) in STRESSES.iter().enumerate() {
        let v = field(f, name);
        assert!(!v.is_empty(), "{what}: {name}");
        assert!(
            v.iter().all(|x| x.is_finite() && (i >= 3 || *x >= 0.0)),
            "{what}: {name}"
        );
    }
}

#[test]
fn the_reynolds_stress_models_through_the_commands() {
    use fluidcraft_case::setup::{Turbulence, WallTreatment};
    let dir = std::env::temp_dir().join(format!("fluidcraft-rsm-{}", std::process::id()));

    // the EARSM: no case issue of its own; the run names it, reports its C_μ and anisotropy
    // and shows the stresses
    let mut s = ball(&dir, "k_omega_earsm");
    assert_eq!(physics(&s).turbulence, Turbulence::KOmegaEarsm);
    let c = check(&mut s);
    let own = |c: &Value| {
        c["issues"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|i| {
                let r = i["rule"].as_str().unwrap_or("");
                r.starts_with("physics.rsm") || r.starts_with("physics.reynolds_stress")
            })
            .count()
    };
    assert_eq!(own(&c), 0, "{c}");
    let (summary, notes, f) = run(&mut s);
    assert!(summary.contains("EARSM k-ω (Hellsten 2005)"), "{summary}");
    assert!(
        notes
            .iter()
            .any(|t| t.starts_with("EARSM (Hellsten 2005): C_μ from")),
        "{notes:?}"
    );
    stresses_are_sound(&f, "EARSM");
    let c_mu = field(&f, "EARSM coefficient C_mu");
    assert!(
        c_mu.iter().all(|x| x.is_finite() && *x > 0.0 && *x < 0.3),
        "{c_mu:?}"
    );

    // the Reynolds stress model with wall functions: a warning whose fix resolves the
    // sublayer, and a note that it is experimental; the run reports it and its stresses
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "turbulence": "ssg_lrr_rsm", "wall_treatment": "wall_functions"}),
    )
    .unwrap();
    let c = check(&mut s);
    let i = find(&c, "issues", "physics.rsm_wall_functions")
        .unwrap_or_else(|| panic!("{c}"))
        .clone();
    assert_eq!(i["severity"], "warning", "{i}");
    run_fix(&mut s, &i);
    assert_eq!(physics(&s).wall_treatment, WallTreatment::LowYPlus);
    let c = check(&mut s);
    assert!(find(&c, "issues", "physics.rsm_wall_functions").is_none());
    assert!(
        find(&c, "issues", "physics.rsm_experimental").is_some(),
        "{c}"
    );
    let (summary, notes, f) = run(&mut s);
    assert!(
        summary.contains("SSG/LRR-ω Reynolds stress model (Eisfeld et al. 2016), experimental"),
        "{summary}"
    );
    assert!(
        notes
            .iter()
            .any(|t| t.starts_with("SSG/LRR-ω Reynolds stress model (experimental)")),
        "{notes:?}"
    );
    stresses_are_sound(&f, "SSG/LRR-ω");

    // the glossary knows the words
    for (word, term) in [
        ("EARSM", "EARSM k-ω (anisotropic)"),
        ("BSL EARSM", "EARSM k-ω (anisotropic)"),
        ("RSM", "Reynolds stress (SSG/LRR-ω)"),
        ("Second-moment closure", "Reynolds stress (SSG/LRR-ω)"),
        ("Stress-BSL", "Reynolds stress (SSG/LRR-ω)"),
        ("Reynolds stress xy", "Reynolds stress components"),
    ] {
        let g = execute(&mut s, "help.glossary", json!({"term": word}))
            .unwrap()
            .json;
        assert_eq!(g["terms"][0]["term"], term, "{word}: {g}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
