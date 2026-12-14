// SPDX-License-Identifier: AGPL-3.0-or-later
//! The models and options added with the standard and RNG k-ε models, SST-SAS and the quadratic
//! constitutive relation, through the commands: the advisor suggests the Kato–Launder
//! production for k-ε around a part and its fix switches it on, a run names the model and its
//! production, `qcr.set` picks the QCR form and the run's notes report it, the case check flags
//! an option the model does not take with a fix that switches it off, choosing SST-SAS makes the
//! physics transient, and the glossary knows the words.

use fluidcraft_api::fields::FieldSet;
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::sync::{Arc, Mutex};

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

fn advice(s: &mut Session) -> Value {
    execute(s, "advice.list", json!({})).unwrap().json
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

#[test]
fn k_epsilon_and_kato_launder_through_the_commands() {
    const RULE: &str = "bp.physics.ke_stagnation";
    let dir = std::env::temp_dir().join(format!("fluidcraft-turbzoo-ke-{}", std::process::id()));
    let mut s = ball(&dir, "standard_k_epsilon");

    // the ball's stagnation point: the advisor suggests the Kato–Launder production, and its
    // fix switches it on
    let a = advice(&mut s);
    let tip = find(&a, "advice", RULE)
        .unwrap_or_else(|| panic!("{a}"))
        .clone();
    assert_eq!(
        (tip["node"].as_str(), tip["fix"]["command"].as_str()),
        (Some("physics/Fluid"), Some("kato_launder.set")),
        "{tip}"
    );
    run_fix(&mut s, &tip);
    assert!(physics(&s).kato_launder);
    assert!(find(&advice(&mut s), "advice", RULE).is_none());

    // a run names the model and its production and shows k and ε
    let (summary, _, f) = run(&mut s);
    assert!(
        summary.contains("Standard k-ε (two-layer), Kato–Launder production"),
        "{summary}"
    );
    for name in ["Turbulent kinetic energy", "Turbulent dissipation rate"] {
        let v = field(&f, name);
        assert!(
            !v.is_empty() && v.iter().all(|x| x.is_finite() && *x > 0.0),
            "{name}"
        );
    }

    // RNG k-ε takes the production too; k-ω SST does not: the check's fix switches it off
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "turbulence": "rng_k_epsilon"}),
    )
    .unwrap();
    assert!(find(&check(&mut s), "issues", "physics.kato_launder_unused").is_none());
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "turbulence": "k_omega_sst"}),
    )
    .unwrap();
    let c = check(&mut s);
    let i = find(&c, "issues", "physics.kato_launder_unused")
        .unwrap_or_else(|| panic!("{c}"))
        .clone();
    run_fix(&mut s, &i);
    assert!(!physics(&s).kato_launder);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn qcr_sst_sas_and_their_words_through_the_commands() {
    use fluidcraft_case::turbulence_options::QcrVariant;
    let dir = std::env::temp_dir().join(format!("fluidcraft-turbzoo-qcr-{}", std::process::id()));
    let mut s = ball(&dir, "k_omega_sst");

    // QCR2013-V on SST: the run reports the form and leaves its isotropic stress to the pressure
    execute(
        &mut s,
        "qcr.set",
        json!({"physics": "Fluid", "variant": "qcr2013_v"}),
    )
    .unwrap();
    assert_eq!(
        physics(&s).qcr.as_ref().map(|q| q.variant),
        Some(QcrVariant::Qcr2013V)
    );
    assert!(find(&check(&mut s), "issues", "physics.qcr_unused").is_none());
    let (_, notes, _) = run(&mut s);
    let line = notes
        .iter()
        .find(|t| t.starts_with("quadratic constitutive relation QCR2013-V"))
        .unwrap_or_else(|| panic!("{notes:?}"));
    assert!(
        line.contains("C_cr1 = 0.3") && line.contains("isotropic"),
        "{line}"
    );

    // realizable k-ε does not take it: the check's fix switches it off
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "turbulence": "realizable_k_epsilon"}),
    )
    .unwrap();
    let c = check(&mut s);
    let i = find(&c, "issues", "physics.qcr_unused")
        .unwrap_or_else(|| panic!("{c}"))
        .clone();
    assert_eq!(i["node"], "physics/Fluid/qcr", "{i}");
    run_fix(&mut s, &i);
    assert!(physics(&s).qcr.is_none());
    execute(&mut s, "qcr.set", json!({"physics": "Fluid", "on": false})).unwrap();

    // SST-SAS resolves eddies through time: choosing it makes the physics transient, and the
    // advisor says where it resolves them
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "turbulence": "k_omega_sst_sas"}),
    )
    .unwrap();
    assert_eq!(physics(&s).time, fluidcraft_case::setup::Time::Transient);
    let c = check(&mut s);
    assert!(
        c["issues"]
            .as_array()
            .unwrap()
            .iter()
            .all(|i| i["severity"] != "error"),
        "{c}"
    );
    let a = advice(&mut s);
    assert!(find(&a, "advice", "bp.sas.instability").is_some(), "{a}");

    // the glossary knows the words
    for (word, term) in [
        ("SAS", "SST-SAS (scale-adaptive)"),
        ("von Karman length scale", "SST-SAS (scale-adaptive)"),
        ("QCR2013-V", "Quadratic constitutive relation (QCR)"),
        ("SA-QCR", "Quadratic constitutive relation (QCR)"),
        ("Kato-Launder", "Kato–Launder production"),
        ("RNG k-epsilon", "RNG k-ε (two-layer)"),
        ("Standard k-epsilon", "Standard k-ε (two-layer)"),
    ] {
        let g = execute(&mut s, "help.glossary", json!({"term": word}))
            .unwrap()
            .json;
        assert_eq!(g["terms"][0]["term"], term, "{word}: {g}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
