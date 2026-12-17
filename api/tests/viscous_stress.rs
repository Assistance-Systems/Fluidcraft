// SPDX-License-Identifier: AGPL-3.0-or-later
//! The full viscous stress at the free surface through the command layer that Studio, the agent (MCP) and the command line share:
//! the command `full_viscous_stress.set`, the advisor rule `bp.vof_viscous_damping.wave` with its fix, and the glossary entry that is the
//! field's help.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::{Phases, Time, Waves};
use serde_json::{json, Value};

fn waves_on_water(dir: &std::path::Path, period: f64) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    let c = s.case.setup.physics.get_mut(0).unwrap();
    c.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
    c.time = Time::Transient;
    c.gravity = Some(fluidcraft_case::setup::STANDARD_GRAVITY);
    c.waves = Some(Waves::regular(0.01, period));
    s
}

fn rule(s: &mut Session) -> Option<Value> {
    let a = execute(s, "advice.list", json!({})).unwrap().json;
    a["advice"].as_array().unwrap().iter().find(|i| i["rule"] == "bp.vof_viscous_damping.wave").cloned()
}

#[test]
fn the_command_and_the_advice_work_through_the_shared_layer() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-viscous-stress-{}", std::process::id()));
    // ripples of 0.1 s on water: a wave Reynolds number of a few hundred, a loss of several per cent in each period
    let mut s = waves_on_water(&dir, 0.1);
    let name = s.case.setup.physics.get(0).unwrap().name.clone();
    assert!(!s.case.setup.physics.get(0).unwrap().full_viscous_stress, "off by default");
    let i = rule(&mut s).expect("advice for ripples on water");
    assert_eq!(i["severity"], "info", "{i}");
    assert!(i["message"].as_str().unwrap().contains("wave Reynolds number"), "{i}");
    // the fix is a command of the shared layer and switches the option on; the rule is then quiet
    assert_eq!(i["fix"]["command"], "full_viscous_stress.set", "{i}");
    execute(&mut s, "full_viscous_stress.set", i["fix"]["params"].clone()).unwrap();
    assert!(s.case.setup.physics.get(0).unwrap().full_viscous_stress);
    assert!(rule(&mut s).is_none());
    // and off again, by the command with the physics' name
    execute(&mut s, "full_viscous_stress.set", json!({"physics": name, "on": false})).unwrap();
    assert!(!s.case.setup.physics.get(0).unwrap().full_viscous_stress);
    assert!(rule(&mut s).is_some());
    // a swell of a ship's scale: nothing to say
    let mut swell = waves_on_water(&dir, 8.0);
    assert!(rule(&mut swell).is_none());
    // the glossary entry is the field's help
    let t = fluidcraft_api::glossary::lookup("Full viscous stress at the interface").expect("glossary entry");
    assert!(t.plain.contains("transpose") && t.plain.contains("GPU"), "{}", t.plain);
    let _ = std::fs::remove_dir_all(&dir);
}
