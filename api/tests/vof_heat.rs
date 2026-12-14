// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat and evaporation in a free-surface case through the commands: `evaporation.set` brings
//! water and steam with heat at saturation, the automatic saturation temperature and latent
//! heat, the scene fields a run will give, the glossary's words and the advisor's `bp.lee.*`
//! rules with fixes that work.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn advice(s: &mut Session) -> Value {
    execute(s, "advice.list", json!({})).unwrap().json
}

fn find<'a>(a: &'a Value, rule: &str) -> Option<&'a Value> {
    a["advice"].as_array()?.iter().find(|i| i["rule"] == rule)
}

#[test]
fn evaporation_is_set_checked_and_advised_through_the_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-vof-heat-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // a 1 mm part in a block of 1 mm cells along gravity, half under calm water
    let stl = dir.join("drop.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "mm"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 0.01, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
    let calm = json!({"type": "calm_water", "level": 0.0});
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar", "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": calm}))
        .unwrap();
    // switched on for water under air: water and steam at saturation, with heat at T_sat
    execute(&mut s, "evaporation.set", json!({"physics": "Fluid", "evaporation": {}})).unwrap();
    let p = s.case.setup.physics.by_name("Fluid").unwrap().clone();
    let ev = p.evaporation.clone().unwrap();
    assert!((ev.saturation_temperature.value - 373.124).abs() < 2e-3 && (ev.latent_heat.value - 2.2567e6).abs() < 2e3, "{ev:?}");
    assert!(ev.evaporation_coefficient.is_auto() && ev.condensation_coefficient.is_auto());
    let energy = p.energy.clone().expect("heat comes on with it");
    assert!((energy.initial_temperature - ev.saturation_temperature.value).abs() < 1e-9);
    match &p.phases {
        fluidcraft_case::setup::Phases::FreeSurface { liquid, gas, .. } => {
            assert_eq!((liquid.as_str(), gas.as_str()), (fluidcraft_case::evaporation::BOILING_WATER, fluidcraft_case::evaporation::STEAM));
        }
        other => panic!("{other:?}"),
    }
    // the case check has nothing against heat with a free surface or the evaporation
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    let rules: Vec<&str> = check["issues"].as_array().into_iter().flatten().filter_map(|i| i["rule"].as_str()).collect();
    assert!(!rules.iter().any(|r| r.starts_with("lee.") || *r == "energy.free_surface" || *r == "energy.material"), "{check}");
    // the run will give the temperature and the rate of evaporation and condensation
    let planned = fluidcraft_api::scenes::planned_fields(&s.case);
    assert!(planned.iter().any(|f| f.0 == "Temperature") && planned.iter().any(|f| f.0 == "Mass transfer rate"), "{planned:?}");
    // the automatic values are explained, and a coefficient can be set with its unit
    execute(&mut s, "value.set", json!({"node": "physics/Fluid/evaporation", "field": "evaporation_coefficient", "value": "0.01 1/s"})).unwrap();
    let ev = s.case.setup.physics.by_name("Fluid").unwrap().evaporation.clone().unwrap();
    assert_eq!(ev.evaporation_coefficient.value, 0.01);
    // 0.01 1/s on 1 mm cells: the surface cell evaporates at a twelfth of the rate heat
    // crosses it; the fix hands the coefficient back to FluidCraft
    let a = advice(&mut s);
    let i = find(&a, "bp.lee.coefficient").cloned().unwrap_or_else(|| panic!("{a}"));
    assert_eq!((i["severity"].as_str(), i["node"].as_str()), (Some("warning"), Some("physics/Fluid/evaporation")), "{i}");
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(s.case.setup.physics.by_name("Fluid").unwrap().evaporation.as_ref().unwrap().evaporation_coefficient.is_auto());
    assert!(find(&advice(&mut s), "bp.lee.coefficient").is_none());
    // the part's surface 10 K above saturation: nucleate boiling there is not modelled
    let t_sat = ev.saturation_temperature.value;
    execute(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": {"type": "temperature", "value": t_sat + 10.0}})).unwrap();
    let a = advice(&mut s);
    let i = find(&a, "bp.lee.wall_boiling").unwrap_or_else(|| panic!("{a}"));
    assert_eq!(i["node"].as_str(), Some("regions/Tunnel/Part surface"), "{i}");
    // a steam film of 1 mm on it grows by a cell in about 5 s: a fixed 10 s step is too long
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": "10 s"})).unwrap();
    let i = find(&advice(&mut s), "bp.lee.time_step").cloned().unwrap_or_else(|| panic!("no time step advice"));
    let fix = i["fix"].clone();
    execute(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone()).unwrap();
    assert!(find(&advice(&mut s), "bp.lee.time_step").is_none());
    // the words are in the glossary
    for w in ["Evaporation and condensation", "Saturation temperature", "Evaporation frequency", "Wall boiling"] {
        assert!(fluidcraft_api::glossary::lookup(w).is_some(), "{w}");
    }
    // off again: the physics keeps its heat and its fluids
    execute(&mut s, "evaporation.set", json!({"physics": "Fluid", "evaporation": null})).unwrap();
    let p = s.case.setup.physics.by_name("Fluid").unwrap();
    assert!(p.evaporation.is_none() && p.energy.is_some() && p.free_surface());
    let _ = std::fs::remove_dir_all(&dir);
}
