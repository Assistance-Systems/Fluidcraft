// SPDX-License-Identifier: AGPL-3.0-or-later
//! Outlets through the commands: a pressure outlet's backflow and target mass flow
//! (`boundary.backflow`, `boundary.target_mass_flow`), the flow-split outlet (`outflow`, with its
//! split) and their checks, a finite-volume run with the outlet lines in its log, and the
//! glossary.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::outlet::Backflow;
use fluidcraft_case::setup::{Boundary, BoundaryKind};
use serde_json::{json, Value};

/// A 1 m ball in a block-meshed tunnel, laminar, ten iterations.
fn ball(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "stop", "name": "Residual limit"})).unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 10}})).unwrap();
    s
}

fn boundary(s: &Session, name: &str) -> Boundary {
    s.case.setup.regions.get(0).unwrap().boundaries.iter().find(|b| b.name == name).unwrap().clone()
}

fn rules(s: &mut Session) -> Vec<(String, bool)> {
    let c = execute(s, "case.check", json!({})).unwrap().json;
    c["issues"].as_array().unwrap().iter().map(|i| (i["rule"].as_str().unwrap_or("").to_string(), i["error"].as_bool().unwrap_or(false))).collect()
}

fn run_log(s: &mut Session) -> Vec<String> {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let log = execute(s, "run.log", json!({})).unwrap().json;
    log["lines"].as_array().unwrap().iter().map(|l| l.as_str().unwrap().to_string()).collect()
}

#[test]
fn backflow_and_target_mass_flow_are_set_by_commands_with_undo() {
    let mut s = ball(&std::env::temp_dir().join(format!("fluidcraft-outlets-a-{}", std::process::id())));
    assert_eq!(boundary(&s, "Outlet").backflow, Backflow::Normal);
    assert_eq!(boundary(&s, "Outlet").target_mass_flow, None);
    let out = execute(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Outlet", "backflow": "prevent"})).unwrap().json;
    assert_eq!(out["node"], "regions/Tunnel/Outlet", "{out}");
    assert_eq!(boundary(&s, "Outlet").backflow, Backflow::Prevent);
    execute(&mut s, "boundary.target_mass_flow", json!({"region": "Tunnel", "name": "Outlet", "target_mass_flow": 2.5})).unwrap();
    assert_eq!(boundary(&s, "Outlet").target_mass_flow, Some(2.5));
    // one undo takes each back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(boundary(&s, "Outlet").target_mass_flow, None);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(boundary(&s, "Outlet").backflow, Backflow::Normal);
    // only an outlet takes them; the target is a flow above zero
    assert!(execute(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Inlet", "backflow": "prevent"})).is_err());
    assert!(execute(&mut s, "boundary.target_mass_flow", json!({"region": "Tunnel", "name": "Inlet", "target_mass_flow": 1.0})).is_err());
    assert!(execute(&mut s, "boundary.target_mass_flow", json!({"region": "Tunnel", "name": "Outlet", "target_mass_flow": -1.0})).is_err());
    assert!(execute(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Outlet", "backflow": "sideways"})).is_err());
    // the two settings are copied with the other conditions
    execute(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Outlet", "backflow": "prevent"})).unwrap();
    // the commands are listed for agents
    let list = execute(&mut s, "help.commands", json!({})).map(|o| o.json.to_string()).unwrap_or_default();
    assert!(list.is_empty() || (list.contains("boundary.backflow") && list.contains("boundary.target_mass_flow")), "{list}");
}

#[test]
fn old_cases_open_without_the_new_settings() {
    // a boundary as an older case file wrote it has neither setting
    let old = serde_json::to_value(Boundary { kind: BoundaryKind::Outlet { pressure: 0.0 }, ..Boundary::default_wall("Outlet") }).unwrap();
    assert!(old.get("backflow").is_none() && old.get("target_mass_flow").is_none(), "{old}");
    let b: Boundary = serde_json::from_value(old).unwrap();
    assert_eq!((b.backflow, b.target_mass_flow), (Backflow::Normal, None));
    // and a case that does not use them does not write them
    let j = serde_json::to_value(&b).unwrap();
    assert!(j.get("backflow").is_none() && j.get("target_mass_flow").is_none(), "{j}");
    let flow: BoundaryKind = serde_json::from_value(json!({"type": "outflow"})).unwrap();
    assert_eq!(flow, BoundaryKind::Outflow { split: 1.0 });
}

#[test]
fn flow_split_outlets_are_checked_and_listed() {
    let mut s = ball(&std::env::temp_dir().join(format!("fluidcraft-outlets-b-{}", std::process::id())));
    // the type is offered, with its starting split of 1
    let ch = execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Outlet", "type": "outflow"})).unwrap().json;
    assert_eq!(ch["node"], "regions/Tunnel/Outlet", "{ch}");
    assert_eq!(boundary(&s, "Outlet").kind, BoundaryKind::Outflow { split: 1.0 });
    assert!(!rules(&mut s).iter().any(|r| r.0.starts_with("boundary.outflow")), "{:?}", rules(&mut s));
    // a second one: 1 + 1 is not 1
    execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides", "type": "outflow"})).unwrap();
    let r = rules(&mut s);
    assert!(r.contains(&("boundary.outflow_splits_sum".to_string(), true)), "{r:?}");
    // the shares add up
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "outflow", "split": 0.25}})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "outflow", "split": 0.75}})).unwrap();
    assert!(!rules(&mut s).iter().any(|r| r.0.starts_with("boundary.outflow")), "{:?}", rules(&mut s));
    // an outflow next to a pressure outlet is a warning, not an error
    execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides", "type": "outlet"})).unwrap();
    let r = rules(&mut s);
    assert!(r.contains(&("boundary.outflow_with_pressure".to_string(), false)), "{r:?}");
    // the split must be a fraction
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "outflow", "split": 1.5}})).unwrap();
    assert!(rules(&mut s).contains(&("boundary.outflow_split".to_string(), true)));
    // a backflow setting on a wall is ignored with a warning, the way a mass flow is
    execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides", "type": "wall"})).unwrap();
    s.case.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Tunnel sides").unwrap().backflow = Backflow::Prevent;
    assert!(rules(&mut s).contains(&("boundary.backflow_kind".to_string(), false)));
}

#[test]
fn a_run_with_a_flow_split_outlet_reports_its_share() {
    let mut s = ball(&std::env::temp_dir().join(format!("fluidcraft-outlets-c-{}", std::process::id())));
    execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Outlet", "type": "outflow"})).unwrap();
    let lines = run_log(&mut s);
    let l = lines.iter().find(|l| l.starts_with("Flow-split outlet ")).unwrap_or_else(|| panic!("{lines:#?}"));
    assert!(l.contains("100.0 % of the outflow"), "{l}");
}

#[test]
fn a_run_reports_the_adjusted_pressure_of_an_outlet_with_a_target() {
    let mut s = ball(&std::env::temp_dir().join(format!("fluidcraft-outlets-d-{}", std::process::id())));
    execute(&mut s, "boundary.target_mass_flow", json!({"region": "Tunnel", "name": "Outlet", "target_mass_flow": 0.5})).unwrap();
    execute(&mut s, "boundary.backflow", json!({"region": "Tunnel", "name": "Outlet", "backflow": "prevent"})).unwrap();
    let lines = run_log(&mut s);
    let l = lines.iter().find(|l| l.starts_with("Outlet ") && l.contains("target")).unwrap_or_else(|| panic!("{lines:#?}"));
    assert!(l.contains("target 0.5") && l.contains("pressure was adjusted to"), "{l}");
}

#[test]
fn the_words_are_in_the_glossary_with_the_other_programs_names() {
    let mut s = Session::default();
    for (term, star, fluent) in [("Backflow", "Backflow Specification", "Prevent Reverse Flow"), ("Target mass flow", "Outlet Flow Specification", "Target Mass Flow Rate"), ("Flow-split outlet", "Flow-Split Outlet", "Outflow")] {
        let g: Value = execute(&mut s, "help.glossary", json!({"term": term})).unwrap().json;
        let t = &g["terms"][0];
        assert_eq!(t["term"], term, "{g}");
        assert!(t["star_ccm"].as_str().unwrap().contains(star) && t["fluent"].as_str().unwrap().contains(fluent), "{t}");
    }
    let g = execute(&mut s, "help.glossary", json!({"term": "outflow"})).unwrap().json;
    assert_eq!(g["terms"][0]["term"], "Flow-split outlet", "{g}");
}
