// SPDX-License-Identifier: AGPL-3.0-or-later
//! Every run leaves a result folder: the case as run, the samples and the solution history.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::checkpoint::Reader;
use serde_json::json;

#[test]
fn a_run_writes_its_results_and_history() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-results-api-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    assert_eq!(execute(&mut s, "results.get", json!({})).unwrap_err().code, "state");
    assert_eq!(execute(&mut s, "run.start", json!({"history_every_s": -1.0})).unwrap_err().code, "bad_params");

    let r = execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap().json;
    assert!(r["results"].as_str().unwrap().ends_with("001"), "{r}");
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    let l = execute(&mut s, "results.list", json!({})).unwrap().json;
    assert_eq!(l["runs"].as_array().unwrap().len(), 1, "{l}");
    assert_eq!(l["runs"][0]["state"], "finished");
    let g = execute(&mut s, "results.get", json!({"samples": true, "max_rows": 5})).unwrap().json;
    let m = &g["manifest"];
    assert_eq!(m["solver"], "lbm");
    assert_eq!(g["residuals"], true, "the lattice run kept its residuals too: {g}");
    assert!(m["finished_ms"].is_u64() && m["device"].as_str().unwrap().len() > 2, "{m}");
    let history = m["history"].as_array().unwrap();
    assert_eq!(history.len(), 1, "the whole solver state is kept at the end (restart files are what runs continue from): {m}");
    assert!(m["post"].as_array().unwrap().len() >= 2, "the fields are saved along the way and at the end: {m}");
    // every saved moment is listed and opens
    let st = execute(&mut s, "results.states", json!({})).unwrap().json;
    let states = st["states"].as_array().unwrap();
    assert!(states.iter().filter(|x| x["kind"] == "fields").count() >= 2, "{st}");
    let first = states.iter().find(|x| x["kind"] == "fields").unwrap();
    let o = execute(&mut s, "results.open", json!({"file": first["file"]})).unwrap().json;
    assert_eq!(o["opened"]["step"], first["step"], "{o}");
    assert!(o["zones"][0]["fields"].as_array().unwrap().iter().any(|f| f["name"] == "Velocity"), "{o}");
    assert_eq!(s.fields().unwrap().step, first["step"].as_u64().unwrap(), "scenes and probes read the opened state");
    execute(&mut s, "results.close", json!({})).unwrap();
    assert!(s.opened.is_none());
    assert_eq!(history.last().unwrap()["step"], m["steps"]);
    assert_eq!(g["columns"], json!(["step", "time [s]", "Fx [N]", "Fy [N]", "Fz [N]", "Cd [-]", "Mx [N m]", "My [N m]", "Mz [N m]"]));
    assert!(g["rows"].as_array().unwrap().len() <= 5);

    // the case as run and the saved states are readable
    let folder = std::path::PathBuf::from(g["folder"].as_str().unwrap());
    let c = fluidcraft::case::Case::load(&folder.join("case.fluidcraft.toml")).unwrap();
    assert_eq!(c.tunnel.stl, stl);
    let last = folder.join(history.last().unwrap()["file"].as_str().unwrap());
    let rd = Reader::new(std::fs::read(last).unwrap()).unwrap();
    assert_eq!(rd.u64("step").unwrap(), m["steps"].as_u64().unwrap());
    assert!(!rd.bytes("populations").unwrap().is_empty());

    // a second run gets the next folder
    execute(&mut s, "run.start", json!({})).unwrap();
    execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap();
    let l = execute(&mut s, "results.list", json!({})).unwrap().json;
    assert_eq!(l["runs"][1]["run"], 2);
    assert_eq!(l["runs"][1]["saved_states"], 1);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn saved_states_follow_the_cases_setting() {
    let mut s = Session::default();
    let r = execute(&mut s, "run.save_fields", json!({})).unwrap().json;
    assert_eq!(r["in_words"], "every 10 min wall-clock, keeping the newest 10");
    assert!(s.case.solver.save_fields.is_none(), "showing changes nothing");
    let r = execute(&mut s, "run.save_fields", json!({"every": 25, "unit": "steps", "keep": 0})).unwrap().json;
    assert_eq!(r["in_words"], "every 25 steps, keeping all");
    assert_eq!(s.save_fields().every, 25.0);
    // run.start's history_every_s overrides it for that run
    s.history_every = Some(0.5);
    assert_eq!(s.save_fields(), fluidcraft_case::results::SaveFieldsSettings::sim_seconds(0.5));
    s.history_every = None;
    let r = execute(&mut s, "run.save_fields", json!({"off": true})).unwrap().json;
    assert_eq!(r["in_words"], "only the last state");
    assert_eq!(execute(&mut s, "run.save_fields", json!({"every": -1})).unwrap_err().code, "bad_params");
    assert_eq!(execute(&mut s, "run.save_fields", json!({"unit": "hours"})).unwrap_err().code, "bad_params");
    // the setting is kept in the case file
    let toml = s.case.to_toml().unwrap();
    assert!(toml.contains("[solver.save_fields]"), "{toml}");
    // a folder without saved states says so
    let empty = std::env::temp_dir().join(format!("fluidcraft-no-states-{}", std::process::id()));
    std::fs::create_dir_all(&empty).unwrap();
    let e = execute(&mut s, "results.states", json!({"folder": empty})).unwrap_err();
    assert!(e.message.contains("no saved states"), "{}", e.message);
    std::fs::remove_dir_all(&empty).ok();
}
