// SPDX-License-Identifier: AGPL-3.0-or-later
//! Three things that went wrong without a word while demo cases were being set up: a mesh asked
//! for without prism layers got them, a start at rest was taken and not used, and a run that blew
//! up ended as a finished one.

use fluidcraft::tunnel::InitMode;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::PathBuf;

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-silent-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A 1 m ball in the wind tunnel, results in `dir`.
fn ball(dir: &std::path::Path, speed: f64) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": speed, "out": dir.join("out")})).unwrap();
    s
}

fn layers(s: &mut Session, mesh: &str) -> Value {
    execute(s, "value.explain", json!({"node": format!("meshes/{mesh}"), "field": "prism_layers"})).unwrap().json
}

fn auto_mesh(name: &str) -> Value {
    json!({"name": name, "type": "polyhedral", "source": "automated", "base_size": 0.25})
}

#[test]
fn a_mesh_added_with_no_prism_layers_has_none() {
    let dir = temp("layers");
    let mut s = ball(&dir, 10.0);
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();

    let mut bare = auto_mesh("Bare");
    bare["prism_layers"] = json!(0);
    execute(&mut s, "mesh.add", json!({"mesh": bare})).unwrap();
    let v = layers(&mut s, "Bare");
    assert_eq!((v["value"].as_f64(), &v["auto"]), (Some(0.0), &json!(false)), "{v}");
    // a count of your own puts them back
    execute(&mut s, "object.patch", json!({"kind": "mesh", "name": "Bare", "path": "/prism_layers", "value": 3})).unwrap();
    let got = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Bare"})).unwrap().json;
    assert_eq!(got["object"]["prism_layers"], 3, "{got}");
    assert!(got["object"].pointer("/controls/no_prism_layers").is_none(), "{got}");

    // "New mesh" in Studio sends the mesh itself, with its automatic 0: still automatic
    let mut new = auto_mesh("From the tree");
    new["prism_layers"] = json!(0);
    let edit = fluidcraft::case::Edit::AddMesh { mesh: serde_json::from_value(new).unwrap() };
    let mut params = serde_json::to_value(&edit).unwrap();
    params.as_object_mut().unwrap().remove("command");
    execute(&mut s, "mesh.add", params).unwrap();
    let v = layers(&mut s, "From the tree");
    assert_eq!(v["auto"], true, "{v}");

    // left out, FluidCraft chooses them, and a copy of that mesh leaves the choice to it too
    execute(&mut s, "mesh.add", json!({"mesh": auto_mesh("Layered")})).unwrap();
    let v = layers(&mut s, "Layered");
    assert_eq!(v["auto"], true, "{v}");
    assert!(v["value"].as_f64().unwrap() > 0.0, "{v}");
    let clip = execute(&mut s, "clipboard.copy", json!({"paths": ["meshes/Layered"]})).unwrap().json["clip"].as_str().unwrap().to_string();
    let before: Vec<String> = s.case.meshes.iter().map(|m| m.name.clone()).collect();
    execute(&mut s, "clipboard.paste", json!({"clip": clip})).unwrap();
    let copy = s.case.meshes.iter().map(|m| m.name.clone()).find(|n| !before.contains(n)).expect("a pasted mesh");
    let v = layers(&mut s, &copy);
    assert_eq!(v["auto"], true, "{v}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_finite_volume_solver_says_that_init_is_not_its_start() {
    let dir = temp("init");
    let mut s = ball(&dir, 10.0);
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();

    let e = execute(&mut s, "case.set", json!({"init": {"mode": "rest"}, "speed": 12.0})).unwrap_err();
    assert_eq!(e.code, "bad_params", "{e}");
    assert!(e.message.contains("physics.set") && e.message.contains("finite-volume"), "{e}");
    // refused as a whole: nothing of the call was taken
    assert_eq!((s.case.tunnel.init.mode, s.case.tunnel.speed), (InitMode::Freestream, 10.0));
    // the free stream is what the finite-volume solver starts from anyway
    execute(&mut s, "case.set", json!({"init": {"mode": "freestream"}})).unwrap();
    // with the lattice Boltzmann solver chosen in the same call, it is taken
    execute(&mut s, "case.set", json!({"init": {"mode": "rest"}, "collision": "trt"})).unwrap();
    assert_eq!(s.case.tunnel.init.mode, InitMode::Rest);
    std::fs::remove_dir_all(&dir).ok();
}

/// A new case starts a lattice run with a weak swirl. A start given in part keeps the rest of it, a file that says nothing
/// of the swirl has none, and the finite-volume solver, which has no use for it, refuses it.
#[test]
fn a_new_case_starts_with_a_swirl() {
    let dir = temp("swirl");
    let mut s = ball(&dir, 10.0);
    let start = |s: &Session| (s.case.tunnel.init.mode, s.case.tunnel.init.disturbance);
    assert_eq!(start(&s), (InitMode::Freestream, 0.02));
    execute(&mut s, "case.set", json!({"init": {"mode": "rest"}})).unwrap();
    assert_eq!(start(&s), (InitMode::Rest, 0.02));
    execute(&mut s, "case.set", json!({"init": {"disturbance": 0.05}})).unwrap();
    assert_eq!(start(&s), (InitMode::Rest, 0.05));
    let e = execute(&mut s, "case.set", json!({"init": {"mode": "freestream", "disturbance": 0.5}})).unwrap_err();
    assert!(e.message.contains("init.disturbance must be between 0 and 0.2"), "{e}");
    assert_eq!(start(&s), (InitMode::Rest, 0.05), "refused as a whole");

    let (file, older) = (dir.join("a.fluidcraft.toml"), dir.join("older.fluidcraft.toml"));
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains("disturbance = 0.05"), "{text}");
    std::fs::write(&older, text.replace("disturbance = 0.05\n", "")).unwrap();
    execute(&mut s, "case.open", json!({"path": older})).unwrap();
    assert_eq!(start(&s), (InitMode::Rest, 0.0));

    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let e = execute(&mut s, "case.set", json!({"init": {"disturbance": 0.02}})).unwrap_err();
    assert!(e.message.contains("finite-volume"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_lattice_run_that_blows_up_has_failed() {
    let dir = temp("diverge");
    let mut s = ball(&dir, 1.0);
    // a second inlet in the floor at a thousand times the free stream: the lattice cannot carry it
    execute(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides \u{2212}Z", "kind": {"type": "inlet", "speed": 1000.0, "direction": [0.0, 0.0, 1.0]}})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 2.0, "device": "cpu"})).unwrap();

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "failed", "{st}");
    assert!(st["error"].as_str().is_some_and(|e| e.contains("diverged")), "{st}");
    let results = execute(&mut s, "results.get", json!({})).unwrap().json;
    assert_eq!(results["manifest"]["state"], "failed", "{results}");

    // the command line runs the same case: it must not report a result either
    let mut case = s.case.clone();
    case.tunnel.out = dir.join("cli");
    let e = fluidcraft::tunnel::run(&case).expect_err("a blown-up run is an error").to_string();
    assert!(e.contains("diverged"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}
