// SPDX-License-Identifier: AGPL-3.0-or-later
//! Pictures saved as a case runs (a field scene's Save a picture every; STAR-CCM+: its hardcopy
//! update): a PNG file of the scene in the run's folder every so many steps, drawn as
//! `scene.render` draws it, listed in the run's manifest.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-scene-pictures-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A session with a ball of radius 0.5 m, its results going into `dir`/out.
fn session(dir: &Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    s
}

/// Width and height of a PNG file, from its header.
fn png_size(bytes: &[u8]) -> (u32, u32) {
    assert_eq!(&bytes[..8], b"\x89PNG\r\n\x1a\n");
    let be = |i: usize| u32::from_be_bytes(bytes[i..i + 4].try_into().unwrap());
    (be(16), be(20))
}

/// A field scene of the ball and the plane through its middle, coloured by the velocity along X.
fn scene(name: &str, hardcopy: Value) -> Value {
    json!({"name": name, "type": "field", "view": {"type": "iso"}, "hardcopy": hardcopy, "displayers": [
        {"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "field", "field": {"name": "Pressure"}}},
        {"name": "Plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]},
         "color": {"type": "field", "field": {"name": "Velocity", "component": "x"}}}
    ]})
}

/// Run to the end; the run's folder and manifest.
fn run_to_end(s: &mut Session) -> (PathBuf, Value) {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let r = execute(s, "results.get", json!({})).unwrap().json;
    (PathBuf::from(r["folder"].as_str().unwrap()), r["manifest"].clone())
}

/// The pictures a run's manifest lists, as (scene, step); each file is there, `size` pixels.
fn pictures(folder: &Path, m: &Value, size: (u32, u32)) -> Vec<(String, u64)> {
    let list = m["pictures"].as_array().cloned().unwrap_or_default();
    list.iter()
        .map(|p| {
            let file = folder.join(p["file"].as_str().unwrap());
            let bytes = std::fs::read(&file).unwrap_or_else(|e| panic!("{}: {e}", file.display()));
            assert_eq!(png_size(&bytes), size, "{}", file.display());
            (p["scene"].as_str().unwrap().to_string(), p["step"].as_u64().unwrap())
        })
        .collect()
}

#[test]
fn a_finite_volume_run_saves_a_picture_of_a_scene_every_few_steps() {
    let dir = tmp("fv");
    let mut s = session(&dir);
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    execute(&mut s, "scene.add", json!({"scene": scene("Mid plane", json!({"every": 4, "width": 320, "height": 200}))})).unwrap();
    // a scene without the setting saves none
    execute(&mut s, "scene.add", json!({"scene": scene("Quiet", Value::Null)})).unwrap();

    let (folder, m) = run_to_end(&mut s);
    assert_eq!(pictures(&folder, &m, (320, 200)), [("Mid plane".to_string(), 4), ("Mid plane".to_string(), 8)], "{m}");
    assert_eq!(m["pictures"][0]["file"], "pictures/Mid plane/000004.png");
    assert!(!folder.join("pictures/Quiet").exists());

    // set through object.set as any other setting of the scene (an agent's way; Studio's panel
    // does the same): every 3 steps of the next run, the size left as it is
    let mut sc = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Mid plane"})).unwrap().json["object"].clone();
    sc["hardcopy"]["every"] = json!(3);
    execute(&mut s, "object.set", json!({"kind": "scene", "name": "Mid plane", "object": sc})).unwrap();
    let (folder, m) = run_to_end(&mut s);
    let steps: Vec<u64> = pictures(&folder, &m, (320, 200)).into_iter().map(|p| p.1).collect();
    assert_eq!(steps, [3, 6, 9], "{m}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_lattice_run_saves_pictures_as_well() {
    let dir = tmp("lbm");
    let mut s = session(&dir);
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "scene.add", json!({"scene": scene("Mid plane", json!({"every": 25, "width": 200, "height": 150}))})).unwrap();
    let (folder, m) = run_to_end(&mut s);
    let steps: Vec<u64> = pictures(&folder, &m, (200, 150)).into_iter().map(|p| p.1).collect();
    let last = m["steps"].as_u64().unwrap();
    // at the end of the first chunk of steps that reaches each 25 steps more
    assert!(!steps.is_empty() && steps[0] >= 25 && *steps.last().unwrap() <= last, "{steps:?} of {last} steps: {m}");
    assert!(steps.windows(2).all(|w| w[1] >= w[0] + 25), "{steps:?}");
    std::fs::remove_dir_all(&dir).ok();
}
