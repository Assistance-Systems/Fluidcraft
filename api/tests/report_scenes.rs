// SPDX-License-Identifier: AGPL-3.0-or-later
//! The scenes of the HTML report: each field scene and velocity plane ticked for the report
//! (`in_report`) drawn from the run's saved fields, at its latest saved step or the one asked for.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-report-scenes-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The captions of the report's pictures, in order.
fn captions(html: &str) -> Vec<String> {
    html.split("<figcaption>").skip(1).map(|c| c.split("</figcaption>").next().unwrap().to_string()).collect()
}

#[test]
fn a_finite_volume_report_draws_its_field_scenes_from_the_saved_fields() {
    let dir = tmp("fv");
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    // a field scene, and one that leaves its missing field out with a note
    let scene = |name: &str, field: &str| {
        json!({"scene": {"name": name, "type": "field", "view": {"type": "iso"}, "displayers": [
            {"name": "Plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}, "color": {"type": "field", "field": {"name": field}}}
        ]}})
    };
    execute(&mut s, "scene.add", scene("Mid plane", "Pressure")).unwrap();
    execute(&mut s, "scene.add", scene("Smoke", "No such field")).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let last = execute(&mut s, "results.get", json!({})).unwrap().json["manifest"]["steps"].clone();

    // every scene that can be drawn, at the run's last saved step: the case's velocity planes too
    let page = dir.join("report.html");
    let r = execute(&mut s, "report.html", json!({"path": page})).unwrap().json;
    let names: Vec<&str> = r["scenes"].as_array().unwrap().iter().map(|n| n.as_str().unwrap()).collect();
    assert!(names.contains(&"Mid plane") && names.contains(&"Smoke"), "{r}");
    assert_eq!(r["scenes_step"], last, "{r}");
    assert!(r["scene_notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().starts_with("Smoke: ")), "{r}");
    let html = std::fs::read_to_string(&page).unwrap();
    assert_eq!(captions(&html), names);
    assert!(html.contains("data:image/png;base64,"));

    // a scene unticked for the report stays out of it
    let mut sc = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Smoke"})).unwrap().json["object"].clone();
    sc["in_report"] = json!(false);
    execute(&mut s, "object.set", json!({"kind": "scene", "name": "Smoke", "object": sc})).unwrap();
    let r = execute(&mut s, "report.html", json!({"path": page})).unwrap().json;
    assert!(!r["scenes"].as_array().unwrap().iter().any(|n| n == "Smoke"), "{r}");
    assert!(r.get("scene_notes").is_none(), "{r}");
    // kept with the case as it is written
    assert!(fluidcraft::case::Case::default().scenes.iter().all(|s| s.in_report));
    let toml = s.case.to_toml().unwrap();
    assert_eq!(toml.matches("in_report = false").count(), 1, "{toml}");

    // a step the run did not save is refused with the steps it did
    let e = execute(&mut s, "report.html", json!({"path": page, "step": 7})).unwrap_err();
    assert!(e.message.contains("saved no fields at step 7"), "{e}");
    // and no scenes at all when asked so
    let r = execute(&mut s, "report.html", json!({"path": page, "scenes": false})).unwrap().json;
    assert_eq!(r["scenes"], json!([]), "{r}");
    std::fs::remove_dir_all(&dir).ok();
}
