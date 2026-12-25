// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field scenes as pictures: a scene made of displayers, drawn by `scene.render` from a run's
//! live fields and from the fields saved with it, with field functions and derived fields.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-field-scenes-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Keep a copy of a picture where `FLUIDCRAFT_TEST_PICTURES` says, to look at it.
fn keep(name: &str, png: &[u8]) {
    if let Some(dir) = std::env::var_os("FLUIDCRAFT_TEST_PICTURES") {
        std::fs::write(PathBuf::from(dir).join(name), png).unwrap();
    }
}

fn scales(r: &Value) -> Vec<String> {
    r["colour_scales"].as_array().unwrap().iter().map(|s| s["field"].as_str().unwrap().to_string()).collect()
}

#[test]
fn a_field_scene_is_drawn_from_live_and_saved_fields() {
    let dir = tmp("lbm");
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 10, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "field_function.add", json!({"function": {"name": "Speed ratio", "expression": "mag($Velocity) / 10", "unit": ""}})).unwrap();
    let scene = json!({"name": "Flow", "type": "field", "view": {"type": "iso"}, "displayers": [
        {"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "field", "field": {"name": "Pressure"}}},
        {"name": "Mid plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]},
         "color": {"type": "field", "field": {"name": "Velocity", "component": "x"}}},
        {"name": "Lines", "shape": {"type": "streamlines", "field": "Velocity",
         "seeds": {"type": "line", "from": [-0.9, -0.6, 0.0], "to": [-0.9, 0.6, 0.0], "count": 12}, "direction": "both", "max_length": 0.0},
         "color": {"type": "field", "field": {"name": "Speed ratio"}}}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();

    // nothing run yet: no fields to draw, said plainly
    let e = execute(&mut s, "scene.render", json!({"scene": "Flow"})).unwrap_err();
    assert!(e.message.contains("start a run"), "{e}");
    let e = execute(&mut s, "scene.render", json!({"scene": "Geometry"})).unwrap_err();
    assert!(e.message.contains("not a field scene"), "{e}");
    let e = execute(&mut s, "scene.render", json!({})).unwrap_err();
    assert!(e.message.contains("give scene"), "{e}");

    execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    let r = execute(&mut s, "scene.render", json!({"scene": "Flow", "width": 640, "height": 400})).unwrap();
    let png = &r.images[0];
    assert_eq!((png.width, png.height), (640, 400));
    assert!(png.bytes.starts_with(b"\x89PNG"));
    keep("flow_live.png", &png.bytes);
    // one colour bar per field-coloured displayer, titled with the field and its component
    assert_eq!(scales(&r.json), ["Pressure", "Velocity: x", "Speed ratio"], "{}", r.json);
    assert!(r.json["notes"].as_array().unwrap().is_empty(), "{}", r.json);
    let vx = &r.json["colour_scales"][1];
    assert!(vx["max"].as_f64().unwrap() > 5.0 && vx["min"].as_f64().unwrap() < vx["max"].as_f64().unwrap(), "{vx}");
    let step = r.json["step"].as_u64().unwrap();
    assert!(step > 0);

    // the first saved step of the run, read back from its post files
    let f = execute(&mut s, "results.fields", json!({})).unwrap().json;
    let first = f["saved_fields"][0]["step"].as_u64().unwrap();
    assert!(first < step, "{f}");
    let r = execute(&mut s, "scene.render", json!({"scene": "Flow", "run": 1, "step": first, "width": 640, "height": 400})).unwrap();
    assert_eq!(r.json["step"], first);
    keep("flow_saved_first.png", &r.images[0].bytes);
    let e = execute(&mut s, "scene.render", json!({"scene": "Flow", "step": first})).unwrap_err();
    assert!(e.message.contains("step needs run"), "{e}");

    // a field that is not there, and a field function with a mistake: notes, and the rest draws
    let mut o = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Flow"})).unwrap().json["object"].clone();
    o["displayers"][1]["color"]["field"]["name"] = json!("Water fraction");
    execute(&mut s, "object.set", json!({"kind": "scene", "name": "Flow", "object": o})).unwrap();
    execute(&mut s, "field_function.add", json!({"function": {"name": "Broken", "expression": "mag($Velocity", "unit": ""}})).unwrap();
    let mut o = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Flow"})).unwrap().json["object"].clone();
    o["displayers"][2]["color"]["field"]["name"] = json!("Broken");
    execute(&mut s, "object.set", json!({"kind": "scene", "name": "Flow", "object": o})).unwrap();
    let r = execute(&mut s, "scene.render", json!({"scene": "Flow", "width": 320, "height": 200})).unwrap();
    let notes: Vec<&str> = r.json["notes"].as_array().unwrap().iter().map(|n| n.as_str().unwrap()).collect();
    assert!(notes.iter().any(|n| n.contains("Water fraction")), "{notes:?}");
    assert!(notes.iter().any(|n| n.contains("Broken")), "{notes:?}");
    assert_eq!(notes.len(), 2, "each problem once: {notes:?}");
    assert_eq!(scales(&r.json), ["Pressure"], "{}", r.json);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn derived_parts_are_drawn_probed_and_followed_by_scenes() {
    let dir = tmp("derived");
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let shell = dir.join("shell.stl");
    fluidcraft::stl::write_stl(&shell, &fluidcraft::stl::icosphere([0.0; 3], 0.8, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 10, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    for part in [
        json!({"name": "Wake plane", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}}),
        json!({"name": "Bubble", "shape": {"type": "sphere", "centre": [0.0, 0.0, 0.0], "radius": 0.8}}),
        json!({"name": "Wake box", "shape": {"type": "box", "min": [0.6, -0.4, -0.4], "max": [1.6, 0.4, 0.4]}}),
        json!({"name": "Pipe", "shape": {"type": "cylinder", "from": [-1.5, 0.0, 0.0], "to": [1.5, 0.0, 0.0], "radius": 0.7}}),
        json!({"name": "Wake line", "shape": {"type": "line", "from": [-2.0, 0.0, 0.0], "to": [3.0, 0.0, 0.0]}}),
        json!({"name": "Behind", "shape": {"type": "point", "at": [1.2, 0.0, 0.0]}}),
        json!({"name": "Shell", "shape": {"type": "stl", "path": shell}}),
    ] {
        execute(&mut s, "derived_part.add", json!({"part": part})).unwrap();
    }
    let speed = json!({"type": "field", "field": {"name": "Velocity"}});
    let scene = json!({"name": "Parts", "type": "field", "displayers": [
        {"name": "On parts", "shape": {"type": "surfaces", "names": ["Wake plane", "Bubble", "Wake box", "Pipe", "Wake line", "Behind", "Shell"]}, "color": speed},
        {"name": "Arrows on the bubble", "shape": {"type": "vectors", "at": {"type": "surfaces", "names": ["Bubble"]}}, "color": speed},
        {"name": "From the line", "shape": {"type": "streamlines", "seeds": {"type": "surfaces", "names": ["Wake line"], "count": 0}}, "color": speed},
        {"name": "Oil film", "shape": {"type": "surface_streamlines", "on": [], "count": 60}, "color": speed},
        {"name": "In the plane", "shape": {"type": "surface_streamlines", "on": ["Wake plane"], "count": 40}, "color": speed}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    let r = execute(&mut s, "scene.render", json!({"scene": "Parts", "width": 800, "height": 500})).unwrap();
    keep("derived_parts.png", &r.images[0].bytes);
    assert!(r.json["notes"].as_array().unwrap().is_empty(), "{}", r.json);
    assert_eq!(r.json["colour_scales"].as_array().unwrap().len(), 5, "{}", r.json);

    // probes: a line gives a plot, a point a value, a surface its mean
    let line = execute(&mut s, "part.probe", json!({"part": "Wake line", "field": "Velocity", "component": "x"})).unwrap().json;
    let rows = line["rows"].as_array().unwrap();
    assert!(rows.len() > 100, "{line}");
    assert_eq!(line["columns"][4], "Velocity: x");
    // the line crosses the ball: no values inside it
    assert!(rows.iter().all(|r| r[1].as_f64().unwrap().abs() > 0.4), "{line}");
    let point = execute(&mut s, "part.probe", json!({"part": "Behind", "field": "Pressure"})).unwrap().json;
    assert!(point["value"].as_f64().is_some(), "{point}");
    let bubble = execute(&mut s, "part.probe", json!({"part": "Bubble", "field": "Velocity"})).unwrap().json;
    let area = bubble["area_m2"].as_f64().unwrap();
    assert!((area - 4.0 * std::f64::consts::PI * 0.64).abs() < 0.1 * 4.0 * std::f64::consts::PI * 0.64, "{bubble}");
    assert!(bubble["mean"].as_f64().unwrap() > 0.0 && bubble["min"].as_f64() <= bubble["max"].as_f64(), "{bubble}");
    let shell_ = execute(&mut s, "part.probe", json!({"part": "Shell", "field": "Pressure"})).unwrap().json;
    assert!(shell_["triangles"].as_u64().unwrap() > 100, "{shell_}");
    let e = execute(&mut s, "part.probe", json!({"part": "Nope", "field": "Pressure"})).unwrap_err();
    assert!(e.message.contains("Wake line"), "{e}");

    // renaming a part follows into the scenes; the case file keeps the parts
    execute(&mut s, "object.rename", json!({"kind": "derived_part", "name": "Bubble", "new_name": "Ball shell"})).unwrap();
    let o = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Parts"})).unwrap().json["object"].clone();
    assert_eq!(o["displayers"][1]["shape"]["at"]["names"][0], "Ball shell", "{o}");
    let back = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(back.derived_parts, s.case.derived_parts);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_scene_may_name_boundaries_and_parts_as_the_tree_does() {
    let dir = tmp("names");
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    s.case = fluidcraft::case::Case::starting(Default::default());
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let wall = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces.clone();
    let [surface] = &wall[..] else { panic!("one surface: {wall:?}") };
    let part = surface.split_once('/').expect("a surface of the part").0;
    let drawn = |s: &Session| -> Vec<String> {
        let fluidcraft::case::SceneKind::Field(f) = &s.case.scenes.by_name("Wall").unwrap().kind else { panic!("a field scene") };
        f.displayers[0].surface_names().into_iter().map(str::to_string).collect()
    };
    // the solution knows a surface by its own name, and that is what the scene gets
    let shape = json!({"type": "surfaces", "names": ["Part surface"]});
    let scene = json!({"name": "Wall", "type": "field", "displayers": [{"name": "Wall", "shape": shape, "color": {"type": "solid", "rgb": [0.5, 0.5, 0.5]}}]});
    execute(&mut s, "scene.add", json!({ "scene": scene })).unwrap();
    assert_eq!(drawn(&s), wall);
    // so with a part's name, each surface once; a surface's own name and one that nothing has stay
    let names = json!([part, "domain/z-", "Part surface", "Nobody"]);
    execute(&mut s, "object.patch", json!({"kind": "scene", "name": "Wall", "path": "/displayers/0/shape/names", "value": names})).unwrap();
    assert_eq!(drawn(&s), [surface.as_str(), "domain/z-", "Nobody"]);
    std::fs::remove_dir_all(&dir).ok();
}
