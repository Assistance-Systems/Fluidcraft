// SPDX-License-Identifier: AGPL-3.0-or-later
//! Pictures of field scenes through `execute`: live annotations, picture options (text scale,
//! transparent background), clip planes, mirror copies and named views.

use fluidcraft_api::{execute, Session};
use fluidcraft_post::Image;
use serde_json::{json, Value};
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-scene-pictures-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A ball of radius 0.5 m in a small lattice run, with a field scene "Ball" seen from above.
fn ball(name: &str) -> Session {
    let dir = tmp(name);
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 10, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    let scene = json!({"name": "Ball", "type": "field", "view": {"type": "top"}, "outline": false, "axes": false, "displayers": [
        {"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.9, 0.1, 0.1]}}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    s
}

fn picture(s: &mut Session, extra: Value) -> (Image, Value) {
    let mut p = json!({"scene": "Ball", "width": 480, "height": 360});
    for (k, v) in extra.as_object().unwrap() {
        p[k] = v.clone();
    }
    let r = execute(s, "scene.render", p).unwrap();
    (Image::from_png(&r.images[0].bytes).unwrap(), r.json)
}

/// Pixels that are the ball's red.
fn red(img: &Image) -> usize {
    img.rgba.as_chunks::<4>().0.iter().filter(|p| p[0] > 150 && p[1] < 120 && p[2] < 120 && p[3] > 0).count()
}

/// Width and height of the box round the ball's red pixels.
fn red_box(img: &Image) -> (usize, usize) {
    let hits: Vec<(usize, usize)> = img.rgba.as_chunks::<4>().0.iter().enumerate().filter(|(_, p)| p[0] > 150 && p[1] < 120 && p[2] < 120 && p[3] > 0).map(|(i, _)| (i % img.width as usize, i / img.width as usize)).collect();
    let (x0, x1) = (hits.iter().map(|h| h.0).min().unwrap(), hits.iter().map(|h| h.0).max().unwrap());
    let (y0, y1) = (hits.iter().map(|h| h.1).min().unwrap(), hits.iter().map(|h| h.1).max().unwrap());
    (x1 - x0 + 1, y1 - y0 + 1)
}

fn ink(img: &Image) -> usize {
    img.rgba.as_chunks::<4>().0.iter().filter(|p| p[..3] == [25, 25, 25] && p[3] == 255).count()
}

/// Set fields of the scene through object.set, as an agent does.
fn set_scene(s: &mut Session, change: impl FnOnce(&mut Value)) {
    let mut o = scene_kind(s);
    change(&mut o);
    execute(s, "object.set", json!({"kind": "scene", "name": "Ball", "object": o})).unwrap();
}

fn scene_kind(s: &mut Session) -> Value {
    execute(s, "object.get", json!({"kind": "scene", "name": "Ball"})).unwrap().json["object"].clone()
}

#[test]
fn live_annotations_clip_planes_mirrors_and_picture_options() {
    let mut s = ball("all");
    let (plain, j) = picture(&mut s, json!({}));
    let step = j["step"].as_u64().unwrap();
    let whole = red(&plain);
    assert!(whole > 3000, "{whole}");
    // the ball's own colours drawn on white; nothing else
    assert_eq!(plain.pixel(2, 2), [255, 255, 255, 255]);

    // a transparent background has no opacity where nothing is drawn, and the ball is the same
    let (see_through, _) = picture(&mut s, json!({"transparent": true}));
    assert_eq!(see_through.pixel(2, 2)[3], 0);
    assert!(red(&see_through).abs_diff(whole) * 100 < whole, "{} vs {whole}", red(&see_through));

    // live annotation: {step} writes the step of the fields, like the same text typed out
    set_scene(&mut s, |k| k["annotations"] = json!([{"text": "step {step}", "x": 0.5, "y": 0.1}]));
    let (live, _) = picture(&mut s, json!({"transparent": false}));
    set_scene(&mut s, |k| k["annotations"] = json!([{"text": format!("step {step}"), "x": 0.5, "y": 0.1}]));
    let (typed, _) = picture(&mut s, json!({}));
    assert_eq!(live, typed);
    assert!(ink(&live) > 20, "text is drawn");
    // an annotation with a report value and a case value fills in too
    set_scene(&mut s, |k| k["annotations"] = json!([{"text": "{time} {report:No such report}", "x": 0.5, "y": 0.1}]));
    let (odd, _) = picture(&mut s, json!({}));
    assert!(ink(&odd) > 20);

    // text scale: bigger text, more ink
    set_scene(&mut s, |k| k["annotations"] = json!([{"text": "step {step}", "x": 0.5, "y": 0.1}]));
    let (big, _) = picture(&mut s, json!({"text_scale": 2.0}));
    assert!(ink(&big) as f64 > 1.4 * ink(&live) as f64, "{} {}", ink(&big), ink(&live));
    set_scene(&mut s, |k| k["annotations"] = json!([]));

    // clip: hide X > 0 and about half the ball is left
    set_scene(&mut s, |k| k["clip"] = json!([{"point": [0.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}]));
    let (clipped, _) = picture(&mut s, json!({}));
    let ratio = red(&clipped) as f64 / whole as f64;
    assert!(ratio > 0.3 && ratio < 0.7, "{ratio}");
    assert_eq!(scene_kind(&mut s)["clip"][0]["enabled"], true, "a plane is enabled unless it says not");
    // a displayer that is not clipped keeps its whole; a switched-off plane clips nothing
    set_scene(&mut s, |k| k["displayers"][0]["clipped"] = json!(false));
    assert_eq!(red(&picture(&mut s, json!({})).0), whole);
    set_scene(&mut s, |k| {
        k["displayers"][0]["clipped"] = json!(true);
        k["clip"][0]["enabled"] = json!(false);
    });
    assert_eq!(red(&picture(&mut s, json!({})).0), whole);
    set_scene(&mut s, |k| k["clip"] = json!([]));

    // mirror: a copy of the ball about X = 0.5 sits beside it
    set_scene(&mut s, |k| k["displayers"][0]["mirror"] = json!({"normal": "X", "at": 0.5}));
    let (mirrored, _) = picture(&mut s, json!({}));
    // (the picture is framed on both again, so compare the shape: one ball is as wide as high, two are not)
    let (w0, h0) = red_box(&plain);
    let (w1, h1) = red_box(&mirrored);
    assert!((w0 as f64 / h0 as f64) < 1.15 && (w1 as f64 / h1 as f64) > 1.3, "{w0}x{h0} then {w1}x{h1}");
    set_scene(&mut s, |k| k["displayers"][0]["mirror"] = Value::Null);

    // the picture size is kept with the scene
    set_scene(&mut s, |k| k["picture"] = json!({"width": 1920, "height": 1080, "text_scale": 1.5, "transparent": true}));
    let k = scene_kind(&mut s);
    assert_eq!((k["picture"]["width"].as_u64(), k["picture"]["text_scale"].as_f64(), k["picture"]["transparent"].as_bool()), (Some(1920), Some(1.5), Some(true)));
}

#[test]
fn named_views_are_saved_applied_renamed_and_deleted_through_commands() {
    let mut s = Session::default();
    let scene = json!({"name": "Ball", "type": "field", "view": {"type": "front"}, "displayers": []});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    // from a scene, or from a camera
    execute(&mut s, "view.add", json!({"name": "Front", "from_scene": "Ball"})).unwrap();
    execute(&mut s, "view.add", json!({"name": "Close", "camera": {"type": "custom", "eye": [3.0, 0.0, 1.0], "target": [0.0, 0.0, 0.0], "up": [0.0, 0.0, 1.0]}})).unwrap();
    assert_eq!(s.case.views.len(), 2);
    assert_eq!(s.case.views.by_name("Front").unwrap().camera, fluidcraft_case::scene::View::Front);
    // errors say what is wrong
    assert!(execute(&mut s, "view.add", json!({"name": "X"})).unwrap_err().message.contains("from_scene"));
    assert!(execute(&mut s, "view.add", json!({"name": "X", "from_scene": "Nope"})).unwrap_err().message.contains("no scene"));
    assert!(execute(&mut s, "view.add", json!({"name": " ", "from_scene": "Ball"})).unwrap_err().message.contains("name"));
    // saving under an existing name replaces it
    execute(&mut s, "view.add", json!({"name": "Front", "camera": {"type": "top"}})).unwrap();
    assert_eq!((s.case.views.len(), s.case.views.by_name("Front").unwrap().camera), (2, fluidcraft_case::scene::View::Top));
    execute(&mut s, "view.rename", json!({"name": "Front", "new_name": "Plan"})).unwrap();
    assert!(execute(&mut s, "view.rename", json!({"name": "Plan", "new_name": "Close"})).unwrap_err().message.contains("already"));
    assert!(s.case.views.by_name("Plan").is_some() && s.case.views.by_name("Front").is_none());
    execute(&mut s, "view.delete", json!({"name": "Close"})).unwrap();
    assert!(execute(&mut s, "view.delete", json!({"name": "Close"})).is_err());
    // the case file keeps them, and an old file with none opens
    let text = s.case.to_toml().unwrap();
    assert_eq!(fluidcraft::case::Case::from_toml(&text).unwrap().views.len(), 1);
    let none = fluidcraft::case::Case::default().to_toml().unwrap();
    assert!(!none.contains("views") && fluidcraft::case::Case::from_toml(&none).unwrap().views.is_empty());
    // undo takes it back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.views.by_name("Close").is_some() && s.case.views.len() == 2, "undo brings the deleted view back");
}

#[test]
fn scene_render_draws_from_a_named_view() {
    let mut s = ball("views");
    execute(&mut s, "view.add", json!({"name": "Side", "camera": {"type": "right"}})).unwrap();
    let (own, _) = picture(&mut s, json!({}));
    let (side, _) = picture(&mut s, json!({"view": "Side"}));
    assert_ne!(own, side);
    let e = execute(&mut s, "scene.render", json!({"scene": "Ball", "view": "Nope"})).unwrap_err();
    assert!(e.message.contains("no named view") && e.message.contains("Side"), "{e}");
}

/// A displayer is a node of the tree: its menu gives the eye as `object.set` on the scene, which
/// hides it and is one undo step; the node path finds it by its index.
#[test]
fn a_displayers_eye_hides_it_and_undoes() {
    let mut s = Session::default();
    let one = |n: &str| json!({"name": n, "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.5, 0.5, 0.5]}});
    execute(&mut s, "scene.add", json!({"scene": {"name": "Flow", "type": "field", "displayers": [one("Walls"), one("Wake")]}})).unwrap();
    let menu = execute(&mut s, "node.actions", json!({"path": "scenes/Flow/displayers/1"})).unwrap().json;
    let eye = menu["actions"].as_array().unwrap().iter().find(|a| a["label"] == "Hide").unwrap_or_else(|| panic!("no Hide in {menu}")).clone();
    execute(&mut s, eye["command"].as_str().unwrap(), eye["params"].clone()).unwrap();
    let shown = |s: &mut Session| {
        let o = execute(s, "object.get", json!({"kind": "scene", "name": "Flow"})).unwrap().json;
        o["object"]["displayers"].as_array().unwrap().iter().map(|d| d["visible"].as_bool().unwrap_or(true)).collect::<Vec<_>>()
    };
    assert_eq!(shown(&mut s), [true, false]);
    let menu = execute(&mut s, "node.actions", json!({"path": "scenes/Flow/displayers/1"})).unwrap().json;
    assert!(menu["actions"].as_array().unwrap().iter().any(|a| a["label"] == "Show"));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(shown(&mut s), [true, true]);
}
