// SPDX-License-Identifier: AGPL-3.0-or-later
//! `scene.pick`: what a field scene's picture shows at a pixel, the hover probe of Studio's
//! field scenes for agents; `scene.render`'s highlight; Show in scene (`scene.add_displayer`).

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-scene-pick-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn pick(s: &mut Session, x: u32, y: u32) -> Value {
    execute(s, "scene.pick", json!({"scene": "Probe", "x_px": x, "y_px": y, "width": 480, "height": 360})).unwrap().json
}

/// A ball of radius 0.5 m in a small lattice run, and field scene "Probe" seen from above: the
/// ball coloured by pressure over a square below it (derived part "Floor") coloured by velocity.
/// With `run` false the case has not run.
fn ball(name: &str, run: bool) -> (Session, PathBuf) {
    let dir = tmp(name);
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 10, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    let floor = json!({"name": "Floor", "shape": {"type": "grid", "origin": [-1.5, -1.5, -0.6], "u": [3.0, 0.0, 0.0], "v": [0.0, 3.0, 0.0], "resolution": [30, 30]}});
    execute(&mut s, "derived_part.add", json!({"part": floor})).unwrap();
    let scene = json!({"name": "Probe", "type": "field", "view": {"type": "top"}, "outline": false, "displayers": [
        {"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "field", "field": {"name": "Pressure"}}},
        {"name": "Below", "shape": {"type": "surfaces", "names": ["Floor"]}, "color": {"type": "field", "field": {"name": "Velocity", "component": "x"}}}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    if run {
        execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap();
        let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
        assert_eq!(st["state"], "finished", "{st}");
    }
    (s, dir)
}

/// The middle of the scene's part of a 480 × 360 picture, from what scene.pick says of its corner.
fn middle(s: &mut Session) -> (u32, u32) {
    let r = pick(s, 0, 0);
    let area: Vec<u32> = r["scene_area_px"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as u32).collect();
    ((area[0] + area[2]) / 2, (area[1] + area[3]) / 2)
}

#[test]
fn a_pixel_of_a_field_scene_reads_the_point_the_part_and_the_value_there() {
    let (mut s, dir) = ball("ball", false);
    // no fields yet: as scene.render says
    let e = execute(&mut s, "scene.pick", json!({"scene": "Probe", "x_px": 10, "y_px": 10})).unwrap_err();
    assert!(e.message.contains("start a run"), "{e}");

    execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    // the picture's top-left corner is its title: not the scene, and it says where the scene is
    let r = pick(&mut s, 0, 0);
    assert!(r["point"].is_null() && r["note"].as_str().unwrap().contains("not on the scene"), "{r}");
    let (cx, cy) = middle(&mut s);

    // the middle of the scene: the top of the ball, coloured by pressure
    let r = pick(&mut s, cx, cy);
    assert!(r["point"].is_array(), "{r}");
    let p: Vec<f64> = r["point"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(p[2] > 0.4 && (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() < 0.6, "{r}");
    assert_eq!((r["displayer"].as_str(), r["field"].as_str(), r["unit"].as_str()), (Some("Ball"), Some("Pressure"), Some("Pa")), "{r}");
    assert!(r["value"].as_f64().unwrap().is_finite(), "{r}");
    // named after the part the surface belongs to
    let part = r["part"].as_str().unwrap().to_string();
    assert!(!part.is_empty() && part != "Floor", "{r}");
    let text = r["text"].as_str().unwrap();
    assert!(text.starts_with("Pressure: ") && text.contains(" Pa at X ") && text.ends_with(&format!(" m ({part})")), "{text}");

    // beside the ball: the derived part below it, coloured by velocity
    let r = pick(&mut s, cx - 90, cy);
    assert_eq!((r["part"].as_str(), r["displayer"].as_str()), (Some("Floor"), Some("Below")), "{r}");
    assert_eq!((r["field"].as_str(), r["unit"].as_str()), (Some("Velocity: x"), Some("m/s")), "{r}");
    assert!((r["point"][2].as_f64().unwrap() + 0.6).abs() < 1e-3, "{r}");
    assert!(r["text"].as_str().unwrap().starts_with("Velocity x: "), "{r}");

    // the picture scene.render gives shows the ball at the middle of the scene and something
    // other than the background there
    let img = execute(&mut s, "scene.render", json!({"scene": "Probe", "width": 480, "height": 360})).unwrap();
    let png = fluidcraft_post::Image::from_png(&img.images[0].bytes).unwrap();
    assert_ne!(png.pixel(cx, cy), [255, 255, 255, 255]);

    // a pixel outside the picture, and an unknown scene
    let e = execute(&mut s, "scene.pick", json!({"scene": "Probe", "x_px": 480, "y_px": 0, "width": 480, "height": 360})).unwrap_err();
    assert!(e.message.contains("outside the 480 × 360 picture"), "{e}");
    let e = execute(&mut s, "scene.pick", json!({"scene": "Nope", "x_px": 1, "y_px": 1})).unwrap_err();
    assert!(e.message.contains("no scene"), "{e}");
    // reading changes nothing: no undo step
    assert!(execute(&mut s, "case.undo", json!({})).unwrap().json["undone"].as_str().unwrap_or_default().contains("scene"), "the last change is still adding the scene");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn scene_render_highlights_what_it_names_in_the_pick_colour() {
    let (mut s, dir) = ball("highlight", true);
    let (cx, cy) = middle(&mut s);
    let part = pick(&mut s, cx, cy)["part"].as_str().unwrap().to_string();
    let render = |s: &mut Session, highlight: Value| {
        let out = execute(s, "scene.render", json!({"scene": "Probe", "width": 480, "height": 360, "highlight": highlight})).unwrap();
        (out.json, fluidcraft_post::Image::from_png(&out.images[0].bytes).unwrap())
    };
    let (j, plain) = render(&mut s, json!([]));
    assert!(j.get("highlight").is_none(), "{j}");
    // the derived part below the ball, by name: tinted in the pick colour there, the ball as it was
    let (j, lit) = render(&mut s, json!(["Floor"]));
    assert!(j["highlight"].as_str().unwrap().contains("pick colour"), "{j}");
    let (floor, ball) = ((cx - 90, cy), (cx, cy));
    let [pr, pg, pb] = fluidcraft_post::highlight::PICK;
    let was = plain.pixel(floor.0, floor.1);
    let tinted = [0.6 * was[0] as f32 + 0.4 * pr as f32, 0.6 * was[1] as f32 + 0.4 * pg as f32, 0.6 * was[2] as f32 + 0.4 * pb as f32];
    let now = lit.pixel(floor.0, floor.1);
    assert!((0..3).all(|k| (now[k] as f32 - tinted[k]).abs() <= 4.0), "{was:?} tinted is {now:?}, not {tinted:?}");
    assert_eq!(lit.pixel(ball.0, ball.1), plain.pixel(ball.0, ball.1));
    // the part by its name: now the ball
    let (_, lit) = render(&mut s, json!([part]));
    assert_ne!(lit.pixel(ball.0, ball.1), plain.pixel(ball.0, ball.1));
    assert_eq!(lit.pixel(floor.0, floor.1), plain.pixel(floor.0, floor.1));
    // the boundary on it: a lattice run draws the part whole, so the same
    let (_, by_boundary) = render(&mut s, json!(["Part surface"]));
    assert_eq!(by_boundary.pixel(ball.0, ball.1), lit.pixel(ball.0, ball.1));
    // a side of the domain this scene does not draw, and a name nothing has
    let (j, lit) = render(&mut s, json!(["domain/x-"]));
    assert!(j["highlight"].as_str().unwrap().contains("nothing it names is drawn"), "{j}");
    assert_eq!(lit.pixel(floor.0, floor.1), plain.pixel(floor.0, floor.1));
    let e = execute(&mut s, "scene.render", json!({"scene": "Probe", "highlight": ["Nope"]})).unwrap_err();
    assert!(e.message.contains("nothing is named \"Nope\""), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A physics zone shows in a field scene by its name, in its own shape: a bush beside the ball,
/// added by the zone's own menu. The scene follows the zone when it gets another name.
#[test]
fn a_physics_zone_shows_in_a_scene_as_its_shape() {
    let (mut s, dir) = ball("zone", true);
    let exec = |s: &mut Session, id: &str, p: Value| execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json;
    let bush = json!({"name": "Bush", "shape": {"type": "sphere", "centre": [1.2, 0.8, 0.0], "radius": 0.3}, "model": {"type": "vegetation", "plant": "hedge"}});
    exec(&mut s, "zone.add", json!({"region": "Tunnel", "zone": bush}));
    // looking at it along −Z
    let view = json!({"type": "custom", "eye": [1.2, 0.8, 5.0], "target": [1.2, 0.8, 0.0], "up": [0.0, 1.0, 0.0]});
    let green = json!({"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.2, 0.5, 0.2]}});
    exec(&mut s, "scene.add", json!({"scene": {"name": "Garden", "type": "field", "view": view, "outline": false, "displayers": [green]}}));

    let show = |s: &mut Session, name: &str| -> Value {
        let list = exec(s, "node.actions", json!({"path": format!("regions/Tunnel/zones/{name}")}))["actions"].clone();
        list.as_array().unwrap().iter().find(|a| a["label"] == "Show in scene").cloned().unwrap_or_else(|| panic!("{list}"))
    };
    let menu = show(&mut s, "Bush");
    let add = menu["items"].as_array().unwrap().iter().find(|i| i["label"] == "Garden").unwrap();
    let r = exec(&mut s, add["command"].as_str().unwrap(), add["params"].clone());
    assert_eq!((r["displayer"].as_str(), &r["surfaces"], r["color_by"]["type"].as_str()), (Some("Bush"), &json!(["Bush"]), Some("solid")), "{r}");
    // see-through, as it closes a volume
    let shown = |s: &Session| {
        let fluidcraft::case::SceneKind::Field(f) = &s.case.scenes.by_name("Garden").unwrap().kind else { panic!() };
        (f.displayers[1].opacity, f.displayers[1].surface_names().join(", "))
    };
    assert_eq!(shown(&s), (0.6, "Bush".into()));

    // the middle of the picture is the ball's nearest point to the eye, 0.3 m over its centre
    let middle = |s: &mut Session| {
        let at = |s: &mut Session, x: u32, y: u32| exec(s, "scene.pick", json!({"scene": "Garden", "x_px": x, "y_px": y, "width": 480, "height": 360}));
        let a: Vec<u32> = at(s, 0, 0)["scene_area_px"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as u32).collect();
        at(s, (a[0] + a[2]) / 2, (a[1] + a[3]) / 2)
    };
    let r = middle(&mut s);
    assert_eq!((r["displayer"].as_str(), r["part"].as_str()), (Some("Bush"), Some("Bush")), "{r}");
    let p: Vec<f64> = r["point"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!((p[0] - 1.2).abs() < 0.05 && (p[1] - 0.8).abs() < 0.05 && (p[2] - 0.3).abs() < 0.02, "{r}");
    // and it can be highlighted there
    let r = exec(&mut s, "scene.render", json!({"scene": "Garden", "highlight": ["Bush"], "width": 480, "height": 360}));
    assert!(r["highlight"].as_str().unwrap().starts_with("drawn") && r["notes"].as_array().unwrap().is_empty(), "{r}");

    exec(&mut s, "setup.rename", json!({"kind": "zone", "region": "Tunnel", "name": "Bush", "new_name": "Yew"}));
    assert_eq!(shown(&s).1, "Yew");
    assert_eq!(middle(&mut s)["part"], "Yew");
    // the part's name stands for the part, so a zone called that cannot be shown
    exec(&mut s, "setup.rename", json!({"kind": "zone", "region": "Tunnel", "name": "Yew", "new_name": "Part"}));
    assert!(show(&mut s, "Part")["why_not"].as_str().unwrap().contains("rename the zone"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Show in scene: `scene.add_displayer`, and the tree's menus through node.actions, add a
/// boundary, part or derived part to a field scene as a surfaces displayer coloured like the
/// scene's first displayer.
#[test]
fn show_in_scene_adds_a_displayer_of_what_it_names() {
    let (mut s, dir) = ball("show", true);
    assert_eq!(s.case.setup.parts.get(0).map(|p| p.name.as_str()), Some("Part"));
    let scene = json!({"name": "Show", "type": "field", "view": {"type": "top"}, "outline": false, "displayers": []});
    execute(&mut s, "scene.add", json!({ "scene": scene })).unwrap();
    let menu = |s: &mut Session, path: &str| -> Value {
        let list = execute(s, "node.actions", json!({ "path": path })).unwrap().json["actions"].clone();
        list.as_array().unwrap().iter().find(|a| a["label"] == "Show in scene").cloned().unwrap_or_else(|| panic!("{path}: {list}"))
    };
    let at = |s: &mut Session, x: u32, y: u32| execute(s, "scene.pick", json!({"scene": "Show", "x_px": x, "y_px": y, "width": 480, "height": 360})).unwrap().json;
    let middle = |s: &mut Session| {
        let a: Vec<u32> = at(s, 0, 0)["scene_area_px"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as u32).collect();
        ((a[0] + a[2]) / 2, (a[1] + a[3]) / 2)
    };

    // the boundary on the ball: New scene, and each field scene
    let wall = menu(&mut s, "regions/Tunnel/Part surface");
    let items: Vec<&str> = wall["items"].as_array().unwrap().iter().map(|i| i["label"].as_str().unwrap()).collect();
    assert_eq!(items, ["New scene", "Probe", "Show"], "{wall}");
    assert_eq!((wall["items"][0]["command"].as_str(), wall["items"][0]["params"]["scene"]["name"].as_str()), (Some("scene.add"), Some("Part surface")));
    let add = &wall["items"][2];
    let r = execute(&mut s, add["command"].as_str().unwrap(), add["params"].clone()).unwrap().json;
    // a lattice run draws the part whole; a scene without displayers colours it by pressure
    assert_eq!((r["displayer"].as_str(), &r["surfaces"]), (Some("Part surface"), &json!(["Part"])), "{r}");
    assert_eq!((r["color_by"]["field"]["name"].as_str(), r["color_by"]["scale"]["hide_bar"].as_bool()), (Some("Pressure"), None), "{r}");
    let (cx, cy) = middle(&mut s);
    let r = at(&mut s, cx, cy);
    assert_eq!((r["displayer"].as_str(), r["part"].as_str(), r["field"].as_str()), (Some("Part surface"), Some("Part"), Some("Pressure")), "{r}");
    // shown there now: greyed in the menu
    assert!(menu(&mut s, "regions/Tunnel/Part surface")["items"][2]["why_not"].as_str().unwrap().contains("Shown there already"));

    // the derived part below it, coloured like the scene's first displayer, under that one's bar
    let r = execute(&mut s, "scene.add_displayer", json!({"scene": "Show", "parts": ["derived_parts/Floor"]})).unwrap().json;
    assert_eq!((r["displayer"].as_str(), r["color_by"]["field"]["name"].as_str(), r["color_by"]["scale"]["hide_bar"].as_bool()), (Some("Floor"), Some("Pressure"), Some(true)), "{r}");
    let (cx, cy) = middle(&mut s);
    let r = at(&mut s, cx - 90, cy);
    assert_eq!((r["displayer"].as_str(), r["part"].as_str(), r["field"].as_str()), (Some("Floor"), Some("Floor"), Some("Pressure")), "{r}");
    // by name, in a colour and under a name given; several in one displayer
    let red = json!({"scene": "Show", "parts": ["Floor"], "color_by": {"type": "solid", "rgb": [1.0, 0.0, 0.0]}, "name": "Red floor"});
    let r = execute(&mut s, "scene.add_displayer", red).unwrap().json;
    assert_eq!((r["displayer"].as_str(), r["color_by"]["type"].as_str()), (Some("Red floor"), Some("solid")), "{r}");
    let r = execute(&mut s, "scene.add_displayer", json!({"scene": "Show", "parts": ["Part surface", "Floor"]})).unwrap().json;
    assert_eq!((r["displayer"].as_str(), &r["surfaces"]), (Some("Part surface, Floor"), &json!(["Part", "Floor"])), "{r}");
    // one Undo takes it back, saying what it was
    let u = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert!(u["undone"].as_str().unwrap().contains("show \"Part surface, Floor\" in scene \"Show\""), "{u}");

    // what cannot be shown says why
    let no = |s: &mut Session, p: Value| execute(s, "scene.add_displayer", p).unwrap_err().message;
    assert!(no(&mut s, json!({"scene": "Show", "parts": ["regions/Tunnel/Inlet"]})).contains("sides of the domain"));
    assert!(menu(&mut s, "regions/Tunnel/Inlet")["why_not"].as_str().unwrap().contains("sides of the domain"));
    assert!(no(&mut s, json!({"scene": "Show", "parts": ["Nope"]})).contains("nothing is named \"Nope\""));
    assert!(no(&mut s, json!({"scene": "Geometry", "parts": ["Floor"]})).contains("not a field scene"));
    assert!(no(&mut s, json!({"scene": "Nope", "parts": ["Floor"]})).contains("no scene"));

    // the finite-volume mesh has the sides of the domain, and the part's surfaces apart
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let surfaces = |s: &mut Session, part: &str| execute(s, "scene.add_displayer", json!({"scene": "Show", "parts": [part]})).unwrap().json["surfaces"].clone();
    assert_eq!(surfaces(&mut s, "regions/Tunnel/Inlet"), json!(["domain/x-"]));
    assert_eq!(surfaces(&mut s, "Tunnel sides"), json!(["domain/y-", "domain/y+", "domain/z-", "domain/z+"]));
    assert_eq!(surfaces(&mut s, "geometry/Part"), json!(["Part/surface"]));
    std::fs::remove_dir_all(&dir).ok();
}
