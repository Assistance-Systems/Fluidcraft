// SPDX-License-Identifier: AGPL-3.0-or-later
//! Lattice Boltzmann: a surfaces displayer picks the parts added with `parts.add` by name, as it
//! does with the finite-volume solver.

use fluidcraft_api::{execute, Session};
use serde_json::json;

#[test]
fn a_surfaces_displayer_picks_a_lattice_part_by_name() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lbm-part-names-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = Session::default();
    execute(&mut s, "parts.add", json!({"name": "Front", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Back", "source": {"type": "sphere", "radius": 0.5}, "placement": {"translate": [1.5, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 10, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    // a plane under both balls, so that every scene is framed alike
    let floor = json!({"name": "Floor", "shape": {"type": "grid", "origin": [-1.0, -1.0, -0.8], "u": [3.5, 0.0, 0.0], "v": [0.0, 2.0, 0.0], "resolution": [8, 8]}});
    execute(&mut s, "derived_part.add", json!({"part": floor})).unwrap();

    // how many pixels of the picture are the red of the displayer "Body"
    let mut drawn = |name: &str, names: serde_json::Value| {
        let scene = json!({"name": name, "type": "field", "view": {"type": "top"}, "outline": false, "displayers": [
            {"name": "Under", "shape": {"type": "surfaces", "names": ["Floor"]}, "color": {"type": "solid", "rgb": [0.0, 0.0, 0.8]}},
            {"name": "Body", "shape": {"type": "surfaces", "names": names}, "color": {"type": "solid", "rgb": [0.8, 0.0, 0.0]}}
        ]});
        execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
        let r = execute(&mut s, "scene.render", json!({"scene": name, "width": 400, "height": 240})).unwrap();
        assert!(r.json["notes"].as_array().unwrap().is_empty(), "{name}: {}", r.json);
        let img = fluidcraft_post::Image::from_png(&r.images[0].bytes).unwrap();
        (0..img.height)
            .flat_map(|y| (0..img.width).map(move |x| (x, y)))
            .filter(|&(x, y)| {
                let p = img.pixel(x, y);
                p[0] > 80 && p[1] < 60 && p[2] < 60
            })
            .count()
    };
    let front = drawn("Front", json!(["Front"]));
    let both = drawn("Both", json!(["Front", "Back"]));
    assert!(front > 0 && both > front, "front {front} pixels, both {both}");
    assert_eq!(drawn("Patterns", json!(["Front/*", "Back/Surface"])), both);
    // the name the whole body had before still picks all of it
    assert_eq!(drawn("All", json!(["Part"])), both);

    // a table takes the same names
    let mut rows = |name: &str| {
        let extract = json!({"parts": [name], "fields": [{"name": "Pressure"}], "at": "face_centres"});
        execute(&mut s, "table.add", json!({"table": {"name": format!("{name} values"), "extract": extract}})).unwrap();
        execute(&mut s, "table.extract", json!({"name": format!("{name} values")})).unwrap().json["row_count"].as_u64().unwrap()
    };
    let (front, back, all) = (rows("Front"), rows("Back"), rows("Part"));
    assert!(front > 0 && back > 0 && all == front + back, "front {front}, back {back}, all {all}");
    // a pattern over the surfaces' whole names reaches the parts that have them
    assert_eq!(fluidcraft_api::scenes::shown_surfaces(&s.case, &["*Surface".to_string()]).unwrap().0, ["Front", "Back"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// "Part" picks all the parts, but not when one of them is called so.
#[test]
fn a_lattice_part_called_part_is_picked_alone() {
    let mut s = Session::default();
    for (name, x) in [("Part", 0.0), ("Sting", 1.5)] {
        let source = json!({"type": "sphere", "radius": 0.5});
        execute(&mut s, "parts.add", json!({"name": name, "source": source, "placement": {"translate": [x, 0.0, 0.0]}})).unwrap();
    }
    let made = fluidcraft_api::scenes::part_geometry(&s.case);
    assert_eq!(made.len(), 2);
    let picked: Vec<&str> = made.iter().filter(|g| g.name == "Part" || g.also.iter().any(|a| a == "Part")).map(|g| g.name.as_str()).collect();
    assert_eq!(picked, ["Part"]);
}
