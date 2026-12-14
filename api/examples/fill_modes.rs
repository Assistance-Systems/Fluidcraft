// SPDX-License-Identifier: AGPL-3.0-or-later
//! The same scene in the two fill modes, "Smooth" and "Cell values", from a coarse sphere run,
//! to look at side by side. `cargo run --release -p fluidcraft-api --example fill_modes -- <dir> [lbm|fv]`

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn main() {
    let dir = std::path::PathBuf::from(std::env::args().nth(1).unwrap_or_else(|| "fill-modes".into()));
    let solver = std::env::args().nth(2).unwrap_or_else(|| "lbm".into());
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 4)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    if solver == "fv" {
        execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out-fv")})).unwrap();
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    } else {
        execute(&mut s, "case.set", json!({"speed": 1.0, "cells": 16, "flow_throughs": 1.5, "device": "cpu", "out": dir.join("out-lbm")})).unwrap();
    }
    for (name, fill) in [("Smooth", "smooth"), ("Cell values", "cell_values")] {
        let colour = |field: &str| json!({"type": "field", "field": {"name": field}, "scale": {"map": "blue_red", "range": {"type": "auto"}, "fill": fill}});
        let scene = json!({"name": name, "type": "field", "view": {"type": "iso"}, "outline": false, "displayers": [
            {"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": colour("Pressure")},
            {"name": "Z section", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}, "color": colour("Velocity")},
        ]});
        execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    }
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 1800, "until_end": true})).unwrap().json;
    println!("{st}");
    for (name, file) in [("Smooth", "smooth"), ("Cell values", "cell_values")] {
        let r = execute(&mut s, "scene.render", json!({"scene": name, "width": 1400, "height": 800})).unwrap();
        println!("{name}: {}", r.json["notes"]);
        std::fs::write(dir.join(format!("{solver}_{file}.png")), &r.images[0].bytes).unwrap();
    }
}
