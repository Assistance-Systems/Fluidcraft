// SPDX-License-Identifier: AGPL-3.0-or-later
//! Meshing in the background: `mesh.make` with `wait_s` says where the mesher is, `mesh.cancel`
//! stops it, `mesh.status` shows it, and the plan shows the mesher's cell limit.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A finite-volume case around a 1 m ball with an automated mesh "Auto".
fn ball(dir: &Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5, "prism_layers": 2});
    execute(&mut s, "mesh.add", json!({"mesh": auto})).unwrap();
    s
}

fn status(s: &mut Session) -> Value {
    execute(s, "mesh.status", json!({"mesh": "Auto"})).unwrap().json
}

#[test]
fn the_plan_shows_the_cell_limit() {
    let dir = temp("mesh-limit");
    let mut s = ball(&dir);
    let plan = execute(&mut s, "mesh.plan", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!(plan["cell_limit"], 20_000_000, "{plan}");
    assert!(plan["planned_cells"].as_u64().unwrap() > 100, "{plan}");
    assert_eq!(plan["cell_limit_text"], "the mesher stops above 20 M cells", "{plan}");
    let st = status(&mut s);
    assert_eq!((&st["cell_limit"], &st["cell_limit_text"]), (&json!(20_000_000), &plan["cell_limit_text"]), "{st}");
    // a block is not made by the octree mesher: no limit
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    let st = execute(&mut s, "mesh.status", json!({"mesh": "Block"})).unwrap().json;
    assert_eq!(st["cell_limit"], Value::Null, "{st}");
    // what the limit means as the plan comes near it
    let text = |n| fluidcraft_api::mesh::cell_limit_text(Some(n), 20_000_000);
    assert!(text(17_000_000).contains("near the mesher's limit of 20 M cells"), "{}", text(17_000_000));
    assert!(text(25_400_000).starts_with("about 25 M cells planned, above the mesher's limit of 20 M cells: meshing would stop"), "{}", text(25_400_000));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_mesh_made_in_the_background_says_where_it_is_and_can_be_cancelled() {
    let dir = temp("mesh-progress");
    let mut s = ball(&dir);

    // started without waiting: the answer says where the mesher is, and the case does not change
    let r = execute(&mut s, "mesh.make", json!({"mesh": "Auto", "wait_s": 0})).unwrap().json;
    let mut made_already = r["state"] != "meshing";
    if r["state"] == "meshing" {
        assert!(["plan", "refine", "snap", "layers", "check"].contains(&r["stage"].as_str().unwrap()), "{r}");
        assert!(r["text"].as_str().unwrap().starts_with("Meshing Auto: "), "{r}");
        assert!(r["next"].as_str().unwrap().contains("mesh.cancel"), "{r}");
        assert!((0.0..=100.0).contains(&r["percent"].as_f64().unwrap()), "{r}");
        let st = status(&mut s);
        assert_eq!(st["generated"], false, "{st}");
        if let Some(m) = st.get("meshing") {
            assert!(m["text"].as_str().unwrap().starts_with("Meshing Auto"), "{st}");
        }
        // Cancel stops it: nothing is kept
        let c = execute(&mut s, "mesh.cancel", json!({})).unwrap().json;
        println!("{r}\n{c}");
        let ended = c["cancelled"][0]["ended"].as_str().unwrap_or("").to_string();
        assert_eq!(c["cancelled"][0]["mesh"], "Auto", "{c}");
        match ended.as_str() {
            "cancelled" => {
                let st = status(&mut s);
                assert_eq!((&st["generated"], st.get("meshing")), (&json!(false), None), "{st}");
            }
            // still stopping on a slow machine: let it
            "stopping" => {
                let t = std::time::Instant::now();
                while status(&mut s).get("meshing").is_some() && t.elapsed().as_secs() < 120 {
                    std::thread::sleep(std::time::Duration::from_millis(50));
                }
            }
            // made before it saw the flag (a quick machine)
            e => {
                assert!(e.starts_with("made before"), "{c}");
                made_already = true;
            }
        }
    }
    // nothing being made: nothing to stop
    let c = execute(&mut s, "mesh.cancel", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!((&c["cancelled"], &c["note"]), (&json!([]), &json!("\"Auto\" is not being made")), "{c}");
    assert_eq!(execute(&mut s, "mesh.cancel", json!({"mesh": "Nothing"})).unwrap_err().code, "bad_params");
    assert_eq!(execute(&mut s, "mesh.make", json!({"mesh": "Auto", "wait_s": -1})).unwrap_err().code, "bad_params");

    // waiting long enough makes it and keeps it with the case, as one change to undo
    let g = execute(&mut s, "mesh.make", json!({"mesh": "Auto", "wait_s": 600})).unwrap().json;
    assert_eq!((&g["up_to_date"], &g["source"]), (&json!(true), &json!(if made_already { "memory" } else { "made" })), "{g}");
    assert!(g["cells"].as_u64().unwrap() > 100, "{g}");
    assert_eq!(status(&mut s)["up_to_date"], true);
    // asked again, it is there at once
    let again = execute(&mut s, "mesh.make", json!({"mesh": "Auto", "wait_s": 0})).unwrap().json;
    assert_eq!((&again["cells"], &again["source"]), (&g["cells"], &json!("memory")), "{again}");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(status(&mut s)["generated"], false);
    std::fs::remove_dir_all(&dir).ok();
}
