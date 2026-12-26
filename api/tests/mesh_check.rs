// SPDX-License-Identifier: AGPL-3.0-or-later
//! Check mesh (`mesh.check`): any mesh gives every quality number with its verdict and the limit
//! it is judged by, its extents and its surfaces, without being kept; a lattice gives its grids,
//! cell size and memory; a generated mesh that fails a check shows in the run's preflight, an automated
//! one only where the check can stop or spoil a run.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A 1 m ball in the wind tunnel, with a block mesh of these cells for the finite-volume solver.
fn ball(dir: &Path, cells: [usize; 3]) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": cells}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    s
}

fn check<'a>(r: &'a Value, field: &str) -> &'a Value {
    r["checks"].as_array().unwrap().iter().find(|c| c["field"] == field).unwrap_or_else(|| panic!("no check {field}: {r}"))
}

#[test]
fn a_block_mesh_is_checked_with_every_number_and_its_limit() {
    let dir = temp("mesh-check-block");
    let mut s = ball(&dir, [8, 4, 4]);
    let r = execute(&mut s, "mesh.check", json!({})).unwrap().json;
    assert_eq!((&r["mesh"], &r["cells"], &r["points"], &r["ok"], &r["generated"]), (&json!("Block"), &json!(128), &json!(9 * 5 * 5), &json!(true), &json!(false)), "{r}");
    // made now (or from memory when another test of this process made it), and not kept
    assert!(r["checked"].as_str().unwrap().contains("not kept"), "{r}");
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["generated"], false);

    // every number of the check, each with its verdict; the judged ones with their limit
    for f in [
        "cells",
        "faces",
        "points",
        "extent_x",
        "extent_y",
        "extent_z",
        "min_volume",
        "max_volume",
        "negative_volumes",
        "max_non_orthogonality",
        "mean_non_orthogonality",
        "non_orthogonal_faces",
        "bad_cells",
        "max_skewness",
        "min_volume_change",
        "max_aspect_ratio",
    ] {
        let c = check(&r, f);
        assert_eq!(c["ok"], true, "{c}");
        assert!(!c["label"].as_str().unwrap().is_empty() && !c["text"].as_str().unwrap().is_empty() && !c["hint"].as_str().unwrap().is_empty(), "{c}");
    }
    assert_eq!(check(&r, "max_non_orthogonality")["limit"], "below 70°");
    assert_eq!(check(&r, "max_skewness")["limit"], "at most 0.5");
    assert_eq!(check(&r, "min_volume_change")["limit"], "above 0.01");
    assert_eq!(check(&r, "max_aspect_ratio")["limit"], "at most 10000");
    assert_eq!(check(&r, "max_volume")["limit"], "", "information only");
    // a uniform block: equal cells, square corners
    assert_eq!(check(&r, "max_non_orthogonality")["value"], 0.0);
    assert_eq!(check(&r, "min_volume_change")["value"], 1.0);
    assert_eq!(check(&r, "min_volume")["value"], check(&r, "max_volume")["value"]);

    // the extents along X, Y and Z, and the surfaces with their faces
    let size: Vec<f64> = r["extents"]["size"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(size.iter().all(|&l| l > 1.0), "{r}");
    assert_eq!(check(&r, "extent_x")["value"], json!(size[0]));
    assert!(r["extents"]["text"].as_str().unwrap().starts_with("X "), "{r}");
    let patches = r["patches"].as_array().unwrap();
    let x_minus = patches.iter().find(|p| p["name"] == "domain/x-").unwrap_or_else(|| panic!("{r}"));
    assert_eq!(x_minus["faces"], 16, "4 × 4 faces: {r}");
    let faces: u64 = patches.iter().map(|p| p["faces"].as_u64().unwrap()).sum();
    assert_eq!(faces, 2 * (32 + 32 + 16), "every boundary face: {r}");
    assert!(r["to_look_at"].as_array().unwrap().is_empty(), "{r}");
    let summary = r["summary"].as_str().unwrap();
    assert!(summary.starts_with("mesh \"Block\": 128 cells, extents X ") && summary.ends_with("every check is within what the solver handles well"), "{summary}");

    // a check reads: it is no operation of the journal
    let journal = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
    assert!(!journal.contains("mesh.check"), "{journal}");

    // once generated, the check is of the mesh kept with the case
    execute(&mut s, "mesh.make", json!({})).unwrap();
    let r = execute(&mut s, "mesh.check", json!({"mesh": "Block"})).unwrap().json;
    assert_eq!((&r["generated"], &r["checked"]), (&json!(true), &json!("the generated mesh kept with the case")), "{r}");
    // and the kept mesh has the same checks, with their limits
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    let kept = st["quality"].as_array().unwrap();
    assert!(kept.iter().any(|q| q["field"] == "max_aspect_ratio" && q["limit"] == "at most 10000"), "{st}");

    assert!(execute(&mut s, "mesh.check", json!({"mesh": "Nope"})).unwrap_err().to_string().contains("no mesh \"Nope\""));
}

#[test]
fn the_worst_cells_come_with_their_x_y_z() {
    let dir = temp("mesh-check-worst");
    let mut s = ball(&dir, [8, 4, 4]);
    let r = execute(&mut s, "mesh.check", json!({})).unwrap().json;
    let worst = r["worst_cells"].as_array().unwrap();
    let names: Vec<&str> = worst.iter().map(|w| w["quality"].as_str().unwrap()).collect();
    assert_eq!(names, ["Non-orthogonality", "Skewness", "Volume change", "Aspect ratio", "Cell volume"], "{r}");
    let (lo, hi) = (&r["extents"]["min"], &r["extents"]["max"]);
    for w in worst {
        // five of each when not asked, none failing on a uniform block
        let cells = w["cells"].as_array().unwrap();
        assert_eq!((cells.len(), &w["failing"]), (5, &json!(0)), "{w}");
        for c in cells {
            assert_eq!(c["fails"], false, "{c}");
            for (a, k) in ["x", "y", "z"].iter().enumerate() {
                let x = c[k].as_f64().unwrap();
                assert!(x > lo[a].as_f64().unwrap() && x < hi[a].as_f64().unwrap(), "the centre lies in the mesh: {c}");
            }
        }
    }
    assert_eq!(worst[0]["unit"], "°");
    assert_eq!(worst[2]["bad_when"], "at most 0.01");
    assert!(r["worst_lines"].as_array().unwrap().is_empty(), "nothing fails: {r}");
    // as many as asked, or none
    let r = execute(&mut s, "mesh.check", json!({"worst": 2})).unwrap().json;
    assert!(r["worst_cells"].as_array().unwrap().iter().all(|w| w["cells"].as_array().unwrap().len() == 2), "{r}");
    let r = execute(&mut s, "mesh.check", json!({"worst": 0})).unwrap().json;
    assert!(r["worst_cells"].as_array().unwrap().is_empty(), "{r}");

    // cells thousands of times longer along X and Y than along Z: where the worst one is
    let mut s = ball(&dir, [1, 1, 20_000]);
    let r = execute(&mut s, "mesh.check", json!({"worst": 1})).unwrap().json;
    let ar = r["worst_cells"].as_array().unwrap().iter().find(|w| w["key"] == "aspect_ratio").unwrap();
    assert_eq!(ar["failing"], 20_000, "{ar}");
    assert_eq!(ar["cells"][0]["fails"], true, "{ar}");
    assert!(ar["cells"][0]["value"].as_f64().unwrap() > 10_000.0, "{ar}");
    let lines = r["worst_lines"].as_array().unwrap();
    assert_eq!(lines.len(), 1, "{r}");
    let line = lines[0].as_str().unwrap();
    assert!(line.starts_with("Aspect ratio: 20.0 k cells above 10000, the worst ") && line.contains(" at X ") && line.contains(" m, Z "), "{line}");
}

#[test]
fn a_field_scene_before_a_run_shows_the_mesh_and_its_quality() {
    let dir = temp("mesh-check-scene");
    let mut s = ball(&dir, [8, 4, 4]);
    let scene = json!({"name": "Mesh quality", "type": "field", "view": {"type": "iso"}, "displayers": [
        {"name": "Mid plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}, "color": {"type": "field", "field": {"name": "Cell volume"}}},
        {"name": "Stretched cells", "shape": {"type": "threshold", "field": {"name": "Aspect ratio"}, "min": 1.0, "max": 1e9}, "color": {"type": "field", "field": {"name": "Non-orthogonality"}}}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    let r = execute(&mut s, "scene.render", json!({"scene": "Mesh quality", "width": 320, "height": 200})).unwrap();
    assert_eq!(r.images.len(), 1);
    assert!(r.json["before_run"].as_str().unwrap().contains("\"Block\""), "{}", r.json);
    let scales: Vec<&str> = r.json["colour_scales"].as_array().unwrap().iter().map(|c| c["field"].as_str().unwrap()).collect();
    assert_eq!(scales, ["Cell volume", "Non-orthogonality"], "{}", r.json);
    assert!(r.json["notes"].as_array().unwrap().is_empty(), "{}", r.json);
    // a threshold on cells that fail the check: none on this block, said in a note; a flow field
    // has no values before a run
    let mut o = execute(&mut s, "object.get", json!({"kind": "scene", "name": "Mesh quality"})).unwrap().json["object"].clone();
    o["displayers"][1]["shape"] = json!({"type": "threshold", "field": {"name": "Non-orthogonality"}, "min": 70.0, "max": 180.0});
    o["displayers"][0]["color"]["field"]["name"] = json!("Velocity");
    execute(&mut s, "object.set", json!({"kind": "scene", "name": "Mesh quality", "object": o})).unwrap();
    let r = execute(&mut s, "scene.render", json!({"scene": "Mesh quality", "width": 320, "height": 200})).unwrap();
    let notes = r.json["notes"].to_string();
    assert!(notes.contains("Stretched cells") && notes.contains("empty"), "{notes}");
    assert!(notes.contains("Velocity"), "{notes}");
}

#[test]
fn a_bad_mesh_says_what_to_look_at_and_shows_in_the_preflight() {
    let dir = temp("mesh-check-bad");
    // cells thousands of times longer along X and Y than along Z
    let mut s = ball(&dir, [1, 1, 20_000]);
    let r = execute(&mut s, "mesh.check", json!({})).unwrap().json;
    assert_eq!(r["ok"], false, "{r}");
    let ar = check(&r, "max_aspect_ratio");
    assert_eq!(ar["ok"], false, "{ar}");
    assert!(ar["value"].as_f64().unwrap() > 10_000.0, "{ar}");
    let look = r["to_look_at"].as_array().unwrap();
    assert_eq!(look.len(), 1, "{r}");
    assert!(look[0].as_str().unwrap().starts_with("max aspect ratio ") && look[0].as_str().unwrap().ends_with("(good: at most 10000)"), "{r}");
    assert!(r["summary"].as_str().unwrap().contains("1 check to look at: max aspect ratio"), "{r}");

    // not generated: the preflight has nothing to say about it yet
    let issues = |s: &mut Session| execute(s, "run.preflight", json!({})).unwrap().json["issues"].to_string();
    assert!(!issues(&mut s).contains("mesh.quality"), "{}", issues(&mut s));
    // generated: the run would use it, and the preflight says what to look at
    execute(&mut s, "mesh.make", json!({})).unwrap();
    let p = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    let i = p["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "mesh.quality").unwrap_or_else(|| panic!("{p}"));
    assert_eq!(i["severity"], "warning", "{i}");
    assert_eq!(i["node"], "meshes/Block", "{i}");
    let m = i["message"].as_str().unwrap();
    assert!(m.starts_with("the generated mesh \"Block\" has 1 quality check to look at: max aspect ratio") && m.contains("(good: at most 10000)"), "{m}");
    assert!(i["hint"].as_str().unwrap().contains("Check mesh"), "{i}");

    // a good mesh again: the warning goes
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Block", "object": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert!(!issues(&mut s).contains("mesh.quality"), "{}", issues(&mut s));
}

/// The automated mesh of nearly every part is past some limits at edges and in the thin layers at the walls, and the runs come
/// out well. It is told as fit to run on; only what can stop or spoil a run asks for a look before one.
#[test]
fn an_automated_mesh_asks_for_a_look_only_at_what_can_spoil_a_run() {
    let dir = temp("mesh-check-automated");
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "case.level", json!({"level": "draft"})).unwrap();

    let made = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    assert_eq!((&made["quality_ok"], &made["fit_to_run"]), (&json!(false), &json!(true)), "{made}");
    let past: Vec<&str> = made["quality"].as_array().unwrap().iter().filter(|c| c["ok"] == false).map(|c| c["field"].as_str().unwrap()).collect();
    assert!(past.contains(&"max_skewness") && past.contains(&"last_layer"), "{past:?}");
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!((&st["quality_ok"], &st["fit_to_run"]), (&json!(false), &json!(true)), "{st}");
    // who asks for the checks gets all of them, with what they mean
    let r = execute(&mut s, "mesh.check", json!({"worst": 0})).unwrap().json;
    assert_eq!((&r["ok"], &r["fit_to_run"], r["to_look_at"].as_array().unwrap().len()), (&json!(false), &json!(true), past.len()), "{r}");
    let words = format!("fit to run on. At edges and in the thin layers at the walls {} checks are past their limits, as on nearly every part: max skewness", past.len());
    assert!(r["summary"].as_str().unwrap().contains(&words), "{r}");

    // nothing at the mesh to do before a run
    let at_the_mesh = |s: &mut Session| -> Vec<Value> {
        let p = execute(s, "run.preflight", json!({})).unwrap().json;
        p["issues"].as_array().unwrap().iter().filter(|i| i["node"].as_str().unwrap().starts_with("meshes/")).cloned().collect()
    };
    let told = at_the_mesh(&mut s);
    assert!(told.iter().all(|i| i["severity"] == "info"), "{told:?}");
    let i = told.iter().find(|i| i["rule"] == "mesh.quality").unwrap_or_else(|| panic!("{told:?}"));
    assert!(i["message"].as_str().unwrap().starts_with(&format!("the generated mesh \"{}\" is {words}", s.case.solver.mesh)), "{i}");

    // faces between cells that lean too far: those alone are asked about
    let mesh = s.case.solver.mesh.clone();
    let checks = &mut s.case.meshes.0.iter_mut().find(|m| m.name == mesh).unwrap().generated.as_mut().unwrap().quality;
    let lean = checks.iter_mut().find(|c| c.field == "max_non_orthogonality").unwrap();
    (lean.value, lean.text, lean.ok) = (78.1, "78.1°".into(), false);
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["fit_to_run"], false);
    let told = at_the_mesh(&mut s);
    let i = told.iter().find(|i| i["rule"] == "mesh.quality").unwrap_or_else(|| panic!("{told:?}"));
    assert_eq!(i["severity"], "warning", "{i}");
    let words = format!("the generated mesh \"{mesh}\" has 1 quality check to look at: max non-orthogonality 78.1° (good: below 70°)");
    assert_eq!(i["message"], words.as_str(), "{i}");
}

#[test]
fn a_lattice_is_checked_by_its_grids() {
    let dir = temp("mesh-check-lattice");
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    // before a part: nothing to lay out yet
    let e = execute(&mut s, "mesh.check", json!({"mesh": "Lattice"})).unwrap_err().to_string();
    assert!(e.contains("import the part"), "{e}");
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let r = execute(&mut s, "mesh.check", json!({"mesh": "Lattice"})).unwrap().json;
    assert!(r["cells"].as_u64().unwrap() > 1000, "{r}");
    assert_eq!(r["ok"], true, "{r}");
    assert!(r["checked"].as_str().unwrap().contains("run"), "{r}");
    let levels = r["levels"].as_array().unwrap();
    assert!(!levels.is_empty(), "{r}");
    let cells: u64 = levels.iter().map(|l| l["cells"].as_u64().unwrap()).sum();
    assert!(cells >= r["cells"].as_u64().unwrap(), "{r}");
    assert!(r["memory_bytes"].as_u64().unwrap() > r["cells"].as_u64().unwrap() * 19 * 4, "two sets of populations at least: {r}");
    assert!(r["cell_size"].as_f64().unwrap() > 0.0 && r["cell_size"].as_f64().unwrap() < 0.5, "{r}");
    for f in ["cells", "grid", "levels", "cell_size", "memory"] {
        assert!(r["checks"].as_array().unwrap().iter().any(|c| c["field"] == f), "{f}: {r}");
    }
    // the tunnel holds the part
    let (lo, hi) = (&r["extents"]["min"], &r["extents"]["max"]);
    for a in 0..3 {
        assert!(lo[a].as_f64().unwrap() < -0.5 && hi[a].as_f64().unwrap() > 0.5, "{r}");
    }
    assert!(r["summary"].as_str().unwrap().starts_with("mesh \"Lattice\": "), "{r}");
}
