// SPDX-License-Identifier: AGPL-3.0-or-later
//! Generated meshes kept with the case: Generate mesh (`mesh.make`) and Clear generated mesh
//! (`mesh.clear`) as undoable operations, `mesh.status` saying whether the mesh is up to date
//! and why not, the mesh stored next to the case file, and runs using it instead of meshing.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A laminar steady finite-volume case around a 1 m ball on an 8 × 4 × 4 block mesh.
fn ball(dir: &Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": block([8, 4, 4])})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Two", "type": "steps", "steps": 2}})).unwrap();
    s
}

fn block(cells: [usize; 3]) -> Value {
    json!({"name": "Block", "type": "polyhedral", "source": "block", "cells": cells})
}

fn status(s: &mut Session) -> Value {
    execute(s, "mesh.status", json!({})).unwrap().json
}

fn files(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir).map(|l| l.flatten().map(|e| e.file_name().to_string_lossy().into_owned()).collect()).unwrap_or_default();
    v.sort();
    v
}

#[test]
fn a_generated_mesh_is_kept_undone_and_saved_with_the_case() {
    let dir = temp("mesh-store");
    let mut s = ball(&dir);

    // nothing generated yet; a block's cells are known before meshing
    let st = status(&mut s);
    assert_eq!((&st["mesh"], &st["generated"], &st["up_to_date"]), (&json!("Block"), &json!(false), &json!(false)), "{st}");
    assert!(st["why"][0].as_str().unwrap().contains("not generated yet"), "{st}");
    assert_eq!((&st["planned_cells"], &st["planned_exact"]), (&json!(128), &json!(true)), "{st}");

    // Generate mesh keeps it, with the surfaces the solver binds
    let g = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    assert_eq!((&g["cells"], &g["up_to_date"]), (&json!(128), &json!(true)), "{g}");
    // (made now, or taken from memory when another test of this process made the same mesh)
    assert!(g["source"] == "made" || g["source"] == "memory", "{g}");
    let surfaces: Vec<&str> = g["surfaces"].as_array().unwrap().iter().map(|p| p["name"].as_str().unwrap()).collect();
    assert!(surfaces.contains(&"domain/x-") && surfaces.contains(&"domain/x+"), "{g}");
    assert!(g["stored"].as_str().unwrap().starts_with("memory"), "the case has no file yet: {g}");
    let st = status(&mut s);
    assert_eq!((&st["generated"], &st["up_to_date"], &st["cells"]), (&json!(true), &json!(true), &json!(128)), "{st}");
    assert!(st["faces"].as_u64().unwrap() > 128 && st["points"].as_u64().unwrap() == 9 * 5 * 5, "{st}");
    assert_eq!(st["quality_ok"], true, "{st}");
    assert!(st["quality"].as_array().unwrap().iter().any(|q| q["field"] == "max_non_orthogonality" && !q["hint"].as_str().unwrap().is_empty()), "{st}");
    // it is an operation of the journal, and making it again changes nothing
    let journal = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
    assert!(journal.contains("mesh.make"), "{journal}");
    let again = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    assert_eq!(again["source"], "memory", "{again}");

    // a setting it is made from changes: it is kept, out of date, and says why
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Block", "object": block([10, 4, 4])})).unwrap();
    let st = status(&mut s);
    assert_eq!((&st["generated"], &st["up_to_date"]), (&json!(true), &json!(false)), "{st}");
    assert_eq!(st["why"], json!(["cells changed: 8 × 4 × 4 → 10 × 4 × 4"]), "{st}");
    assert_eq!(st["planned_cells"], 160, "{st}");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(status(&mut s)["up_to_date"], true);

    // Clear generated mesh, and undo brings it back from memory
    let c = execute(&mut s, "mesh.clear", json!({})).unwrap().json;
    assert_eq!(c["cleared"], true, "{c}");
    assert_eq!(status(&mut s)["generated"], false);
    execute(&mut s, "case.undo", json!({})).unwrap();
    let st = status(&mut s);
    assert_eq!((&st["generated"], &st["up_to_date"]), (&json!(true), &json!(true)), "{st}");

    // saved: the mesh goes into "<case name>.meshes" next to the case file
    let file = dir.join("ball.fluidcraft.toml");
    let saved = execute(&mut s, "case.save", json!({"path": file})).unwrap().json;
    assert!(saved.get("notes").is_none(), "{saved}");
    let meshes = dir.join("ball.meshes");
    let stored = files(&meshes);
    assert_eq!(stored.len(), 1, "{stored:?}");
    assert!(stored[0].ends_with(".fcmesh"), "{stored:?}");
    assert!(status(&mut s)["stored"].as_str().unwrap().ends_with(".fcmesh"));

    // opened again elsewhere: up to date from its file, which the run reads instead of meshing
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    let st = status(&mut t);
    assert_eq!((&st["generated"], &st["up_to_date"], &st["cells"]), (&json!(true), &json!(true), &json!(128)), "{st}");

    // saved under another name: the mesh goes with it
    let other = dir.join("copy.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": other})).unwrap();
    assert_eq!(files(&dir.join("copy.meshes")), stored);

    // cleared and saved: the file goes, and its empty folder
    execute(&mut s, "mesh.clear", json!({})).unwrap();
    execute(&mut s, "case.save", json!({})).unwrap();
    assert!(!dir.join("copy.meshes").exists(), "{:?}", files(&dir.join("copy.meshes")));
    // the first case still has its own
    assert_eq!(files(&meshes), stored);
    std::fs::remove_dir_all(&dir).ok();
}

fn run_notes(s: &mut Session) -> Vec<String> {
    execute(s, "run.start", json!({})).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    s.run.as_ref().unwrap().progress(|p| p.notes.clone())
}

#[test]
fn a_run_uses_an_up_to_date_mesh_and_says_why_it_meshes_otherwise() {
    let dir = temp("mesh-reuse");
    let mut s = ball(&dir);
    // cells of its own: the mesh of the other tests of this process would be taken from memory
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Block", "object": block([8, 4, 5])})).unwrap();
    let notes = run_notes(&mut s);
    assert!(notes.iter().any(|n| n.starts_with("meshing first: \"Block\" has no generated mesh")), "{notes:?}");

    execute(&mut s, "mesh.make", json!({})).unwrap();
    let notes = run_notes(&mut s);
    assert!(notes.iter().any(|n| n == "uses the generated mesh \"Block\" (160 cells) without meshing again"), "{notes:?}");

    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Block", "object": block([8, 4, 6])})).unwrap();
    let notes = run_notes(&mut s);
    assert!(notes.iter().any(|n| n == "meshing first: the generated mesh \"Block\" is out of date (cells changed: 8 × 4 × 5 → 8 × 4 × 6)"), "{notes:?}");
    // a run does not keep what it made: the generated mesh is still the old one
    assert_eq!(status(&mut s)["cells"], 160);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_automated_mesh_names_the_size_that_changed() {
    let dir = temp("mesh-auto-store");
    let mut s = ball(&dir);
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5, "prism_layers": 2});
    execute(&mut s, "mesh.add", json!({"mesh": auto})).unwrap();
    // its cells are about known before meshing
    let before = execute(&mut s, "mesh.status", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!(before["planned_exact"], false, "{before}");
    let planned = before["planned_cells"].as_f64().unwrap();
    let g = execute(&mut s, "mesh.make", json!({"mesh": "Auto"})).unwrap().json;
    let cells = g["cells"].as_f64().unwrap();
    // (about 0.75 to 1.1 times the cells on this ball at base sizes from 0.25 m to 0.5 m)
    assert!(planned > cells / 2.0 && planned < cells * 2.0, "planned {planned}, made {cells}");
    assert!(g["sizes"].as_array().unwrap().iter().any(|r| r["field"] == "base_size"), "{g}");
    assert!(g["quality"].as_array().unwrap().iter().any(|r| r["field"] == "prism_cells"), "{g}");

    let mut mine = auto.clone();
    mine["base_size"] = json!(0.4);
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Auto", "object": mine})).unwrap();
    let st = execute(&mut s, "mesh.status", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!(st["up_to_date"], false, "{st}");
    assert_eq!(st["why"][0], "base size changed: 0.500 m → 0.400 m", "{st}");

    // the lattice has nothing to generate: its solver lays it out at each run
    let st = execute(&mut s, "mesh.status", json!({"mesh": "Lattice"})).unwrap().json;
    assert_eq!(st["made_by_run"], true, "{st}");
    assert!(st["planned_cells"].as_u64().unwrap() > 0, "{st}");
    let e = execute(&mut s, "mesh.make", json!({"mesh": "Lattice"})).unwrap_err();
    assert!(e.message.contains("lattice"), "{e}");
    let e = execute(&mut s, "mesh.make", json!({"mesh": "Nothing"})).unwrap_err();
    assert_eq!(e.code, "bad_params", "{e}");
    std::fs::remove_dir_all(&dir).ok();
}


/// A part faces the wrong way, is turned half round in CAD and exported to the same file. The mesh round it as it was had
/// been taken for its own, and so the next run gave the answer of the one before.
#[test]
fn a_part_that_was_turned_half_round_in_its_file_gets_a_mesh_of_its_own() {
    let dir = temp("mesh-half-turn");
    let mut s = ball(&dir);
    // a ramp that rises along x, and falls along it once turned
    let stl = dir.join("ramp.stl");
    let ramp = |s: f64| {
        let p = |x: f64, y: f64, z: f64| [s * x, s * y, z];
        let [a, b, c, d] = [p(-0.6, -0.3, 0.0), p(0.6, -0.3, 0.0), p(0.6, 0.3, 0.0), p(-0.6, 0.3, 0.0)];
        let (e, f) = (p(0.6, -0.3, 0.4), p(0.6, 0.3, 0.4));
        fluidcraft::stl::write_stl(&stl, &[[a, c, b], [a, d, c], [b, c, f], [b, f, e], [a, e, f], [a, f, d], [a, b, e], [d, f, c]]).unwrap();
    };
    ramp(1.0);
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5, "prism_layers": 0}})).unwrap();
    execute(&mut s, "mesh.make", json!({"mesh": "Auto"})).unwrap();
    let of = |s: &mut Session| execute(s, "mesh.status", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!(of(&mut s)["up_to_date"], true);

    ramp(-1.0);
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let st = of(&mut s);
    assert_eq!((&st["up_to_date"], &st["why"]), (&json!(false), &json!(["part geometry changed"])), "{st}");
    let again = execute(&mut s, "mesh.make", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!(again["source"], "made", "{again}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_job_finds_a_generated_mesh_the_case_file_does_not_hold_yet() {
    let dir = temp("mesh-job");
    let queue = dir.join("queue");
    std::env::set_var("FLUIDCRAFT_JOBS_DIR", &queue);
    let mut s = ball(&dir);
    execute(&mut s, "mesh.make", json!({})).unwrap();
    // never saved: the job, which runs in another process, gets the mesh in a file of its own
    let j = execute(&mut s, "job.submit", json!({"start": false})).unwrap().json;
    let id = j["job"]["id"].as_str().unwrap();
    let case = fluidcraft::case::Case::load(&queue.join(format!("{id}.fluidcraft.toml"))).unwrap();
    let st = case.meshes.by_name("Block").unwrap().generated.clone().unwrap();
    let file = st.file.clone().unwrap();
    assert!(file.is_absolute() && file.starts_with(queue.join("meshes")), "{file:?}");
    assert_eq!(fluidcraft_api::meshfile::read_hash(&file).unwrap(), st.inputs_hash);
    assert_eq!(fluidcraft_api::jobs::work(&queue), 1);
    let l = execute(&mut s, "job.list", json!({})).unwrap().json;
    assert_eq!(l["jobs"][0]["job"]["state"], "finished", "{l}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_imported_mesh_runs_without_a_part() {
    use fluidcraft_mesh::PatchKind;
    let dir = temp("mesh-imported");
    // a mesh made elsewhere: a block with the tunnel's surface names, as an OpenFOAM polyMesh
    let mut b = fluidcraft_mesh::block::BlockMesh::new([6, 3, 3], [-2.0, -1.5, -1.5], [5.0, 1.5, 1.5]);
    for (i, n) in fluidcraft_case::setup::DOMAIN_SURFACES.iter().enumerate() {
        b = b.side(i, n, PatchKind::Patch);
    }
    let foam = dir.join("polyMesh");
    fluidcraft_mesh::foam::write(&foam, &b.build().unwrap()).unwrap();

    let mut s = Session::default();
    // the lattice is laid out around the part: no run without one, and the check says why
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(c["can_run"], false, "{c}");
    assert!(c["next_step"].as_str().unwrap().contains("geometry.import") && c["next_step"].as_str().unwrap().contains("lattice"), "{c}");
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Imported", "type": "polyhedral", "source": "file", "path": foam}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Imported"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Two", "type": "steps", "steps": 2}})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    let c = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert!(c.get("missing").is_none(), "the mesh file holds the geometry: {c}");
    // the imported mesh is generated (read) and kept like any other
    let g = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    assert_eq!(g["cells"], 54, "{g}");
    let notes = run_notes(&mut s);
    assert!(notes.iter().any(|n| n.starts_with("uses the generated mesh \"Imported\"")), "{notes:?}");

    // the automated mesh is made around the part, and the check says how to do without one
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    let c = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert_eq!(c["can_run"], false, "{c}");
    assert!(c["missing"].as_str().unwrap().contains("import it as a mesh"), "{c}");
    let e = execute(&mut s, "job.submit", json!({"start": false})).unwrap_err();
    assert!(e.message.contains("no part"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}
