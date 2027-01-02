// SPDX-License-Identifier: AGPL-3.0-or-later
//! Field data out of runs, the same for every solver: live snapshots for the scenes, a snapshot
//! on request, the saved fields of the solution history, and VTK files of finite-volume fields.

use fluidcraft_api::fields::{FieldSet, ZoneMesh};
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::field::CellType;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

type Live = Arc<Mutex<Vec<Arc<FieldSet>>>>;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-run-fields-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A session with a ball of radius 0.5 m, listening to the run as Studio does: the live field
/// snapshots land in the returned list.
fn session(dir: &Path) -> (Session, Live) {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let live: Live = Arc::default();
    let l = live.clone();
    s.tap = Some(Arc::new(move |_: u64, e: RunEvent| {
        if let RunEvent::Fields(f) = e {
            l.lock().unwrap().push(f);
        }
    }));
    (s, live)
}

fn run_to_end(s: &mut Session, start: Value) -> Value {
    execute(s, "run.start", start).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    execute(s, "results.get", json!({})).unwrap().json["manifest"].clone()
}

fn steps_of(list: &Value) -> Vec<u64> {
    list.as_array().unwrap().iter().map(|h| h["step"].as_u64().unwrap()).collect()
}

/// `a` and `b` hold the same zones, cells and fields, the values to `f32` precision (what post
/// files keep). A value a field does not have (wall y+ away from walls) is NaN in both.
fn assert_same_fields(a: &FieldSet, b: &FieldSet) {
    assert_eq!(a.step, b.step);
    assert!((a.time - b.time).abs() <= 1e-12 * a.time.abs().max(1.0), "{} {}", a.time, b.time);
    assert_eq!(a.zones.len(), b.zones.len());
    for (x, y) in a.zones.iter().zip(&b.zones) {
        assert_eq!((&x.name, x.n_cells(), &x.mask), (&y.name, y.n_cells(), &y.mask));
        assert_eq!(x.fields.len(), y.fields.len(), "{}", x.name);
        for (f, g) in x.fields.iter().zip(&y.fields) {
            assert_eq!((&f.name, &f.unit, f.kind, f.values.len()), (&g.name, &g.unit, g.kind, g.values.len()));
            assert!(f.values.iter().zip(g.values.iter()).all(|(u, v)| (u.is_nan() && v.is_nan()) || *u as f32 == *v as f32), "{}", f.name);
        }
    }
}

fn names(fields: &Value) -> Vec<(&str, &str, &str)> {
    fields.as_array().unwrap().iter().map(|f| (f["name"].as_str().unwrap(), f["unit"].as_str().unwrap(), f["kind"].as_str().unwrap())).collect()
}

#[test]
fn a_lattice_run_sends_saves_and_answers_with_its_fields() {
    let dir = tmp("lbm");
    let (mut s, live) = session(&dir);
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    assert!(s.fields().unwrap_err().contains("start a run"));
    let m = run_to_end(&mut s, json!({"history_every_s": 0.05}));
    let steps = m["steps"].as_u64().unwrap();
    // the fields are saved along the way and at the end
    let saved = steps_of(&m["post"]);
    assert!(saved.len() >= 2, "{m}");
    assert_eq!(steps_of(&m["history"]), [steps], "the whole lattice state only at the end: restart files are what runs continue from");
    assert_eq!(*saved.last().unwrap(), steps);

    // the scenes got live snapshots, the last one when the run ended
    let live = live.lock().unwrap().clone();
    let end = live.last().expect("a snapshot when the run ends").clone();
    assert!(live.windows(2).all(|w| w[0].revision < w[1].revision && w[0].step <= w[1].step));
    assert_eq!(end.step, steps);
    let z = &end.zones[0];
    assert_eq!(z.name, "Tunnel");
    assert!(end.zones.iter().all(|z| matches!(z.mesh, ZoneMesh::Lattice { .. })));
    let ZoneMesh::Lattice { dims, .. } = z.mesh else { unreachable!() };
    assert_eq!(z.n_cells(), dims.iter().product::<usize>());
    assert!(z.mask.contains(&CellType::Solid) && z.mask.contains(&CellType::Active), "the ball's cells are marked solid");
    let u = z.field("Velocity").unwrap();
    let solved: Vec<usize> = (0..z.n_cells()).filter(|c| z.mask[*c] == CellType::Active).collect();
    assert!(solved.iter().all(|c| u.cell(*c).iter().all(|v| v.is_finite())));
    let mean_u = solved.iter().map(|c| u.cell(*c)[0]).sum::<f64>() / solved.len() as f64;
    assert!(mean_u > 0.2 * end.reference.speed, "the flow goes downstream: {mean_u}");
    assert_eq!(z.field("Pressure").unwrap().unit, "Pa");
    let r = end.reference;
    assert!(r.density > 0.0 && r.speed > 0.0 && r.viscosity > 0.0 && r.length > 0.0, "{r:?}");
    assert!(r.area > 0.5 && r.area < 0.8, "the ball's frontal area, about π/4 m²: {r:?}");

    // the solution history: every saved step, and the fields of each
    let f = execute(&mut s, "results.fields", json!({})).unwrap().json;
    assert_eq!(steps_of(&f["saved_fields"]), saved, "{f}");
    assert_eq!(f["zones"][0], json!({"name": "Tunnel", "cells": z.n_cells()}), "{f}");
    // (a lattice run keeps the mean of the flow by itself, so the means and the swings are saved beside the flow of the moment)
    assert_eq!(
        names(&f["fields"]),
        [
            ("Velocity", "m/s", "vector"),
            ("Pressure", "Pa", "scalar"),
            ("Mean velocity", "m/s", "vector"),
            ("Mean pressure", "Pa", "scalar"),
            ("Velocity RMS", "m/s", "vector"),
            ("Reynolds shear stresses (u'v', u'w', v'w')", "m²/s²", "vector"),
            ("Resolved turbulent kinetic energy", "m²/s²", "scalar"),
            ("Pressure RMS", "Pa", "scalar"),
        ]
    );
    assert_same_fields(&end, &s.load_fields(1, None).unwrap());
    let first = s.load_fields(1, Some(saved[0])).unwrap();
    assert_eq!((first.step, first.zones.len()), (saved[0], end.zones.len()));
    assert!(s.load_fields(1, Some(saved[0] + 1)).unwrap_err().contains("it saved steps"));
    assert!(s.load_fields(7, None).unwrap_err().contains("no run 7"));

    // asked for after the end: the flow as the run left it
    let now = s.fields().unwrap();
    assert!(now.revision > end.revision);
    assert_same_fields(&end, &now);
    assert_eq!(now.zones[0].fields[0].values, end.zones[0].fields[0].values);

    // a run without a history saves its fields once, at the end
    execute(&mut s, "case.set", json!({"flow_throughs": 0.1})).unwrap();
    let m = run_to_end(&mut s, json!({}));
    assert_eq!(steps_of(&m["post"]), [m["steps"].as_u64().unwrap()]);
    assert_eq!(execute(&mut s, "results.list", json!({})).unwrap().json["runs"][1]["saved_fields"], 1);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_finite_volume_run_gives_its_fields_and_vtk_files() {
    let dir = tmp("fv");
    let (mut s, live) = session(&dir);
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    let m = run_to_end(&mut s, json!({}));
    let steps = m["steps"].as_u64().unwrap();
    assert_eq!(steps_of(&m["post"]), [steps], "{m}");

    // the live snapshot at the end: one polyhedral zone with the solver's fields
    let end = live.lock().unwrap().last().expect("a snapshot when the run ends").clone();
    assert_eq!((end.step, end.zones.len()), (steps, 1));
    let z = &end.zones[0];
    let ZoneMesh::Poly(mesh) = &z.mesh else { panic!("a polyhedral zone") };
    assert_eq!(z.n_cells(), mesh.n_cells());
    assert!(z.n_cells() > 0 && z.mask.iter().all(|t| *t == CellType::Active));
    let u = z.field("Velocity").unwrap();
    assert!(u.values.iter().all(|v| v.is_finite()) && u.values.iter().any(|v| *v != 0.0));
    assert!(z.field("Pressure").is_some());
    assert!((end.reference.speed - 1.0).abs() < 1e-12 && end.reference.density > 0.0, "{:?}", end.reference);

    // asked for after the end: the same flow, on the very same mesh
    let now = s.fields().unwrap();
    assert!(now.revision > end.revision);
    assert_same_fields(&end, &now);
    let ZoneMesh::Poly(again) = &now.zones[0].mesh else { panic!() };
    assert!(Arc::ptr_eq(mesh, again), "a mesh that did not move is shared between snapshots");

    // the solution history keeps the mesh in its own file, next to the time steps
    let f = execute(&mut s, "results.fields", json!({})).unwrap().json;
    assert_eq!(f["zones"][0]["cells"], z.n_cells(), "{f}");
    assert_eq!(names(&f["fields"])[..2], [("Velocity", "m/s", "vector"), ("Pressure", "Pa", "scalar")]);
    let post = PathBuf::from(f["folder"].as_str().unwrap()).join("post");
    let files: Vec<PathBuf> = std::fs::read_dir(&post).unwrap().flatten().map(|e| e.path()).collect();
    assert_eq!(files.iter().filter(|p| p.extension().is_some_and(|x| x == "fcpm")).count(), 1, "{files:?}");
    let saved = s.load_fields(1, None).unwrap();
    assert_same_fields(&end, &saved);
    let ZoneMesh::Poly(read) = &saved.zones[0].mesh else { panic!() };
    assert_eq!((read.n_points(), read.points()), (mesh.n_points(), mesh.points()));

    // VTK for ParaView: a .vtu file with every cell and field
    let w = execute(&mut s, "export.vtk", json!({"path": dir.join("flow.vtk")})).unwrap().json;
    let vtu = PathBuf::from(w["wrote"].as_str().unwrap());
    assert_eq!(vtu, dir.join("flow.vtu"));
    let text = std::fs::read_to_string(&vtu).unwrap();
    assert!(text.starts_with("<?xml") && text.contains("type=\"UnstructuredGrid\""), "{}", &text[..200.min(text.len())]);
    assert!(text.contains(&format!("NumberOfCells=\"{}\"", z.n_cells())));
    assert!(text.contains("Name=\"Velocity\" NumberOfComponents=\"3\"") && text.contains("Name=\"Pressure\""));
    assert!(!text.contains("Cell type"), "only meshes with cells that are not all solved get one");

    // velocity-plane pictures are for lattice runs: refused at once, saying what to use
    let t = std::time::Instant::now();
    let e = execute(&mut s, "scene.render", json!({"plane": "xy"})).unwrap_err();
    assert!(e.message.contains("scene name"), "{e}");
    assert!(t.elapsed().as_secs() < 10);
    std::fs::remove_dir_all(&dir).ok();
}
