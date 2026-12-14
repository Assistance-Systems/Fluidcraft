// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow field for ParaView from any solution: the latest saved state when no run is in
//! memory, a run's saved step, every saved step as a time series with a .pvd collection, and the
//! saved state opened for looking at.

use fluidcraft_api::fields::{Field, FieldKind, FieldSet, Zone, ZoneMesh};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::field::CellType;
use fluidcraft_case::motion::Transform;
use fluidcraft_case::results::{RunManifest, RunWriter};
use fluidcraft_mesh::block::BlockMesh;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-export-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The fields of a 4 × 2 × 2 box at `step`: Pressure is the step number plus x, Velocity
/// (step, 0, 0) everywhere.
fn fields_at(step: u64) -> FieldSet {
    let m = Arc::new(BlockMesh::new([4, 2, 2], [0.0; 3], [4.0, 2.0, 2.0]).build().unwrap());
    let n = m.n_cells();
    let p: Vec<f64> = m.cell_centres().iter().map(|c| step as f64 + c[0]).collect();
    let u: Vec<f64> = (0..n).flat_map(|_| [step as f64, 0.0, 0.0]).collect();
    let zone = Zone {
        name: "Fluid".into(),
        mesh: ZoneMesh::Poly(m),
        transform: Transform::default(),
        mask: Arc::new(vec![CellType::Active; n]),
        fields: vec![Field::new("Velocity", "m/s", FieldKind::Vector, u), Field::new("Pressure", "Pa", FieldKind::Scalar, p)],
    };
    FieldSet { zones: vec![zone], time: step as f64 * 0.1, step, ..Default::default() }
}

/// A finished run 1 in `out` that saved its fields at steps 10, 20 and 30, as runs save them.
fn stored_run(out: &Path) -> PathBuf {
    let mut w = RunWriter::create(out, RunManifest::new(0, "fv_rans"), "").unwrap();
    for step in [10, 20, 30] {
        let f = fluidcraft_post::io::write(&w.dir.join("post"), &fields_at(step), fluidcraft_post::io::ValueType::F32).unwrap();
        w.add_post(step, step as f64 * 0.1, format!("post/{}", f.file_name().unwrap().to_string_lossy())).unwrap();
    }
    w.finish("finished", None).unwrap();
    w.dir.clone()
}

fn session(dir: &Path) -> Session {
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    stored_run(&dir.join("out"));
    s
}

fn wrote(r: &Value) -> PathBuf {
    PathBuf::from(r["wrote"].as_str().unwrap_or_else(|| panic!("{r}")))
}

/// The values of cell array `name` in a .vtu file.
fn cell_values(vtu: &Path, name: &str) -> Vec<f64> {
    let text = std::fs::read_to_string(vtu).unwrap();
    let at = text.find(&format!("Name=\"{name}\"")).unwrap_or_else(|| panic!("no {name} in {}", vtu.display()));
    let body = &text[at..];
    let body = &body[body.find('>').unwrap() + 1..body.find("</DataArray>").unwrap()];
    body.split_whitespace().map(|v| v.parse().unwrap()).collect()
}

#[test]
fn a_saved_state_is_written_without_a_run_in_memory() {
    let dir = tmp("saved");
    let mut s = session(&dir);
    assert!(s.run.is_none());

    // nothing named: the latest saved state of the latest run, as a reopened case shows it
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("latest.vtk")})).unwrap().json;
    assert_eq!(wrote(&r), dir.join("latest.vtu"), "{r}");
    assert_eq!((r["step"].as_u64(), r["source"].as_str().map(|t| t.starts_with("run 1, step 30"))), (Some(30), Some(true)), "{r}");
    let p = cell_values(&wrote(&r), "Pressure");
    assert_eq!(p.len(), 16);
    assert!(p.iter().all(|v| *v > 30.0 && *v < 34.0), "{p:?}");
    assert_eq!(r["fields"], json!(["Velocity", "Pressure"]));

    // a run and a step
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("ten.vtu"), "run": 1, "step": 10})).unwrap().json;
    assert!(cell_values(&wrote(&r), "Pressure").iter().all(|v| *v > 10.0 && *v < 14.0));
    assert_eq!(cell_values(&wrote(&r), "Velocity")[..3], [10.0, 0.0, 0.0]);
    // "latest", and a step alone takes the latest run
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("l.vtu"), "run": 1, "step": "latest"})).unwrap().json;
    assert_eq!(r["step"], 30);
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("twenty.vtu"), "step": 20})).unwrap().json;
    assert_eq!(r["step"], 20);

    // a step the run did not save, a run that is not there: said plainly
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("x.vtu"), "run": 1, "step": 15})).unwrap_err();
    assert!(e.message.contains("no saved state at step 15") && e.message.contains("10, 20, 30"), "{e}");
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("x.vtu"), "run": 4})).unwrap_err();
    assert!(e.message.contains("run 4"), "{e}");

    // a saved state's file, as results.states lists it
    let states = execute(&mut s, "results.states", json!({})).unwrap().json;
    let file = states["states"][0]["file"].as_str().unwrap().to_string();
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("file.vtu"), "file": file})).unwrap().json;
    assert_eq!(r["step"], 10);

    // the saved state opened for looking at is what is written when nothing else is named
    execute(&mut s, "results.open", json!({"run": 1, "step": 20})).unwrap();
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("opened.vtu")})).unwrap().json;
    assert_eq!(r["step"], 20, "{r}");
    assert!(r["source"].as_str().unwrap().contains("opened"), "{r}");
    execute(&mut s, "results.close", json!({})).unwrap();

    // the journal has the exports, the case is unchanged (nothing to undo)
    assert!(s.history.entries().iter().any(|e| e.command == "export.vtk" && e.ok && !e.undoable));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn every_saved_step_makes_a_paraview_time_series() {
    let dir = tmp("series");
    let mut s = session(&dir);
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("flow.vtk"), "run": 1, "step": "all"})).unwrap().json;
    let pvd = wrote(&r);
    assert_eq!(pvd, dir.join("flow.pvd"), "{r}");
    let steps: Vec<u64> = r["steps"].as_array().unwrap().iter().map(|x| x["step"].as_u64().unwrap()).collect();
    assert_eq!(steps, [10, 20, 30]);
    let text = std::fs::read_to_string(&pvd).unwrap();
    assert!(text.contains("<VTKFile type=\"Collection\""), "{text}");
    assert_eq!(text.matches("<DataSet ").count(), 3, "{text}");
    for (step, t) in [(10, 1.0), (20, 2.0), (30, 3.0)] {
        let file = format!("flow/flow_{step:06}.vtu");
        assert!(text.contains(&format!("file=\"{file}\"")), "{text}");
        assert!(text.contains(&format!("timestep=\"{t:e}\"")), "{text}");
        let p = cell_values(&dir.join(&file), "Pressure");
        assert!(p.iter().all(|v| *v > step as f64 && *v < step as f64 + 4.0), "{step}: {p:?}");
    }
    // "all" is for a run, not one file
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("y.pvd"), "step": "all", "file": "post/000010.fcpf"})).unwrap_err();
    assert!(e.message.contains("all"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn nothing_to_write_says_what_to_do() {
    let dir = tmp("none");
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("flow.vtk")})).unwrap_err();
    assert!(e.message.contains("run the case first"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

/// The stored run's case with a field function, derived parts of every kind and a field scene
/// with streamlines.
fn with_parts(s: &mut Session) {
    execute(s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)", "unit": "m/s"}})).unwrap();
    for part in [
        json!({"name": "Cut", "shape": {"type": "plane", "origin": [1.0, 1.0, 1.0], "normal": [1.0, 0.0, 0.0]}}),
        json!({"name": "Probe line", "shape": {"type": "line", "from": [0.2, 1.0, 1.0], "to": [3.8, 1.0, 1.0], "points": 5}}),
        json!({"name": "Probe point", "shape": {"type": "point", "at": [1.0, 1.0, 1.0]}}),
        json!({"name": "Iso", "shape": {"type": "isosurface", "field": {"name": "Pressure"}, "value": 32.0}}),
    ] {
        execute(s, "derived_part.add", json!({ "part": part })).unwrap();
    }
    let scene = json!({"name": "Flow", "type": "field", "displayers": [
        {"name": "Lines", "shape": {"type": "streamlines", "field": "Velocity", "seeds": {"type": "line", "from": [0.2, 0.5, 1.0], "to": [0.2, 1.5, 1.0], "count": 3}, "direction": "forward"},
         "color": {"type": "field", "field": {"name": "Pressure"}}}
    ]});
    execute(s, "scene.add", json!({ "scene": scene })).unwrap();
}

/// The point arrays of a .vtp file: name and number of components.
fn point_arrays(vtp: &Path) -> Vec<(String, usize)> {
    let text = std::fs::read_to_string(vtp).unwrap();
    let data = &text[text.find("<PointData>").unwrap()..text.find("</PointData>").unwrap()];
    data.split("<DataArray ")
        .skip(1)
        .map(|a| {
            let attr = |k: &str| a[a.find(&format!("{k}=\"")).unwrap() + k.len() + 2..].split('"').next().unwrap().to_string();
            (attr("Name"), attr("NumberOfComponents").parse().unwrap())
        })
        .collect()
}

fn count(vtp: &Path, what: &str) -> usize {
    let text = std::fs::read_to_string(vtp).unwrap();
    let key = format!("{what}=\"");
    text[text.find(&key).unwrap() + key.len()..].split('"').next().unwrap().parse().unwrap()
}

#[test]
fn derived_fields_field_functions_and_derived_parts_are_written() {
    let dir = tmp("derived");
    let mut s = session(&dir);
    with_parts(&mut s);

    // the fields asked for, computed before they are written: a field function and a derived field
    let fields = json!(["Pressure", "Speed", "Vorticity"]);
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("picked.vtu"), "run": 1, "fields": fields})).unwrap().json;
    assert_eq!(r["fields"], fields, "{r}");
    let text = std::fs::read_to_string(wrote(&r)).unwrap();
    assert!(text.contains("Name=\"Speed\"") && text.contains("Name=\"Vorticity\" NumberOfComponents=\"3\""), "derived fields are written");
    assert!(!text.contains("Name=\"Velocity\""), "only the fields asked for");
    assert!(cell_values(&wrote(&r), "Speed").iter().all(|v| (*v - 30.0).abs() < 1e-6), "|(30, 0, 0)| at step 30");
    // a field that is not there: said, with the nearest name
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("x.vtu"), "run": 1, "fields": ["Presure"]})).unwrap_err();
    assert!(e.message.contains("Presure") && e.message.contains("Pressure"), "{e}");
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("x.vtu"), "run": 1, "fields": []})).unwrap_err();
    assert!(e.message.contains("fields is empty"), "{e}");

    // derived parts and a scene's streamlines as .vtp files beside it, with the same fields at
    // their points; the isosurface also as STL
    let parts = json!(["Cut", "Probe line", "Probe point", "Iso", "Flow/Lines"]);
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("flow.vtu"), "run": 1, "fields": ["Pressure", "Velocity"], "parts": parts, "stl": true})).unwrap().json;
    let written: Vec<&Value> = r["parts"].as_array().unwrap_or_else(|| panic!("{r}")).iter().collect();
    assert_eq!(written.iter().map(|p| p["name"].as_str().unwrap()).collect::<Vec<_>>(), ["Cut", "Probe line", "Probe point", "Iso", "Flow/Lines"]);
    let file = |i: usize| PathBuf::from(written[i]["file"].as_str().unwrap());
    assert_eq!(file(0), dir.join("flow_Cut.vtp"));
    assert_eq!(file(4), dir.join("flow_Flow_Lines.vtp"));
    for i in 0..5 {
        assert_eq!(point_arrays(&file(i)), [("Pressure".to_string(), 1), ("Velocity".to_string(), 3)], "{}", file(i).display());
    }
    // the section across X at x = 1: triangles where Pressure is about 31 (30 + x)
    assert!(count(&file(0), "NumberOfPolys") > 0 && count(&file(0), "NumberOfLines") == 0);
    // the line probe as one line of its points; the point probe as one point
    assert_eq!((count(&file(1), "NumberOfLines"), count(&file(1), "NumberOfPoints")), (1, 5));
    assert_eq!((count(&file(2), "NumberOfVerts"), count(&file(2), "NumberOfPoints")), (1, 1));
    // the isosurface where Pressure is 32, at x = 2, and its STL file for CAD
    assert!(count(&file(3), "NumberOfPolys") > 0);
    let stl = PathBuf::from(written[3]["stl"].as_str().unwrap_or_else(|| panic!("{r}")));
    let tris = fluidcraft::stl::read_stl(&stl).unwrap();
    assert_eq!(tris.len(), count(&file(3), "NumberOfPolys"));
    assert!(tris.iter().flatten().all(|p| (p[0] - 2.0).abs() < 1e-6), "the isosurface lies at x = 2");
    assert!(written[0].get("stl").is_some() && written[1].get("stl").is_none(), "lines have no STL file");
    // the streamlines: one line from each of the three seeds, along X
    assert_eq!(count(&file(4), "NumberOfLines"), 3);
    // a part that is not there: the parts there are
    let e = execute(&mut s, "export.vtk", json!({"path": dir.join("x.vtu"), "run": 1, "parts": ["Nope"]})).unwrap_err();
    assert!(e.message.contains("Nope") && e.message.contains("Cut") && e.message.contains("Flow/Lines"), "{e}");

    // a time series with parts: each step's parts are blocks of that moment in the .pvd
    let r = execute(&mut s, "export.vtk", json!({"path": dir.join("series.pvd"), "step": "all", "parts": ["Cut"]})).unwrap().json;
    let pvd = std::fs::read_to_string(wrote(&r)).unwrap();
    assert_eq!((pvd.matches("part=\"0\"").count(), pvd.matches("part=\"1\"").count()), (3, 3), "{pvd}");
    assert!(pvd.contains("file=\"series/series_000020_Cut.vtp\""), "{pvd}");
    std::fs::remove_dir_all(&dir).ok();
}
