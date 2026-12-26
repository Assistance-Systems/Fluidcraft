// SPDX-License-Identifier: AGPL-3.0-or-later
//! Import a volume mesh (`mesh.import`): read in the unit it was made in, a 2D mesh as thick as
//! asked, a size that does not fit the part or the flow caught at once, the unit and the
//! thickness changed later with `value.set`, undone like any edit, and old case files read as
//! before (metres, 10 mm). Each of its surfaces gets a boundary named after it, its type guessed
//! from its name, and one no boundary takes is caught before a run. The inlets and the length of a
//! steady run follow the mesh the solver runs on, and a deleted mesh takes its boundaries with it.

use fluidcraft::case::StopKind;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::{BoundaryKind, InletGiven};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// One hexahedron 3200 × 1000 × 1000 file units, its X- face an inlet.
fn hex(dir: &Path) -> PathBuf {
    let p = dir.join("hall.msh");
    let text = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n2 1 \"inlet\"\n3 2 \"fluid\"\n$EndPhysicalNames\n$Nodes\n8\n1 0 0 0\n2 3200 0 0\n3 3200 1000 0\n4 0 1000 0\n5 0 0 1000\n6 3200 0 1000\n7 3200 1000 1000\n8 0 1000 1000\n$EndNodes\n$Elements\n2\n1 3 2 1 1 1 4 8 5\n2 5 2 2 1 1 2 3 4 5 6 7 8\n$EndElements\n";
    std::fs::write(&p, text).unwrap();
    p
}

fn size(r: &Value) -> Vec<f64> {
    r["extents"]["size"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect()
}

fn close(a: &[f64], b: &[f64]) -> bool {
    a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-9 * y.abs().max(1.0))
}

#[test]
fn a_mesh_comes_in_with_its_unit_and_a_size_that_does_not_fit_is_caught() {
    let dir = temp("mesh-import-unit");
    let file = hex(&dir);
    let mut s = Session::default();
    let meshes = |s: &Session| s.case.meshes.iter().count();
    let before = meshes(&s);

    // read as metres, the default: 3.2 km long, which no part sits in
    let r = execute(&mut s, "mesh.import", json!({"path": file})).unwrap().json;
    assert_eq!((&r["mesh"], &r["unit"], &r["cells"], &r["two_d"]), (&json!("hall"), &json!("m"), &json!(1), &json!(false)), "{r}");
    assert!(close(&size(&r), &[3200.0, 1000.0, 1000.0]), "{r}");
    let w = r["warnings"].as_array().unwrap();
    assert!(w[0].as_str().unwrap().starts_with("the domain is 3200 m long: is the unit mm? (the domain would be 3.200 m long)"), "{r}");
    let inlet = r["patches"].as_array().unwrap().iter().find(|p| p["name"] == "inlet").unwrap_or_else(|| panic!("{r}"));
    assert_eq!(inlet["faces"], 1, "{r}");
    assert_eq!(meshes(&s), before + 1);
    let journal = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
    assert!(journal.contains("mesh.import"), "{journal}");
    // undo takes it out, redo brings it back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(meshes(&s), before);
    execute(&mut s, "case.redo", json!({})).unwrap();
    assert_eq!(meshes(&s), before + 1);

    // the unit is a value of the mesh's node: set it, and the mesh is read in millimetres
    let node = "meshes/hall";
    let u = execute(&mut s, "value.explain", json!({"node": node, "field": "unit"})).unwrap().json;
    assert_eq!((&u["value"], &u["auto"]), (&json!("m"), &json!(true)), "{u}");
    let u = execute(&mut s, "value.set", json!({"node": node, "field": "unit", "value": "mm"})).unwrap().json;
    assert_eq!((&u["value"], &u["auto"]), (&json!("mm"), &json!(false)), "{u}");
    let c = execute(&mut s, "mesh.check", json!({"mesh": "hall"})).unwrap().json;
    assert!(close(&size(&c), &[3.2, 1.0, 1.0]), "{c}");
    // a generated mesh goes out of date when its unit changes, and says so
    execute(&mut s, "mesh.make", json!({"mesh": "hall"})).unwrap();
    execute(&mut s, "value.set", json!({"node": node, "field": "Mesh unit", "value": "cm"})).unwrap();
    let st = execute(&mut s, "mesh.status", json!({"mesh": "hall"})).unwrap().json;
    assert_eq!(st["why"], json!(["mesh unit changed: mm → cm"]), "{st}");
    execute(&mut s, "value.reset", json!({"node": node, "field": "unit"})).unwrap();
    let st = execute(&mut s, "mesh.status", json!({"mesh": "hall"})).unwrap().json;
    assert_eq!(st["why"], json!(["mesh unit changed: mm → m"]), "{st}");
    assert!(execute(&mut s, "value.set", json!({"node": node, "field": "unit", "value": "furlong"})).unwrap_err().to_string().contains("not a unit"));
    let listed = execute(&mut s, "value.list", json!({})).unwrap().json;
    let rows: Vec<&Value> = listed["values"].as_array().unwrap().iter().filter(|v| v["node"] == node).collect();
    let fields: Vec<&str> = rows.iter().map(|v| v["field"].as_str().unwrap()).collect();
    assert_eq!(fields, ["file", "unit", "thickness_2d"], "{listed}");

    // imported in mm with a part of 1 m: no warning
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let r = execute(&mut s, "mesh.import", json!({"path": file, "unit": "mm", "name": "Hall in mm"})).unwrap().json;
    assert_eq!(r["mesh"], "Hall in mm", "{r}");
    assert!(r["warnings"].as_array().unwrap().is_empty(), "{r}");
    // in metres next to the 1 m ball: thousands of times the part
    let r = execute(&mut s, "mesh.import", json!({"path": file, "unit": "m"})).unwrap().json;
    assert!(r["warnings"][0].as_str().unwrap().contains("times the part: is the unit"), "{r}");

    // a file that cannot be read changes nothing
    let n = meshes(&s);
    let bad = dir.join("bad.msh");
    std::fs::write(&bad, "not a mesh").unwrap();
    assert!(execute(&mut s, "mesh.import", json!({"path": bad})).is_err());
    assert!(execute(&mut s, "mesh.import", json!({"path": dir.join("none.msh")})).unwrap_err().to_string().contains("no file"));
    assert_eq!(meshes(&s), n);
}

#[test]
fn a_2d_mesh_is_as_thick_as_asked_and_old_files_read_as_before() {
    let channel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh");
    let mut s = Session::default();
    let r = execute(&mut s, "mesh.import", json!({"path": channel, "thickness_2d": "5 mm"})).unwrap().json;
    assert_eq!((&r["mesh"], &r["two_d"], &r["thickness_2d"]), (&json!("channel_2d_v22"), &json!(true), &json!(0.005)), "{r}");
    assert!(close(&size(&r), &[2.2, 0.41, 0.005]), "{r}");
    assert!(r["patches"].as_array().unwrap().iter().any(|p| p["name"] == "frontAndBack" && p["type"] == "empty"), "{r}");
    let node = "meshes/channel_2d_v22";
    let t = execute(&mut s, "value.set", json!({"node": node, "field": "thickness_2d", "value": "20 mm"})).unwrap().json;
    assert_eq!((&t["value"], &t["auto"]), (&json!(0.02), &json!(false)), "{t}");
    let c = execute(&mut s, "mesh.check", json!({"mesh": "channel_2d_v22"})).unwrap().json;
    assert!(close(&size(&c), &[2.2, 0.41, 0.02]), "{c}");
    // in mm, the thickness stays what it is in metres
    execute(&mut s, "value.set", json!({"node": node, "field": "unit", "value": "mm"})).unwrap();
    let c = execute(&mut s, "mesh.check", json!({"mesh": "channel_2d_v22"})).unwrap().json;
    assert!(close(&size(&c), &[0.0022, 0.00041, 0.02]), "{c}");
    assert!(execute(&mut s, "value.set", json!({"node": node, "field": "thickness_2d", "value": 0})).is_err());
    let t = execute(&mut s, "value.reset", json!({"node": node, "field": "thickness_2d"})).unwrap().json;
    assert_eq!((&t["value"], &t["auto"]), (&json!(0.01), &json!(true)), "{t}");

    // a mesh object written before units: metres, 10 mm thick, and written back the same way
    let old = json!({"name": "Old", "type": "polyhedral", "source": "file", "path": channel});
    execute(&mut s, "mesh.add", json!({"mesh": old})).unwrap();
    let got = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Old"})).unwrap().json;
    assert_eq!(got["object"]["source"], "file", "{got}");
    assert!(got["object"].get("unit").is_none() && got["object"].get("thickness_2d").is_none(), "{got}");
    let c = execute(&mut s, "mesh.check", json!({"mesh": "Old"})).unwrap().json;
    assert!(close(&size(&c), &[2.2, 0.41, 0.01]), "{c}");
}

#[test]
fn each_surface_gets_a_boundary_and_one_without_is_caught_before_a_run() {
    let channel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh");
    let mut s = Session::default();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let names = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect::<Vec<_>>();
    let before = names(&s);
    let r = execute(&mut s, "mesh.import", json!({"path": channel})).unwrap().json;
    let rows = r["boundaries"].as_array().unwrap();
    let row = |surface: &str| rows.iter().find(|b| b["surface"] == surface).unwrap_or_else(|| panic!("no {surface}: {r}")).clone();
    for (surface, ty) in [("inlet", "inlet"), ("outlet", "outlet"), ("wall", "wall"), ("cylinder", "wall")] {
        let b = row(surface);
        assert_eq!((&b["boundary"], &b["type"], &b["added"]), (&json!(surface), &json!(ty), &json!(true)), "{r}");
    }
    let empty = row("frontAndBack");
    assert_eq!((&empty["boundary"], &empty["type"], &empty["added"]), (&Value::Null, &json!("empty"), &json!(false)), "{r}");
    // four new boundaries, and the tunnel's own default inlet gives way to the mesh's
    assert_eq!(names(&s).len(), before.len() + 3);
    // the new inlet takes the flow in normal to it, at the tunnel's speed
    let inlet = s.case.setup.regions.get(0).unwrap().boundaries.by_name("inlet").unwrap().clone();
    assert!(matches!(inlet.kind, BoundaryKind::Inlet { given: InletGiven::Normal, speed, .. } if speed == s.case.tunnel.speed), "{inlet:?}");
    assert_eq!(inlet.surfaces, ["inlet"]);
    // undo takes the mesh out with its boundaries, redo brings both back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(names(&s), before);
    execute(&mut s, "case.redo", json!({})).unwrap();
    // four new boundaries, and the tunnel's own default inlet gives way to the mesh's
    assert_eq!(names(&s).len(), before.len() + 3);

    // the finite-volume solver on it: nothing to say about its surfaces
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap();
    let issues = |s: &mut Session| execute(s, "run.preflight", json!({})).unwrap().json["issues"].clone();
    let quiet = |all: &Value| !all.to_string().contains("mesh.surface_unmapped") && !all.to_string().contains("boundary.surface_missing");
    let all = issues(&mut s);
    assert!(quiet(&all), "{all}");
    // a renamed boundary keeps its surface; its type changes like any boundary's
    execute(&mut s, "setup.rename", json!({"kind": "boundary", "region": region, "name": "inlet", "new_name": "Channel inlet"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": region, "name": "cylinder", "kind": {"type": "wall", "slip": true}})).unwrap();
    let all = issues(&mut s);
    assert!(quiet(&all), "{all}");

    // a surface no boundary takes: caught before the run, with the boundary it would get
    execute(&mut s, "setup.delete", json!({"kind": "boundary", "region": region, "name": "outlet"})).unwrap();
    let all = issues(&mut s);
    let i = all.as_array().unwrap().iter().find(|i| i["rule"] == "mesh.surface_unmapped").unwrap_or_else(|| panic!("{all}")).clone();
    assert_eq!((&i["severity"], &i["node"]), (&json!("error"), &json!("meshes/channel_2d_v22")), "{i}");
    assert!(i["message"].as_str().unwrap().starts_with("surface \"outlet\" of mesh \"channel_2d_v22\" has no boundary"), "{i}");
    assert_eq!((&i["fix"]["command"], &i["fix"]["label"]), (&json!("boundary.add"), &json!("Add boundary \"outlet\" (outlet, from its name)")), "{i}");
    execute(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()).unwrap();
    let all = issues(&mut s);
    assert!(quiet(&all), "{all}");

    // read again: each surface has its boundary already, also the renamed one
    let r = execute(&mut s, "mesh.import", json!({"path": channel, "name": "Again"})).unwrap().json;
    let rows = r["boundaries"].as_array().unwrap();
    assert!(rows.iter().all(|b| b["added"] == false), "{r}");
    let inlet = rows.iter().find(|b| b["surface"] == "inlet").unwrap();
    assert_eq!((&inlet["boundary"], &inlet["type"]), (&json!("Channel inlet"), &json!("inlet")), "{r}");
    let cylinder = rows.iter().find(|b| b["surface"] == "cylinder").unwrap();
    assert_eq!(cylinder["type"], "slip_wall", "{r}");
}

/// A wind tunnel round a ball on the finite-volume solver, and the channel as another mesh of it.
fn tunnel_and_channel(dir: &Path) -> (Session, PathBuf) {
    let mut s = Session::default();
    let ball = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&ball, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    execute(&mut s, "geometry.import", json!({"path": ball, "unit": "m"})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
    (s, Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh"))
}

fn boundary_names(s: &Session) -> Vec<String> {
    s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect()
}

/// What the check says of the tunnel's sides and the boundaries' surfaces.
fn about_surfaces(s: &Session) -> Vec<String> {
    s.issues().into_iter().filter(|i| ["boundary.side_open", "boundary.surface_missing", "boundary.default_wall"].contains(&i.rule.as_str())).map(|i| i.message).collect()
}

/// The wind tunnel's inlet is on a side of a domain an imported mesh does not have, so it is put
/// aside while the solver runs on that mesh, with what you set in it. It is back when the solver
/// runs on a mesh made here again, and the imported mesh's inlet is put aside then: the flow
/// comes in on every mesh, at the case's speed.
#[test]
fn the_inlet_follows_the_mesh_and_comes_back() {
    let dir = temp("mesh-import-inlet");
    let (mut s, channel) = tunnel_and_channel(&dir);
    let auto = s.case.solver.mesh.clone();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let inlet = |s: &Session, n: &str| s.case.setup.regions.get(0).unwrap().boundaries.by_name(n).cloned();
    execute(&mut s, "value.set", json!({"node": format!("regions/{region}/Inlet/turbulence"), "field": "intensity", "value": 0.07})).unwrap();
    let before = boundary_names(&s);
    let was = inlet(&s, "Inlet").unwrap();
    assert_eq!(before[0], "Inlet");

    // the imported mesh has its own: the tunnel's is put aside, and that is said, as is what a 2D
    // mesh does to the case's lift
    let r = execute(&mut s, "mesh.import", json!({"path": channel})).unwrap().json;
    let aside = |n: &str| format!("\"{n}\" is not on this mesh: it is put aside with its settings, and comes back with the mesh it is on");
    assert_eq!(r["notes"], json!([aside("Inlet"), "\"Lift force\" is along Y now", "\"Side force\" is along Z now, which a 2D flow has none of"]), "{r}");
    assert!(inlet(&s, "Inlet").is_none() && inlet(&s, "inlet").is_some());
    assert_eq!(s.case.setup.other_inlets, std::slice::from_ref(&was));
    assert_eq!(about_surfaces(&s), Vec::<String>::new());
    // the plan of the automated mesh has the tunnel's inlet all the same
    let auto_case = fluidcraft_api::automesh::automated_case(&s.case, Some(&auto)).unwrap();
    assert_eq!(auto_case.setup.regions.get(0).unwrap().boundaries.0[0], was);

    // a new speed there is the case's; saved and read again, the inlet put aside is still there
    execute(&mut s, "boundary.set", json!({"region": region, "name": "inlet", "kind": {"type": "inlet", "speed": 20.0, "direction": [1.0, 0.0, 0.0]}})).unwrap();
    let file = dir.join("case.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let mut s = Session::default();
    execute(&mut s, "case.open", json!({"path": file})).unwrap();
    assert_eq!(s.case.setup.other_inlets, std::slice::from_ref(&was));

    // back on the automated mesh: the tunnel's inlet as you had it, at the case's speed
    let r = execute(&mut s, "solver.use_mesh", json!({"mesh": auto})).unwrap().json;
    assert_eq!(r["notes"], json!(["\"Inlet\" is back as the inlet, at 20 m/s", aside("inlet"), "\"Lift force\" is along Z now", "\"Side force\" is along Y now"]), "{r}");
    let now = inlet(&s, "Inlet").unwrap();
    assert!(matches!(now.kind, BoundaryKind::Inlet { speed: 20.0, .. }), "{now:?}");
    assert_eq!((&now.surfaces, now.turbulence.as_ref().map(|t| t.intensity.value)), (&was.surfaces, Some(0.07)), "{now:?}");
    assert_eq!(boundary_names(&s)[0], "Inlet");
    assert!(inlet(&s, "inlet").is_none());
    assert_eq!(about_surfaces(&s), Vec::<String>::new());
    assert_eq!(s.case.tunnel.speed, 20.0);
    // nothing more happens on the same mesh
    let r = execute(&mut s, "solver.use_mesh", json!({"mesh": auto})).unwrap().json;
    assert!(r.get("notes").is_none(), "{r}");

    // the imported mesh again, and undo; then the lattice Boltzmann solver, on a mesh made here
    let r = execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap().json;
    assert_eq!(r["notes"][0], "\"inlet\" is back as the inlet, at 20 m/s", "{r}");
    assert!(inlet(&s, "Inlet").is_none() && inlet(&s, "inlet").is_some());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(inlet(&s, "Inlet").is_some() && inlet(&s, "inlet").is_none());
    execute(&mut s, "case.redo", json!({})).unwrap();
    let r = execute(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "cumulant", "gpu": false}})).unwrap().json;
    assert_eq!(r["notes"][0], "\"Inlet\" is back as the inlet, at 20 m/s", "{r}");
    assert!(inlet(&s, "Inlet").is_some());
    std::fs::remove_dir_all(&dir).ok();
}

/// An imported mesh has the cells it was given, so it has no fidelity: a steady run on it does not
/// stop at the first look a Draft of the wind tunnel takes, but goes on until the drag settles as
/// closely as FluidCraft suggests. Back on the automated mesh it is a Draft again. A length of
/// your own stays.
#[test]
fn a_steady_run_is_as_long_as_its_mesh_asks() {
    let dir = temp("mesh-import-length");
    let (mut s, channel) = tunnel_and_channel(&dir);
    let auto = s.case.solver.mesh.clone();
    let length = |s: &Session| {
        let kinds = || s.case.stopping.iter().map(|c| &c.kind);
        let within = kinds().find_map(|k| if let StopKind::Asymptotic { tolerance, .. } = k { Some(*tolerance) } else { None });
        (within, kinds().find_map(|k| if let StopKind::Steps { steps } = k { Some(*steps) } else { None }))
    };
    let said = |r: &Value| r["notes"].as_array().into_iter().flatten().filter_map(Value::as_str).find(|n| n.starts_with("the run")).map(String::from);
    let stops = |within: f64, most: usize| {
        let rest = format!("{} % ({} % while it keeps rising or falling)", 4.0 * within, 2.0 * within);
        let settled = format!("\"Drag coefficient\" stays within {within} % and the rest of the force within {rest} over 100 iterations");
        Some(format!("the run stops when {settled}, at the latest after {most} iterations"))
    };
    execute(&mut s, "case.level", json!({"level": "draft"})).unwrap();
    assert_eq!(length(&s), (Some(0.01), Some(500)));

    let r = execute(&mut s, "mesh.import", json!({"path": channel})).unwrap().json;
    assert_eq!((length(&s), said(&r)), ((Some(0.002), Some(2000)), stops(0.2, 2000)), "{r}");
    // it is FluidCraft's choice there, as the Draft's is on its mesh, not one of yours
    let yours = |s: &mut Session| execute(s, "value.list", json!({"changed_only": true})).unwrap().json["values"].to_string().contains("stopping/");
    assert!(!yours(&mut s));
    let r = execute(&mut s, "solver.use_mesh", json!({"mesh": auto})).unwrap().json;
    assert_eq!((length(&s), said(&r)), ((Some(0.01), Some(500)), stops(1.0, 500)), "{r}");
    assert!(!yours(&mut s));

    execute(&mut s, "value.set", json!({"node": "stopping/Drag coefficient converged", "field": "tolerance", "value": 0.004})).unwrap();
    let r = execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap().json;
    assert_eq!((length(&s), said(&r)), ((Some(0.004), Some(2000)), stops(0.4, 2000)), "{r}");
    execute(&mut s, "object.delete", json!({"kind": "mesh", "name": "channel_2d_v22"})).unwrap();
    assert_eq!(length(&s), (Some(0.004), Some(500)));
    std::fs::remove_dir_all(&dir).ok();
}

/// A number of the inlet that is put aside keeps its expression, and is not said to be missing.
#[test]
fn an_inlet_put_aside_still_follows_its_parameter() {
    let dir = temp("mesh-import-bound");
    let (mut s, channel) = tunnel_and_channel(&dir);
    let auto = s.case.solver.mesh.clone();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let missing = |s: &Session| s.issues().iter().filter(|i| i.rule == "binding.target_missing").count();
    execute(&mut s, "parameter.add", json!({"name": "Climb", "value": "0.1"})).unwrap();
    execute(&mut s, "value.bind", json!({"node": format!("regions/{region}/Inlet"), "field": "direction.2", "expression": "${Climb}"})).unwrap();
    execute(&mut s, "mesh.import", json!({"path": channel})).unwrap();
    assert_eq!((s.case.setup.other_inlets.len(), missing(&s)), (1, 0));
    execute(&mut s, "parameter.set", json!({"name": "Climb", "value": "0.2"})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": auto})).unwrap();
    let BoundaryKind::Inlet { direction, .. } = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind else { panic!() };
    assert_eq!(direction[2], 0.2);
    // an inlet you delete does not come back: its number is let go
    execute(&mut s, "setup.delete", json!({"kind": "boundary", "region": region, "name": "Inlet"})).unwrap();
    assert!(s.case.bindings.is_empty());
    std::fs::remove_dir_all(&dir).ok();
}

/// A boundary on a surface nothing has stops a run. So the boundaries that are on a deleted mesh
/// alone go with it, which is said, and undo brings all of it back.
#[test]
fn a_deleted_mesh_takes_its_boundaries_with_it() {
    let dir = temp("mesh-import-delete");
    let (mut s, channel) = tunnel_and_channel(&dir);
    let before = boundary_names(&s);
    execute(&mut s, "mesh.import", json!({"path": channel})).unwrap();
    // one of its walls is taken by the ball's boundary too, which keeps the ball
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let ball = s.case.setup.regions.get(0).unwrap().boundaries.0.iter().find(|b| b.surfaces.iter().any(|x| !x.starts_with("domain/") && x.contains('/'))).unwrap().clone();
    execute(&mut s, "setup.delete", json!({"kind": "boundary", "region": region, "name": "cylinder"})).unwrap();
    let mut both = ball.surfaces.clone();
    both.push("cylinder".into());
    execute(&mut s, "boundary.set", json!({"region": region, "name": ball.name, "surfaces": both})).unwrap();
    assert_eq!(about_surfaces(&s), Vec::<String>::new());
    // a second mesh with the same surfaces: they stay when the first goes
    execute(&mut s, "mesh.import", json!({"path": channel, "name": "Second"})).unwrap();
    let r = execute(&mut s, "object.delete", json!({"kind": "mesh", "name": "channel_2d_v22"})).unwrap().json;
    assert!(r.get("notes").is_none(), "{r}");
    let kept = boundary_names(&s);
    assert!(["inlet", "outlet", "wall"].iter().all(|n| kept.iter().any(|k| k == n)), "{kept:?}");
    // with the last one they go, the tunnel's inlet is back, and nothing is wrong with the case
    let r = execute(&mut s, "object.delete", json!({"kind": "mesh", "name": "Second"})).unwrap().json;
    let turned = ["\"Lift force\" is along Z now", "\"Side force\" is along Y now"];
    assert_eq!(r["notes"], json!(["\"Inlet\" is back as the inlet, at 12 m/s", "\"wall\", \"inlet\" and \"outlet\" went with the mesh they were on", turned[0], turned[1]]), "{r}");
    assert_eq!(boundary_names(&s), before);
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.by_name(&ball.name).unwrap().surfaces, ball.surfaces);
    assert!(s.case.setup.other_inlets.is_empty());
    assert_eq!(about_surfaces(&s), Vec::<String>::new());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(boundary_names(&s), kept);
    std::fs::remove_dir_all(&dir).ok();
}

/// Reports go by the mesh the solver runs on. On an imported one a force is taken on that mesh's
/// walls, and a pressure drop goes from its inlet to its outlet: the wind tunnel's outlet, which that
/// mesh does not have, left it without a value. What is on another mesh is told.
#[test]
fn reports_are_taken_on_the_mesh_in_use() {
    let dir = temp("mesh-import-reports");
    let (mut s, channel) = tunnel_and_channel(&dir);
    let auto = s.case.solver.mesh.clone();
    let part = s.case.part_surfaces();
    let said = |s: &Session| s.case.issues().into_iter().filter(|i| i.rule.starts_with("report.")).map(|i| format!("{}: {}", i.rule, i.message)).collect::<Vec<_>>();
    let add = |s: &mut Session, report: Value| execute(s, "report.add", json!({ "report": report })).unwrap();
    assert_eq!((part.len(), &s.case.load_surfaces()), (1, &part));
    assert_eq!(s.case.pressure_drop_sides(&[], &[]), (vec!["Inlet".to_string()], vec!["Outlet".to_string()]));
    add(&mut s, json!({"name": "Ball", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": part}));
    add(&mut s, json!({"name": "Behind", "type": "surface", "statistic": "area_average", "field": "Pressure", "parts": ["Outlet"]}));
    assert_eq!(said(&s), [""; 0]);

    execute(&mut s, "mesh.import", json!({"path": channel})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap();
    let mut walls = s.case.load_surfaces();
    walls.sort();
    assert_eq!(walls, ["cylinder", "wall"]);
    assert_eq!(s.case.pressure_drop_sides(&[], &[]), (vec!["inlet".to_string()], vec!["outlet".to_string()]));
    let choices = s.case.report_part_choices();
    assert!(["inlet", "outlet", "wall", "cylinder"].iter().all(|x| choices.iter().any(|c| c == x)) && !choices.iter().any(|c| c == "Outlet"), "{choices:?}");
    let told = said(&s);
    assert_eq!(told.len(), 2, "{told:?}");
    assert!(told[0].starts_with(&format!("report.surface_unknown: report \"Ball\": no surface of the case is called \"{}\" (the mesh's walls are ", part[0])), "{told:?}");
    assert_eq!(told[1], "report.part_not_on_mesh: report \"Behind\" is taken on \"Outlet\", which the mesh in use does not have: it has no value on this mesh");
    // a value for each surface is one for each of its walls
    add(&mut s, json!({"name": "Each", "type": "force", "direction": [1.0, 0.0, 0.0], "per_surface": true}));
    let mut each = s.case.breakdown_surfaces(s.case.reports.by_name("Each").unwrap());
    each.sort();
    assert_eq!(each, walls);

    // and back on the automated mesh all is as it was
    execute(&mut s, "solver.use_mesh", json!({ "mesh": auto })).unwrap();
    assert_eq!((s.case.load_surfaces(), said(&s)), (part, vec![]));
    assert_eq!(s.case.pressure_drop_sides(&[], &[]), (vec!["Inlet".to_string()], vec!["Outlet".to_string()]));
    std::fs::remove_dir_all(&dir).ok();
}

/// The tunnel template's "Tunnel sides" takes the sides of the domain it lays out; an imported
/// mesh has no such surfaces, so the advisor does not warn that they reflect shock waves.
#[test]
fn sides_an_imported_mesh_does_not_have_reflect_nothing() {
    let channel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh");
    let mut s = Session::default();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    execute(&mut s, "mesh.import", json!({"path": channel})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hllc"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": region, "name": "inlet", "kind": {"type": "free_stream", "mach": 1.3, "direction": [1.0, 0.0, 0.0], "temperature": 288.15}})).unwrap();
    let advice = execute(&mut s, "advice.list", json!({})).unwrap().json;
    let found: Vec<&Value> = advice["advice"].as_array().unwrap().iter().filter(|i| i["rule"] == "bp.boundary.reflecting_sides").collect();
    assert!(found.is_empty(), "{found:?}");
}

#[test]
fn another_file_brings_its_surfaces_and_a_generated_mesh_refreshes_them() {
    let dir = temp("mesh-import-surfaces");
    let hall = hex(&dir);
    let channel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh");
    let mut s = Session::default();
    let r = execute(&mut s, "mesh.import", json!({"path": hall})).unwrap().json;
    // the hexahedron's X- face is its inlet, the other faces are Gmsh's default faces: a wall
    let rows = r["boundaries"].as_array().unwrap();
    assert_eq!(rows.len(), 2, "{r}");
    assert!(rows.iter().any(|b| b["surface"] == "inlet" && b["type"] == "inlet" && b["added"] == true), "{r}");
    assert!(rows.iter().any(|b| b["surface"] == "defaultFaces" && b["type"] == "wall" && b["added"] == true), "{r}");
    // the mesh read from the channel's file: its new surfaces get boundaries, the inlet keeps its own
    let v = execute(&mut s, "value.set", json!({"node": "meshes/hall", "field": "file", "value": channel})).unwrap().json;
    let notes = v["notes"].to_string();
    for b in ["outlet", "wall", "cylinder"] {
        assert!(notes.contains(&format!("surface \\\"{b}\\\" got boundary")), "{notes}");
    }
    assert!(!notes.contains("\\\"inlet\\\""), "{notes}");
    // a file that cannot be read changes nothing
    let bad = dir.join("bad.msh");
    std::fs::write(&bad, "not a mesh").unwrap();
    let kept = s.case.clone();
    assert!(execute(&mut s, "value.set", json!({"node": "meshes/hall", "field": "file", "value": bad})).is_err());
    assert!(s.case == kept, "a file that cannot be read changes nothing");

    // a mesh object written before surfaces were kept (and its default faces' boundary gone):
    // Generate mesh lists its surfaces, and the check sees the one no boundary takes
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    execute(&mut s, "setup.delete", json!({"kind": "boundary", "region": region, "name": "defaultFaces"})).unwrap();
    let old = json!({"name": "Old", "type": "polyhedral", "source": "file", "path": hall});
    execute(&mut s, "mesh.add", json!({"mesh": old})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Old"})).unwrap();
    let issues = |s: &mut Session| execute(s, "run.preflight", json!({})).unwrap().json["issues"].to_string();
    assert!(!issues(&mut s).contains("mesh.surface_unmapped"), "nothing known about its surfaces yet");
    execute(&mut s, "mesh.make", json!({"mesh": "Old"})).unwrap();
    let got = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Old"})).unwrap().json;
    let surfaces = got["object"]["surfaces"].as_array().unwrap_or_else(|| panic!("{got}"));
    assert_eq!(surfaces.len(), 2, "{got}");
    let all = issues(&mut s);
    assert!(all.contains("surface \\\"defaultFaces\\\" of mesh \\\"Old\\\" has no boundary"), "{all}");
}

#[test]
fn an_imported_channel_runs_on_the_boundaries_its_surfaces_got() {
    let channel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh");
    let dir = temp("mesh-import-run");
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.import", json!({"path": channel})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Five", "type": "steps", "steps": 5}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Drop", "type": "pressure_drop"}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "On the cylinder", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": ["cylinder"]}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["summary"].as_str().unwrap().contains("Finite volume") && ["Five", "Residual limit"].contains(&st["reason"].as_str().unwrap()), "{st}");
    // its reports have values: the pressure falls through the channel, and pushes on the cylinder
    let values = execute(&mut s, "report.compute", json!({"names": ["Drop", "On the cylinder"]})).unwrap().json;
    let above_zero = |i: usize| values["reports"][i]["latest"].as_f64().is_some_and(|v| v > 0.0);
    assert!(above_zero(0) && above_zero(1), "{values}");
    std::fs::remove_dir_all(&dir).ok();
}

/// What moves, joins or sounds is on the surfaces of an imported mesh as boundaries are, by the names the mesh gives them: the cylinder of a
/// channel on springs, the pressure on it as the source of a noise, and the ends of the channel as a periodic pair. A run finds them there, and
/// a mesh without them is said before the run.
#[test]
fn structures_noise_sources_and_periodic_pairs_are_on_the_surfaces_of_an_imported_mesh() {
    let channel = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mesh/tests/data/channel_2d_v22.msh");
    let dir = temp("mesh-import-structures");
    let start = |out: &str| {
        let mut s = Session::default();
        execute(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join(out)})).unwrap();
        execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "laminar"}})).unwrap();
        execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient", "turbulence": "laminar"})).unwrap();
        execute(&mut s, "mesh.import", json!({"path": channel})).unwrap();
        execute(&mut s, "solver.use_mesh", json!({"mesh": "channel_2d_v22"})).unwrap();
        execute(&mut s, "stopping.add", json!({"criterion": {"name": "Four", "type": "steps", "steps": 4}})).unwrap();
        s
    };
    let run = |s: &mut Session| {
        let check = execute(s, "case.check", json!({})).unwrap().json;
        assert_eq!(check["can_run"], true, "{check}");
        execute(s, "run.start", json!({})).unwrap();
        let st = execute(s, "run.status", json!({"wait_s": 240, "until_end": true})).unwrap().json;
        assert_eq!((&st["state"], &st["reason"]), (&json!("finished"), &json!("Four")), "{st}");
    };
    let rules = |s: &mut Session| execute(s, "run.preflight", json!({})).unwrap().json["issues"].as_array().unwrap().clone();

    // the cylinder on springs, which hears the pressure on it
    let mut s = start("springs");
    let springs = json!({"model": "spring_mount", "mass": 1.0, "free": [false, true, false], "stiffness": [0.0, 100.0, 0.0], "damping": [0.0, 0.0, 0.0]});
    execute(&mut s, "fsi.add", json!({"fsi": {"name": "Springs", "surfaces": ["cylinder"], "structure": springs}})).unwrap();
    execute(&mut s, "acoustics.source", json!({"name": "Walls", "source": {"type": "walls", "surfaces": ["cylinder"]}})).unwrap();
    run(&mut s);
    let folder = dir.join("springs/runs/001");
    assert!(folder.join("acoustics").read_dir().is_ok_and(|mut d| d.next().is_some()), "the noise source was recorded");
    // on a mesh of blocks there is no cylinder: the run would stop at the springs, and record nothing
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    let all = rules(&mut s);
    let said = |rule: &str| all.iter().find(|i| i["rule"] == rule).unwrap_or_else(|| panic!("{rule}: {all:?}"));
    assert_eq!((&said("fsi.surface_not_in_mesh")["severity"], &said("acoustics.surface_not_in_mesh")["severity"]), (&json!("error"), &json!("warning")));

    // its ends joined, with the mean flow held
    let mut s = start("joined");
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    for end in ["inlet", "outlet"] {
        execute(&mut s, "setup.delete", json!({"kind": "boundary", "region": region, "name": end})).unwrap();
    }
    let pair = json!({"name": "Along", "side_a": ["inlet"], "side_b": ["outlet"], "transform": {"type": "translation"}});
    execute(&mut s, "periodic.add", json!({"region": region, "pair": pair})).unwrap();
    run(&mut s);
    std::fs::remove_dir_all(&dir).ok();
}
