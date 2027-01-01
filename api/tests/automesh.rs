// SPDX-License-Identifier: AGPL-3.0-or-later
//! The automated mesh through the commands: its plan with the reason for every size, and a
//! generated mesh with its quality checks, written out for ParaView or OpenFOAM.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn size<'a>(plan: &'a Value, field: &str) -> &'a Value {
    plan["sizes"].as_array().unwrap().iter().find(|r| r["field"] == field).unwrap_or_else(|| panic!("no {field} in {plan}"))
}

#[test]
fn the_automated_mesh_is_planned_and_checked() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-automesh-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();

    // the lattice is no automated mesh
    let e = execute(&mut s, "mesh.plan", json!({})).unwrap_err();
    assert_eq!(e.code, "bad_params");
    assert!(e.message.contains("only an automated mesh has a plan"), "{e}");

    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0, "prism_layers": 3});
    execute(&mut s, "mesh.add", json!({"mesh": auto})).unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({"mesh": "Auto"})).unwrap().json;
    let base = size(&plan, "base_size");
    assert_eq!(base["auto"], true, "{plan}");
    assert!((base["value"].as_f64().unwrap() - 0.2).abs() < 1e-9, "a fifth of the 1 m ball: {plan}");
    assert_eq!(base["text"], "0.200 m");
    assert!(base["explain"].as_str().unwrap().contains("a fifth of the body length"), "{plan}");
    assert!(size(&plan, "surface_size")["explain"].as_str().unwrap().contains("base size = 0.200 m"), "{plan}");
    assert_eq!((&size(&plan, "prism_layers")["value"], &size(&plan, "prism_layers")["auto"]), (&json!(3.0), &json!(false)));
    assert_eq!(size(&plan, "y_plus")["auto"], true, "{plan}");
    assert_eq!(plan["body_length"], 1.0);

    // a base size of your own is kept, and the other sizes follow it
    let mut mine = auto.clone();
    mine["base_size"] = json!(0.5);
    mine["prism_layers"] = json!(0);
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Auto", "object": mine})).unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!(size(&plan, "base_size")["auto"], false);
    assert!(size(&plan, "base_size")["explain"].as_str().unwrap().contains("set by you"), "{plan}");
    assert!((size(&plan, "surface_size")["value"].as_f64().unwrap() - 0.5 / 16.0).abs() < 1e-12);
    // no count of your own: FluidCraft chooses the layers to fill the wall cell
    let layers = size(&plan, "prism_layers");
    assert_eq!(layers["auto"], true, "{plan}");
    assert!((2.0..=12.0).contains(&layers["value"].as_f64().unwrap()), "{plan}");

    // generate it, check it and write it for ParaView
    let vtu = dir.join("auto.vtu");
    let g = execute(&mut s, "mesh.generate", json!({"mesh": "Auto", "path": vtu})).unwrap().json;
    assert!(g["cells"].as_u64().unwrap() > 1_000, "{g}");
    let quality = g["quality"].as_array().unwrap();
    // the mesh's checks (counts, extents, volumes, the smallest cell away from walls, non-orthogonality,
    // skewness, volume change, aspect ratio), then the wall's and the prism layers'
    assert_eq!(quality.len(), 17 + 5 + 2 + 3, "{g}");
    let row = |f: &str| quality.iter().find(|r| r["field"] == f).unwrap_or_else(|| panic!("no {f} in {g}"));
    assert_eq!(row("min_volume")["ok"], true, "{g}");
    for field in ["invalid_cells", "invalid_internal_faces", "invalid_boundary_faces", "severe_boundary_faces", "volume_jump_cells"] {
        let r = row(field);
        assert_eq!(r["ok"], r["value"].as_f64().unwrap() == 0.0, "{r}");
        assert!(!r["hint"].as_str().unwrap().is_empty());
    }
    assert!(row("prism_cells")["value"].as_f64().unwrap() > 0.0, "{g}");
    // how the layers hand over to the cell above, with a verdict
    assert!(row("last_layer")["text"].as_str().unwrap().contains("the cell above"), "{g}");
    // the stepped wall is snapped onto the ball
    let on = quality.iter().find(|r| r["field"] == "snapped").unwrap();
    assert!(on["value"].as_f64().unwrap() > 100.0, "{g}");
    assert!(quality.iter().any(|r| r["field"] == "max_gap" && r["text"].as_str().unwrap().contains("of a wall cell")), "{g}");
    assert_eq!(g["quality_ok"], quality.iter().all(|r| r["ok"] == true));
    assert!(std::fs::read_to_string(&vtu).unwrap().starts_with("<?xml"));

    // with three prism layers, written as an OpenFOAM polyMesh folder; the solver's mesh is the default
    mine["prism_layers"] = json!(3);
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Auto", "object": mine})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    let foam = dir.join("polyMesh");
    let g = execute(&mut s, "mesh.generate", json!({"path": foam})).unwrap().json;
    assert_eq!(g["mesh"], "Auto");
    let quality = g["quality"].as_array().unwrap();
    let prisms = quality.iter().find(|r| r["field"] == "prism_cells").unwrap_or_else(|| panic!("{g}"));
    assert!(prisms["value"].as_f64().unwrap() > 0.0 && prisms["text"].as_str().unwrap().ends_with("in 3 layers"), "{g}");
    assert!(quality.iter().any(|r| r["field"] == "last_layer"), "{g}");
    assert!(foam.join("owner").is_file() && foam.join("boundary").is_file());
    std::fs::remove_dir_all(&dir).ok();
}

/// The walls of a rotor go through the fluid as fast as its tips and the stream together, and its wall layers go by that.
/// By the stream alone those of a propeller came out several times too thick.
#[test]
fn the_wall_layers_of_a_rotor_go_by_how_fast_its_tips_go() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-rotor-walls-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    // a ball on an arm: it reaches 0.5 m from the axis
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.4, 0.0, 0.0], 0.1, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 30.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    let planned = |s: &mut Session| {
        let plan = execute(s, "mesh.plan", json!({})).unwrap().json;
        (plan["flow"]["speed"].as_f64().unwrap(), size(&plan, "first_layer")["value"].as_f64().unwrap())
    };
    let (stream, still) = planned(&mut s);
    assert_eq!(stream, 30.0);

    // 100 radians a second about the z axis: 50 m/s at the tip
    let rotor = |centre: [f64; 3]| {
        let shape = json!({"type": "cylinder", "centre": centre, "axis": [0.0, 0.0, 1.0], "radius": 0.7, "length": 0.4});
        json!({"region": "Tunnel", "zone": {"name": "Rotor", "shape": shape, "model": {"type": "rotating", "rpm": 3000.0 / std::f64::consts::PI}}})
    };
    execute(&mut s, "zone.add", rotor([0.0; 3])).unwrap();
    let (tips, turning) = planned(&mut s);
    assert!((tips - 50f64.hypot(30.0)).abs() < 0.3, "{tips} m/s");
    assert!(turning < 0.6 * still, "{turning} m against {still} m");

    // a zone that turns beside the part has no blades
    execute(&mut s, "setup.delete", json!({"kind": "zone", "region": "Tunnel", "name": "Rotor"})).unwrap();
    execute(&mut s, "zone.add", rotor([3.0, 0.0, 0.0])).unwrap();
    assert_eq!(planned(&mut s), (stream, still));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn refinement_zones_are_planned_checked_and_saved() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-zones-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();

    // a ball of fine cells ahead of the 1 m ball, in metres
    let ahead = json!({"name": "Ahead", "shape": {"type": "sphere", "centre": [-0.8, 0.0, 0.0], "radius": 0.2}, "size": 0.02});
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0, "zones": [ahead]});
    execute(&mut s, "mesh.add", json!({"mesh": auto})).unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({"mesh": "Auto"})).unwrap().json;
    let z = &plan["zones"][0];
    assert_eq!(z["name"], "Ahead", "{plan}");
    // the 0.2 m base size halved until at most 0.02 m: four times
    assert_eq!(z["cell_size"], 0.0125, "{plan}");
    assert_eq!(z["cell_size_text"], "12.50 mm", "{plan}");
    assert!(plan["change"].as_str().unwrap().contains("zones"), "{plan}");

    // the zone is saved with the case and read back
    let file = dir.join("zones.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    assert!(std::fs::read_to_string(&file).unwrap().contains("Ahead"));
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    let m = execute(&mut t, "object.get", json!({"kind": "mesh", "name": "Auto"})).unwrap().json;
    assert_eq!(m["object"]["zones"], json!([ahead]), "{m}");

    // a zone that cannot make cells stops a run on its mesh, and says which zone and why
    let mut bad = auto.clone();
    bad["zones"][0]["size"] = json!(0.0);
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Auto", "object": bad})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Auto"})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "mesh.zone_invalid").unwrap_or_else(|| panic!("{check}"));
    assert_eq!(issue["severity"], "error", "{check}");
    assert!(issue["message"].as_str().unwrap().contains("zone \"Ahead\": the cell size must be above 0 m"), "{check}");
    let e = execute(&mut s, "mesh.plan", json!({"mesh": "Auto"})).unwrap_err();
    assert!(e.message.contains("zone \"Ahead\""), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn refinement_zones_are_added_changed_and_deleted_by_commands() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-zone-commands-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    // the lattice has none
    let e = execute(&mut s, "mesh.zone.add", json!({})).unwrap_err();
    assert!(e.message.contains("only an automated mesh has refinement zones"), "{e}");
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0});
    execute(&mut s, "mesh.add", json!({"mesh": auto})).unwrap();

    // a ball at the part's centre, a fifth of its length across, with the surface cells
    let r = execute(&mut s, "mesh.zone.add", json!({"mesh": "Auto"})).unwrap().json;
    assert_eq!((&r["node"], &r["zone"]["name"]), (&json!("meshes/Auto/zones/Zone 1"), &json!("Zone 1")), "{r}");
    let z = &r["zone"];
    assert_eq!(z["shape"]["type"], "sphere", "{r}");
    assert!((z["shape"]["radius"].as_f64().unwrap() - 0.2).abs() < 1e-9, "{r}");
    assert_eq!((&z["size"], &z["cell_size"]), (&json!(0.0125), &json!(0.0125)), "{r}");
    // a disk of your own, its cell size with its unit: the 0.2 m base size halved to 12.5 mm
    let disk = json!({"type": "cylinder", "centre": [-0.8, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.4, "length": 0.1});
    let r = execute(&mut s, "mesh.zone.add", json!({"mesh": "Auto", "name": "Disk", "shape": disk, "size": "20 mm"})).unwrap().json;
    assert_eq!((&r["zone"]["size"], &r["zone"]["cell_size"]), (&json!(0.02), &json!(0.0125)), "{r}");
    assert_eq!(r["zones"].as_array().unwrap().len(), 2, "{r}");
    assert_eq!(r["text"], "Disk: cells of 12.50 mm inside", "{r}");

    // a taken name and a shape that encloses nothing are refused, and change nothing
    let e = execute(&mut s, "mesh.zone.add", json!({"mesh": "Auto", "name": "Disk"})).unwrap_err();
    assert!(e.message.contains("already has a refinement zone \"Disk\""), "{e}");
    let flat = json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 0.0], "radius": 0.4, "length": 0.1});
    let e = execute(&mut s, "mesh.zone.set", json!({"mesh": "Auto", "name": "Disk", "shape": flat})).unwrap_err();
    assert!(e.message.contains("zone \"Disk\": the axis must not be zero"), "{e}");
    let e = execute(&mut s, "mesh.zone.set", json!({"mesh": "Auto", "name": "Tail", "size": 0.01})).unwrap_err();
    assert!(e.message.contains("no refinement zone \"Tail\" (it has: Zone 1, Disk)"), "{e}");

    // the ball becomes a box in the same place, renamed and finer
    let r = execute(&mut s, "mesh.zone.set", json!({"mesh": "Auto", "name": "Zone 1", "rename": "Nose", "shape": "box", "size": "1 cm"})).unwrap().json;
    assert_eq!(r["node"], "meshes/Auto/zones/Nose", "{r}");
    let b = &r["zone"]["shape"];
    assert_eq!(b["type"], "box", "{r}");
    let c = |end: &str, k: usize| b[end][k].as_f64().unwrap();
    assert!((0..3).all(|k| (c("max", k) - c("min", k) - 0.4).abs() < 1e-9 && (c("max", k) + c("min", k)).abs() < 0.02), "{r}");
    assert_eq!(r["zone"]["size"], 0.01, "{r}");

    // each change is one undo step, and in the journal as an agent's script would replay it
    execute(&mut s, "case.undo", json!({})).unwrap();
    let m = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Auto"})).unwrap().json;
    assert_eq!((&m["object"]["zones"][0]["name"], &m["object"]["zones"][0]["shape"]["type"]), (&json!("Zone 1"), &json!("sphere")), "{m}");
    execute(&mut s, "case.redo", json!({})).unwrap();
    execute(&mut s, "mesh.zone.delete", json!({"mesh": "Auto", "name": "Disk"})).unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({"mesh": "Auto"})).unwrap().json;
    let names: Vec<&str> = plan["zones"].as_array().unwrap().iter().filter_map(|z| z["name"].as_str()).collect();
    assert_eq!(names, ["Nose"], "{plan}");
    let journal = execute(&mut s, "journal.get", json!({})).unwrap().json;
    let ids: Vec<&str> = journal["entries"].as_array().unwrap().iter().filter(|e| e["ok"] == true).filter_map(|e| e["command"].as_str()).filter(|c| c.starts_with("mesh.zone")).collect();
    assert_eq!(ids, ["mesh.zone.add", "mesh.zone.add", "mesh.zone.set", "mesh.zone.delete"], "{journal}");
    // MCP lists them with their parameters
    let add = fluidcraft_api::registry().iter().find(|c| c.id == "mesh.zone.add").unwrap();
    let schema = add.input_schema().to_string();
    assert!(schema.contains("cylinder") && schema.contains("size") && !add.read_only, "{schema}");
    std::fs::remove_dir_all(&dir).ok();
}
