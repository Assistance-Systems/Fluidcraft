// SPDX-License-Identifier: AGPL-3.0-or-later
//! An automated mesh's sizes as values of its node "meshes/<name>" (`value.list`,
//! `value.explain`, `value.set`, `value.reset`): all automatic until you set one, what you leave
//! automatic following what you set, undone like any change, kept in the case file, and a case
//! written before them opening unchanged.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

const NODE: &str = "meshes/Automated mesh";

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A steady k-omega SST case around a 1 m ball at 10 m/s on the automated mesh.
fn ball(dir: &Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    assert_eq!(s.case.solver.mesh, "Automated mesh");
    s
}

fn value(s: &mut Session, field: &str) -> Value {
    execute(s, "value.explain", json!({"node": NODE, "field": field})).unwrap().json
}

fn set(s: &mut Session, field: &str, v: Value) -> Value {
    execute(s, "value.set", json!({"node": NODE, "field": field, "value": v})).unwrap_or_else(|e| panic!("{field} = {v}: {e}")).json
}

fn num(v: &Value) -> f64 {
    v["value"].as_f64().unwrap_or_else(|| panic!("no value in {v}"))
}

/// The first cell at the walls is that of the fluid the physics has, also when it is one of the library that the case
/// has no copy of.
#[test]
fn the_wall_layers_are_those_of_a_fluid_from_the_library() {
    let dir = temp("mesh-library-fluid");
    let mut s = ball(&dir);
    // a y⁺ of your own: the automatic one goes from 1 to wall functions in water, which twelve layers cannot resolve
    set(&mut s, "y_plus", json!(1.0));
    let air = num(&value(&mut s, "first_layer"));
    execute(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}})).unwrap();
    assert!(s.case.setup.materials.by_name("Water").is_none(), "the case has no copy of its own");
    let water = fluidcraft_case::setup::material("Water").unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    assert_eq!(plan["flow"]["nu"], water.nu(), "{}", plan["flow"]);
    let library = num(&value(&mut s, "first_layer"));
    assert!(library < 0.1 * air, "water is 15 times as thin as air: {library} m, {air} m in air");
    execute(&mut s, "material.set", json!({"material": {"name": "Water", "density": water.density, "viscosity": water.viscosity}})).unwrap();
    assert_eq!(num(&value(&mut s, "first_layer")), library, "the case's own copy of the same water");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_automated_mesh_has_its_sizes_as_values() {
    let dir = temp("mesh-values");
    let mut s = ball(&dir);

    // every size of the plan, automatic, with why
    let list = execute(&mut s, "value.list", json!({})).unwrap().json;
    let rows: Vec<&Value> = list["values"].as_array().unwrap().iter().filter(|r| r["node"] == NODE).collect();
    let fields: Vec<&str> = rows.iter().map(|r| r["field"].as_str().unwrap()).collect();
    assert_eq!(fields, fluidcraft_api::values::MESH_FIELDS, "{list}");
    assert!(rows.iter().all(|r| r["auto"] == true && r["source"]["kind"] == "auto"), "{list}");
    let changed = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    assert!(!changed.to_string().contains("meshes/"), "{changed}");
    // a fifth of the 1 m ball; the surface cells a sixteenth of that
    assert_eq!(num(&value(&mut s, "base_size")), 0.2);
    let surface = value(&mut s, "surface cell size");
    assert_eq!((num(&surface), &surface["percent_of_base"]), (0.0125, &json!(6.25)), "{surface}");
    assert!(surface["explain"].as_str().unwrap().contains("the base size halved four times"), "{surface}");

    // a share of the base size follows it; metres stay
    let r = set(&mut s, "surface_size", json!("5 %"));
    assert_eq!((&r["auto"], &r["relative"]), (&json!(false), &json!(true)), "{r}");
    assert!((num(&r) - 0.01).abs() < 1e-12 && r["explain"].as_str().unwrap().contains("5 % of the base size (0.200 m)"), "{r}");
    set(&mut s, "wake_size", json!("30 mm"));
    let r = set(&mut s, "base_size", json!("0.25 m"));
    assert_eq!(r["notes"][0], "the surface cell size you set as a share of the base size follows it", "{r}");
    assert!((num(&value(&mut s, "surface_size")) - 0.0125).abs() < 1e-12);
    assert!((num(&value(&mut s, "wake_size")) - 0.03).abs() < 1e-12);

    // your stretching: the layer count follows it
    let r = set(&mut s, "layer stretching", json!(1.3));
    assert_eq!((&r["field"], &r["auto"]), (&json!("prism_ratio"), &json!(false)), "{r}");
    let layers = value(&mut s, "prism_layers");
    assert!(layers["auto"] == true && layers["explain"].as_str().unwrap().contains("stretching you set"), "{layers}");
    // the y+ and the first layer are two ways of placing the first layer: the last one set counts
    set(&mut s, "y+", json!(30));
    let r = set(&mut s, "first_layer", json!("0.2 mm"));
    assert!(r["notes"][0].as_str().unwrap().contains("the y+ you had set is automatic again"), "{r}");
    let y = value(&mut s, "y_plus");
    assert!(y["auto"] == true && y["explain"].as_str().unwrap().contains("first layer you set"), "{y}");
    // the total thickness: what is automatic of the layers makes it (with your first layer and
    // stretching too, only the count is left, which comes as near as it can and says so)
    let r = set(&mut s, "total_thickness", json!({"metres": 0.004}));
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    assert!(plan["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("not the total thickness you set (4.00 mm)")), "{plan}");
    execute(&mut s, "value.reset", json!({"node": NODE, "field": "prism_ratio"})).unwrap();
    assert_eq!((num(&r), &r["auto"]), (0.004, &json!(false)), "{r}");
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    assert!(plan["warnings"].as_array().unwrap().iter().all(|w| !w.as_str().unwrap().contains("total thickness")), "{plan}");
    // no prism layers at all
    let r = set(&mut s, "prism_layers", json!(0));
    assert_eq!((num(&r), &r["auto"]), (0.0, &json!(false)), "{r}");

    // what cannot make a mesh is refused, with the reason
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "growth", "value": 3})).unwrap_err();
    assert!(e.code == "bad_params" && e.message.contains("growth rate: it must be from 1.05 to 2"), "{e}");
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "first_layer", "value": "5 %"})).unwrap_err();
    assert!(e.message.contains("as a length"), "{e}");
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "colour", "value": 1})).unwrap_err();
    assert!(e.message.contains("has no value \"colour\"") && e.message.contains("total_thickness"), "{e}");
    let e = execute(&mut s, "value.set", json!({"node": "meshes/Lattice", "field": "base_size", "value": 1})).unwrap_err();
    assert!(e.message.contains("only an automated mesh"), "{e}");

    // the values you set, and each a step of the journal that undo takes back
    let changed = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    let mine: Vec<&str> = changed["values"].as_array().unwrap().iter().filter(|r| r["node"] == NODE).map(|r| r["field"].as_str().unwrap()).collect();
    assert_eq!(mine, ["base_size", "surface_size", "wake_size", "prism_layers", "first_layer", "total_thickness"], "{changed}");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(value(&mut s, "prism_layers")["auto"], true);
    let journal = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
    assert!(journal.contains("value.set"), "{journal}");

    // kept in the case file and read back
    let file = dir.join("ball.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    let m = execute(&mut t, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert_eq!(m["object"]["controls"]["surface_size"], json!({"percent_of_base": 5.0}), "{m}");
    assert_eq!(m["object"]["controls"]["first_layer"], json!(0.0002), "{m}");

    // handed back, each follows its rule again
    let r = execute(&mut s, "value.reset", json!({"node": NODE, "field": "surface_size"})).unwrap().json;
    assert!(r["auto"] == true && (num(&r) - 0.25 / 16.0).abs() < 1e-12, "{r}");
    for f in ["base_size", "wake_size", "first_layer", "total_thickness"] {
        execute(&mut s, "value.reset", json!({"node": NODE, "field": f})).unwrap();
    }
    let m = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert!(m["object"].get("controls").is_none(), "all automatic again: {m}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_size_you_change_marks_the_generated_mesh_out_of_date() {
    let dir = temp("mesh-values-stale");
    let mut s = ball(&dir);
    // coarse, quick to make
    set(&mut s, "base_size", json!(0.5));
    set(&mut s, "prism_layers", json!(1));
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    // the same size given another way changes nothing
    set(&mut s, "surface_size", json!("6.25 %"));
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    set(&mut s, "surface_size", json!("2 cm"));
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(st["up_to_date"], false, "{st}");
    assert!(st["why"].as_array().unwrap().iter().any(|w| w == "surface cell size changed: 31.25 mm → 20.00 mm"), "{st}");
    // a surface control sets the ball's surface apart: that is what changed
    execute(&mut s, "value.reset", json!({"node": NODE, "field": "surface_size"})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    let r = execute(&mut s, "mesh.control.add", json!({"surfaces": ["*"], "size": "2 cm", "prism_layers": "off"})).unwrap().json;
    let surface = r["control"]["covers"][0].as_str().unwrap().to_string();
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    let why: Vec<&str> = st["why"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
    assert_eq!(why, [format!("cell size on {surface} changed: 31.25 mm → 20.00 mm"), format!("prism layers on {surface} changed: as the mesh → none")], "{st}");
    execute(&mut s, "mesh.control.delete", json!({"name": "Surface control 1"})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    std::fs::remove_dir_all(&dir).ok();
}

/// Every setting of an automated mesh is a part of what it was made from: change one, and the mesh is out of date, says
/// which it was, and is up to date again when it is taken back. Until 2026-12-25 the curvature and gap refinement were
/// left out, so a mesh made without them was taken for one made with them.
#[test]
fn a_mesh_is_out_of_date_whichever_setting_was_changed() {
    let dir = temp("mesh-values-each");
    let mut s = ball(&dir);
    set(&mut s, "base_size", json!(0.5));
    set(&mut s, "prism_layers", json!(2));
    execute(&mut s, "mesh.make", json!({})).unwrap();
    let state = |s: &mut Session| -> (bool, String) {
        let st = execute(s, "mesh.status", json!({})).unwrap().json;
        (st["up_to_date"] == true, st["why"].to_string())
    };
    // what each is changed to, and what is told of it
    let changes = [
        ("mesher", json!("polyhedra"), "mesher changed: Trimmed (hexahedra) → Polyhedra"),
        ("adaptive_quality", json!("on"), "adaptive mesh quality changed: off → on"),
        ("base_size", json!(0.4), "base size changed: 0.500 m → 0.400 m"),
        ("surface_size", json!("2 cm"), "surface cell size changed: 31.25 mm → 20.00 mm"),
        ("curvature", json!(36), "curvature refinement changed: off → 36 points per circle"),
        ("proximity", json!(2), "gap refinement changed: off → 2 cells per gap"),
        ("min_surface_size", json!("1 cm"), "minimum surface size changed: automatic → 10.00 mm"),
        ("wake", json!("off"), "wake refinement changed: automatic → off"),
        ("wake_direction", json!("-z"), "wake refinement changed"),
        ("wake_length", json!(3), "wake refinement changed"),
        ("wake_spread", json!(10), "wake refinement changed"),
        ("wake_size", json!("20 cm"), "wake cell size changed: 0.125 m → 0.200 m"),
        ("growth", json!(1.5), "growth rate changed: 1.2 → 1.5"),
        ("prism_layers", json!(3), "prism layers changed: 2 → 3"),
        ("y_plus", json!(300), "first layer thickness changed"),
        ("first_layer", json!("2 mm"), "first layer thickness changed"),
        ("prism_ratio", json!(1.9), "prism layer ratio changed"),
        ("total_thickness", json!("3 mm"), "first layer thickness changed: "),
    ];
    assert_eq!(changes.each_ref().map(|c| c.0), fluidcraft_api::values::MESH_FIELDS, "every setting is tried");
    for (field, value, told) in changes {
        // the finest size there is belongs to the two refinements, and does nothing without them
        let refined = field == "min_surface_size";
        if refined {
            set(&mut s, field, value.clone());
            assert!(state(&mut s).0, "{field} without a refinement: {:?}", state(&mut s));
            execute(&mut s, "case.undo", json!({})).unwrap();
            set(&mut s, "curvature", json!(36));
        }
        set(&mut s, field, value);
        let (same, why) = state(&mut s);
        assert!(!same && why.contains(told), "{field}: {why}");
        for _ in 0..1 + usize::from(refined) {
            execute(&mut s, "case.undo", json!({})).unwrap();
        }
        assert!(state(&mut s).0, "{field} taken back: {:?}", state(&mut s));
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_wake_refinement_is_yours_to_set() {
    let dir = temp("mesh-values-wake");
    let mut s = ball(&dir);
    // automatic: on, along the flow (+X), two part lengths past the ball, a box
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let w = &plan["wake"];
    assert_eq!((&w["on"], &w["direction"], &w["length"], &w["spread_angle"]), (&json!(true), &json!("+x"), &json!(2.0), &json!(0.0)), "{plan}");
    assert_eq!((w["boxes"].as_array().unwrap().len(), &plan["wake_box"]), (1, &w["boxes"][0]), "{plan}");
    let on = value(&mut s, "wake");
    assert_eq!((&on["value"], &on["auto"], &on["label"]), (&json!("on"), &json!(true), &json!("Wake refinement")), "{on}");
    let d = value(&mut s, "wake direction");
    assert_eq!((&d["value"], &d["text"]), (&json!("+x"), &json!("+X")), "{d}");
    assert!(d["explain"].as_str().unwrap().contains("flow direction"), "{d}");
    let len = value(&mut s, "wake_length");
    assert!(len["text"].as_str().unwrap().starts_with("2 part lengths ("), "{len}");

    // coarse, quick to make; switched off, the generated mesh is out of date and says why
    set(&mut s, "base_size", json!(0.5));
    set(&mut s, "prism_layers", json!(1));
    execute(&mut s, "mesh.make", json!({})).unwrap();
    let r = set(&mut s, "wake", json!("off"));
    assert_eq!((&r["value"], &r["auto"]), (&json!("off"), &json!(false)), "{r}");
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(st["up_to_date"], false, "{st}");
    assert!(st["why"].as_array().unwrap().iter().any(|w| w == "wake refinement changed: automatic → off"), "{st}");
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    assert!(plan["wake_box"].is_null() && plan["wake"]["boxes"] == json!([]), "{plan}");
    let len = value(&mut s, "wake_length");
    assert!(len["explain"].as_str().unwrap().ends_with("The wake refinement is off, so it is not used."), "{len}");

    // a direction turns it on again: along −Z, three part lengths, widening by 10° on each side
    let r = set(&mut s, "wake_direction", json!("-z"));
    assert_eq!(r["notes"][0], "the wake refinement is on again", "{r}");
    set(&mut s, "wake_length", json!("3"));
    set(&mut s, "spread angle", json!("10°"));
    let w = execute(&mut s, "mesh.plan", json!({})).unwrap().json["wake"].clone();
    assert_eq!((&w["on"], &w["direction"], &w["length"], &w["spread_angle"]), (&json!(true), &json!("-z"), &json!(3.0), &json!(10.0)), "{w}");
    let boxes = w["boxes"].as_array().unwrap();
    let z = |b: &Value, end: &str| b[end][2].as_f64().unwrap();
    let x = |b: &Value, end: &str| b[end][0].as_f64().unwrap();
    assert!(boxes.len() >= 2, "{w}");
    for k in 1..boxes.len() {
        assert_eq!(z(&boxes[k], "max"), z(&boxes[k - 1], "min"), "one after the other along −Z: {w}");
        assert!(x(&boxes[k], "min") < x(&boxes[k - 1], "min") && x(&boxes[k], "max") > x(&boxes[k - 1], "max"), "wider: {w}");
    }
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert!(st["why"].as_array().unwrap().iter().any(|w| w == "wake refinement changed: automatic → \u{2212}Z, 3 part lengths, spread 10°"), "{st}");
    // what it cannot be is refused, and changes nothing
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "wake_direction", "value": "up"})).unwrap_err();
    assert!(e.message.contains("not a direction"), "{e}");
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "wake_spread", "value": 80})).unwrap_err();
    assert!(e.message.contains("spread angle"), "{e}");
    assert_eq!(value(&mut s, "wake_spread")["value"], 10.0);
    // kept in the case file as the mesh's controls; undo takes back one change, reset hands
    // each back, and the mesh made before is up to date again
    let m = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert_eq!(m["object"]["controls"]["wake"], json!({"direction": "-z", "length": 3.0, "spread_angle": 10.0}), "{m}");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(value(&mut s, "wake_spread")["auto"], true);
    for f in ["wake", "wake_direction", "wake_length", "wake_spread"] {
        execute(&mut s, "value.reset", json!({"node": NODE, "field": f})).unwrap();
    }
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    // its length and spread can follow a parameter (ƒx): numbers of the wake's own settings
    execute(&mut s, "parameter.add", json!({"name": "reach", "value": "4"})).unwrap();
    let b = execute(&mut s, "value.bind", json!({"node": NODE, "field": "wake_length", "expression": "${reach}"})).unwrap().json;
    assert_eq!(b["field"], "controls.wake.length", "{b}");
    assert_eq!(execute(&mut s, "mesh.plan", json!({})).unwrap().json["wake"]["length"], 4.0);
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "wake_length", "value": 5})).unwrap_err();
    assert!(e.message.contains("follows ${reach}"), "{e}");
    let b = execute(&mut s, "value.bind", json!({"node": NODE, "field": "wake_spread", "expression": "2 * ${reach}"})).unwrap().json;
    assert_eq!(b["field"], "controls.wake.spread_angle", "{b}");
    assert_eq!(execute(&mut s, "mesh.plan", json!({})).unwrap().json["wake"]["spread_angle"], 8.0);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn adaptive_quality_follows_the_trimmed_mesh_and_invalidates_cached_geometry() {
    let dir = temp("mesh-values-adaptive");
    let mut s = ball(&dir);
    let key = "adaptive_quality";
    let off = value(&mut s, key);
    assert_eq!((&off["value"], &off["auto"]), (&json!("off"), &json!(true)));
    set(&mut s, "base_size", json!(0.5));
    set(&mut s, "surface_size", json!("50 %"));
    set(&mut s, "wake", json!("off"));
    set(&mut s, "prism_layers", json!(1));
    execute(&mut s, "mesh.make", json!({})).unwrap();
    let on = set(&mut s, key, json!(true));
    assert_eq!((&on["value"], &on["auto"]), (&json!("on"), &json!(false)));
    let status = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(status["up_to_date"], false, "{status}");
    assert!(status["why"].as_array().unwrap().iter().any(|w| w == "adaptive mesh quality changed: off → on"), "{status}");
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let row = plan["sizes"].as_array().unwrap().iter().find(|r| r["field"] == key).unwrap();
    assert_eq!(row["word"], "on");
    assert_eq!(row["label"], "Adaptive mesh quality");

    let file = dir.join("ball.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    assert_eq!(value(&mut t, key)["value"], "on");
    execute(&mut s, "value.reset", json!({"node": NODE, "field": key})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    let obj = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert!(obj["object"]["controls"].get(key).is_none());

    set(&mut s, key, json!("on"));
    let changed = set(&mut s, "mesher", json!("tet"));
    assert!(changed["notes"][0].as_str().unwrap().contains("switched off"));
    assert_eq!(value(&mut s, key)["value"], "off");
    for v in [json!(true), json!("maybe")] {
        assert!(execute(&mut s, "value.set", json!({"node": NODE, "field": key, "value": v})).is_err());
    }
    assert_eq!(value(&mut s, key)["value"], "off");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_mesher_is_a_value_of_an_automated_mesh_and_another_one_makes_the_mesh_out_of_date() {
    let dir = temp("mesh-values-mesher");
    let mut s = ball(&dir);
    // automatic: trimmed cells, in words, with why
    let m = value(&mut s, "mesher");
    assert_eq!((&m["value"], &m["auto"], &m["label"]), (&json!("trimmed"), &json!(true), &json!("Mesher")), "{m}");
    assert!(m["explain"].as_str().unwrap().contains("trimmed"), "{m}");
    // what it cannot be is refused, with the choices, and changes nothing
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "mesher", "value": "voxel"})).unwrap_err();
    assert!(e.message.contains("not a mesher") && e.message.contains("polyhedral"), "{e}");
    assert_eq!(value(&mut s, "mesher")["auto"], true);

    // coarse, quick to make: trimmed, with a layer
    set(&mut s, "base_size", json!(0.5));
    set(&mut s, "surface_size", json!("50 %"));
    set(&mut s, "wake", json!("off"));
    set(&mut s, "prism_layers", json!(1));
    let trimmed = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!((&st["up_to_date"], &st["cell_limit"]), (&json!(true), &json!(20_000_000)), "{st}");

    // another one, by another name, and the mesh made is out of date
    let r = set(&mut s, "mesher", json!("poly"));
    assert_eq!((&r["value"], &r["auto"]), (&json!("polyhedral"), &json!(false)), "{r}");
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(st["up_to_date"], false, "{st}");
    assert!(st["why"].as_array().unwrap().iter().any(|w| w == "mesher changed: Trimmed (hexahedra) → Polyhedra"), "{st}");
    // the limit is in cells of the mesh it makes: the polyhedra stop at fewer than the hexahedra (the tetrahedra come first)
    let limit = st["cell_limit"].as_u64().unwrap();
    assert!((3_000_000..4_000_000).contains(&limit), "{st}");
    assert!(st["cell_limit_text"].as_str().unwrap().contains("3.5 M"), "{st}");
    let changed = execute(&mut s, "value.list", json!({"changed_only": true})).unwrap().json;
    assert!(changed["values"].as_array().unwrap().iter().any(|r| r["node"] == NODE && r["field"] == "mesher" && r["value"] == "polyhedral"), "{changed}");

    // the mesh made with it has the polyhedra's many faces to a cell, with layers on its wall
    let poly = execute(&mut s, "mesh.make", json!({})).unwrap().json;
    let faces_per_cell = |m: &Value| m["faces"].as_f64().unwrap() / m["cells"].as_f64().unwrap();
    assert!(faces_per_cell(&poly) > 1.6 * faces_per_cell(&trimmed), "faces to a cell: {} against {}", faces_per_cell(&poly), faces_per_cell(&trimmed));
    assert!(poly["warnings"].as_array().unwrap().iter().all(|w| !w.as_str().unwrap().contains("NO PRISM LAYERS")), "{poly}");
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);

    // kept in the case file as the mesh's controls; handed back, the trimmed mesher is the automatic one again
    let m = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert_eq!(m["object"]["controls"]["mesher"], json!("polyhedral"), "{m}");
    let r = execute(&mut s, "value.reset", json!({"node": NODE, "field": "mesher"})).unwrap().json;
    assert_eq!((&r["value"], &r["auto"]), (&json!("trimmed"), &json!(true)), "{r}");
    let m = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert!(m["object"]["controls"].get("mesher").is_none(), "{m}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_case_written_before_the_controls_opens_unchanged() {
    // a mesh object as FluidCraft wrote it before: no controls, all automatic
    let old = json!({"name": "Automated mesh", "type": "polyhedral", "source": "automated", "base_size": 0.0, "prism_layers": 0});
    let m: fluidcraft::case::MeshSpec = serde_json::from_value(old.clone()).unwrap();
    let fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { controls, .. } } = &m.kind else { panic!("{m:?}") };
    assert!(controls.is_auto());
    assert_eq!(serde_json::to_value(&m).unwrap(), old, "written back as it was");
    // sizes typed into a file by hand that cannot make a mesh are an error of the case
    let dir = temp("mesh-values-bad");
    let mut s = ball(&dir);
    let mut bad = old.clone();
    bad["controls"] = json!({"prism_ratio": 5.0});
    execute(&mut s, "object.set", json!({"kind": "mesh", "name": "Automated mesh", "object": bad})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "mesh.controls_invalid").unwrap_or_else(|| panic!("{check}"));
    assert!(issue["message"].as_str().unwrap().contains("prism layer stretching: it must be from 1"), "{check}");
    let e = execute(&mut s, "mesh.plan", json!({})).unwrap_err();
    assert!(e.message.contains("prism layer stretching"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn surface_controls_give_some_surfaces_their_own_cells() {
    let dir = temp("mesh-controls");
    let mut s = ball(&dir);
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let ball_surface = plan["surfaces"][0]["surface"].as_str().unwrap_or_else(|| panic!("{plan}")).to_string();
    assert_eq!(plan["surfaces"][0]["cell_size"], json!(0.0125), "{plan}");

    // the ball's surface: coarser cells and no prism layers
    let r = execute(&mut s, "mesh.control.add", json!({"surfaces": [ball_surface], "size": "2 cm", "prism_layers": "off"})).unwrap().json;
    let c = &r["control"];
    assert_eq!((&c["name"], &c["covers"], &c["cell_size"], &c["prism_layers"]), (&json!("Surface control 1"), &json!([ball_surface]), &json!(0.02), &json!("off")), "{r}");
    assert_eq!(r["node"], format!("{NODE}/controls/Surface control 1"), "{r}");
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let surface = &plan["surfaces"][0];
    assert_eq!((&surface["cell_size"], &surface["prism_layers"], &surface["controls"]), (&json!(0.02), &json!(false), &json!(["Surface control 1"])), "{plan}");

    // one that covers nothing says so; names are unique; a size is a size
    let r = execute(&mut s, "mesh.control.add", json!({"name": "Nose", "surfaces": ["Wing/*"]})).unwrap().json;
    assert!(r["warnings"].to_string().contains("\\\"Nose\\\" covers none of the parts' surfaces"), "{r}");
    let e = execute(&mut s, "mesh.control.add", json!({"name": "Nose"})).unwrap_err();
    assert!(e.code == "bad_params" && e.message.contains("already has a surface control \"Nose\""), "{e}");
    let e = execute(&mut s, "mesh.control.set", json!({"name": "Nose", "size": "-1 mm"})).unwrap_err();
    assert!(e.message.contains("size: it must be above 0"), "{e}");
    let e = execute(&mut s, "mesh.control.set", json!({"name": "Tail", "size": "1 mm"})).unwrap_err();
    assert!(e.message.contains("has no surface control \"Tail\" (it has: Surface control 1, Nose)"), "{e}");
    let e = execute(&mut s, "mesh.control.add", json!({"mesh": "Lattice"})).unwrap_err();
    assert!(e.message.contains("only an automated mesh has surface controls"), "{e}");

    // renamed, a share of the base size, then the mesh's size again
    let r = execute(&mut s, "mesh.control.set", json!({"name": "Nose", "rename": "Tip", "surfaces": ["*"], "size": "5 %"})).unwrap().json;
    assert_eq!((&r["control"]["name"], &r["control"]["size"], &r["control"]["covers"]), (&json!("Tip"), &json!({"percent_of_base": 5.0}), &json!([ball_surface])), "{r}");
    // the later control counts for the size; the layers stay off from the first
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let surface = &plan["surfaces"][0];
    assert!((surface["cell_size"].as_f64().unwrap() - 0.01).abs() < 1e-12 && surface["prism_layers"] == false, "{plan}");
    assert_eq!(plan["surfaces"][0]["controls"], json!(["Tip", "Surface control 1"]), "{plan}");
    let r = execute(&mut s, "mesh.control.set", json!({"name": "Tip", "size": "same"})).unwrap().json;
    assert!(r["control"].get("size").is_none_or(Value::is_null) && r["control"]["cell_size_text"].as_str().unwrap().contains("surface cell size"), "{r}");

    // deleted, and back with undo; kept in the case file
    let r = execute(&mut s, "mesh.control.delete", json!({"name": "Tip"})).unwrap().json;
    assert_eq!((&r["node"], r["surface_controls"].as_array().unwrap().len()), (&json!(NODE), 1), "{r}");
    execute(&mut s, "case.undo", json!({})).unwrap();
    let m = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert_eq!(m["object"]["controls"]["surfaces"][1]["name"], "Tip", "{m}");
    let file = dir.join("ball.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    let m = execute(&mut t, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json;
    assert_eq!(m["object"]["controls"]["surfaces"][0], json!({"name": "Surface control 1", "surfaces": [ball_surface], "size": {"metres": 0.02}, "prism_layers": "off"}), "{m}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_size_that_follows_a_parameter_marks_the_generated_mesh_out_of_date() {
    let dir = temp("mesh-values-param");
    let mut s = ball(&dir);
    set(&mut s, "prism_layers", json!(1));
    execute(&mut s, "parameter.add", json!({"name": "h", "value": "0.5 m"})).unwrap();
    execute(&mut s, "value.bind", json!({"node": NODE, "field": "base_size", "expression": "h"})).unwrap();
    assert_eq!(num(&value(&mut s, "base_size")), 0.5);
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    // it follows the parameter, not a value typed by hand
    let e = execute(&mut s, "value.set", json!({"node": NODE, "field": "base size", "value": 0.4})).unwrap_err();
    assert!(e.message.contains("follows h") && e.message.contains("value.unbind"), "{e}");
    // the parameter changes: so does the mesh's base size, and the generated mesh is out of date
    execute(&mut s, "parameter.set", json!({"name": "h", "value": "0.4 m"})).unwrap();
    assert_eq!(num(&value(&mut s, "base_size")), 0.4);
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(st["up_to_date"], false, "{st}");
    assert!(st["why"].as_array().unwrap().iter().any(|w| w == "base size changed: 0.500 m → 0.400 m"), "{st}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A size FluidCraft chooses can follow a parameter by its name: it is set to the value it has,
/// then follows the expression; a share of the base size follows one as a share.
#[test]
fn an_automatic_size_follows_a_parameter_by_its_name() {
    let dir = temp("mesh-values-bind-auto");
    let mut s = ball(&dir);
    execute(&mut s, "parameter.add", json!({"name": "h", "value": "0.2 m"})).unwrap();
    let r = execute(&mut s, "value.bind", json!({"node": NODE, "field": "surface cell size", "expression": "${h} / 20"})).unwrap().json;
    assert_eq!(r["field"], "controls.surface_size.metres", "{r}");
    assert!((num(&value(&mut s, "surface_size")) - 0.01).abs() < 1e-12);
    assert_eq!(value(&mut s, "surface_size")["auto"], false);
    // a speed is no size
    let e = execute(&mut s, "value.bind", json!({"node": NODE, "field": "wake_size", "expression": "3 m/s"})).unwrap_err();
    assert!(e.message.contains("a length"), "{e}");
    // a share of the base size follows as a share
    set(&mut s, "wake_size", json!("20 %"));
    execute(&mut s, "parameter.add", json!({"name": "pc", "value": "30"})).unwrap();
    let r = execute(&mut s, "value.bind", json!({"node": NODE, "field": "wake_size", "expression": "pc"})).unwrap().json;
    assert_eq!(r["field"], "controls.wake_size.percent_of_base", "{r}");
    assert_eq!(value(&mut s, "wake_size")["percent_of_base"], json!(30.0));
    // let go by its name too
    execute(&mut s, "value.unbind", json!({"node": NODE, "field": "surface_size"})).unwrap();
    execute(&mut s, "parameter.set", json!({"name": "h", "value": "0.4 m"})).unwrap();
    assert!((num(&value(&mut s, "surface_size")) - 0.01).abs() < 1e-12, "it keeps the value it had");
    std::fs::remove_dir_all(&dir).ok();
}

/// Curvature refinement, gap refinement and the minimum surface size: off until set, set and
/// reset like any value, bounded, and undone.
#[test]
fn curvature_gap_and_minimum_size_are_values_of_the_mesh() {
    let dir = temp("curvature-values");
    let mut s = ball(&dir);
    for f in ["curvature", "proximity"] {
        let v = value(&mut s, f);
        assert_eq!((v["auto"].clone(), v["value"].clone()), (json!(true), json!(0.0)), "{v}");
        assert!(v["text"].as_str().unwrap_or_default().is_empty() || v["explain"].as_str().unwrap().contains("off"), "{v}");
    }
    let min_auto = num(&value(&mut s, "min_surface_size"));
    let surface = num(&value(&mut s, "surface_size"));
    assert!((min_auto - surface / 8.0).abs() < 1e-12);
    set(&mut s, "curvature", json!(36));
    set(&mut s, "gap refinement", json!(2));
    set(&mut s, "minimum surface size", json!("2 mm"));
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let row = |f: &str| plan["sizes"].as_array().or(plan["rows"].as_array()).and_then(|r| r.iter().find(|x| x["field"] == f).cloned()).unwrap_or_else(|| panic!("no {f} in {plan}"));
    assert_eq!((row("curvature")["auto"].clone(), num(&row("curvature"))), (json!(false), 36.0));
    assert_eq!(num(&row("proximity")), 2.0);
    assert!((num(&row("min_surface_size")) - 0.002).abs() < 1e-12);
    // bounds
    assert!(execute(&mut s, "value.set", json!({"node": NODE, "field": "curvature", "value": 2})).is_err());
    assert!(execute(&mut s, "value.set", json!({"node": NODE, "field": "proximity", "value": 0.5})).is_err());
    // reset: off again; the case keeps what was set
    execute(&mut s, "value.reset", json!({"node": NODE, "field": "curvature"})).unwrap();
    assert_eq!(value(&mut s, "curvature")["auto"], true);
    let obj = execute(&mut s, "object.get", json!({"kind": "mesh", "name": "Automated mesh"})).unwrap().json.to_string();
    assert!(obj.contains("\"proximity\":2.0") && !obj.contains("\"curvature\""), "{obj}");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(num(&value(&mut s, "curvature")), 36.0);
    // the glossary knows the words
    for w in ["Curvature refinement", "Gap refinement"] {
        let g = execute(&mut s, "help.glossary", json!({"term": w})).unwrap().json;
        assert!(g.to_string().contains("STAR-CCM+") || g.to_string().contains("Surface"), "{g}");
    }
    std::fs::remove_dir_all(&dir).ok();
}
