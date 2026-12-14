// SPDX-License-Identifier: AGPL-3.0-or-later
//! Physics zones ask the automated mesh for finer cells ("Refine the mesh here", the zone's
//! `refine`): a propeller disk left automatic gets an eighth of the base size in its shape,
//! listed by `mesh.plan` as "from physics zone <name>"; a porous medium gets none until it is
//! given a size; off is off; a size that is no size is refused; and a mesh made before is out of
//! date once a zone refines it, but not when the zone is only renamed.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn temp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A steady case around a 1 m ball at 10 m/s on the automated mesh (base size 0.25 m).
fn ball(dir: &Path) -> (Session, String) {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    (s, region)
}

fn disk() -> Value {
    json!({"name": "Prop", "shape": {"type": "cylinder", "centre": [1.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.4, "length": 0.1}, "model": {"type": "actuator_disk", "thrust": 10.0, "torque": 1.0}})
}

fn porous() -> Value {
    json!({"name": "Filter", "shape": {"type": "box", "min": [-2.0, -0.5, -0.5], "max": [-1.8, 0.5, 0.5]}, "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [10.0, 10.0, 10.0]}})
}

/// The physics zones the plan refines, by name.
fn refined(s: &mut Session) -> Vec<String> {
    let plan = execute(s, "mesh.plan", json!({})).unwrap().json;
    plan["physics_zones"].as_array().unwrap().iter().map(|z| z["physics_zone"].as_str().unwrap().to_string()).collect()
}

#[test]
fn a_propeller_disk_refines_the_automated_mesh_until_you_switch_it_off() {
    let dir = temp("mesh-physics-zones");
    let (mut s, region) = ball(&dir);
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    assert_eq!(plan["physics_zones"], json!([]), "{plan}");
    let cells = plan["planned_cells"].as_u64().unwrap();

    // a propeller disk behind the ball, left automatic: an eighth of the 0.25 m base size
    execute(&mut s, "zone.add", json!({"region": region, "zone": disk()})).unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let l = &plan["physics_zones"][0];
    assert_eq!((&l["physics_zone"], &l["model"], &l["auto"], &l["text"]), (&json!("Prop"), &json!("Propeller disk"), &json!(true), &json!("from physics zone Prop")), "{plan}");
    assert_eq!((&l["size"], &l["cell_size"], &l["cell_size_text"]), (&json!(0.03125), &json!(0.03125), &json!("31.25 mm")), "{plan}");
    assert!(l["why"].as_str().unwrap().starts_with("an eighth of the base size"), "{plan}");
    assert!(plan["planned_cells"].as_u64().unwrap() > cells, "{plan}");
    // the case keeps no word of it: automatic is the zone's default
    assert!(serde_json::to_value(s.case.setup.regions.get(0).unwrap().zones.by_name("Prop").unwrap()).unwrap().get("refine").is_none());

    // a porous medium asks for none until it is given a size of its own
    execute(&mut s, "zone.add", json!({"region": region, "zone": porous()})).unwrap();
    assert_eq!(refined(&mut s), ["Prop"]);
    let mut sized = porous();
    sized["refine"] = json!({"size": 0.05});
    execute(&mut s, "zone.set", json!({"region": region, "zone": sized})).unwrap();
    let plan = execute(&mut s, "mesh.plan", json!({})).unwrap().json;
    let f = plan["physics_zones"].as_array().unwrap().iter().find(|z| z["physics_zone"] == "Filter").unwrap().clone();
    assert_eq!((&f["auto"], &f["size"], &f["cell_size"]), (&json!(false), &json!(0.05), &json!(0.03125)), "{plan}");

    // switched off, the disk refines nothing; undo brings its refinement back
    let mut off = disk();
    off["refine"] = json!("off");
    execute(&mut s, "zone.set", json!({"region": region, "zone": off})).unwrap();
    assert_eq!(refined(&mut s), ["Filter"]);
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(refined(&mut s), ["Prop", "Filter"]);

    // a size that is no size is refused and changes nothing
    let mut bad = disk();
    bad["refine"] = json!({"size": -1.0});
    let e = execute(&mut s, "zone.set", json!({"region": region, "zone": bad})).unwrap_err();
    assert!(e.message.contains("must be above 0 m"), "{e}");
    assert_eq!(refined(&mut s), ["Prop", "Filter"]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_mesh_made_before_a_physics_zone_refines_it_is_out_of_date() {
    let dir = temp("mesh-physics-zones-stale");
    let (mut s, region) = ball(&dir);
    // coarse, quick to make
    execute(&mut s, "value.set", json!({"node": "meshes/Automated mesh", "field": "base_size", "value": 0.5})).unwrap();
    execute(&mut s, "value.set", json!({"node": "meshes/Automated mesh", "field": "prism_layers", "value": 0})).unwrap();
    execute(&mut s, "mesh.make", json!({})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    // a porous medium refines nothing: the mesh stays up to date
    execute(&mut s, "zone.add", json!({"region": region, "zone": porous()})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    // a propeller disk does
    execute(&mut s, "zone.add", json!({"region": region, "zone": disk()})).unwrap();
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(st["up_to_date"], false, "{st}");
    assert!(st["why"].as_array().unwrap().iter().any(|w| w == "refinement from physics zones is new"), "{st}");
    // switched off, the mesh made before the disk is what a run would make again
    let mut off = disk();
    off["refine"] = json!("off");
    execute(&mut s, "zone.set", json!({"region": region, "zone": off})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], true);
    // back on and made again with the disk's cells: a new name for the disk changes no cell
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(execute(&mut s, "mesh.status", json!({})).unwrap().json["up_to_date"], false);
    execute(&mut s, "mesh.make", json!({})).unwrap();
    execute(&mut s, "setup.rename", json!({"kind": "zone", "name": "Prop", "region": region, "new_name": "Propeller"})).unwrap();
    let st = execute(&mut s, "mesh.status", json!({})).unwrap().json;
    assert_eq!(st["up_to_date"], true, "{st}");
    std::fs::remove_dir_all(&dir).ok();
}
