// SPDX-License-Identifier: AGPL-3.0-or-later
//! The material library and the property methods through the command layer.

use fluidcraft_api::{execute, registry, Session};
use serde_json::json;

/// A library of this test's own, empty. Where it is, is a setting of the whole program, so that one
/// test at a time has one: until what this returns is dropped.
fn own_library(tag: &str) -> std::sync::MutexGuard<'static, ()> {
    static ONE_AT_A_TIME: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let held = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
    std::env::set_var("FLUIDCRAFT_MATERIAL_LIBRARY", std::env::temp_dir().join(format!("fluidcraft-matlib-{tag}-{}.json", std::process::id())));
    remove_library();
    held
}

fn remove_library() {
    let file = fluidcraft_api::matlib::user_path();
    let _ = std::fs::remove_file(file.with_extension("lock"));
    let _ = std::fs::remove_file(file);
}

#[test]
fn the_library_lists_searches_adds_saves_and_deletes() {
    let _own = own_library("a");
    for id in ["material.library.list", "material.library.add", "material.library.save", "material.library.delete"] {
        let c = registry().iter().find(|c| c.id == id).unwrap_or_else(|| panic!("{id}"));
        assert!(!c.summary.is_empty());
    }
    let mut s = Session::default();
    let all = execute(&mut s, "material.library.list", json!({})).unwrap().json;
    assert!(all["count"].as_u64().unwrap() >= 20, "{all}");
    let found = execute(&mut s, "material.library.list", json!({"search": "water 80"})).unwrap().json;
    let names: Vec<&str> = found["materials"].as_array().unwrap().iter().map(|m| m["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Water 80 C"]);
    assert!(found["materials"][0]["source"].as_str().unwrap().contains("Cengel"));
    // add it to the case under another name: the same as material.add
    let r = execute(&mut s, "material.library.add", json!({"name": "water 80 c", "as": "Hot water"})).unwrap().json;
    assert_eq!(r["node"], "materials/Hot water");
    let m = s.case.setup.materials.by_name("Hot water").unwrap().clone();
    assert!((m.density - 971.8).abs() < 1e-9 && m.thermal.is_some());
    assert!(execute(&mut s, "material.library.add", json!({"name": "unobtainium"})).unwrap_err().message.contains("no library material"));
    // undo takes it back out
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.setup.materials.by_name("Hot water").is_none());
    // save a material of the case, then another case adds it
    execute(&mut s, "material.add", json!({"material": {"name": "Brine", "density": 1180.0, "viscosity": 1.6e-3}})).unwrap();
    execute(&mut s, "material.library.save", json!({"material": "Brine"})).unwrap();
    let mut other = Session::default();
    let mine = execute(&mut other, "material.library.list", json!({"search": "brine"})).unwrap().json;
    assert_eq!(mine["materials"][0]["origin"], "user");
    execute(&mut other, "material.library.add", json!({"name": "Brine"})).unwrap();
    assert!((other.case.setup.materials.by_name("Brine").unwrap().density - 1180.0).abs() < 1e-9);
    // a built-in material can be saved too; only your own can be deleted
    execute(&mut s, "material.library.save", json!({"material": "Water"})).unwrap();
    execute(&mut s, "material.library.delete", json!({"name": "Brine"})).unwrap();
    assert!(execute(&mut s, "material.library.delete", json!({"name": "Brine"})).is_err());
    assert!(execute(&mut s, "material.library.delete", json!({"name": "Water 20 C"})).is_err());
    remove_library();
}

/// Several windows, or agents beside Studio, save to the library and delete from it at the same
/// moment: every save goes well, and every material that was saved and not deleted is there afterwards.
#[test]
fn materials_saved_at_once_are_all_kept() {
    let _own = own_library("at-once");
    let names: Vec<String> = (0..24).map(|i| format!("Oil no. {i}")).collect();
    std::thread::scope(|t| {
        for some in names.chunks(4) {
            t.spawn(move || {
                let mut s = Session::default();
                for name in some {
                    execute(&mut s, "material.add", json!({"material": {"name": name, "density": 900.0, "viscosity": 0.1}})).unwrap();
                    execute(&mut s, "material.library.save", json!({"material": name})).unwrap();
                }
                execute(&mut s, "material.library.delete", json!({"name": some[0]})).unwrap();
            });
        }
    });
    let kept = execute(&mut Session::default(), "material.library.list", json!({"search": "oil no."})).unwrap().json;
    let mut kept: Vec<String> = kept["materials"].as_array().unwrap().iter().map(|m| m["name"].as_str().unwrap().to_string()).collect();
    let mut saved: Vec<String> = names.chunks(4).flat_map(|some| some[1..].to_vec()).collect();
    kept.sort();
    saved.sort();
    assert_eq!(kept, saved);
    remove_library();
}

#[test]
fn the_menus_offer_add_from_library_and_save_to_library() {
    use fluidcraft_api::nodeactions::{actions, State};
    let s = Session::default();
    let st = State::of(&s);
    let folder = actions(&s.case, "materials", st).unwrap();
    let add = folder.iter().find(|a| a.label == "Add from library…").unwrap();
    assert_eq!(add.studio, Some("material_library"));
    let air = actions(&s.case, "materials/Air", st).unwrap();
    assert!(air.iter().any(|a| a.label == "Save to library" && a.command.as_deref() == Some("material.library.save")));
}

#[test]
fn property_methods_through_material_set_with_validation() {
    let mut s = Session::default();
    let mut water = serde_json::to_value(s.case.setup.material("Water").unwrap()).unwrap();
    water.as_object_mut().unwrap().remove("provenance");
    // a table for the viscosity and a polynomial for the conductivity
    water["laws"] = json!({
        "viscosity": {"method": "table", "points": [[280.0, 1.4e-3], [300.0, 8.5e-4], [360.0, 3.2e-4]]},
        "conductivity": {"method": "polynomial", "coefficients": [-0.58, 0.0063, -8e-6], "t_min": 280.0, "t_max": 370.0},
    });
    execute(&mut s, "material.set", json!({"material": water.clone()})).unwrap();
    let m = s.case.setup.material("Water").unwrap();
    assert!((m.viscosity_law().at(290.0) - 1.125e-3).abs() < 1e-12);
    assert_eq!(m.viscosity_law().at(100.0), 1.4e-3);
    let k = m.conductivity_at_temperature(300.0).unwrap();
    assert!((k - (-0.58 + 0.0063 * 300.0 - 8e-6 * 90000.0)).abs() < 1e-12);
    assert_eq!(m.density_at_temperature(300.0), m.density);
    // validation: empty table, bad range, Sutherland on a non-viscosity
    let mut bad = water.clone();
    bad["laws"] = json!({"viscosity": {"method": "table", "points": []}});
    assert!(execute(&mut s, "material.set", json!({"material": bad})).unwrap_err().message.contains("empty"));
    let mut bad = water.clone();
    bad["laws"] = json!({"density": {"method": "polynomial", "coefficients": [1000.0], "t_min": 400.0, "t_max": 300.0}});
    assert!(execute(&mut s, "material.set", json!({"material": bad})).unwrap_err().message.contains("range"));
    let mut bad = water;
    bad["laws"] = json!({"density": {"method": "sutherland", "temperature": 300.0, "constant": 110.0}});
    assert!(execute(&mut s, "material.set", json!({"material": bad})).is_err());
    // a case that carries a bad law (a hand-edited file) is told so by the check
    s.case.setup.materials.get_mut(0).unwrap().laws.viscosity = Some(fluidcraft_case::setup::PropertyLaw::Table { points: vec![] });
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(check["issues"].as_array().unwrap().iter().any(|i| i["rule"] == "material.property_law_invalid"), "{check}");
}

#[test]
fn old_materials_open_unchanged_and_write_no_laws() {
    let m: fluidcraft_case::setup::Material = serde_json::from_value(json!({"name": "Air", "density": 1.2, "viscosity": 1.8e-5, "sutherland": {"temperature": 288.15, "constant": 110.4}})).unwrap();
    assert!(m.laws.is_empty());
    assert!(serde_json::to_value(&m).unwrap().get("laws").is_none());
    // Sutherland's law behaves as before
    let g = m.viscosity_law();
    assert!((g.at(500.0) - 1.8e-5 * (500.0f64 / 288.15).powf(1.5) * (288.15 + 110.4) / (500.0 + 110.4)).abs() < 1e-18);
    assert_eq!(fluidcraft_case::setup::material("Air").unwrap().viscosity_law(), fluidcraft_case::gas::Viscosity::Sutherland { mu_ref: 1.789e-5, t_ref: 288.15, s: 110.4 });
}
