// SPDX-License-Identifier: AGPL-3.0-or-later
//! Preferred units through `execute`: `units.get` and `units.set` change what is shown (report
//! values, report.compute lines) and nothing that is stored; they are no undo step and no journal
//! entry; a case's own units are saved in it.

use fluidcraft_api::{execute, registry, Session};
use serde_json::json;
use std::sync::Mutex;

/// The preferred units are the process's: tests that set them take turns, and put SI back.
static TURN: Mutex<()> = Mutex::new(());

struct Si;
impl Drop for Si {
    fn drop(&mut self) {
        fluidcraft_case::units::set_user(Default::default());
        fluidcraft_case::units::set_case_override(None);
    }
}

fn ball(tag: &str) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-units-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Frontal area X", "type": "frontal_area", "normal": [1.0, 0.0, 0.0]}})).unwrap();
    (s, dir)
}

fn area(s: &mut Session) -> (f64, String) {
    let c = execute(s, "report.compute", json!({"names": ["Frontal area X"]})).unwrap().json;
    let r = &c["reports"][0];
    (r["latest"].as_f64().unwrap(), r["unit"].as_str().unwrap().to_string())
}

#[test]
fn the_commands_are_listed_with_schemas() {
    for (id, read_only) in [("units.get", true), ("units.set", false)] {
        let c = registry().iter().find(|c| c.id == id).unwrap_or_else(|| panic!("{id} missing"));
        assert_eq!(c.read_only, read_only);
        assert_eq!(c.input_schema()["type"], "object");
        assert!(c.summary.contains("unit"), "{}", c.summary);
    }
    let set = registry().iter().find(|c| c.id == "units.set").unwrap().input_schema().to_string();
    for p in ["preset", "quantity", "unit", "scope", "reset"] {
        assert!(set.contains(&format!("\"{p}\"")), "{p} in {set}");
    }
}

#[test]
fn a_preset_or_a_unit_changes_what_is_shown_not_what_is_stored() {
    let _t = TURN.lock().unwrap_or_else(|e| e.into_inner());
    let _si = Si;
    let (mut s, dir) = ball("shown");
    let g = execute(&mut s, "units.get", json!({})).unwrap().json;
    assert_eq!(g["preset"], "SI");
    assert_eq!(g["in_force"], "user");
    let speed = g["quantities"].as_array().unwrap().iter().find(|q| q["quantity"] == "speed").unwrap().clone();
    assert_eq!(speed["shown_in"], "m/s");
    assert_eq!(speed["example"], "1 m/s = 1 m/s");
    let (si, unit) = area(&mut s);
    assert_eq!(unit, "m²");

    let before = s.case.clone();
    let steps = s.history.undo_steps();
    let entries = s.history.entries().len();
    let r = execute(&mut s, "units.set", json!({"preset": "US (ft, kn, °F, lbf, psi)"})).unwrap().json;
    assert_eq!(r["preset"], "US (ft, kn, °F, lbf, psi)");
    let speed = r["quantities"].as_array().unwrap().iter().find(|q| q["quantity"] == "speed").unwrap().clone();
    assert_eq!(speed["unit"], "kn");
    assert_eq!(speed["example"], "1 m/s = 1.944 kn");
    // no undo step, no journal entry, the case is as it was
    assert_eq!(s.history.undo_steps(), steps);
    assert_eq!(s.history.entries().len(), entries);
    assert_eq!(s.case, before);
    // report values show in ft²; the area in SI is what it was
    let (ft2, unit) = area(&mut s);
    assert_eq!(unit, "ft²");
    assert!((ft2 * 0.3048 * 0.3048 - si).abs() < 1e-9 * si, "{ft2} ft² vs {si} m²");
    let c = execute(&mut s, "report.compute", json!({"names": ["Frontal area X"]})).unwrap().json;
    assert!(c["lines"][0].as_str().unwrap().contains(" ft² "), "{c}");

    // one kind at a time, and "default" takes it away
    execute(&mut s, "units.set", json!({"preset": "SI"})).unwrap();
    execute(&mut s, "units.set", json!({"quantity": "areas", "unit": "cm2"})).unwrap();
    let (cm2, unit) = area(&mut s);
    assert_eq!(unit, "cm²");
    assert!((cm2 / 1e4 - si).abs() < 1e-9 * si);
    let g = execute(&mut s, "units.get", json!({})).unwrap().json;
    assert_eq!(g["preset"], "Custom");
    execute(&mut s, "units.set", json!({"quantity": "area", "unit": "default"})).unwrap();
    assert_eq!(area(&mut s), (si, "m²".into()));
    assert_eq!(execute(&mut s, "units.get", json!({})).unwrap().json["preset"], "SI");

    // a report's own display unit wins
    let mut o = execute(&mut s, "object.get", json!({"kind": "report", "name": "Frontal area X"})).unwrap().json["object"].clone();
    o["display_unit"] = json!("mm²");
    execute(&mut s, "object.set", json!({"kind": "report", "name": "Frontal area X", "object": o})).unwrap();
    execute(&mut s, "units.set", json!({"preset": "US"})).unwrap();
    assert_eq!(area(&mut s).1, "mm²");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn bad_units_are_refused_with_the_choices() {
    let _t = TURN.lock().unwrap_or_else(|e| e.into_inner());
    let _si = Si;
    let mut s = Session::default();
    let e = execute(&mut s, "units.set", json!({"quantity": "speed", "unit": "N"})).unwrap_err();
    assert_eq!(e.code, "bad_params");
    assert!(e.message.contains("m/s, km/h, kn, mph"), "{e}");
    let e = execute(&mut s, "units.set", json!({"quantity": "colour", "unit": "red"})).unwrap_err();
    assert!(e.message.contains("length, speed"), "{e}");
    assert!(execute(&mut s, "units.set", json!({"preset": "metric"})).unwrap_err().message.contains("SI (mm, km/h"));
    assert!(execute(&mut s, "units.set", json!({"quantity": "speed"})).is_err(), "a unit goes with it");
    assert!(execute(&mut s, "units.set", json!({})).is_err(), "something to set");
    assert!(execute(&mut s, "units.set", json!({"preset": "SI", "scope": "room"})).is_err());
    assert_eq!(fluidcraft_case::units::user(), Default::default(), "nothing changed");
}

#[test]
fn a_case_keeps_its_own_units() {
    let _t = TURN.lock().unwrap_or_else(|e| e.into_inner());
    let _si = Si;
    let (mut s, dir) = ball("case");
    let steps = s.history.undo_steps();
    execute(&mut s, "units.set", json!({"preset": "SI (mm, km/h, °C, kN)"})).unwrap();
    let r = execute(&mut s, "units.set", json!({"scope": "case", "quantity": "speed", "unit": "kn"})).unwrap().json;
    assert_eq!(r["in_force"], "case");
    assert_eq!(r["user"]["preset"], "SI (mm, km/h, °C, kN)");
    assert_eq!(r["case"]["by_quantity"]["speed"], "kn");
    assert_eq!(s.history.undo_steps(), steps, "not an undo step");
    // saved in the case, and a new session that opens it shows its author's units
    let file = dir.join("c.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains("[units"), "{text}");
    fluidcraft_case::units::set_case_override(None);
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    let g = execute(&mut t, "units.get", json!({})).unwrap().json;
    assert_eq!(g["in_force"], "case", "{g}");
    // and the stored speed is still SI
    assert_eq!(t.case.tunnel.speed, s.case.tunnel.speed);
    // reset takes the case's own away
    let r = execute(&mut t, "units.set", json!({"scope": "case", "reset": true})).unwrap().json;
    assert_eq!(r["in_force"], "user");
    assert!(t.case.units.is_none());
    std::fs::remove_dir_all(&dir).ok();
}
