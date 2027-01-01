// SPDX-License-Identifier: AGPL-3.0-or-later
//! Preferred units through `execute`: `units.get` and `units.set` change what is shown (report
//! values, report.compute lines) and nothing that is stored; they are no undo step and no journal
//! entry; a case's own units are saved in it.

use fluidcraft_api::{execute, registry, Session};
use serde_json::{json, Value};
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
    // what was made to be shown before a change of units is out of date after it, and only then
    let was = t.revision();
    execute(&mut t, "units.set", json!({"scope": "case", "quantity": "speed", "unit": "kn"})).unwrap();
    assert_eq!(t.revision(), was, "it was knots already");
    execute(&mut t, "units.set", json!({"scope": "case", "quantity": "speed", "unit": "mph"})).unwrap();
    assert!(t.revision() > was);
    // reset takes the case's own away
    let r = execute(&mut t, "units.set", json!({"scope": "case", "reset": true})).unwrap().json;
    assert_eq!(r["in_force"], "user");
    assert!(t.case.units.is_none());
    std::fs::remove_dir_all(&dir).ok();
}

/// A ball that makes heat in a slow, viscous stream at 20 °C, run for 5 iterations on a coarse mesh.
fn warm_ball() -> (Session, std::path::PathBuf) {
    let (mut s, dir) = ball("warm");
    for (id, p) in [
        ("case.set", json!({"speed": 1.0, "nu": 0.01, "out": dir.join("out")})),
        ("mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 1.0, "prism_layers": 1}})),
        ("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})),
        ("solver.use_mesh", json!({"mesh": "Auto"})),
        ("physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})),
        ("energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}})),
        ("solid.add", json!({"solid": {"name": "Ball", "shape": {"type": "part", "part": "Part"}, "material": "Copper", "heat_source": {"type": "total", "value": 500.0}}})),
        ("report.add", json!({"report": {"name": "Hottest", "type": "volume", "statistic": "maximum", "field": "Temperature", "parts": ["Ball"]}})),
        ("object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}})),
        ("run.start", json!({})),
    ] {
        execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {e}"));
    }
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    (s, dir)
}

/// The ball's highest temperature everywhere it is told: by the report now, over the run's
/// iterations, in the run's state and its answer, and in the list of runs. Each with its unit.
fn told(s: &mut Session) -> Vec<(f64, String)> {
    let mut ask = |id: &str, p: Value| execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json;
    let of = |v: &Value, value: &str| (v[value].as_f64().unwrap_or_else(|| panic!("{v}")), v["unit"].as_str().unwrap_or_else(|| panic!("{v}")).to_string());
    // (an answer has it in words: "323.7 K")
    let said = |values: &Value| {
        let found = values.as_array().unwrap().iter().find(|v| v["report"] == "Hottest").unwrap_or_else(|| panic!("{values}"));
        let (number, unit) = found["value"].as_str().and_then(|v| v.split_once(' ')).unwrap_or_else(|| panic!("{found}"));
        (number.parse::<f64>().unwrap(), unit.to_string())
    };
    let now = of(&ask("report.compute", json!({"names": ["Hottest"]}))["reports"][0], "latest");
    let history = ask("report.history", json!({}));
    let columns = history["columns"].as_array().unwrap();
    let k = columns.iter().position(|c| c.as_str().unwrap().starts_with("Hottest [")).unwrap();
    let last = history["rows"].as_array().unwrap().last().unwrap()[k].as_f64().unwrap();
    let unit = columns[k].as_str().unwrap()["Hottest [".len()..].trim_end_matches(']').to_string();
    let state = ask("run.status", json!({}));
    let run = ask("results.list", json!({}))["runs"][0].clone();
    vec![now, (last, unit), of(&state["reports"]["Hottest"], "latest"), said(&state["answer"]["values"]), said(&run["answer"]["values"])]
}

#[test]
fn a_run_tells_its_temperatures_in_the_unit_you_prefer() {
    let _t = TURN.lock().unwrap_or_else(|e| e.into_inner());
    let _si = Si;
    let (mut s, dir) = warm_ball();
    let kelvin = told(&mut s);
    let k = kelvin[0].0;
    assert!(k > 293.2 && k < 5000.0, "{kelvin:?}");
    // each unit counts from its own zero
    let mut in_unit = |unit: &str, as_told: f64| {
        execute(&mut s, "units.set", json!({"quantity": "temperature", "unit": unit})).unwrap();
        for (value, u) in told(&mut s) {
            assert!(u == unit && (value - as_told).abs() < 1e-3 * as_told.abs(), "{value} {u}, not {as_told} {unit}");
        }
    };
    in_unit("K", k);
    in_unit("°C", k - 273.15);
    in_unit("°F", 1.8 * (k - 273.15) + 32.0);
    // but how far it is over the air, and that for each of the 500 W, are steps of the unit
    let over = execute(&mut s, "run.status", json!({})).unwrap().json["answer"]["over"].clone();
    let steps = 1.8 * (k - 293.15);
    let number = fluidcraft_api::report_table::number;
    assert_eq!(over, format!("{} °F over the flow that comes in ({} °F/W)", number(steps), number(steps / 500.0)));
    // the pictures are read in it as well, and an agent gets the values in kelvin with that said
    let shape = json!({"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0]});
    let scene = |scale: Value| json!({"name": "Warm", "type": "field", "displayers": [{"name": "Plane", "shape": shape, "color": {"type": "field", "field": {"name": "Temperature"}, "scale": scale}}]});
    let bar = |s: &mut Session, command: &str, p: Value| {
        execute(s, command, p).unwrap_or_else(|e| panic!("{command}: {e}"));
        let shown = execute(s, "scene.render", json!({"scene": "Warm", "width": 160, "height": 120})).unwrap().json;
        shown["colour_scales"][0].clone()
    };
    let b = bar(&mut s, "scene.add", json!({"scene": scene(json!({}))}));
    assert_eq!((b["bar_in"].as_str(), b["unit"].as_str()), (Some("°F"), Some("K")), "{b}");
    assert!(b["min"].as_f64().unwrap() > 250.0 && (b["max"].as_f64().unwrap() - k).abs() < 1.0, "in kelvin: {b}, the ball {k}");
    let c = bar(&mut s, "object.set", json!({"kind": "scene", "name": "Warm", "object": scene(json!({"unit": "°C"}))}));
    assert_eq!((&c["bar_in"], &c["min"], &c["max"]), (&json!("°C"), &b["min"], &b["max"]));
    // a report with a unit of its own keeps it
    execute(&mut s, "object.patch", json!({"kind": "report", "name": "Hottest", "path": "/display_unit", "value": "°C"})).unwrap();
    assert_eq!(told(&mut s)[0].1, "°C");
    std::fs::remove_dir_all(&dir).ok();
}

/// A study keeps its values as the case keeps them, and tells them in the units you prefer: those of
/// a run made before you picked one, of one made since, and all of them again when you pick another.
#[test]
fn a_study_is_told_in_the_units_you_prefer() {
    let _t = TURN.lock().unwrap_or_else(|e| e.into_inner());
    let _si = Si;
    let (mut s, dir) = warm_ball();
    let k = told(&mut s)[0].0;
    let mut ask = |id: &str, p: Value| execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json;
    let hottest = |st: &Value| -> Vec<(f64, String)> {
        let of = |o: &Value| (o["goals"]["Hottest"].as_f64().unwrap_or_else(|| panic!("{o}")), st["units"]["Hottest"].as_str().unwrap().to_string());
        st["outcomes"].as_array().unwrap().iter().map(of).collect()
    };
    let words = |st: &Value| -> Vec<String> { st["outcomes"].as_array().unwrap().iter().map(|o| o["in_words"].as_str().unwrap().to_string()).collect() };

    ask("units.set", json!({"preset": "SI (mm, km/h, °C, kN)"}));
    // (a command takes its numbers in SI units, whatever you prefer)
    let p = json!({"parameters": [{"key": "speed", "values": [1.0, 2.0]}]});
    let plan = ask("study.plan", p.clone());
    assert_eq!((&plan["variants"][0]["already_run"], &plan["variants"][1]["in_words"]), (&json!(1), &json!("Inlet speed 7.2 km/h")), "{plan}");
    ask("study.start", p);
    let st = (0..60).map(|_| ask("study.status", json!({"wait_s": 5}))).find(|st| st["state"] != "running").expect("the study ends");
    assert_eq!(words(&st), ["Inlet speed 3.6 km/h", "Inlet speed 7.2 km/h"], "{st}");
    assert_eq!((&st["parameters"][0]["unit"], &st["parameters"][0]["values"]), (&json!("m/s"), &json!([1.0, 2.0])), "{st}");
    let celsius = hottest(&st);
    assert!(celsius.iter().all(|c| c.1 == "°C") && (celsius[0].0 - (k - 273.15)).abs() < 1e-6 && celsius[1].0 < celsius[0].0, "{celsius:?}, the case's own {k} K");
    // what the run was made with stands with it
    assert_eq!(ask("results.list", json!({}))["runs"][1]["variant"], "Inlet speed 7.2 km/h");

    ask("units.set", json!({"preset": "SI"}));
    let st = ask("study.status", json!({}));
    assert_eq!(words(&st), ["Inlet speed 1 m/s", "Inlet speed 2 m/s"], "{st}");
    let kelvin = hottest(&st);
    assert!(kelvin.iter().zip(&celsius).all(|(k, c)| k.1 == "K" && (k.0 - 273.15 - c.0).abs() < 1e-6), "{kelvin:?}, {celsius:?}");
    std::fs::remove_dir_all(&dir).ok();
}
