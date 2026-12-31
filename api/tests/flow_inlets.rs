// SPDX-License-Identifier: AGPL-3.0-or-later
//! Inlets by flow rate, by total pressure and by a profile file (SET-28, SET-29, SET-39)
//! through the commands: the boundary types, their checks, the lattice solver's refusal, a
//! profile file kept relative to the case file, and the glossary.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::BoundaryKind;
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn kind(s: &Session, name: &str) -> BoundaryKind {
    s.case.setup.regions.get(0).unwrap().boundaries.by_name(name).unwrap().kind.clone()
}

fn issue(s: &Session, rule: &str) -> Option<fluidcraft_case::issue::Issue> {
    s.case.issues().into_iter().find(|i| i.rule == rule)
}

fn dir(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fc_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn a_boundary_becomes_a_flow_rate_or_total_pressure_inlet_and_back() {
    let mut s = Session::default();
    let set_type = |s: &mut Session, t: &str| ok(s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": t}));
    let out = set_type(&mut s, "mass_flow_inlet");
    assert_eq!(kind(&s, "Inlet"), BoundaryKind::MassFlowInlet { mass_flow_rate: 0.1, direction: None });
    assert!(out["changes"][0]["field"].as_str().unwrap().contains("Mass flow"), "{out}");
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "mass_flow_inlet", "mass_flow_rate": 2.5, "direction": [0.0, 1.0, 0.0]}}));
    assert_eq!(kind(&s, "Inlet"), BoundaryKind::MassFlowInlet { mass_flow_rate: 2.5, direction: Some([0.0, 1.0, 0.0]) });
    // the values come back when it is a mass flow inlet again
    set_type(&mut s, "volume_flow_inlet");
    assert_eq!(kind(&s, "Inlet"), BoundaryKind::VolumeFlowInlet { volume_flow_rate: 0.001, direction: None });
    set_type(&mut s, "total_pressure_inlet");
    assert_eq!(kind(&s, "Inlet"), BoundaryKind::TotalPressureInlet { total_pressure: 100.0, direction: None, temperature: None });
    set_type(&mut s, "mass_flow_inlet");
    assert_eq!(kind(&s, "Inlet"), BoundaryKind::MassFlowInlet { mass_flow_rate: 2.5, direction: Some([0.0, 1.0, 0.0]) });
    // the saved case says it plainly, and reads it again
    let text = s.case.to_toml().unwrap();
    assert!(text.contains("mass_flow_inlet") && text.contains("mass_flow_rate = 2.5"), "{text}");
    let back = fluidcraft::case::Case::from_toml(&text).unwrap();
    assert_eq!(back.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind, kind(&s, "Inlet"));
    // undo, step by step
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(kind(&s, "Inlet"), BoundaryKind::TotalPressureInlet { total_pressure: 100.0, direction: None, temperature: None });
    // the type is named in the journal and the node menu offers it
    let menu = ok(&mut s, "node.actions", json!({"path": "regions/Tunnel/Inlet"}));
    assert!(menu.to_string().contains("Total-pressure inlet"), "{menu}");
}

/// The pressure drop of a pipe with a given flow rate had no value: the report found no inlets.
#[test]
fn a_pressure_drop_starts_at_every_kind_of_inlet() {
    let mut s = Session::default();
    ok(&mut s, "report.add", json!({"report": {"name": "Drop", "type": "pressure_drop"}}));
    let sides = |s: &Session| s.case.pressure_drop_sides(&[], &[]);
    let whole = (vec!["Inlet".to_string()], vec!["Outlet".to_string()]);
    for t in ["inlet", "mass_flow_inlet", "volume_flow_inlet", "total_pressure_inlet"] {
        ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": t}));
        assert_eq!(sides(&s), whole, "{t}");
        assert!(issue(&s, "report.no_parts").is_none(), "{t}");
    }
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Outlet", "type": "outflow"}));
    assert_eq!(sides(&s), whole);
}

#[test]
fn the_checks_catch_a_flow_rate_that_is_not_above_zero_and_a_zero_direction() {
    let mut s = Session::default();
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "mass_flow_inlet", "mass_flow_rate": 0.0}}));
    assert!(issue(&s, "boundary.flow_rate").unwrap().message.contains("mass flow rate"));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "volume_flow_inlet", "volume_flow_rate": 0.002, "direction": [0.0, 0.0, 0.0]}}));
    assert!(issue(&s, "boundary.flow_rate").is_none());
    assert!(issue(&s, "boundary.flow_direction").is_some());
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "total_pressure_inlet", "total_pressure": 50.0, "temperature": -5.0}}));
    assert!(issue(&s, "boundary.total_pressure").unwrap().message.contains("above 0 K"));
}

#[test]
fn the_lattice_solver_says_it_has_no_flow_rate_or_total_pressure_inlet() {
    let mut s = Session::default();
    for t in ["mass_flow_inlet", "volume_flow_inlet", "total_pressure_inlet"] {
        ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": t}));
        let problems = fluidcraft::model::lbm_boundary_problems(s.case.setup.regions.get(0).unwrap());
        let p = problems.iter().find(|p| p.0 == "Inlet").unwrap_or_else(|| panic!("{t}: {problems:?}"));
        assert!(p.2 && p.1.contains("needs the finite-volume solver"), "{t}: {p:?}");
    }
}

/// The turbulence of an inlet with a flow rate or a total pressure, or of a free stream, can be given,
/// and stays: over the next change of the case, and in its file.
#[test]
fn an_inlet_without_a_speed_of_its_own_keeps_its_turbulence() {
    let mut s = Session::default();
    let node = "regions/Tunnel/Inlet/turbulence";
    let value = |s: &mut Session, field: &str| ok(s, "value.explain", json!({"node": node, "field": field}));
    for t in ["mass_flow_inlet", "volume_flow_inlet", "total_pressure_inlet", "free_stream"] {
        ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": t}));
        for field in ["intensity", "length_scale"] {
            ok(&mut s, "value.reset", json!({"node": node, "field": field}));
        }
        // FluidCraft's own: 1 % and ν_t/ν = 10; the size of its eddies is for the run to find
        assert_eq!((value(&mut s, "intensity")["value"].as_f64(), value(&mut s, "viscosity_ratio")["value"].as_f64()), (Some(0.01), Some(10.0)), "{t}");
        let size = value(&mut s, "length_scale");
        assert!(size["value"].as_f64() == Some(0.0) && size["explain"].as_str().unwrap().contains("which the run finds"), "{t}: {size}");
        // a file of an older version has none of it there, and is the same case: its runs and studies are of this one
        let text = s.case.to_toml().unwrap();
        let mut older: toml::Table = toml::from_str(&text).unwrap();
        let inlet = older["setup"]["regions"][0]["boundaries"].as_array_mut().unwrap().iter_mut().find(|b| b["name"].as_str() == Some("Inlet")).unwrap();
        assert!(inlet.as_table_mut().unwrap().remove("turbulence").is_some(), "{t}: {text}");
        let mut older = fluidcraft::case::Case::from_toml(&toml::to_string(&older).unwrap()).unwrap();
        older.sync_setup();
        assert_eq!(older.setup.regions, s.case.setup.regions, "{t}");
        // given: it stays, and nothing is wrong with it
        ok(&mut s, "value.set", json!({"node": node, "field": "intensity", "value": 0.05}));
        ok(&mut s, "value.set", json!({"node": node, "field": "length_scale", "value": "2 cm"}));
        ok(&mut s, "case.set", json!({"flow_throughs": 3.0}));
        assert_eq!((value(&mut s, "intensity")["value"].as_f64(), value(&mut s, "length_scale")["value"].as_f64()), (Some(0.05), Some(0.02)), "{t}");
        assert!(issue(&s, "boundary.turbulence_intensity").is_none() && issue(&s, "boundary.turbulence_scale").is_none(), "{t}");
        let mut back = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
        back.sync_setup();
        assert_eq!(back.setup.regions, s.case.setup.regions, "{t}");
    }
}

#[test]
fn an_inlet_profile_is_checked_kept_relative_and_resolved_on_opening() {
    let d = dir("profile");
    let csv = d.join("inlet.csv");
    let mut s = Session::default();
    let file = d.join("tunnel.toml");
    ok(&mut s, "case.save", json!({"path": file}));
    // a file that is not there: a clear error before any run
    ok(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"file": "inlet.csv"}}));
    let e = issue(&s, "boundary.profile_file").expect("a missing file is an error");
    assert!(e.message.contains("cannot read") && e.message.contains("inlet.csv"), "{}", e.message);
    // a file with the wrong columns
    std::fs::write(&csv, "x,y,z,u,v\n0,0,0,1,0\n").unwrap();
    assert!(issue(&s, "boundary.profile_file").unwrap().message.contains("\"w\""));
    // a good one
    std::fs::write(&csv, "x,y,z,u,v,w\n0,0,0,1,0,0\n0,1,0,2,0,0\n").unwrap();
    assert!(issue(&s, "boundary.profile_file").is_none());
    // taken from the case file's folder
    let b = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().profile.clone().unwrap();
    assert_eq!(b(&s).file, d.join("inlet.csv"));
    // saved relative to the case file, read absolute again
    ok(&mut s, "case.save", json!({"path": file}));
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains("file = \"inlet.csv\""), "{text}");
    let mut t = Session::default();
    ok(&mut t, "case.open", json!({"path": file}));
    assert_eq!(t.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().profile.as_ref().unwrap().file, d.join("inlet.csv"));
    // a profile belongs on a velocity inlet and not with a wind profile
    ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": null}));
    assert!(execute(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.03}})).is_err());
    ok(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": null}));
    assert!(execute(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Outlet", "profile": {"file": "inlet.csv"}})).is_err());
    // changing the boundary's type drops the profile
    ok(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"file": csv, "method": "nearest"}}));
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "mass_flow_inlet"}));
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().profile.is_none());
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn an_old_case_without_the_new_settings_opens_as_before() {
    let s = Session::default();
    let text = s.case.to_toml().unwrap();
    assert!(!text.contains("profile") && !text.contains("mass_flow_rate"), "{text}");
    let back = fluidcraft::case::Case::from_toml(&text).unwrap();
    assert_eq!(back.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().profile, None);
}

#[test]
fn the_new_words_are_in_the_glossary_with_the_names_of_the_other_programs() {
    for (word, star, fluent) in [("Mass flow inlet", "Mass Flow Inlet", "mass-flow-inlet"), ("Total-pressure inlet", "Stagnation Inlet", "pressure-inlet"), ("Stagnation inlet", "Stagnation Inlet", "pressure-inlet"), ("Profile", "Table", "Profiles")] {
        let t = fluidcraft_api::glossary::lookup(word).unwrap_or_else(|| panic!("{word}"));
        let tip = fluidcraft_api::glossary::tooltip(t);
        assert!(tip.contains(star) && tip.contains(fluent), "{word}: {tip}");
    }
}

#[test]
fn the_commands_are_listed_with_schemas() {
    let c = fluidcraft_api::commands::registry().iter().find(|c| c.id == "boundary.profile").expect("boundary.profile is a command");
    assert!(c.summary.contains("CSV"), "{}", c.summary);
    assert!(c.input_schema().to_string().contains("method"), "{}", c.input_schema());
    let t = fluidcraft_api::commands::registry().iter().find(|c| c.id == "boundary.type").unwrap();
    for id in ["mass_flow_inlet", "volume_flow_inlet", "total_pressure_inlet"] {
        assert!(t.input_schema().to_string().contains(id), "{id} in boundary.type's schema");
    }
}
