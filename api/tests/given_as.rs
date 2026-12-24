// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Given as: Table" (UX-28) and profiles from tables (TAB-03) through the commands: a velocity
//! inlet's speed and a temperature wall's temperature that follow a case table in time, a
//! velocity, temperature and turbulence profile read from a table's columns, what is refused and
//! why, how a number, an expression and a table replace one another, undo, and old case files.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::{BoundaryKind, ThermalBc};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn refused(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).err().unwrap_or_else(|| panic!("{id} should be refused")).to_string()
}

fn inlet(s: &Session) -> fluidcraft_case::setup::Boundary {
    s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().clone()
}

fn speed(s: &Session) -> f64 {
    match inlet(s).kind {
        BoundaryKind::Inlet { speed, .. } => speed,
        other => panic!("{other:?}"),
    }
}

fn csv(name: &str, text: &str) -> String {
    let dir = std::env::temp_dir().join(format!("fluidcraft-given-as-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // a file of its own for each call: tests run side by side
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let path = dir.join(format!("{name}{}.csv", N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)));
    std::fs::write(&path, text).unwrap();
    path.to_string_lossy().into_owned()
}

/// A session with the table "Ramp" (time in s, speed in m/s) and a heated wall.
fn session() -> Session {
    let mut s = Session::default();
    ok(&mut s, "table.import", json!({"path": csv("ramp", "t [s],U [m/s],T [°C]\n0,5,20\n2,15,60\n4,15,60\n"), "name": "Ramp"}));
    s
}

fn table_of(t: &str, time: &str, value: &str) -> Value {
    json!({"name": t, "time": time, "value": value})
}

#[test]
fn a_velocity_inlets_speed_follows_a_table_and_undo_takes_it_back() {
    let mut s = session();
    let before = speed(&s);
    let out = ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    assert_eq!(out["node"], "regions/Tunnel/Inlet", "{out}");
    // the number shows the table's value at time 0, the steady run's
    assert_eq!(speed(&s), 5.0);
    assert_eq!(inlet(&s).tables.speed.as_ref().unwrap().name, "Ramp");
    // the saved case keeps the table's name and columns, not its numbers, and reads them again
    let text = s.case.to_toml().unwrap();
    assert!(text.contains("[regions.boundaries.tables.speed]") || text.contains("tables.speed"), "{text}");
    let back = fluidcraft::case::Case::from_toml(&text).unwrap();
    let t = back.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().tables.speed.clone().unwrap();
    assert_eq!((t.name.as_str(), t.time.as_str(), t.value.as_str()), ("Ramp", "t", "U"));
    // the undo label says what it takes back, and it is one step
    let undone = ok(&mut s, "case.undo", json!({}));
    assert!(undone["undone"].as_str().unwrap().contains("Inlet"), "{undone}");
    assert!(inlet(&s).tables.speed.is_none());
    assert_eq!(speed(&s), before);
    ok(&mut s, "case.redo", json!({}));
    assert_eq!(speed(&s), 5.0);
    // "Number" again: the table goes, the number stays
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": null}));
    assert!(inlet(&s).tables.speed.is_none());
    assert_eq!(speed(&s), 5.0);
}

#[test]
fn the_commands_take_the_table_in_place_of_the_number() {
    let mut s = session();
    // boundary.set: speed as {"table": ...}, the rest of the kind as it is; one undo step
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": {"table": table_of("Ramp", "t", "U")}, "direction": [0.0, 1.0, 0.0]}}));
    assert_eq!(speed(&s), 5.0);
    assert!(matches!(inlet(&s).kind, BoundaryKind::Inlet { direction, .. } if direction == [0.0, 1.0, 0.0]));
    assert_eq!(inlet(&s).tables.speed.as_ref().unwrap().value, "U");
    ok(&mut s, "case.undo", json!({}));
    assert!(inlet(&s).tables.speed.is_none());
    assert!(matches!(inlet(&s).kind, BoundaryKind::Inlet { direction, .. } if direction == [1.0, 0.0, 0.0]), "one undo step takes both back");
    // boundary.thermal: the temperature as {"table": ...} (the column is in °C: 20 °C is 293.15 K)
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Outlet", "thermal": {"type": "temperature", "value": 300.0}}));
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Outlet", "thermal": {"type": "temperature", "value": {"table": table_of("Ramp", "t", "T")}}}));
    let outlet = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Outlet").unwrap().clone();
    assert!(matches!(outlet.thermal, Some(ThermalBc::Temperature { value }) if (value - 293.15).abs() < 1e-9), "{:?}", outlet.thermal);
    assert_eq!(outlet.tables.temperature.as_ref().unwrap().name, "Ramp");
}

#[test]
fn a_number_an_expression_and_a_table_replace_one_another() {
    let mut s = session();
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    // a number of your own replaces the table; the one the table has stays with it
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 5.0, "direction": [1.0, 0.0, 0.0]}}));
    assert!(inlet(&s).tables.speed.is_some(), "the number the table has at time 0 keeps it");
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 8.0, "direction": [1.0, 0.0, 0.0]}}));
    assert!(inlet(&s).tables.speed.is_none());
    assert_eq!(speed(&s), 8.0);
    // an expression replaces the table, and a table the expression
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    ok(&mut s, "parameter.add", json!({"name": "U_inf", "value": "9 m/s"}));
    ok(&mut s, "value.bind", json!({"node": "regions/Tunnel/Inlet", "field": "speed", "expression": "${U_inf}"}));
    assert!(inlet(&s).tables.speed.is_none(), "the expression took the table off");
    assert_eq!(s.case.bindings.len(), 1);
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    assert!(s.case.bindings.is_empty(), "the table took the expression off");
    assert_eq!(speed(&s), 5.0);
    // a different type of boundary has no speed table
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "outlet"}));
    assert!(inlet(&s).tables.speed.is_none());
}

#[test]
fn what_cannot_follow_a_table_is_refused_with_the_reason() {
    let mut s = session();
    let t = |tbl: &str, time: &str, value: &str| json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of(tbl, time, value)});
    let e = refused(&mut s, "boundary.table", t("Nope", "t", "U"));
    assert!(e.contains("no table \"Nope\""), "{e}");
    let e = refused(&mut s, "boundary.table", t("Ramp", "t", "Speed"));
    assert!(e.contains("no column \"Speed\"") && e.contains("t, U, T"), "{e}");
    let e = refused(&mut s, "boundary.table", t("Ramp", "U", "T"));
    assert!(e.contains("the time"), "a speed column is no time: {e}");
    let e = refused(&mut s, "boundary.table", t("Ramp", "t", "T"));
    assert!(e.contains("the speed") && e.contains("°C"), "a temperature is no speed: {e}");
    let e = refused(&mut s, "boundary.table", t("Ramp", "", "U"));
    assert!(e.contains("pick the time column"), "{e}");
    // a table without rows (an extracted table until it is extracted)
    ok(&mut s, "table.add", json!({"table": {"name": "Empty", "extract": {"parts": ["Inlet"], "fields": [{"name": "Pressure"}]}}}));
    let e = refused(&mut s, "boundary.table", t("Empty", "t", "U"));
    assert!(e.contains("no column") || e.contains("no rows"), "{e}");
    // not an inlet; a wall without a given temperature
    let speed = json!({"table": {"name": "Ramp", "tiem": "t", "value": "U"}});
    let e = refused(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0]}}));
    assert!(e.contains("a value given as a table: unknown field `tiem` (did you mean `time`?)"), "{e}");
    let e = refused(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Outlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    assert!(e.contains("not a velocity inlet"), "{e}");
    let e = refused(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Outlet", "quantity": "temperature", "table": table_of("Ramp", "t", "T")}));
    assert!(e.contains("no given temperature"), "{e}");
    // a negative speed
    ok(&mut s, "table.import", json!({"path": csv("neg", "t,U\n0,1\n1,-2\n"), "name": "Neg"}));
    let e = refused(&mut s, "boundary.table", t("Neg", "t", "U"));
    assert!(e.contains("negative"), "{e}");
    // nothing changed
    assert!(inlet(&s).tables.speed.is_none());
}

#[test]
fn a_steady_run_says_it_takes_the_value_at_time_zero() {
    let mut s = session();
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    let steady = s.case.check();
    let note = steady.iter().find(|i| i.message.contains("steady")).expect("a steady run says so");
    assert!(note.message.contains("value at time 0") && note.message.contains("Ramp"), "{}", note.message);
    // a run in time follows the table: no note
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "transient"}));
    let rule = |s: &Session| s.case.issues().into_iter().map(|i| i.rule).collect::<Vec<_>>();
    assert!(!rule(&s).contains(&"boundary.table_steady".to_string()), "{:?}", rule(&s));
    // a table that goes away is an error naming it
    ok(&mut s, "object.delete", json!({"kind": "table", "name": "Ramp"}));
    let gone = s.case.check();
    assert!(gone.iter().any(|i| i.error && i.message.contains("Ramp")), "{gone:?}");
}

#[test]
fn a_profile_takes_the_columns_of_a_table() {
    let mut s = Session::default();
    ok(&mut s, "table.import", json!({"path": csv("outlet", "X [m],Y [m],Z [m],Ux [m/s],Uy [m/s],Uz [m/s],T [K],I\n0,0,0,1,0,0,300,0.01\n0,1,0,2,0,0,310,0.02\n"), "name": "Outlet"}));
    let cols = |value: Value| json!({"name": "Outlet", "x": "X", "y": "Y", "z": "Z", "value": value});
    // the velocity of the inlet, with the profile's own method
    ok(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": cols(json!(["Ux", "Uy", "Uz"])), "method": "nearest"}}));
    let p = inlet(&s).profile.unwrap();
    assert!(p.file.as_os_str().is_empty() && p.table.is_some());
    // refused: a missing column, a table without rows, two sources, the wrong number of columns
    let e = refused(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": cols(json!(["Ux", "Uy", "Wz"]))}}));
    assert!(e.contains("no column \"Wz\""), "{e}");
    let e = refused(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": cols(json!(["Ux"]))}}));
    assert!(e.contains("3 value column"), "{e}");
    let e = refused(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"file": "a.csv", "table": cols(json!(["Ux", "Uy", "Uz"]))}}));
    assert!(e.contains("not both"), "{e}");
    ok(&mut s, "table.add", json!({"table": {"name": "Faces", "extract": {"parts": ["Outlet"], "fields": [{"name": "Pressure"}]}}}));
    let e = refused(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": {"name": "Faces", "x": "X", "y": "Y", "z": "Z", "value": ["a", "b", "c"]}}}));
    assert!(e.contains("no column") || e.contains("no rows"), "{e}");
    // a speed in time and a profile exclude each other
    ok(&mut s, "table.import", json!({"path": csv("ramp2", "t,U\n0,1\n1,2\n"), "name": "Ramp"}));
    let e = refused(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    assert!(e.contains("takes its velocity from a profile"), "{e}");
    // the temperature of a wall and the turbulence of the inlet
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Outlet", "thermal": {"type": "temperature", "value": 300.0}}));
    ok(&mut s, "boundary.temperature_profile", json!({"region": "Tunnel", "name": "Outlet", "profile": {"table": cols(json!(["T"]))}}));
    assert!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Outlet").unwrap().tables.temperature_profile.is_some());
    let e = refused(&mut s, "boundary.temperature_profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": cols(json!(["T"]))}}));
    assert!(e.contains("no given temperature"), "{e}");
    ok(&mut s, "boundary.turbulence_profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": cols(json!(["I"]))}}));
    assert!(inlet(&s).tables.turbulence_profile.is_some());
    let e = refused(&mut s, "boundary.turbulence_profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": cols(json!(["I", "T", "Ux"]))}}));
    assert!(e.contains("1 or 2 value column"), "{e}");
    // removing them gives back the boundary's own values; the case file keeps the columns
    let text = s.case.to_toml().unwrap();
    let back = fluidcraft::case::Case::from_toml(&text).unwrap();
    let (a, b) = (back.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().tables.turbulence_profile.clone().unwrap(), inlet(&s).tables.turbulence_profile.unwrap());
    assert_eq!((a.table.name, a.table.value, a.second), (b.table.name, b.table.value, b.second));
    ok(&mut s, "boundary.turbulence_profile", json!({"region": "Tunnel", "name": "Inlet", "profile": null}));
    assert!(inlet(&s).tables.turbulence_profile.is_none());
}

#[test]
fn a_run_reads_the_tables_and_a_renamed_or_deleted_table_is_noticed() {
    let mut s = session();
    ok(&mut s, "boundary.table", json!({"region": "Tunnel", "name": "Inlet", "quantity": "speed", "table": table_of("Ramp", "t", "U")}));
    let mut case = s.case.clone();
    case.bake_tables().unwrap();
    let t = case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().tables.speed.clone().unwrap();
    assert_eq!((t.at(0.0), t.at(1.0), t.at(3.0), t.at(99.0)), (Some(5.0), Some(10.0), Some(15.0), Some(15.0)));
    // a table renamed: the inlet follows it under its new name
    ok(&mut s, "object.rename", json!({"kind": "table", "name": "Ramp", "new_name": "Ramp 2"}));
    assert_eq!(inlet(&s).tables.speed.as_ref().unwrap().name, "Ramp 2");
    // the table's column removed from the case (a reload without it): the boundary says so
    let i = s.case.tables.find("Ramp 2").unwrap();
    s.case.tables.get_mut(i).unwrap().columns.truncate(1);
    let e = s.case.bake_tables().unwrap_err();
    assert!(e.contains("Inlet") && e.contains("no column"), "{e}");
}

#[test]
fn old_case_files_open_and_the_commands_are_listed() {
    // a case saved before tables: a boundary without them
    let s = Session::default();
    let text = s.case.to_toml().unwrap();
    assert!(!text.contains("tables."), "a case without tables writes none");
    let back = fluidcraft::case::Case::from_toml(&text).unwrap();
    assert!(back.setup.regions.get(0).unwrap().boundaries.iter().all(|b| b.tables.is_empty()));
    // an inlet profile file from before: no table
    let old = r#"{"file": "inlet.csv", "method": "nearest"}"#;
    let p: fluidcraft_case::profile::InletProfile = serde_json::from_str(old).unwrap();
    assert!(p.table.is_none());
    let ids: Vec<&str> = fluidcraft_api::commands::registry().iter().map(|c| c.id).collect();
    for id in ["boundary.table", "boundary.temperature_profile", "boundary.turbulence_profile", "boundary.profile"] {
        assert!(ids.contains(&id), "{id}");
    }
    let g = fluidcraft_api::glossary::lookup("Given as");
    assert!(g.is_some());
}
