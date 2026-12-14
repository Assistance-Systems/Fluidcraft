//! SET-32 thermal walls (convection to surroundings, thin wall) and SET-22 reference pressure,
//! through the command layer that Studio, the CLI and the MCP server share.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::{EquationOfState, ThermalBc, ThinWall};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {e:?}")).json
}

fn heated() -> Session {
    let mut s = Session::default();
    let physics = s.case.setup.physics.0[0].name.clone();
    ok(&mut s, "energy.set", json!({"physics": physics, "energy": {"initial_temperature": 293.15}}));
    s
}

fn part_surface(s: &Session) -> fluidcraft_case::setup::Boundary {
    s.case.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().clone()
}

#[test]
fn convection_and_a_thin_wall_are_set_through_commands_and_undone() {
    let mut s = heated();
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": {"type": "convection", "htc": 12.5, "ambient": 300.0}}));
    assert_eq!(part_surface(&s).thermal, Some(ThermalBc::Convection { htc: 12.5, ambient: 300.0 }));
    ok(&mut s, "boundary.thin_wall", json!({"region": "Tunnel", "name": "Part surface", "thin_wall": {"thickness": 0.004, "conductivity": 45.0}}));
    assert_eq!(part_surface(&s).thin_wall, Some(ThinWall { thickness: 0.004, conductivity: 45.0 }));
    // no issue about the heat condition or the thin wall
    assert!(!s.case.setup.issues().iter().any(|i| i.rule.starts_with("boundary.thermal") || i.rule == "boundary.thin_wall_unused"), "{:?}", s.case.setup.issues());
    let undo = ok(&mut s, "case.undo", json!({}));
    assert_eq!(undo["undone"], "change the thin wall of boundary \"Part surface\"", "{undo}");
    assert_eq!(part_surface(&s).thin_wall, None);
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(part_surface(&s).thermal, None);
    // both have schemas for MCP
    for id in ["boundary.thermal", "boundary.thin_wall"] {
        assert!(fluidcraft_api::commands::find(id).is_some(), "{id}");
    }
    let schema = fluidcraft_api::commands::find("boundary.thermal").unwrap().input_schema().to_string();
    assert!(schema.contains("convection") && schema.contains("htc"), "{schema}");
}

#[test]
fn bad_numbers_are_refused_and_a_lone_thin_wall_is_flagged() {
    let mut s = heated();
    for bad in [json!({"type": "convection", "htc": 0.0, "ambient": 300.0}), json!({"type": "convection", "htc": 10.0, "ambient": -5.0})] {
        assert!(execute(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": bad})).is_err());
    }
    assert!(execute(&mut s, "boundary.thin_wall", json!({"region": "Tunnel", "name": "Part surface", "thin_wall": {"thickness": 0.0, "conductivity": 1.0}})).is_err());
    assert!(execute(&mut s, "boundary.thin_wall", json!({"region": "Tunnel", "name": "Part surface", "thin_wall": {"thickness": 0.01, "conductivity": -1.0}})).is_err());
    // a thin wall behind an adiabatic wall does nothing, and the check says so with a fix
    ok(&mut s, "boundary.thin_wall", json!({"region": "Tunnel", "name": "Part surface", "thin_wall": {"thickness": 0.01, "conductivity": 1.0}}));
    assert!(s.case.setup.issues().iter().any(|i| i.rule == "boundary.thin_wall_unused"));
    // convection on an inlet is an error, as for a heat flux
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Inlet", "thermal": {"type": "convection", "htc": 10.0, "ambient": 300.0}}));
    assert!(s.case.setup.issues().iter().any(|i| i.rule == "boundary.thermal_kind"));
}

#[test]
fn old_boundaries_open_unchanged() {
    let j = json!({"name": "Wall", "surfaces": ["Part/a"], "type": "wall", "slip": false, "thermal": {"type": "temperature", "value": 330.0}});
    let b: fluidcraft_case::setup::Boundary = serde_json::from_value(j).unwrap();
    assert_eq!(b.thin_wall, None);
    assert_eq!(b.thermal, Some(ThermalBc::Temperature { value: 330.0 }));
    // and a boundary without a thin wall does not write one
    assert!(serde_json::to_value(&b).unwrap().get("thin_wall").is_none());
}

#[test]
fn the_reference_pressure_is_automatic_and_set_through_physics_set_and_value_set() {
    let mut s = Session::default();
    let n = s.case.setup.physics.0[0].name.clone();
    assert_eq!(s.case.setup.physics.0[0].reference_pressure.value, 101_325.0);
    assert!(s.case.setup.physics.0[0].reference_pressure.is_auto());
    ok(&mut s, "physics.set", json!({"name": n, "reference_pressure": 89_875.0}));
    let r = &s.case.setup.physics.0[0].reference_pressure;
    assert_eq!((r.value, r.locked), (89_875.0, true));
    assert!(execute(&mut s, "physics.set", json!({"name": n, "reference_pressure": 0.0})).is_err());
    ok(&mut s, "case.undo", json!({}));
    assert!(s.case.setup.physics.0[0].reference_pressure.is_auto());

    // value.set with units, value.reset hands it back
    let node = format!("physics/{n}");
    ok(&mut s, "value.set", json!({"node": node, "field": "reference_pressure", "value": "95 kPa"}));
    assert_eq!(s.case.setup.physics.0[0].reference_pressure.value, 95_000.0);
    let listed = ok(&mut s, "value.list", json!({}));
    assert!(listed["values"].as_array().unwrap().iter().any(|v| v["node"] == node.as_str() && v["field"] == "reference_pressure" && v["locked"] == true), "{listed}");
    ok(&mut s, "value.reset", json!({"node": node, "field": "reference_pressure"}));
    let r = &s.case.setup.physics.0[0].reference_pressure;
    assert_eq!((r.value, r.is_auto()), (101_325.0, true));
}

#[test]
fn the_ideal_gas_uses_the_same_reference_pressure() {
    let mut s = Session::default();
    let n = s.case.setup.physics.0[0].name.clone();
    ok(&mut s, "physics.set", json!({"name": n, "equation_of_state": EquationOfState::air(), "reference_pressure": 80_000.0}));
    let c = &s.case.setup.physics.0[0];
    assert_eq!(c.equation_of_state.reference_pressure(), 80_000.0);
    assert_eq!(c.reference_pressure.value, 80_000.0);
    // changed later, the gas follows
    ok(&mut s, "value.set", json!({"node": format!("physics/{n}"), "field": "reference_pressure", "value": 70_000.0}));
    assert_eq!(s.case.setup.physics.0[0].equation_of_state.reference_pressure(), 70_000.0);
}

/// A file from before the physics had a reference pressure of its own kept it in the ideal gas.
#[test]
fn an_old_file_with_an_ideal_gas_reference_keeps_it() {
    let mut s = Session::default();
    let n = s.case.setup.physics.0[0].name.clone();
    ok(&mut s, "physics.set", json!({"name": n, "equation_of_state": {"type": "ideal_gas", "molar_mass": 0.0289647, "reference_pressure": 90_000.0}}));
    let mut j = serde_json::to_value(&s.case.setup).unwrap();
    j["physics"][0].as_object_mut().unwrap().remove("reference_pressure");
    let mut old: fluidcraft_case::setup::Setup = serde_json::from_value(j).unwrap();
    // read back as the automatic value until the setup refreshes, then the gas's value is kept
    assert!(old.physics.0[0].reference_pressure.is_auto());
    old.resolve();
    old.refresh_auto();
    let c = &old.physics.0[0];
    assert_eq!((c.reference_pressure.value, c.reference_pressure.locked), (90_000.0, true));
    assert_eq!(c.equation_of_state.reference_pressure(), 90_000.0);
    // a physics file with no reference at all gets the standard atmosphere
    let mut j = serde_json::to_value(&Session::default().case.setup).unwrap();
    j["physics"][0].as_object_mut().unwrap().remove("reference_pressure");
    let plain: fluidcraft_case::setup::Setup = serde_json::from_value(j).unwrap();
    assert_eq!(plain.physics.0[0].reference_pressure.value, 101_325.0);
}
