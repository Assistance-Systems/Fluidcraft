// SPDX-License-Identifier: AGPL-3.0-or-later
//! Global parameters and bound values through the commands: add, set, list, bind, unbind,
//! rename and delete, one undo step per change, and the case file.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {e}")).json
}

fn err(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p.clone()).map(|o| o.json.to_string()).expect_err(&format!("{id} {p} should fail")).message
}

fn passes(s: &Session) -> f64 {
    match s.case.stopping.get(0).unwrap().kind {
        fluidcraft::case::StopKind::FlowThroughs { passes } => passes,
        _ => panic!("flow-throughs first"),
    }
}

#[test]
fn parameters_drive_the_wind_tunnel() {
    let mut s = Session::default();
    let r = ok(&mut s, "parameter.add", json!({"name": "U_inf", "value": "36 km/h", "description": "free-stream speed"}));
    assert_eq!((r["value"].as_f64().unwrap(), r["unit"].as_str().unwrap()), (10.0, "m/s"), "{r}");
    assert_eq!(r["node"], "parameters/U_inf");
    ok(&mut s, "parameter.add", json!({"name": "q", "value": "0.5 * 1.2 kg/m^3 * U_inf^2"}));
    // its own expression must work: a typo comes back with what to write
    let e = err(&mut s, "parameter.add", json!({"name": "Re", "value": "${U_in} * 2 m / 1.5e-5 m2/s"}));
    assert!(e.contains("${U_inf}"), "{e}");
    assert!(err(&mut s, "parameter.add", json!({"name": "q", "value": "1"})).contains("already"));
    assert!(err(&mut s, "parameter.add", json!({"name": "pi", "value": "3"})).contains("constant"));
    assert!(err(&mut s, "parameter.add", json!({"name": "x", "value": "3 furlongs"})).contains("not a unit"));

    // the wind tunnel's speed follows; in a wind-tunnel case the inlet's speed is the tunnel's
    let r = ok(&mut s, "value.bind", json!({"node": "regions/Tunnel/Inlet", "field": "speed", "expression": "${U_inf}"}));
    assert_eq!((r["node"].as_str(), r["text"].as_str()), (Some("tunnel"), Some("10 m/s")), "{r}");
    let r = ok(&mut s, "value.bind", json!({"node": "tunnel", "field": "speed", "expression": "${U_inf}"}));
    assert_eq!((r["text"].as_str(), s.case.bindings.len()), (Some("10 m/s"), 1), "one number, one binding: {r}");
    // the tunnel's fluid is its material, whose viscosity binds as it is
    ok(&mut s, "value.bind", json!({"node": "materials/Air", "field": "viscosity", "expression": "1.8e-5 Pa*s"}));
    assert!((s.case.tunnel.nu - 1.8e-5 / 1.225).abs() < 1e-12, "the tunnel's fluid follows its material: {}", s.case.tunnel.nu);
    ok(&mut s, "value.unbind", json!({"node": "materials/Air", "field": "viscosity"}));
    assert_eq!(s.case.tunnel.speed, 10.0);
    assert_eq!(s.case.setup.inflow_speed(s.case.setup.regions.get(0).unwrap()), Some(10.0), "the setup follows the tunnel");
    // a pressure is no speed; a field that does not exist is named with the ones that do
    assert!(err(&mut s, "value.bind", json!({"node": "tunnel", "field": "rho", "expression": "${q}"})).contains("a density"));
    assert!(err(&mut s, "value.bind", json!({"node": "stopping/Flow-throughs", "field": "pases", "expression": "3"})).contains("passes"));
    ok(&mut s, "value.bind", json!({"node": "stopping/Flow-throughs", "field": "passes", "expression": "1 + 2"}));
    assert_eq!(passes(&s), 3.0);

    // a new value moves every bound number in one undo step
    let r = ok(&mut s, "parameter.set", json!({"name": "U_inf", "value": "20 m/s"}));
    assert_eq!(r["used_by"], json!(["parameter \"q\"", "tunnel speed"]), "{r}");
    assert_eq!(s.case.tunnel.speed, 20.0);
    ok(&mut s, "case.undo", json!({}));
    assert_eq!((s.case.tunnel.speed, s.case.parameters.by_name("U_inf").unwrap().expression.as_str()), (10.0, "36 km/h"));
    ok(&mut s, "case.redo", json!({}));
    assert_eq!(s.case.tunnel.speed, 20.0);

    // a command that changes a bound number is told it stays bound
    let r = ok(&mut s, "case.set", json!({"speed": 33.0}));
    assert_eq!(s.case.tunnel.speed, 20.0);
    assert!(r["bound_values_kept"][0].as_str().unwrap().contains("tunnel speed"), "{r}");

    // a change of unit that breaks a binding is allowed, and the binding is an error issue
    ok(&mut s, "parameter.set", json!({"name": "U_inf", "value": "20 m"}));
    assert_eq!(s.case.tunnel.speed, 20.0, "the number keeps its last value");
    let check = ok(&mut s, "case.check", json!({}));
    let issue = check["issues"].as_array().unwrap().iter().find(|i| i["rule"] == "binding.dimension").cloned().unwrap_or_else(|| panic!("{check}"));
    assert_eq!((issue["node"].as_str(), issue["error"].as_bool()), (Some("regions/Tunnel/Inlet"), Some(true)));
    assert_eq!(check["can_run"], false);
    ok(&mut s, "case.undo", json!({}));

    // loops and unknown names are refused
    ok(&mut s, "parameter.add", json!({"name": "A", "value": "1"}));
    ok(&mut s, "parameter.add", json!({"name": "B", "value": "2 * A"}));
    let e = err(&mut s, "parameter.set", json!({"name": "A", "value": "B + 1"}));
    assert!(e.contains("A uses B, which uses A"), "{e}");

    // a rename follows into expressions; a parameter in use cannot be deleted, one unused can
    ok(&mut s, "object.rename", json!({"kind": "parameter", "name": "U_inf", "new_name": "U"}));
    assert_eq!(s.case.bindings[0].expression, "${U}");
    assert_eq!(s.case.parameters.by_name("q").unwrap().expression, "0.5 * 1.2 kg/m^3 * U^2");
    let e = err(&mut s, "object.delete", json!({"kind": "parameter", "name": "U"}));
    assert!(e.contains("parameter \"q\"") && e.contains("tunnel speed"), "{e}");
    assert!(err(&mut s, "object.rename", json!({"kind": "parameter", "name": "q", "new_name": "a/b"})).contains("/"));
    ok(&mut s, "object.duplicate", json!({"kind": "parameter", "name": "A"}));
    assert!(s.case.parameters.by_name("A_copy").is_some());
    ok(&mut s, "object.delete", json!({"kind": "parameter", "name": "A_copy"}));
    let g = ok(&mut s, "object.get", json!({"kind": "parameter", "name": "q"}));
    assert_eq!(g["object"]["expression"], "0.5 * 1.2 kg/m^3 * U^2");

    // the list: values, units, users and the bound numbers
    let l = ok(&mut s, "parameter.list", json!({}));
    let q = l["parameters"].as_array().unwrap().iter().find(|p| p["name"] == "q").unwrap();
    assert_eq!((q["value"].as_f64().unwrap(), q["dimension"].as_str().unwrap()), (240.0, "a pressure (Pa)"));
    assert_eq!(l["bindings"][0]["text"], "20 m/s");

    // the case file keeps parameters and bindings
    let dir = std::env::temp_dir().join(format!("fluidcraft-params-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("p.fluidcraft.toml");
    ok(&mut s, "case.save", json!({"path": file}));
    let mut t = Session::default();
    ok(&mut t, "case.open", json!({"path": file}));
    assert_eq!((&t.case.parameters, &t.case.bindings), (&s.case.parameters, &s.case.bindings));
    assert_eq!(t.case.tunnel.speed, 20.0);

    // unbound, a number is yours again and keeps its value
    let r = ok(&mut s, "value.unbind", json!({"node": "tunnel", "field": "speed"}));
    assert_eq!(r["value"], 20.0);
    ok(&mut s, "case.set", json!({"speed": 33.0}));
    assert_eq!(s.case.tunnel.speed, 33.0);
    assert!(err(&mut s, "value.unbind", json!({"node": "tunnel", "field": "speed"})).contains("does not follow"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn bound_setup_values() {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    ok(&mut s, "template.apply", json!({"inputs": inputs}));
    ok(&mut s, "parameter.add", json!({"name": "h", "value": "1.5 m"}));
    ok(&mut s, "parameter.add", json!({"name": "dt", "value": "2 ms"}));
    ok(&mut s, "value.bind", json!({"node": "regions/Sea/Open sea", "field": "level", "expression": "${h}"}));
    ok(&mut s, "value.bind", json!({"node": "physics/Water and air", "field": "initial.level", "expression": "-h"}));
    ok(&mut s, "value.bind", json!({"node": "bodies/Lifeboat", "field": "mass", "expression": "14.5 t"}));
    let sea = s.case.setup.regions.by_name("Sea").unwrap();
    assert!(matches!(sea.boundaries.by_name("Open sea").unwrap().kind, fluidcraft_case::setup::BoundaryKind::CalmSea { level, .. } if level == 1.5));
    assert!(matches!(s.case.setup.physics.get(0).unwrap().initial, fluidcraft_case::setup::Initial::CalmWater { level } if level == -1.5));
    assert_eq!(s.case.setup.bodies.get(0).unwrap().mass, 14500.0);
    assert!(err(&mut s, "value.bind", json!({"node": "regions/Sea/Top", "field": "pressure", "expression": "${h}"})).contains("a length (m)"));

    // an automatic value bound is yours and locked, and value.set leaves it alone
    ok(&mut s, "value.bind", json!({"node": "physics/Water and air", "field": "time_step", "expression": "${dt}"}));
    let ts = &s.case.setup.physics.get(0).unwrap().time_step;
    assert!((ts.value - 0.002).abs() < 1e-12 && ts.locked);
    assert!(err(&mut s, "value.set", json!({"node": "physics/Water and air", "field": "time_step", "value": "1 ms"})).contains("value.unbind"));

    // a renamed boundary keeps its binding; a deleted one takes it along
    ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Sea", "name": "Open sea", "new_name": "Far field"}));
    assert!(s.case.bindings.iter().any(|b| b.node == "regions/Sea/Far field"));
    ok(&mut s, "parameter.set", json!({"name": "h", "value": "2 m"}));
    let sea = s.case.setup.regions.by_name("Sea").unwrap();
    assert!(matches!(sea.boundaries.by_name("Far field").unwrap().kind, fluidcraft_case::setup::BoundaryKind::CalmSea { level, .. } if level == 2.0));
    ok(&mut s, "setup.delete", json!({"kind": "boundary", "region": "Sea", "name": "Far field"}));
    assert!(!s.case.bindings.iter().any(|b| b.node.starts_with("regions/Sea/Far field")), "{:?}", s.case.bindings);
    ok(&mut s, "case.undo", json!({}));
    assert!(s.case.bindings.iter().any(|b| b.node == "regions/Sea/Far field"), "undo brings the boundary and its binding back");
}

/// After the wind tunnel's boundaries became real objects: a bound tunnel speed is the speed of
/// its main inlet too, also an inlet you renamed and changed, and the two stay one value when
/// the inlet's speed is set by hand.
#[test]
fn a_bound_speed_moves_a_changed_inlet() {
    let mut s = Session::default();
    let inlet = |s: &Session| match s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inflow").unwrap().kind {
        fluidcraft_case::setup::BoundaryKind::Inlet { speed, .. } => speed,
        _ => panic!("no inlet"),
    };
    ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Tunnel", "name": "Inlet", "new_name": "Inflow"}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inflow", "kind": {"type": "inlet", "speed": 7.0, "direction": [0.8, 0.6, 0.0]}}));
    ok(&mut s, "parameter.add", json!({"name": "U", "value": "12 m/s"}));
    let r = ok(&mut s, "value.bind", json!({"node": "regions/Tunnel/Inflow", "field": "speed", "expression": "${U}"}));
    assert_eq!(r["node"], "tunnel", "{r}");
    assert_eq!((s.case.tunnel.speed, inlet(&s)), (12.0, 12.0));
    ok(&mut s, "parameter.set", json!({"name": "U", "value": "15 m/s"}));
    assert_eq!((s.case.tunnel.speed, inlet(&s)), (15.0, 15.0));
    ok(&mut s, "case.undo", json!({}));
    assert_eq!((s.case.tunnel.speed, inlet(&s)), (12.0, 12.0));
    let r = ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inflow", "kind": {"type": "inlet", "speed": 3.0, "direction": [0.8, 0.6, 0.0]}}));
    assert_eq!((s.case.tunnel.speed, inlet(&s)), (12.0, 12.0), "{r}");
    assert!(r["bound_values_kept"].to_string().contains("tunnel speed"), "{r}");
    let check = ok(&mut s, "case.check", json!({}));
    assert!(check["issues"].as_array().unwrap().iter().all(|i| i["error"] != true), "{check}");
}

/// A boundary split into one per surface keeps its bound numbers on every piece, and they go
/// back together with one undo.
#[test]
fn a_split_boundary_keeps_its_bound_numbers() {
    let mut s = Session::default();
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "outlet", "pressure": 0.0}}));
    ok(&mut s, "parameter.add", json!({"name": "p_out", "value": "120 Pa"}));
    ok(&mut s, "value.bind", json!({"node": "regions/Tunnel/Tunnel sides", "field": "pressure", "expression": "${p_out}"}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let bound: Vec<String> = s.case.bindings.iter().map(|b| b.node.clone()).collect();
    assert_eq!(bound.len(), 4, "{bound:?}");
    assert!(bound.contains(&"regions/Tunnel/Tunnel sides +Z".to_string()), "{bound:?}");
    ok(&mut s, "parameter.set", json!({"name": "p_out", "value": "150 Pa"}));
    let top = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Tunnel sides +Z").unwrap().kind.clone();
    assert_eq!(top, fluidcraft_case::setup::BoundaryKind::Outlet { pressure: 150.0 });
    let check = ok(&mut s, "case.check", json!({}));
    assert!(check["issues"].as_array().unwrap().iter().all(|i| !i["rule"].as_str().unwrap_or("").starts_with("binding.")), "{check}");
    ok(&mut s, "case.undo", json!({}));
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(s.case.bindings.iter().map(|b| b.node.as_str()).collect::<Vec<_>>(), ["regions/Tunnel/Tunnel sides"]);
}

/// A derived part's place and size follow parameters: lengths only where a length goes, a plain
/// number of the normal; renamed, the part keeps them.
#[test]
fn a_derived_part_follows_parameters() {
    let mut s = Session::default();
    ok(&mut s, "derived_part.add", json!({"part": {"name": "Cut", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}}}));
    ok(&mut s, "derived_part.add", json!({"part": {"name": "Ball", "shape": {"type": "sphere", "centre": [0.0, 0.0, 0.0], "radius": 0.5}}}));
    ok(&mut s, "derived_part.add", json!({"part": {"name": "Wake", "shape": {"type": "box", "min": [0.0, -1.0, -1.0], "max": [2.0, 1.0, 1.0]}}}));
    ok(&mut s, "parameter.add", json!({"name": "z_cut", "value": "120 mm"}));
    ok(&mut s, "parameter.add", json!({"name": "L", "value": "2 m"}));
    ok(&mut s, "value.bind", json!({"node": "derived_parts/Cut", "field": "shape.origin.2", "expression": "${z_cut}"}));
    ok(&mut s, "value.bind", json!({"node": "derived_parts/Ball", "field": "shape.radius", "expression": "L / 4"}));
    ok(&mut s, "value.bind", json!({"node": "derived_parts/Wake", "field": "shape.max.0", "expression": "3 * L"}));
    let shape = |s: &Session, n: &str| serde_json::to_value(&s.case.derived_parts.by_name(n).unwrap().shape).unwrap();
    assert_eq!(shape(&s, "Cut")["origin"][2], 0.12);
    assert_eq!(shape(&s, "Ball")["radius"], 0.5);
    assert_eq!(shape(&s, "Wake")["max"][0], 6.0);
    // a length where a direction goes, a speed where a length goes: refused, saying why
    assert!(err(&mut s, "value.bind", json!({"node": "derived_parts/Cut", "field": "shape.normal.0", "expression": "L"})).contains("a length"));
    assert!(err(&mut s, "value.bind", json!({"node": "derived_parts/Ball", "field": "shape.radius", "expression": "3 m/s"})).contains("a speed"));
    ok(&mut s, "parameter.set", json!({"name": "L", "value": "4 m"}));
    assert_eq!(shape(&s, "Ball")["radius"], 1.0);
    ok(&mut s, "object.rename", json!({"kind": "derived_part", "name": "Ball", "new_name": "Shell"}));
    ok(&mut s, "parameter.set", json!({"name": "L", "value": "2 m"}));
    assert_eq!(shape(&s, "Shell")["radius"], 0.5, "renamed, it still follows");
}

/// Field functions read the case's parameters as numbers in SI units, by name or as `${Name}`
/// where no field has that name, with their units; `n` is the solution's step. A new value of a
/// parameter changes what the field functions give.
#[test]
fn field_functions_read_parameters() {
    use fluidcraft_post::{Evaluator, Field, FieldKind, FieldSet, Zone, ZoneMesh};
    let mut s = Session::default();
    ok(&mut s, "parameter.add", json!({"name": "U_inf", "value": "36 km/h"}));
    ok(&mut s, "field_function.add", json!({"function": {"name": "Speed ratio", "expression": "$Velocity[0] / U_inf"}}));
    ok(&mut s, "field_function.add", json!({"function": {"name": "Per step", "expression": "${U_inf} / n"}}));
    // before a run, checked against the fields the run will give
    let planned = fluidcraft_api::scenes::catalog(&s.case, None);
    let ratio = planned.iter().find(|i| i.name == "Speed ratio").unwrap();
    assert_eq!((ratio.error.as_deref(), ratio.unit.as_str()), (None, ""), "{ratio:?}");
    assert!(planned.iter().find(|i| i.name == "Per step").unwrap().error.is_none());
    assert!(!planned.iter().any(|i| i.name.contains("U_inf")), "a parameter is no field");
    // on a solution: one cell at 5 m/s, step 4
    let zone = Zone {
        name: "fluid".into(),
        mesh: ZoneMesh::Lattice { dims: [1, 1, 1], origin: [0.0; 3], spacing: 1.0 },
        transform: Default::default(),
        mask: Default::default(),
        fields: vec![Field::new("Velocity", "m/s", FieldKind::Vector, vec![5.0, 0.0, 0.0])],
    };
    let set = FieldSet { zones: vec![zone], step: 4, ..Default::default() };
    let value = |s: &Session, name: &str| Evaluator::new(&set, &fluidcraft_api::scenes::functions(&s.case)).field(0, name).unwrap().values[0];
    assert_eq!((value(&s, "Speed ratio"), value(&s, "Per step")), (0.5, 2.5));
    ok(&mut s, "parameter.set", json!({"name": "U_inf", "value": "20 m/s"}));
    assert_eq!(value(&s, "Speed ratio"), 0.25);
}
