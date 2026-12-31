// SPDX-License-Identifier: AGPL-3.0-or-later
//! A part that is thin for its length gets cells that go by its thickness, and the case says so where they are too few:
//! in the sizes of its mesh, in the mesh's plan and in the advice, whose fix makes them small enough.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::PathBuf;

const NODE: &str = "meshes/Automated mesh";
const RULE: &str = "bp.mesh.thin_part";

/// A plate `size` (m) in the wind, on the automated mesh.
fn plate(name: &str, size: [f64; 3]) -> Session {
    let dir = std::env::temp_dir().join(format!("fluidcraft-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl: PathBuf = dir.join("plate.stl");
    // a corner has one bit for each axis; each side as two triangles
    let sides = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
    let corner = |c: usize| [0, 1, 2].map(|a| if c >> a & 1 == 1 { size[a] } else { 0.0 });
    let tris: Vec<[[f64; 3]; 3]> = sides.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).map(|t| t.map(corner)).collect();
    fluidcraft::stl::write_stl(&stl, &tris).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 30.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    s
}

fn ok(s: &mut Session, command: &str, params: Value) -> Value {
    execute(s, command, params.clone()).unwrap_or_else(|e| panic!("{command} {params}: {e}")).json
}

fn value(s: &mut Session, field: &str) -> Value {
    ok(s, "value.explain", json!({"node": NODE, "field": field}))
}

/// What `rule` says of the case, if anything.
fn advice(s: &mut Session, rule: &str) -> Option<Value> {
    let all = ok(s, "advice.list", json!({}));
    ["issues", "advice"].iter().filter_map(|k| all[*k].as_array()).flatten().find(|i| i["rule"] == rule).cloned()
}

/// What the advice says of the thin part, if anything.
fn told(s: &mut Session) -> Option<Value> {
    advice(s, RULE)
}

/// A plate 6 m long and 80 mm thick has one of the usual cells through it. The automatic ones are half as large, and where
/// it has too few all the same, or because of a size you set, the advice says so and its fix helps.
#[test]
fn a_long_plate_gets_cells_that_go_by_its_thickness() {
    let mut s = plate("thin-long", [1.0, 6.0, 0.08]);
    let size = value(&mut s, "surface_size");
    assert_eq!((&size["auto"], size["value"].as_f64()), (&json!(true), Some(0.0375)), "{size}");
    assert!(size["explain"].as_str().unwrap().contains("the base size halved five times"), "{size}");
    let curves = value(&mut s, "curvature");
    assert_eq!((&curves["auto"], curves["value"].as_f64()), (&json!(true), Some(12.0)), "{curves}");
    let plan = ok(&mut s, "mesh.plan", json!({}));
    let thin = &plan["thin_for_its_length"];
    assert!((thin["mean_thickness"].as_f64().unwrap() - 0.96 / 13.12).abs() < 1e-6, "{thin}");
    assert!((thin["surface_cells_across"].as_f64().unwrap() - 0.96 / 13.12 / 0.0375).abs() < 1e-4, "{thin}");
    assert_eq!(told(&mut s), None);

    // a Draft has one cell across: the next step has two
    ok(&mut s, "case.level", json!({"level": "draft"}));
    let i = told(&mut s).expect("a Draft is too coarse for it");
    assert_eq!((&i["severity"], &i["fix"]["command"], &i["fix"]["params"]), (&json!("info"), &json!("case.level"), &json!({"level": "standard"})), "{i}");
    ok(&mut s, "case.level", i["fix"]["params"].clone());
    assert_eq!(told(&mut s), None);

    // a size you set is yours, and a warning says what it does
    ok(&mut s, "value.set", json!({"node": NODE, "field": "surface_size", "value": "75 mm"}));
    let i = told(&mut s).expect("the cells are too large");
    assert_eq!((&i["severity"], &i["node"], &i["fix"]["params"]["value"]), (&json!("warning"), &json!(NODE), &json!(0.0375)), "{i}");
    assert!(i["message"].as_str().unwrap().contains("only 1.0 surface cells lie across"), "{i}");
    // cells of its own on the plate do as well as the fix
    ok(&mut s, "mesh.control.add", json!({"mesh": "Automated mesh", "name": "Plate", "surfaces": ["*"], "size": "30 mm"}));
    assert_eq!(told(&mut s), None);
    ok(&mut s, "case.undo", json!({}));
    ok(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone());
    assert_eq!(told(&mut s), None);

    // the finer cells where it curves can be switched off, and handed back
    let off = ok(&mut s, "value.set", json!({"node": NODE, "field": "curvature", "value": "off"}));
    assert_eq!((&off["auto"], off["value"].as_f64()), (&json!(false), Some(0.0)), "{off}");
    ok(&mut s, "value.reset", json!({"node": NODE, "field": "curvature"}));
    assert_eq!(value(&mut s, "curvature")["value"].as_f64(), Some(12.0));
}

/// The lift and the drag of a thin part hang on the cells across it where the flow turns round its edge and follows its sides, as
/// at a wing. A sign across the wind has its drag from the pressure on its front, and is not said to have it "far too large". The
/// blades of a propeller face its axis, and still cut the air with their edges.
#[test]
fn a_sign_across_the_wind_is_not_taken_for_a_wing() {
    let mut s = plate("thin-sign", [0.004, 2.4, 1.2]);
    ok(&mut s, "case.level", json!({"level": "draft"}));
    let thin = ok(&mut s, "mesh.plan", json!({}))["thin_for_its_length"]["surface_cells_across"].as_f64().unwrap();
    assert!(thin < 0.5 && told(&mut s).is_none(), "{thin} cells across, and told: {:?}", told(&mut s));
    let facing = s.advice_facts().fv_mesh.unwrap().thin.unwrap().facing.unwrap();
    assert!((facing - 2.4 * 1.2 / (2.4 * 1.2 + 0.004 * 3.6)).abs() < 1e-6, "{facing}");
    // turning about the wind's axis
    let zone = json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.002, 1.2, 0.6], "axis": [1.0, 0.0, 0.0], "radius": 2.0, "length": 1.0},
        "model": {"type": "rotating", "rpm": 60.0}});
    ok(&mut s, "zone.add", json!({"region": "Tunnel", "zone": zone}));
    assert!(told(&mut s).is_some(), "{:?}", s.advice_facts().fv_mesh.unwrap().thin);
}

/// The fins of a heat sink are thin too, and nobody asks for their lift: in a case made for how hot the part gets nothing is
/// said of it.
#[test]
fn a_part_that_is_there_for_its_temperature_is_not_told_of_its_lift() {
    let mut s = plate("thin-hot", [1.0, 6.0, 0.08]);
    ok(&mut s, "case.level", json!({"level": "draft"}));
    ok(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    ok(&mut s, "solid.add", json!({"solid": {"name": "Plate", "shape": {"type": "part", "part": part}, "material": "Copper"}}));
    ok(&mut s, "solid.heat_source", json!({"name": "Plate", "heat_source": {"type": "total", "value": 50.0}}));
    assert!(told(&mut s).is_some());
    let report = advice(&mut s, "bp.cht.temperature_report").expect("how hot it gets")["fix"].clone();
    ok(&mut s, report["command"].as_str().unwrap(), report["params"].clone());
    assert_eq!(told(&mut s), None);
}

/// Finer cells all over a square plate would be more than a cube of its size has: it keeps the usual ones, and the
/// advice says at once that they are too few.
#[test]
fn a_square_plate_keeps_its_cells_and_says_that_they_are_too_few() {
    let mut s = plate("thin-square", [1.0, 1.0, 0.01]);
    let size = value(&mut s, "surface_size");
    assert_eq!(size["value"].as_f64(), Some(0.0125), "{size}");
    let i = told(&mut s).expect("less than one cell across");
    assert!(i["message"].as_str().unwrap().contains("only 0.8 surface cells lie across") && i["fix"]["params"]["value"] == json!(0.003125), "{i}");
    let warned = ok(&mut s, "mesh.plan", json!({}))["warnings"].to_string();
    assert!(warned.contains("the parts are thin for their length: 9.80 mm on average"), "{warned}");
    // a thick part has none of it
    let mut s = plate("thick", [4.0, 1.8, 1.4]);
    assert!(told(&mut s).is_none() && ok(&mut s, "mesh.plan", json!({}))["thin_for_its_length"].is_null());
}
