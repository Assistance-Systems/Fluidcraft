// SPDX-License-Identifier: AGPL-3.0-or-later
//! `mesh.airfoil`: a NACA section as a 2D region. The mesh is made and imported, the inlet gets
//! the angle of attack and the speed of the Reynolds number, and the coefficients of the case
//! divide by chord × thickness (and the chord as the reference length) without being set by hand.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::BoundaryKind;
use serde_json::json;

#[test]
fn an_airfoil_comes_in_as_a_2d_case_with_chord_times_thickness_as_its_area() {
    let mut s = Session::default();
    let r = execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "chord": "2 m", "reynolds": 6.0e6, "alpha_deg": 10.0, "points_around": 120, "radius_chords": 50, "thickness": "5 mm"})).unwrap().json;
    assert_eq!((&r["mesh"], &r["two_d"]), (&json!("NACA 0012"), &json!(true)), "{r}");
    let a = &r["airfoil"];
    println!("{a} {:?}", r["extents"]);
    assert!((a["reynolds"].as_f64().unwrap() - 6.0e6).abs() < 1.0, "{a}");
    // y+ 1 at Re 6e6 on a 2 m chord: a few micrometres
    let first = a["first_cell"].as_f64().unwrap();
    assert!((1.0e-6..2.0e-5).contains(&first), "{a}");
    // the solver runs on it, and the inlet comes in at the angle of attack
    assert_eq!(s.case.solver.mesh, "NACA 0012");
    let reg = s.case.setup.regions.get(0).unwrap();
    let inlet = reg.boundaries.by_name("inlet").unwrap();
    match &inlet.kind {
        BoundaryKind::Inlet { speed, direction, .. } => {
            assert!((direction[0] - 10f64.to_radians().cos()).abs() < 1e-12 && (direction[1] - 10f64.to_radians().sin()).abs() < 1e-12);
            assert!((speed * 2.0 / 6.0e6 * 1.0 - a["inlet_speed"].as_f64().unwrap() * 2.0 / 6.0e6).abs() < 1e-9);
        }
        other => panic!("{other:?}"),
    }
    assert!(matches!(reg.boundaries.by_name("wall_airfoil").unwrap().kind, BoundaryKind::Wall { .. }));
    // the reference values: chord × thickness and the chord
    let t = s.case.two_d().expect("a 2D case");
    assert!((t.thickness - 0.005).abs() < 1e-12 && (t.chord.unwrap() - 2.0).abs() < 1e-6, "{t:?}");
    let ctx = s.report_context().unwrap();
    assert!((ctx.frontal_area - 0.01).abs() < 1e-6 && (ctx.length - 2.0).abs() < 1e-6, "{ctx:?}");
    // undo takes it all out again
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.two_d().is_none());
}

#[test]
fn a_3d_case_and_a_wrong_section_are_left_alone() {
    let mut s = Session::default();
    assert!(s.case.two_d().is_none());
    assert!(execute(&mut s, "mesh.airfoil", json!({"naca": "NACA 23012"})).is_err());
    assert!(execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "chord": 0})).is_err());
}

#[test]
fn the_2d_case_needs_no_part_to_be_ready() {
    let mut s = Session::default();
    execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "reynolds": 6.0e6, "points_around": 120, "radius_chords": 50})).unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(!c.to_string().contains("two_d"), "{c}");
    let errors: Vec<_> = s.issues().into_iter().filter(|i| i.is_error()).collect();
    assert!(errors.is_empty(), "{errors:?}");
}

#[test]
fn an_imported_2d_mesh_runs_without_a_part_and_each_surface_has_its_boundary() {
    let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/reference-cases/fv-cylinder-2d1/dfg_h010.msh");
    let mut s = Session::default();
    let r = execute(&mut s, "mesh.import", json!({"path": file})).unwrap().json;
    println!("{}", r["boundaries"]);
    execute(&mut s, "solver.use_mesh", json!({"mesh": r["mesh"]})).unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    let errors: Vec<_> = c["issues"].as_array().unwrap().iter().filter(|i| i["error"] == true).collect();
    println!("{errors:?}");
    assert!(errors.is_empty(), "{errors:?}");
    let t = s.case.two_d().unwrap();
    assert!((t.chord.unwrap() - 0.1).abs() < 1e-6, "{t:?}");
}

#[test]
fn the_reference_speed_is_the_inlets_after_the_solver_and_physics_are_set() {
    let mut s = Session::default();
    execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "reynolds": 6.0e6, "points_around": 120, "radius_chords": 50})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst", "wall_treatment": "low_y_plus"})).unwrap();
    let reg = s.case.setup.regions.get(0).unwrap();
    let inlet = reg.boundaries.by_name("inlet").unwrap();
    println!("{:?} {:?}", inlet.kind, s.case.setup.inflow_speed(reg));
    let ctx = s.report_context().unwrap();
    assert!((ctx.speed - 87.6).abs() < 0.5, "{ctx:?} {:?}", inlet.kind);
}
