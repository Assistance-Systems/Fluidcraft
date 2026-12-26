// SPDX-License-Identifier: AGPL-3.0-or-later
//! `mesh.airfoil`: a NACA section as a 2D region. The mesh is made and imported, the inlet gets
//! the angle of attack and the speed of the Reynolds number, and the coefficients of the case
//! divide by chord × thickness (and the chord as the reference length) without being set by hand.
//! Its drag is along the flow and its lift square to it, in the plane of the mesh.

use fluidcraft::case::ReportKind;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::BoundaryKind;
use serde_json::json;

/// The direction of force report `name`; None when the case has no such report.
fn direction(s: &Session, name: &str) -> Option<[f64; 3]> {
    match s.case.reports.by_name(name)?.kind {
        ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } => Some(direction),
        _ => None,
    }
}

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

/// The frontal area of a section is another number (0.12 of it here), so the area its coefficients
/// divide by is called what it is, and so is the length.
#[test]
fn a_section_says_that_its_coefficients_divide_by_the_chord() {
    let mut s = Session::default();
    execute(&mut s, "report.add", json!({"report": {"name": "Pitch", "type": "moment_coefficient", "axis": [0.0, 0.0, 1.0], "about": [0.25, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 120, "radius_chords": 50})).unwrap();
    let ctx = s.report_context().unwrap();
    let used = s.case.reports.by_name("Pitch").unwrap().reference(&ctx).unwrap();
    assert_eq!((used.area_from.as_str(), used.length_from.as_deref()), ("chord × thickness", Some("chord")), "{used:?}");
    let explain =
        |s: &mut Session, field: &str| execute(s, "value.explain", json!({"node": "reports/Pitch", "field": field})).unwrap().json["explain"].as_str().unwrap().to_string();
    assert!(explain(&mut s, "reference_area").contains("0.01 m², is automatic: the section's chord × the mesh's thickness,"));
    assert!(explain(&mut s, "reference_length").contains("1 m, is automatic: the section's chord."));
    // one that is set says what Reset goes back to
    execute(&mut s, "value.set", json!({"node": "reports/Pitch", "field": "reference_area", "value": 0.02})).unwrap();
    assert!(explain(&mut s, "reference_area").ends_with("reset it to take the section's chord × the mesh's thickness again."));
}

/// A new case has its lift along Z, which a 2D mesh solves no flow along: the lift of a wing
/// section came out as 0 there. The case's own reports turn with the mesh and with the angle of
/// attack, and back on a mesh in space; those with a direction of their own stay.
#[test]
fn the_drag_and_the_lift_of_a_section_are_in_its_plane() {
    let mut s = Session::default();
    execute(&mut s, "report.add", json!({"report": {"name": "Mine", "type": "force", "direction": [0.0, 0.0, 1.0]}})).unwrap();
    let start = s.case.clone();
    let quick = |alpha: f64, name: &str| json!({"naca": "0012", "alpha_deg": alpha, "points_around": 120, "radius_chords": 50, "name": name});
    let r = execute(&mut s, "mesh.airfoil", quick(0.0, "Level")).unwrap().json;
    let (x, y, z) = (Some([1.0, 0.0, 0.0]), Some([0.0, 1.0, 0.0]), Some([0.0, 0.0, 1.0]));
    assert_eq!(["Drag force", "Drag coefficient", "Lift force", "Lift coefficient", "Side force", "Mine"].map(|n| direction(&s, n)), [x, x, y, y, z, z]);
    assert!(s.case.monitors.iter().any(|m| m.reports == ["Lift coefficient"]), "the lift has a plot");
    let notes = r["notes"].as_array().unwrap_or_else(|| panic!("{r}"));
    assert_eq!(&notes[notes.len() - 2..], [json!("\"Lift force\" is along Y now"), json!("\"Side force\" is along Z now, which a 2D flow has none of")], "{r}");
    // no part is needed, and none is asked for
    let p = execute(&mut s, "run.preflight", json!({})).unwrap().json;
    assert!(p.get("next_step").is_none(), "{p}");

    // the flow at an angle: the drag along it and the lift square to it, as at the inlet
    execute(&mut s, "mesh.airfoil", quick(10.0, "Climbing")).unwrap();
    let (sin, cos) = 10f64.to_radians().sin_cos();
    for (name, d) in [("Drag force", [cos, sin, 0.0]), ("Drag coefficient", [cos, sin, 0.0]), ("Lift force", [-sin, cos, 0.0]), ("Lift coefficient", [-sin, cos, 0.0])] {
        let is = direction(&s, name).unwrap();
        assert!((0..3).all(|k| (is[k] - d[k]).abs() < 1e-12), "{name}: {is:?}");
    }
    assert_eq!([direction(&s, "Side force"), direction(&s, "Mine")], [z, z]);
    assert_eq!(s.case.monitors.iter().filter(|m| m.reports == ["Lift coefficient"]).count(), 1, "one plot of the lift");

    // a mesh in space again (the lattice's): the lift is along Z, as in a new case
    execute(&mut s, "object.patch", json!({"kind": "report", "name": "Drag force", "path": "/direction", "value": [0.0, 1.0, 0.0]})).unwrap();
    let r = execute(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "cumulant", "gpu": false}})).unwrap().json;
    assert_eq!(["Drag force", "Drag coefficient", "Lift force", "Lift coefficient", "Side force", "Mine"].map(|n| direction(&s, n)), [y, x, z, z, y, z], "{r}");
    assert!(r["notes"].to_string().contains("\\\"Lift force\\\" and \\\"Lift coefficient\\\" are along Z now"), "{r}");
    for _ in 0..4 {
        execute(&mut s, "case.undo", json!({})).unwrap();
    }
    assert!(s.case == start, "undone step by step, the case is as it was");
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

/// Cases that are not saved yet share the file of a section. One that makes it again leaves it as
/// it is, and the other still knows the cells of its mesh, and so what its run costs.
#[test]
fn a_section_made_again_leaves_the_file_as_it_is() {
    let section = json!({"naca": "0012", "points_around": 48, "radius_chords": 12});
    let mut first = Session::default();
    let made = execute(&mut first, "mesh.airfoil", section.clone()).unwrap().json;
    let cells = |s: &mut Session| execute(s, "run.preflight", json!({})).unwrap().json["estimate"]["cells"].clone();
    assert_eq!((&cells(&mut first), made["airfoil"]["cells"].is_u64()), (&made["airfoil"]["cells"], true));
    // (a file written now has a time of its own)
    std::thread::sleep(std::time::Duration::from_millis(50));
    let again = execute(&mut Session::default(), "mesh.airfoil", section).unwrap().json;
    assert_eq!(again["airfoil"]["file"], made["airfoil"]["file"]);
    assert_eq!(cells(&mut first), made["airfoil"]["cells"]);
}

/// Two sections of one saved case, such as for two angles of attack, each have a file of their own. Until
/// 2026-12-25 the second was written over the first, whose mesh then had the cells and the inlet of the second.
#[test]
fn two_sections_of_one_case_keep_their_own_meshes() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-two-sections-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let case = dir.join("polar.fluidcraft.toml");
    let mut s = Session::default();
    execute(&mut s, "case.save", json!({"path": case})).unwrap();
    let mut make =
        |alpha: f64, points: usize| execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "alpha_deg": alpha, "points_around": points, "radius_chords": 10})).unwrap().json;
    let (level, climbing) = (make(0.0, 40), make(8.0, 44));
    assert_eq!((&level["mesh"], &climbing["mesh"]), (&json!("NACA 0012"), &json!("NACA 0012 2")));
    assert_ne!(level["airfoil"]["file"], climbing["airfoil"]["file"]);
    assert_ne!(level["cells"], climbing["cells"]);
    execute(&mut s, "case.save", json!({})).unwrap();
    // read again from their files
    let mut s = Session::default();
    execute(&mut s, "case.open", json!({"path": case})).unwrap();
    for r in [&level, &climbing] {
        let read = execute(&mut s, "mesh.generate", json!({"mesh": r["mesh"]})).unwrap().json;
        assert_eq!((&read["cells"], &read["surfaces"]), (&r["cells"], &r["patches"]), "{}", r["mesh"]);
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// A section made before the case has a file lies in the temporary folder, which is emptied now and then. It
/// goes along when the case is saved, and what was run on it is still the case's own answer.
#[test]
fn a_section_goes_with_its_case_when_that_is_saved() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-section-saved-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("copy")).unwrap();
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    let made = execute(&mut s, "mesh.airfoil", json!({"naca": "0015", "points_around": 40, "radius_chords": 10})).unwrap().json;
    let temporary = std::path::PathBuf::from(made["airfoil"]["file"].as_str().unwrap());
    let name = temporary.file_name().unwrap();
    execute(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 3}})).unwrap();
    let run = |s: &mut Session| {
        execute(s, "run.start", json!({})).unwrap();
        let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
        assert_eq!(st["state"], "finished", "{st}");
        st
    };
    run(&mut s);

    let case = dir.join("section.fluidcraft.toml");
    let saved = execute(&mut s, "case.save", json!({"path": case})).unwrap().json;
    assert_eq!(saved.get("notes"), None, "{saved}");
    let file = |folder: &std::path::Path| folder.join("meshes").join(name);
    assert_eq!(std::fs::read(file(&dir)).unwrap(), std::fs::read(&temporary).unwrap());
    let text = std::fs::read_to_string(&case).unwrap();
    assert!(text.contains(&format!("\"meshes/{}\"", name.to_str().unwrap())), "the case reads it from its own folder: {text}");
    // its cells are known still, the solution in memory goes on, and nothing was changed for the run that comes now
    assert_eq!(execute(&mut s, "run.preflight", json!({})).unwrap().json["estimate"]["cells"], made["cells"]);
    assert_eq!(s.solution_outdated(), None);
    execute(&mut s, "run.step", json!({"n": 1})).unwrap();
    assert_eq!(execute(&mut s, "run.status", json!({"wait_s": 60, "until_end": true})).unwrap().json["step"], 4);
    let st = run(&mut s);
    assert_eq!((&st["before"]["compared_with_run"], &st["before"]["changed"]), (&json!(1), &json!([])), "{}", st["before"]);

    // a copy has one of its own, and the case keeps to its file
    let copy = dir.join("copy/section.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": copy, "copy": true})).unwrap();
    std::fs::remove_file(&temporary).unwrap();
    std::fs::remove_file(file(&dir)).unwrap();
    let mut other = Session::default();
    execute(&mut other, "case.open", json!({"path": copy})).unwrap();
    assert_eq!(execute(&mut other, "mesh.generate", json!({})).unwrap().json["cells"], made["cells"]);
    // a folder that does not exist is not made on the way
    let nowhere = dir.join("nowhere");
    assert!(execute(&mut other, "case.save", json!({"path": nowhere.join("section.fluidcraft.toml")})).is_err());
    assert!(!nowhere.exists());
    std::fs::remove_dir_all(&dir).ok();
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
