// SPDX-License-Identifier: AGPL-3.0-or-later
//! Force and moment reports on named surfaces: with the finite-volume solver each takes only
//! the surfaces it names, they add up to the force on the whole part, they go into samples.csv
//! and read back from a stored run, and a pattern that names no surface says so.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::io::Write;

/// A ball exported in two named pieces, its front (x < 0) and its back.
fn two_piece_ball(path: &std::path::Path) {
    let tris = fluidcraft::stl::icosphere([0.0; 3], 0.5, 3);
    let (front, back): (Vec<_>, Vec<_>) = tris.into_iter().partition(|t| t.iter().map(|p| p[0]).sum::<f64>() < 0.0);
    let mut f = std::fs::File::create(path).unwrap();
    for (name, tris) in [("Front", &front), ("Back", &back)] {
        writeln!(f, "solid {name}").unwrap();
        for t in tris.iter() {
            writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
            for v in t {
                writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
            }
            writeln!(f, "endloop\nendfacet").unwrap();
        }
        writeln!(f, "endsolid {name}").unwrap();
    }
}

#[test]
fn reports_on_named_surfaces_add_up_to_the_whole_part() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-surface-forces-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    two_piece_ball(&stl);

    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    // Re = U d / ν = 100 in air: a laminar steady run that stays bounded on this coarse mesh
    execute(&mut s, "case.set", json!({"speed": 1.5e-3, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    let name = s.case.solver.mesh.clone();
    let mut coarse = false;
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { base_size, prism_layers, .. } } = &mut m.kind {
            *base_size = 0.5;
            *prism_layers = 1;
            coarse = true;
        }
    }
    assert!(coarse, "the solver's mesh is the automated mesh");
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Twenty", "type": "steps", "steps": 20}})).unwrap();
    for (name, kind, surfaces) in [
        ("Drag", json!({"type": "force", "direction": [1, 0, 0]}), json!([])),
        ("Cd", json!({"type": "force_coefficient", "direction": [1, 0, 0]}), json!([])),
        ("Front drag", json!({"type": "force", "direction": [1, 0, 0]}), json!(["Part/Front"])),
        ("Back drag", json!({"type": "force", "direction": [1, 0, 0]}), json!(["Part/Back"])),
        ("Every surface", json!({"type": "force", "direction": [1, 0, 0]}), json!(["Part/*"])),
        ("Front Cd", json!({"type": "force_coefficient", "direction": [1, 0, 0]}), json!(["Part/Front"])),
        ("Front yaw", json!({"type": "moment", "axis": [0, 0, 1], "about": [0, 1, 0]}), json!(["Part/Front"])),
        ("Typo", json!({"type": "force", "direction": [1, 0, 0]}), json!(["Part/Frnot"])),
    ] {
        let mut r = kind;
        r["name"] = json!(name);
        r["surfaces"] = surfaces;
        execute(&mut s, "report.add", json!({ "report": r })).unwrap();
    }
    // the case says which pattern names no surface before the run
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    assert!(check.to_string().contains("Part/Frnot"), "{check}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["notes"].to_string().contains("\\\"Typo\\\" has no value: no wall surface matches Part/Frnot"), "{st}");

    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN);
    println!("drag {:.4e} N: front {:.4e} N, back {:.4e} N; front Cd {:.4}, front yaw {:.4e} N m", v("Drag"), v("Front drag"), v("Back drag"), v("Front Cd"), v("Front yaw"));
    assert!(v("Drag").is_finite() && v("Drag") > 0.0, "the run stayed bounded: drag {}", v("Drag"));
    let tol = 1e-9 * v("Drag").abs();
    // each piece carries its own share (the sign of an open piece's share depends on the flow
    // and on the pressure's reference: early in the run the suction at the shoulders wins)
    let share = v("Front drag").abs() + v("Back drag").abs();
    assert!(v("Front drag").abs() > 1e-3 * share && v("Back drag").abs() > 1e-3 * share, "front {} back {}", v("Front drag"), v("Back drag"));
    assert!((v("Front drag") + v("Back drag") - v("Drag")).abs() < tol, "the pieces add up: {} + {} against {}", v("Front drag"), v("Back drag"), v("Drag"));
    assert!((v("Every surface") - v("Drag")).abs() < tol, "every surface is the whole part: {} against {}", v("Every surface"), v("Drag"));
    // the coefficient divides by the whole part's ½ ρ U² A
    let q = v("Drag") / v("Cd");
    assert!((v("Front Cd") - v("Front drag") / q).abs() < 1e-9 * v("Front Cd").abs().max(1e-9), "{} against {}", v("Front Cd"), v("Front drag") / q);
    assert!(v("Front yaw").is_finite());
    assert!(v("Typo").is_nan(), "{}", v("Typo"));

    // stored: a column per load, and the stored run's reports read the same values
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let cols: Vec<String> = g["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap().to_string()).collect();
    for c in ["Front drag [N]", "Back drag [N]", "Every surface [N]", "Front yaw [N m]", "Typo [N]"] {
        assert!(cols.iter().any(|x| x == c), "column {c} in {cols:?}");
    }
    assert!(!cols.iter().any(|x| x.starts_with("Front Cd")), "the coefficient divides the force's column: {cols:?}");
    let run = fluidcraft_api::report::StoredRun::load(std::path::Path::new(g["folder"].as_str().unwrap())).unwrap();
    let last = run.samples.last().unwrap();
    let stored_ctx = run.ctx.unwrap();
    for name in ["Front drag", "Back drag", "Front Cd", "Front yaw"] {
        let rep = run.case.reports.iter().find(|x| x.name == name).unwrap();
        let stored = rep.value(last, &stored_ctx);
        assert!((stored - v(name)).abs() <= 1e-6 * v(name).abs().max(1e-9), "{name}: stored {stored} live {}", v(name));
    }

    // a renamed part takes its reports along
    execute(&mut s, "setup.rename", json!({"kind": "part", "name": "Part", "new_name": "Ball"})).unwrap();
    assert_eq!(s.case.reports.by_name("Front drag").unwrap().surfaces, ["Ball/Front"]);
    assert_eq!(s.case.reports.by_name("Every surface").unwrap().surfaces, ["Ball/*"]);
    let _ = std::fs::remove_dir_all(&dir);
}
