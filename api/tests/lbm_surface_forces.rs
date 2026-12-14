// SPDX-License-Identifier: AGPL-3.0-or-later
//! Force and moment reports on named surfaces with the lattice Boltzmann solver, on the CPU: each takes only
//! the surfaces it names (the same names as the finite-volume solver's), they add up to the force on the whole
//! part, they go into samples.csv and read back from a stored run, and a pattern that names no surface says so.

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
fn lbm_reports_on_named_surfaces_add_up() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lbm-surface-forces-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    two_piece_ball(&stl);

    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    // the default solver: the lattice, on the CPU, with a small lattice and a few hundred steps
    execute(&mut s, "case.set", json!({"cells": 8, "device": "cpu", "speed": 10.0, "flow_throughs": 100.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Few hundred", "type": "steps", "steps": 300}})).unwrap();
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
    // the part's surfaces are those of its file
    assert_eq!(s.case.plain_part(), Some(("Part".to_string(), vec!["Front".to_string(), "Back".to_string()])));
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    // the misspelt surface is named, and nothing sends the report to the other solver
    assert!(check.to_string().contains("Part/Frnot"), "{check}");
    // (the lattice's own resolution advice may compare it with the finite-volume solver)
    let reports = check["issues"].as_array().unwrap().iter().filter(|i| i["node"].as_str().is_some_and(|n| n.starts_with("reports/"))).collect::<Vec<_>>();
    assert!(!reports.is_empty() && reports.iter().all(|i| !i.to_string().contains("finite-volume")), "{check}");
    assert!(!check.to_string().contains("surfaces_need_fv"), "{check}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["device"].as_str().unwrap().starts_with("CPU"), "{st}");
    let notes = st["notes"].to_string();
    assert!(notes.contains("\\\"Typo\\\" has no value: no wall surface matches Part/Frnot"), "{st}");
    assert!(notes.contains("the walls are Part/Front, Part/Back"), "{st}");
    assert!(!notes.contains("gives no forces per surface"), "{st}");

    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN);
    println!(
        "lbm surfaces: drag {:.4e} N: front {:.4e} N, back {:.4e} N, every surface {:.4e} N; front Cd {:.4}, front yaw {:.4e} N m",
        v("Drag"),
        v("Front drag"),
        v("Back drag"),
        v("Every surface"),
        v("Front Cd"),
        v("Front yaw")
    );
    for n in ["Drag", "Front drag", "Back drag", "Every surface", "Front Cd", "Front yaw"] {
        assert!(v(n).is_finite(), "{n} has no value: {}", r["reports"][n]);
    }
    assert!(v("Drag") > 0.0, "drag {}", v("Drag"));
    // each piece carries its own share
    let share = v("Front drag").abs() + v("Back drag").abs();
    assert!(v("Front drag").abs() > 1e-3 * share && v("Back drag").abs() > 1e-3 * share, "front {} back {}", v("Front drag"), v("Back drag"));
    assert!((v("Front drag") + v("Back drag") - v("Every surface")).abs() <= 1e-9 * share, "the pieces add up: {} + {} against {}", v("Front drag"), v("Back drag"), v("Every surface"));
    // and all of them are the whole part (the single-precision step adds the density's share per link: about 1e-6)
    assert!((v("Every surface") - v("Drag")).abs() <= 1e-4 * v("Drag").abs(), "every surface is the whole part: {} against {}", v("Every surface"), v("Drag"));
    // the coefficient divides by the whole part's ½ ρ U² A
    let q = v("Drag") / v("Cd");
    assert!((v("Front Cd") - v("Front drag") / q).abs() < 1e-9 * v("Front Cd").abs().max(1e-9), "{} against {}", v("Front Cd"), v("Front drag") / q);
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
    for name in ["Front drag", "Back drag", "Every surface", "Front Cd", "Front yaw"] {
        let rep = run.case.reports.iter().find(|x| x.name == name).unwrap();
        let stored = rep.value(last, &stored_ctx);
        assert!((stored - v(name)).abs() <= 1e-6 * v(name).abs().max(1e-9), "{name}: stored {stored} live {}", v(name));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
