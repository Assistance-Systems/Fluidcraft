// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid inside the parts through the command layer: the switch closes the openings of a pipe
//! and makes them the case's inlet and outlet, `region.inside` lists them, and back around the pipe
//! the case is as it was.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::io::Write;
use std::path::{Path, PathBuf};

const N: usize = 32;

/// A pipe along x from 0 to `length`, one solid without a name.
fn pipe_stl(dir: &Path, name: &str, length: f64, outer: f64, bore: f64) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let at = |r: f64, k: usize, x: f64| {
        let a = std::f64::consts::TAU * (k % N) as f64 / N as f64;
        [x, r * a.cos(), r * a.sin()]
    };
    let mut tris: Vec<[[f64; 3]; 3]> = vec![];
    let mut quad = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| tris.extend([[a, b, c], [a, c, d]]);
    for k in 0..N {
        quad(at(outer, k, 0.0), at(outer, k + 1, 0.0), at(outer, k + 1, length), at(outer, k, length));
        quad(at(bore, k, length), at(bore, k + 1, length), at(bore, k + 1, 0.0), at(bore, k, 0.0));
        quad(at(bore, k, 0.0), at(bore, k + 1, 0.0), at(outer, k + 1, 0.0), at(outer, k, 0.0));
        quad(at(outer, k, length), at(outer, k + 1, length), at(bore, k + 1, length), at(bore, k, length));
    }
    let stl = dir.join(name);
    let mut f = std::fs::File::create(&stl).unwrap();
    writeln!(f, "solid").unwrap();
    for t in tris {
        writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
        for v in t {
            writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
        }
        writeln!(f, "endloop\nendfacet").unwrap();
    }
    writeln!(f, "endsolid").unwrap();
    stl
}

fn folder(tag: &str) -> PathBuf {
    std::env::temp_dir().join(format!("fluidcraft-inside-{tag}-{}", std::process::id()))
}

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// The boundaries of the case's region with their surfaces.
fn boundaries(s: &Session) -> Vec<(String, Vec<String>)> {
    s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| (b.name.clone(), b.surfaces.clone())).collect()
}

fn names<T: fluidcraft_case::objects::Named + Clone>(l: &fluidcraft_case::objects::ObjectList<T>) -> Vec<String> {
    l.iter().map(|x| x.name().to_string()).collect()
}

#[test]
fn the_fluid_goes_inside_an_imported_pipe_and_back() {
    let d = folder("switch");
    let stl = pipe_stl(&d, "pipe.stl", 1.0, 0.06, 0.05);
    let mut s = Session::default();
    run(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
    assert_eq!(run(&mut s, "region.inside", json!({}))["inside"], false);
    let around = s.case.clone();
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    let notes = out["notes"].as_array().unwrap().iter().map(|n| n.as_str().unwrap()).collect::<Vec<_>>().join("\n");
    for told in ["is a part of its own now", "2 openings of part \"Part\" got a lid (Part/Opening 1, Part/Opening 2)", "finite-volume", "report \"Pressure drop\" in place of reports \"Drag force\", \"Drag coefficient\", \"Lift force\", \"Side force\""] {
        assert!(notes.contains(told), "{told:?} in {notes}");
    }
    let of = |v: &Value| v["openings"].as_array().unwrap().iter().map(|o| [&o["surface"], &o["boundary"], &o["type"]].map(|x| x.as_str().unwrap().to_string())).collect::<Vec<_>>();
    assert_eq!(of(&out["inside"]), [["Part/Opening 1", "Inlet", "inlet"], ["Part/Opening 2", "Outlet", "outlet"]]);
    let errors: Vec<&Value> = out["issues"].as_array().unwrap().iter().filter(|i| i["error"] == true).collect();
    assert!(errors.is_empty(), "{errors:?}");
    assert_eq!(names(&s.case.reports), ["Pressure drop"]);
    assert_eq!(names(&s.case.monitors), ["Pressure drop monitor", "Residuals"]);
    assert!(s.case.solver.method.is_fv());
    let i = run(&mut s, "region.inside", json!({}));
    let o = &i["openings"][1];
    let near = |v: &Value, x: f64, tol: f64| (v.as_f64().unwrap() - x).abs() < tol;
    assert!(near(&o["centre_m"][0], 1.0, 1e-9) && near(&o["normal_out"][0], 1.0, 1e-9), "{o}");
    assert!(near(&o["hydraulic_diameter_m"], 0.1, 1e-3) && near(&i["hydraulic_diameter_m"], 0.1, 1e-3), "{i}");
    assert!(near(&i["volume_m3"], std::f64::consts::PI * 0.0025, 1e-4) && i["bodies"] == 0);
    // a lid named after what it is
    run(&mut s, "part.surface.rename", json!({"part": "Part", "from": "Opening 2", "to": "Inlet"}));
    assert_eq!(boundaries(&s)[..2], [("Inlet".into(), vec!["Part/Inlet".into()]), ("Outlet".into(), vec!["Part/Opening 1".into()])]);
    // set again it is no news, and undone it is all as before
    assert!(run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}})).get("notes").is_none());
    for _ in 0..2 {
        assert!(s.case.fluid_inside());
        run(&mut s, "case.undo", json!({}));
    }
    assert!(s.case.setup == around.setup && s.case.reports == around.reports && s.case.solver == around.solver);
    run(&mut s, "case.redo", json!({}));
    assert!(s.case.fluid_inside());
    // around again: the pipe with its lids is a closed body in a tunnel
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "around", "automatic": true}}));
    assert!(out.get("inside").is_none() && out["notes"][0].as_str().unwrap().contains("in place of report \"Pressure drop\""), "{out}");
    assert_eq!(boundaries(&s).iter().map(|b| b.0.as_str()).collect::<Vec<_>>(), ["Inlet", "Outlet", "Tunnel sides", "Part surface"]);
    assert_eq!((names(&s.case.reports), names(&s.case.monitors)), (names(&around.reports), names(&around.monitors)));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn lids_go_on_a_part_and_come_off_again() {
    let d = folder("lids");
    let stl = pipe_stl(&d, "pipe.stl", 1.0, 0.06, 0.05);
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Pipe", "source": {"type": "discrete", "file": stl, "unit": "m"}}));
    run(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.02}, "placement": {"translate": [0.5, 0, 0]}}));
    let out = run(&mut s, "part.surface.close_openings", json!({"part": "Pipe", "name": "End"}));
    assert_eq!(out["surfaces"], json!(["Surface", "End 1", "End 2"]));
    assert_eq!((out["openings"].as_array().unwrap().len(), &out["openings"][0]["surface"]), (2, &json!("End 1")));
    assert!(out["next"].as_str().unwrap().contains("region.set"));
    assert!(execute(&mut s, "part.surface.close_openings", json!({"part": "Pipe"})).unwrap_err().message.contains("closed already"));
    assert!(execute(&mut s, "part.surface.close_openings", json!({"part": "Ball"})).unwrap_err().message.contains("no hollow"));
    run(&mut s, "part.surface.rename", json!({"part": "Pipe", "from": "End 2", "to": "Far end"}));
    run(&mut s, "part.surface.rename", json!({"part": "Pipe", "from": "Surface", "to": "Wall"}));
    // the ball is a body in the pipe's fluid
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    assert_eq!((&out["inside"]["bodies"], out["inside"]["openings"].as_array().unwrap().len()), (&json!(1), 2));
    assert_eq!(boundaries(&s), [("Inlet".to_string(), vec!["Pipe/End 1".to_string()]), ("Outlet".into(), vec!["Pipe/Far end".into()]), ("Part surface".into(), vec!["Pipe/Wall".into(), "Ball/Surface".into()])]);
    // a boundary of your own on a lid is told when the lid goes
    run(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "surfaces": []}));
    run(&mut s, "boundary.add", json!({"region": "Tunnel", "boundary": {"name": "Vent", "surfaces": ["Pipe/Far end"], "type": "outlet", "pressure": 0.0}}));
    let out = run(&mut s, "part.surface.close_openings", json!({"part": "Pipe", "remove": true}));
    assert_eq!((&out["removed"], &out["surfaces"]), (&json!(["End 1", "Far end"]), &json!(["Wall"])));
    assert!(out["warning"].as_str().unwrap().contains("boundary \"Vent\" still names a lid"), "{out}");
    assert_eq!(s.case.tunnel.parts[0].surface_ops.len(), 1, "the wall keeps its name");
    let _ = std::fs::remove_dir_all(&d);
}
