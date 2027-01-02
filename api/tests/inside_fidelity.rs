// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid inside the parts with what every case has from the start: a fidelity that sizes its mesh
//! and ends its run, the cells told before there is a mesh, the answer after the run, and the check
//! for what the mesh lost of a part.

use fluidcraft::case::{Case, StopKind};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

const N: usize = 48;

/// A pipe along x whose bore has the radius `bore` gives at each x, with a wall 2 mm thick at its
/// widest: its outside is a cylinder.
fn pipe(dir: &Path, bore: &[(f64, f64)]) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let outer = bore.iter().map(|p| p.1).fold(0.0, f64::max) + 0.002;
    let (first, last) = (bore[0].0, bore[bore.len() - 1].0);
    // once round the wall's section: along the bore and back along the outside
    let mut ring = bore.to_vec();
    ring.extend([(last, outer), (first, outer)]);
    let at = |(x, r): (f64, f64), k: usize| {
        let a = std::f64::consts::TAU * (k % N) as f64 / N as f64;
        [x, r * a.cos(), r * a.sin()]
    };
    let mut tris = vec![];
    for (i, &p) in ring.iter().enumerate() {
        let q = ring[(i + 1) % ring.len()];
        for k in 0..N {
            let (a, b, c, d) = (at(p, k), at(q, k), at(q, k + 1), at(p, k + 1));
            tris.extend([[a, b, c], [a, c, d]]);
        }
    }
    let stl = dir.join("pipe.stl");
    fluidcraft::stl::write_stl(&stl, &tris).unwrap();
    stl
}

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// A Draft around a pipe of that bore, at 0.02 m/s.
fn around(tag: &str, bore: &[(f64, f64)]) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-inside-fidelity-{tag}-{}", std::process::id()));
    let stl = pipe(&dir, bore);
    let mut s = Session::default();
    s.case = Case::starting(Default::default());
    run(&mut s, "parts.add", json!({"name": "Pipe", "source": {"type": "discrete", "file": stl, "unit": "m"}}));
    run(&mut s, "case.set", json!({"speed": 0.02, "out": dir.join("out")}));
    run(&mut s, "case.level", json!({"level": "draft"}));
    (s, dir)
}

/// Water inside it instead.
fn inside(s: &mut Session) {
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    run(s, "region.set", json!({"name": region, "domain": {"fluid": "inside"}}));
    run(s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}}));
}

/// What the run is watched for to end it, and how closely.
fn watched(s: &Session) -> Vec<(String, f64)> {
    s.case.stopping.iter().filter_map(|c| if let StopKind::Asymptotic { report, tolerance, .. } = &c.kind { Some((report.clone(), *tolerance)) } else { None }).collect()
}

#[test]
fn the_fidelity_goes_with_the_fluid_and_the_answer_is_the_pressure_drop() {
    let (mut s, dir) = around("goes", &[(0.0, 0.01), (0.1, 0.01)]);
    assert_eq!(watched(&s), [("Drag coefficient".to_string(), 0.01)]);
    inside(&mut s);
    // nothing of the flow around the part is left to watch
    assert_eq!(s.case.reports.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(), ["Pressure drop"]);
    assert_eq!(watched(&s), [("Pressure drop".to_string(), 0.01)]);
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    let base = |s: &mut Session| run(s, "value.explain", json!({"node": mesh, "field": "base_size"}));
    let draft = base(&mut s).to_string();
    assert!(draft.contains("Draft") && draft.contains("hydraulic diameter"), "{draft}");
    // the run ends by itself, and what it found is the pressure drop
    run(&mut s, "run.start", json!({}));
    let st = run(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let answer = &st["answer"];
    assert_eq!((&answer["values"][0]["report"], &answer["trend"]), (&json!("Pressure drop"), &json!("settled")), "{answer}");
    // Hagen and Poiseuille's, and what the flow needs to take its shape, for the total pressure
    let drop = st["reports"]["Pressure drop"]["latest"].as_f64().unwrap();
    let friction = 32.0 * 1.002e-3 * 0.02 * 0.1 / 0.02f64.powi(2);
    assert!((1.0..3.0).contains(&(drop / friction)), "{drop} Pa, friction alone {friction} Pa");
    // a finer fidelity, and back around the pipe
    run(&mut s, "case.level", json!({"level": "standard"}));
    assert_eq!(watched(&s), [("Pressure drop".to_string(), 0.005)]);
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    run(&mut s, "region.set", json!({"name": region, "domain": {"fluid": "around", "automatic": true}}));
    assert_eq!(watched(&s), [("Drag coefficient".to_string(), 0.005)]);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_cells_told_for_the_inside_are_about_the_cells_made() {
    // a straight pipe, one with a throat a third as wide, where the narrow passage has finer cells, and one with a ball in
    // it that leaves half a millimetre free: the pipe's wall beside that gap has finer cells as well
    let straight = [(0.0, 0.01), (0.1, 0.01)];
    let throat = [(0.0, 0.01), (0.04, 0.01), (0.055, 0.0033), (0.065, 0.0033), (0.08, 0.01), (0.12, 0.01)];
    for (tag, bore, ball) in [("straight", &straight[..], false), ("throat", &throat[..], false), ("ball", &straight[..], true)] {
        let (mut s, dir) = around(tag, bore);
        if ball {
            run(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.0095}, "placement": {"translate": [0.05, 0.0, 0.0]}}));
        }
        inside(&mut s);
        let mut before = 0.0;
        for level in ["draft", "standard"] {
            run(&mut s, "case.level", json!({"level": level}));
            let told = run(&mut s, "mesh.status", json!({}))["planned_cells"].as_f64().unwrap();
            let made = run(&mut s, "mesh.make", json!({}))["cells"].as_f64().unwrap();
            println!("{tag}, {level}: told {told}, made {made}, {:.2}", told / made);
            assert!((0.75..1.33).contains(&(told / made)), "{tag}, {level}: told {told}, made {made}");
            // (the throat's walls keep the cells that go across it, so its mesh grows by less than a straight pipe's)
            assert!(told > 2.0 * before, "{tag}, {level}");
            before = told;
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn a_wire_in_the_pipe_too_thin_for_the_mesh_is_told() {
    let (mut s, dir) = around("wire", &[(0.0, 0.01), (0.1, 0.01)]);
    let part = |name: &str, size: [f64; 3]| json!({"name": name, "source": {"type": "box", "size": size}, "placement": {"translate": [0.05, 0.0, 0.0]}});
    run(&mut s, "parts.add", part("Wire", [1e-4, 1e-4, 0.008]));
    inside(&mut s);
    let e = execute(&mut s, "mesh.make", json!({}));
    let told = e.map(|o| o.json.to_string()).unwrap_or_else(|e| e.message);
    assert!(told.contains("Wire is not in the mesh"), "{told}");
    run(&mut s, "parts.delete", json!({"name": "Wire"}));
    // the pipe itself is around the fluid, not in it, and a plate is in the mesh however thin it is
    for thick in [1e-4, 6e-3] {
        run(&mut s, "parts.add", part("Plate", [thick, 0.008, 0.008]));
        let told = run(&mut s, "mesh.make", json!({})).to_string();
        assert!(!told.contains("missing from the mesh") && !told.contains("not in the mesh"), "{thick}: {told}");
        run(&mut s, "parts.delete", json!({"name": "Plate"}));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
