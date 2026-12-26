// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solid parts that touch, through the command layer: a chip on a circuit board in an air stream,
//! meshed and run with the automated mesh, with thermal paste between the two.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::io::Write;
use std::path::{Path, PathBuf};

fn folder(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-contact-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A box between `lo` and `hi`, mm, as an STL file of one solid.
fn box_stl(dir: &Path, name: &str, lo: [f64; 3], hi: [f64; 3]) -> PathBuf {
    let p = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] });
    let stl = dir.join(format!("{name}.stl"));
    let mut f = std::fs::File::create(&stl).unwrap();
    writeln!(f, "solid").unwrap();
    for q in [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]] {
        for t in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
            writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
            for v in t.map(p) {
                writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
            }
            writeln!(f, "endloop\nendfacet").unwrap();
        }
    }
    writeln!(f, "endsolid").unwrap();
    stl
}

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// A chip of 20 × 20 × 4 mm that makes 5 W on a board of 60 × 40 × 2 mm, in air at 5 m/s along the
/// board, both solids that conduct.
fn chip_on_board(tag: &str) -> (Session, PathBuf) {
    let d = folder(tag);
    let files = [("Board", [0.0, 0.0, 0.0], [60.0, 40.0, 2.0]), ("Chip", [20.0, 10.0, 2.0], [40.0, 30.0, 6.0])];
    let files: Vec<Value> = files.iter().map(|(n, lo, hi)| json!({"path": box_stl(&d, n, *lo, *hi), "unit": "mm"})).collect();
    let mut s = Session::default();
    run(&mut s, "geometry.import", json!({"files": files}));
    run(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    run(&mut s, "case.set", json!({"speed": 5.0, "out": d.join("out")}));
    let physics = s.case.setup.physics.get(0).unwrap().name.clone();
    run(&mut s, "energy.set", json!({"physics": physics, "energy": {"initial_temperature": 293.15}}));
    run(&mut s, "solid.add", json!({"solid": {"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper", "heat_source": {"type": "total", "value": 5.0}}}));
    run(&mut s, "solid.add", json!({"solid": {"name": "Board", "shape": {"type": "part", "part": "Board"}, "material": "Aluminium"}}));
    (s, d)
}

/// The number before `unit` that follows `after` in `text`.
fn number(text: &str, after: &str, unit: &str) -> f64 {
    let rest = &text[text.find(after).unwrap_or_else(|| panic!("no {after:?} in {text}")) + after.len()..];
    rest[..rest.find(unit).unwrap()].trim().parse().unwrap_or_else(|e| panic!("{e}: {rest}"))
}

#[test]
fn a_chip_on_a_board_cools_through_both() {
    let (mut s, d) = chip_on_board("run");
    // thermal paste, 0.1 mm of 1 W/(m·K)
    run(&mut s, "solid.contact", json!({"solids": ["Chip", "Board"], "contact": {"type": "layer", "thickness": 1e-4, "conductivity": 1.0}}));
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    // (thin layers at the walls: cells of 2 mm there are as thick as the boundary layer, and without
    // the layers they hold the heat back to 50 K)
    for (field, value) in [("base_size", json!("16 mm")), ("surface_size", json!("2 mm")), ("prism_layers", json!(3))] {
        run(&mut s, "value.set", json!({"node": mesh, "field": field, "value": value}));
    }
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 60}}));
    let errors: Vec<_> = s.issues().into_iter().filter(|i| i.is_error()).collect();
    assert!(errors.is_empty(), "{errors:?}");
    run(&mut s, "run.start", json!({}));
    let st = run(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let text = st.to_string();
    // the air flows past them: the drag of a blunt body with some friction along the board
    let drag = st["reports"]["Drag coefficient"]["latest"].as_f64().unwrap();
    assert!((0.5..1.5).contains(&drag), "{drag}");
    // the 5 W of the chip leave it for the air and for the board, which passes its share on
    let chip = number(&text, "Solid Chip: ", " W into the fluid");
    let down = number(&text, &format!("{chip:.4} W into the fluid, "), " W to Board");
    let board = number(&text, "Solid Board: ", " W into the fluid");
    assert!(((chip + down) / 5.0 - 1.0).abs() < 1e-3, "{chip} W and {down} W");
    assert!((board / down - 1.0).abs() < 0.01, "{board} W of {down} W");
    // R″ = t/k = 1e-4 m²·K/W over 4 cm²: the step in temperature between them
    let step = number(&text, "a step of ", " K over");
    assert!((step / (down * 1e-4 / 4e-4) - 1.0).abs() < 0.02, "{step} K for {down} W");
    // a laminar plate as long as the board has h = 0.664 k/L √Re Pr^⅓ = 36 W/(m²·K) at this speed
    // (Incropera & DeWitt, §7.2.1), so their 51 cm² in the air get 27 K warmer than it
    let warmer = number(&text, " K on Chip and ", " K on Board") - 293.15;
    assert!((warmer / 27.0 - 1.0).abs() < 0.25, "{warmer} K above the air");
    let _ = std::fs::remove_dir_all(&d);
}
