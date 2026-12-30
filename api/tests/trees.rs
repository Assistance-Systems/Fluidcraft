// SPDX-License-Identifier: AGPL-3.0-or-later
//! Trees in the wind, through the command layer (what an agent does over MCP, and Studio): a
//! house on the ground of a wind tunnel under a logarithmic wind, with and without a shelter
//! belt upwind of it, meshed and run with the automated mesh; the advice, the checks and the
//! words.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::PathBuf;

fn folder(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-trees-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// A house of 8 × 12 × 6 m on the ground, in a wind of 8 m/s at 10 m over farmland, with the
/// finite-volume solver and the k-ω SST model.
fn house(tag: &str) -> (Session, PathBuf) {
    let dir = folder(tag);
    let stl = dir.join("house.stl");
    let p = |i: usize| [0, 1, 2].map(|a| [[-4.0, -6.0, 0.0], [4.0, 6.0, 6.0]][i >> a & 1][a]);
    let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    let tris: Vec<_> = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).map(|t| t.map(p)).collect();
    fluidcraft::stl::write_stl(&stl, &tris).unwrap();
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 8.0, "ground": true}}));
    run(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
    run(&mut s, "case.set", json!({"out": dir.join("out")}));
    run(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let floor = "Tunnel sides \u{2212}Z";
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": floor, "type": "wall"}));
    run(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": floor, "roughness": {"type": "roughness_length", "length": 0.05}}));
    run(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.05}}));
    (s, dir)
}

/// The drag coefficient of the house after a short run, and what the run said.
fn drag(s: &mut Session) -> (f64, Value) {
    let errors: Vec<_> = s.issues().into_iter().filter(|i| i.is_error()).collect();
    assert!(errors.is_empty(), "{errors:?}");
    run(s, "run.start", json!({}));
    let st = run(s, "run.status", json!({"wait_s": 600, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    (st["reports"]["Drag coefficient"]["latest"].as_f64().unwrap(), st)
}

/// The advice on plants the case gets now.
fn advice(s: &mut Session) -> Vec<Value> {
    let a = run(s, "advice.list", json!({}));
    a["advice"].as_array().unwrap().iter().filter(|a| a["rule"].as_str().unwrap().starts_with("bp.vegetation.")).cloned().collect()
}

/// The number before `unit` that follows `after` in `text`.
fn number(text: &str, after: &str, unit: &str) -> f64 {
    let rest = &text[text.find(after).unwrap_or_else(|| panic!("no {after:?} in {text}")) + after.len()..];
    rest[..rest.find(unit).unwrap()].trim().parse().unwrap_or_else(|e| panic!("{e}: {rest}"))
}

#[test]
fn a_shelter_belt_takes_the_wind_off_the_house_behind_it() {
    let (mut s, dir) = house("shelter");
    // a tunnel with twice the length of the house in front of it and beside it
    let room = json!({"automatic": false, "unit": "part_lengths", "x_min": 2.0, "x_max": 6.0, "y_min": 2.0, "y_max": 2.0, "z_min": 0.0, "z_max": 2.0});
    run(&mut s, "region.set", json!({"name": "Tunnel", "domain": room}));
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    for (field, value) in [("base_size", json!("4 m")), ("surface_size", json!("1 m")), ("prism_layers", json!(0))] {
        run(&mut s, "value.set", json!({"node": mesh, "field": field, "value": value}));
    }
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 120}}));
    // spruces 8 m high, 4 m deep and 28 m wide, 14 m in front of the house
    run(
        &mut s,
        "zone.add",
        json!({"region": "Tunnel", "zone": {"name": "Belt", "shape": {"type": "box", "min": [-22.0, -14.0, 0.0], "max": [-18.0, 14.0, 8.0]},
            "model": {"type": "vegetation", "plant": "spruce"}}}),
    );
    // the tunnel is made for the house: its inlet is 6 m in front of the trees, which leaves the
    // wind no room to turn aside for them. The advice says so, and its fix gives them five heights
    let a = advice(&mut s);
    assert!(a.len() == 1 && a[0]["rule"] == "bp.vegetation.room" && a[0]["severity"] == "warning", "{a:?}");
    assert!(a[0]["message"].as_str().unwrap().contains("\"Belt\" stand 6 m from the inlet (−X), 0.75 times their size of 8 m"), "{a:?}");
    run(&mut s, a[0]["fix"]["command"].as_str().unwrap(), a[0]["fix"]["params"].clone());
    assert_eq!(s.case.setup.regions.get(0).unwrap().domain.sides(), [58.0, 72.0, 48.0, 48.0, 0.0, 42.0]);
    assert!(advice(&mut s).is_empty(), "{:?}", advice(&mut s));

    let (sheltered, st) = drag(&mut s);
    run(&mut s, "setup.delete", json!({"kind": "zone", "region": "Tunnel", "name": "Belt"}));
    let (open, _) = drag(&mut s);
    println!("Cd {open:.3} in the open, {sheltered:.3} behind the belt");
    assert!(sheltered < 0.65 * open, "{sheltered} against {open}");
    // the force on the belt: a porous screen that takes K = 2 C_d a L = 1.6 dynamic pressures of
    // the wind that blows through it has C_D = K/(1 + K/4)² = 0.82 (G. I. Taylor 1944, ARC R&M
    // 2236), on the mean U² of the wind over its height
    let text = st.to_string();
    let (force, among) = (number(&text, "Zone Belt: force x ", " N"), number(&text, "mean speed among the leaves ", " m/s"));
    let wind = |z: f64| 8.0 * ((z + 0.05) / 0.05_f64).ln() / (10.05_f64 / 0.05).ln();
    let mean = |f: &dyn Fn(f64) -> f64| (0..800).map(|i| f(8.0 * (i as f64 + 0.5) / 800.0)).sum::<f64>() / 800.0;
    let taylor = 1.6 / 1.4_f64.powi(2) * 0.5 * s.case.tunnel.rho * mean(&|z| wind(z).powi(2)) * 28.0 * 8.0;
    println!("force {force:.0} N of {taylor:.0} N, {:.3} of the wind among the leaves", among / mean(&wind));
    assert!((force / taylor - 1.0).abs() < 0.1, "{force} N against {taylor} N");
    assert!((among / mean(&wind) - 1.0 / 1.4).abs() < 0.05, "{among} m/s");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_trees_stay_when_the_wind_changes_and_the_advice_knows_them() {
    let (mut s, dir) = house("wind");
    let tree = json!({"name": "Linden", "shape": {"type": "cylinder", "centre": [-12.0, 3.0, 6.5], "axis": [0.0, 0.0, 1.0], "radius": 3.0, "length": 7.0},
        "model": {"type": "vegetation", "plant": "tree"}});
    run(&mut s, "zone.add", json!({"region": "Tunnel", "zone": tree}));
    // another wind keeps it
    run(&mut s, "case.set", json!({"speed": 12.0}));
    let zones = |s: &Session| s.case.setup.regions.get(0).unwrap().zones.iter().map(|z| z.name.clone()).collect::<Vec<_>>();
    assert_eq!(zones(&s), ["Linden"]);
    // so does the case file
    let file = dir.join("street.fluidcraft.toml");
    run(&mut s, "case.save", json!({"path": file}));
    let mut again = Session::default();
    run(&mut again, "case.open", json!({"path": file}));
    assert_eq!(zones(&again), ["Linden"]);
    assert_eq!(serde_json::to_value(&again.case.setup.regions).unwrap(), serde_json::to_value(&s.case.setup.regions).unwrap());
    // the density-based solver has no trees: the advice says so, and its fix is the solver that has
    let solver = |s: &mut Session| advice(s).into_iter().filter(|a| a["rule"] == "bp.vegetation.solver").collect::<Vec<_>>();
    assert!(solver(&mut s).is_empty());
    run(&mut s, "solver.set", json!({"method": {"method": "fv_density"}}));
    let a = solver(&mut s);
    assert!(a.len() == 1 && a[0]["message"].as_str().unwrap().contains("Linden"), "{a:?}");
    let fix = &a[0]["fix"];
    run(&mut s, fix["command"].as_str().unwrap(), fix["params"].clone());
    assert!(solver(&mut s).is_empty() && zones(&s) == ["Linden"]);
    // the lattice Boltzmann solver has them too, and gets the same advice on the room around them
    run(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "cumulant"}}));
    let a = advice(&mut s);
    let has = |rule: &str| a.iter().any(|a| a["rule"] == rule);
    assert!(!has("bp.vegetation.solver") && has("bp.vegetation.room"), "{a:?}");
    let _ = std::fs::remove_dir_all(&dir);
}
