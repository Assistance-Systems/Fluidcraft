// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean over time of the wind and of what it carries in a lattice Boltzmann run, through the commands (what Studio and an agent do), on
//! the CPU: from when on it is, that a picture and a report at a point read it, and that a case can go without it.

use fluidcraft_api::scenes::catalog;
use fluidcraft_api::{execute, Session};
use fluidcraft_case::scene::FieldRef;
use fluidcraft_post::derived::Evaluator;
use fluidcraft_post::interp::Sampler;
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn names(s: &Session) -> Vec<String> {
    catalog(&s.case, None).into_iter().map(|f| f.name).collect()
}

/// A stack 1 m wide and 3 m high in a wind of 4 m/s, which lets out air with smoke in it at its top, straight up. The plume swings.
fn stack(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Stack", "source": {"type": "cylinder", "radius": 0.5, "length": 3.0, "axis": "z"}}));
    ok(&mut s, "case.set", json!({"cells": 10, "device": "cpu", "speed": 4.0, "flow_throughs": 1.5, "out": dir.join("out")}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 3.0, "x_max": 6.0, "y_min": 3.0, "y_max": 3.0, "z_min": 3.0, "z_max": 4.0}}));
    ok(&mut s, "scalar.add", json!({"physics": "Fluid", "scalar": {"name": "Smoke", "unit": "g/m3", "diffusivity": 1e-5}}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Part surface"}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Part surface Top", "kind": {"type": "inlet", "speed": 4.0, "direction": [0.0, 0.0, 1.0]}}));
    ok(&mut s, "boundary.scalar", json!({"region": "Tunnel", "name": "Part surface Top", "scalar": "Smoke", "value": 2.0}));
    s
}

#[test]
fn a_report_at_a_point_reads_the_mean_of_the_wind_and_the_smoke() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-means-{}", std::process::id()));
    let mut s = stack(&dir);
    // (the case has the means before the run, and can go without them)
    let means = ["Mean velocity", "Mean pressure", "Velocity RMS", "Resolved turbulent kinetic energy", "Mean Smoke"];
    let has = |s: &Session| means.map(|m| names(s).iter().any(|n| n == m));
    assert_eq!(has(&s), [true; 5], "{:?}", names(&s));
    ok(&mut s, "scale_resolving.set", json!({"physics": "Fluid", "statistics": "off"}));
    assert_eq!(has(&s), [false; 5], "{:?}", names(&s));
    ok(&mut s, "scale_resolving.set", json!({"physics": "Fluid", "statistics": "on", "statistics_start": 1.5}));
    assert_eq!(has(&s), [true; 5], "{:?}", names(&s));
    // behind the stack, over its mouth: the field at each moment with its mean since then, and the field that holds the mean
    let at = [1.5, 0.0, 2.25];
    for (name, field, mean, component) in [("Wind", "Velocity", "Mean velocity", Some("x")), ("Smoke there", "Smoke", "Mean Smoke", None)] {
        let probe = |name: String, field: &str, over: Option<Value>| {
            let field = component.map_or(json!(field), |c| json!({"name": field, "component": c}));
            let mut r = json!({"name": name, "type": "probe", "at": at, "field": field});
            if let Some(over) = over {
                r["average_over"] = over;
            }
            json!({"report": r})
        };
        ok(&mut s, "report.add", probe(name.into(), field, None));
        ok(&mut s, "report.add", probe(format!("{name}, since then"), field, Some(json!({"since_time": 1.5}))));
        ok(&mut s, "report.add", probe(format!("{name}, its mean"), mean, None));
    }
    // the strongest suction of a gust, a field of the pictures made from the mean and from how far the pressure swings
    ok(&mut s, "field_function.add", json!({"function": {"name": "Suction", "expression": "${Mean pressure} - 3.5 * ${Pressure RMS}"}}));
    for (name, field) in [("Pressure", "Mean pressure"), ("Swings", "Pressure RMS")] {
        ok(&mut s, "report.add", json!({"report": {"name": format!("{name} there"), "type": "probe", "at": at, "field": field}}));
    }
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let notes = s.run.as_ref().unwrap().progress(|p| p.notes.clone());
    println!("{notes:?}");
    assert!(notes.iter().any(|n| n.contains("the mean of the flow over time is from 1.5")), "{notes:?}");
    let reports = ok(&mut s, "report.get", json!({}))["reports"].clone();
    let last = |name: &str| reports[name]["latest"].as_f64().unwrap_or_else(|| panic!("{name}: {reports}"));
    for (name, unit) in [("Wind", "m/s"), ("Smoke there", "g/m3")] {
        let [now, since, mean] = [last(name), last(&format!("{name}, since then")), last(&format!("{name}, its mean"))];
        println!("{name}: {now} at the end, {since} on the mean of the report, {mean} in the field that holds the mean, {unit}");
        assert_eq!(reports[&format!("{name}, its mean")]["unit"], unit);
        assert!((mean / since - 1.0).abs() < 0.03, "{name}: {mean} for {since}");
    }
    // the run's last fields have them too, and what is made from them
    let fields = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("fields");
    let there: Vec<String> = catalog(&s.case, Some(&fields)).into_iter().map(|f| f.name).collect();
    assert!(means.iter().chain(&["Suction"]).all(|m| there.iter().any(|n| n == m)), "{there:?}");
    let made = Evaluator::new(&fields, &s.case.field_functions.0);
    let suction = Sampler::scalar(&fields, &made, &FieldRef::new("Suction")).unwrap().at(at).expect("the point lies in the wind")[0];
    let [mean, swings] = ["Pressure there", "Swings there"].map(last);
    println!("pressure: {mean} Pa on the mean, swings of {swings} Pa, suction {suction} Pa");
    assert!(swings > 0.05 && (suction - (mean - 3.5 * swings)).abs() < 0.05 * swings, "{suction} for {mean} - 3.5 * {swings}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The side of the cube at Silsoe, m, the roughness length of the field that it stands on, and the wind at the height of the cube, m/s.
const SIDE: f64 = 6.0;
const ROUGH: f64 = 0.01;
const WIND: f64 = 10.0;

/// The cube at Silsoe in the wind, square on to a side, with `cells` along it in the innermost of its `boxes` of finer cells. The wind has
/// gusts of 20 %, as was measured there, as long as over such land, and passes `passes` times. The means are over the last half of the run.
fn cube(dir: &std::path::Path, [cells, boxes]: [usize; 2], passes: f64, gpu: bool) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    ok(&mut s, "parts.add", json!({"name": "Cube", "source": {"type": "box", "size": [SIDE, SIDE, SIDE]}, "placement": {"translate": [0.0, 0.0, 0.5 * SIDE]}}));
    ok(&mut s, "solver.set", json!({"method": {"method": "lbm", "collision": "cumulant", "gpu": gpu}}));
    // 5 sides of the cube before, beside and over it, and 10 behind
    let room = json!({"unit": "metres", "x_min": 5.0 * SIDE, "x_max": 10.0 * SIDE, "y_min": 5.0 * SIDE, "y_max": 5.0 * SIDE, "z_min": 0.0, "z_max": 5.0 * SIDE});
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": room}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let ground = "Tunnel sides \u{2212}Z";
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": ground, "type": "wall"}));
    ok(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": ground, "roughness": {"type": "roughness_length", "length": ROUGH}}));
    let refinement = json!({"mode": if boxes == 0 { "off" } else { "fixed" }, "levels": boxes, "margin": 0.5, "wake": 1.0});
    ok(&mut s, "case.set", json!({"speed": WIND, "cells": cells, "flow_throughs": passes, "refinement": refinement}));
    let wind = json!({"reference_height": SIDE, "roughness_length": ROUGH, "gusts": {"intensity": 0.2}});
    ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": wind}));
    let fluid = s.case.setup.physics.0[0].name.clone();
    ok(&mut s, "scale_resolving.set", json!({"physics": fluid, "statistics": "on", "statistics_start": 0.5 * passes * 16.0 * SIDE / WIND}));
    s
}

/// Where a tap sits, as the far wall of the cell beside the wall it is on: the line goes up the middle of the front (0 to 1), over
/// the roof (1 to 2) and down the back (2 to 3), and `half` is half a cell.
fn tap_at(along: f64, half: f64) -> [f64; 2] {
    match along {
        a if a < 1.0 => [-0.5 * SIDE - half, a * SIDE],
        a if a < 2.0 => [(a - 1.5) * SIDE, SIDE + half],
        a => [0.5 * SIDE + half, (3.0 - a) * SIDE],
    }
}

/// Runs it and prints the pressure along the line up the middle of the front (0 to 1), over the roof (1 to 2) and down the back (2 to 3),
/// against `validation/fv-silsoe-cube/reference_taps.csv` (Richards, Hoxey & Short 2001): the mean and how far it swings, over the dynamic
/// pressure of the wind at the height of the cube. Gives the means of the three faces, computed and measured.
fn pressures(of: [usize; 2], passes: f64, gpu: bool) -> [[f64; 2]; 3] {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-cube-{}-{}-{}", of[0], of[1], std::process::id()));
    let mut s = cube(&dir, of, passes, gpu);
    ok(&mut s, "run.start", json!({}));
    let st = loop {
        let st = ok(&mut s, "run.status", json!({"wait_s": 60, "until_end": true}));
        if st["state"] != "running" && st["state"] != "queued" && st["state"] != "preparing" {
            break st;
        }
    };
    assert_eq!(st["state"], "finished", "{st}");
    println!("{:?} cells, {passes} passes: {} steps; {:?}", of, st["step"], s.run.as_ref().unwrap().progress(|p| p.notes.clone()));
    let fields = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("fields");
    let [mean, swings] = ["Mean pressure", "Pressure RMS"].map(|f| Sampler::scalar(&fields, &*fields, &FieldRef::new(f)).unwrap());
    let q = 0.5 * s.case.tunnel.rho * WIND * WIND;
    // in the middle of the cells beside the wall
    let half = 0.5 * SIDE / of[0] as f64;
    let taps = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../validation/fv-silsoe-cube/reference_taps.csv")).unwrap();
    let taps: Vec<[f64; 2]> = taps.lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split_once(',').unwrap()).map(|(a, b)| [a.parse().unwrap(), b.parse().unwrap()]).collect();
    let mut faces = [[0.0; 3]; 3];
    for [along, measured] in taps {
        let [x, z] = tap_at(along, half);
        let here = |of: &Sampler<1>| [-1.0, 1.0].map(|side| of.at([x, side * half, z]).expect("the point lies in the wind")[0] / q).iter().sum::<f64>() / 2.0;
        let (mean, swings) = (here(&mean), here(&swings));
        println!("  {along:.3}: {mean:+.3} and swings of {swings:.3}, measured {measured:+.3}");
        let face = &mut faces[along as usize];
        *face = [face[0] + mean, face[1] + measured, face[2] + 1.0];
    }
    // (the pressures are over that of the outlet; that of the wind round the cube is what a measurement holds them against, and
    // away from the cube the two are the same within 0.05 of the dynamic pressure)
    let away = [[-4.0, 0.0, 1.0], [-4.0, 4.0, 1.0], [0.0, 4.0, 1.0], [0.0, -4.0, 1.0], [4.0, 4.0, 1.0]].map(|p| {
        let is = mean.at(p.map(|v| v * SIDE)).expect("the point lies in the wind")[0] / q;
        println!("  in the wind at {p:?} sides: {is:+.3}");
        is
    });
    assert!(away.iter().all(|v| v.abs() < 0.05), "the mean pressure away from the cube: {away:?}");
    let _ = std::fs::remove_dir_all(&dir);
    let faces = faces.map(|[mean, measured, n]| [mean / n, measured / n]);
    for (name, [mean, measured]) in ["front", "roof", "back"].iter().zip(faces) {
        println!("the {name}: {mean:+.3}, measured {measured:+.3}");
    }
    faces
}

/// Runs it and holds the front, the roof and the back against the measurements of `validation/lbm-silsoe-cube`, each `within` a
/// share of its own measured value. On 16 cells along the cube that is 15, 45 and 40 %, which is what cells of that size give and
/// less than a study should ask for: the suction over the roof is a third too weak, because the bubble where the flow lets go of
/// the front edge has two or three cells to stand in (the steady finite volumes are 41 % too weak there, `fv-silsoe-cube`). On 8
/// cells it is only a watch for breakage: the pressure is read in the middle of the cell beside the wall, which is half a cell out,
/// and there the front comes out two fifths too weak.
fn holds(of: [usize; 2], passes: f64, within: [f64; 3]) {
    let faces = pressures(of, passes, false);
    let off = |[is, was]: [f64; 2]| (is / was - 1.0).abs();
    for (name, (face, within)) in ["the front", "the roof", "the back"].iter().zip(faces.iter().zip(within)) {
        assert!(off(*face) < within, "{name} is {:+.1} % off, over {:.0} %: {faces:?}", 100.0 * (face[0] / face[1] - 1.0), 100.0 * within);
    }
}

/// The taps are the sixteen of the cube, in order from the foot of the front, over the roof and down the back, and each one sits
/// on the face it belongs to.
#[test]
fn the_taps_are_those_of_the_cube() {
    let taps = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../validation/fv-silsoe-cube/reference_taps.csv")).unwrap();
    let taps: Vec<[f64; 2]> = taps.lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split_once(',').unwrap()).map(|(a, b)| [a.parse().unwrap(), b.parse().unwrap()]).collect();
    assert_eq!(taps.len(), 16);
    assert!(taps.windows(2).all(|w| w[0][0] < w[1][0]), "{taps:?}");
    // the front is pressed on and the roof and the back are sucked
    let (pressed, sucked): (Vec<f64>, Vec<f64>) = taps.iter().map(|t| t[1]).partition(|v| *v > 0.0);
    assert_eq!(pressed.len(), 6);
    assert!(pressed.iter().all(|v| (0.5..0.9).contains(v)) && sucked.iter().all(|v| (-1.2..-0.3).contains(v)), "{taps:?}");
    // a quarter of a cell is half a cell with 32 of them along the cube
    let half = 0.5 * SIDE / 32.0;
    let [[xf, zf], [xr, zr], [xb, zb]] = [0.105, 1.414, 2.757].map(|a| tap_at(a, half));
    assert!((xf + 0.5 * SIDE + half).abs() < 1e-9 && (zf - 0.105 * SIDE).abs() < 1e-9, "{xf} {zf}");
    assert!((xr + 0.086 * SIDE).abs() < 1e-3 && (zr - SIDE - half).abs() < 1e-9, "{xr} {zr}");
    assert!((xb - 0.5 * SIDE - half).abs() < 1e-9 && (zb - 0.243 * SIDE).abs() < 1e-3, "{xb} {zb}");
}

#[test]
#[ignore = "eleven minutes on four cores: cargo xtask validate lbm-silsoe-cube --tier standard"]
fn the_mean_pressures_on_a_cube_on_coarse_cells() {
    holds([8, 1], 20.0, [0.5, 0.6, 0.45]);
}

#[test]
#[ignore = "two and a half hours on four cores: cargo xtask validate lbm-silsoe-cube --tier full"]
fn the_mean_pressures_on_a_cube_in_the_wind() {
    holds([16, 1], 20.0, [0.15, 0.45, 0.4]);
}
