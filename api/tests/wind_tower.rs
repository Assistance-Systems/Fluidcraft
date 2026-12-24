// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wind people on foot meet round a tower among low blocks, against the wind tunnel of Tominaga & Shirzadi (2021):
//! nine cubes with a side H of 0.1 m, H apart, the middle one three times as tall, and the mean wind at 105 points 0.1 H
//! above the ground, measured in the run as a study of the wind comfort measures it. `validation/fv-wind-tower` has the
//! points, the wind that came in to the cubes, their source and what is asked of the run.

use fluidcraft::mean_wind::WindMean;
use fluidcraft_api::run::{RunRequest, RunState};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::sync::Arc;
use std::time::Duration;

/// The side of the cubes, m, and the wind that comes in at that height, m/s.
const H: f64 = 0.1;
const U_H: f64 = 3.1;
/// The roughness length of the wind tunnel's ground, m.
const ROUGH: f64 = 0.0002;

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// The rows of a file of numbers with a line that names them, after its notes.
fn rows(text: &str) -> Vec<Vec<f64>> {
    text.lines().filter(|l| !l.starts_with('#')).skip(1).map(|l| l.split(',').map(|c| c.parse().unwrap()).collect()).collect()
}

/// The points of the wind tunnel: x and y over H, and the speed over U_H.
fn measured() -> Vec<([f64; 2], f64)> {
    rows(include_str!("../../validation/fv-wind-tower/points.csv")).iter().map(|n| ([n[0], n[1]], n[2].hypot(n[3]).hypot(n[4]))).collect()
}

/// The wind that comes in at the height `z` over H: the mean speed over U_H and the turbulence energy over U_H², as
/// measured. Between two heights they follow the logarithm of the height, and below the lowest the wind of a neutral
/// boundary layer over the ground of the tunnel.
fn approach(z: f64) -> [f64; 2] {
    let r = rows(include_str!("../../validation/fv-wind-tower/approach.csv"));
    let (low, high) = (&r[0], &r[r.len() - 1]);
    let law = |z: f64| (z * H / ROUGH + 1.0).ln();
    if z <= low[0] {
        return [low[1] * law(z) / law(low[0]), low[2]];
    }
    let Some(i) = r.iter().position(|r| r[0] >= z) else { return [high[1], high[2]] };
    let f = (z / r[i - 1][0]).ln() / (r[i][0] / r[i - 1][0]).ln();
    [1, 2].map(|c| r[i - 1][c] + f * (r[i][c] - r[i - 1][c]))
}

/// A table of that wind over the inlet at `x`: the velocity, k, and the ω of a layer whose dissipation is √C_μ k dU/dz
/// (Tominaga et al. 2008).
fn inlet(x: f64) -> String {
    let mut text = String::from("X [m],Y [m],Z [m],Ux [m/s],Uy [m/s],Uz [m/s],k [m^2/s^2],omega [1/s]\n");
    for z in (0..61).map(|i| 0.02 * 1.12f64.powi(i)) {
        let ([u, k], d) = (approach(z), 0.02 * z);
        let shear = (approach(z + d)[0] - approach(z - d)[0]) * U_H / (2.0 * d * H);
        // above the layer the shear is gone, but not the turbulence
        let omega = shear.max(0.6) / 0.09f64.sqrt();
        for y in -36..=36 {
            text += &format!("{x},{},{},{},0,0,{},{omega}\n", 0.025 * y as f64, z * H, u * U_H, k.max(0.002) * U_H * U_H);
        }
    }
    text
}

/// The mean wind at the measured points, m/s, and what the run was: the steady solver with `cells` along the side of a
/// cube in the streets, at most twice as large a cell on the land round them, and at most `iterations` before it goes on
/// until the mean holds still.
fn computed(cells: f64, iterations: u32, points: &[([f64; 2], f64)]) -> (WindMean, String) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-wind-tower-{cells}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fine = H / cells;
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    for i in [-1.0, 0.0, 1.0] {
        for j in [-1.0, 0.0, 1.0] {
            let h = if i == 0.0 && j == 0.0 { 3.0 * H } else { H };
            let at = [2.0 * H * i, 2.0 * H * j, h / 2.0];
            run(&mut s, "parts.add", json!({"name": format!("Block {i} {j}"), "source": {"type": "box", "size": [H, H, h]}, "placement": {"translate": at}}));
        }
    }
    run(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
    // the tunnel is 1.8 m wide and high
    run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 1.0, "x_max": 2.5, "y_min": 0.65, "y_max": 0.65, "z_min": 0.0, "z_max": 1.5}}));
    run(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let ground = "Tunnel sides \u{2212}Z";
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": ground, "type": "wall"}));
    run(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": ground, "roughness": {"type": "roughness_length", "length": ROUGH}}));
    run(&mut s, "case.set", json!({"speed": U_H}));
    // the cubes begin 2.5 H in front of the middle, and the inlet is 1 m in front of them
    let file = dir.join("inlet.csv");
    std::fs::write(&file, inlet(-2.5 * H - 1.0)).unwrap();
    run(&mut s, "table.import", json!({"path": file, "name": "Approach"}));
    let table = |value: Value| json!({"name": "Approach", "x": "X", "y": "Y", "z": "Z", "value": value});
    run(&mut s, "boundary.profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": table(json!(["Ux", "Uy", "Uz"]))}}));
    run(&mut s, "boundary.turbulence_profile", json!({"region": "Tunnel", "name": "Inlet", "profile": {"table": table(json!(["k", "omega"])), "second": "omega"}}));
    // it starts from a wind near that one everywhere
    let start = format!("{} m/s * ln(max(z, 0 m) / {ROUGH} m + 1)", U_H / (H / ROUGH + 1.0).ln());
    run(&mut s, "region.initial", json!({"region": "Tunnel", "initial": {"type": "field", "velocity": [start, "0 m/s", "0 m/s"]}}));

    let mesh = format!("meshes/{}", s.case.solver.mesh);
    for (field, value) in [("base_size", json!(format!("{} m", 8.0 * fine))), ("surface_size", json!(format!("{fine} m"))), ("prism_layers", json!(0))] {
        run(&mut s, "value.set", json!({"node": mesh, "field": field, "value": value}));
    }
    for (name, min, max, size) in [
        ("Land", [-1.3, -1.0, 0.0], [1.2, 1.0, 0.04], 2.0 * fine),
        ("Streets", [-0.35, -0.35, 0.0], [0.45, 0.35, 0.13], fine),
        ("Tower", [-0.12, -0.12, 0.0], [0.25, 0.12, 0.35], 2.0 * fine),
    ] {
        run(&mut s, "mesh.zone.add", json!({"name": name, "shape": {"type": "box", "min": min, "max": max}, "size": size}));
    }
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": iterations}}));

    let n = run(&mut s, "mesh.generate", json!({}))["cells"].as_u64().unwrap();
    run(&mut s, "run.start", json!({}));
    let r = s.run.as_ref().unwrap();
    r.request(RunRequest::MeasureWind(Arc::new(points.iter().map(|([x, y], _)| [H * x, H * y, 0.1 * H]).collect())));
    let watch = r.watch();
    while r.progress(|p| p.state.active()) {
        watch.wait_end(Duration::from_secs(1));
    }
    let (state, step, reason, error, wind, seconds) = r.progress(|p| (p.state, p.step, p.reason.clone(), p.error.clone(), p.wind.clone(), p.elapsed_s));
    assert!(state == RunState::Finished, "{state:?}: {error:?}");
    drop(s);
    std::fs::remove_dir_all(&dir).unwrap();
    let wind = wind.expect("the run measures the wind");
    let told = format!("{n} cells, {step} iterations in {seconds:.0} s ({}); the two halves of the mean differ by {:.1} %", reason.unwrap_or_default(), 100.0 * wind.drift.unwrap());
    ((*wind).clone(), told)
}

/// How a run stands to the measurements: the ratio of the two means, the correlation, the share of the points within a
/// factor of two, and the share within 25 %.
fn agreement(measured: &[f64], computed: &[f64]) -> [f64; 4] {
    let n = measured.len() as f64;
    let mean = |v: &[f64]| v.iter().sum::<f64>() / n;
    let (a, b) = (mean(measured), mean(computed));
    let sum = |f: &dyn Fn(f64, f64) -> f64| measured.iter().zip(computed).map(|(m, c)| f(m - a, c - b)).sum::<f64>();
    let share = |f: &dyn Fn(f64) -> bool| measured.iter().zip(computed).filter(|(m, c)| f(*c / *m)).count() as f64 / n;
    let r = sum(&|m, c| m * c) / (sum(&|m, _| m * m) * sum(&|_, c| c * c)).sqrt();
    [b / a, r, share(&|q| (0.5..=2.0).contains(&q)), share(&|q| (0.75..=1.25).contains(&q))]
}

fn check(cells: f64, iterations: u32) {
    let points = measured();
    assert_eq!(points.len(), 105);
    let was: Vec<f64> = points.iter().map(|p| p.1).collect();
    let (wind, told) = computed(cells, iterations, &points);
    let is: Vec<f64> = wind.speed.iter().map(|u| *u as f64 / U_H).collect();
    println!("{told}");
    let [mean, r, twice, quarter] = agreement(&was, &is);
    let off = (was.iter().zip(&is).map(|(m, c)| (c - m) * (c - m)).sum::<f64>() / was.len() as f64).sqrt();
    println!("mean {mean:.3} of the measured, correlation {r:.3}, {:.1} % within a factor of two, {:.1} % within 25 %, root mean square {off:.3}", 100.0 * twice, 100.0 * quarter);
    // the streets in front of the tower and beside it, and its wake
    let place = |[x, y]: [f64; 2]| if x < -0.5 { 0 } else if x > 0.5 { 2 } else { assert!(y >= 0.5); 1 };
    let at = |p: usize| {
        let on: Vec<usize> = (0..points.len()).filter(|&i| place(points[i].0) == p).collect();
        let mean = |v: &[f64]| on.iter().map(|&i| v[i]).sum::<f64>() / on.len() as f64;
        (on.len(), mean(&was), mean(&is))
    };
    let parts = [0, 1, 2].map(at);
    for (name, (n, was, is)) in ["in front of the tower", "beside it", "behind it"].iter().zip(parts) {
        println!("{name}: {n} points, {was:.3} measured, {is:.3} computed, {:+.1} %", 100.0 * (is / was - 1.0));
    }
    // the uncertainty that the measurements are given with, and the deviation VDI 3783 part 9 allows a value
    assert!((mean - 1.0).abs() < 0.1 && r > 0.7 && twice > 0.9, "{mean} {r} {twice} {quarter}");
    assert!(parts.iter().all(|(_, was, is)| (is / was - 1.0).abs() < 0.25), "{parts:?}");
}

#[test]
fn the_points_are_those_of_the_wind_tunnel() {
    let p = measured();
    assert_eq!(p.len(), 105);
    // the calmest and the windiest, and one beside the other in the table
    assert!((p[0].1 - 0.7313).abs() < 1e-3 && p[8].0 == [-1.2, 1.4], "{p:?}");
    let same: Vec<f64> = p.iter().map(|p| p.1).collect();
    assert_eq!(agreement(&same, &same).map(|x| (x * 1e9).round() / 1e9), [1.0; 4]);
    let twice: Vec<f64> = same.iter().map(|x| 2.0 * x).collect();
    assert_eq!(agreement(&same, &twice).map(|x| (x * 1e9).round() / 1e9), [2.0, 1.0, 1.0, 0.0]);
    // the wind that comes in: 1 at the height H, less below it, and the measured values where it was measured
    assert!((approach(1.0)[0] - 1.0).abs() < 0.005 && approach(0.1)[0] < 0.75 && approach(0.02)[0] > 0.3, "{:?}", approach(1.0));
    assert_eq!([approach(0.15), approach(3.25), approach(20.0)], [[0.748, 0.0185], [1.3279, 0.0348], [1.736, 0.0046]]);
    assert_eq!(inlet(-1.25).lines().count(), 1 + 61 * 73);
}

#[test]
#[ignore = "192 000 cells: 5 to 10 minutes; `cargo xtask validate fv-wind-tower --tier standard` runs it"]
fn the_wind_round_a_tower_among_low_blocks() {
    check(10.0, 500);
}

#[test]
#[ignore = "553 000 cells: 20 to 40 minutes; `cargo xtask validate fv-wind-tower --tier full` runs it"]
fn the_same_on_finer_cells() {
    check(15.0, 450);
}
