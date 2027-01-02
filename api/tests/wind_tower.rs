// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wind people on foot meet round a tower among low blocks, against the wind tunnel of Tominaga & Shirzadi (2021):
//! nine cubes with a side H of 0.1 m, H apart, the middle one three times as tall, and the mean wind at 105 points 0.1 H
//! above the ground and how much it swings there, measured in the run as a study of the wind comfort measures it.
//! `validation/fv-wind-tower` has the points, the wind that came in to the cubes, their source and what is asked of the
//! run. `validation/lbm-wind-tower` has the same on a lattice, with the gusts of the wind and the law of the wall.

use fluidcraft::mean_wind::WindMean;
use fluidcraft_api::run::{RunRequest, RunState};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::wind_comfort::gust_equivalent;
use fluidcraft_post::interp::Sampler;
use fluidcraft_post::FieldSet;
use serde_json::{json, Value};
use std::path::Path;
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

/// A point of the wind tunnel.
#[derive(Clone, Copy)]
struct Point {
    /// x and y over H.
    at: [f64; 2],
    /// The mean velocity over U_H, and the variances of its three parts over U_H².
    velocity: [f64; 3],
    variances: [f64; 3],
}

impl Point {
    /// What a steady run gives: the speed of the mean velocity, and the standard deviation of a wind that swings as much
    /// in every direction with the same energy.
    fn steady(&self) -> [f64; 2] {
        let [u, v, w] = self.velocity;
        [u.hypot(v).hypot(w), (self.variances.iter().sum::<f64>() / 3.0).sqrt()]
    }

    /// What a run in time gives, and an anemometer: the mean and the standard deviation of the speed. The square of the
    /// speed has the mean of the measured velocity and variances, and the speed the one it has when the three parts of
    /// the velocity swing each by itself, by the bell curve.
    fn in_time(&self) -> [f64; 2] {
        // four standard deviations to either side, in steps of a sixth
        let bell: Vec<(f64, f64)> = (-24..=24).map(|i| f64::from(i) / 6.0).map(|t| (t, (-0.5 * t * t).exp())).collect();
        let whole: f64 = bell.iter().map(|b| b.1).sum();
        let part = |a: usize| -> Vec<(f64, f64)> { bell.iter().map(|(t, w)| ((self.velocity[a] + self.variances[a].sqrt() * t).powi(2), w / whole)).collect() };
        let [x, y, z] = [0, 1, 2].map(part);
        let flat: Vec<(f64, f64)> = x.iter().flat_map(|(u, a)| y.iter().map(move |(v, b)| (u + v, a * b))).collect();
        let mean: f64 = z.iter().map(|(w, c)| flat.iter().map(|(uv, ab)| ab * c * (uv + w).sqrt()).sum::<f64>()).sum();
        let square: f64 = (0..3).map(|a| self.velocity[a].powi(2) + self.variances[a]).sum();
        [mean, (square - mean * mean).sqrt()]
    }
}

/// The points of the wind tunnel.
fn measured() -> Vec<Point> {
    let point = |n: &Vec<f64>| Point { at: [n[0], n[1]], velocity: [n[2], n[3], n[4]], variances: [n[5], n[6], n[7]] };
    rows(include_str!("../../validation/fv-wind-tower/points.csv")).iter().map(point).collect()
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

/// The nine cubes in a tunnel that has the room `x`, `side` and `above` round them, m.
fn blocks(dir: &Path, method: Value, x: [f64; 2], side: f64, above: f64) -> Session {
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    for i in [-1.0, 0.0, 1.0] {
        for j in [-1.0, 0.0, 1.0] {
            let h = if i == 0.0 && j == 0.0 { 3.0 * H } else { H };
            let at = [2.0 * H * i, 2.0 * H * j, h / 2.0];
            run(&mut s, "parts.add", json!({"name": format!("Block {i} {j}"), "source": {"type": "box", "size": [H, H, h]}, "placement": {"translate": at}}));
        }
    }
    run(&mut s, "solver.set", json!({"method": method}));
    run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": x[0], "x_max": x[1], "y_min": side, "y_max": side, "z_min": 0.0, "z_max": above}}));
    run(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let ground = "Tunnel sides \u{2212}Z";
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": ground, "type": "wall"}));
    run(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": ground, "roughness": {"type": "roughness_length", "length": ROUGH}}));
    run(&mut s, "case.set", json!({"speed": U_H}));
    s
}

/// Run it, and take the mean wind at the points. The run's last fields and what it was come with it.
fn wind_at(mut s: Session, points: &[Point]) -> (WindMean, Arc<FieldSet>, String) {
    run(&mut s, "run.start", json!({}));
    let r = s.run.as_ref().unwrap();
    r.request(RunRequest::MeasureWind(Arc::new(points.iter().map(|p| [H * p.at[0], H * p.at[1], 0.1 * H]).collect())));
    let watch = r.watch();
    while r.progress(|p| p.state.active()) {
        watch.wait_end(Duration::from_secs(1));
    }
    let (state, step, reason, error, wind, fields, seconds) = r.progress(|p| (p.state, p.step, p.reason.clone(), p.error.clone(), p.wind.clone(), p.fields.clone(), p.elapsed_s));
    assert!(state == RunState::Finished, "{state:?}: {error:?}");
    let wind = wind.expect("the run measures the wind");
    let told = format!("{step} steps in {seconds:.0} s ({}); the two halves of the mean differ by {:.1} %", reason.unwrap_or_default(), 100.0 * wind.drift.unwrap());
    ((*wind).clone(), fields.expect("the run has fields"), told)
}

/// The flow at the points in the mean fields of a run in time, as [`Point::steady`] has the measured one: the speed of the mean velocity
/// over U_H, and the standard deviation of a wind that swings as much in every direction with the same energy. The second half of the
/// points are the images of the first on the other side of the tower, where the wind goes across it the other way, and both count.
fn flow_at(fields: &FieldSet, points: &[Point]) -> Vec<[f64; 2]> {
    let of = ["Mean velocity", "Velocity RMS"].map(|name| Sampler::vector(fields, fields, name).unwrap());
    let read = |p: &Point| [0, 1].map(|i| of[i].at([H * p.at[0], H * p.at[1], 0.1 * H]).expect("the point lies in the wind"));
    let (here, there) = points.split_at(points.len() / 2);
    let both = |(a, b): (&Point, &Point)| {
        let ([u, s], [mut v, t]) = (read(a), read(b));
        v[1] = -v[1];
        let mean: [f64; 3] = std::array::from_fn(|a| 0.5 * (u[a] + v[a]));
        let energy: f64 = (0..3).map(|a| 0.5 * (s[a].powi(2) + t[a].powi(2)) + (0.5 * (u[a] - v[a])).powi(2)).sum();
        [mean[0].hypot(mean[1]).hypot(mean[2]) / U_H, (energy / 3.0).sqrt() / U_H]
    };
    here.iter().zip(there).map(both).collect()
}

/// The mean wind at the measured points, m/s, and what the run was: the steady solver with `cells` along the side of a
/// cube in the streets, at most twice as large a cell on the land round them, and at most `iterations` before it goes on
/// until the mean holds still.
fn computed(cells: f64, iterations: u32, points: &[Point]) -> (WindMean, Vec<[f64; 2]>, String) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-wind-tower-{cells}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fine = H / cells;
    // the tunnel is 1.8 m wide and high
    let mut s = blocks(&dir, json!({"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}), [1.0, 2.5], 0.65, 1.5);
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
    let (wind, _, told) = wind_at(s, points);
    std::fs::remove_dir_all(&dir).unwrap();
    (wind, vec![], format!("{n} cells, {told}"))
}

/// The wind at points that were asked for twice, at first where they were measured and then at their images on the other side of
/// the tower, as one record twice as long.
fn both_sides(wind: &WindMean) -> WindMean {
    let swings = wind.deviation.as_ref().expect("the run tells how much the wind swings");
    let n = wind.speed.len() / 2;
    let two = |v: &[f32], i: usize| [v[i], v[n + i]];
    let mean = |[a, b]: [f32; 2]| 0.5 * (a + b);
    let swing = |i: usize| {
        let ([a, b], s) = (two(&wind.speed, i), two(swings, i));
        (mean(s.map(|s| s * s)) + (0.5 * (a - b)).powi(2)).sqrt()
    };
    WindMean { speed: (0..n).map(|i| mean(two(&wind.speed, i))).collect(), deviation: Some((0..n).map(swing).collect()), ..wind.clone() }
}

/// The mean wind at the measured points, m/s, and what the run was: a lattice that the wind passes `passes` times, with
/// `cells` along the side of a cube in the innermost of its `boxes` round the cubes. In each the cells are half as large as
/// outside it. The walls take the friction of the law of the wall, as they do by themselves on houses of full size. It is the
/// wind over ground of the tunnel's roughness length, which is up to a tenth weaker than the one measured up to the top of the
/// tower, and swings by as much as was measured at the height H. The length of its gusts was not: they are as long as over a
/// town 30 m up, where the cubes are houses of that height. It was measured on one side of the tower, and the other side is its
/// image, so the wind there counts too: a mean over few gusts has much luck in it. Over four passes the mean at a typical point is
/// about 9 % off by that alone, and over ten 6 %. The mean of the flow is over the last half of the run too.
fn on_a_lattice([cells, boxes]: [usize; 2], passes: f64, gpu: bool, points: &[Point]) -> (WindMean, Vec<[f64; 2]>, String) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-wind-tower-lattice-{cells}-{boxes}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = blocks(&dir, json!({"method": "lbm", "collision": "cumulant", "gpu": gpu}), [5.0 * H, 10.0 * H], 4.5 * H, 5.0 * H);
    // (cells count across the nine cubes, which are 5 H wide, and so does the room round them: 1.5 H to all sides)
    let refinement = json!({"mode": if boxes == 0 { "off" } else { "fixed" }, "levels": boxes, "margin": 0.3, "wake": 0.0});
    run(&mut s, "case.set", json!({"cells": 5 * cells, "flow_throughs": passes, "refinement": refinement}));
    let fluid = s.case.setup.physics.0[0].name.clone();
    run(&mut s, "physics.set", json!({"name": fluid, "wall_treatment": "wall_functions"}));
    // (the tunnel is 20 H long)
    run(&mut s, "scale_resolving.set", json!({"physics": fluid, "statistics": "on", "statistics_start": 0.5 * passes * 20.0 * H / U_H}));
    let wind = json!({"reference_height": H, "roughness_length": ROUGH, "gusts": {"intensity": 0.22, "length": 3.4 * H}});
    run(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": wind}));
    let image = |p: &Point| Point { at: [p.at[0], -p.at[1]], ..*p };
    let both: Vec<Point> = points.iter().copied().chain(points.iter().map(image)).collect();
    let (wind, fields, told) = wind_at(s, &both);
    std::fs::remove_dir_all(&dir).unwrap();
    (both_sides(&wind), flow_at(&fields, &both), told)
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

/// What the mean wind of a run is held to: how far it may be off over all points and over each of the three places, and the least
/// correlation. The points within 25 % are told and not judged.
struct Held {
    mean: f64,
    place: f64,
    correlation: f64,
}

/// The uncertainty that the measurements are given with, and the deviation that VDI 3783 part 9 allows a value.
const STEADY: Held = Held { mean: 0.1, place: 0.25, correlation: 0.7 };

/// The lattice with 8 cells along a cube has too weak a wind beside the tower and behind it.
const IN_TIME: Held = Held { mean: 0.25, place: 0.4, correlation: 0.5 };

/// Run it and hold it against the measurements, as `gives` has a point of them: the mean wind and its standard deviation. What the mean
/// fields of a run in time have at the points is told beside it.
fn check(case: &str, run: impl Fn(&[Point]) -> (WindMean, Vec<[f64; 2]>, String), gives: impl Fn(&Point) -> [f64; 2], to: Held) {
    let points = measured();
    assert_eq!(points.len(), 105);
    let was: Vec<[f64; 2]> = points.iter().map(gives).collect();
    let (wind, flow, told) = run(&points);
    let swings = wind.deviation.as_ref().expect("the run tells how much the wind swings");
    let is: Vec<[f64; 2]> = wind.speed.iter().zip(swings).map(|(u, s)| [*u, *s].map(|v| f64::from(v) / U_H)).collect();
    println!("{case}: {told}");
    // the streets in front of the tower and beside it, and its wake
    let place = |[x, y]: [f64; 2]| if x < -0.5 { 0 } else if x > 0.5 { 2 } else { assert!(y >= 0.5); 1 };
    let held = |name: &str, was: &[[f64; 2]], is: &[[f64; 2]], of: &dyn Fn(&[f64; 2]) -> f64| {
        let (was, is): (Vec<f64>, Vec<f64>) = (was.iter().map(of).collect(), is.iter().map(of).collect());
        let all = agreement(&was, &is);
        let [mean, r, twice, quarter] = all;
        let off = (was.iter().zip(&is).map(|(m, c)| (c - m) * (c - m)).sum::<f64>() / was.len() as f64).sqrt();
        println!("    {name}: mean {mean:.3} of the measured, correlation {r:.3}, {:.1} % within a factor of two, {:.1} % within 25 %, root mean square {off:.3}", 100.0 * twice, 100.0 * quarter);
        let at = |p: usize| {
            let on: Vec<usize> = (0..points.len()).filter(|&i| place(points[i].at) == p).collect();
            let mean = |v: &[f64]| on.iter().map(|&i| v[i]).sum::<f64>() / on.len() as f64;
            (on.len(), mean(&was), mean(&is))
        };
        let parts = [0, 1, 2].map(at);
        for (name, (n, was, is)) in ["in front of the tower", "beside it", "behind it"].iter().zip(parts) {
            println!("        {name}: {n} points, {was:.3} measured, {is:.3} computed, {:+.1} %", 100.0 * (is / was - 1.0));
        }
        (all, parts)
    };
    let ([mean, r, twice, _], parts) = held("the mean wind", &was, &is, &|p| p[0]);
    held("its standard deviation", &was, &is, &|p| p[1]);
    held("the wind that counts with its gusts", &was, &is, &|p| p[0].max(gust_equivalent(p[0], p[1])));
    if !flow.is_empty() {
        let was: Vec<[f64; 2]> = points.iter().map(Point::steady).collect();
        held("the speed of the mean velocity", &was, &flow, &|p| p[0]);
        held("the swings of the velocity", &was, &flow, &|p| p[1]);
    }
    assert!((mean - 1.0).abs() < to.mean && r > to.correlation && twice > 0.9, "{mean} {r} {twice}");
    assert!(parts.iter().all(|(_, was, is)| (is / was - 1.0).abs() < to.place), "{parts:?}");
}

#[test]
fn the_points_are_those_of_the_wind_tunnel() {
    let p = measured();
    assert_eq!(p.len(), 105);
    // the first, and one that the table has in the wrong place
    let [first, swings] = p[0].steady();
    assert!((first - 0.7313).abs() < 1e-3 && (swings - 0.1773).abs() < 1e-3 && p[8].at == [-1.2, 1.4], "{first} {swings}");
    // the speed of a wind that swings much is higher than that of its mean, and one that hardly swings has the same
    let [mean, about] = p[0].in_time();
    assert!(mean > first && (mean * mean + about * about - first * first - 3.0 * swings * swings).abs() < 1e-9, "{mean} {about}");
    let even = Point { at: [0.0; 2], velocity: [0.3, -0.4, 0.0], variances: [1e-8; 3] };
    assert!((even.in_time()[0] - 0.5).abs() < 1e-7 && (even.in_time()[1] - 1e-4).abs() < 1e-7);
    // without any mean, and as much in every direction: Maxwell's distribution
    let still = Point { at: [0.0; 2], velocity: [0.0; 3], variances: [1.0; 3] };
    let [mean, about] = still.in_time();
    let maxwell = (8.0 / std::f64::consts::PI).sqrt();
    assert!((mean / maxwell - 1.0).abs() < 2e-3 && (about / (3.0 - maxwell * maxwell).sqrt() - 1.0).abs() < 1e-2, "{mean} {about}");
    // behind the tower the wind comes from all sides in turn, and the two are far apart until the gusts are counted
    let wake: Vec<&Point> = p.iter().filter(|p| p.at[0] > 0.5).collect();
    let behind = |of: &dyn Fn(&Point) -> f64| wake.iter().map(|p| of(p)).sum::<f64>() / wake.len() as f64;
    let counts = |[mean, swings]: [f64; 2]| mean.max(gust_equivalent(mean, swings));
    let both = [behind(&|p| p.in_time()[0]), behind(&|p| p.steady()[0]), behind(&|p| counts(p.in_time())), behind(&|p| counts(p.steady()))];
    assert_eq!(both.map(|x| (x * 100.0).round() / 100.0), [0.53, 0.32, 0.72, 0.68]);
    // two records as one: the mean and the swings of 1, 3, 1, 3, … and of 4, 4, … are those of 1, 3, 4, 4
    let two = both_sides(&WindMean { speed: vec![2.0, 4.0], deviation: Some(vec![1.0, 0.0]), drift: None, samples: 8 });
    assert_eq!((two.speed, two.deviation), (vec![3.0], Some(vec![1.5f32.sqrt()])));
    let same: Vec<f64> = p.iter().map(|p| p.steady()[0]).collect();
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
    check("fv-wind-tower", |points| computed(10.0, 500, points), Point::steady, STEADY);
}

#[test]
#[ignore = "553 000 cells: 20 to 40 minutes; `cargo xtask validate fv-wind-tower --tier full` runs it"]
fn the_same_on_finer_cells() {
    check("fv-wind-tower", |points| computed(15.0, 450, points), Point::steady, STEADY);
}

#[test]
#[ignore = "0.45 million cells a step for 33 000 steps: an hour and a half; `cargo xtask validate lbm-wind-tower --tier standard` runs it"]
fn the_wind_round_a_tower_on_a_lattice() {
    check("lbm-wind-tower", |points| on_a_lattice([8, 1], 20.0, false, points), Point::in_time, IN_TIME);
}

#[test]
#[ignore = "16 cells along a cube, on a graphics card; `cargo xtask validate lbm-wind-tower --tier full --gpu` runs it"]
fn the_same_on_a_graphics_card() {
    check("lbm-wind-tower", |points| on_a_lattice([16, 1], 20.0, true, points), Point::in_time, IN_TIME);
}
