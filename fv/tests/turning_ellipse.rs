// SPDX-License-Identifier: AGPL-3.0-or-later
//! Elliptic cylinders that turn in a stream (validation case `fv-ellipse-turning`), laminar, on a sliding mesh.
//!
//! The wall of a round cylinder that turns only slides along itself. One that is not round pushes the fluid aside, so its drag, its lift and its moment swing twice a
//! turn, and all of them hang on the pressure on walls that move. Two calculations in two dimensions are published for a Reynolds number of 200 on the longer axis:
//!
//! * K. B. Lua, H. Lu and T. T. Lim, "Rotating elliptic cylinders in a uniform cross flow", J. Fluids Struct. 78 (2018) 36–51;
//! * P. Gupta, S. Panda, A. K. Sahu and D. Kumar, "Effect of confinement on flow around a rotating elliptic cylinder in laminar flow regime", arXiv:2208.08669 (2022),
//!   whose table IV has the numbers of both.
//!
//! The grid is made here: lines that leave the ellipse square to it and end square to a circle, which turns with it, and rings from there out to twenty times the
//! ellipse's longer axis, about as far as in the second calculation (its inlet stands 15 longer axes ahead and its outlet 25 behind). The distance counts: the lift bends the
//! stream, and a room that ends at R adds a drag of about C_L² 2a/(4πR) to a body as long as 2a. A test that takes minutes is `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test turning_ellipse -- --ignored --nocapture`.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;

/// Half of the ellipse's longer axis, the circle of cells that turns with it, the edge of the stream and the depth of the grid (m); the stream's speed (m/s).
const A: f64 = 0.5;
const CIRCLE: f64 = 1.0;
const FAR: f64 = 20.0;
const DEPTH: f64 = 0.05;
const STREAM: f64 = 1.0;

/// An ellipse whose shorter axis is `thin` times the longer, with tips that go at `speed` times the stream, and the mean drag and lift that Lua and others and Gupta and
/// others have for it (over ½ρU² and the longer axis).
struct Flow {
    thin: f64,
    speed: f64,
    published: [[f64; 2]; 2],
}

const THINNEST: Flow = Flow { thin: 0.125, speed: 0.5, published: [[1.197, -1.263], [1.165, -1.221]] };
const FASTEST: Flow = Flow { thin: 0.2, speed: 2.0, published: [[0.700, -2.684], [0.705, -2.664]] };
const THICKEST: Flow = Flow { thin: 0.6, speed: 1.5, published: [[0.954, -2.868], [0.936, -2.889]] };

/// `n` cells round the ellipse and a third as many from it to the circle, each 8 % thicker than the one before it; then rings of `n` cells that are as long as they are wide.
fn mesh(thin: f64, n: usize) -> PolyMesh {
    let layers = n / 3;
    let thick: Vec<f64> = (0..=layers).map(|k| (1.08f64.powi(k as i32) - 1.0) / (1.08f64.powi(layers as i32) - 1.0)).collect();
    let rings = ((FAR / CIRCLE).ln() * n as f64 / (2.0 * PI)).round() as usize;
    let (mut points, mut cells) = (vec![], vec![]);
    let mut block = |line: &dyn Fn(f64) -> Vec<[f64; 2]>| {
        let first = points.len();
        let lines: Vec<_> = (0..n).map(|i| line(2.0 * PI * i as f64 / n as f64)).collect();
        let long = lines[0].len();
        for z in [0.0, DEPTH] {
            points.extend(lines.iter().flatten().map(|p| [p[0], p[1], z]));
        }
        let id = |i: usize, k: usize, z: usize| first + (z * n + i % n) * long + k;
        for i in 0..n {
            for k in 0..long - 1 {
                cells.push(hex_faces(&[0, 1].map(|z| [id(i, k, z), id(i, k + 1, z), id(i + 1, k + 1, z), id(i + 1, k, z)]).concat().try_into().unwrap()));
            }
        }
        points.len()
    };
    let turns = block(&|v| {
        let (from, to) = ([A * v.cos(), thin * A * v.sin()], [CIRCLE * v.cos(), CIRCLE * v.sin()]);
        let square = (thin * v.cos()).hypot(v.sin());
        let way = (to[0] - from[0]).hypot(to[1] - from[1]);
        let (leaves, ends) = ([thin * v.cos() / square * way, v.sin() / square * way], [v.cos() * way, v.sin() * way]);
        let at = |u: f64, w: f64, d: usize| w * w * (1.0 + 2.0 * u) * from[d] + u * w * w * leaves[d] + u * u * (1.0 + 2.0 * w) * to[d] - u * u * w * ends[d];
        thick.iter().map(|&u| [0, 1].map(|d| at(u, 1.0 - u, d))).collect()
    });
    block(&|v| (0..=rings).map(|k| CIRCLE * (FAR / CIRCLE).powf(k as f64 / rings as f64)).map(|r| [r * v.cos(), r * v.sin()]).collect());
    let sides = [
        ("ellipse", PatchKind::Wall),
        ("inside", PatchKind::Patch),
        ("outside", PatchKind::Patch),
        ("inlet", PatchKind::Patch),
        ("outlet", PatchKind::Patch),
        ("flat", PatchKind::Empty),
    ];
    build(points, &cells, &sides.map(|(name, kind)| PatchSpec::new(name, kind)), |face, p| {
        let radius = p.iter().map(|q| q[0].hypot(q[1])).sum::<f64>() / p.len() as f64;
        match () {
            _ if p.iter().all(|q| q[2] == p[0][2]) => 5,
            _ if radius > 0.99 * FAR => 3 + (p.iter().map(|q| q[0]).sum::<f64>() > 0.0) as usize,
            _ if p.iter().all(|q| (q[0].hypot(q[1]) - CIRCLE).abs() < 1e-6) => 1 + face.iter().all(|&i| i >= turns) as usize,
            _ => 0,
        }
    })
    .unwrap()
}

/// How many turns a minute give the tips `speed` times the stream's.
fn rpm(speed: f64) -> f64 {
    speed * STREAM / A * 30.0 / PI
}

fn setup(speed: f64) -> Setup {
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": 1.0, "viscosity": 2.0 * A * STREAM / 200.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "transient", "turbulence": "laminar", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [STREAM, 0.0, 0.0]}}],
        "regions": [{"name": "Stream", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                         {"name": "ellipse", "surfaces": ["ellipse"], "type": "wall", "motion": {"type": "with_zone", "zone": "Turning"}},
                         {"name": "inlet", "surfaces": ["inlet"], "type": "inlet", "speed": STREAM, "direction": [1.0, 0.0, 0.0]},
                         {"name": "outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0}],
                     "interfaces": [{"name": "Seam", "side_a": ["inside"], "side_b": ["outside"]}],
                     "zones": [{"name": "Turning", "model": {"type": "rotating", "rpm": rpm(speed), "mode": "sliding_mesh"},
                                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": CIRCLE, "length": 1.0}}]}]
    }))
    .unwrap();
    setup.resolve();
    setup
}

/// The mean drag, lift and moment over the last `over` turns, which should be a whole number of the vortices' own rounds. `turns` = (how many, steps a turn, iterations a
/// step) one after the other. The stream starts even.
fn means(flow: &Flow, n: usize, turns: &[(usize, usize, usize)], over: usize) -> [f64; 3] {
    let grid = mesh(flow.thin, n);
    println!("b/a {}, tips at {} times the stream, {} cells", flow.thin, flow.speed, grid.n_cells());
    let mut s = FvSolver::new(&setup(flow.speed), "Stream", grid).unwrap_or_else(|e| panic!("{}", e.message));
    let body = || Some("ellipse".to_string());
    let force = |id: &str, direction: [f64; 3]| ReportSpec { id: id.into(), quantity: ReportQuantity::Force { body: body(), direction } };
    let moment = ReportSpec { id: "moment".into(), quantity: ReportQuantity::Moment { body: body(), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    let ask = [force("drag", [1.0, 0.0, 0.0]), force("lift", [0.0, 1.0, 0.0]), moment];
    let push = 0.5 * STREAM * STREAM * 2.0 * A * DEPTH;
    let mut each: Vec<[f64; 3]> = vec![];
    for &(turns, steps, inner) in turns {
        let dt = 60.0 / rpm(flow.speed) / steps as f64;
        for _ in 0..turns {
            let mut mean = [0.0; 3];
            for _ in 0..steps {
                step_coupled(&mut s, &mut [], dt, inner, 0.0).unwrap();
                mean.iter_mut().zip(s.sample(&ask)).for_each(|(m, r)| *m += r.value / push / steps as f64);
            }
            println!("  turn {} of {steps} steps: drag {:.4}, lift {:.4}, moment {:.5}", each.len() + 1, mean[0], mean[1], mean[2]);
            each.push(mean);
        }
    }
    let last = &each[each.len() - over..];
    let mean = [0, 1, 2].map(|d| last.iter().map(|m| m[d]).sum::<f64>() / over as f64);
    println!("    last {over} turns: drag {:.4}, lift {:.4}, moment {:.4}", mean[0], mean[1], mean[2]);
    for (who, [drag, lift]) in ["Lua and others 2018", "Gupta and others 2022"].iter().zip(flow.published) {
        println!("    {who}: drag {drag} ({:+.1} %), lift {lift} ({:+.1} %)", off(mean[0], drag), off(mean[1], lift));
    }
    mean
}

/// How many per cent `value` is over `other`.
fn off(value: f64, other: f64) -> f64 {
    100.0 * (value / other - 1.0)
}

/// The drag and the lift have to lie within `most` per cent of both calculations.
fn hold(flow: &Flow, [drag, lift, _]: [f64; 3], most: f64) {
    for [published_drag, published_lift] in flow.published {
        assert!(off(drag, published_drag).abs() < most, "b/a {}: drag {drag:.4}, published {published_drag}", flow.thin);
        assert!(off(lift, published_lift).abs() < most, "b/a {}: lift {lift:.4}, published {published_lift}", flow.thin);
    }
}

/// The thinnest ellipse with steps of 3°, from the start until the second pair of turns after the start has gone by.
#[test]
fn a_thin_ellipse_turns_in_a_stream_with_the_calculated_drag_and_lift() {
    hold(&THINNEST, means(&THINNEST, 64, &[(6, 120, 3)], 2), 6.0);
}

/// All three. The vortices behind the thinnest one leave in time with its turns. Those behind the other two have a round of their own, 4.7 turns behind the fastest and
/// 3.5 behind the thickest, so the means go over four and six rounds. With steps of 6° all the way the fastest one sheds none at all.
#[test]
#[ignore = "three quarters of an hour (full tier)"]
fn three_ellipses_have_the_calculated_drag_and_lift() {
    hold(&THINNEST, means(&THINNEST, 96, &[(8, 120, 3), (4, 360, 4)], 4), 4.0);
    hold(&FASTEST, means(&FASTEST, 96, &[(10, 60, 3), (30, 180, 3)], 19), 4.0);
    hold(&THICKEST, means(&THICKEST, 96, &[(5, 60, 3), (35, 180, 3)], 21), 4.0);
}
