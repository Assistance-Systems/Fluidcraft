// SPDX-License-Identifier: AGPL-3.0-or-later
//! A cylinder that turns in a stream: the lift of Magnus, that Flettner's rotor ships sail by.
//!
//! The surface turns three and four times as fast as the stream comes. Above about twice the stream's speed no vortices are shed, and the flow is
//! steady and laminar at a Reynolds number of 200: a few rounds of fluid go with the cylinder, the stagnation point is out in the stream, and the lift
//! is ten and eighteen times ½ρU²d while the drag is next to nothing (pressure and friction pull with about 0.7 each way). Two published
//! calculations have the same lift to within 0.3 %: S. Mittal and B. Kumar, "Flow past a rotating cylinder", J. Fluid Mech. 476 (2003) 303–334, and
//! J. C. Padrino and D. D. Joseph, "Numerical study of the steady-state uniform flow past a rotating cylinder", J. Fluid Mech. 557 (2006) 191–223,
//! whose table 2 has both, and table 9 the torque. See `validation/fv-cylinder-spinning/`.
//!
//! The mesh is rings round the cylinder out to 400 diameters. A body with that much lift bends the stream far out, and the outer circle holds it
//! straight: at a distance R the stream would lean by C_L d/(4πR), and a lift that is that much askew has a drag of C_L² d/(4πR). With four times
//! the stream's speed that is 0.25 on a circle 100 diameters out, and 0.06 at 400.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;

/// Thickness of the one layer of cells, in diameters.
const DEPTH: f64 = 0.1;

/// Rings round a cylinder of diameter 1.
struct Rings {
    /// Cells round the cylinder.
    round: usize,
    /// Thickness of the first ring, in diameters.
    first: f64,
    /// Each ring is this much thicker than the one inside it.
    growth: f64,
    /// The rings go out to this radius at least.
    out: f64,
}

impl Rings {
    /// Patches: the cylinder, the outer circle ahead of it (x < 0) and behind it, and the two flat sides.
    fn mesh(&self) -> PolyMesh {
        let (mut radii, mut h) = (vec![0.5], self.first);
        while radii[radii.len() - 1] < self.out {
            radii.push(radii[radii.len() - 1] + h);
            h *= self.growth;
        }
        let (nt, nr) = (self.round, radii.len() - 1);
        let pid = |i: usize, j: usize, k: usize| i % nt + nt * (j + (nr + 1) * k);
        let mut points = vec![];
        for z in [0.0, DEPTH] {
            for r in &radii {
                points.extend((0..nt).map(|i| {
                    let t = 2.0 * PI * i as f64 / nt as f64;
                    [r * t.cos(), r * t.sin(), z]
                }));
            }
        }
        let mut cells = vec![];
        for j in 0..nr {
            for i in 0..nt {
                let ring = |k: usize| [pid(i, j, k), pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i, j + 1, k)];
                let ([a, b, c, d], [e, f, g, h]) = (ring(0), ring(1));
                cells.push(hex_faces(&[a, b, c, d, e, f, g, h]));
            }
        }
        let sides = [
            PatchSpec::new("cylinder", PatchKind::Wall),
            PatchSpec::new("ahead", PatchKind::Patch),
            PatchSpec::new("behind", PatchKind::Patch),
            PatchSpec::new("sides", PatchKind::Empty),
        ];
        build(points, &cells, &sides, |_, p| {
            if p.iter().all(|q| (q[2] - p[0][2]).abs() < 1e-12) {
                3
            } else if p.iter().all(|q| (q[0].hypot(q[1]) - 0.5).abs() < 1e-9) {
                0
            } else if p.iter().map(|q| q[0]).sum::<f64>() < 0.0 {
                1
            } else {
                2
            }
        })
        .unwrap()
    }
}

/// The cylinder's surface goes `spin` times as fast as the stream (counter-clockwise, the stream along x) at the Reynolds number `re` of the
/// stream and the diameter. Diameter, speed and density are 1.
fn case(spin: f64, re: f64) -> Setup {
    let rpm = 2.0 * spin * 30.0 / PI;
    serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / re}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "steady", "turbulence": "laminar", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Stream", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Cylinder", "surfaces": ["cylinder"], "type": "wall",
                         "motion": {"type": "rotating", "rpm": rpm, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}},
                        {"name": "Ahead", "surfaces": ["ahead"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Behind", "surfaces": ["behind"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap()
}

/// Lift, drag and torque of the fluid on the cylinder: C = F / (½ρU²d) and C_T = T / (½ρU²d²), each for a metre of cylinder. The lift is
/// counted downwards and the torque against the rotation, so all but the drag are positive.
struct Loads {
    lift: f64,
    drag: f64,
    torque: f64,
}

/// `iterations` of the steady solver, and the loads at the end of them.
fn run(spin: f64, re: f64, rings: &Rings, iterations: usize) -> Loads {
    let mesh = rings.mesh();
    let cells = mesh.n_cells();
    let mut s = FvSolver::new(&case(spin, re), "Stream", mesh).unwrap();
    for _ in 0..iterations {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let body = Some("cylinder".to_string());
    let force = |id: &str, direction| ReportSpec { id: id.into(), quantity: ReportQuantity::Force { body: body.clone(), direction } };
    let turning = ReportSpec { id: "torque".into(), quantity: ReportQuantity::Moment { body: body.clone(), axis: [0.0, 0.0, -1.0], origin: [0.0; 3] } };
    let v = s.sample(&[force("lift", [0.0, -1.0, 0.0]), force("drag", [1.0, 0.0, 0.0]), turning]);
    let half = 0.5 * DEPTH;
    let l = Loads { lift: v[0].value / half, drag: v[1].value / half, torque: v[2].value / half };
    println!("Re {re}, {spin} times the stream's speed, {cells} cells: lift {:.3}, drag {:.4}, torque {:.4}", l.lift, l.drag, l.torque);
    l
}

/// A flow that both papers or the later one alone have.
struct Published {
    spin: f64,
    re: f64,
    /// Padrino and Joseph (2006), tables 2 and 4.
    lift: f64,
    drag: f64,
    /// Their table 9.
    torque: Option<f64>,
    /// Lift and drag of Mittal and Kumar (2003).
    first: Option<[f64; 2]>,
    /// The steady solver has settled on the finer rings after so many iterations.
    settled: usize,
}

const PUBLISHED: [Published; 4] = [
    Published { spin: 3.0, re: 200.0, lift: 10.3400, drag: 0.0123, torque: None, first: Some([10.3660, 0.0350]), settled: 1000 },
    Published { spin: 4.0, re: 200.0, lift: 17.5820, drag: -0.1240, torque: Some(0.4527), first: Some([17.5980, -0.0550]), settled: 1500 },
    Published { spin: 4.0, re: 400.0, lift: 18.0567, drag: -0.0836, torque: Some(0.2750), first: None, settled: 3000 },
    Published { spin: 3.0, re: 1000.0, lift: 10.6005, drag: -0.0155, torque: Some(0.1182), first: None, settled: 1200 },
];

/// Runs the flow `p` and holds it against the later paper: lift and torque as shares of its numbers, the drag as it is, since it is the small rest of a
/// pressure and a friction that pull against each other.
fn holds(p: &Published, rings: &Rings, iterations: usize, (lift, drag, torque): (f64, f64, f64)) {
    let l = run(p.spin, p.re, rings, iterations);
    let off = |a: f64, b: f64| a / b - 1.0;
    println!("    Padrino and Joseph: lift {:.3} ({:+.2} %), drag {:.4} ({:+.3})", p.lift, 100.0 * off(l.lift, p.lift), p.drag, l.drag - p.drag);
    if let Some([cl, cd]) = p.first {
        println!("    Mittal and Kumar: lift {cl:.3} ({:+.2} %), drag {cd:.4} ({:+.3})", 100.0 * off(l.lift, cl), l.drag - cd);
    }
    assert!(off(l.lift, p.lift).abs() < lift, "lift {}", l.lift);
    assert!((l.drag - p.drag).abs() < drag, "drag {}", l.drag);
    if let Some(t) = p.torque {
        println!("    torque {t:.4} ({:+.2} %)", 100.0 * off(l.torque, t));
        assert!(off(l.torque, t).abs() < torque, "torque {}", l.torque);
    }
}

/// Three times the stream's speed on 6 000 cells.
#[test]
fn a_cylinder_that_turns_three_times_as_fast_as_the_stream_has_the_published_lift() {
    holds(&PUBLISHED[0], &Rings { round: 80, first: 0.01, growth: 1.12, out: 400.0 }, 500, (0.02, 0.05, 0.0));
}

/// Three and four times the stream's speed on 13 680 cells, at three Reynolds numbers.
#[test]
#[ignore = "about six minutes on one core: run with --release -- --ignored"]
fn lift_drag_and_torque_at_three_reynolds_numbers() {
    for p in &PUBLISHED {
        holds(p, &Rings { round: 120, first: 0.005, growth: 1.08, out: 400.0 }, p.settled, (0.01, 0.08, 0.02));
    }
}
