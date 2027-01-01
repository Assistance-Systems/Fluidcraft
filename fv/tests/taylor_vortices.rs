// SPDX-License-Identifier: AGPL-3.0-or-later
//! Taylor's vortices between a shaft that turns and the casing round it, against published calculations.
//!
//! As long as the shaft (radius R₁) turns slowly, the fluid goes round with it in circles, held back by the casing (radius R₂) that stands still. Faster,
//! the fluid at the shaft is thrown outwards more strongly than friction can hold it, and the flow rolls up into rings that lie on top of each other along
//! the shaft, every other one turning the other way (G. I. Taylor 1923). They carry momentum out to the casing, so the shaft gets harder to turn. The flow
//! is steady and the same all the way round. With the gap d = R₂ − R₁ the Reynolds number is ΩR₁d/ν, and at R₁/R₂ = 0.5 the rings come at 68.2.
//!
//! * The speed outwards in the middle of the gap, where two rings throw the fluid out: C. A. Jones, J. Comput. Phys. 61 (1985) 321–344, as given in table 3
//!   of A. P. Willis and C. F. Barenghi, "Hydromagnetic Taylor–Couette flow: numerical formulation and comparison with experiment" (2002).
//! * The torque: R. D. Moser, P. Moin and A. Leonard, J. Comput. Phys. 52 (1983) 524–544, and P. S. Marcus, J. Fluid Mech. 146 (1984) 65–113, as given
//!   in table 1 of K. Shariff, "PADÉ: a code for protoplanetary disk turbulence based on Padé differencing" (2024).
//!
//! See `validation/fv-taylor-vortices/`.

use fluidcraft_case::numerics::FvNumerics;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;

/// The angle of the slice of the ring, two cells thick, whose cut sides are joined.
const SLICE: f64 = PI / 60.0;

/// The height of a pair of rings over the gap, in Jones's calculations: 3.1631 rad of a wave for every gap's width along the shaft.
const PAIR: f64 = 2.0 * PI / 3.1631;

/// A flow: the ratio of the radii, the height of a pair of rings over the gap, and the Reynolds number. The gap is 1 m and the speed of the shaft 1 m/s.
struct Flow {
    ratio: f64,
    pair: f64,
    re: f64,
}

impl Flow {
    fn radii(&self) -> [f64; 2] {
        [self.ratio / (1.0 - self.ratio), 1.0 / (1.0 - self.ratio)]
    }

    /// One ring, from where the fluid goes outwards (z = 0) to where it comes back, `n` cells across the gap and as many along the shaft.
    fn mesh(&self, n: usize) -> PolyMesh {
        let ([r1, _], height) = (self.radii(), 0.5 * self.pair);
        let id = |i: usize, j: usize, k: usize| i + (n + 1) * (j + 3 * k);
        let mut points = vec![];
        for k in 0..=n {
            for j in 0..3 {
                for i in 0..=n {
                    let (r, t) = (r1 + i as f64 / n as f64, 0.5 * SLICE * j as f64);
                    points.push([r * t.cos(), r * t.sin(), height * k as f64 / n as f64]);
                }
            }
        }
        let mut cells = vec![];
        for k in 0..n {
            for j in 0..2 {
                for i in 0..n {
                    let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
                    cells.push(hex_faces(&corners.map(|(a, b, c)| id(i + a, j + b, k + c))));
                }
            }
        }
        let sides = [
            ("shaft", PatchKind::Wall),
            ("casing", PatchKind::Wall),
            ("out", PatchKind::Symmetry),
            ("back", PatchKind::Symmetry),
            ("first", PatchKind::Patch),
            ("last", PatchKind::Patch),
        ]
        .map(|(name, kind)| PatchSpec::new(name, kind));
        build(points, &cells, &sides, |face, _| {
            // the point's place from its number: how far out, how far round, how far along
            let all = |on: &dyn Fn([usize; 3]) -> bool| face.iter().all(|&p| on([p % (n + 1), p / (n + 1) % 3, p / (n + 1) / 3]));
            [all(&|q| q[0] == 0), all(&|q| q[0] == n), all(&|q| q[2] == 0), all(&|q| q[2] == n), all(&|q| q[1] == 0)].iter().position(|&on| on).unwrap_or(5)
        })
        .unwrap()
    }

    /// The fluid starts in circles, the exact flow without rings, with a stream outwards at one end and back at the other. Without that stream nothing
    /// disturbs the circles, and as they are an answer too, the solver would stay in them.
    fn setup(&self) -> Setup {
        let ([r1, r2], height) = (self.radii(), 0.5 * self.pair);
        let (a, b) = (-r1 / (r2 * r2 - r1 * r1), r1 * r2 * r2 / (r2 * r2 - r1 * r1));
        let [x, y, z] = ["x", "y", "z"].map(|p| format!("({p} / 1 m)"));
        let r = format!("sqrt({x}^2 + {y}^2)");
        let round = format!("({a} + {b} / {r}^2)");
        let out = format!("0.1 * sin({PI} * ({r} - {r1})) * cos({} * {z}) / {r}", PI / height);
        let (u, v) = (format!("{out} * {x} - {round} * {y}"), format!("{out} * {y} + {round} * {x}"));
        let mut s: Setup = serde_json::from_value(json!({
            "materials": [{"name": "Oil", "density": 1.0, "viscosity": 1.0 / self.re}],
            "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "steady", "turbulence": "laminar", "gravity": null,
                         "initial": {"type": "field", "velocity": [u, v, "0"]}}],
            "regions": [{"name": "Gap", "physics": "Flow",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Shaft", "surfaces": ["shaft"], "type": "wall",
                             "motion": {"type": "rotating", "rpm": 30.0 / (PI * r1), "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}},
                            {"name": "Casing", "surfaces": ["casing"], "type": "wall"},
                            {"name": "Between the rings", "surfaces": ["out", "back"], "type": "symmetry"}],
                         "periodic": [{"name": "Cut", "side_a": ["first"], "side_b": ["last"], "transform": {"type": "rotation", "axis": [0.0, 0.0, 1.0]}}]}]
        }))
        .unwrap();
        s.resolve();
        s
    }

    /// The torque on the shaft for a metre of it, in ρν², if the fluid went round in circles only.
    fn torque_in_circles(&self) -> f64 {
        let [r1, r2] = self.radii();
        4.0 * PI * self.re * r1 * r2 * r2 / (r2 * r2 - r1 * r1)
    }
}

/// The speed outwards at the middle of the gap where the fluid is thrown out, in ν/d, and the torque on the shaft and on the casing for a metre of it, in ρν².
fn answers(s: &FvSolver, flow: &Flow, n: usize) -> [f64; 3] {
    let u = |i: usize, k: usize| {
        let c = i + 2 * n * k; // the first of the two cells round the shaft
        let (x, y) = ((0.25 * SLICE).cos(), (0.25 * SLICE).sin());
        s.flow.u[0].cells[c] * x + s.flow.u[1].cells[c] * y
    };
    // between four cells across the gap, and up to the plane between two rings, where the speed has its peak
    let middle = |k: usize| (9.0 * (u(n / 2 - 1, k) + u(n / 2, k)) - u(n / 2 - 2, k) - u(n / 2 + 1, k)) / 16.0;
    let out = middle(0) + (middle(0) - middle(1)) / 8.0;
    let of = |body: &str| ReportSpec { id: body.into(), quantity: ReportQuantity::Moment { body: Some(body.into()), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    let torque = s.sample(&[of("shaft"), of("casing")]);
    let whole = (2.0 * PI / SLICE) / (0.5 * flow.pair) * flow.re * flow.re;
    [out * flow.re, -torque[0].value * whole, torque[1].value * whole]
}

/// How far `a` is from `b`, in per cent.
fn off(a: f64, b: f64) -> f64 {
    100.0 * (a / b - 1.0)
}

/// `iterations` of the steady solver on `n` by `n` cells, and the answers at the end of them. The rings grow out of a weak stream, and how fast they do
/// hangs on the damping: 0.9 has them in a third of the time that the usual 0.6 takes, with the same end.
fn steady(flow: &Flow, n: usize, iterations: usize) -> [f64; 3] {
    let mut s = FvSolver::new(&flow.setup(), "Gap", flow.mesh(n)).unwrap();
    s.set_numerics(&FvNumerics { momentum_relaxation: Some(0.9), ..Default::default() });
    for _ in 0..iterations {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let a = answers(&s, flow, n);
    let circles = flow.torque_in_circles();
    println!(
        "R1/R2 {}, Re {}, {n} x {n} cells: outwards {:.3} ν/d; torque {:.1} ρν² on the shaft, {:.1} on the casing, {circles:.1} in circles",
        flow.ratio, flow.re, a[0], a[1], a[2]
    );
    a
}

/// Below the threshold (68.2) the rings fade and the shaft is as hard to turn as the circles make it; above it they stand, with the speed and the torque of
/// the published calculations.
#[test]
fn rings_come_above_the_threshold_with_the_published_speed_and_torque() {
    let slow = Flow { ratio: 0.5, pair: PAIR, re: 60.0 };
    let [out, shaft, casing] = steady(&slow, 24, 500);
    assert!(out < 0.3, "the rings should fade, and go outwards with {out}");
    let circles = slow.torque_in_circles();
    assert!(off(shaft, circles).abs() < 1.0 && off(casing, circles).abs() < 1.0, "torque {shaft} and {casing}, in circles {circles}");

    let [out, ..] = steady(&Flow { ratio: 0.5, pair: PAIR, re: 106.066 }, 24, 500);
    println!("    Jones 1985: outwards 17.9705 ({:+.1} %)", off(out, 17.9705));
    assert!(off(out, 17.9705).abs() < 2.5, "outwards {out}");

    let [_, shaft, casing] = steady(&Flow { ratio: 0.5, pair: 1.988, re: 78.8 }, 24, 700);
    println!("    Moser and others 1983: torque 1487 ({:+.1} % and {:+.1} %)", off(shaft, 1487.0), off(casing, 1487.0));
    assert!(off(shaft, 1487.0).abs() < 2.0 && off(casing, 1487.0).abs() < 2.0, "torque {shaft} and {casing}");
}

/// All the published flows on a finer mesh: three speeds of the shaft for the stream between the rings, and the torque in a wide and in a narrow gap.
#[test]
#[ignore = "takes ten minutes"]
fn speed_and_torque_of_the_rings_in_five_flows() {
    // just above the threshold the rings hang on how the mesh resolves it, and they take long to grow
    for (re, want, within, iterations) in [(72.4569, 4.23363, 2.0, 3200), (106.066, 17.9705, 0.6, 1200), (150.0, 33.6805, 0.6, 1100)] {
        let [out, ..] = steady(&Flow { ratio: 0.5, pair: PAIR, re }, 48, iterations);
        println!("    Jones 1985: outwards {want} ({:+.2} %)", off(out, want));
        assert!(off(out, want).abs() < within, "Re {re}: outwards {out}, published {want}");
    }
    // Marcus gives the torque in ρU²d² with the shaft's speed U: times Re² in ρν²
    for (flow, want) in [(Flow { ratio: 0.5, pair: 1.988, re: 78.8 }, 1487.0), (Flow { ratio: 0.875, pair: 2.5, re: 139.22 }, 3.3539 * 139.22 * 139.22)] {
        let [_, shaft, casing] = steady(&flow, 48, 1500);
        println!("    published torque {want:.0} ({:+.2} % and {:+.2} %)", off(shaft, want), off(casing, want));
        assert!(off(shaft, want).abs() < 0.5 && off(casing, want).abs() < 0.5, "torque {shaft} and {casing}, published {want}");
    }
}
