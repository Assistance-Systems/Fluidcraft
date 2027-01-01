// SPDX-License-Identifier: AGPL-3.0-or-later
//! A wheel that rolls along the ground, against published calculations of the drag, the lift and the moment on it.
//!
//! The wheel is a cylinder of diameter d and width W just above the ground. Seen from the wheel, the stream and the ground come towards it with the same
//! speed U, and its surface goes k times as fast: k = 1 rolls, k = 0 slides. The Reynolds number Ud/ν is 60 to 100, so the flow is laminar. The thin gap
//! below has a share of its own in the loads, which grows as the gap closes: Reynolds' equation for a film gives a drag of 4π/(Re √(G/d)) for a wide
//! wheel, and the turning wheel has the same against its rotation. The rest hardly depends on the gap.
//!
//! * Two dimensions: S. J. Terrington, M. C. Thompson and K. Hourigan, "The inner and outer solutions to the inertial flow over a rolling circular
//!   cylinder", J. Fluid Mech. (2023), doi:10.1017/jfm.2023.296, tables 2 and 4.
//! * A wheel as wide as it is high: the same authors, "Flow over a finite-span circular cylinder rolling along a plane wall: forces and moments", J.
//!   Fluid Mech. 1010 (2025) A15, table 6 for the outer flow and equations 2.36 for the gap.
//!
//! See `validation/fv-wheel-rolling/`.

use fluidcraft_case::numerics::FvNumerics;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::collections::HashMap;
use std::f64::consts::PI;

/// Thickness of the one layer of cells in two dimensions, in diameters.
const DEPTH: f64 = 0.1;
/// The lines of cells from the wheel end on the ground or on a box that reaches this far to either side of its axis and above it.
const BOX: f64 = 1.5;

/// Levels from `a` to `b`, each a `step` on from the one before, drawn together a little so that the last one is `b`.
fn levels(a: f64, b: f64, step: impl Fn(f64) -> f64) -> Vec<f64> {
    let mut l = vec![a];
    while l[l.len() - 1] < b {
        l.push(l[l.len() - 1] + step(l[l.len() - 1]));
    }
    let share = (b - a) / (l[l.len() - 1] - a);
    l.iter().map(|x| a + share * (x - a)).collect()
}

/// The mesh round a wheel of diameter 1 whose axis is the z axis. The ground lies `gap` below it.
struct Mesh {
    gap: f64,
    /// How many times finer than on the plainest mesh the cells are in the plane across the axis.
    fine: f64,
    /// How much longer each cell in the wake is than the one before it, as a share of its own length.
    wake: f64,
    /// The stream comes in this far ahead and goes out this far behind, and a wall without friction is this far above.
    room: [f64; 3],
    /// Half of a wheel of this half width, up to a wall without friction this far out to the side. None: two dimensions.
    width: Option<(f64, f64)>,
}

/// The plane across the axis: its points, the cells round the wheel and the cells of the circle that the wheel takes up.
struct Plane {
    points: Vec<[f64; 2]>,
    around: Vec<Vec<usize>>,
    within: Vec<Vec<usize>>,
}

impl Mesh {
    /// Points on a line of cells that leaves the wheel square to it, at the angle `p` from its lowest point, and comes to `end` in the direction
    /// `towards`. The first cell has the same thickness on every line that is long enough.
    fn line(&self, p: f64, end: [f64; 2], towards: f64) -> Vec<[f64; 2]> {
        let (n, e) = ([p.sin(), -p.cos()], [towards.cos(), towards.sin()]);
        let start = [0.5 * n[0], 0.5 * n[1]];
        let turn = (n[0] * e[0] + n[1] * e[1]).clamp(-1.0, 1.0).acos();
        let pull = (end[0] - start[0]).hypot(end[1] - start[1]) / (0.25 * turn).cos().powi(2);
        let curve: Vec<[f64; 2]> = (0..=400)
            .map(|i| {
                let s = i as f64 / 400.0;
                let (s2, s3) = (s * s, s * s * s);
                let at = |k: usize| (2.0 * s3 - 3.0 * s2 + 1.0) * start[k] + (s3 - 2.0 * s2 + s) * pull * n[k] + (3.0 * s2 - 2.0 * s3) * end[k] + (s3 - s2) * pull * e[k];
                [at(0), at(1)]
            })
            .collect();
        let mut along = vec![0.0];
        for w in curve.windows(2) {
            along.push(along[along.len() - 1] + (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]));
        }
        let (rings, first, length) = ((24.0 * self.fine).round() as i32, 0.01 / self.fine, along[400]);
        let sum = |q: f64, n: i32| (0..n).map(|j| q.powi(j)).sum::<f64>();
        let (mut lo, mut hi) = (1.0, 3.0);
        for _ in 0..60 {
            let q = 0.5 * (lo + hi);
            if first * sum(q, rings) < length {
                lo = q;
            } else {
                hi = q;
            }
        }
        (0..=rings)
            .map(|j| {
                let to = length * sum(lo, j) / sum(lo, rings);
                let i = along.partition_point(|a| *a < to).clamp(1, 400);
                let t = (to - along[i - 1]) / (along[i] - along[i - 1]);
                [0, 1].map(|k| curve[i - 1][k] + t * (curve[i][k] - curve[i - 1][k]))
            })
            .collect()
    }

    fn plane(&self) -> Plane {
        let ground = -0.5 - self.gap;
        // where a line comes down: like the circles that are square to wheel and ground close to the gap, farther out beside the wheel
        let foot = |p: f64| (0.75 * p).tan() / 1.5;
        let low = (1.5 * BOX).atan() / 0.75;
        let high = low + 0.55 * (PI - low);
        let wide = 0.0375 / self.fine;
        let mut half = vec![];
        for p in levels(0.0, low, |p| ((0.125 * self.gap.sqrt() + 0.06 * p) / self.fine).min(wide)) {
            let x = foot(p).min(BOX);
            half.push(self.line(p, [x, ground], -0.5 * PI + 0.25 * PI * (x / BOX).powi(4)));
        }
        let foremost = half.len() - 1;
        let n = ((high - low) / wide).ceil() as usize;
        for i in 1..=n {
            let t = i as f64 / n as f64;
            half.push(self.line(low + (high - low) * t, [BOX, ground + (BOX - ground) * t], 0.25 * PI * (t.powi(4) - (1.0 - t).powi(4))));
        }
        let n = ((PI - high) / wide).ceil() as usize;
        for i in 1..=n {
            let t = i as f64 / n as f64;
            half.push(self.line(high + (PI - high) * t, [BOX * (1.0 - t), BOX], 0.5 * PI - 0.25 * PI * (1.0 - t).powi(4)));
        }
        // all the way round: up on the right, down on the left
        let m = half.len() - 1;
        let lines: Vec<Vec<[f64; 2]>> = (0..2 * m).map(|i| if i <= m { half[i].clone() } else { half[2 * m - i].iter().map(|p| [-p[0], p[1]]).collect() }).collect();
        let rings = lines[0].len();
        let mut points: Vec<[f64; 2]> = lines.iter().flatten().copied().collect();
        let mut around = vec![];
        for i in 0..2 * m {
            let next = (i + 1) % (2 * m);
            around.extend((0..rings - 1).map(|j| vec![i * rings + j, next * rings + j, next * rings + j + 1, i * rings + j + 1]));
        }
        // from the box outwards: straight levels that go on from its sides
        let key = |p: [f64; 2]| p.map(|x| (x * 1e7).round() as i64);
        let mut known: HashMap<[i64; 2], usize> = (0..2 * m).map(|i| (key(lines[i][rings - 1]), i * rings + rings - 1)).collect();
        let grow = [0.2, self.wake, (3.0 * self.wake).min(0.2)];
        let [ahead, behind, above] = [0, 1, 2].map(|i| levels(BOX, self.room[i], |x| 2.0 * wide + grow[i] / self.fine * (x - BOX)));
        let sides: Vec<f64> = (foremost..=m).map(|i| lines[i][rings - 1]).filter(|p| (p[0] - BOX).abs() < 1e-9).map(|p| p[1]).collect();
        let mut x: Vec<f64> = lines.iter().map(|l| l[rings - 1]).filter(|p| (p[1] - BOX).abs() < 1e-9).map(|p| p[0]).collect();
        x.extend(ahead[1..].iter().map(|x| -x));
        x.extend(&behind[1..]);
        x.sort_by(f64::total_cmp);
        let y: Vec<f64> = sides.iter().chain(&above[1..]).copied().collect();
        for w in y.windows(2) {
            for v in x.windows(2) {
                if 0.5 * (w[0] + w[1]) < BOX && (0.5 * (v[0] + v[1])).abs() < BOX {
                    continue;
                }
                let corners = [[v[0], w[0]], [v[1], w[0]], [v[1], w[1]], [v[0], w[1]]];
                around.push(corners.map(|p| *known.entry(key(p)).or_insert_with(|| (points.push(p), points.len() - 1).1)).to_vec());
            }
        }
        // the circle that the wheel takes up: rings inwards and one cell in the middle
        let mut within = vec![];
        if self.width.is_some() {
            let mut outer: Vec<usize> = (0..2 * m).map(|i| i * rings).collect();
            for d in &levels(0.0, 0.36, |d| (0.02 + 0.2 * d) / self.fine)[1..] {
                let inner: Vec<usize> = (points.len()..points.len() + 2 * m).collect();
                points.extend(lines.iter().map(|l| l[0].map(|x| x * (1.0 - 2.0 * d))));
                within.extend((0..2 * m).map(|i| vec![outer[i], outer[(i + 1) % (2 * m)], inner[(i + 1) % (2 * m)], inner[i]]));
                outer = inner;
            }
            within.push(outer);
        }
        Plane { points, around, within }
    }

    /// Patches: wheel, ground, ahead, behind, above, middle and side.
    fn build(&self) -> PolyMesh {
        let plane = self.plane();
        let z = match self.width {
            None => vec![0.0, DEPTH],
            Some((half, side)) => {
                // short beside the flat end, where the friction on it is strongest
                let long = |d: f64| 0.008 + 0.2 * d;
                let mut z: Vec<f64> = levels(0.0, half, |d| long(d).min(0.06)).iter().rev().map(|d| half - d).collect();
                z.extend(&levels(half, side, |z| long(z - half))[1..]);
                z
            }
        };
        let n = plane.points.len();
        let points = z.iter().flat_map(|z| plane.points.iter().map(|p| [p[0], p[1], *z])).collect();
        let mut cells = vec![];
        for (k, from) in z[..z.len() - 1].iter().enumerate() {
            let beside = self.width.is_some_and(|(half, _)| *from > half - 1e-9);
            for c in plane.around.iter().chain(plane.within.iter().filter(|_| beside)) {
                let at = |i: usize, k: usize| c[i % c.len()] + n * k;
                let mut faces = vec![(0..c.len()).rev().map(|i| at(i, k)).collect(), (0..c.len()).map(|i| at(i, k + 1)).collect()];
                faces.extend((0..c.len()).map(|i| vec![at(i, k), at(i + 1, k), at(i + 1, k + 1), at(i, k + 1)]));
                cells.push(faces);
            }
        }
        let flat = if self.width.is_some() { PatchKind::Symmetry } else { PatchKind::Empty };
        let sides = [
            PatchSpec::new("wheel", PatchKind::Wall),
            PatchSpec::new("ground", PatchKind::Wall),
            PatchSpec::new("ahead", PatchKind::Patch),
            PatchSpec::new("behind", PatchKind::Patch),
            PatchSpec::new("above", PatchKind::Patch),
            PatchSpec::new("middle", flat),
            PatchSpec::new("side", if self.width.is_some() { PatchKind::Patch } else { PatchKind::Empty }),
        ];
        let last = z[z.len() - 1];
        build(points, &cells, &sides, |_, p| {
            let all = |f: &dyn Fn(&[f64; 3]) -> f64| p.iter().all(|q| f(q).abs() < 1e-7);
            if all(&|q| q[2]) {
                5
            } else if all(&|q| q[2] - last) {
                6
            } else if all(&|q| q[1] + 0.5 + self.gap) {
                1
            } else if all(&|q| q[0] + self.room[0]) {
                2
            } else if all(&|q| q[0] - self.room[1]) {
                3
            } else if all(&|q| q[1] - self.room[2]) {
                4
            } else {
                0
            }
        })
        .unwrap()
    }
}

/// The stream and the ground go along x with speed 1, and the wheel's surface goes `k` times as fast, at its lowest point the same way as the ground.
fn case(re: f64, k: f64, steady: bool, flat: bool) -> Setup {
    let mut boundaries = vec![
        json!({"name": "Wheel", "surfaces": ["wheel"], "type": "wall",
               "motion": {"type": "rotating", "rpm": 2.0 * k * 30.0 / PI, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}}),
        json!({"name": "Ground", "surfaces": ["ground"], "type": "wall", "motion": {"type": "slides", "velocity": [1.0, 0.0, 0.0]}}),
        json!({"name": "Ahead", "surfaces": ["ahead"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]}),
        json!({"name": "Behind", "surfaces": ["behind"], "type": "outlet", "pressure": 0.0}),
        json!({"name": "Above", "surfaces": ["above"], "type": "wall", "slip": true}),
    ];
    if !flat {
        boundaries.push(json!({"name": "Middle", "surfaces": ["middle"], "type": "symmetry"}));
        boundaries.push(json!({"name": "Side", "surfaces": ["side"], "type": "wall", "slip": true}));
    }
    serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / re}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": if steady { "steady" } else { "transient" },
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Road", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": boundaries}]
    }))
    .unwrap()
}

/// Drag, lift and moment on the wheel: C_D = D/(½ρU²dW), C_L = L/(½ρU²dW), C_M = M/(¼ρU²d²W), the moment about the axis in the direction of rolling.
fn loads(s: &FvSolver, width: f64) -> [f64; 3] {
    let body = Some("wheel".to_string());
    let force = |id: &str, direction| ReportSpec { id: id.into(), quantity: ReportQuantity::Force { body: body.clone(), direction } };
    let moment = ReportSpec { id: "moment".into(), quantity: ReportQuantity::Moment { body: body.clone(), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } };
    let v = s.sample(&[force("drag", [1.0, 0.0, 0.0]), force("lift", [0.0, 1.0, 0.0]), moment]);
    [v[0].value / (0.5 * width), v[1].value / (0.5 * width), v[2].value / (0.25 * width)]
}

/// The drag that the gap below a wide wheel makes, and the moment against its rotation: 4π/(Re √(G/d)).
fn film(re: f64, gap: f64) -> f64 {
    4.0 * PI / (re * gap.sqrt())
}

/// `iterations` of the steady solver, and the loads at the end of them. The film under the wheel is so thin that its pressure needs some 800 iterations
/// with the usual damping of a steady run (0.6), and 500 with 0.7. With 0.8 and more the wake never quite comes to rest.
fn steady(mesh: &Mesh, re: f64, k: f64, iterations: usize) -> (FvSolver, [f64; 3]) {
    let grid = mesh.build();
    let (cells, width) = (grid.n_cells(), mesh.width.map_or(DEPTH, |(half, _)| half));
    let mut s = FvSolver::new(&case(re, k, true, mesh.width.is_none()), "Road", grid).unwrap();
    s.set_numerics(&FvNumerics { momentum_relaxation: Some(0.7), ..Default::default() });
    for _ in 0..iterations {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let l = loads(&s, width);
    println!("Re {re}, k {k}, gap {}, {cells} cells: drag {:.3}, lift {:.3}, moment {:.3}", mesh.gap, l[0], l[1], l[2]);
    (s, l)
}

/// How far `a` is from `b`, in per cent.
fn off(a: f64, b: f64) -> f64 {
    100.0 * (a / b - 1.0)
}

/// A Reynolds number of 60 in two dimensions: the wake is steady (it sheds vortices from 88 on). Two papers have the drag and the lift 2 % apart.
#[test]
fn a_rolling_wheel_has_the_published_drag_and_lift() {
    let mesh = Mesh { gap: 0.0025, fine: 1.0, wake: 0.2, room: [10.0, 25.0, 25.0], width: None };
    let (_, [drag, lift, moment]) = steady(&mesh, 60.0, 1.0, 500);
    println!("    Terrington and others 2023: drag 6.137 ({:+.1} %), lift 1.909 ({:+.1} %)", off(drag, 6.1374), off(lift, 1.9089));
    println!("    Merlen and Frankiewicz 2011: drag 6.010 ({:+.1} %), lift 1.866 ({:+.1} %)", off(drag, 6.0099), off(lift, 1.8660));
    println!("    of it the film: drag {:.3}, moment {:.3}", film(60.0, 0.0025), -film(60.0, 0.0025));
    assert!(off(drag, 6.1374).abs() < 3.0 && off(drag, 6.0099).abs() < 3.0, "drag {drag}");
    assert!(off(lift, 1.9089).abs() < 5.0 && off(lift, 1.8660).abs() < 5.0, "lift {lift}");
    assert!(moment < -film(60.0, 0.0025), "moment {moment}");
}

/// A Reynolds number of 100 in two dimensions: the wake sheds a vortex every 14 diameters that the wheel rolls. Means and swings over the last periods.
/// The swings need fine cells in the wake: on 9 990 cells they are 13 to 16 % smaller, and the means 1 % off.
#[test]
#[ignore = "takes a quarter of an hour"]
fn a_rolling_wheel_sheds_vortices_as_published() {
    let mesh = Mesh { gap: 0.01, fine: 1.4, wake: 0.042, room: [10.0, 25.0, 25.0], width: None };
    let grid = mesh.build();
    let cells = grid.n_cells();
    let mut s = FvSolver::new(&case(100.0, 1.0, false, true), "Road", grid).unwrap();
    let dt = 0.1;
    let all: Vec<[f64; 3]> = (0..2500)
        .map(|_| {
            step_coupled(&mut s, &mut [], dt, 4, 0.0).unwrap();
            loads(&s, DEPTH)
        })
        .collect();
    let last = &all[1500..];
    let n = last.len() as f64;
    let mean = [0, 1, 2].map(|i| last.iter().map(|l| l[i]).sum::<f64>() / n);
    let swing = [0, 1, 2].map(|i| (last.iter().map(|l| (l[i] - mean[i]).powi(2)).sum::<f64>() / n).sqrt());
    let ups: Vec<usize> = (1..last.len()).filter(|&i| last[i - 1][1] < mean[1] && last[i][1] >= mean[1]).collect();
    let strouhal = (ups.len() - 1) as f64 / (dt * (ups[ups.len() - 1] - ups[0]) as f64);
    println!("Re 100, {cells} cells, {} periods: Strouhal number {strouhal:.4}, published 0.0722 ({:+.1} %)", ups.len() - 1, off(strouhal, 0.0722));
    for (i, (name, want, rms)) in [("drag", 3.1595, 0.0467), ("lift", 1.4916, 0.0772), ("moment", -1.5698, 0.0105)].into_iter().enumerate() {
        println!(
            "    {name}: mean {:.4}, published {want} ({:+.1} %); swings by {:.4} (RMS), published {rms} ({:+.0} %)",
            mean[i],
            off(mean[i], want),
            swing[i],
            off(swing[i], rms)
        );
        assert!(off(mean[i], want).abs() < 1.5, "mean {name} {}", mean[i]);
        assert!(off(swing[i], rms).abs() < 15.0, "{name} swings by {}", swing[i]);
    }
    assert!(off(strouhal, 0.0722).abs() < 2.0, "Strouhal number {strouhal}");
}

/// What the friction on the wheel's flat end gives of the drag and of the moment: half of the wheel, from the middle to z = `half`, is in the mesh.
fn on_the_end(s: &FvSolver, half: f64) -> [f64; 2] {
    let faces = &s.flow.patch_face_forces(&["wheel"])[0].1;
    let sum = faces.iter().filter(|(x, _)| x[2] > half - 1e-9).fold([0.0; 2], |a, (x, f)| [a[0] + f[0], a[1] + x[0] * f[1] - x[1] * f[0]]);
    [sum[0] / (0.5 * half), sum[1] / (0.25 * half)]
}

/// A wheel as wide as it is high at a Reynolds number of 100: steady with a horseshoe of slow fluid behind it, whether it rolls or slides. Drag and moment;
/// the lift goes on changing as the gap closes, and the paper has it for no gap at all.
///
/// The paper adds the friction on the two flat ends with the factor d/W in front of its integral, for the drag and for the moment (its equation 2.11). By its
/// own definitions of the two (1.1) that is half of the drag and a quarter of the moment that the ends give, and what is over here is about the rest.
#[test]
#[ignore = "takes a quarter of an hour"]
fn a_wheel_as_wide_as_it_is_high_rolls_and_slides() {
    let mesh = Mesh { gap: 0.01, fine: 0.5, wake: 0.2, room: [20.0, 50.0, 50.0], width: Some((0.5, 50.0)) };
    for (k, drag, moment) in [(1.0, 2.331, -1.467), (0.0, 2.107, -0.085)] {
        let (s, l) = steady(&mesh, 100.0, k, 500);
        let end = on_the_end(&s, 0.5);
        println!("    Terrington and others 2025: drag {drag} ({:+.1} %), moment {moment} ({:+.3})", off(l[0], drag), l[2] - moment);
        println!("    of it the friction on the two flat ends: drag {:.3}, moment {:.3}", end[0], end[1]);
        let (d, m) = (l[0] - 0.5 * end[0], l[2] - 0.75 * end[1]);
        println!("    with that friction counted as the paper prints it: drag {d:.3} ({:+.1} %), moment {m:.3} ({:+.3})", off(d, drag), m - moment);
        assert!(off(l[0], drag).abs() < 5.0 && off(d, drag).abs() < 3.0, "drag {} and {d}", l[0]);
        assert!((l[2] - moment).abs() < 0.11 && (m - moment).abs() < 0.07, "moment {} and {m}", l[2]);
        // a wide disk that turns in fluid at rest is held back on each side by 0.616 (pi/2) rho R^4 sqrt(nu omega^3) (von Karman 1921, Cochran 1934)
        let disk = -8.0 * 0.616 * 0.5 * PI * 0.5f64.powi(4) * (0.01 * 8.0 * k).sqrt();
        println!("    a disk that turns in fluid at rest: moment {disk:.3}");
        assert!(k == 0.0 || (0.95..1.2).contains(&(end[1] / disk)), "moment on the ends {}, from a disk {disk}", end[1]);
    }
}
