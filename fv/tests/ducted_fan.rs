// SPDX-License-Identifier: AGPL-3.0-or-later
//! An axial fan in its duct (validation case `fv-fan-fan01`): pressure rise, shaft power and velocities against the open benchmark
//! FAN-01: F. Krömer, C. Junger, S. Becker, M. Kaltenbacher, F. Czwielong and S. Schoder, "FAN 01 Benchmark: Low pressure Axial Fan in
//! a short Duct", https://zenodo.org/records/20037409 (CC BY 4.0), measured in an ISO 5801 inlet test chamber and described in S.
//! Schoder and F. Czwielong, https://arxiv.org/abs/2211.12014.
//!
//! The rotor has nine blades between a hub of 248 mm and a tip circle of 495 mm, and turns at 1486 rpm in a duct of 500 mm with a
//! bell mouth in front and a short diffuser behind. Air is drawn from the chamber through the fan and blown into the room, so the rise
//! is from the total pressure in front to the static pressure of the room.
//!
//! One blade's sector is run in a rotating zone (frozen rotor), with the gap of 2.5 mm at the tip, the duct at rest, and a room of
//! 2.5 m behind it. k-ω SST, first cells at y+ 1 on the blade.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test ducted_fan -- --ignored --nocapture`.

#[path = "common/blade.rs"]
#[allow(dead_code)]
mod blade;
#[path = "common/closure.rs"]
mod closure;
#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use blade::{laid_off, numbers, sector, table, Blade, Face, Fineness, Ring, P2};
use closure::Closure;
use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;
use turned::pieces;

const BLADES: usize = 9;
const RPM: f64 = 1486.0;
/// The volume flow the fan was designed for (m³/s), and those of its characteristic: two of them, 1.36 and 1.45, stand between points of
/// the measured one.
const DESIGN: f64 = 1.4032;
const FLOWS: [f64; 8] = [1.1861, 1.3056, 1.36, DESIGN, 1.45, 1.4941, 1.6998, 1.9072];
/// Standard air of ISO 5801.
const DENSITY: f64 = 1.2;
const VISCOSITY: f64 = 1.81e-5;

/// The planes the velocities were measured in, in front of the blades and behind them (heights in mm). The data set gives them as 20
/// and 90 mm from an origin it does not name; 70 mm apart they fit in front of the blades' nose and behind the trailing edge at the
/// hub only about here.
const PLANES: [f64; 2] = [28.0, -42.0];

/// Radius and chord (mm) and the chord line's angle from the axis (degrees), cut from the data set's CAD model.
const STATIONS: [[f64; 3]; 12] = [
    [124.0, 99.3, 43.4],
    [135.0, 89.73, 48.05],
    [150.0, 79.17, 53.33],
    [165.0, 71.34, 57.15],
    [180.0, 65.82, 60.26],
    [195.0, 61.55, 62.85],
    [210.0, 58.49, 65.10],
    [225.0, 56.50, 67.09],
    [235.0, 55.76, 68.31],
    [240.0, 55.40, 68.89],
    [244.0, 55.07, 69.30],
    [247.5, 54.77, 69.64],
];

/// The section: a NACA 4510 (4510's camber and thickness as they fit the CAD model's sections, 3.8 % and 10.45 %) cut at 95.6 % of
/// its chord, which leaves the trailing edge 0.6 mm thick.
fn section(x: f64, upper: bool, _: f64, _: f64) -> P2 {
    let (thick, camber, cut) = (0.1045, 0.038, 0.956);
    let mean = |x: f64| 4.0 * camber * x * (1.0 - x);
    let at = x * cut;
    let half = 5.0 * thick * (0.2969 * at.sqrt() - 0.1260 * at - 0.3516 * at.powi(2) + 0.2843 * at.powi(3) - 0.1015 * at.powi(4));
    let [x, y] = laid_off(at, upper, half, mean(at), 4.0 * camber * (1.0 - 2.0 * at));
    // over the cut chord, whose line runs from the nose to the middle of the cut
    [x / cut, (y - x * mean(cut) / cut) / cut]
}

// Heights over the blades' radial line, upstream positive, and radii (mm). The hub's front edge is rounded with 15 mm; the last 30° of
// the arc, where the grid would lie flat, are left out.
const HUB: f64 = 124.0;
const TIP: f64 = 247.5;
const DUCT: f64 = 250.0;
const BELL_MOUTH: f64 = 150.5;
const FRONT: f64 = 59.49;
const ROUNDED: f64 = 46.5;
const BACK: f64 = -53.5;
const DIFFUSER: f64 = -95.5;
const EXIT: f64 = -223.5;
const EXIT_RADIUS: f64 = 275.0;
/// The start of the duct (in front of the bell mouth its wall slides along with the stream, which stands for the free stream drawn from
/// the chamber), and the room's end and radius.
const START: f64 = 1000.0;
const ROOM: f64 = -3000.0;
const FAR: f64 = 1250.0;

const PATCHES: [(&str, PatchKind); 8] = [
    ("blade", PatchKind::Wall),
    ("hub", PatchKind::Wall),
    ("duct", PatchKind::Wall),
    ("stream", PatchKind::Wall),
    ("inlet", PatchKind::Patch),
    ("outlet", PatchKind::Patch),
    ("room", PatchKind::Patch),
    ("front", PatchKind::Wall),
];

/// Where a ring of radius `r` runs at the height `z` (mm): the hub's ring follows its rounded edge and the duct's the diffuser.
fn contour(r: f64, z: f64) -> f64 {
    let hub = HUB - 15.0 + (15.0f64.powi(2) - (z.clamp(ROUNDED, FRONT) - ROUNDED).powi(2)).sqrt();
    let duct = DUCT + (EXIT_RADIUS - DUCT) * ((DIFFUSER - z) / (DIFFUSER - EXIT)).clamp(0.0, 1.0);
    if r <= HUB {
        r * hub / HUB
    } else if r <= DUCT {
        hub + (r - HUB) / (DUCT - HUB) * (duct - hub)
    } else {
        duct + (r - DUCT) / (FAR - DUCT) * (FAR - duct)
    }
}

/// The blade, and the cells round it on a grid `fine` times as fine along each direction as the base grid.
fn blade_and_block(fine: f64) -> (Blade<'static>, Fineness) {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let blade = Blade {
        count: BLADES,
        stations: STATIONS.iter().map(|[r, c, stagger]| [r * 1e-3, c * 1e-3, 90.0 - stagger, 1.0, 1.0]).collect(),
        section: &section,
        hung: 0.42,
        // the sections at the hub nearly fill the pitch: in its middle
        at: 0.045,
    };
    let mut block = Fineness { side: 2 * n(24.0), edge: 2 * n(3.0), out: n(32.0), first: 1.5e-5 / fine, shift: 0 };
    block.shift = block.upright() - 1;
    (blade, block)
}

/// One blade's sector in metres; `fine` is the number of cells along each direction over the base grid's.
pub fn mesh(fine: f64) -> PolyMesh {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let h = |x: f64| x / fine;
    let (blade, block) = blade_and_block(fine);
    let above = pieces(ROUNDED, &[(FRONT, n(6.0), h(3.0), h(0.8)), (BELL_MOUTH, n(14.0), h(0.8), h(15.0)), (START, n(10.0), h(15.0), h(150.0))]);
    let below = pieces(BACK, &[(DIFFUSER, n(12.0), h(0.8), h(5.0)), (EXIT, n(16.0), h(5.0), h(5.0)), (ROOM, n(24.0), h(5.0), h(400.0))]);
    let radii = pieces(0.0, &[(HUB, n(14.0), h(14.0), h(1.0)), (TIP, n(40.0), h(0.15), h(0.3)), (DUCT, n(10.0), h(0.15), h(0.04)), (FAR, n(18.0), h(0.5), h(150.0))]);
    let metres = |v: &[f64]| v.iter().map(|x| x * 1e-3).collect::<Vec<f64>>();
    let rings: Vec<Ring> = metres(&radii).into_iter().map(|r| Ring { r, above: metres(&above), below: metres(&below) }).collect();
    let near = |a: f64, b: f64| (1e3 * a - b).abs() < 1e-6;
    sector(
        &blade,
        &block,
        &rings,
        |r, z| (r * 1e3 < HUB && z * 1e3 > BACK && z * 1e3 < FRONT) || (r * 1e3 > DUCT && z * 1e3 > EXIT),
        |r, z| 1e-3 * contour(1e3 * r, 1e3 * z),
        &PATCHES,
        |face| match face {
            Face::Blade => 0,
            Face::Ring { r, .. } if near(r, HUB) => 1,
            Face::Ring { r, z } if near(r, DUCT) => {
                if 1e3 * z > BELL_MOUTH {
                    3
                } else {
                    2
                }
            }
            Face::Ring { .. } => 6,
            Face::Level { z, .. } if near(z, START) => 4,
            Face::Level { z, .. } if near(z, ROOM) => 5,
            Face::Level { r, .. } if 1e3 * r < HUB => 1,
            Face::Level { .. } => 7,
        },
    )
}

pub struct Point {
    pub cells: usize,
    pub iterations: usize,
    /// Total-to-static pressure rise (Pa) and shaft power (W).
    pub rise: f64,
    pub power: f64,
    /// Bands of the radius in the two [`PLANES`]: the band's middle over the duct's radius, and the mean velocities along the duct and
    /// with the rotation (m/s).
    pub velocities: [Vec<[f64; 3]>; 2],
}

/// Runs the fan at the volume flow `flow` (m³/s) until rise and power stand still within `rest` for 200 iterations, `most` at the
/// longest.
pub fn run(flow: f64, fine: f64, most: usize, rest: f64, closure: Closure) -> Point {
    let mesh = mesh(fine);
    let cells = mesh.n_cells();
    assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
    let speed = flow / (PI * (1e-3 * DUCT).powi(2));
    let axis = [0.0, 0.0, 1.0];
    let nu = VISCOSITY / DENSITY;
    let mut turbulence = InletTurbulence::auto(speed, nu);
    (turbulence.intensity.value, turbulence.intensity.locked) = (0.01, true);
    (turbulence.viscosity_ratio.value, turbulence.viscosity_ratio.locked) = (5.0, true);
    turbulence.refresh(speed, nu);
    let with_zone = json!({"type": "with_zone", "zone": "Rotor"});
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": DENSITY, "viscosity": VISCOSITY}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "steady", "gravity": null, "turbulence": closure.model(),
            "curvature_correction": closure.correction(),
            "initial": {"type": "uniform", "velocity": [0.0, 0.0, -speed]}}],
        "regions": [{"name": "Fan", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                {"name": "blade", "surfaces": ["blade"], "type": "wall", "motion": with_zone},
                {"name": "hub", "surfaces": ["hub"], "type": "wall", "motion": with_zone},
                {"name": "duct", "surfaces": ["duct"], "type": "wall"},
                {"name": "stream", "surfaces": ["stream"], "type": "wall", "motion": {"type": "slides", "velocity": [0.0, 0.0, -speed]}},
                {"name": "front", "surfaces": ["front"], "type": "wall", "slip": true},
                {"name": "inlet", "surfaces": ["inlet"], "type": "inlet", "speed": speed, "direction": [0.0, 0.0, -1.0], "turbulence": turbulence},
                {"name": "outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0, "backflow": "prevent"},
                {"name": "room", "surfaces": ["room"], "type": "outlet", "pressure": 0.0}],
            "periodic": [{"name": "Pitch", "side_a": ["side_a"], "side_b": ["side_b"], "transform": {"type": "rotation", "axis": axis, "angle": 360.0 / BLADES as f64}}],
            "zones": [{"name": "Rotor", "model": {"type": "rotating", "rpm": RPM},
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.5e-3 * (BELL_MOUTH + EXIT)], "axis": axis, "radius": 0.3, "length": 1e-3 * (BELL_MOUTH - EXIT)}}]}]
    }))
    .expect("the case");
    let mut solver = FvSolver::new(&setup, "Fan", mesh).unwrap_or_else(|e| panic!("{}", e.message));
    let moment = |b: &str| ReportSpec { id: b.into(), quantity: ReportQuantity::Moment { body: Some(b.into()), axis, origin: [0.0; 3] } };
    let pressure = ReportSpec { id: "inlet".into(), quantity: ReportQuantity::SurfaceAverage { field: "Pressure".into(), surface: "inlet".into(), component: 0 } };
    let reports = [moment("blade"), moment("hub"), pressure];
    let omega = RPM * PI / 30.0;
    let every = 50;
    let mut means: Vec<[f64; 2]> = vec![];
    let mut sum = [0.0; 2];
    let mut done = 0;
    for it in 1..=most {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
        done = it;
        let v = solver.sample(&reports);
        sum[0] -= (v[2].value + 0.5 * DENSITY * speed * speed) / every as f64;
        sum[1] -= omega * BLADES as f64 * (v[0].value + v[1].value) / every as f64;
        if it % every == 0 {
            means.push(sum);
            if it % (4 * every) == 0 {
                let [rise, power] = [0, 1].map(|i| means[means.len() - 4..].iter().map(|m| m[i]).sum::<f64>() / 4.0);
                println!("{it:5} iterations: rise {rise:.2} Pa, power {power:.2} W");
            }
            sum = [0.0; 2];
            let last = &means[means.len().saturating_sub(5)..];
            let spread = |i: usize| {
                let (lo, hi) = last.iter().fold((f64::MAX, f64::MIN), |(lo, hi), m| (lo.min(m[i]), hi.max(m[i])));
                hi - lo
            };
            if last.len() == 5 && spread(0) < rest * 126.0 && spread(1) < rest * 333.0 {
                break;
            }
        }
    }
    let last = &means[means.len().saturating_sub(4).max(means.len() / 2)..];
    let [rise, power] = [0, 1].map(|i| last.iter().map(|m| m[i]).sum::<f64>() / last.len() as f64);
    let [want, watts] = measured(flow);
    println!(
        "{flow:.3} m3/s {cells:7} cells {done:5} iterations: rise {rise:.1} Pa, measured {want:.1}; power {power:.1} W, measured {watts:.1} ({:+.1} %); efficiency {:.1} %, measured {:.1}{}",
        100.0 * (power / watts - 1.0),
        100.0 * flow * rise / power,
        100.0 * flow * want / watts,
        closure.told()
    );
    println!("  {:.1} % of the flow runs back in front of the blades' tips; {:+.2} Pa on the room's wall beside the jet", 100.0 * back_in_front(&solver), beside_the_jet(&solver));
    Point { cells, iterations: done, rise, power, velocities: PLANES.map(|z| velocities(&solver, z)) }
}

/// The share of the flow that runs back just in front of the blades' tips, which end at 9.4 mm: air that leaks over the tips.
fn back_in_front(solver: &FvSolver) -> f64 {
    let (mesh, along) = (&solver.flow.m.mesh, &solver.flow.u[2].cells);
    let (mut back, mut net) = (0.0, 0.0);
    for (c, x) in mesh.cell_centres().iter().enumerate() {
        if x[0].hypot(x[1]) < 1e-3 * DUCT && (9.6e-3..12e-3).contains(&x[2]) {
            let flow = mesh.cell_volumes()[c] * along[c];
            back += flow.max(0.0);
            net -= flow;
        }
    }
    back / net
}

/// The mean pressure (Pa) on the room's wall round the fan's exit, out to 1.1 times its radius. When the air in the room has begun to
/// turn it is under nought, and the fan has that much less to blow against.
fn beside_the_jet(solver: &FvSolver) -> f64 {
    let (mesh, ni) = (&solver.flow.m.mesh, solver.flow.m.n_internal());
    let wall = mesh.patches().iter().find(|p| p.name == "front").expect("the room's wall");
    let (mut push, mut area) = (0.0, 0.0);
    for f in wall.faces() {
        let [x, y, _] = mesh.face_centres()[f];
        if x.hypot(y) < 1.1e-3 * EXIT_RADIUS {
            let a = mesh.face_areas()[f][2].abs();
            push += a * DENSITY * solver.flow.p.boundary[f - ni];
            area += a;
        }
    }
    push / area
}

/// The middles of the bands of 4 % of the duct's radius that velocities are compared in.
fn bands() -> impl Iterator<Item = f64> {
    (0..12).map(|i| 0.54 + 0.04 * i as f64)
}

/// The run's mean velocities over the circumference in the plane at the height `at` (mm), band by band.
fn velocities(solver: &FvSolver, at: f64) -> Vec<[f64; 3]> {
    let (mesh, u) = (&solver.flow.m.mesh, &solver.flow.u);
    // the cells that the plane cuts: the area of the cut, and where it begins and ends as shares of the duct's radius
    let cuts: Vec<(usize, f64, [f64; 2])> = (0..mesh.n_cells())
        .filter_map(|c| {
            let corners = || mesh.cell_faces(c).iter().flat_map(|&f| mesh.face(f)).map(|&p| mesh.points()[p].map(|v| 1e3 * v));
            let [low, high] = reach(corners().map(|p| p[2]));
            (low <= at && at < high).then(|| (c, mesh.cell_volumes()[c] / (high - low), reach(corners().map(|p| p[0].hypot(p[1]) / DUCT))))
        })
        .collect();
    bands()
        .map(|band| {
            let (mut area, mut down, mut round) = (0.0, 0.0, 0.0);
            for &(c, whole, [inner, outer]) in &cuts {
                let (a, x) = (whole * ((outer.min(band + 0.02) - inner.max(band - 0.02)) / (outer - inner)).max(0.0), mesh.cell_centres()[c]);
                area += a;
                down -= a * u[2].cells[c];
                round += a * (x[0] * u[1].cells[c] - x[1] * u[0].cells[c]) / x[0].hypot(x[1]);
            }
            [band, down / area, round / area]
        })
        .collect()
}

fn reach(values: impl Iterator<Item = f64>) -> [f64; 2] {
    values.fold([f64::MAX, f64::MIN], |[low, high], v| [low.min(v), high.max(v)])
}

/// The velocities measured by laser Doppler at 1.4 m³/s in one of the two [`PLANES`], in the same bands.
fn measured_velocities(plane: usize) -> Vec<[f64; 3]> {
    let points = numbers::<5>(include_str!("../../validation/fv-fan-fan01/velocities.csv"));
    bands()
        .map(|band| {
            let here: Vec<&[f64; 5]> = points.iter().filter(|m| m[0] == plane as f64 && (m[1] - band).abs() < 0.02).collect();
            let mean = |c: usize| here.iter().map(|m| m[c]).sum::<f64>() / here.len() as f64;
            [band, mean(2), mean(3)]
        })
        .collect()
}

/// The measured total-to-static pressure rise (Pa) and shaft power (W) at a volume flow, with straight lines between the points.
fn measured(flow: f64) -> [f64; 2] {
    let curve = numbers::<3>(include_str!("../../validation/fv-fan-fan01/characteristic.csv"));
    [1, 2].map(|c| table(&curve, flow, c))
}

/// Runs the design flow, at which velocities were measured too, and prints them beside the run's, band by band.
pub fn compared(fine: f64, most: usize, rest: f64, closure: Closure) -> Point {
    let p = run(DESIGN, fine, most, rest, closure);
    for (plane, name) in ["in front of the blades", "behind them"].into_iter().enumerate() {
        println!("{name}: r/R, along the duct (measured), with the rotation (measured), m/s");
        for (a, b) in p.velocities[plane].iter().zip(measured_velocities(plane)) {
            println!("  {:.2}  {:6.2} ({:6.2})  {:6.2} ({:6.2})", a[0], a[1], b[1], a[2], b[2]);
        }
    }
    p
}

/// The rise and the power may be off by no more than these shares of the measured ones.
fn within(flow: f64, p: &Point, rise: f64, power: f64) {
    let want = measured(flow);
    assert!((p.rise / want[0] - 1.0).abs() < rise, "{flow} m³/s: the pressure rises by {:.0} Pa, measured {:.0}", p.rise, want[0]);
    assert!((p.power / want[1] - 1.0).abs() < power, "{flow} m³/s: the shaft takes {:.0} W, measured {:.0}", p.power, want[1]);
}

/// A grid small enough to run with the other tests, ended before the room behind the fan is at rest.
#[test]
fn a_coarse_fan_takes_about_the_measured_power() {
    let p = run(DESIGN, 0.4, 150, 0.01, Closure::Sst);
    within(DESIGN, &p, 0.3, 0.15);
}

/// The blades as they are 200 mm from the axis, rolled out to a straight row that stands still in the air it meets: one cell thick, between two sides that the air
/// slides along. Along x it runs as the fan does round its axis.
fn row(fine: f64) -> PolyMesh {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let h = |x: f64| x / fine;
    let (blade, block) = blade_and_block(fine);
    let above = pieces(ROUNDED, &[(150.0, n(16.0), h(1.5), h(12.0)), (300.0, n(8.0), h(12.0), h(30.0))]);
    let below = pieces(BACK, &[(-150.0, n(20.0), h(1.5), h(6.0)), (-500.0, n(20.0), h(6.0), h(40.0))]);
    let metres = |v: &[f64]| v.iter().map(|x| x * 1e-3).collect::<Vec<f64>>();
    let rings: Vec<Ring> = [0.199, 0.201].into_iter().map(|r| Ring { r, above: metres(&above), below: metres(&below) }).collect();
    let names = [("blade", PatchKind::Wall), ("sides", PatchKind::Wall), ("inlet", PatchKind::Patch), ("outlet", PatchKind::Patch)];
    let bent = sector(
        &blade,
        &block,
        &rings,
        |_, _| false,
        |r, _| r,
        &names,
        |face| match face {
            Face::Blade => 0,
            Face::Ring { .. } => 1,
            Face::Level { z, .. } if z > 0.0 => 2,
            Face::Level { .. } => 3,
        },
    );
    let p = bent.points();
    let inner = |a: usize| p[a][0].hypot(p[a][1]) < 0.2;
    // both ends of an edge through the thickness go to the mean of their places
    let mut other = vec![0; p.len()];
    for f in 0..bent.owner().len() {
        let q = bent.face(f);
        for (a, b) in q.iter().zip(q.iter().cycle().skip(1)).filter(|(a, b)| inner(**a) != inner(**b)) {
            (other[*a], other[*b]) = (*b, *a);
        }
    }
    let along = |a: usize| 0.2 * p[a][1].atan2(p[a][0]);
    let points = (0..p.len()).map(|a| [0.5 * (along(a) + along(other[a])), if inner(a) { 1e-3 } else { -1e-3 }, 0.5 * (p[a][2] + p[other[a]][2])]).collect();
    let faces = (0..bent.owner().len()).map(|f| bent.face(f).to_vec()).collect();
    PolyMesh::new(points, faces, bent.owner().to_vec(), bent.neighbour().to_vec(), bent.patches().to_vec()).expect("the row")
}

/// The flow past a sharp edge where it counts most, a blade's trailing edge (0.6 mm thick): it sets how much the row turns the air. On a grid twice as fine with
/// cells four times as short at that edge the row raises the pressure by 153.5 Pa. On this one it was 143 Pa before the solver had its rules for layers along
/// walls and round edges (`grad/layers.rs`, `grad/edges.rs`), and 151 Pa with the first alone.
#[test]
fn a_row_of_the_fans_blades_raises_the_pressure_as_on_finer_grids() {
    let mesh = row(0.5);
    let cells = mesh.n_cells();
    assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
    let along = 9.9;
    let wind = [-0.2 * RPM * PI / 30.0, 0.0, -along];
    let speed = wind[0].hypot(along);
    let mut turbulence = InletTurbulence::auto(speed, VISCOSITY / DENSITY);
    (turbulence.intensity.value, turbulence.intensity.locked) = (0.01 * along / speed, true);
    (turbulence.viscosity_ratio.value, turbulence.viscosity_ratio.locked) = (5.0, true);
    turbulence.refresh(speed, VISCOSITY / DENSITY);
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": DENSITY, "viscosity": VISCOSITY}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "steady", "gravity": null, "turbulence": Closure::Sst.model(),
            "initial": {"type": "uniform", "velocity": wind}}],
        "regions": [{"name": "Row", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                {"name": "blade", "surfaces": ["blade"], "type": "wall"},
                {"name": "sides", "surfaces": ["sides"], "type": "wall", "slip": true},
                {"name": "inlet", "surfaces": ["inlet"], "type": "inlet", "speed": speed, "direction": wind.map(|w| w / speed), "turbulence": turbulence},
                {"name": "outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0, "backflow": "prevent"}],
            "periodic": [{"name": "Pitch", "side_a": ["side_a"], "side_b": ["side_b"],
                "transform": {"type": "translation", "offset": [0.4 * PI / BLADES as f64, 0.0, 0.0]}}]}]
    }))
    .expect("the case");
    let mut solver = FvSolver::new(&setup, "Row", mesh).unwrap_or_else(|e| panic!("{}", e.message));
    for it in 1..=500 {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
    }
    let pressure = ReportSpec { id: "inlet".into(), quantity: ReportQuantity::SurfaceAverage { field: "Pressure".into(), surface: "inlet".into(), component: 0 } };
    let rise = -(solver.sample(&[pressure])[0].value + 0.5 * DENSITY * along * along);
    println!("a row of blades on {cells} cells raises the pressure by {rise:.1} Pa, on finer grids 153.5");
    assert!((rise / 153.5 - 1.0).abs() < 0.015, "{rise:.1} Pa");
}

/// At the flow the velocities were measured at: rise, power, and the velocities away from hub and tip. The rise sinks for some 2700 iterations, while the air
/// that runs back in front of the blades' tips spreads. On the way it stands still within 0.6 Pa for 200 iterations, 3 to 4 Pa above its end, so this run and
/// those below rest only when their means lie within 0.25 Pa.
#[test]
#[ignore = "half an hour: 120 000 cells (standard tier)"]
fn the_fan_at_its_design_flow() {
    let p = compared(0.7, 4000, 0.002, Closure::Sst);
    within(DESIGN, &p, 0.1, 0.03);
    for (run, measured) in p.velocities[1].iter().zip(measured_velocities(1)).filter(|(a, _)| (0.6..0.84).contains(&a[0])) {
        assert!((run[1] / measured[1] - 1.0).abs() < 0.08 && (run[2] - measured[2]).abs() < 0.7, "behind the blades at r/R {:.2}: {run:?}, measured {measured:?}", run[0]);
    }
}

/// The curvature correction that the advisor suggests for all that turns: the rise comes nearer to the measured one than without it.
#[test]
#[ignore = "20 minutes: 120 000 cells, the curvature correction on (standard tier)"]
fn the_curvature_correction_brings_the_rise_nearer() {
    let p = compared(0.7, 4000, 0.002, Closure::Corrected);
    within(DESIGN, &p, 0.05, 0.03);
}

/// The characteristic from where the blades stall to nearly free delivery, every flow until it rests.
fn characteristic(closure: Closure) {
    for flow in FLOWS {
        let p = run(flow, 0.7, 4000, 0.002, closure);
        within(flow, &p, 0.25, 0.10);
    }
}

#[test]
#[ignore = "two and a half hours: 120 000 cells, eight flows (full tier)"]
fn the_fans_characteristic() {
    characteristic(Closure::Sst);
}

#[test]
#[ignore = "two hours: 120 000 cells, eight flows, the curvature correction on (full tier)"]
fn the_curvature_correction_along_the_characteristic() {
    characteristic(Closure::Corrected);
}

/// The blades' boundary layers start laminar at this Reynolds number, and the model that knows it comes nearer.
#[test]
#[ignore = "half an hour: 120 000 cells, the transition equation on (full tier)"]
fn the_transition_equation_brings_the_fan_nearer() {
    let p = run(DESIGN, 0.7, 4000, 0.002, Closure::Transition);
    within(DESIGN, &p, 0.05, 0.03);
}

/// The design flow on four grids. From the third to the finest the rise still falls by 6 % (136.9 and 129.1 Pa) and the power by 2.6 %. The coarsest does not come
/// to rest: its rise goes up and down by several pascals in some 200 iterations, and its numbers are means. The air in the room behind the fan, which began to
/// turn in long runs up to 0.14.0 and lifted the rise, stays where it is: the pressure on the wall beside the jet is within 0.5 Pa of nothing, also after 4000
/// iterations.
///
/// On the finest grid the rise stands still at 156 Pa for 200 iterations, and then sinks on for thousands while the air that runs back at the tips spreads. So that
/// run rests only when the last means lie closer together.
#[test]
#[ignore = "three and a half hours: 25 000 to 355 000 cells (full tier)"]
fn the_design_flow_does_not_hang_on_the_grid() {
    let runs = [(0.4, 4000), (0.5, 4000), (0.7, 4000), (1.0, 6000)];
    let [.., medium, fine] = runs.map(|(fine, most)| run(DESIGN, fine, most, 0.002, Closure::Sst));
    assert!((fine.rise / medium.rise - 1.0).abs() < 0.08 && (fine.power / medium.power - 1.0).abs() < 0.04, "{:.1} Pa and {:.1} W on {} cells", fine.rise, fine.power, fine.cells);
    within(DESIGN, &fine, 0.05, 0.03);
}

/// On this grid the correction takes the rise past the measurement: 117.8 Pa and 319 W after 5650 iterations, 7 and 4 % under it, where the run without it
/// stands 2 % over it in rise and 1 % under it in power. (0.14.0 gave 3 and 4 % under.)
#[test]
#[ignore = "two and a half hours: 355 000 cells, the curvature correction on (full tier)"]
fn the_finest_grid_with_the_curvature_correction() {
    let p = run(DESIGN, 1.0, 6000, 0.002, Closure::Corrected);
    within(DESIGN, &p, 0.1, 0.06);
}
