// SPDX-License-Identifier: AGPL-3.0-or-later
//! A baffled tank stirred by a Rushton turbine (validation case `fv-stirred-tank-rushton`): the power number against the
//! measurements of K. Rutherford, S. M. S. Mahmoudi, K. C. Lee and M. Yianneskis (1996), "The influence of Rushton impeller
//! blade and disk thickness on the mixing characteristics of stirred vessels", Trans. IChemE 74 A, 369-378.
//!
//! Their tank is 294 mm across and as deep, with four baffles of a tenth of that; the turbine a third of it across, a third of
//! it above the floor, with six flat blades (D/4 long, D/5 high) on a disk of 3D/4. They varied the thickness t of blades and
//! disk from 0.008 to 0.034 D and found `N_P = P / (ρ N³ D⁵) = 6.405 − 55.673 t/D` in turbulent flow. (The fit is quoted by J.
//! Gimbun, C. D. Rielly, Z. K. Nagy and J. J. Derksen (2012), AIChE J. 58, 3224-3241,
//! https://sites.ualberta.ca/~jos/pbl/jolius_cproof.pdf, with 4.99 at Re = 29 000 for t/D = 0.0204, between the measurements.)
//!
//! Half the tank is run, three blades and two baffles between a rotational periodic pair, on a grid of hexahedra about the axis whose
//! lines follow the flat sides of blades and baffles. The turbine stands in a rotating zone (frozen rotor), every baffle 15° from
//! the nearest blade. Water, k-ω SST, the free surface as a symmetry plane.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test stirred_tank -- --ignored --nocapture`.

#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::collections::HashMap;
use std::f64::consts::PI;
use turned::{pieces, two_sided};

/// Lengths in mm: the tank's diameter and depth, the turbine's diameter and its height over the floor.
const TANK: f64 = 294.0;
const D: f64 = 98.0;
const CLEARANCE: f64 = 98.0;
const WALL: f64 = TANK / 2.0;
const BAFFLE: f64 = WALL - TANK / 10.0;
const TIP: f64 = D / 2.0;
const INNER: f64 = D / 4.0;
const DISK: f64 = 0.375 * D;
const SHAFT: f64 = 7.5;
/// Half the height of a blade.
const HALF: f64 = 0.1 * D;
/// The rotating zone: its radius midway between blade tips and baffles, and half its height.
const ZONE: f64 = 0.5 * (TIP + BAFFLE);
const ZONE_HALF: f64 = 45.0;
const DENSITY: f64 = 998.2;
const VISCOSITY: f64 = 1.0e-3;
const REYNOLDS: f64 = 29_000.0;
/// How far round from a blade the next baffle stands (degrees).
const APART: f64 = 15.0;

/// The measured power number (Rutherford et al. 1996).
fn measured(t_over_d: f64) -> f64 {
    6.405 - 55.673 * t_over_d
}

/// A flat plate of the tank, a blade or a baffle, by the angle it stands at (degrees).
#[derive(Clone, Copy)]
struct Plate {
    at: f64,
    blade: bool,
}

/// The grid lines round the axis: each lies between the sides of two plates, a share of the way from the first to the second.
struct Around {
    lines: Vec<([(Plate, f64); 2], f64)>,
    /// What the cells after each line stand in: a blade, a baffle or liquid.
    inside: Vec<Option<bool>>,
    /// Half the plates' thickness.
    half: f64,
}

impl Around {
    fn new(thickness: f64, fine: f64) -> Around {
        let mut plates: Vec<Plate> = [30.0, 90.0, 150.0].map(|at| Plate { at, blade: true }).into();
        plates.extend([30.0 + APART, 120.0 + APART].map(|at| Plate { at, blade: false }));
        plates.sort_by(|a, b| a.at.total_cmp(&b.at));
        // from plate to plate: cells of 0.7 mm beside both at the turbine's rim, 2.4 mm on average
        let gap = |a: Plate, b: Plate| {
            let arc = (b.at - a.at).to_radians() * TIP - thickness;
            let n = 2 * ((arc * fine / 4.8).round() as usize).max(2);
            two_sided(n, 0.7 / fine / arc, 0.7 / fine / arc)
        };
        let across = ((4.0 * fine).round() as usize).max(2);
        let turned = |p: Plate, by: f64| Plate { at: p.at + by, ..p };
        let (first, last) = (plates[0], plates[plates.len() - 1]);
        let (mut lines, mut inside) = (vec![], vec![]);
        // the half ends halfway between two plates on both sides
        let before = turned(last, -180.0);
        let shares = gap(before, first);
        for &x in &shares[shares.len() / 2..shares.len() - 1] {
            lines.push(([(before, 1.0), (first, -1.0)], x));
            inside.push(None);
        }
        for (k, &p) in plates.iter().enumerate() {
            for i in 0..across {
                lines.push(([(p, -1.0), (p, 1.0)], i as f64 / across as f64));
                inside.push(Some(p.blade));
            }
            let next = plates.get(k + 1).copied().unwrap_or(turned(first, 180.0));
            let shares = gap(p, next);
            let end = if k + 1 < plates.len() { shares.len() - 1 } else { shares.len() / 2 };
            for &x in &shares[..end] {
                lines.push(([(p, 1.0), (next, -1.0)], x));
                inside.push(None);
            }
        }
        lines.push(([(last, 1.0), (turned(first, 180.0), -1.0)], 0.5));
        Around { lines, inside, half: 0.5 * thickness }
    }

    /// The angle of line `j` at the radius `r`. Along a plate the line keeps to its flat side; further in, where lines would cross,
    /// the angle stays as it is.
    fn angle(&self, j: usize, r: f64) -> f64 {
        let ([a, b], x) = self.lines[j];
        let side = |(p, s): (Plate, f64)| {
            let r = r.max(if p.blade { 0.87 * INNER } else { 0.6 * BAFFLE });
            p.at.to_radians() + s * (self.half / r).asin()
        };
        side(a) + (side(b) - side(a)) * x
    }
}

const PATCHES: [(&str, PatchKind); 7] = [
    ("impeller", PatchKind::Wall),
    ("shaft", PatchKind::Wall),
    ("tank", PatchKind::Wall),
    ("baffles", PatchKind::Wall),
    ("surface", PatchKind::Symmetry),
    ("side_a", PatchKind::Patch),
    ("side_b", PatchKind::Patch),
];

/// Half the tank in metres. `fine` is the number of cells along each direction over the base grid's (388 000 cells at 1).
fn half_a_tank(thickness: f64, fine: f64) -> PolyMesh {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let h = |x: f64| x / fine;
    let t = 0.5 * thickness;
    let r = pieces(
        0.0,
        &[
            (SHAFT, n(5.0), h(2.0), h(0.8)),
            (INNER, n(9.0), h(0.8), h(1.0)),
            (DISK, n(10.0), h(1.0), h(1.0)),
            (TIP, n(10.0), h(1.0), h(0.6)),
            (BAFFLE, n(26.0), h(0.6), h(2.0)),
            (WALL, n(12.0), h(2.0), h(0.6)),
        ],
    );
    let z = pieces(
        0.0,
        &[
            (CLEARANCE - HALF, n(24.0), h(0.6), h(0.7)),
            (CLEARANCE - t, n(8.0), h(0.7), h(0.7)),
            (CLEARANCE + t, n(3.0), h(0.9), h(0.9)),
            (CLEARANCE + HALF, n(8.0), h(0.7), h(0.7)),
            (TANK, n(34.0), h(0.7), h(6.0)),
        ],
    );
    let around = Around::new(thickness, fine);
    let last = around.inside.len();
    let solid = |i: usize, j: usize, k: usize| {
        let (radius, height) = (0.5 * (r[i] + r[i + 1]), 0.5 * (z[k] + z[k + 1]) - CLEARANCE);
        let shaft = radius < SHAFT && height > -t;
        let disk = radius < DISK && height.abs() < t;
        let plate = match around.inside[j] {
            Some(true) => radius > INNER && radius < TIP && height.abs() < HALF,
            Some(false) => radius > BAFFLE,
            None => false,
        };
        shaft || disk || plate
    };
    let mut id = HashMap::new();
    let mut points: Vec<[f64; 3]> = vec![];
    let mut at = |i: usize, j: usize, k: usize| -> usize {
        // the points on the axis are one
        let j = if i == 0 { 0 } else { j };
        *id.entry((i, j, k)).or_insert_with(|| {
            let (sin, cos) = match j {
                0 => (0.0, 1.0),
                _ if j == last => (0.0, -1.0),
                _ => around.angle(j, r[i]).sin_cos(),
            };
            points.push([r[i] * cos * 1e-3, r[i] * sin * 1e-3, z[k] * 1e-3]);
            points.len() - 1
        })
    };
    let mut cells = vec![];
    for k in 0..z.len() - 1 {
        for j in 0..last {
            for i in (0..r.len() - 1).filter(|&i| !solid(i, j, k)) {
                let mut p = |a: usize, b: usize, c: usize| at(i + a, j + b, k + c);
                let p = [p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0), p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)];
                cells.push(match i {
                    // a wedge at the axis
                    0 => vec![vec![p[0], p[2], p[1]], vec![p[4], p[5], p[6]], vec![p[0], p[1], p[5], p[4]], vec![p[1], p[2], p[6], p[5]], vec![p[2], p[0], p[4], p[6]]],
                    _ => hex_faces(&p),
                });
            }
        }
    }
    let specs: Vec<PatchSpec> = PATCHES.iter().map(|(name, kind)| PatchSpec::new(*name, *kind)).collect();
    build(points, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> f64, x: f64| p.iter().all(|q| (f(q) - x * 1e-3).abs() < 1e-9);
        let radius = |q: &[f64; 3]| q[0].hypot(q[1]);
        let mean = |f: &dyn Fn(&[f64; 3]) -> f64| 1e3 * p.iter().map(f).sum::<f64>() / p.len() as f64;
        if all(&|q| q[1], 0.0) {
            if p.iter().all(|q| q[0] > -1e-12) {
                5
            } else {
                6
            }
        } else if all(&|q| q[2], TANK) {
            4
        } else if all(&|q| q[2], 0.0) || all(&radius, WALL) {
            2
        } else if mean(&radius) > BAFFLE - 1e-6 {
            3
        } else if mean(&|q| q[2]) < CLEARANCE + ZONE_HALF {
            0
        } else {
            1
        }
    })
    .expect("the tank's grid is a valid mesh")
}

struct Tank {
    /// The power number from the torque on the turbine, and from the torque on tank and baffles.
    power: f64,
    taken_up: f64,
    /// The highest speed over the blade tips'.
    fastest: f64,
}

/// Runs the tank until the power number has stood still within half a per cent for 200 iterations, `most` at the longest, with the
/// curvature correction on if `corrected`.
fn run(t_over_d: f64, fine: f64, most: usize, corrected: bool) -> Tank {
    let mesh = half_a_tank(t_over_d * D, fine);
    let cells = mesh.n_cells();
    assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
    let d = D * 1e-3;
    let rps = REYNOLDS * VISCOSITY / DENSITY / (d * d);
    let axis = [0.0, 0.0, 1.0];
    let wall = |name: &str, motion: Option<serde_json::Value>| {
        let mut b = json!({"name": name, "surfaces": [name], "type": "wall"});
        if let Some(m) = motion {
            b["motion"] = m;
        }
        b
    };
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": DENSITY, "viscosity": VISCOSITY}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Water"}, "time": "steady", "gravity": null, "turbulence": "k_omega_sst",
            "curvature_correction": corrected.then(|| json!({})),
            "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 20.0}}],
        "regions": [{"name": "Tank", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                wall("impeller", Some(json!({"type": "with_zone", "zone": "Turbine"}))),
                wall("shaft", Some(json!({"type": "rotating", "rpm": 60.0 * rps, "origin": [0.0, 0.0, 0.0], "axis": axis}))),
                wall("tank", None),
                wall("baffles", None),
                {"name": "surface", "surfaces": ["surface"], "type": "symmetry"}],
            "periodic": [{"name": "Half", "side_a": ["side_a"], "side_b": ["side_b"], "transform": {"type": "rotation", "axis": axis, "angle": 180.0}}],
            "zones": [{"name": "Turbine", "model": {"type": "rotating", "rpm": 60.0 * rps},
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, CLEARANCE * 1e-3], "axis": axis, "radius": ZONE * 1e-3, "length": 2e-3 * ZONE_HALF}}]}]
    }))
    .expect("the case");
    let mut solver = FvSolver::new(&setup, "Tank", mesh).unwrap_or_else(|e| panic!("{}", e.message));
    let reports = ["impeller", "shaft", "tank", "baffles"].map(|b| ReportSpec { id: b.into(), quantity: ReportQuantity::Moment { body: Some(b.into()), axis, origin: [0.0; 3] } });
    // 2π N T / (ρ N³ D⁵) with the torque of both halves
    let scale = 4.0 * PI / (DENSITY * rps * rps * d.powi(5));
    let every = 50;
    let mut means: Vec<[f64; 2]> = vec![];
    let mut sum = [0.0; 2];
    let mut done = 0;
    for it in 1..=most {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
        done = it;
        let v = solver.sample(&reports);
        sum[0] -= scale * (v[0].value + v[1].value) / every as f64;
        sum[1] += scale * (v[2].value + v[3].value) / every as f64;
        if it % every == 0 {
            means.push(sum);
            sum = [0.0; 2];
            let last = &means[means.len().saturating_sub(5)..];
            let (lo, hi) = last.iter().fold((f64::MAX, 0.0_f64), |(lo, hi), m| (lo.min(m[0]), hi.max(m[0])));
            if last.len() == 5 && hi - lo < 0.005 * hi {
                break;
            }
        }
    }
    // the last 200 iterations, or the second half of a shorter run
    let last = &means[means.len().saturating_sub(4).max(means.len() / 2)..];
    let [power, taken_up] = [0, 1].map(|i| last.iter().map(|m| m[i]).sum::<f64>() / last.len() as f64);
    let u = &solver.flow.u;
    let fastest = (0..cells).map(|c| u.iter().map(|v| v.cells[c].powi(2)).sum::<f64>()).fold(0.0, f64::max).sqrt() / (PI * rps * d);
    let want = measured(t_over_d);
    println!(
        "t/D {t_over_d:<7} {cells:7} cells {done:5} iterations: N_P {power:.3}, measured {want:.3}, {:+.1} %; tank and baffles take up {taken_up:.3}; fastest {fastest:.2} of the tip speed{}",
        100.0 * (power / want - 1.0),
        if corrected { " (with the curvature correction)" } else { "" }
    );
    Tank { power, taken_up, fastest }
}

#[test]
fn a_coarse_stirred_tank_takes_about_the_measured_power() {
    let t_over_d = 0.0337;
    let tank = run(t_over_d, 0.4, 200, false);
    let want = measured(t_over_d);
    assert!((tank.power / want - 1.0).abs() < 0.12, "the power number {:.2} is far from the measured {want:.2}", tank.power);
    assert!((tank.taken_up / tank.power - 1.0).abs() < 0.12, "tank and baffles take up {:.2} of a power number of {:.2}", tank.taken_up, tank.power);
    assert!(tank.fastest < 2.0, "{:.1} times the tip speed", tank.fastest);
}

#[test]
#[ignore = "half an hour: 92 000 cells, three thicknesses (standard tier)"]
fn a_stirred_tank_takes_the_measured_power() {
    for (t_over_d, limit) in [(0.0337, 0.2), (0.0204, 0.2), (0.0082, 0.2)] {
        let tank = run(t_over_d, 0.6, 1500, false);
        let want = measured(t_over_d);
        assert!((tank.power / want - 1.0).abs() < limit, "t/D {t_over_d}: the power number {:.2} is far from the measured {want:.2}", tank.power);
        assert!((tank.taken_up / tank.power - 1.0).abs() < 0.1, "tank and baffles take up {:.2} of a power number of {:.2}", tank.taken_up, tank.power);
    }
}

/// The curvature correction that the advisor suggests for all that turns: thin blades take 13 % less than measured (15 % without).
#[test]
#[ignore = "minutes: 92 000 cells, the curvature correction on (standard tier)"]
fn thin_blades_take_more_power_with_the_curvature_correction() {
    let t_over_d = 0.0082;
    let tank = run(t_over_d, 0.6, 1500, true);
    let want = measured(t_over_d);
    assert!((tank.power / want - 1.0).abs() < 0.16, "the power number {:.2} is far from the measured {want:.2}", tank.power);
    assert!((tank.taken_up / tank.power - 1.0).abs() < 0.1, "tank and baffles take up {:.2} of a power number of {:.2}", tank.taken_up, tank.power);
}

#[test]
#[ignore = "minutes: 92 000 cells, two thicknesses, the curvature correction on (full tier)"]
fn thicker_blades_with_the_curvature_correction() {
    for t_over_d in [0.0204, 0.0337] {
        let tank = run(t_over_d, 0.6, 1500, true);
        let want = measured(t_over_d);
        assert!((tank.power / want - 1.0).abs() < 0.1, "t/D {t_over_d}: the power number {:.2} is far from the measured {want:.2}", tank.power);
    }
}

/// The thinner the blades, the more power they take, at the same Reynolds number.
#[test]
#[ignore = "an hour: 390 000 cells, three thicknesses (full tier)"]
fn the_power_falls_with_the_blades_thickness() {
    let thickness = [0.0082, 0.0204, 0.0337];
    let power = thickness.map(|t_over_d| run(t_over_d, 1.0, 2000, false).power);
    for (t_over_d, p) in thickness.into_iter().zip(power) {
        let want = measured(t_over_d);
        assert!((p / want - 1.0).abs() < 0.2, "t/D {t_over_d}: the power number {p:.2} is far from the measured {want:.2}");
    }
    assert!(power[0] > power[1] && power[1] > power[2], "the power numbers of thin, middle and thick blades: {power:.2?}");
}
