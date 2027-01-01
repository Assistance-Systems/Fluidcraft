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
//! In two long tests the turbine really turns past the baffles (sliding mesh): the whole tank, in two parts that meet halfway between blades
//! and baffles. They also hold the stream that leaves the blades to laser measurements (see `STREAM`).
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test stirred_tank -- --ignored --nocapture`.

#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use fluidcraft_case::checkpoint::{Checkpointable, Reader, Writer};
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
    /// Whether the last line is the first one again, after a whole turn.
    closed: bool,
}

impl Around {
    /// The lines round `turn` degrees of the tank with these plates, each `thickness` thick.
    fn new(mut plates: Vec<Plate>, turn: f64, thickness: f64, fine: f64) -> Around {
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
        // the part ends halfway between two plates on both sides
        let before = turned(last, -turn);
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
            let next = plates.get(k + 1).copied().unwrap_or(turned(first, turn));
            let shares = gap(p, next);
            let end = if k + 1 < plates.len() { shares.len() - 1 } else { shares.len() / 2 };
            for &x in &shares[..end] {
                lines.push(([(p, 1.0), (next, -1.0)], x));
                inside.push(None);
            }
        }
        lines.push(([(last, 1.0), (turned(first, turn), -1.0)], 0.5));
        Around { lines, inside, half: 0.5 * thickness, closed: turn == 360.0 }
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
    let plates = plates(&[30.0, 90.0, 150.0], true).chain(plates(&[30.0 + APART, 120.0 + APART], false));
    let (mut points, mut cells) = (vec![], vec![]);
    fill(&r, &Around::new(plates.collect(), 180.0, thickness, fine), &heights(thickness, fine), thickness, &mut points, &mut cells);
    finish(points, &cells, usize::MAX)
}

/// The whole tank in two parts that do not share their points: within the radius `ZONE` with the turbine (its side of the seam between them is
/// `side_a`), and outside it with the baffles (`side_b`).
fn a_tank_in_two_parts(thickness: f64, fine: f64) -> PolyMesh {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let h = |x: f64| x / fine;
    let inner = pieces(
        0.0,
        &[(SHAFT, n(5.0), h(2.0), h(0.8)), (INNER, n(9.0), h(0.8), h(1.0)), (DISK, n(10.0), h(1.0), h(1.0)), (TIP, n(10.0), h(1.0), h(0.6)), (ZONE, n(14.0), h(0.6), h(2.8))],
    );
    let outer = pieces(ZONE, &[(BAFFLE, n(12.0), h(2.8), h(2.0)), (WALL, n(12.0), h(2.0), h(0.6))]);
    let blades = plates(&[30.0, 90.0, 150.0, 210.0, 270.0, 330.0], true).collect();
    let baffles = plates(&[45.0, 135.0, 225.0, 315.0], false).collect();
    let z = heights(thickness, fine);
    let (mut points, mut cells) = (vec![], vec![]);
    fill(&inner, &Around::new(blades, 360.0, thickness, fine), &z, thickness, &mut points, &mut cells);
    let first_outside = points.len();
    fill(&outer, &Around::new(baffles, 360.0, thickness, fine), &z, thickness, &mut points, &mut cells);
    finish(points, &cells, first_outside)
}

fn plates(at: &[f64], blade: bool) -> impl Iterator<Item = Plate> + '_ {
    at.iter().map(move |&at| Plate { at, blade })
}

/// The grid's heights over the floor, with the disk and the blades' edges on them.
fn heights(thickness: f64, fine: f64) -> Vec<f64> {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let h = |x: f64| x / fine;
    let t = 0.5 * thickness;
    pieces(
        0.0,
        &[
            (CLEARANCE - HALF, n(24.0), h(0.6), h(0.7)),
            (CLEARANCE - t, n(8.0), h(0.7), h(0.7)),
            (CLEARANCE + t, n(3.0), h(0.9), h(0.9)),
            (CLEARANCE + HALF, n(8.0), h(0.7), h(0.7)),
            (TANK, n(34.0), h(0.7), h(6.0)),
        ],
    )
}

/// Adds the cells between the radii `r`, the lines round the axis and the heights `z`, but for those that turbine, shaft and baffles fill.
fn fill(r: &[f64], around: &Around, z: &[f64], thickness: f64, points: &mut Vec<[f64; 3]>, cells: &mut Vec<Vec<Vec<usize>>>) {
    let t = 0.5 * thickness;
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
    let mut at = |i: usize, j: usize, k: usize| -> usize {
        // the points on the axis are one, and a whole turn ends where it began
        let j = if r[i] == 0.0 || (around.closed && j == last) { 0 } else { j };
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
    for k in 0..z.len() - 1 {
        for j in 0..last {
            for i in (0..r.len() - 1).filter(|&i| !solid(i, j, k)) {
                let mut p = |a: usize, b: usize, c: usize| at(i + a, j + b, k + c);
                let p = [p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0), p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)];
                cells.push(match r[i] {
                    // a wedge at the axis
                    0.0 => vec![vec![p[0], p[2], p[1]], vec![p[4], p[5], p[6]], vec![p[0], p[1], p[5], p[4]], vec![p[1], p[2], p[6], p[5]], vec![p[2], p[0], p[4], p[6]]],
                    _ => hex_faces(&p),
                });
            }
        }
    }
}

/// The mesh of the points and cells, its boundary sorted into `PATCHES`. Points from `first_outside` on belong to the part outside the seam.
fn finish(points: Vec<[f64; 3]>, cells: &[Vec<Vec<usize>>], first_outside: usize) -> PolyMesh {
    let specs: Vec<PatchSpec> = PATCHES.iter().map(|(name, kind)| PatchSpec::new(*name, *kind)).collect();
    build(points, cells, &specs, |face, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> f64, x: f64| p.iter().all(|q| (f(q) - x * 1e-3).abs() < 1e-9);
        let radius = |q: &[f64; 3]| q[0].hypot(q[1]);
        let mean = |f: &dyn Fn(&[f64; 3]) -> f64| 1e3 * p.iter().map(f).sum::<f64>() / p.len() as f64;
        if first_outside == usize::MAX && all(&|q| q[1], 0.0) {
            if p.iter().all(|q| q[0] > -1e-12) {
                5
            } else {
                6
            }
        } else if all(&|q| q[2], TANK) {
            4
        } else if all(&|q| q[2], 0.0) || all(&radius, WALL) {
            2
        } else if all(&radius, ZONE) {
            if face[0] < first_outside {
                5
            } else {
                6
            }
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

/// How the turbine turns, and in how much of the tank.
#[derive(Clone, Copy, PartialEq)]
enum Rotor {
    /// Frozen beside the baffles, a steady run of half the tank between periodic sides.
    Half,
    /// Frozen, a steady run of the whole tank with the turbine's part joined to the rest at a seam.
    Frozen,
    /// Frozen in the whole tank, but stepped in time.
    Stepped,
    /// Turning past the baffles, step by step (sliding mesh).
    Sliding,
}

/// A tank with its turbine in a rotating zone.
struct Tank {
    solver: FvSolver,
    /// How many times the mesh goes into the tank.
    parts: f64,
    /// Turns per second.
    rps: f64,
}

impl Tank {
    fn new(mesh: PolyMesh, rotor: Rotor, corrected: bool) -> Tank {
        assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
        let rps = REYNOLDS * VISCOSITY / DENSITY / (D * 1e-3).powi(2);
        let axis = [0.0, 0.0, 1.0];
        let wall = |name: &str, motion: Option<serde_json::Value>| {
            let mut b = json!({"name": name, "surfaces": [name], "type": "wall"});
            if let Some(m) = motion {
                b["motion"] = m;
            }
            b
        };
        let with_zone = json!({"type": "with_zone", "zone": "Turbine"});
        // half the tank has the zone round the blades only, and the shaft turns on its own above it
        let (shaft, middle, length) = match rotor {
            Rotor::Half => (json!({"type": "rotating", "rpm": 60.0 * rps, "origin": [0.0, 0.0, 0.0], "axis": axis}), CLEARANCE, 2.0 * ZONE_HALF),
            _ => (with_zone.clone(), 0.5 * TANK, 2.0 * TANK),
        };
        let mode = if rotor == Rotor::Sliding { "sliding_mesh" } else { "frozen_rotor" };
        let time = if matches!(rotor, Rotor::Stepped | Rotor::Sliding) { "transient" } else { "steady" };
        let mut region = json!({"name": "Tank", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                wall("impeller", Some(with_zone)),
                wall("shaft", Some(shaft)),
                wall("tank", None),
                wall("baffles", None),
                {"name": "surface", "surfaces": ["surface"], "type": "symmetry"}],
            "zones": [{"name": "Turbine", "model": {"type": "rotating", "rpm": 60.0 * rps, "mode": mode},
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, middle * 1e-3], "axis": axis, "radius": ZONE * 1e-3, "length": length * 1e-3}}]});
        let sides = |name: &str| json!({"name": name, "side_a": ["side_a"], "side_b": ["side_b"]});
        if rotor == Rotor::Half {
            region["periodic"] = json!([sides("Half")]);
            region["periodic"][0]["transform"] = json!({"type": "rotation", "axis": axis, "angle": 180.0});
        } else {
            region["interfaces"] = json!([sides("Seam")]);
        }
        let setup: Setup = serde_json::from_value(json!({
            "materials": [{"name": "Water", "density": DENSITY, "viscosity": VISCOSITY}],
            "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Water"}, "time": time,
                "gravity": null, "turbulence": "k_omega_sst", "curvature_correction": corrected.then(|| json!({})),
                "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 20.0}}],
            "regions": [region]
        }))
        .expect("the case");
        let solver = FvSolver::new(&setup, "Tank", mesh).unwrap_or_else(|e| panic!("{}", e.message));
        Tank { solver, parts: if rotor == Rotor::Half { 2.0 } else { 1.0 }, rps }
    }

    /// The power number `2π N T / (ρ N³ D⁵)` now, from the torque on the turbine and from the torque on tank and baffles.
    fn power(&self) -> [f64; 2] {
        let reports = ["impeller", "shaft", "tank", "baffles"]
            .map(|b| ReportSpec { id: b.into(), quantity: ReportQuantity::Moment { body: Some(b.into()), axis: [0.0, 0.0, 1.0], origin: [0.0; 3] } });
        let v = self.solver.sample(&reports);
        let scale = self.parts * 2.0 * PI / (DENSITY * self.rps.powi(2) * (D * 1e-3).powi(5));
        [-scale * (v[0].value + v[1].value), scale * (v[2].value + v[3].value)]
    }

    /// The highest speed over the blade tips'.
    fn fastest(&self) -> f64 {
        let u = &self.solver.flow.u;
        (0..self.solver.flow.m.n_cells()).map(|c| u.iter().map(|v| v.cells[c].powi(2)).sum::<f64>()).fold(0.0, f64::max).sqrt() / (PI * self.rps * D * 1e-3)
    }
}

/// What a steady run of half the tank gave.
struct Frozen {
    /// The power number from the torque on the turbine, and from the torque on tank and baffles.
    power: f64,
    taken_up: f64,
    /// The highest speed over the blade tips'.
    fastest: f64,
}

/// Runs half the tank until the power number has stood still within half a per cent for 200 iterations, `most` at the longest, with the
/// curvature correction on if `corrected`.
fn run(t_over_d: f64, fine: f64, most: usize, corrected: bool) -> Frozen {
    let mut tank = Tank::new(half_a_tank(t_over_d * D, fine), Rotor::Half, corrected);
    let every = 50;
    let mut means: Vec<[f64; 2]> = vec![];
    let mut sum = [0.0; 2];
    let mut done = 0;
    for it in 1..=most {
        step_coupled(&mut tank.solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
        done = it;
        let v = tank.power();
        (0..2).for_each(|i| sum[i] += v[i] / every as f64);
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
    let (cells, fastest, want) = (tank.solver.flow.m.n_cells(), tank.fastest(), measured(t_over_d));
    println!(
        "t/D {t_over_d:<7} {cells:7} cells {done:5} iterations: N_P {power:.3}, measured {want:.3}, {:+.1} %; tank and baffles take up {taken_up:.3}; fastest {fastest:.2} of the tip speed{}",
        100.0 * (power / want - 1.0),
        if corrected { " (with the curvature correction)" } else { "" }
    );
    Frozen { power, taken_up, fastest }
}

/// What was measured in the stream that leaves the blades: at the radius over the blade tips', the largest mean radial speed over the tips' speed, and how
/// far over the disk's middle it lies, in half blade heights. (Laser Doppler, water at Re = 58 000 in a tank of 300 mm with the turbine a quarter of
/// that over the floor: B. Kysela, J. Konfršt, I. Fořt, M. Kotek and Z. Chára (2014), Chem. Process Eng. 35, 137-147, table 1.)
const STREAM: [[f64; 3]; 6] = [[1.1, 0.914, 0.243], [1.2, 0.895, 0.366], [1.4, 0.737, 0.441], [1.8, 0.556, 0.616], [2.0, 0.504, 0.681], [2.2, 0.449, 0.701]];

/// The stream that leaves the blades: the mean radial speed round the axis at some radii, layer of cells by layer.
struct Stream {
    /// By radius (over the tips') the cells of every layer that the cylinder of that radius runs through.
    rings: Vec<(f64, Vec<Vec<usize>>)>,
    /// The heights between the layers (mm).
    z: Vec<f64>,
    /// By radius and layer: the sum of the mean radial speeds over the tips'.
    sum: Vec<Vec<f64>>,
    samples: f64,
}

impl Stream {
    /// At the radii of `STREAM`, and first just outside the tips.
    fn new(m: &PolyMesh, z: Vec<f64>) -> Stream {
        let radius = |p: usize| 1e3 * m.points()[p][0].hypot(m.points()[p][1]);
        let reach: Vec<(f64, f64)> =
            (0..m.n_cells()).map(|c| m.cell_faces(c).iter().flat_map(|&f| m.face(f)).map(|&p| radius(p)).fold((f64::MAX, 0.0_f64), |(lo, hi), r| (lo.min(r), hi.max(r)))).collect();
        let ring = |r: f64| {
            let mut layers = vec![vec![]; z.len() - 1];
            for c in (0..m.n_cells()).filter(|&c| reach[c].0 <= r * TIP && r * TIP < reach[c].1) {
                layers[z.partition_point(|z| *z <= 1e3 * m.cell_centres()[c][2]) - 1].push(c);
            }
            (r, layers)
        };
        let rings: Vec<_> = [1.001].into_iter().chain(STREAM.map(|s| s[0])).map(ring).collect();
        let sum = vec![vec![0.0; z.len() - 1]; rings.len()];
        Stream { rings, z, sum, samples: 0.0 }
    }

    /// Takes in the flow as it is now.
    fn add(&mut self, tank: &Tank) {
        let (m, u) = (&tank.solver.flow.m.mesh, &tank.solver.flow.u);
        let tip = PI * tank.rps * D * 1e-3;
        let radial = |c: usize| {
            let x = m.cell_centres()[c];
            (x[0] * u[0].cells[c] + x[1] * u[1].cells[c]) / x[0].hypot(x[1])
        };
        for ((_, layers), sum) in self.rings.iter().zip(&mut self.sum) {
            for (cells, sum) in layers.iter().zip(sum) {
                let volume = |c: &usize| m.cell_volumes()[*c];
                *sum += cells.iter().map(|c| volume(c) * radial(*c)).sum::<f64>() / cells.iter().map(volume).sum::<f64>() / tip;
            }
        }
        self.samples += 1.0;
    }

    /// The largest mean radial speed at every radius of `STREAM`, over the tips', and its height.
    fn largest(&self) -> Vec<[f64; 2]> {
        let height = |k: usize| (0.5 * (self.z[k] + self.z[k + 1]) - CLEARANCE) / HALF;
        // the stream along the floor turns back towards the axis, and what rises at the wall is not the turbine's: only near the blades' height
        let near = |s: &Vec<f64>| (0..s.len()).filter(|&k| height(k).abs() < 3.0).map(|k| [s[k] / self.samples, height(k)]).fold([0.0; 2], |a, b| if b[0] > a[0] { b } else { a });
        self.sum[1..].iter().map(near).collect()
    }

    /// What the turbine pumps: the flow out between the blades' heights just outside the tips, over `N D³`.
    fn pumped(&self) -> f64 {
        let part = |k: usize| (self.z[k + 1].min(CLEARANCE + HALF) - self.z[k].max(CLEARANCE - HALF)).max(0.0) / D;
        PI * PI * (0..self.sum[0].len()).map(|k| part(k) * self.sum[0][k] / self.samples).sum::<f64>()
    }

    fn print(&self) {
        println!("   the turbine pumps {:.3} N D³ between the blades' heights", self.pumped());
        for ([r, speed, height], [u, z]) in STREAM.into_iter().zip(self.largest()) {
            println!(
                "   at {r:.1} R the largest mean radial speed is {u:.3} of the tips' at {z:+.2} half blade heights; measured {speed:.3} at {height:+.2}, {:+.0} %",
                100.0 * (u / speed - 1.0)
            );
        }
    }
}

/// What the whole tank gave with the turbine turning past the baffles.
struct Sliding {
    /// The power number with the rotor frozen on the same mesh, from a steady run and stepped in time.
    frozen: f64,
    stepped: f64,
    /// Of every turn, the mean power number from the torque on the turbine, and from the torque on tank and baffles.
    turns: Vec<[f64; 2]>,
    /// The stream in the last turn.
    stream: Stream,
}

/// Runs the whole tank with a frozen rotor: `frozen` iterations of a steady run, then a quarter of a turn's steps in time. (A steady run smooths the
/// pressure more, which a coarse grid shows, so only the second is to be compared with what follows.) From there the turbine turns (sliding mesh).
/// The steps are the solver's own, 1° each, of `inner` iterations.
fn slide(t_over_d: f64, fine: f64, frozen: usize, turns: usize, inner: usize) -> Sliding {
    let want = measured(t_over_d);
    let z = heights(t_over_d * D, fine);
    let start = |rotor: Rotor, from: Option<Tank>| {
        let mut tank = Tank::new(a_tank_in_two_parts(t_over_d * D, fine), rotor, false);
        if let Some(from) = from {
            let mut state = Writer::new();
            from.solver.save(&mut state);
            tank.solver.load(&mut Reader::new(state.finish()).expect("the state of the run before")).expect("a start from the run before");
        }
        tank
    };
    // makes a number of steps, and gives the means and the stream of the last ones
    let make = |tank: &mut Tank, what: &str, dt: f64, steps: usize, inner: usize, last: usize| {
        let (mut mean, mut stream) = ([0.0; 2], Stream::new(&tank.solver.flow.m.mesh, z.clone()));
        for step in 1..=steps {
            step_coupled(&mut tank.solver, &mut [], dt, inner, 0.0).unwrap_or_else(|e| panic!("{what}, step {step}: {}", e.message));
            if step + last > steps {
                let v = tank.power();
                (0..2).for_each(|i| mean[i] += v[i] / last as f64);
                stream.add(tank);
            }
        }
        println!(
            "{what}, {steps} steps of {inner} iterations: N_P {:.3}, measured {want:.3}, {:+.1} %; tank and baffles take up {:.3}; fastest {:.2} of the tip speed",
            mean[0],
            100.0 * (mean[0] / want - 1.0),
            mean[1],
            tank.fastest()
        );
        stream.print();
        (mean, stream)
    };
    let mut tank = start(Rotor::Frozen, None);
    println!("t/D {t_over_d}, the whole tank, {} cells", tank.solver.flow.m.n_cells());
    let (steady, _) = make(&mut tank, "frozen rotor, a steady run", 1.0, frozen, 1, 200);
    // the time of 1°, as the sliding mesh takes it
    let dt = 1.0 / (360.0 * tank.rps);
    let mut tank = start(Rotor::Stepped, Some(tank));
    let (stepped, _) = make(&mut tank, "frozen rotor, in time", dt, 90, inner, 30);
    let mut tank = start(Rotor::Sliding, Some(tank));
    let own = tank.solver.max_dt().expect("the solver's own time step");
    assert!((own / dt - 1.0).abs() < 1e-9, "the solver's own step is {own} s, 1° takes {dt} s");
    let (means, mut streams): (Vec<_>, Vec<_>) = (1..=turns).map(|turn| make(&mut tank, &format!("turn {turn}"), dt, 360, inner, 360)).unzip();
    Sliding { frozen: steady[0], stepped: stepped[0], turns: means, stream: streams.pop().expect("a turn") }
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

/// The turbine really turns past the baffles (sliding mesh), started from a frozen rotor.
#[test]
#[ignore = "an hour: the whole tank on 55 000 cells, five turns (full tier)"]
fn a_turbine_that_slides_past_the_baffles_takes_the_measured_power() {
    slides(0.0204, 0.4, 700, 5);
}

#[test]
#[ignore = "hours: the whole tank on 150 000 cells, five turns (full tier)"]
fn a_finer_tank_with_the_turbine_sliding_past_the_baffles() {
    slides(0.0204, 0.6, 1000, 5);
}

fn slides(t_over_d: f64, fine: f64, frozen: usize, turns: usize) {
    let tank = slide(t_over_d, fine, frozen, turns, 5);
    let want = measured(t_over_d);
    let [power, taken_up] = tank.turns[turns - 1];
    assert!((tank.frozen / want - 1.0).abs() < 0.2, "a frozen rotor's power number {:.2} is far from the measured {want:.2}", tank.frozen);
    assert!((power / want - 1.0).abs() < 0.2, "the power number {power:.2} is far from the measured {want:.2}");
    assert!((power / tank.stepped - 1.0).abs() < 0.05, "the power number is {power:.2} with the turbine turning and {:.2} with it frozen", tank.stepped);
    assert!((taken_up / power - 1.0).abs() < 0.1, "tank and baffles take up {taken_up:.2} of a power number of {power:.2}");
    let before = tank.turns[turns - 2][0];
    assert!((power / before - 1.0).abs() < 0.02, "the power number still moves from turn to turn, {before:.3} and {power:.3}");
    for ([r, speed, _], [u, _]) in STREAM.into_iter().zip(tank.stream.largest()) {
        assert!((u / speed - 1.0).abs() < 0.3, "at {r} R the stream runs at {u:.2} of the tips' speed, measured {speed:.2}");
    }
}
