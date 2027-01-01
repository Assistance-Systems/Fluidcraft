// SPDX-License-Identifier: AGPL-3.0-or-later
//! A turbine's guide vanes, rotor and second vanes, one passage each, joined by two mixing planes, against the pressures that the
//! United Technologies Research Center measured on the airfoils and the flow it measured between them (NASA CR-179469).
//!
//! The rig is five times the size of an engine's turbine: 22 vanes, 28 blades and 28 vanes between a hub of 1.22 m and a casing of
//! 1.52 m, with the airfoils' shapes and pressures in tables. Every row is meshed apart ([`passage`]), its two sides closed by a
//! rotational periodic pair. The rotor turns in a frozen-rotor zone between the two planes, under a casing at rest and with the rig's gap
//! of 2.3 mm over its tips. The rows' blades are twisted, so the sides between their passages lean from the hub to the casing.

use fluidcraft_case::params::Values;
use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::PolyMesh;
use serde_json::json;
use std::f64::consts::{PI, TAU};

#[path = "common/blade.rs"]
#[allow(dead_code)]
mod blade;
#[path = "common/closure.rs"]
mod closure;
#[path = "common/passage.rs"]
mod passage;
#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;
use blade::numbers;
use closure::Closure;
use passage::{passages, Fineness, Layout, Row, Section};
use turned::stretch;

const INCH: f64 = 0.0254;
/// Hub, midspan and casing (m).
const RADII: [f64; 3] = [24.0 * INCH, 27.0 * INCH, 30.0 * INCH];
/// The gap between the rotor's tips and the casing (m; NASA CR-4079, page 29).
const GAP: f64 = 0.090 * INCH;

const NAMES: [&str; 3] = ["S1", "R1", "S2"];
const COUNTS: [usize; 3] = [22, 28, 28];
/// The rows' length along the axis (m).
const LENGTHS: [f64; 3] = [5.932 * INCH, 6.341 * INCH, 6.452 * INCH];
/// Radius (inches), angle and wedge (degrees) of the edges' circles at the hub, midspan and the tip: the headings of tables 1a to 3c.
const NOSES: [[[f64; 3]; 3]; 3] = [
    [[0.44485, 90.00395, 31.79], [0.44484, 90.0, 31.80], [0.44487, 90.00401, 31.79]],
    [[0.34867, 39.56323, 31.19], [0.34872, 42.18646, 31.24], [0.34881, 46.66805, 31.26]],
    [[0.34999, 41.01068, 29.91], [0.34999, 45.668, 27.5], [0.35006, 50.49115, 25.12]],
];
const TAILS: [[[f64; 3]; 3]; 3] = [
    [[0.10988, 22.44246, 6.85], [0.10987, 21.42, 6.84], [0.10986, 20.25751, 6.79]],
    [[0.19, 25.97078, 5.31], [0.19, 25.97093, 5.31], [0.19, 25.96767, 5.31]],
    [[0.19, 24.98619, 8.91], [0.19, 25.0, 6.5], [0.19, 24.98778, 4.09]],
];
const LAYOUTS: [Layout; 3] = [
    Layout { nose: 10, tail: 9, upper: 0.586, ahead: 14, behind: 15, bend: [0.241, 0.447], ends: [1.564, 2.128], shift: 14, skin: 0.003 },
    Layout { nose: 10, tail: 12, upper: 0.629, ahead: 12, behind: 11, bend: [-0.37, -0.03], ends: [1.37, 1.57], shift: 9, skin: 0.004 },
    Layout { nose: 10, tail: 9, upper: 0.646, ahead: 7, behind: 8, bend: [-0.612, 0.504], ends: [0.954, 2.222], shift: 9, skin: 0.003 },
];

/// The mean speed along the axis (m/s), and the air's viscosity over its density.
const STREAM: f64 = 22.9;
const VISCOSITY: f64 = 1.5e-5;
/// How thick the boundary layers on the hub and the casing are ahead of the vanes (m): the stream is even over the middle 80 % of the
/// span (NASA CR-4079, page 20).
const LAYER: f64 = 0.1 * (RADII[2] - RADII[0]);

/// Where the rows' leading edges lie (m), and the two mixing planes, midway between the rows.
fn along_the_axis() -> ([f64; 3], [f64; 2]) {
    // the gaps are half and 63 % of the mean of the two rows' lengths
    let gaps = [0, 1].map(|i| [0.5, 0.63][i] * 0.5 * (LENGTHS[i] + LENGTHS[i + 1]));
    let second = LENGTHS[0] + gaps[0];
    let third = second + LENGTHS[1] + gaps[1];
    ([0.0, second, third], [LENGTHS[0] + 0.5 * gaps[0], second + LENGTHS[1] + 0.5 * gaps[1]])
}

fn rows() -> Vec<Row> {
    let table = numbers::<5>(include_str!("../../validation/fv-utrc-turbine-stage/airfoils.csv"));
    let (z, planes) = along_the_axis();
    let half = 0.5 * LENGTHS[0];
    let ends = [[z[0] - 0.5 * half, planes[0]], [planes[0], planes[1]], [planes[1], z[2] + LENGTHS[2] + half]];
    let section = |k: usize, s: usize| Section {
        r: RADII[s],
        length: LENGTHS[k],
        table: table.iter().filter(|t| t[0] == (k + 1) as f64 && (t[1] * INCH - RADII[s]).abs() < 1e-9).map(|t| [t[2], t[3] * INCH, t[4] * INCH]).collect(),
        nose: [NOSES[k][s][0] * INCH, NOSES[k][s][1], NOSES[k][s][2]],
        tail: [TAILS[k][s][0] * INCH, TAILS[k][s][1], TAILS[k][s][2]],
    };
    (0..3)
        .map(|k| Row {
            name: NAMES[k],
            count: COUNTS[k],
            sections: (0..3).map(|s| section(k, s)).collect(),
            // the vanes turn the stream towards the rotor's motion, which is right-handed about +z
            mirrored: k != 1,
            layout: LAYOUTS[k],
            z: z[k],
            from: ends[k][0],
            to: ends[k][1],
            tip: (k == 1).then_some(RADII[2] - GAP),
            ahead: if k == 0 { stretch(ends[0][0], z[0] - LENGTHS[0], 6, 0.012, 0.03)[1..].to_vec() } else { vec![] },
            behind: if k == 2 { stretch(ends[2][1], ends[2][1] + LENGTHS[2], 8, 0.012, 0.03)[1..].to_vec() } else { vec![] },
        })
        .collect()
}

/// How fine a run is: cells round an airfoil and from it to the passage's sides, the first of them (m), and cells from the hub to the
/// rotor's tips and from there to the casing.
#[derive(Clone, Copy)]
struct Grid {
    around: usize,
    out: usize,
    first: f64,
    span: usize,
    gap: usize,
}

const COARSE: Grid = Grid { around: 80, out: 12, first: 1e-4, span: 9, gap: 2 };
const MIDDLE: Grid = Grid { around: 100, out: 24, first: 5e-5, span: 25, gap: 6 };
const FINE: Grid = Grid { around: 140, out: 34, first: 2.5e-5, span: 41, gap: 8 };

impl Grid {
    fn mesh(&self) -> PolyMesh {
        let tip = RADII[2] - GAP;
        let mut radii = stretch(RADII[0], tip, self.span, self.first, 2.0 * self.first);
        radii.extend(&stretch(tip, RADII[2], self.gap, 2.0 * self.first, self.first)[1..]);
        passages(&rows(), &Fineness { around: self.around, out: self.out, first: self.first, radii })
    }
}

/// What a run gives. Pressures are (P_T0 - P) / (rho Um^2 / 2), with the total pressure ahead of the vanes and the rotor's speed Um at
/// midspan.
struct Run {
    closure: Closure,
    cells: usize,
    iterations: usize,
    read: Reading,
    /// The flow out of each row over that into the first.
    flow: [f64; 3],
}

/// What is read off a run: means over its last hundred iterations.
struct Reading {
    /// Round each airfoil at midspan: the distance along the outline (from the trailing edge forward along the suction side and back
    /// along the pressure side), the place along the axis over the airfoil's length, and the pressure.
    airfoils: [Vec<[f64; 3]>; 3],
    /// Behind each row at midspan, where the probe was: total and static pressure, speed along the axis over Um, and angle from the axis
    /// (degrees); behind the rotor relative to it.
    between: [[f64; 4]; 3],
}

impl Reading {
    /// Runs `iterations` more and takes the mean over them, read every tenth. The trailing edges shed a little, so one iteration alone is up
    /// to half a per cent beside the mean.
    fn over(iterations: usize, solver: &mut FvSolver, um: f64) -> Reading {
        let mut sum: Option<Reading> = None;
        for _ in 0..iterations / 10 {
            for _ in 0..10 {
                step_coupled(solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("{}", e.message));
            }
            let (airfoils, between) = (airfoils(solver, um), between(solver, um));
            let sum = sum.get_or_insert_with(|| Reading { airfoils: airfoils.each_ref().map(|v| v.iter().map(|a| [a[0], a[1], 0.0]).collect()), between: [[0.0; 4]; 3] });
            for k in 0..3 {
                sum.airfoils[k].iter_mut().zip(&airfoils[k]).for_each(|(s, a)| s[2] += a[2] * 10.0 / iterations as f64);
                sum.between[k].iter_mut().zip(between[k]).for_each(|(s, b)| *s += b * 10.0 / iterations as f64);
            }
        }
        sum.expect("ten iterations or more")
    }

    /// The mean pressure round each airfoil at midspan, and the pressures' force on it round the axis at one of the [`FLOWS`].
    fn loads(&self, which: usize) -> [[f64; 3]; 2] {
        let round = |v: &Vec<[f64; 3]>, i: usize| -> f64 {
            let n = v.len();
            (0..n).map(|a| (v[(a + 1) % n][i] - v[a][i]) * 0.5 * (v[a][2] + v[(a + 1) % n][2])).sum()
        };
        let along = |v: &Vec<[f64; 3]>| v.windows(2).map(|w| (w[1][0] - w[0][0]) * 0.5 * (w[0][2] + w[1][2])).sum::<f64>() / (v[v.len() - 1][0] - v[0][0]);
        [self.airfoils.each_ref().map(along), [0, 1, 2].map(|k| turning(which, k, round(&self.airfoils[k], 1).abs()))]
    }
}

/// The tables' taps: row, side (1 suction, -1 pressure, 0 the trailing edge), distance along the axis over the airfoil's length, and the
/// pressures at the three flows.
fn taps() -> Vec<[f64; 6]> {
    numbers::<6>(include_str!("../../validation/fv-utrc-turbine-stage/pressures.csv"))
}

/// What the probe gave behind the rows: row, flow, distance behind the trailing edge over the airfoil's length, and the four of
/// [`Reading::between`].
fn probe() -> Vec<[f64; 7]> {
    numbers::<7>(include_str!("../../validation/fv-utrc-turbine-stage/between-the-rows.csv"))
}

/// The speed along the axis over the rotor's at midspan, Cx/Um, in the tables, and the pressure behind the last row on the hub and on
/// the casing (table 6).
const FLOWS: [f64; 3] = [0.68, 0.78, 0.96];
const BEHIND: [[f64; 2]; 3] = [[7.606, 6.582], [9.690, 8.377], [14.157, 12.074]];

/// Runs one of the [`FLOWS`] until the airfoils' mean pressures and forces move by less than 0.2 % from one hundred iterations to the next,
/// `most` iterations at the longest.
fn run(which: usize, grid: Grid, most: usize, closure: Closure) -> Run {
    let mesh = grid.mesh();
    let cells = mesh.n_cells();
    assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
    let um = STREAM / FLOWS[which];
    let q = 0.5 * um * um;
    let (z, planes) = along_the_axis();
    let axis = [0.0, 0.0, 1.0];
    let mut turbulence = InletTurbulence::auto(STREAM, VISCOSITY);
    (turbulence.intensity.value, turbulence.intensity.locked) = (0.005, true);
    turbulence.refresh(STREAM, VISCOSITY);
    // the speed ahead of the vanes, with its boundary layers and the right mean
    let mean = 1.0 - 0.25 * LAYER / (RADII[2] - RADII[0]);
    let speed = format!("value / {mean} * min(edge / {LAYER} m, 1)^(1 / 7)");
    // behind the last row the pressure rises outwards as behind a free vortex
    let rise = (BEHIND[which][0] - BEHIND[which][1]) * q / (RADII[1] * RADII[1] * (RADII[0].powi(-2) - RADII[2].powi(-2)));
    let pressure = format!("value - {rise} Pa * (({} m)^2 / (x^2 + y^2) - 1)", RADII[1]);
    let mut boundaries = vec![
        json!({"name": "inlet", "surfaces": ["S1 in"], "type": "inlet", "speed": STREAM, "direction": axis, "turbulence": turbulence, "functions": [{"field": "speed", "expression": speed}]}),
        json!({"name": "outlet", "surfaces": ["S2 out"], "type": "outlet", "pressure": 0.0, "functions": [{"field": "pressure", "expression": pressure}]}),
    ];
    for (row, part) in NAMES.iter().flat_map(|row| ["blade", "hub", "casing"].map(|part| (row, part))) {
        let name = format!("{row} {part}");
        let mut wall = json!({"name": name, "surfaces": [name], "type": "wall"});
        if *row == "R1" && part != "casing" {
            wall["motion"] = json!({"type": "with_zone", "zone": "Rotor"});
        }
        boundaries.push(wall);
    }
    let pitch = |k: usize| {
        let [name, a, b] = ["pitch", "low", "high"].map(|side| format!("{} {side}", NAMES[k]));
        json!({"name": name, "side_a": [a], "side_b": [b], "transform": {"type": "rotation", "axis": axis, "angle": 360.0 / COUNTS[k] as f64}})
    };
    let plane = |name: &str, a: &str, b: &str| json!({"name": name, "side_a": [a], "side_b": [b], "kind": {"type": "mixing_plane"}});
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.0, "viscosity": VISCOSITY}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": "steady", "gravity": null, "turbulence": closure.model(),
            "curvature_correction": closure.correction(),
            "initial": {"type": "uniform", "velocity": [0.0, 0.0, STREAM]}}],
        "regions": [{"name": "Turbine", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": boundaries,
            "periodic": [pitch(0), pitch(1), pitch(2)],
            "interfaces": [plane("Behind the vanes", "S1 out", "R1 in"), plane("Behind the rotor", "R1 out", "S2 in")],
            "zones": [{"name": "Rotor", "model": {"type": "rotating", "rpm": um / RADII[1] * 30.0 / PI, "mode": "frozen_rotor"},
                "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.5 * (planes[0] + planes[1])], "axis": axis, "radius": 2.0 * RADII[2], "length": planes[1] - planes[0]}}]}]
    }))
    .expect("the case");
    for b in setup.regions.0[0].boundaries.0.iter_mut() {
        b.read_functions(&Values::of(&[])).unwrap_or_else(|e| panic!("{e}"));
    }
    let mut solver = FvSolver::new(&setup, "Turbine", mesh).unwrap_or_else(|e| panic!("{}: {:?}", e.message, e.hint));
    // the stream starts with the swirl that the rows' angles at midspan give it, eased in through each row
    let turned = |k: usize| STREAM / TAILS[k][1][1].to_radians().tan();
    let swirl = [0.0, turned(0), um - turned(1), turned(2)];
    solver.flow.set_velocity(|x| {
        let t = (0..3).fold(swirl[0], |v, k| v + (swirl[k + 1] - swirl[k]) * ((x[2] - z[k]) / LENGTHS[k]).clamp(0.0, 1.0));
        let r = x[0].hypot(x[1]);
        [-t * x[1] / r, t * x[0] / r, STREAM]
    });
    let mut iterations = 0;
    let mut past = [[f64::MAX; 3]; 2];
    let read = loop {
        let read = Reading::over(100, &mut solver, um);
        iterations += 100;
        let now = read.loads(which);
        println!(
            "{iterations:5} iterations: mean pressure on the rows {:.3} {:.3} {:.3}, force {:.3} {:.3} {:.3}",
            now[0][0], now[0][1], now[0][2], now[1][0], now[1][1], now[1][2]
        );
        let rests = now.iter().flatten().zip(past.iter().flatten()).all(|(a, b)| (a / b - 1.0).abs() < 0.002);
        if rests || iterations >= most {
            break read;
        }
        past = now;
    };
    solver.report_lines().iter().filter(|l| l.starts_with("mixing plane ")).for_each(|l| println!("  {l}"));
    println!("  first cells on the airfoils at y+ {:.1} on average, {:.1} at most", on_the_airfoils(&solver)[0], on_the_airfoils(&solver)[1]);
    let m = &solver.flow.m.mesh;
    let through = |patch: &str, k: usize| m.patch(patch).expect("the plane").faces().map(|f| solver.flow.flux[f]).sum::<f64>().abs() * COUNTS[k] as f64;
    let flow = [0, 1, 2].map(|k| through(&format!("{} out", NAMES[k]), k) / through("S1 in", 0));
    Run { closure, cells, iterations, read, flow }
}

/// y+ of the first cells' centres on the airfoils: the mean over the area, and the largest.
fn on_the_airfoils(solver: &FvSolver) -> [f64; 2] {
    let m = &solver.flow.m;
    let blades = NAMES.map(|name| m.mesh.patch(&format!("{name} blade")).expect("the airfoil").faces());
    let (mut sum, mut area, mut most) = (0.0, 0.0, 0.0f64);
    for (f, shear) in solver.flow.wall_shear().into_iter().filter(|(f, _)| blades.iter().any(|b| b.contains(f))) {
        let (across, a) = (m.mesh.face_areas()[f], norm(m.mesh.face_areas()[f]));
        let y_plus = (dot(m.delta[f], across) / a).abs() * norm(shear).sqrt() / VISCOSITY;
        (sum, area, most) = (sum + a * y_plus, area + a, most.max(y_plus));
    }
    [sum / area, most]
}

/// The total pressure ahead of the vanes, over the density: the mean over the even part of the stream.
fn ahead(solver: &FvSolver) -> f64 {
    let m = &solver.flow.m.mesh;
    let ni = m.n_internal_faces();
    let (u, p) = (&solver.flow.u, &solver.flow.p.boundary);
    let even = |f: &usize| {
        let r = m.face_centres()[*f][0].hypot(m.face_centres()[*f][1]);
        r > RADII[0] + LAYER && r < RADII[2] - LAYER
    };
    let faces: Vec<usize> = m.patch("S1 in").expect("the inlet").faces().filter(even).collect();
    let (sum, area) = faces.iter().fold((0.0, 0.0), |(s, a), &f| {
        let (x, v) = (m.face_areas()[f][2].abs(), [0, 1, 2].map(|c| u[c].boundary[f - ni]));
        (s + x * (p[f - ni] + 0.5 * v.iter().map(|c| c * c).sum::<f64>()), a + x)
    });
    sum / area
}

/// The pressures round the airfoils at midspan ([`Reading::airfoils`]): between the two rings of faces there.
fn airfoils(solver: &FvSolver, um: f64) -> [Vec<[f64; 3]>; 3] {
    let m = &solver.flow.m.mesh;
    let ni = m.n_internal_faces();
    let centres = m.face_centres();
    let (total, q) = (ahead(solver), 0.5 * um * um);
    let rows = rows();
    [0, 1, 2].map(|k| {
        let line = rows[k].midspan(RADII[1]);
        let blade: Vec<usize> = m.patch(&format!("{} blade", NAMES[k])).expect("the airfoil").faces().collect();
        let radius = |f: usize| centres[f][0].hypot(centres[f][1]);
        let nearest = blade.iter().map(|&f| (radius(f) - RADII[1]).abs()).fold(f64::MAX, f64::min);
        let mut v: Vec<[f64; 3]> = blade
            .into_iter()
            .filter(|&f| (radius(f) - RADII[1]).abs() < nearest + 1e-3)
            .map(|f| {
                let x = centres[f];
                let t = x[1].atan2(x[0]) * RADII[1];
                let along = x[2] - rows[k].z;
                [passage::nearest(&line, [along, if rows[k].mirrored { -t } else { t }]), along / LENGTHS[k], (total - solver.flow.p.boundary[f - ni]) / q]
            })
            .collect();
        v.sort_by(|a, b| a[0].total_cmp(&b[0]));
        v
    })
}

/// The flow behind the rows at midspan ([`Reading::between`]): the mean over the cells that a ring there cuts, 6 % of the span high. Behind
/// the rotor the ring lies just ahead of the mixing plane, 7 mm nearer to the blades than the probe.
fn between(solver: &FvSolver, um: f64) -> [[f64; 4]; 3] {
    let m = &solver.flow.m.mesh;
    let (z, planes) = along_the_axis();
    let (total, q) = (ahead(solver), 0.5 * um * um);
    let high = 0.03 * (RADII[2] - RADII[0]);
    [0, 1, 2].map(|k| {
        let behind = probe().iter().find(|p| p[0] == (k + 1) as f64).expect("the probe")[2];
        let mut at = z[k] + (1.0 + behind) * LENGTHS[k];
        if k < 2 {
            at = at.min(planes[k] - 1e-6);
        }
        let mut sum = [0.0; 5];
        for c in 0..m.n_cells() {
            let x = m.cell_centres()[c];
            if (x[2] - at).abs() > 0.05 || (x[0].hypot(x[1]) - RADII[1]).abs() > 0.05 {
                continue;
            }
            let reach = |of: &dyn Fn([f64; 3]) -> f64| {
                m.cell_faces(c).iter().flat_map(|&f| m.face(f)).map(|&p| of(m.points()[p])).fold([f64::MAX, f64::MIN], |[a, b], v| [a.min(v), b.max(v)])
            };
            let ([low, top], [inner, outer]) = (reach(&|p| p[2]), reach(&|p| p[0].hypot(p[1])));
            let part = ((outer.min(RADII[1] + high) - inner.max(RADII[1] - high)) / (outer - inner)).max(0.0);
            if low > at || top <= at || part == 0.0 {
                continue;
            }
            let area = m.cell_volumes()[c] / (top - low) * part;
            let (u, p) = ([0, 1, 2].map(|i| solver.flow.u[i].cells[c]), solver.flow.p.cells[c]);
            let r = x[0].hypot(x[1]);
            let round = (x[0] * u[1] - x[1] * u[0]) / r - if k == 1 { um * r / RADII[1] } else { 0.0 };
            let out = (x[0] * u[0] + x[1] * u[1]) / r;
            let of = [1.0, (total - p - 0.5 * (u[2] * u[2] + round * round + out * out)) / q, (total - p) / q, u[2] / um, round / um];
            (0..5).for_each(|i| sum[i] += area * of[i]);
        }
        let [_, all, still, along, round] = sum.map(|s| s / sum[0]);
        [all, still, along, round.atan2(along).to_degrees()]
    })
}

/// The force round the axis on the airfoils of row `k` at midspan as a change of the stream's swirl over Um: the pressures' integral
/// along the axis, over the flow through a passage.
fn turning(which: usize, k: usize, force: f64) -> f64 {
    force * LENGTHS[k] * COUNTS[k] as f64 / (TAU * RADII[1]) / (2.0 * FLOWS[which])
}

/// The taps that a row's pressures are judged by, over the airfoil's length. The others lie round the edges, where the pressure changes by
/// as much as 3 over a hundredth of the length.
const BETWEEN_THE_EDGES: [f64; 2] = [0.05, 0.9];

/// How far a run is from the measurements, for each row: the root mean square of the difference at the taps [`BETWEEN_THE_EDGES`], the
/// blades' force round the axis at midspan over the measured one, both from the taps, and the speed along the axis over the probe's and the
/// angle beside the probe's (degrees) behind the row.
struct Off {
    pressure: [f64; 3],
    force: [f64; 3],
    speed: [f64; 3],
    angle: [f64; 3],
}

fn compared(which: usize, run: &Run) -> Off {
    let rows = rows();
    let mut off = Off { pressure: [0.0; 3], force: [0.0; 3], speed: [0.0; 3], angle: [0.0; 3] };
    println!("Cx/Um {}, {} cells, {} iterations{}", FLOWS[which], run.cells, run.iterations, run.closure.told());
    for k in 0..3 {
        let line = rows[k].midspan(RADII[1]);
        let taps: Vec<[f64; 4]> = taps()
            .iter()
            .filter(|t| t[0] == (k + 1) as f64)
            .map(|t| {
                let (v, s) = (&run.read.airfoils[k], passage::tap(&line, t[1], t[2] * LENGTHS[k]));
                let i = v.iter().position(|a| a[0] >= s).unwrap_or(0);
                let (a, b) = (v[(i + v.len() - 1) % v.len()], v[i]);
                [t[1], t[2], t[3 + which], if i == 0 { 0.5 * (a[2] + b[2]) } else { a[2] + (b[2] - a[2]) * (s - a[0]) / (b[0] - a[0]) }]
            })
            .collect();
        for t in &taps {
            println!(
                "  {} {:13} {:6.3}  measured {:7.3}  computed {:7.3}  {:+.3}",
                NAMES[k],
                ["pressure side", "trailing edge", "suction side"][(t[0] + 1.0) as usize],
                t[1],
                t[2],
                t[3],
                t[3] - t[2]
            );
        }
        let on: Vec<&[f64; 4]> = taps.iter().filter(|t| t[0] != 0.0).collect();
        let judged: Vec<f64> = on.iter().filter(|t| t[1] > BETWEEN_THE_EDGES[0] && t[1] < BETWEEN_THE_EDGES[1]).map(|t| t[3] - t[2]).collect();
        off.pressure[k] = (judged.iter().map(|d| d * d).sum::<f64>() / judged.len() as f64).sqrt();
        // the force round the axis is the pressure's integral along it: straight lines between the taps, level beyond the first and last
        let force = |column: usize| -> f64 {
            [1.0, -1.0]
                .map(|side| {
                    let mut p: Vec<[f64; 2]> = on.iter().filter(|t| t[0] == side).map(|t| [t[1].clamp(0.0, 1.0), t[column]]).collect();
                    p.sort_by(|a, b| a[0].total_cmp(&b[0]));
                    let (first, last) = (p[0], p[p.len() - 1]);
                    side * (first[0] * first[1] + (1.0 - last[0]) * last[1] + p.windows(2).map(|w| (w[1][0] - w[0][0]) * 0.5 * (w[0][1] + w[1][1])).sum::<f64>())
                })
                .iter()
                .sum()
        };
        off.force[k] = force(3) / force(2);
        let (here, there) = (run.read.between[k], probe().into_iter().find(|p| p[0] == (k + 1) as f64 && p[1] == FLOWS[which]).expect("the probe"));
        (off.speed[k], off.angle[k]) = (here[2] / there[5], here[3] - there[6]);
        println!(
            "{}: pressures {:.3} off between the edges; force {:.3}, measured {:.3} ({:+.1} %); {:.4} of the flow ahead",
            NAMES[k],
            off.pressure[k],
            turning(which, k, force(3)),
            turning(which, k, force(2)),
            100.0 * (off.force[k] - 1.0),
            run.flow[k]
        );
        println!(
            "    behind it, computed and measured: total pressure {:.3} {:.3}, static {:.3} {:.3}, speed along the axis {:.3} {:.3}, angle {:.1} {:.1}",
            here[0], there[3], here[1], there[4], here[2], there[5], here[3], there[6]
        );
    }
    off
}

/// Runs the turbine at one of the [`FLOWS`] and holds it to the measurements: the pressures between the edges to `pressure` (root mean square,
/// a row each), the blades' force round the axis to the share `force`, and the flow behind the rows to `probe` (the share of the speed along
/// the axis, and degrees).
fn held(which: usize, grid: Grid, most: usize, closure: Closure, pressure: [f64; 3], force: f64, probe: Option<[f64; 2]>) {
    let run = run(which, grid, most, closure);
    let off = compared(which, &run);
    for k in 0..3 {
        let name = NAMES[k];
        // the planes give each row the flow of the one ahead, whatever part of the circle the passages cover and however their sides lean
        assert!((run.flow[k] - 1.0).abs() < 1e-3, "{name} gets {} of the flow ahead", run.flow[k]);
        assert!(off.pressure[k] < pressure[k], "{name}: the pressures are {:.3} off", off.pressure[k]);
        assert!((off.force[k] - 1.0).abs() < force, "{name}: {:.3} of the measured force", off.force[k]);
        if let Some([speed, angle]) = probe {
            assert!((off.speed[k] - 1.0).abs() < speed, "{name}: {:.3} of the measured speed behind it", off.speed[k]);
            assert!(off.angle[k].abs() < angle, "{name}: the flow behind it is turned {:+.1} degrees beside the measured", off.angle[k]);
        }
    }
}

#[test]
fn a_coarse_turbine_loads_its_rows_about_as_measured() {
    held(1, COARSE, 200, Closure::Sst, [0.2, 0.4, 0.4], 0.12, None);
}

/// The flow behind the rotor is not that of the finest grid yet: the stream along the axis at midspan is 8 to 11 % slower than the probe found it and leaves
/// up to 2.4° farther from the axis, as on the coarse grid. On some computers it comes to rest like that after 400 iterations, on others it swings a little
/// for 600. At the two other flows this grid has it within 3 %, and the finest at this flow within 1 % ([`the_design_flow_on_three_grids`]).
#[test]
#[ignore = "about ten minutes on four processors"]
fn the_turbine_at_its_design_flow() {
    held(1, MIDDLE, 600, Closure::Sst, [0.25, 0.35, 0.35], 0.08, Some([0.15, 3.5]));
}

/// The pressures follow the angle that each row is met with: the second vanes' stream comes 19 degrees off their own direction at 0.68 and 5
/// at 0.96 (NASA CR-4079, page 18).
#[test]
#[ignore = "about twenty minutes on four processors"]
fn the_turbine_at_less_and_at_more_flow() {
    for which in [0, 2] {
        held(which, MIDDLE, 600, Closure::Sst, [0.3, 0.55, 0.3], 0.08, Some([0.1, 2.5]));
    }
}

#[test]
#[ignore = "about an hour on four processors"]
fn the_design_flow_on_three_grids() {
    let runs = [(COARSE, 300), (MIDDLE, 600), (FINE, 1000)].map(|(grid, most)| {
        let run = run(1, grid, most, Closure::Sst);
        (compared(1, &run), run)
    });
    for (off, run) in &runs {
        println!(
            "{:7} cells: pressures {:.3} {:.3} {:.3} off, force {:.3} {:.3} {:.3} of the measured",
            run.cells, off.pressure[0], off.pressure[1], off.pressure[2], off.force[0], off.force[1], off.force[2]
        );
    }
    let [_, (middle, _), (fine, _)] = &runs;
    for k in 0..3 {
        assert!((fine.force[k] / middle.force[k] - 1.0).abs() < 0.05, "{}: the force moves from {:.3} to {:.3}", NAMES[k], middle.force[k], fine.force[k]);
    }
    assert!((fine.speed[1] - 1.0).abs() < 0.04 && fine.angle[1].abs() < 1.5, "behind the rotor: {:.3} of the measured speed, turned {:+.1} degrees", fine.speed[1], fine.angle[1]);
}
