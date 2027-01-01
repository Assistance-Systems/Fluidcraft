// SPDX-License-Identifier: AGPL-3.0-or-later
//! A tank without baffles stirred by a Rushton turbine (validation case `vof-stirred-tank-vortex`): the power it takes against the
//! measurements of F. Scargiali, A. Busciglio, F. Grisafi, A. Tamburini, G. Micale and A. Brucato (2013), "Power consumption in
//! uncovered-unbaffled stirred tanks: influence of viscosity and flow regime", Ind. Eng. Chem. Res. 52, 14998-15005, and the vortex in
//! its middle against the speed at which they saw it reach the blades.
//!
//! The tank is 190 mm across and the water in it as deep; the turbine 65 mm across, a third of the depth over the floor, with six flat
//! blades (D/4 long, D/5 high) on a disk of 3D/4, on a shaft of 17 mm. Nothing stops the water from going round, so it turns with
//! the turbine near the axis and drags on the wall outside: a balance that turbulence decides, and that a model which does not feel
//! curved streamlines gets wrong.
//!
//! Everything in the tank is round about the axis but the blades, so the flow is steady in their frame, and a sixth of it between
//! rotational periodic sides is the whole of it. The frozen rotor is a drum close round the blades: in a frame that turns the slow
//! water outside would cross the cells fast, and a coarse grid would lose its turning. The surface is a flat lid without friction
//! in these runs; the pressure on it says how high the water would stand. One run has the surface itself: the whole tank with air
//! over the water, by the free-surface solver, from the flow under the lid.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test unbaffled_tank -- --ignored --nocapture`.

#[path = "common/closure.rs"]
#[allow(dead_code)]
mod closure;
#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use closure::Closure;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::run::FreeSurfaceRun;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::{json, Value};
use std::cell::Cell;
use std::collections::{BTreeMap, HashMap};
use std::f64::consts::PI;
use turned::{pieces, two_sided};

/// Lengths in mm: the tank's diameter and depth, the turbine's diameter and its height over the floor.
const TANK: f64 = 190.0;
const D: f64 = 65.0;
const CLEARANCE: f64 = TANK / 3.0;
const WALL: f64 = TANK / 2.0;
const TIP: f64 = D / 2.0;
const INNER: f64 = D / 4.0;
const DISK: f64 = 0.375 * D;
const SHAFT: f64 = 8.5;
/// Half the height of a blade, and the thickness of blades and disk (not given with the measurements).
const HALF: f64 = 0.1 * D;
const THICKNESS: f64 = 2.0;
/// The drum round the blades that is solved in their frame, inside which the grid is fine: its radius, and half its height.
const DRUM: f64 = 42.0;
const DRUM_HALF: f64 = 14.0;
/// Kinematic viscosity (m²/s) and density (kg/m³) of the water.
const NU: f64 = 1.0e-6;
const RHO: f64 = 998.0;
const G: f64 = 9.81;

/// The measured power number at `rps` turns a second, `N_P = P / (ρ N³ D⁵) = 19.5 Re^−0.3` as long as the vortex does not reach the
/// blades (the fit is quoted with the tank by Schembri and others (2025), Chem. Eng. Sci.,
/// https://iris.unipa.it/retrieve/c7387aca-9e40-4c3b-91db-9214087171e0/Schembri_CES_2025.pdf, who give 0.93 as measured at 400 rpm).
fn measured(rps: f64) -> f64 {
    19.5 * (rps * (D * 1e-3).powi(2) / NU).powf(-0.3)
}

/// The speed (turns a minute) at which the vortex was seen to reach the blades in water: F. Scargiali, A. Busciglio, F. Grisafi and
/// A. Brucato (2013), "Influence of viscosity on mass transfer performance of unbaffled stirred vessels", Chem. Eng. Trans. 32,
/// https://www.aidic.it/cet/13/32/248.pdf.
const REACHED: f64 = 550.0;

/// The top of the air over the water in the whole tank, and how far up it the grid stays fine.
const TOP: f64 = 250.0;
const FINE_TO: f64 = 216.0;

/// A grid, and where each of its cells lies: the steps out from the axis, round it from the side of its sixth, and up, and which sixth.
struct Grid {
    mesh: PolyMesh,
    place: Vec<[usize; 4]>,
}

/// A sixth of the tank under its lid, a blade in its middle; or, `open`, all six with air over the water, on the same grid as far as
/// the water stood. Hexahedra about the axis whose lines follow the flat sides of the blades (wedges at the axis itself, under the
/// shaft). `fine` scales the number of cells along every line.
fn grid(fine: f64, open: bool) -> Grid {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let h = |x: f64| x / fine;
    let r = pieces(
        0.0,
        &[
            (SHAFT, n(5.0), h(2.0), h(0.5)),
            (INNER, n(8.0), h(0.5), h(0.9)),
            (DISK, n(9.0), h(0.9), h(0.9)),
            (TIP, n(9.0), h(0.9), h(0.5)),
            (DRUM, n(10.0), h(0.5), h(1.4)),
            (WALL, n(26.0), h(1.4), h(0.1)),
        ],
    );
    let t = 0.5 * THICKNESS;
    let mut up = vec![
        (CLEARANCE - DRUM_HALF, n(22.0), h(0.1), h(1.2)),
        (CLEARANCE - HALF, n(9.0), h(1.2), h(0.5)),
        (CLEARANCE - t, n(8.0), h(0.5), h(0.5)),
        (CLEARANCE + t, n(2.0), h(1.0), h(1.0)),
        (CLEARANCE + HALF, n(8.0), h(0.5), h(0.5)),
        (CLEARANCE + DRUM_HALF, n(9.0), h(0.5), h(1.2)),
        (100.0, n(12.0), h(1.2), h(2.2)),
        (TANK, n(41.0), h(2.2), h(2.2)),
    ];
    if open {
        up.extend([(FINE_TO, n(12.0), h(2.2), h(2.2)), (TOP, n(9.0), h(2.2), h(5.0))]);
    }
    let z = pieces(0.0, &up);
    // round the axis: from the sixth's side in to the blade's, across the blade, and out again
    let arc = PI / 6.0 * TIP - t;
    let away = two_sided(n(12.0), h(0.5) / arc, h(2.4) / arc);
    let (m, across) = (away.len() - 1, n(3.0));
    let round = 2 * m + across;
    let angle = |j: usize, r: f64| {
        let side = (t / r.max(0.87 * INNER)).asin();
        if j <= m {
            -(side + (PI / 6.0 - side) * away[m - j])
        } else if j < m + across {
            side * (2.0 * (j - m) as f64 / across as f64 - 1.0)
        } else {
            side + (PI / 6.0 - side) * away[j - m - across]
        }
    };
    let solid = |i: usize, j: usize, k: usize| {
        let (radius, height) = (0.5 * (r[i] + r[i + 1]), 0.5 * (z[k] + z[k + 1]) - CLEARANCE);
        let blade = j >= m && j < m + across && radius > INNER && radius < TIP && height.abs() < HALF;
        (radius < SHAFT && height > -t) || (radius < DISK && height.abs() < t) || blade
    };
    let (mut points, mut cells, mut place) = (vec![], vec![], vec![]);
    let mut id = HashMap::new();
    // the point a sixth's step `j` round from its side, in sixth number `s` (the last side of the sixth one is the first side again)
    let mut at = |i: usize, j: usize, k: usize, s: usize| -> usize {
        let (j, s) = if r[i] == 0.0 {
            (0, 0)
        } else if open && j == round {
            (0, (s + 1) % 6)
        } else {
            (j, s)
        };
        *id.entry((i, j, k, s)).or_insert_with(|| {
            let a = angle(j, r[i]) + s as f64 * PI / 3.0;
            points.push([r[i] * a.cos() * 1e-3, r[i] * a.sin() * 1e-3, z[k] * 1e-3]);
            points.len() - 1
        })
    };
    for k in 0..z.len() - 1 {
        for (s, j) in (0..if open { 6 } else { 1 }).flat_map(|s| (0..round).map(move |j| (s, j))) {
            for i in (0..r.len() - 1).filter(|&i| !solid(i, j, k)) {
                let mut p = |a: usize, b: usize, c: usize| at(i + a, j + b, k + c, s);
                let p = [p(0, 0, 0), p(1, 0, 0), p(1, 1, 0), p(0, 1, 0), p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)];
                place.push([i, j, k, s]);
                cells.push(if r[i] > 0.0 {
                    hex_faces(&p)
                } else {
                    vec![vec![p[0], p[2], p[1]], vec![p[4], p[5], p[6]], vec![p[0], p[1], p[5], p[4]], vec![p[1], p[2], p[6], p[5]], vec![p[2], p[0], p[4], p[6]]]
                });
            }
        }
    }
    let wall = |name: &str| PatchSpec::new(name, PatchKind::Wall);
    let mut specs = vec![wall("impeller"), wall("shaft"), wall("tank"), PatchSpec::new("surface", if open { PatchKind::Patch } else { PatchKind::Symmetry })];
    if !open {
        specs.extend(["side_a", "side_b"].map(|name| PatchSpec::new(name, PatchKind::Patch)));
    }
    let top = 1e-3 * z[z.len() - 1];
    let mesh = build(points, &cells, &specs, |_, p| {
        let radius = |q: &[f64; 3]| q[0].hypot(q[1]);
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        let on_side = |s: f64| !open && all(&|q| radius(q) < 1e-12 || (q[1].atan2(q[0]) - s).abs() < 1e-9);
        let mean = p.iter().map(|q| q[2]).sum::<f64>() / p.len() as f64;
        if on_side(-PI / 6.0) {
            4
        } else if on_side(PI / 6.0) {
            5
        } else if all(&|q| (q[2] - top).abs() < 1e-9) {
            3
        } else if all(&|q| q[2].abs() < 1e-9) || all(&|q| (radius(q) - 1e-3 * WALL).abs() < 1e-9) {
            2
        } else if mean > 1e-3 * (CLEARANCE + HALF + 1.0) {
            1
        } else {
            0
        }
    })
    .expect("the tank's grid is a valid mesh");
    assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
    Grid { mesh, place }
}

/// The case: the drum round the blades in their frame, the shaft turning by itself in the water over it. A sixth of the tank under its
/// lid, steady; or, `open`, the whole of it in time, with air over the water.
fn case(rpm: f64, closure: Closure, open: bool) -> Setup {
    let axis = [0.0, 0.0, 1.0];
    let mut physics = json!({"name": "Flow", "turbulence": closure.model(), "curvature_correction": closure.correction(),
        "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 20.0}});
    let mut region = json!({"name": "Tank", "physics": "Flow",
        "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
        "boundaries": [
            {"name": "impeller", "surfaces": ["impeller"], "type": "wall", "motion": {"type": "with_zone", "zone": "Turbine"}},
            {"name": "shaft", "surfaces": ["shaft"], "type": "wall", "motion": {"type": "rotating", "rpm": rpm, "origin": [0.0, 0.0, 0.0], "axis": axis}},
            {"name": "tank", "surfaces": ["tank"], "type": "wall"}],
        "zones": [{"name": "Turbine", "model": {"type": "rotating", "rpm": rpm, "mode": "frozen_rotor"},
            "shape": {"type": "cylinder", "centre": [0.0, 0.0, 1e-3 * CLEARANCE], "axis": axis, "radius": 1e-3 * DRUM, "length": 2e-3 * DRUM_HALF}}]});
    let mut set = |more: Value, top: Value| {
        physics.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
        region["boundaries"].as_array_mut().unwrap().push(top);
    };
    if open {
        set(
            json!({"phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient", "gravity": [0.0, 0.0, -G],
                "initial": {"type": "calm_water", "level": 1e-3 * TANK}}),
            json!({"name": "surface", "surfaces": ["surface"], "type": "outlet", "pressure": 0.0}),
        );
    } else {
        set(
            json!({"phases": {"type": "single", "material": "Water"}, "time": "steady", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}),
            json!({"name": "surface", "surfaces": ["surface"], "type": "symmetry"}),
        );
        region["periodic"] = json!([{"name": "Pitch", "side_a": ["side_a"], "side_b": ["side_b"], "transform": {"type": "rotation", "axis": axis, "angle": 60.0}}]);
    }
    let materials = json!([{"name": "Water", "density": RHO, "viscosity": RHO * NU}, {"name": "Air", "density": 1.2, "viscosity": 1.8e-5}]);
    serde_json::from_value(json!({"materials": materials, "physics": [physics], "regions": [region]})).expect("the case")
}

/// What a run gives.
struct Run {
    /// The power number from the torque on the turbine with its shaft, and from that on the tank.
    power: [f64; 2],
    /// How far under the still water it stands at the shaft (mm), and how far over it at the wall.
    vortex: [f64; 2],
}

/// The speed at which a vortex that stands `depth` mm under the still water at `rpm` would reach the middle of the blades, if it
/// deepens as the square of the speed: A. Busciglio, G. Caputo and F. Scargiali (2013), "Free-surface shape in unbaffled stirred
/// vessels: experimental study via digital image analysis", Chem. Eng. Sci. 104, 868-880, found in this tank that it keeps its shape.
fn reaches(rpm: f64, depth: f64) -> f64 {
    rpm * ((TANK - CLEARANCE) / depth).sqrt()
}

/// The torques on turbine and shaft, and on the tank, of `sixths` sixths of it at `rps` turns a second, as power numbers
/// 2π Q / (ρ N² D⁵).
fn power(solver: &dyn Solver, rps: f64, sixths: f64) -> [f64; 2] {
    let scale = 6.0 / sixths * 2.0 * PI / (RHO * rps * rps * (1e-3 * D).powi(5));
    let mut power = [0.0; 2];
    for l in solver.surface_loads() {
        match l.surface.as_str() {
            "tank" => power[1] += scale * l.moment[2],
            _ => power[0] -= scale * l.moment[2],
        }
    }
    power
}

/// The sixth of the tank at `rpm` on a grid `fine` times as fine as the finest, `iterations` long. The powers are means over the last
/// quarter of them.
fn under_a_lid(rpm: f64, fine: f64, closure: Closure, iterations: usize) -> (Run, FvSolver, Grid) {
    let grid = grid(fine, false);
    let (rps, cells) = (rpm / 60.0, grid.mesh.n_cells());
    let mut solver = FvSolver::new(&case(rpm, closure, false), "Tank", grid.mesh.clone()).unwrap_or_else(|e| panic!("{}: {:?}", e.message, e.hint));
    // it starts turning as one body near the axis and as a free vortex outside
    let (omega, core) = (2.0 * PI * rps, 0.65e-3 * TIP);
    solver.flow.set_velocity(|x| {
        let r = x[0].hypot(x[1]).max(1e-9);
        let v = omega * core * (r / core).min(core / r);
        [-v * x[1] / r, v * x[0] / r, 0.0]
    });
    // the last quarter in five parts, to tell whether it has come to rest
    let part = iterations / 20;
    let mut parts = [[0.0; 2]; 5];
    for i in 1..=iterations {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {i}: {}", e.message));
        if i > iterations - 5 * part {
            let now = power(&solver, rps, 1.0);
            let of = &mut parts[(i - 1 + 5 * part - iterations) / part];
            (0..2).for_each(|s| of[s] += now[s] / part as f64);
        }
    }
    let mean = [0, 1].map(|s| parts.iter().map(|p| p[s]).sum::<f64>() / 5.0);
    let went = [0, 1].map(|s| parts.iter().map(|p| format!("{:.3}", p[s])).collect::<Vec<_>>().join(" "));
    let rise = heights(&solver, &grid);
    let run = Run { power: mean, vortex: [-1e3 * rise[0][1], 1e3 * rise[rise.len() - 1][1]] };
    println!(
        "unbaffled tank at {rpm} rpm, {cells} cells{}: N_P {:.3} from the turbine and {:.3} from the tank, measured {:.3} ({:+.0} and {:+.0} %); the water {:.0} mm under the still level at the shaft and {:.0} mm over it at the wall, so the vortex reaches the blades at {:.0} rpm, measured {REACHED:.0} ({iterations} iterations; over the last quarter the powers went {} and {})",
        closure.told(),
        mean[0],
        mean[1],
        measured(rps),
        100.0 * (mean[0] / measured(rps) - 1.0),
        100.0 * (mean[1] / measured(rps) - 1.0),
        run.vortex[0],
        run.vortex[1],
        reaches(rpm, run.vortex[0]),
        went[0],
        went[1]
    );
    (run, solver, grid)
}

/// How high the water would stand over its mean by the pressure on the lid: the middle of each ring of its faces out from the shaft, and
/// the height there (m).
fn heights(solver: &FvSolver, grid: &Grid) -> Vec<[f64; 2]> {
    let m = &solver.flow.m.mesh;
    let ni = m.n_internal_faces();
    let mut rings = BTreeMap::new();
    for f in m.patch("surface").expect("the lid").faces() {
        let (x, area) = (m.face_centres()[f], m.face_areas()[f][2].abs());
        let ring = rings.entry(grid.place[m.owner()[f]][0]).or_insert([0.0; 3]);
        ring[0] += area;
        ring[1] += area * x[0].hypot(x[1]);
        ring[2] += area * solver.flow.p.boundary[f - ni] / G;
    }
    let mean = rings.values().map(|s| s[2]).sum::<f64>() / rings.values().map(|s| s[0]).sum::<f64>();
    rings.values().map(|s| [s[1] / s[0], s[2] / s[0] - mean]).collect()
}

/// The whole tank at `rpm` with its surface free, for `seconds` from the flow under the lid (`iterations` of it), by the free-surface
/// solver as a case runs it. Powers and heights are means over the last 0.2 seconds.
fn with_a_free_surface(rpm: f64, fine: f64, closure: Closure, iterations: usize, seconds: f64) -> Run {
    let rps = rpm / 60.0;
    let (_, lid, sixth) = under_a_lid(rpm, fine, closure, iterations);
    let whole = grid(fine, true);
    // each cell starts from the same one of the sixth, turned to where it lies; over the lid from the one under it
    let of: HashMap<[usize; 3], usize> = sixth.place.iter().enumerate().map(|(c, p)| ([p[0], p[1], p[2]], c)).collect();
    let last = sixth.place.iter().map(|p| p[2]).max().unwrap();
    let from: Vec<usize> = whole.place.iter().map(|p| of[&[p[0], p[1], p[2].min(last)]]).collect();
    let (mut run, _) = free_surface_run(&case(rpm, closure, true), "Tank", whole.mesh.clone()).unwrap_or_else(|e| panic!("{}: {:?}", e.message, e.hint));
    let rise = heights(&lid, &sixth);
    run.solver.set_water(|x| {
        let r = x[0].hypot(x[1]);
        let i = rise.partition_point(|h| h[0] < r).clamp(1, rise.len() - 1);
        let (a, b) = (rise[i - 1], rise[i]);
        x[2] < 1e-3 * TANK + a[1] + (b[1] - a[1]) * ((r - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0)
    });
    let next = Cell::new(0);
    run.solver.set_velocity(|_| {
        // (it goes through the cells in order)
        let c = next.replace(next.get() + 1);
        let ((s, co), u) = ((whole.place[c][3] as f64 * PI / 3.0).sin_cos(), [0, 1, 2].map(|i| lid.flow.u[i].cells[from[c]]));
        [co * u[0] - s * u[1], s * u[0] + co * u[1], u[2]]
    });
    let (turbulence, known) = (run.solver.turbulence.as_mut().expect("turbulence"), lid.flow.turbulence.as_ref().expect("turbulence"));
    for (field, known) in turbulence.model.fields_mut().into_iter().zip(known.model.fields()) {
        field.cells = from.iter().map(|&c| known.cells[c]).collect();
    }
    *turbulence.model.nut_mut() = from.iter().map(|&c| known.nut()[c]).collect();
    drop(lid);
    // how far under the still water it stands at the shaft, and how far over it at the wall, from the water over the drum
    let level = |run: &FreeSurfaceRun| {
        let mut rings = BTreeMap::new();
        for (c, p) in whole.place.iter().enumerate().filter(|(c, _)| whole.mesh.cell_centres()[*c][2] > 1e-3 * (CLEARANCE + DRUM_HALF)) {
            let v = whole.mesh.cell_volumes()[c];
            let ring = rings.entry(p[0]).or_insert([0.0; 2]);
            ring[0] += v;
            ring[1] += v * run.solver.alpha.cells[c];
        }
        let over = |s: &[f64; 2]| CLEARANCE + DRUM_HALF - TANK + (TOP - CLEARANCE - DRUM_HALF) * s[1] / s[0];
        [-over(rings.values().next().unwrap()), over(rings.values().last().unwrap())]
    };
    let water = run.solver.water_volume();
    let (mut t, mut steps, mut told, mut time, mut sum) = (0.0, 0, 0.0, 0.0, [0.0; 4]);
    while t < seconds {
        run.refresh_dt();
        let dt = run.max_dt().expect("a time step").min(seconds - t + 1e-9);
        step_coupled(&mut run, &mut [], dt, 1, 0.0).unwrap_or_else(|e| panic!("at {t:.4} s: {}", e.message));
        (t, steps) = (t + dt, steps + 1);
        let now = t > seconds - 0.2;
        if now || t - told >= 0.05 || t >= seconds {
            let (p, v) = (power(&run, rps, 6.0), level(&run));
            if now {
                time += dt;
                [p[0], p[1], v[0], v[1]].iter().zip(&mut sum).for_each(|(x, s)| *s += dt * x);
            }
            if t - told >= 0.05 {
                told = t;
                println!("{t:.3} s, {steps} steps: N_P {:.3} from the turbine and {:.3} from the tank, the water {:.1} mm under the still level at the shaft and {:.1} mm over it at the wall", p[0], p[1], v[0], v[1]);
            }
        }
    }
    let kept = run.solver.water_volume() / water - 1.0;
    let mean = sum.map(|s| s / time);
    let run = Run { power: [mean[0], mean[1]], vortex: [mean[2], mean[3]] };
    println!(
        "unbaffled tank with its surface free at {rpm} rpm, {} cells{}: N_P {:.3} from the turbine and {:.3} from the tank, measured {:.3} ({:+.0} and {:+.0} %); the water {:.0} mm under the still level at the shaft and {:.0} mm over it at the wall, so the vortex reaches the blades at {:.0} rpm, measured {REACHED:.0} ({seconds} s in {steps} steps, the water kept to {kept:.0e})",
        whole.mesh.n_cells(),
        closure.told(),
        run.power[0],
        run.power[1],
        measured(rps),
        100.0 * (run.power[0] / measured(rps) - 1.0),
        100.0 * (run.power[1] / measured(rps) - 1.0),
        run.vortex[0],
        run.vortex[1],
        reaches(rpm, run.vortex[0]),
    );
    assert!(kept.abs() < 1e-4, "water lost or won: {kept:.1e}");
    run
}

/// The runs at `rpm` are held to the power measured on the tank within `power` of it, to the speed at which the vortex reaches the blades
/// within `vortex` of it, and the turbine's power to the tank's within `balance`: the water passes on all of it once it goes round
/// steadily.
///
/// The tank takes up 7 to 17 % more than measured on the finer grids, the more the faster the turbine turns and the finer the grid. It was 4 to 11 % up to
/// 0.14.0, which left out the half of the turbulent stress that comes from the transposed velocity gradient, and had the two powers 17 to 23 % apart.
fn hold(run: &Run, rpm: f64, power: f64, vortex: f64, balance: f64) {
    let off = [run.power[1] / measured(rpm / 60.0) - 1.0, reaches(rpm, run.vortex[0]) / REACHED - 1.0, run.power[0] / run.power[1] - 1.0];
    assert!(off[0].abs() < power, "the power on the tank is {:+.0} % off the measured", 100.0 * off[0]);
    assert!(off[1].abs() < vortex, "the vortex reaches the blades at a speed {:+.0} % off the measured", 100.0 * off[1]);
    assert!(off[2].abs() < balance, "the turbine's power is {:+.0} % off the tank's", 100.0 * off[2]);
}

#[test]
fn a_coarse_tank_without_baffles_takes_about_the_measured_power() {
    let (run, ..) = under_a_lid(400.0, 0.35, Closure::Corrected, 400);
    hold(&run, 400.0, 0.1, 0.25, 0.9);
}

#[test]
#[ignore]
fn a_tank_without_baffles_takes_the_measured_power() {
    let (run, ..) = under_a_lid(400.0, 0.7, Closure::Corrected, 2500);
    hold(&run, 400.0, 0.2, 0.15, 0.25);
}

#[test]
#[ignore]
fn the_power_falls_and_the_vortex_deepens_with_the_speed() {
    let runs = [200.0, 300.0, 500.0].map(|rpm| {
        let (run, ..) = under_a_lid(rpm, 0.7, Closure::Corrected, 2500);
        hold(&run, rpm, 0.2, 0.15, 0.25);
        run
    });
    for w in runs.windows(2) {
        assert!(w[1].power[1] < w[0].power[1], "the power number rises with the speed");
    }
}

#[test]
#[ignore]
fn the_power_and_the_vortex_on_a_coarser_and_a_finer_grid() {
    let runs = [(0.5, 2000), (1.0, 3000)].map(|(fine, iterations)| {
        let (run, ..) = under_a_lid(400.0, fine, Closure::Corrected, iterations);
        hold(&run, 400.0, 0.2, 0.15, 0.3);
        run
    });
    assert!((runs[1].power[1] / runs[0].power[1] - 1.0).abs() < 0.1, "the power on the tank changes with the grid");
}

#[test]
#[ignore]
fn without_the_curvature_correction_it_takes_far_more_power() {
    let (run, ..) = under_a_lid(400.0, 0.5, Closure::Sst, 2500);
    assert!(run.power[0] > 1.8 * measured(400.0 / 60.0), "the turbine's power number is {:.2}", run.power[0]);
}

#[test]
#[ignore]
fn the_free_surface_solver_keeps_the_flow_under_the_lid() {
    let run = with_a_free_surface(400.0, 0.5, Closure::Corrected, 2000, 0.5);
    hold(&run, 400.0, 0.2, 0.15, 0.3);
}
