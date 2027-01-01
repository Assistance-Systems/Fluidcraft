// SPDX-License-Identifier: AGPL-3.0-or-later
//! Filters in the free-surface solver ([`fluidcraft_fv::vof::inter`]): what they take of the pressure and how a stream gets going through
//! one, against what one can work out, and water that seeps through a dam. They act on the faces of the cells, as the pressure
//! does (`vof/inter/filters.rs`). When they acted in the cells, a tight filter in a stream of 1 m/s took 3 to 5 % too little pressure, and the
//! cells at its ends were 1.3 to 2.7 m/s off.

use fluidcraft_case::setup::Setup;
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::run::FreeSurfaceRun;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};

const G: f64 = 9.81;
const WATER: f64 = 1000.0;

/// A channel of 1 m along x with `n` cells of the given shape, 0.1 m wide and high, full of water, with the ends `left` and `right`, sides without
/// friction, and a filter from `from` to `to` that takes the density times the velocity times `rate` (1/s) of the pressure per metre.
fn channel(shape: CellShape, n: usize, [from, to]: [f64; 2], rate: f64, left: Value, right: Value) -> FreeSurfaceRun {
    let mesh = BlockMesh::new([n, 4, 4], [0.0; 3], [1.0, 0.1, 0.1])
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .side(4, "back", PatchKind::Wall)
        .side(5, "front", PatchKind::Wall)
        .shape(shape)
        .build()
        .unwrap();
    let end = |name: &str, of: Value| {
        let mut side = json!({"name": name, "surfaces": [name]});
        side.as_object_mut().unwrap().extend(of.as_object().unwrap().clone());
        side
    };
    // μ D = ρ `rate`
    let d = rate / 1e-6;
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": WATER, "viscosity": 1e-3}],
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -G, 0.0], "initial": {"type": "calm_water", "level": 1.0}}],
        "regions": [{"name": "Channel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": [{"name": "Filter", "shape": {"type": "box", "min": [from, -1, -1], "max": [to, 1, 1]},
                                "model": {"type": "porous", "viscous": [d, d, d], "inertial": [0.0, 0.0, 0.0]}}],
                     "boundaries": [end("left", left), end("right", right),
                                    {"name": "Sides", "surfaces": ["bottom", "top", "back", "front"], "type": "wall", "slip": true}]}]
    }))
    .unwrap();
    free_surface_run(&setup, "Channel", mesh).unwrap().0
}

/// The mean of `of` over the cells whose centres lie from `a` to `b` along x.
fn mean(run: &FreeSurfaceRun, of: &dyn Fn(usize) -> f64, a: f64, b: f64) -> f64 {
    let cc = run.solver.m.mesh.cell_centres();
    let of: Vec<f64> = (0..cc.len()).filter(|&c| cc[c][0] >= a && cc[c][0] <= b).map(of).collect();
    of.iter().sum::<f64>() / of.len() as f64
}

/// How far the velocity of any cell is from `ahead` along x.
fn off(run: &FreeSurfaceRun, ahead: f64) -> f64 {
    let u = &run.solver.u;
    (0..u[0].cells.len()).map(|c| (u[0].cells[c] - ahead).hypot(u[1].cells[c]).hypot(u[2].cells[c])).fold(0.0, f64::max)
}

/// A stream of 1 m/s through a filter in the middle of the channel, weak (it takes a tenth of the speed from the water in the time that this needs
/// to go through a cell) and tight (a hundred times the speed), and through polyhedra that are all filter.
#[test]
fn a_filter_takes_its_pressure_and_leaves_the_stream_even() {
    let (inlet, sea) = (json!({"type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]}), json!({"type": "calm_sea", "level": 1.0, "pressure": 0.0}));
    // (the ends of the filter are where its cells end: of tetrahedra a zigzag, which the stream does not go straight through)
    for (shape, from_to, of_the_speed) in
        [(CellShape::Hex, [0.25, 0.75], 1e-4), (CellShape::Prism, [0.25, 0.75], 1e-4), (CellShape::Tet, [0.25, 0.75], 0.04), (CellShape::Poly, [-1.0, 2.0], 1e-3)]
    {
        for at_once in [0.1, 100.0] {
            let rate = 40.0 * at_once;
            let mut run = channel(shape, 40, from_to, rate, inlet.clone(), sea.clone());
            run.solver.set_velocity(|_| [1.0, 0.0, 0.0]);
            (0..160).for_each(|_| {
                run.solver.step(2e-3);
            });
            let falls = |of: &dyn Fn(usize) -> f64| mean(&run, of, 0.0, 0.2) - mean(&run, of, 0.8, 1.0);
            // (where all is filter, from the middle of the one part to the middle of the other)
            let long = if from_to[0] < 0.0 { -falls(&|c| run.solver.m.mesh.cell_centres()[c][0]) } else { 0.5 };
            let (drop, speed) = (falls(&|c| run.solver.p_rgh.cells[c]) / (WATER * rate * long), off(&run, 1.0));
            println!("{shape:?}, {at_once} of the speed per cell: {drop:.5} of the pressure drop, the speed at most {speed:.4} m/s off");
            assert!((drop - 1.0).abs() < 1e-4, "{shape:?}, {at_once}: {drop} of the pressure drop");
            assert!(speed < of_the_speed, "{shape:?}, {at_once}: {speed} m/s off");
        }
    }
}

/// Water that stands 0.1 m higher on one side of the channel gets going through the filter in half of it: du/dt = g 0.1 m/1 m − u rate/2, in the steps that
/// are taken.
#[test]
fn a_stream_gets_going_through_a_filter() {
    let sea = |level: f64| json!({"type": "calm_sea", "level": level, "pressure": 0.0});
    for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
        for rate in [4.0, 400.0] {
            let mut run = channel(CellShape::Hex, 20, [0.25, 0.75], rate, sea(1.1), sea(1.0));
            run.solver.settings.time_scheme = scheme;
            let (dt, push, hold) = (0.02, 0.1 * G, 0.5 * rate);
            let (mut u, mut before) = (0.0, 0.0);
            let mut worst = 0.0f64;
            for k in 0..30 {
                run.solver.step(dt);
                let next = match scheme {
                    TimeScheme::Bdf2 if k > 0 => (2.0 * u - 0.5 * before + dt * push) / (1.5 + dt * hold),
                    _ => (u + dt * push) / (1.0 + dt * hold),
                };
                (before, u) = (u, next);
                worst = worst.max(off(&run, u) / (push / hold));
            }
            println!("{scheme:?}, {rate} 1/s: {u:.4} m/s after 30 steps, at most {worst:.1e} of the final speed off");
            assert!(worst < 0.01, "{scheme:?}, {rate} 1/s: {worst:.2e} of the final speed off");
        }
    }
}

/// Water that seeps through a dam 1 m thick, from 1 m of water on one side to 0.4 m on the other. A dam with upright sides lets K (h₁² − h₂²)/(2 L)
/// through: Dupuit's formula, which Charni (1951, Dokl. Akad. Nauk SSSR 79, 937–940) proved for such a dam. K = ρ g/(μ D) is its conductivity.
#[test]
fn water_seeps_through_a_dam_as_dupuit_has_it() {
    let (high, low, conducts, dx) = (1.0f64, 0.4f64, 0.2, 0.05);
    let mesh = BlockMesh::new([36, 24, 1], [-0.4, 0.0, 0.0], [1.4, 1.2, dx])
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .side(4, "back", PatchKind::Wall)
        .side(5, "front", PatchKind::Wall)
        .build()
        .unwrap();
    let d = WATER * G / conducts / 1e-3;
    let sea = |name: &str, side: &str, level: f64| json!({"name": name, "surfaces": [side], "type": "calm_sea", "level": level, "pressure": 0.0});
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Water", "density": WATER, "viscosity": 1e-3}],
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -G, 0.0], "initial": {"type": "calm_water", "level": high}}],
        "regions": [{"name": "Dam", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "zones": [{"name": "Earth", "shape": {"type": "box", "min": [0.0, -1, -1], "max": [1.0, 2, 1]},
                                "model": {"type": "porous", "viscous": [d, d, d], "inertial": [0.0, 0.0, 0.0]}}],
                     "boundaries": [sea("High", "left", high), sea("Low", "right", low), {"name": "Air", "surfaces": ["top"], "type": "outlet", "pressure": 0.0},
                                    {"name": "Sides", "surfaces": ["bottom", "back", "front"], "type": "wall", "slip": true}]}]
    }))
    .unwrap();
    let (mut run, _) = free_surface_run(&setup, "Dam", mesh).unwrap();
    // Dupuit's surface to begin with
    let s = &mut run.solver;
    s.set_water(|x| x[1] < (high * high - (high * high - low * low) * x[0].clamp(0.0, 1.0)).sqrt());
    s.init_hydrostatic();
    let mut t = 0.0;
    while t < 4.0 {
        let dt = s.stable_dt(0.5, 0.3, 0.005);
        s.step(dt);
        t += dt;
    }
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    let through = (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.0 && cc[c][0] < 1.0).map(|c| s.alpha.cells[c] * s.u[0].cells[c] * vol[c]).sum::<f64>() / dx;
    let right = conducts * (high * high - low * low) / 2.0;
    println!("{through:.5} m²/s seeps through the dam, {:.4} of what should", through / right);
    assert!((through / right - 1.0).abs() < 0.02, "{through} m²/s seeps through the dam, not {right}");
}
