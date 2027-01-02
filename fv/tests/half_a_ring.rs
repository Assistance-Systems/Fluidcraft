// SPDX-License-Identifier: AGPL-3.0-or-later
//! A slice of a ring keeps its flow however hard the friction across its two cut sides holds the cells beside them.
//!
//! Oil goes round in circles between a shaft that turns and its casing, at the speed A r + B / r, with A and B from the
//! speeds of the two walls. The mesh is a slice of the ring whose cut sides are joined as a rotational periodic pair. The
//! cells beside the cut are a tenth as thick as those in the middle, so each of them is held by the cell across the cut,
//! whose velocity it sees turned by the slice's angle.
//!
//! Up to 0.14.0 the momentum equation had that velocity as it stands in its own frame, and what the turn makes of it in the
//! source, from the last iteration. Half a turn makes minus itself of a velocity, so the source took twice of what the
//! matrix gave, and the iterations grew where the cut holds a cell harder than its relaxation and its time step do. The
//! slice of half a turn lost its flow in a steady run with a relaxation of 0.8, and in time with the usual settings when
//! the steps were long beside the friction; a third of a turn from 0.9, a quarter from 0.95.

use fluidcraft_case::numerics::FvNumerics;
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;

/// Cells from the shaft (radius 1 m) to the casing (2 m), and from one cut side to the other.
const CELLS: [usize; 2] = [10, 40];
/// How thick the cells beside the cut are, as a share of those in the middle.
const THIN: f64 = 0.1;

/// The slice between angle 0 and `angle`, one cell deep.
fn slice(angle: f64) -> PolyMesh {
    let [nr, nt] = CELLS;
    let middle = (nt / 2 - 1) as f64;
    let mut cuts = vec![0.0];
    for j in 0..nt {
        let from_the_cut = j.min(nt - 1 - j) as f64 / middle;
        cuts.push(cuts[j] + THIN.powf(1.0 - from_the_cut));
    }
    let id = |i: usize, j: usize, k: usize| i + (nr + 1) * (j + (nt + 1) * k);
    let mut points = vec![];
    for z in [0.0, 0.1] {
        for cut in &cuts {
            let t = angle * cut / cuts[nt];
            points.extend((0..=nr).map(|i| 1.0 + i as f64 / nr as f64).map(|r| [r * t.cos(), r * t.sin(), z]));
        }
    }
    let corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)];
    let cells: Vec<_> = (0..nt * nr).map(|c| hex_faces(&corners.map(|(a, b, k)| id(c % nr + a, c / nr + b, k)))).collect();
    let sides = [("shaft", PatchKind::Wall), ("casing", PatchKind::Wall), ("first", PatchKind::Patch), ("last", PatchKind::Patch), ("ends", PatchKind::Empty)];
    build(points, &cells, &sides.map(|(name, kind)| PatchSpec::new(name, kind)), |face, _| {
        let all = |on: &dyn Fn(usize, usize) -> bool| face.iter().all(|p| on(p % (nr + 1), p / (nr + 1) % (nt + 1)));
        [all(&|i, _| i == 0), all(&|i, _| i == nr), all(&|_, j| j == 0), all(&|_, j| j == nt)].iter().position(|&on| on).unwrap_or(4)
    })
    .unwrap()
}

/// How far the velocity in a cell is from the circles at most, as a share of the shaft's speed (1 m/s), after so many
/// iterations (`time` "steady") or steps of 0.1 s, in which friction reaches over ten of the cells beside the cut.
fn off_the_circles(degrees: f64, time: &str, relaxation: Option<f64>, steps: usize) -> f64 {
    let (axis, origin) = ([0.0, 0.0, 1.0], [0.0, 0.0, 0.0]);
    let mut setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": 1.0, "viscosity": 1.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": time, "gravity": null, "turbulence": "laminar",
                     "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Gap", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Shaft", "surfaces": ["shaft"], "type": "wall", "motion": {"type": "rotating", "rpm": 30.0 / PI, "origin": origin, "axis": axis}},
                                    {"name": "Casing", "surfaces": ["casing"], "type": "wall"}],
                     "periodic": [{"name": "Cut", "side_a": ["first"], "side_b": ["last"], "transform": {"type": "rotation", "axis": axis, "angle": degrees}}]}]
    }))
    .unwrap();
    setup.resolve();
    let mut s = FvSolver::new(&setup, "Gap", slice(degrees * PI / 180.0)).unwrap();
    s.set_numerics(&FvNumerics { momentum_relaxation: relaxation, ..Default::default() });
    for step in 0..steps {
        if let Err(e) = step_coupled(&mut s, &mut [], 0.1, if time == "steady" { 1 } else { 5 }, 0.0) {
            panic!("{degrees}°, {time}, relaxation {relaxation:?}, step {step}: {}", e.message);
        }
    }
    let [x, y] = [0, 1].map(|i| &s.flow.u[i].cells);
    let off = s.flow.m.mesh.cell_centres().iter().enumerate().map(|(c, at)| {
        let r = at[0].hypot(at[1]);
        let speed = (4.0 / r - r) / 3.0;
        (x[c] + speed * at[1] / r).hypot(y[c] - speed * at[0] / r)
    });
    off.fold(0.0, f64::max)
}

#[test]
fn a_slice_keeps_its_circles_with_little_relaxation_and_long_steps() {
    for degrees in [180.0, 120.0, 90.0] {
        let usual = off_the_circles(degrees, "steady", None, 800);
        let loose = off_the_circles(degrees, "steady", Some(0.95), 100);
        let in_time = off_the_circles(degrees, "transient", None, 30);
        println!("{degrees}°: off the circles by {usual:.4} with the usual relaxation, {loose:.4} with 0.95, {in_time:.4} in time");
        assert!(usual < 0.02, "{degrees}°: {usual}");
        assert!((loose - usual).abs() < 1e-3 && (in_time - usual).abs() < 1e-3, "{degrees}°: {usual} {loose} {in_time}");
    }
}
