// SPDX-License-Identifier: AGPL-3.0-or-later
//! A propeller disk in open flow, set up as a zone of the case, against momentum theory (Rankine 1865, Froude 1889): an even
//! load on a disk far from every side of the domain, from a propeller's to the most a wind turbine can take.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::PI;

/// The disk's diameter and its thickness (m), the stream (m/s), and the density (kg/m³) and the viscosity (Pa·s) of the fluid: a
/// Reynolds number of 10 000 on the diameter.
const D: f64 = 1.0;
const THICK: f64 = D / 20.0;
const U: f64 = 1.0;
const RHO: f64 = 1000.0;
const MU: f64 = 0.1;

/// Places from 0 to `end`: steps of `step` for the first `even`, then each step up to `growth` times the one before, so that the
/// last ends right there.
fn places(step: f64, even: usize, end: f64, growth: f64) -> Vec<f64> {
    let mut x: Vec<f64> = (0..=even).map(|k| k as f64 * step).collect();
    let from = x[even];
    let reach = |g: f64, n: i32| step * g * (g.powi(n) - 1.0) / (g - 1.0);
    let n = (1..).find(|n| reach(growth, *n) >= end - from).unwrap();
    let (mut low, mut high) = (1.0 + 1e-9, growth);
    for _ in 0..60 {
        let g = 0.5 * (low + high);
        if reach(g, n) < end - from {
            low = g;
        } else {
            high = g;
        }
    }
    x.extend((1..=n).map(|k| from + reach(high, k)));
    x
}

/// A quarter of the space round the disk, whose middle is the origin and whose axis is x: 40 diameters before, behind and beside
/// it. The cells across are squares with a side that lets `inside` of them cover a quarter of the disk's area.
fn quarter(inside: usize, through: usize) -> PolyMesh {
    let side = 0.5 * D * (0.25 * PI / inside as f64).sqrt();
    let across = places(side, (0.8 * D / side).ceil() as usize, 40.0 * D, 1.2);
    let step = THICK / through as f64;
    let mut axial: Vec<f64> = places(step, through, 40.0 * D, 1.2).iter().rev().map(|x| -x).collect();
    axial.pop();
    axial.extend(places(step, through, 40.0 * D, 1.15));
    let n = [axial.len() - 1, across.len() - 1, across.len() - 1];
    let mut mesh = BlockMesh::new(n, [0.0; 3], n.map(|k| k as f64))
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "cut y", PatchKind::Symmetry)
        .side(3, "side y", PatchKind::Symmetry)
        .side(4, "cut z", PatchKind::Symmetry)
        .side(5, "side z", PatchKind::Symmetry)
        .build()
        .unwrap();
    let at = |x: &[f64], k: f64| x[k.round() as usize];
    mesh.set_points(mesh.points().iter().map(|p| [at(&axial, p[0]), at(&across, p[1]), at(&across, p[2])]).collect());
    mesh
}

/// What a disk with the thrust coefficient `ct` (a turbine's is below 0) does to the stream: the mean speed through it and the
/// speed of its wake on the axis 20 diameters on, both over the stream's, and the step in total pressure across it on the
/// axis, over the stream's dynamic pressure.
fn disk(ct: f64, inside: usize, through: usize) -> [f64; 3] {
    let q = 0.5 * RHO * U * U;
    let mesh = quarter(inside, through);
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": RHO, "viscosity": MU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "steady",
                     "turbulence": "laminar", "gravity": null, "initial": {"type": "uniform", "velocity": [U, 0.0, 0.0]}}],
        "regions": [{"name": "Open flow", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": U, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Sides", "surfaces": ["cut y", "side y", "cut z", "side z"], "type": "symmetry"}],
                     "zones": [{"name": "Disk", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.5 * D, "length": THICK},
                                "model": {"type": "actuator_disk", "thrust": 0.25 * ct * q * PI / 4.0 * D * D}}]}]
    }))
    .unwrap();
    let centres = mesh.cell_centres().to_vec();
    let volumes = mesh.cell_volumes().to_vec();
    let cells: Vec<usize> = (0..centres.len()).filter(|c| centres[*c][0].abs() < 0.5 * THICK && centres[*c][1].hypot(centres[*c][2]) < 0.5 * D).collect();
    assert_eq!(cells.len(), inside * through);
    let nearest = |x: f64| {
        (0..centres.len()).min_by(|a, b| {
            let off = |c: usize| (centres[c][0] - x).abs() + 1000.0 * centres[c][1].hypot(centres[c][2]);
            off(*a).total_cmp(&off(*b))
        })
    };
    let [before, behind, wake] = [-2.0 * THICK, 2.0 * THICK, 20.0 * D].map(|x| nearest(x).unwrap());
    let mut s = FvSolver::new(&setup, "Open flow", mesh).unwrap();
    let mut now = [f64::INFINITY; 3];
    for round in 1..=40 {
        for _ in 0..50 {
            step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
        }
        let f = s.fields();
        let (u, p) = (f.cell_values(0, "Velocity").unwrap(), f.cell_values(0, "Pressure").unwrap());
        let total = |c: usize| p[c] + 0.5 * RHO * (0..3).map(|a| u[3 * c + a].powi(2)).sum::<f64>();
        let mean = cells.iter().map(|c| u[3 * c] * volumes[*c]).sum::<f64>() / cells.iter().map(|c| volumes[*c]).sum::<f64>();
        let next = [mean / U, u[3 * wake] / U, (total(behind) - total(before)) / q];
        let moved = (0..3).map(|k| (next[k] - now[k]).abs()).fold(0.0, f64::max);
        now = next;
        if moved < 5e-5 {
            println!("thrust coefficient {ct:.3}, {} cells, {inside} x {through} in a quarter of the disk, {} iterations", centres.len(), 50 * round);
            return now;
        }
    }
    panic!("not at rest: {now:?}");
}

/// Momentum theory: the wake runs at √(1 + C_T) of the stream, the disk has the mean of that and the stream going through it,
/// and the total pressure steps by the thrust over the area.
fn holds_momentum_theory(ct: f64, inside: usize, through: usize, most: [f64; 3]) {
    let wake = (1.0 + ct).sqrt();
    let exact = [0.5 * (1.0 + wake), wake, ct];
    let computed = disk(ct, inside, through);
    let mut missed = vec![];
    for (k, what) in ["speed through the disk", "speed of the wake", "step in total pressure"].iter().enumerate() {
        let off = computed[k] / exact[k] - 1.0;
        println!("  {what}: {:.4}, momentum theory {:.4} ({:+.2} %)", computed[k], exact[k], 100.0 * off);
        if off.abs() > most[k] {
            missed.push(format!("{what} is {:.4}, not {:.4}", computed[k], exact[k]));
        }
    }
    assert!(missed.is_empty(), "thrust coefficient {ct}: {}", missed.join("; "));
}

/// A propeller's thrust on a coarse grid, five cells along the radius.
#[test]
fn a_propeller_speeds_the_stream_up_as_momentum_theory_says() {
    holds_momentum_theory(1.0, 20, 4, [0.01, 0.01, 0.01]);
}

/// Ten cells along the radius: heavily, evenly and lightly loaded propellers, a turbine that takes half of the stream's
/// dynamic pressure and one at Betz' limit, which leaves its wake a third of the stream's speed.
#[test]
#[ignore = "a quarter of an hour on four cores: cargo xtask validate fv-disk-momentum-theory --tier standard"]
fn propellers_and_turbines_on_the_middle_grid() {
    for ct in [2.0, 1.0, 0.5, -0.5, -8.0 / 9.0] {
        holds_momentum_theory(ct, 79, 6, [0.02, 0.01, 0.01]);
    }
}

/// Twenty cells along the radius, for the two whose wakes are hardest to get right.
#[test]
#[ignore = "half an hour on four cores: cargo xtask validate fv-disk-momentum-theory --tier full"]
fn the_heaviest_loads_on_the_fine_grid() {
    for ct in [2.0, -8.0 / 9.0] {
        holds_momentum_theory(ct, 320, 10, [0.02, 0.01, 0.01]);
    }
}
