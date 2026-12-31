// SPDX-License-Identifier: AGPL-3.0-or-later
//! A free-surface run without physics zones and without surface tension is bit for bit what it
//! was before either existed: a channel with an inflow under a calm surface, run through the
//! shared solver interface with the automatic time step, hashed field by field. The hash was
//! taken with the solver as it was before zones and surface tension came in (FluidCraft
//! 0580e00); a change to it means the plain free-surface path changed.

mod golden;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::Solver;
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// FNV-1a over the bits of every value.
fn hash(values: &[&[f64]]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in values {
        for x in v.iter() {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0100_0000_01b3);
            }
        }
    }
    h
}

/// The hash of the fields after 30 steps (taken before zones and surface tension existed), on the
/// reference machine's floating point (see `golden/mod.rs`).
/// Taken again on 2026-12-25 (it was 0xf4554c5fe509cd21), when the free-surface solver learnt to
/// handle slanted cells and thick liquids: this run has neither, and every field is the same within
/// 3·10⁻¹⁴ of itself. And on 2026-12-30 (it was 0xe71c80bb03016fb1), when a cell beside a wall, a
/// symmetry plane or an inlet took the part of its velocity that goes across them from the fluxes
/// (`vof_walls.rs`): the velocities moved by 0.035 m/s of 0.40 (root mean squares), 88 % of the square
/// of that in the cells along the channel's sides. Once more the same day (it was 0xba46272ee03a35df), when a
/// face between water and air took each fluid's share of the way between the centres, and the water of every cell
/// its own weight (`vof_faces.rs`): the velocities moved by 0.031 m/s in the water and 0.070 m/s in the air. And on
/// 2026-12-31 (it was 0xe4de15b7166eb9b0), when what convection takes to the faces left out the fall to the speed of the
/// floor (`vof_walls.rs`): the velocities moved by 0.010 of 0.36 m/s in the water (root mean squares).
const GOLDEN: u64 = 0x990d56dcc7369f07;

/// The hash of the plain free-surface run's fields after 30 steps.
fn plain_run() -> u64 {
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.12}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.5, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "calm_sea", "level": 0.12, "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall", "slip": false},
                        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.6, 0.3], 0.025)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let (mut run, names) = free_surface_run(&setup, "Channel", mesh).unwrap();
    // laminar physics builds no turbulence model at all (no wall distance, no wall viscosity)
    assert!(run.solver.turbulence.is_none() && names.turbulence_note.is_none());
    let mut steps = vec![];
    for _ in 0..30 {
        let dt = run.max_dt().unwrap();
        steps.push(dt);
        run.begin_step(dt).unwrap();
        run.outer_iter(&[]).unwrap();
        run.end_step().unwrap();
    }
    let s = &run.solver;
    let h = hash(&[&steps, &s.alpha.cells, &s.u[0].cells, &s.u[1].cells, &s.u[2].cells, &s.p_rgh.cells, &s.flux]);
    println!("hash of the plain free-surface run: {h:#018x} after {:.6} s", s.time);
    h
}

#[test]
fn a_run_without_zones_or_surface_tension_is_unchanged_bit_for_bit() {
    let h = plain_run();
    golden::check(&format!("the plain free-surface run ({h:#018x})"), h, GOLDEN, plain_run);
}
