// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs without the Eulerian multiphase model are unchanged, bit for bit, by it: fingerprints of
//! a single-phase run, a mixture-model run and a free-surface (VOF) run, each built from a case
//! through the shared solver contract, taken with the code before the Eulerian model went in
//! (e2959fb). A change to them means one of those paths changed.

mod golden;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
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

/// The hash of the cell fields `names` of zone 0 of a run.
fn fields_hash(s: &dyn Solver, names: &[&str]) -> u64 {
    let f = s.fields();
    let values: Vec<Vec<f64>> = names.iter().map(|n| f.cell_values(0, n).unwrap_or_else(|| panic!("no field {n}")).into_owned()).collect();
    let refs: Vec<&[f64]> = values.iter().map(|v| v.as_slice()).collect();
    hash(&refs)
}

fn channel_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(16, 8, [0.0, 0.0], [0.4, 0.2], 0.02)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Water through a 2D channel, laminar, transient: one fluid.
fn single_phase() -> u64 {
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "initial": {"type": "uniform", "velocity": [0.05, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": 0.05, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut s = FvSolver::new(&setup, "Channel", channel_mesh()).unwrap();
    for _ in 0..4 {
        step_coupled(&mut s, &mut [], 0.05, 5, 0.0).unwrap();
    }
    fields_hash(&s, &["Velocity", "Pressure"])
}

/// Air bubbles from an aerator in a closed tank of water with a degassing surface: the
/// mixture (drift-flux) model.
fn mixture() -> u64 {
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, -9.80665, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "mixture": {"dispersed": {"type": "bubbles", "gas": "air"}, "diameter": 0.002,
                                 "injections": [{"name": "Aerator", "place": {"type": "zone", "shape": {"type": "box", "min": [0.04, 0.0, -1.0], "max": [0.08, 0.02, 1.0]}},
                                                 "rate": {"volume_flow": 1e-6}}]}}],
        "regions": [{"name": "Tank", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"},
                        {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true, "dispersed": {"type": "degassing"}}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(6, 10, [0.0, 0.0], [0.12, 0.2], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let mut s = FvSolver::new(&setup, "Tank", mesh).unwrap();
    for _ in 0..4 {
        step_coupled(&mut s, &mut [], 0.02, 5, 0.0).unwrap();
    }
    fields_hash(&s, &["Velocity", "Pressure", "Dispersed volume fraction"])
}

/// Water flowing under air in a channel: the free-surface (VOF) solver.
fn free_surface() -> u64 {
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": "laminar", "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.1}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.3, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "calm_sea", "level": 0.1, "pressure": 0.0},
                        {"name": "Floor", "surfaces": ["bottom"], "type": "wall", "slip": false},
                        {"name": "Top", "surfaces": ["top"], "type": "outlet", "pressure": 0.0}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(16, 8, [0.0, 0.0], [0.4, 0.2], 0.02)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Patch)
        .build()
        .unwrap();
    let (mut run, _) = free_surface_run(&setup, "Channel", mesh).unwrap();
    for _ in 0..10 {
        let dt = run.max_dt().unwrap();
        run.begin_step(dt).unwrap();
        run.outer_iter(&[]).unwrap();
        run.end_step().unwrap();
    }
    fields_hash(&run, &["Velocity", "Pressure", "Water fraction"])
}

fn fingerprints() -> [u64; 3] {
    [single_phase(), mixture(), free_surface()]
}

/// Taken with the code before the Eulerian model went in (e2959fb), on the reference machine's
/// floating point (see `golden/mod.rs`).
/// All three were taken again on 2026-12-25 (they were 0xe06600b1faf404c9, 0x3605bde3f555c383 and
/// 0xf9f7db5bcb1e54e8). The first two, in time, when the face fluxes took in what the iterations of
/// a step hold back, and kept what they have over the interpolated velocity for a time that goes by
/// the flow and not by the step: the speed across the channel moved by up to 1.7 %, and the slow
/// stir of the tank, 2 mm/s, by up to 3.5 %. In the free-surface run every field is the same within
/// 3·10⁻¹⁴ of itself.
/// The second was taken again on 2026-12-26 (it was 0xe03a6ef51e2444de), when the mixture model took
/// its bubbles along with the flow of the volume, and the water that they push aside left the tank
/// through its surface and not through one cell in a corner.
/// The third was taken again on 2027-01-01 (it was 0xf6fb1e0e88ae9a4a), for a change of 2026-12-30: a
/// cell beside a wall, a symmetry plane or an inlet takes the part of its velocity that goes across them
/// from the fluxes (`vof_walls.rs`). The velocities moved by 0.020 m/s of 0.20 (root mean squares), 74 % of
/// the square of that in the cells at the inlet, the pressure by 13 Pa of 1084 at most and the fraction of
/// water by 0.035 at most.
/// The first two were taken again the same day (they were 0x277b7e301810a78f and
/// 0x220073d8e04a343e), when the pressure on a wall came to count what the fluid beside it does,
/// and what weighs came to be held by the pressure through the faces of its cells. In the channel
/// the pressure, 0.02 Pa at most, moved by up to 1.2 % and the speed by less than 4·10⁻⁵ of itself.
/// In the tank the slow stir, 1.2 mm/s, moved by up to 5.5 % and the pressure, 0.5 Pa, by up to
/// 3 %.
const BEFORE: [u64; 3] = [0xe6cd74efd92d12cb, 0x32cd23d845ac8348, 0x6dae5531e41bd269];

#[test]
fn runs_without_the_eulerian_model_are_unchanged_bit_for_bit() {
    let now = fingerprints();
    println!("fingerprints: [{:#018x}, {:#018x}, {:#018x}]", now[0], now[1], now[2]);
    golden::check("runs without the Eulerian model", now, BEFORE, fingerprints);
}
