// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs without the broadband noise sources and without solar loads are unchanged, bit for
//! bit, by them: fingerprints of a heated room (steady k-ω SST with buoyancy), an unheated room
//! with realizable k-ε and a transient laminar heated room, taken with the code before either
//! went in (8cb925e).

mod golden;

use fluidcraft_case::setup::{Energy, Setup, SetupEdit, ThermalBc};
use fluidcraft_case::solver::step_coupled;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A 2D room 3 m long and 2.5 m high: a supply slot at the top of the left wall, an exhaust at
/// the bottom of the right wall and a window above it.
fn room_mesh(nx: usize, ny: usize) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [3.0, 2.5], 0.1)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "ceiling", PatchKind::Wall)
        .build()
        .unwrap()
        .split_patch("left", "supply", |x| x[1] > 2.2)
        .unwrap()
        .split_patch("right", "exhaust", |x| x[1] < 0.3)
        .unwrap()
        .split_patch("right", "window", |x| x[1] > 1.0)
        .unwrap()
}

fn room(time: &str, turbulence: &str, speed: f64) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": time,
                     "turbulence": turbulence, "gravity": [0.0, -9.81, 0.0],
                     "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Room", "physics": "Air",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Supply", "surfaces": ["supply"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Exhaust", "surfaces": ["exhaust"], "type": "outlet", "pressure": 0.0},
                        {"name": "Window", "surfaces": ["window"], "type": "wall"},
                        {"name": "Walls", "surfaces": ["left", "right", "floor", "ceiling"], "type": "wall"}]}]
    }))
    .unwrap()
}

/// The room with heat: air at 295 K, supply at 290 K, a window at 283 K, buoyancy on.
fn heated(mut s: Setup) -> Setup {
    s.apply(SetupEdit::SetEnergy {
        physics: "Air".into(),
        energy: Some(Energy {
            buoyancy: true,
            ..Energy::at(295.0)
        }),
    })
    .unwrap();
    s.apply(SetupEdit::SetBoundaryThermal {
        region: "Room".into(),
        name: "Supply".into(),
        thermal: Some(ThermalBc::Temperature { value: 290.0 }),
    })
    .unwrap();
    s.apply(SetupEdit::SetBoundaryThermal {
        region: "Room".into(),
        name: "Window".into(),
        thermal: Some(ThermalBc::Temperature { value: 283.0 }),
    })
    .unwrap();
    s
}

/// FNV-1a over the bits of every cell value, face flux and boundary value of the flow, the
/// scalars and the eddy viscosity: any change in the last bit changes it.
fn fingerprint(s: &FvSolver) -> u64 {
    let f = &s.flow;
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &f.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&f.p.cells);
    eat(&f.p.boundary);
    eat(&f.flux);
    for t in &f.scalars {
        eat(&t.field.cells);
        eat(&t.field.boundary);
    }
    if let Some(t) = &f.turbulence {
        eat(t.nut());
    }
    h
}

fn fingerprints() -> [u64; 3] {
    let mut a = FvSolver::new(
        &heated(room("steady", "k_omega_sst", 0.5)),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    for _ in 0..15 {
        step_coupled(&mut a, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let mut b = FvSolver::new(
        &room("steady", "realizable_k_epsilon", 1.0),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    for _ in 0..15 {
        step_coupled(&mut b, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let mut c = FvSolver::new(
        &heated(room("transient", "laminar", 0.2)),
        "Room",
        room_mesh(12, 10),
    )
    .unwrap();
    for _ in 0..4 {
        step_coupled(&mut c, &mut [], 0.1, 5, 0.0).unwrap();
    }
    [fingerprint(&a), fingerprint(&b), fingerprint(&c)]
}

/// Taken with the code before the broadband noise sources and the solar loads went in
/// (8cb925e), on the reference machine's floating point (see `golden/mod.rs`), except the first, a k-ω SST run:
/// SST takes the cell mean of its ω sources next to walls since 2026-12-19, so it was taken again then (it was
/// 0x7c31_1f3e_2451_935e).
/// All three were taken again on 2026-12-25 (they were 0x9e6e_d4b5_5527_2763, 0x65d3_8c6b_5369_00a0 and
/// 0x80f6_182d_881f_afef). The third, in time, when the face fluxes took in what the iterations of a step hold
/// back, and kept what they have over the interpolated velocity for a time that goes by the flow and not by the
/// step: after its first steps from rest its speeds are up to 9 % from what they were, and its pressure, 0.02
/// Pa at most, up to 42 %. A run of such a room with cells and steps eight times finer is as far from the one
/// as from the other. In the other two every field is the same within 5·10⁻¹² of itself.
/// All three were taken again on 2027-01-01 (they were 0xeb4d_03bd_6608_98cd, 0x13b2_a168_b7eb_05ea and
/// 0xee25_8a8e_3647_8b85), when air that weighs came to be held by the pressure through the faces of its cells,
/// and the pressure on a wall came to count what the air beside it does. The first, steady and on its way to
/// its answer after these fifteen steps, is at 0.53 m/s where it was at 0.66; after nine hundred both are at
/// 0.55, and their speeds differ by 6 % along the room and 16 % up and down it (root mean squares, as all that
/// follows). The speeds of the second moved by 5 and 11 %, here as later; those of the third, in time, by 5 and
/// 7 %, and its pressure, 0.03 Pa at most, by 16 %.
const BEFORE: [u64; 3] = [0x9aea_9335_1d57_1396, 0x567b_36c6_97a1_7fb9, 0xdc01_aafa_55aa_5a59];

#[test]
fn runs_without_noise_sources_or_sun_are_unchanged() {
    let f = fingerprints();
    println!("fingerprints {:#x} {:#x} {:#x}", f[0], f[1], f[2]);
    golden::check("runs without noise sources or sun", f, BEFORE, fingerprints);
}
