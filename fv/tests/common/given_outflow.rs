// SPDX-License-Identifier: AGPL-3.0-or-later
//! A stream of water that leaves a box through a side where its speed is given, and goes along that side as it is not said there, for
//! the free-surface solvers of the processor and of the graphics card.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// The stream, m/s.
pub const STREAM: [f64; 3] = [1.0, 0.0, 0.1];

/// A box 1 m long, in 16 × 4 × 4 cells and full of water that goes through it as [`STREAM`]. Where it leaves, the side says that it goes
/// straight out.
pub fn box_with_a_stream(settings: Settings) -> TwoPhase {
    let mut mesh = BlockMesh::new([16, 4, 4], [0.0; 3], [1.0, 0.25, 0.25]);
    for (k, side) in ["in", "out", "floor", "roof", "in", "along"].into_iter().enumerate() {
        mesh = mesh.side(k, side, PatchKind::Patch);
    }
    let given = |velocity: [f64; 3]| FreeSurfaceBc::Inlet { velocity, alpha: 1.0 };
    let sides = [("in", given(STREAM)), ("out", given([STREAM[0], 0.0, 0.0])), ("floor", FreeSurfaceBc::Slip), ("roof", FreeSurfaceBc::Slip), ("along", given(STREAM))];
    let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1e-6, mu_air: 1e-9 };
    let mut s = TwoPhase::new(FvMesh::new(mesh.build().unwrap()), &sides, Settings { phases, gravity: [0.0; 3], ..settings }).unwrap();
    s.set_water(|_| true);
    s.set_velocity(|_| STREAM);
    s
}
