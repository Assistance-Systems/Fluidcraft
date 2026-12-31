// SPDX-License-Identifier: AGPL-3.0-or-later
//! Water that goes round in a box and meets its walls head on, for the free-surface solvers of the processor and of the graphics card.
//! It has next to no friction, so a wall that holds it keeps back a film much thinner than the cells.
#![allow(dead_code)]

use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use std::f64::consts::PI;

/// The box of 1 m with `n` by `n` cells, or twice as many prisms. Its left, right and lower sides are `wall`, its upper one is `lid`.
pub fn going_round(n: usize, shape: CellShape, wall: &FreeSurfaceBc, lid: &FreeSurfaceBc, settings: Settings) -> TwoPhase {
    let sides = [("left", wall), ("right", wall), ("bottom", wall), ("top", lid)];
    let mut mesh = BlockMesh::new_2d(n, n, [0.0; 2], [1.0; 2], 0.1).shape(shape);
    for (k, (side, _)) in sides.into_iter().enumerate() {
        mesh = mesh.side(k, side, PatchKind::Wall);
    }
    let phases = Phases { rho_water: 1000.0, rho_air: 1.0, mu_water: 1e-6, mu_air: 1e-9 };
    let mut s = TwoPhase::new(FvMesh::new(mesh.build().unwrap()), &sides.map(|(side, bc)| (side, bc.clone())), Settings { phases, gravity: [0.0; 3], ..settings }).unwrap();
    s.set_water(|_| true);
    s.set_velocity(exact);
    s
}

/// The flow at the start, and, without friction, for good.
pub fn exact(x: [f64; 3]) -> [f64; 3] {
    let (a, b) = (PI * x[0], PI * x[1]);
    [a.sin() * b.cos(), -a.cos() * b.sin(), 0.0]
}
