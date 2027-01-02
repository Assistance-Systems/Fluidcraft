// SPDX-License-Identifier: AGPL-3.0-or-later
//! Fluid that a difference in pressure draws through a small duct between two openings, on cells that lean over its walls. It
//! comes in through one of them, where the pressure is what its speed leaves (`simple::openings`), and the walls take it to the
//! faces of the cells by the rule of `grad::walls`. Shared by the tests of the graphics card.
#![allow(dead_code)]

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

/// A duct of `shape`, 1 m long and 0.6 m across, between the opening `front` with the pressure `head` (over the density) and the
/// opening `back` with none. The fluid already moves, a little unevenly, at nearly the speed that `head` gives it.
pub fn duct(shape: CellShape, head: f64, settings: Settings) -> Simple {
    let mut b = BlockMesh::new([5, 3, 3], [0.0; 3], [1.0, 0.6, 0.6]).shape(shape).side(0, "front", PatchKind::Patch).side(1, "back", PatchKind::Patch);
    for side in 2..6 {
        b = b.side(side, "walls", PatchKind::Wall);
    }
    let bcs = [("front", FlowBc::Outlet(head)), ("back", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(b.build().unwrap()), &bcs, settings).unwrap();
    let u = (2.0 * head).sqrt();
    s.set_velocity(move |x| [u * (0.8 + 0.2 * x[1]), 0.1 * u * x[2], -0.05 * u]);
    s
}

/// How much comes in through the opening `front`: the case is no test of what comes in when the fluid leaves there.
pub fn comes_in(s: &Simple) -> f64 {
    s.m.mesh.patches().iter().find(|p| p.name == "front").unwrap().faces().map(|f| -s.flux[f]).sum()
}
