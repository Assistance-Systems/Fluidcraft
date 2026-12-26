// SPDX-License-Identifier: AGPL-3.0-or-later
//! A small 2D mesh with one folded cell, as a mesh made by another program can hold one: the middle of the cell
//! beside it lies behind the face between the two. Shared by the tests of the processor's solvers and the
//! graphics card's.
#![allow(dead_code)]

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::vof::{inter, FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::geom::{dot, norm};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// Cells along x and y, and their size, m.
pub const CELLS: [usize; 2] = [10, 20];
pub const H: f64 = 0.01;

/// The mesh: patches `left`, `right`, `bottom` and `top` of these kinds. The point in the middle is moved by
/// `fold` of a cell to the right and down, which folds a cell when it goes past the next points.
pub fn mesh(kinds: [PatchKind; 4], fold: [f64; 2]) -> PolyMesh {
    let size = [CELLS[0] as f64 * H, CELLS[1] as f64 * H];
    let mut mesh = BlockMesh::new_2d(CELLS[0], CELLS[1], [0.0, 0.0], size, H)
        .side(0, "left", kinds[0])
        .side(1, "right", kinds[1])
        .side(2, "bottom", kinds[2])
        .side(3, "top", kinds[3])
        .build()
        .unwrap();
    let middle = |p: &[f64; 3]| (p[0] - 0.5 * size[0]).abs() < 1e-9 && (p[1] - 0.5 * size[1]).abs() < 1e-9;
    let points = mesh.points().iter().map(|p| if middle(p) { [p[0] + fold[0] * H, p[1] - fold[1] * H, p[2]] } else { *p }).collect();
    mesh.set_points(points);
    mesh
}

/// The steepest face: the angle between it and the line from cell to cell, degrees.
pub fn steepest(m: &FvMesh) -> f64 {
    let sf = m.mesh.face_areas();
    (0..m.n_internal()).map(|f| dot(m.delta[f], sf[f]) / norm(m.delta[f]) / norm(sf[f])).fold(1.0, f64::min).acos().to_degrees()
}

/// How far the point is moved, from a cell that is just folded to one turned almost inside out.
pub const FOLDS: [[f64; 2]; 3] = [[1.1, 0.8], [1.3, 0.6], [1.5, 0.4]];

/// Air of 1 m/s into a short channel, at a Reynolds number of 200.
pub fn channel(fold: [f64; 2]) -> Simple {
    use PatchKind::{Patch, Wall};
    let bcs = [("left", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("right", FlowBc::Outlet(0.0)), ("bottom", FlowBc::Wall([0.0; 3])), ("top", FlowBc::Wall([0.0; 3]))];
    Simple::new(FvMesh::new(mesh([Patch, Patch, Wall, Wall], fold)), &bcs, Settings { nu: 1e-3, ..Default::default() }).unwrap()
}

/// An open box with `settings` and gravity, full of air: the test puts the water in.
pub fn open_box(fold: [f64; 2], settings: inter::Settings) -> TwoPhase {
    use PatchKind::{Patch, Wall};
    let bcs =
        [("left", FreeSurfaceBc::Wall([0.0; 3])), ("right", FreeSurfaceBc::Wall([0.0; 3])), ("bottom", FreeSurfaceBc::Wall([0.0; 3])), ("top", FreeSurfaceBc::Atmosphere(0.0))];
    let settings = inter::Settings { gravity: [0.0, -9.81, 0.0], ..settings };
    TwoPhase::new(FvMesh::new(mesh([Wall, Wall, Wall, Patch], fold)), &bcs, settings).unwrap()
}

/// The highest speed in the cells.
pub fn fastest(u: &[&[f64]]) -> f64 {
    (0..u[0].len()).map(|c| u.iter().map(|x| x[c].powi(2)).sum::<f64>().sqrt()).fold(0.0, |a, b| if b > a || b.is_nan() { b } else { a })
}
