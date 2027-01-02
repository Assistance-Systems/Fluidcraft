// SPDX-License-Identifier: AGPL-3.0-or-later
//! Fast air along no-slip walls on cells that lean over the wall (`grad::walls`), as tetrahedra and triangles do. The layer in
//! which the wall slows the air down is far thinner than such a cell. The cell then has the speed of the stream while the wall
//! under it stands still, and the slope between the two, carried along to the cell's other sides, fed the air there: a duct of
//! tetrahedra that 4 m/s came into got ever faster.

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;

/// The settings that a case gets on a mesh with this number of faces to a cell (`FvSolver::new`).
fn settings(faces_per_cell: f64, nu: f64) -> Settings {
    let alpha_p = if (5.0..=8.0).contains(&faces_per_cell) { 1.0 } else { 0.7 };
    let non_orth_correctors = if faces_per_cell > 8.0 { 0 } else { 1 };
    Settings { nu, alpha_u: 0.6, alpha_p, non_orth_correctors, ..Default::default() }
}

/// The highest speed in the course of `n` iterations of a flow that comes in at `speed` through the side `in` of `m` and goes out
/// through `out`, between walls.
fn fastest(m: FvMesh, speed: f64, nu: f64, n: usize) -> f64 {
    let patches: Vec<(String, PatchKind)> = m.mesh.patches().iter().map(|p| (p.name.clone(), p.kind)).collect();
    let bc = |name: &str, kind: PatchKind| match (name, kind) {
        ("in", _) => FlowBc::inlet(move |_| [speed, 0.0, 0.0]),
        ("out", _) => FlowBc::Outlet(0.0),
        (_, PatchKind::Empty) => FlowBc::Empty,
        _ => FlowBc::Wall([0.0; 3]),
    };
    let bcs: Vec<(&str, FlowBc)> = patches.iter().map(|(n, k)| (n.as_str(), bc(n, *k))).collect();
    let set = settings(m.faces_per_cell(), nu);
    let mut s = Simple::new(m, &bcs, set).unwrap();
    // (as on a mesh of tetrahedra; the others drop the limiter after the start)
    s.limit_convection = true;
    s.set_velocity(|_| [speed, 0.0, 0.0]);
    s.potential_start();
    let mut most = 0.0f64;
    for _ in 0..n {
        s.iterate();
        for c in 0..s.m.n_cells() {
            let v = (0..s.dims).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
            assert!(v.is_finite(), "the velocity in cell {c} is not a number");
            most = most.max(v);
        }
    }
    most
}

#[test]
fn air_through_a_duct_gets_no_faster_than_the_walls_make_it() {
    // (friction takes so little here that 4.0 m/s in the middle would be all but right)
    for (shape, limit) in [(CellShape::Hex, 4.1), (CellShape::Prism, 4.5), (CellShape::Tet, 5.2), (CellShape::Poly, 4.5)] {
        let mut b = BlockMesh::new([16, 6, 6], [0.0; 3], [4.0, 0.5, 0.5]).shape(shape).side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
        for (i, name) in ["left", "right", "floor", "roof"].into_iter().enumerate() {
            b = b.side(2 + i, name, PatchKind::Wall);
        }
        let most = fastest(FvMesh::new(b.build().unwrap()), 4.0, 1.5e-5, 100);
        assert!(most < limit, "{shape:?}: {most} m/s where 4 m/s come in");
    }
}

#[test]
fn air_between_two_plates_gets_no_faster_than_the_walls_make_it() {
    for (shape, limit) in [(CellShape::Hex, 1.05), (CellShape::Prism, 1.05), (CellShape::Poly, 1.05)] {
        let b = BlockMesh::new_2d(48, 6, [0.0; 2], [4.0, 0.5], 0.1).shape(shape).side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
        let m = b.side(2, "floor", PatchKind::Wall).side(3, "roof", PatchKind::Wall).build().unwrap();
        let most = fastest(FvMesh::new(m), 1.0, 1e-5, 200);
        assert!(most < limit, "{shape:?}: {most} m/s where 1 m/s comes in");
    }
}
