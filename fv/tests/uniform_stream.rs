// SPDX-License-Identifier: AGPL-3.0-or-later
//! A uniform stream between slip sides stays uniform on cells of every shape: a little noise in it dies out, however flat the
//! cells are. With the centres of flat triangles and tetrahedra in the middle of their faces, as those of the cells of a wall layer,
//! it grew instead. On triangles four times as long as high, in a mesh as deep as those that come from other programs often are,
//! 0.13.0 lost the stream in iteration 28.

use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use std::cell::RefCell;

/// The speed of the stream, m/s, and the height of a cell, m.
const SPEED: f64 = 4.0;
const HEIGHT: f64 = 0.05;

/// Numbers between -1 and 1, the same ones every time.
fn numbers(mut seed: u64) -> impl FnMut() -> f64 {
    move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) as f64 / (1u64 << 30) as f64 - 1.0
    }
}

/// How far the stream is from uniform after 200 iterations from a start with a thousandth of noise, as a share of its speed: the
/// cell that is farthest off. The numerics are the ones the program picks for the shape of the cells (`FvSolver::new`).
fn left_after_200(mesh: PolyMesh) -> f64 {
    let m = FvMesh::new(mesh);
    let patches: Vec<(String, PatchKind)> = m.mesh.patches().iter().map(|p| (p.name.clone(), p.kind)).collect();
    let bcs: Vec<(&str, FlowBc)> = patches
        .iter()
        .map(|(name, kind)| match (name.as_str(), kind) {
            ("in", _) => ("in", FlowBc::inlet(|_| [SPEED, 0.0, 0.0])),
            ("out", _) => ("out", FlowBc::Outlet(0.0)),
            (side, PatchKind::Empty) => (side, FlowBc::Empty),
            (side, _) => (side, FlowBc::Symmetry),
        })
        .collect();
    let faces = m.faces_per_cell();
    let alpha_p = if (5.0..=8.0).contains(&faces) { 1.0 } else { 0.7 };
    let settings = Settings { nu: 1.5e-5, alpha_u: 0.6, alpha_p, non_orth_correctors: (faces <= 8.0) as usize, ..Default::default() };
    let plane = patches.iter().any(|(_, kind)| *kind == PatchKind::Empty);
    let mut s = Simple::new(m, &bcs, settings).unwrap();
    s.limit_convection = faces < 5.0;
    let noise = RefCell::new(numbers(12345));
    let some = |share: f64| share * SPEED * (*noise.borrow_mut())();
    s.set_velocity(|_| [SPEED + some(1e-3), some(1e-3), if plane { 0.0 } else { some(1e-3) }]);
    for _ in 0..200 {
        s.iterate();
    }
    let off = |c: usize| (0..3).map(|i| (s.u[i].cells[c] - if i == 0 { SPEED } else { 0.0 }).powi(2)).sum::<f64>().sqrt() / SPEED;
    (0..s.m.n_cells()).map(off).fold(0.0, |worst, x| if x.is_finite() { worst.max(x) } else { f64::INFINITY })
}

/// Fails when more than the noise at the start is left on any of the meshes `made` for cells of these lengths over their height.
fn dies_out(what: &str, lengths: &[f64], made: impl Fn(f64) -> PolyMesh) {
    for &long in lengths {
        let left = left_after_200(made(long));
        println!("{what}, {long} times as long as high: {left:.1e} of the speed is left");
        assert!(left < 1e-3, "{what}, {long} times as long as high: {left:.1e} of the speed is left of the noise, or it has grown");
    }
}

#[test]
fn noise_in_a_stream_dies_out_on_flat_cells_in_a_plane() {
    for (shape, name) in [(CellShape::Hex, "quads"), (CellShape::Prism, "triangles"), (CellShape::Poly, "polygons")] {
        for (depth, uneven) in [(HEIGHT, 0.0), (20.0 * HEIGHT, 0.0), (20.0 * HEIGHT, 0.2)] {
            dies_out(&format!("{name} in a mesh {depth} m deep, uneven by {uneven}"), &[1.0, 4.0, 8.0, 16.0, 32.0], |long| {
                let (nx, ny) = (12, 8);
                let b = BlockMesh::new_2d(nx, ny, [0.0; 2], [long * HEIGHT * nx as f64, HEIGHT * ny as f64], depth).shape(shape);
                let b = b.side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch).side(2, "low", PatchKind::Symmetry).side(3, "high", PatchKind::Symmetry);
                if uneven > 0.0 { b.distort(uneven) } else { b }.build().unwrap()
            });
        }
    }
}

#[test]
fn noise_in_a_stream_dies_out_on_flat_cells_in_space() {
    for (shape, name) in [(CellShape::Hex, "hexahedra"), (CellShape::Prism, "prisms"), (CellShape::Tet, "tetrahedra"), (CellShape::Poly, "polyhedra")] {
        for (uneven, lengths) in [(0.0, vec![4.0, 8.0, 32.0]), (0.2, vec![1.0, 8.0])] {
            dies_out(&format!("{name}, uneven by {uneven}"), &lengths, |long| {
                let n = [8, 4, 4];
                let mut b = BlockMesh::new(n, [0.0; 3], [long * HEIGHT * n[0] as f64, HEIGHT * n[1] as f64, HEIGHT * n[2] as f64]).shape(shape);
                b = b.side(0, "in", PatchKind::Patch).side(1, "out", PatchKind::Patch);
                for (k, side) in ["left", "right", "low", "high"].into_iter().enumerate() {
                    b = b.side(k + 2, side, PatchKind::Symmetry);
                }
                if uneven > 0.0 { b.distort(uneven) } else { b }.build().unwrap()
            });
        }
    }
}

/// Quads `long` times as long as high, half of them cut in two along one of their diagonals, in a mesh 1 m deep.
fn quads_and_triangles(long: f64) -> PolyMesh {
    let (nx, ny) = (16, 12);
    let (dx, dy) = (long * HEIGHT, HEIGHT);
    let flat: Vec<[f64; 2]> = (0..=ny).flat_map(|j| (0..=nx).map(move |i| [i as f64 * dx, j as f64 * dy])).collect();
    let points: Vec<[f64; 3]> = [0.0, 1.0].iter().flat_map(|&z| flat.iter().map(move |p| [p[0], p[1], z])).collect();
    let mut random = numbers(777);
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let low = j * (nx + 1) + i;
            let (a, b, c, d) = (low, low + 1, low + nx + 2, low + nx + 1);
            match (random() < 0.0, random() < 0.0) {
                (false, _) => rings.push(vec![a, b, c, d]),
                (true, false) => rings.extend([vec![a, b, c], vec![a, c, d]]),
                (true, true) => rings.extend([vec![a, b, d], vec![b, c, d]]),
            }
        }
    }
    let cell = |ring: &Vec<usize>| {
        let n = ring.len();
        let mut faces: Vec<Vec<usize>> = vec![ring.iter().rev().copied().collect(), ring.iter().map(|q| q + flat.len()).collect()];
        faces.extend((0..n).map(|k| (ring[k], ring[(k + 1) % n])).map(|(a, b)| vec![a, b, b + flat.len(), a + flat.len()]));
        faces
    };
    let cells: Vec<Vec<Vec<usize>>> = rings.iter().map(cell).collect();
    let sides =
        [("in", PatchKind::Patch), ("out", PatchKind::Patch), ("low", PatchKind::Symmetry), ("high", PatchKind::Symmetry), ("front", PatchKind::Empty), ("back", PatchKind::Empty)];
    let sides = sides.map(|(name, kind)| PatchSpec::new(name, kind));
    build(points, &cells, &sides, |_, p| {
        let all = |k: usize, v: f64| p.iter().all(|q| (q[k] - v).abs() < 1e-9);
        let planes = [(0, 0.0), (0, nx as f64 * dx), (1, 0.0), (1, ny as f64 * dy), (2, 0.0), (2, 1.0)];
        planes.iter().position(|&(k, v)| all(k, v)).unwrap()
    })
    .unwrap()
}

#[test]
fn noise_in_a_stream_dies_out_on_quads_and_triangles_side_by_side() {
    dies_out("quads and triangles", &[1.0, 4.0, 8.0, 16.0, 32.0], quads_and_triangles);
}
