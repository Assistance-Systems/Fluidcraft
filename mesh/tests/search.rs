// SPDX-License-Identifier: AGPL-3.0-or-later
//! Spatial search: point location in cells and inside/outside tests.

use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::search::{CellIndex, SurfaceIndex};
use fluidcraft_mesh::{PatchKind, PolyMesh, V3};

/// Repeatable pseudo-random points in a box.
fn points(n: usize, lo: V3, hi: V3, seed: u64) -> Vec<V3> {
    let mut s = seed;
    let mut next = || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n).map(|_| [0, 1, 2].map(|k| lo[k] + (hi[k] - lo[k]) * next())).collect()
}

fn meshes() -> Vec<(String, PolyMesh)> {
    let mut v = Vec::new();
    for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
        for d in [0.0, 0.25] {
            let m = BlockMesh::new([7, 6, 5], [0.0; 3], [2.0, 1.0, 1.0]).shape(shape).distort(d).build().unwrap();
            v.push((format!("{shape:?} distort {d}"), m));
        }
    }
    v
}

#[test]
fn every_cell_centre_is_found_in_its_own_cell() {
    for (name, m) in meshes() {
        let idx = CellIndex::new(&m);
        for (c, x) in m.cell_centres().iter().enumerate() {
            assert_eq!(idx.locate(*x), Some(c), "{name}: cell {c}");
        }
    }
}

#[test]
fn random_points_agree_with_brute_force_and_volumes() {
    for (name, m) in meshes() {
        let idx = CellIndex::new(&m);
        let pts = points(4000, [-0.1, -0.1, -0.1], [2.1, 1.1, 1.1], 7);
        let mut inside = 0;
        for p in &pts {
            let found = idx.locate(*p);
            let in_box = p.iter().zip([2.0, 1.0, 1.0]).all(|(x, h)| *x >= 0.0 && *x <= h);
            // Distorted blocks keep their outer box (only interior points move), so the domain is
            // exactly the box.
            assert_eq!(found.is_some(), in_box, "{name}: {p:?}");
            if let Some(c) = found {
                inside += 1;
                // The strict test agrees with a brute-force scan on undistorted cells.
                if !name.ends_with("0.25") {
                    let brute: Vec<usize> = (0..m.n_cells()).filter(|&k| idx.cell_contains(k, *p)).collect();
                    assert!(brute.contains(&c), "{name}: {p:?} in {c}, brute force {brute:?}");
                }
            }
        }
        // Volume fraction of the box inside the domain: 2 / (2.2 · 1.2 · 1.2).
        let frac = inside as f64 / pts.len() as f64;
        assert!((frac - 2.0 / (2.2 * 1.2 * 1.2)).abs() < 0.03, "{name}: {frac}");
    }
}

#[test]
fn closed_surface_inside_test_in_3d() {
    // The boundary of a block is a closed surface; for a distorted tet block the boundary is
    // still the box. Test points against the box.
    for (name, m) in meshes() {
        let names: Vec<&str> = m.patches().iter().map(|p| p.name.as_str()).collect();
        let s = SurfaceIndex::from_patches(&m, &names);
        for p in points(2000, [-0.3, -0.3, -0.3], [2.3, 1.3, 1.3], 11) {
            let in_box = p.iter().zip([2.0, 1.0, 1.0]).all(|(x, h)| *x > 0.0 && *x < h);
            assert_eq!(s.inside(p), in_box, "{name}: {p:?}");
        }
        assert!((s.winding_number([1.0, 0.5, 0.5]) - 1.0).abs() < 1e-9);
        assert!(s.winding_number([3.0, 0.5, 0.5]).abs() < 1e-9);
    }
}

#[test]
fn extruded_2d_wall_without_end_caps() {
    // A 2D block: the four side patches form an open tube in z (front and back are `Empty` and
    // left out). Rays stay in the xy plane, so the test still works.
    let m = BlockMesh::new_2d(8, 5, [0.0, 0.0], [2.0, 1.0], 0.1).build().unwrap();
    let s = SurfaceIndex::from_patches(&m, &["xmin", "xmax", "ymin", "ymax"]);
    for p in points(2000, [-0.5, -0.5, 0.0], [2.5, 1.5, 0.1], 5) {
        let inside = p[0] > 0.0 && p[0] < 2.0 && p[1] > 0.0 && p[1] < 1.0;
        assert_eq!(s.inside(p), inside, "{p:?}");
    }
}

#[test]
fn locate_nearest_gives_points_on_the_boundary_to_a_cell() {
    let m = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).side(0, "w", PatchKind::Wall).build().unwrap();
    let idx = CellIndex::new(&m);
    assert!(idx.locate_nearest([0.0, 0.3, 0.3], 1e-6).is_some());
    assert!(idx.locate_nearest([1.0, 1.0, 1.0], 1e-6).is_some());
    assert!(idx.locate_nearest([1.01, 0.5, 0.5], 1e-6).is_none());
    // A generous tolerance accepts a point just outside.
    assert!(idx.locate_nearest([1.01, 0.5, 0.5], 0.1).is_some());
}
