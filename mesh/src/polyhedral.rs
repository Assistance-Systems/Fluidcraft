// SPDX-License-Identifier: AGPL-3.0-or-later
//! Polyhedral meshes by the dual of a tetrahedral mesh.
//!
//! The cells of the dual are made around the points of the tetrahedral mesh: a cell is the
//! volume nearer its point than any other, bounded by one face for each edge that leaves the
//! point. A dual face is the polygon through the centroids of the tetrahedra that share the
//! edge, taken in order around it. On a regular tetrahedral lattice (Kuhn's subdivision of a
//! cube) every interior cell gets 14 faces, as the polyhedral cells of STAR-CCM+ do; on an
//! irregular one the count varies around 12 to 14.
//!
//! At the boundary the ring around an edge is open. The dual face is closed over the boundary
//! triangles' centroids and the edge's midpoint, and each boundary triangle gives every one of
//! its points a boundary face (the point, the midpoints of its two edges, the triangle's
//! centroid). The boundary faces keep the patch of their triangle, so a mesh made by [`dual`]
//! has the patches of the mesh it was made from.
//!
//! Method: the median-dual construction used by vertex-centred finite volume methods, with
//! the tetrahedron centroid as the dual vertex (so the cells are valid on any tetrahedral mesh
//! with positive volumes, which circumcentres, the Voronoi cells, are not near flat tets).

use crate::build::{build, PatchSpec};
use crate::geom::{add, scale, V3};
use crate::{MeshError, PolyMesh};
use std::collections::HashMap;

/// The dual of a tetrahedral mesh: one polyhedral cell for each point of `tets`. Fails when a
/// cell of `tets` is not a tetrahedron.
pub fn dual(tets: &PolyMesh) -> Result<PolyMesh, MeshError> {
    let nt = tets.n_cells();
    let np = tets.n_points();
    let x = tets.points();
    // the points of each tetrahedron
    let mut tp: Vec<[usize; 4]> = Vec::with_capacity(nt);
    for c in 0..nt {
        let p = tets.cell_points(c);
        if p.len() != 4 || tets.cell_faces(c).len() != 4 {
            return Err(MeshError::Topology(format!("cell {c} is not a tetrahedron")));
        }
        tp.push([p[0], p[1], p[2], p[3]]);
    }
    // output points: the tetrahedra's centroids, then the mesh's points, then boundary
    // triangle centroids and boundary edge midpoints, made when first needed
    let mut pts: Vec<V3> = Vec::with_capacity(nt + np);
    for t in &tp {
        pts.push(scale(add(add(x[t[0]], x[t[1]]), add(x[t[2]], x[t[3]])), 0.25));
    }
    let point_id = |p: usize| nt + p;
    pts.extend_from_slice(x);
    let mut tri_centre: HashMap<usize, usize> = HashMap::new();
    let mut edge_mid: HashMap<(usize, usize), usize> = HashMap::new();
    let key = |a: usize, b: usize| (a.min(b), a.max(b));

    // boundary triangles and the tetrahedron behind each
    let first = tets.n_internal_faces();
    let mut boundary: Vec<(usize, usize)> = Vec::new(); // (face, tetrahedron)
    for f in first..tets.n_faces() {
        boundary.push((f, tets.owner()[f]));
    }
    let mut patch_of_tri: HashMap<[usize; 3], usize> = HashMap::new();
    for &(f, _) in &boundary {
        let mut k = [tets.face(f)[0], tets.face(f)[1], tets.face(f)[2]];
        k.sort_unstable();
        patch_of_tri.insert(k, tets.patch_of_face(f).unwrap_or(0));
    }
    let mut bedge_tris: HashMap<(usize, usize), Vec<usize>> = HashMap::new(); // boundary edge -> its triangles' faces
    for &(f, _) in &boundary {
        let q = tets.face(f);
        for i in 0..3 {
            bedge_tris.entry(key(q[i], q[(i + 1) % 3])).or_default().push(f);
        }
    }

    // the tetrahedra around each edge
    let mut edge_tets: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (t, p) in tp.iter().enumerate() {
        for i in 0..4 {
            for j in i + 1..4 {
                edge_tets.entry(key(p[i], p[j])).or_default().push(t);
            }
        }
    }

    let mut cells: Vec<Vec<Vec<usize>>> = vec![Vec::new(); np];
    let mut boundary_faces: HashMap<Vec<usize>, usize> = HashMap::new();
    let mut edges: Vec<(&(usize, usize), &Vec<usize>)> = edge_tets.iter().collect();
    edges.sort();
    for (&(a, b), around) in edges {
        // order the tetrahedra around the edge: each is a link (u, w) of the two other points
        let link = |t: usize| -> (usize, usize) {
            let o: Vec<usize> = tp[t].iter().copied().filter(|&p| p != a && p != b).collect();
            (o[0], o[1])
        };
        let ring = order_ring(around, &link);
        let mut face: Vec<usize> = Vec::new();
        let is_boundary = bedge_tris.contains_key(&(a, b));
        if is_boundary {
            // open ring: starts and ends at a boundary triangle of this edge
            let tris = &bedge_tris[&(a, b)];
            // the ring's two ends open onto the boundary triangles (edge, link point) that
            // no other tetrahedron of the ring shares
            let tri_with = |u: usize| -> Option<usize> { tris.iter().copied().find(|&f| tets.face(f).contains(&u)) };
            let n = ring.len();
            let (l0, l1) = (link(ring[0]), link(ring[n - 1]));
            let (head_pt, tail_pt) = if n == 1 {
                (l0.0, l0.1)
            } else {
                let next = link(ring[1]);
                let prev = link(ring[n - 2]);
                (if l0.0 == next.0 || l0.0 == next.1 { l0.1 } else { l0.0 }, if l1.0 == prev.0 || l1.0 == prev.1 { l1.1 } else { l1.0 })
            };
            let (Some(head), Some(tail)) = (tri_with(head_pt), tri_with(tail_pt)) else {
                return Err(MeshError::Topology("a boundary edge's tetrahedra do not run from one boundary face to the other".into()));
            };
            let mid = *edge_mid.entry((a, b)).or_insert_with(|| {
                pts.push(scale(add(x[a], x[b]), 0.5));
                pts.len() - 1
            });
            let mut centre = |f: usize, pts: &mut Vec<V3>, tc: &mut HashMap<usize, usize>| -> usize {
                *tc.entry(f).or_insert_with(|| {
                    let q = tets.face(f);
                    pts.push(scale(add(add(x[q[0]], x[q[1]]), x[q[2]]), 1.0 / 3.0));
                    pts.len() - 1
                })
            };
            face.push(centre(head, &mut pts, &mut tri_centre));
            face.extend(ring.iter().copied());
            face.push(centre(tail, &mut pts, &mut tri_centre));
            face.push(mid);
        } else {
            face.extend(ring.iter().copied());
        }
        if face.len() < 3 {
            return Err(MeshError::Topology("an edge has fewer than three tetrahedra around it".into()));
        }
        cells[a].push(face.clone());
        cells[b].push(face);
    }
    // the boundary faces of the cells: each triangle gives each of its points one
    for &(f, _) in &boundary {
        let q = tets.face(f);
        let tri = [q[0], q[1], q[2]];
        let c = *tri_centre.entry(f).or_insert_with(|| {
            pts.push(scale(add(add(x[tri[0]], x[tri[1]]), x[tri[2]]), 1.0 / 3.0));
            pts.len() - 1
        });
        let mut sorted = tri;
        sorted.sort_unstable();
        let patch = patch_of_tri[&sorted];
        for i in 0..3 {
            let (p, n, m) = (tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]);
            let mut mid = |u: usize, v: usize, pts: &mut Vec<V3>| -> usize {
                *edge_mid.entry(key(u, v)).or_insert_with(|| {
                    pts.push(scale(add(x[u], x[v]), 0.5));
                    pts.len() - 1
                })
            };
            let (mn, mm) = (mid(p, n, &mut pts), mid(p, m, &mut pts));
            let face = vec![point_id(p), mn, c, mm];
            let mut k = face.clone();
            k.sort_unstable();
            boundary_faces.insert(k, patch);
            cells[p].push(face);
        }
    }
    let specs: Vec<PatchSpec> = tets.patches().iter().map(|p| PatchSpec::new(p.name.clone(), p.kind)).collect();
    build(pts, &cells, &specs, |face, _| {
        let mut k = face.to_vec();
        k.sort_unstable();
        boundary_faces.get(&k).copied().unwrap_or(0)
    })
}

/// The tetrahedra around an edge in order: each shares a face (the edge and one link point)
/// with the next. Closed around an interior edge, a chain along a boundary edge.
fn order_ring(around: &[usize], link: &dyn Fn(usize) -> (usize, usize)) -> Vec<usize> {
    let n = around.len();
    let ends: Vec<(usize, usize)> = around.iter().map(|&t| link(t)).collect();
    let mut by_point: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, e) in ends.iter().enumerate() {
        by_point.entry(e.0).or_default().push(i);
        by_point.entry(e.1).or_default().push(i);
    }
    // a chain starts at a tetrahedron with a link point no other tetrahedron has
    let start = (0..n).find(|&i| by_point[&ends[i].0].len() == 1 || by_point[&ends[i].1].len() == 1).unwrap_or(0);
    let mut order = vec![start];
    let mut used = vec![false; n];
    used[start] = true;
    // leave through the link point that is shared (or, at a chain's start, the one that is not)
    let mut out = if by_point[&ends[start].0].len() == 1 { ends[start].1 } else { ends[start].0 };
    while order.len() < n {
        let Some(&next) = by_point[&out].iter().find(|&&i| !used[i]) else { break };
        used[next] = true;
        out = if ends[next].0 == out { ends[next].1 } else { ends[next].0 };
        order.push(next);
    }
    order.iter().map(|&i| around[i]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::{BlockMesh, CellShape};

    fn kuhn(n: usize) -> PolyMesh {
        let mut b = BlockMesh::new([n; 3], [0.0; 3], [1.0; 3]);
        b.shape = CellShape::Tet;
        b.build().unwrap()
    }

    #[test]
    fn the_dual_of_a_tet_lattice_fills_the_box_with_14_face_cells() {
        let d = dual(&kuhn(6)).unwrap();
        assert_eq!(d.n_cells(), 7 * 7 * 7);
        assert!((d.volume() - 1.0).abs() < 1e-12, "{}", d.volume());
        assert!(d.cell_volumes().iter().all(|&v| v > 0.0));
        // an interior point's cell has 14 faces: 8 across the long diagonals' hexagons, 6 across the axes
        let hist = d.face_count_histogram();
        assert!(hist.iter().any(|&(f, n)| f == 14 && n >= 5 * 5 * 5), "{hist:?}");
    }

    #[test]
    fn the_dual_keeps_the_patches_of_the_tet_mesh() {
        let t = kuhn(4);
        let d = dual(&t).unwrap();
        for p in t.patches() {
            let a: f64 = d.patch(&p.name).unwrap().faces().map(|f| crate::geom::norm(d.face_areas()[f])).sum();
            assert!((a - 1.0).abs() < 1e-9, "{} {a}", p.name);
        }
    }

    #[test]
    fn the_dual_cells_are_good_enough_for_the_solver() {
        let d = dual(&kuhn(8)).unwrap();
        let q = crate::quality::check(&d);
        println!("hist {:?} nonorth {:.1} skew {:.2} bad {}", d.face_count_histogram(), q.max_non_orthogonality, q.max_skewness, q.n_bad_cells);
        assert!(q.max_non_orthogonality < 70.0, "{}", q.max_non_orthogonality);
    }
}
