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
//! triangles' centroids and the edge's midpoint. The triangles of one patch round a point make
//! ONE boundary face of that point's cell, a polygon through the midpoints of their edges and
//! their centroids in turn (with the point itself where the fan is open, at the patch's edge),
//! so a wall cell has a single wall face, as the polyhedral cells of STAR-CCM+ do and prism
//! layers can stand on. Where the triangles do not make one fan (a point where the surface
//! touches itself) each triangle gives the point a quad (the point, the midpoints of its two
//! edges, the triangle's centroid). The boundary faces keep the patch of their triangles, so a
//! mesh made by [`dual`] has the patches of the mesh it was made from. Points no face uses (the
//! tetrahedral mesh's inner points) are left out.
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
        if ring.len() != around.len() {
            // two chains round the edge: a line where parts, or a part and a side of the domain, touch
            let m = scale(add(x[a], x[b]), 0.5);
            return Err(MeshError::Topology(format!(
                "the tetrahedra round an edge near ({:.4}, {:.4}, {:.4}) do not make one ring or one chain: two parts, or a part and a side of the domain, touch along a line there, which the polyhedral mesher cannot make cells at (the tetrahedral and the trimmed mesher can); a gap of a cell between them lets it",
                m[0], m[1], m[2]
            )));
        }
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
            let mid = edge_mid_id(a, b, x, &mut pts, &mut edge_mid);
            face.push(tri_centre_id(head, tets, &mut pts, &mut tri_centre));
            face.extend(ring.iter().copied());
            face.push(tri_centre_id(tail, tets, &mut pts, &mut tri_centre));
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
    // the boundary faces of the cells: the triangles of a patch round a point make one polygon
    // of its cell
    let mut fans: HashMap<(usize, usize), Vec<usize>> = HashMap::new(); // (patch, point) -> its triangles
    for &(f, _) in &boundary {
        let q = tets.face(f);
        let mut sorted = [q[0], q[1], q[2]];
        sorted.sort_unstable();
        let patch = patch_of_tri[&sorted];
        for &p in &q[..3] {
            fans.entry((patch, p)).or_default().push(f);
        }
    }
    let mut fan_keys: Vec<(usize, usize)> = fans.keys().copied().collect();
    fan_keys.sort_unstable();
    for (patch, p) in fan_keys {
        let tris = &fans[&(patch, p)];
        let faces: Vec<Vec<usize>> = match fan_polygon(p, tris, tets, point_id(p), &mut pts, &mut tri_centre, &mut edge_mid) {
            Some(polygon) => vec![polygon],
            // a point where the surface touches itself: a quad for each triangle
            None => tris
                .iter()
                .map(|&f| {
                    let c = tri_centre_id(f, tets, &mut pts, &mut tri_centre);
                    let o: Vec<usize> = tets.face(f).iter().copied().filter(|&v| v != p).collect();
                    vec![point_id(p), edge_mid_id(p, o[0], x, &mut pts, &mut edge_mid), c, edge_mid_id(p, o[1], x, &mut pts, &mut edge_mid)]
                })
                .collect(),
        };
        for face in faces {
            let mut k = face.clone();
            k.sort_unstable();
            boundary_faces.insert(k, patch);
            cells[p].push(face);
        }
    }
    // only the points some face uses: the tetrahedral mesh's inner points have no part in the dual
    let mut used = vec![false; pts.len()];
    for p in cells.iter().flatten().flatten() {
        used[*p] = true;
    }
    let old_of_new: Vec<usize> = (0..pts.len()).filter(|&p| used[p]).collect();
    let mut new_of_old = vec![usize::MAX; pts.len()];
    for (n, &o) in old_of_new.iter().enumerate() {
        new_of_old[o] = n;
    }
    for p in cells.iter_mut().flatten().flatten() {
        *p = new_of_old[*p];
    }
    let pts: Vec<V3> = old_of_new.iter().map(|&o| pts[o]).collect();
    let specs: Vec<PatchSpec> = tets.patches().iter().map(|p| PatchSpec::new(p.name.clone(), p.kind)).collect();
    let unmatched = std::cell::Cell::new(0usize);
    let mesh = build(pts, &cells, &specs, |face, _| {
        let mut k: Vec<usize> = face.iter().map(|&n| old_of_new[n]).collect();
        k.sort_unstable();
        boundary_faces.get(&k).copied().unwrap_or_else(|| {
            unmatched.set(unmatched.get() + 1);
            0
        })
    })?;
    if unmatched.get() > 0 {
        return Err(MeshError::Topology(format!("{} faces of the dual belong to no patch of the tetrahedral mesh: its boundary is not closed", unmatched.get())));
    }
    Ok(mesh)
}

/// The point id of the centroid of boundary triangle `f` (face of `tets`), made when first needed.
fn tri_centre_id(f: usize, tets: &PolyMesh, pts: &mut Vec<V3>, centres: &mut HashMap<usize, usize>) -> usize {
    *centres.entry(f).or_insert_with(|| {
        let (q, x) = (tets.face(f), tets.points());
        pts.push(scale(add(add(x[q[0]], x[q[1]]), x[q[2]]), 1.0 / 3.0));
        pts.len() - 1
    })
}

/// The point id of the midpoint of edge `u`–`v`, made when first needed.
fn edge_mid_id(u: usize, v: usize, x: &[V3], pts: &mut Vec<V3>, mids: &mut HashMap<(usize, usize), usize>) -> usize {
    *mids.entry((u.min(v), u.max(v))).or_insert_with(|| {
        pts.push(scale(add(x[u], x[v]), 0.5));
        pts.len() - 1
    })
}

/// The one polygon that point `p`'s cell has of the boundary triangles `tris` (faces of `tets`)
/// round it: the midpoints of their edges and their centroids in turn, closed round `p` when
/// the triangles make a closed fan and starting at `p` itself (`p_id`, its id in the output)
/// when the fan is open. `None` when they do not make a single fan.
fn fan_polygon(
    p: usize,
    tris: &[usize],
    tets: &PolyMesh,
    p_id: usize,
    pts: &mut Vec<V3>,
    centres: &mut HashMap<usize, usize>,
    mids: &mut HashMap<(usize, usize), usize>,
) -> Option<Vec<usize>> {
    let x = tets.points();
    // each triangle by the two points next to p
    let ends: Vec<(usize, usize)> = tris
        .iter()
        .map(|&f| {
            let o: Vec<usize> = tets.face(f).iter().copied().filter(|&v| v != p).collect();
            (o[0], o[1])
        })
        .collect();
    let mut by_point: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, e) in ends.iter().enumerate() {
        by_point.entry(e.0).or_default().push(i);
        by_point.entry(e.1).or_default().push(i);
    }
    // each edge from p has one or two triangles; the single ones are the ends of an open fan
    if by_point.values().any(|v| v.len() > 2) {
        return None;
    }
    let mut open: Vec<usize> = by_point.iter().filter(|(_, v)| v.len() == 1).map(|(&u, _)| u).collect();
    open.sort_unstable();
    if !(open.is_empty() || open.len() == 2) {
        return None;
    }
    let mut entry = open.first().copied().unwrap_or(ends[0].0);
    let mut cur = by_point[&entry][0];
    let mut polygon = if open.is_empty() { vec![] } else { vec![p_id] };
    let mut used = vec![false; tris.len()];
    loop {
        used[cur] = true;
        polygon.push(edge_mid_id(p, entry, x, pts, mids));
        polygon.push(tri_centre_id(tris[cur], tets, pts, centres));
        let exit = if ends[cur].0 == entry { ends[cur].1 } else { ends[cur].0 };
        match by_point[&exit].iter().copied().find(|&i| !used[i]) {
            Some(next) => {
                entry = exit;
                cur = next;
            }
            None => {
                if !open.is_empty() {
                    polygon.push(edge_mid_id(p, exit, x, pts, mids));
                }
                break;
            }
        }
    }
    // every triangle in the one fan, and the polygon a polygon
    (used.iter().all(|&u| u) && polygon.len() >= 3).then_some(polygon)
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
    fn a_wall_cell_has_one_face_on_its_patch_and_no_point_is_left_unused() {
        let t = kuhn(4);
        let d = dual(&t).unwrap();
        for p in t.patches() {
            let patch = d.patch(&p.name).unwrap();
            // a face for each of the 5 x 5 points of a side of the box, a 12-gon (the midpoints of
            // the edges and the centroids of the six triangles round it) where the fan is closed
            assert_eq!(patch.len, 25, "{} {}", p.name, patch.len);
            assert_eq!(patch.faces().map(|f| d.face(f).len()).max(), Some(12), "{}", p.name);
        }
        let mut used = vec![false; d.n_points()];
        for f in 0..d.n_faces() {
            for &q in d.face(f) {
                used[q] = true;
            }
        }
        assert!(used.iter().all(|&u| u), "{} points, {} used", d.n_points(), used.iter().filter(|&&u| u).count());
    }

    #[test]
    fn a_point_where_the_surface_touches_itself_keeps_a_quad_for_each_triangle() {
        // two tetrahedra with only the origin in common
        let x = vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]];
        let tet = |t: [usize; 4]| vec![vec![t[1], t[2], t[3]], vec![t[0], t[3], t[2]], vec![t[0], t[1], t[3]], vec![t[0], t[2], t[1]]];
        let m = build(x, &[tet([0, 1, 2, 3]), tet([0, 4, 5, 6])], &[PatchSpec::new("all", crate::PatchKind::Wall)], |_, _| 0).unwrap();
        let d = dual(&m).unwrap();
        assert_eq!(d.n_cells(), 7);
        // a polygon for each of the six outer points, six quads for the shared one
        let sizes: Vec<usize> = d.patch("all").unwrap().faces().map(|f| d.face(f).len()).collect();
        assert_eq!((sizes.iter().filter(|&&n| n == 6).count(), sizes.iter().filter(|&&n| n == 4).count(), sizes.len()), (6, 6, 12), "{sizes:?}");
        assert!(d.cell_volumes().iter().all(|&v| v > 0.0));
    }

    #[test]
    fn two_parts_touching_along_a_line_are_an_error_that_says_where() {
        // two tetrahedra with only an edge in common (the z axis from 0 to 1), one on each side of x = 0
        let x = vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.3], [0.5, 0.8, 0.6], [-1.0, 0.0, 0.3], [-0.5, -0.8, 0.6]];
        let tet = |t: [usize; 4]| vec![vec![t[1], t[2], t[3]], vec![t[0], t[3], t[2]], vec![t[0], t[1], t[3]], vec![t[0], t[2], t[1]]];
        let m = build(x, &[tet([0, 1, 2, 3]), tet([0, 1, 4, 5])], &[PatchSpec::new("all", crate::PatchKind::Wall)], |_, _| 0).unwrap();
        let e = dual(&m).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("touch along a line") && e.contains("(0.0000, 0.0000, 0.5000)"), "{e:?}");
    }

    #[test]
    fn the_dual_cells_are_good_enough_for_the_solver() {
        let d = dual(&kuhn(8)).unwrap();
        let q = crate::quality::check(&d);
        println!("hist {:?} nonorth {:.1} skew {:.2} bad {}", d.face_count_histogram(), q.max_non_orthogonality, q.max_skewness, q.n_bad_cells);
        assert!(q.max_non_orthogonality < 70.0, "{}", q.max_non_orthogonality);
    }
}
