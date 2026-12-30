// SPDX-License-Identifier: AGPL-3.0-or-later
//! Section planes: a flat cut through every zone ("Section plane" in STAR-CCM+, "Plane surface"
//! in Fluent).
//!
//! A lattice cell is cut into one polygon, 3 to 6 corners on the cell's edges. A polyhedral cell
//! is split into tetrahedra around its centre, each face fanned around its face centre (the split
//! the point search uses), and each tetrahedron is cut on its own (marching tetrahedra). A vertex
//! on an edge that neighbouring cells share is one vertex, so the cut is one connected surface,
//! and its value comes from the corner values at the ends of its edge ([`crate::interp`]): the
//! colours run smoothly from cell to cell, and a linear field is exact.
//!
//! Only drawn cells are cut, so solid, hole and outside cells leave gaps. A plane that lies
//! exactly on cell faces cuts the cells on its back side, or the ones in front where there are
//! none behind (a plane on the outer face of the domain).

use crate::data::{FieldSet, Zone, ZoneMesh};
use crate::geom::{
    cell_key, cube_corner, dot, face_key, lerp, march_tet, orient_toward, plane_basis, point_key, scale, snap, sub, unit, weld, Frame, Lattice, Piece, Valued, Welded, CUBE_EDGES,
    SNAP, V3,
};
use crate::interp;
use fluidcraft_case::field::CellType;
use crate::prim::{LineSet, TriSurface};
use fluidcraft_mesh::PolyMesh;
use rayon::prelude::*;

/// A cut through every zone.
#[derive(Clone, Debug, Default)]
pub struct Section {
    /// The cut, its triangles facing along the plane's normal; one value per vertex when coloured.
    pub surface: Valued<TriSurface>,
    /// The outlines of the cut cells, when asked for (global frame).
    pub edges: LineSet,
    /// Number of cells cut.
    pub cells: usize,
}

/// Cut every zone with the plane through `origin` facing `normal` (global frame).
///
/// `colour` holds, per zone, the cell values to colour by (None for a zone without them: its
/// vertices get NaN); no `colour` at all draws the cut in one colour. `edges` also collects the
/// outlines of the cut cells.
pub fn section(set: &FieldSet, origin: V3, normal: V3, colour: Option<&[Option<Vec<f64>>]>, edges: bool) -> Section {
    section_with(set, origin, normal, colour, edges, false)
}

/// [`section`], and with `skin` the lattice cells of a solid that touch the flow are cut too, in the
/// colour of the flow beside them. A lattice builds a body from cubes that reach past the smooth
/// surface the part is drawn with, so without it the corners of the cubes show up as white specks
/// round the body. A solid cell inside the solid, away from the flow, is still left out.
pub fn section_with(set: &FieldSet, origin: V3, normal: V3, colour: Option<&[Option<Vec<f64>>]>, edges: bool, skin: bool) -> Section {
    let n = unit(normal);
    let mut out = Section::default();
    if n == [0.0; 3] {
        return out;
    }
    let mut lines = Valued::<LineSet>::default();
    for (zi, zone) in set.zones.iter().enumerate() {
        let frame = Frame::new(&zone.transform);
        let (o, nz) = (frame.to_zone(origin), frame.dir_to_zone(n));
        let cells = colour.and_then(|c| c.get(zi)).and_then(|v| v.as_deref()).filter(|v| v.len() == zone.n_cells());
        let mut cut = cut_zone(zone, o, nz, nz, cells, edges, skin);
        if cut.0.idx.is_empty() {
            // on the domain's outer face: take the cells in front
            cut = cut_zone(zone, o, scale(nz, -1.0), nz, cells, edges, skin);
        }
        let (w, loops, n_cut) = cut;
        out.surface.append(Valued::from_welded(&w, &frame, false, colour.is_some()));
        for l in loops {
            let g: Vec<V3> = l.iter().map(|p| frame.to_global(*p)).collect();
            lines.push(&g, None);
        }
        out.cells += n_cut;
    }
    out.edges = lines.prim;
    out
}

/// Cut one zone (zone frame): the plane through `o` with signed distance along `level`; triangles
/// face `orient`. Returns the welded cut, the cut cells' outlines and the number of cells cut.
fn cut_zone(zone: &Zone, o: V3, level: V3, orient: V3, colour: Option<&[f64]>, edges: bool, skin: bool) -> (Welded, Vec<Vec<V3>>, usize) {
    match &zone.mesh {
        ZoneMesh::Lattice { dims, origin, spacing } => cut_lattice(zone, &Lattice { dims: *dims, origin: *origin, h: *spacing }, o, level, orient, colour, edges, skin),
        ZoneMesh::Poly(mesh) => cut_poly(zone, mesh, o, level, orient, colour, edges),
    }
}

/// The cells along axis `a` of the column (`ib`, `ic`) that the plane may cross, inclusive.
#[allow(clippy::too_many_arguments)]
fn column_range(lat: &Lattice, o: V3, n: V3, a: usize, b: usize, c: usize, ib: usize, ic: usize) -> Option<(usize, usize)> {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (db, dc) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
        let xb = lat.origin[b] + lat.h * (ib + db) as f64;
        let xc = lat.origin[c] + lat.h * (ic + dc) as f64;
        let xa = o[a] - (n[b] * (xb - o[b]) + n[c] * (xc - o[c])) / n[a];
        lo = lo.min(xa);
        hi = hi.max(xa);
    }
    let top = lat.dims[a] as i64 - 1;
    let i_lo = ((lo - lat.origin[a]) / lat.h).floor() as i64 - 1;
    let i_hi = ((hi - lat.origin[a]) / lat.h).floor() as i64 + 1;
    if !(i_hi >= 0 && i_lo <= top) {
        return None;
    }
    Some((i_lo.max(0) as usize, i_hi.min(top) as usize))
}

#[allow(clippy::too_many_arguments)]
fn cut_lattice(zone: &Zone, lat: &Lattice, o: V3, level: V3, orient: V3, colour: Option<&[f64]>, edges: bool, skin: bool) -> (Welded, Vec<Vec<V3>>, usize) {
    let d = lat.dims;
    if lat.n_cells() == 0 {
        return (Welded::default(), vec![], 0);
    }
    let a = (0..3).max_by(|x, y| level[*x].abs().total_cmp(&level[*y].abs())).unwrap_or(2);
    let (b, c) = ((a + 1) % 3, (a + 2) % 3);
    let (u, v) = plane_basis(unit(orient));
    let colour = colour.map(|c| c.as_chunks::<1>().0);
    let tol = 1e-12 * lat.h * d.iter().copied().max().unwrap_or(1) as f64;
    let rows: Vec<(Piece<u64>, Vec<Vec<V3>>, usize)> = (0..d[b])
        .into_par_iter()
        .map(|ib| {
            let mut piece = Piece::default();
            let mut loops = vec![];
            let mut count = 0;
            let mut ijk = [0usize; 3];
            for ic in 0..d[c] {
                let Some((lo, hi)) = column_range(lat, o, level, a, b, c, ib, ic) else { continue };
                for ia in lo..=hi {
                    ijk[a] = ia;
                    ijk[b] = ib;
                    ijk[c] = ic;
                    let cell = lat.cell(ijk[0], ijk[1], ijk[2]);
                    let solid_skin = skin && colour.is_some() && zone.mask.get(cell).copied() == Some(CellType::Solid);
                    if !zone.drawn(cell) && !solid_skin {
                        continue;
                    }
                    let mut node = [0usize; 8];
                    let mut pos = [[0.0; 3]; 8];
                    let mut dist = [0.0; 8];
                    let mut up = 0;
                    for k in 0..8 {
                        let off = cube_corner(k);
                        let (i, j, l) = (ijk[0] + off[0], ijk[1] + off[1], ijk[2] + off[2]);
                        node[k] = lat.node(i, j, l);
                        pos[k] = lat.node_pos(i, j, l);
                        dist[k] = snap(dot(sub(pos[k], o), level), tol);
                        up += (dist[k] >= 0.0) as usize;
                    }
                    if up == 0 || up == 8 {
                        continue;
                    }
                    let vals: [f64; 8] = match colour {
                        Some(cv) => std::array::from_fn(|k| {
                            let off = cube_corner(k);
                            interp::lattice_node(&zone.mask, lat, cv, ijk[0] + off[0], ijk[1] + off[1], ijk[2] + off[2])[0]
                        }),
                        None => [f64::NAN; 8],
                    };
                    let mut vals = vals;
                    if solid_skin {
                        // corners with no flow around them take the mean of the ones that have it;
                        // a cell with none at all is inside the solid
                        let known: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
                        if known.is_empty() {
                            continue;
                        }
                        let mean = known.iter().sum::<f64>() / known.len() as f64;
                        for v in vals.iter_mut().filter(|v| !v.is_finite()) {
                            *v = mean;
                        }
                    }
                    // where the plane crosses the 12 edges (a corner on the plane is that corner)
                    let mut poly = [(0u64, [0.0; 3], 0.0); 12];
                    let mut np = 0;
                    for &(p, q, axis) in &CUBE_EDGES {
                        if (dist[p] >= 0.0) == (dist[q] >= 0.0) {
                            continue;
                        }
                        let (up_c, down_c) = if dist[p] >= 0.0 { (p, q) } else { (q, p) };
                        let t = dist[up_c] / (dist[up_c] - dist[down_c]);
                        let hit = if t <= SNAP {
                            (node[up_c] as u64 * 4 + 3, pos[up_c], vals[up_c])
                        } else if t >= 1.0 - SNAP {
                            (node[down_c] as u64 * 4 + 3, pos[down_c], vals[down_c])
                        } else {
                            (node[p] as u64 * 4 + axis as u64, lerp(pos[up_c], pos[down_c], t), vals[up_c] + t * (vals[down_c] - vals[up_c]))
                        };
                        if !poly[..np].iter().any(|e| e.0 == hit.0) {
                            poly[np] = hit;
                            np += 1;
                        }
                    }
                    if np < 3 {
                        continue;
                    }
                    count += 1;
                    let mut centre = [0.0; 3];
                    for e in &poly[..np] {
                        for (c, x) in centre.iter_mut().zip(e.1) {
                            *c += x / np as f64;
                        }
                    }
                    let mut order: Vec<(f64, usize)> = (0..np)
                        .map(|i| {
                            let r = sub(poly[i].1, centre);
                            (dot(r, v).atan2(dot(r, u)), i)
                        })
                        .collect();
                    order.sort_by(|x, y| x.0.total_cmp(&y.0));
                    let ids: Vec<u32> = order.iter().map(|(_, i)| piece.vertex(poly[*i].0, || (poly[*i].1, poly[*i].2))).collect();
                    for t in 1..ids.len() - 1 {
                        piece.tri([ids[0], ids[t], ids[t + 1]]);
                    }
                    if edges {
                        let mut l: Vec<V3> = order.iter().map(|(_, i)| poly[*i].1).collect();
                        l.push(l[0]);
                        loops.push(l);
                    }
                }
            }
            (piece, loops, count)
        })
        .collect();
    let mut pieces = Vec::with_capacity(rows.len());
    let mut loops = vec![];
    let mut count = 0;
    for (p, l, n) in rows {
        pieces.push(p);
        loops.extend(l);
        count += n;
    }
    (weld(pieces), loops, count)
}

fn cut_poly(zone: &Zone, mesh: &std::sync::Arc<PolyMesh>, o: V3, level: V3, orient: V3, colour: Option<&[f64]>, edges: bool) -> (Welded, Vec<Vec<V3>>, usize) {
    let (pts, fc, cc) = (mesh.points(), mesh.face_centres(), mesh.cell_centres());
    let (lo, hi) = mesh.bounds();
    let tol = 1e-12 * crate::geom::norm(sub(hi, lo));
    let dp: Vec<f64> = pts.par_iter().map(|p| snap(dot(sub(*p, o), level), tol)).collect();
    let cut: Vec<usize> = (0..mesh.n_cells())
        .into_par_iter()
        .filter(|&c| {
            if !zone.drawn(c) {
                return false;
            }
            let (mut up, mut down) = (false, false);
            for &f in mesh.cell_faces(c) {
                for &p in mesh.face(f) {
                    if dp[p] >= 0.0 {
                        up = true;
                    } else {
                        down = true;
                    }
                }
            }
            up && down
        })
        .collect();
    if cut.is_empty() {
        return (Welded::default(), vec![], 0);
    }
    let corners = colour.map(|cv| {
        let mut need_p = vec![false; mesh.n_points()];
        let mut need_f = vec![false; mesh.n_faces()];
        for &c in &cut {
            for &f in mesh.cell_faces(c) {
                need_f[f] = true;
                for &p in mesh.face(f) {
                    need_p[p] = true;
                }
            }
        }
        interp::corners(zone, cv.as_chunks::<1>().0, Some(&need_p), Some(&need_f), true)
    });
    let chunk = (cut.len() / (4 * rayon::current_num_threads())).max(64);
    let pieces: Vec<Piece<(u64, u64)>> = cut
        .par_chunks(chunk)
        .map(|cs| {
            let mut piece = Piece::default();
            let mut tris = vec![];
            for &c in cs {
                let dc = snap(dot(sub(cc[c], o), level), tol);
                let vc = colour.map_or(f64::NAN, |v| v[c]);
                for &f in mesh.cell_faces(c) {
                    let df = snap(dot(sub(fc[f], o), level), tol);
                    let vf = corners.as_ref().map_or(f64::NAN, |k| k.faces[f][0]);
                    let face = mesh.face(f);
                    for i in 0..face.len() {
                        let (pa, pb) = (face[i], face[(i + 1) % face.len()]);
                        let d4 = [dc, df, dp[pa], dp[pb]];
                        let ups = d4.iter().filter(|x| **x >= 0.0).count();
                        if ups == 0 || ups == 4 {
                            continue;
                        }
                        let keys = [cell_key(c), face_key(f), point_key(pa), point_key(pb)];
                        let p4 = [cc[c], fc[f], pts[pa], pts[pb]];
                        let v4 = match &corners {
                            Some(k) => [vc, vf, k.points[pa][0], k.points[pb][0]],
                            None => [f64::NAN; 4],
                        };
                        tris.clear();
                        march_tet(&d4, &mut tris);
                        for t in &tris {
                            let mut ids = t.map(|e| piece.vertex(e.key(&keys), || (e.point(&p4), e.value(&v4))));
                            orient_toward(&mut ids, t.map(|e| e.point(&p4)), orient);
                            piece.tri(ids);
                        }
                    }
                }
            }
            piece
        })
        .collect();
    let loops = if edges { face_outlines(mesh, &cut, &dp) } else { vec![] };
    (weld(pieces), loops, cut.len())
}

/// Where the plane crosses the faces of the cut cells, each face once.
fn face_outlines(mesh: &PolyMesh, cut: &[usize], dp: &[f64]) -> Vec<Vec<V3>> {
    let pts = mesh.points();
    let mut seen = vec![false; mesh.n_faces()];
    let mut out = vec![];
    let mut hits = vec![];
    for &c in cut {
        for &f in mesh.cell_faces(c) {
            if std::mem::replace(&mut seen[f], true) {
                continue;
            }
            let face = mesh.face(f);
            hits.clear();
            for i in 0..face.len() {
                let (a, b) = (face[i], face[(i + 1) % face.len()]);
                if (dp[a] >= 0.0) != (dp[b] >= 0.0) {
                    hits.push(lerp(pts[a], pts[b], dp[a] / (dp[a] - dp[b])));
                }
            }
            for pair in hits.as_chunks::<2>().0 {
                out.push(vec![pair[0], pair[1]]);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{cross, norm};
    use crate::interp::tests::{lattice_set, linear, poly_set};
    use fluidcraft_case::field::CellType;
    use std::sync::Arc;

    fn colour(set: &FieldSet) -> Vec<Option<Vec<f64>>> {
        set.zones.iter().map(|z| z.field("f").map(|f| f.values.to_vec())).collect()
    }

    /// Every vertex of the cut lies on the plane and carries the linear field's value there.
    fn check_cut(set: &FieldSet, o: V3, n: V3, area: f64) {
        let col = colour(set);
        let s = section(set, o, n, Some(&col), true);
        assert!((s.surface.area() - area).abs() < 1e-4 * area, "area {} vs {area}", s.surface.area());
        let nn = unit(n);
        for (p, v) in s.surface.prim.positions.iter().zip(&s.surface.values) {
            let p = p.map(|x| x as f64);
            assert!(dot(sub(p, o), nn).abs() < 1e-5, "{p:?} off the plane");
            assert!((v - linear(p)).abs() < 1e-5, "{p:?}: {v} vs {}", linear(p));
        }
        // the triangles face along the normal
        let pp = &s.surface.prim.positions;
        for t in s.surface.prim.indices.as_chunks::<3>().0 {
            let q = |i: u32| pp[i as usize].map(|x| x as f64);
            let c = cross(sub(q(t[1]), q(t[0])), sub(q(t[2]), q(t[0])));
            assert!(dot(c, nn) >= -1e-9, "a triangle faces backwards");
        }
        assert!(s.cells > 0 && s.edges.strips.len() > 1);
        // one connected surface: far fewer vertices than three per triangle
        assert!(s.surface.prim.positions.len() * 3 < s.surface.prim.indices.len() * 2, "vertices are not shared");
    }

    #[test]
    fn a_lattice_section_has_the_box_cross_section_and_exact_values() {
        let set = lattice_set([10, 8, 6], [0.0; 3], 0.1, linear, |_| [0.0; 3]);
        // axis-aligned, through cell centres and exactly on cell faces
        check_cut(&set, [0.5, 0.4, 0.33], [0.0, 0.0, 1.0], 1.0 * 0.8);
        check_cut(&set, [0.5, 0.4, 0.3], [0.0, 0.0, 1.0], 1.0 * 0.8);
        check_cut(&set, [0.45, 0.4, 0.3], [-1.0, 0.0, 0.0], 0.8 * 0.6);
        // oblique: across the whole box, through the y = 0.4 line, tilted 30° about it
        let n = [0.0, (30f64).to_radians().cos(), (30f64).to_radians().sin()];
        let area = 1.0 * 0.6 / (30f64).to_radians().cos();
        check_cut(&set, [0.5, 0.4, 0.3], n, area);
    }

    #[test]
    fn a_poly_section_has_the_box_cross_section_and_exact_values() {
        let set = poly_set([9, 7, 6], [0.0; 3], [1.0, 0.8, 0.6], 0.3, linear, |_| [0.0; 3]);
        check_cut(&set, [0.5, 0.4, 0.33], [0.0, 0.0, 1.0], 1.0 * 0.8);
        check_cut(&set, [0.45, 0.4, 0.3], [-1.0, 0.0, 0.0], 0.8 * 0.6);
        let n = [0.0, (30f64).to_radians().cos(), (30f64).to_radians().sin()];
        check_cut(&set, [0.5, 0.4, 0.3], n, 1.0 * 0.6 / (30f64).to_radians().cos());
    }

    #[test]
    fn a_plane_on_the_domain_boundary_still_cuts() {
        let set = lattice_set([4, 4, 4], [0.0; 3], 0.25, linear, |_| [0.0; 3]);
        for z in [0.0, 1.0] {
            let s = section(&set, [0.5, 0.5, z], [0.0, 0.0, 1.0], None, false);
            assert!((s.surface.area() - 1.0).abs() < 1e-6, "z = {z}: {}", s.surface.area());
        }
        let poly = poly_set([4, 4, 4], [0.0; 3], [1.0; 3], 0.2, linear, |_| [0.0; 3]);
        let s = section(&poly, [0.5, 0.5, 0.0], [0.0, 0.0, 1.0], None, false);
        assert!((s.surface.area() - 1.0).abs() < 1e-6, "{}", s.surface.area());
        // and a plane beside the box misses it
        assert_eq!(section(&set, [0.5, 0.5, 2.0], [0.0, 0.0, 1.0], None, false).surface.triangles(), 0);
    }

    #[test]
    fn cells_that_are_not_drawn_leave_a_hole() {
        let mut set = lattice_set([4, 4, 1], [0.0; 3], 0.25, linear, |_| [0.0; 3]);
        Arc::make_mut(&mut set.zones[0].mask)[5] = CellType::Solid;
        let s = section(&set, [0.5, 0.5, 0.1], [0.0, 0.0, 1.0], Some(&colour(&set)), false);
        assert!((s.surface.area() - 15.0 / 16.0).abs() < 1e-6);
        assert_eq!(s.cells, 15);
    }

    #[test]
    fn the_skin_of_a_solid_is_cut_too_when_asked_but_not_its_inside() {
        let mut set = lattice_set([6, 6, 1], [0.0; 3], 0.25, linear, |_| [0.0; 3]);
        // a 4 by 4 block of solid cells in the middle of a 6 by 6 lattice
        for j in 1..5 {
            for i in 1..5 {
                Arc::make_mut(&mut set.zones[0].mask)[i + 6 * j] = CellType::Solid;
            }
        }
        let col = colour(&set);
        let plain = section_with(&set, [0.75, 0.75, 0.1], [0.0, 0.0, 1.0], Some(&col), false, false);
        assert_eq!(plain.cells, 20, "only the ring of flow cells");
        let skin = section_with(&set, [0.75, 0.75, 0.1], [0.0, 0.0, 1.0], Some(&col), false, true);
        // the ring of solid cells next to the flow is cut as well, the 2 by 2 inside is not
        assert_eq!(skin.cells, 32);
        // the numbers of the flow cells do not change
        assert!(skin.surface.area() > plain.surface.area());
    }

    #[test]
    fn several_zones_and_moved_zones() {
        let mut set = lattice_set([4, 4, 4], [0.0; 3], 0.25, linear, |_| [0.0; 3]);
        let mut other = set.zones[0].clone();
        // a second copy, turned 90° about z and moved up by 5
        other.transform = fluidcraft_case::motion::Transform { rotation: fluidcraft_case::motion::quat_axis_angle([0.0, 0.0, 1.0], 1.0), translation: [0.0, 0.0, 5.0] };
        set.zones.push(other);
        let s = section(&set, [0.0, 0.0, 5.5], [0.0, 0.0, 1.0], None, false);
        // only the moved zone reaches z = 5.5
        assert!((s.surface.area() - 1.0).abs() < 1e-6, "{}", s.surface.area());
        assert!(s.surface.prim.positions.iter().all(|p| (p[2] - 5.5).abs() < 1e-5));
        let pp = &s.surface.prim.positions;
        let lo = pp.iter().map(|p| p[0].min(p[1])).fold(f32::INFINITY, f32::min);
        assert!(lo < -0.5, "turned: some x or y negative ({lo})");
        let _ = norm([0.0; 3]);
    }
}
