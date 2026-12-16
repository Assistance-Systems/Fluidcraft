// SPDX-License-Identifier: AGPL-3.0-or-later
//! Isosurfaces: where a field has one value ("Isosurface" in STAR-CCM+, "Iso-surface" in
//! Fluent), e.g. Q-criterion for vortices or water fraction 0.5 for the water surface.
//!
//! Marching tetrahedra on the corner values of [`crate::interp`]: a lattice cell is split into
//! six tetrahedra around its main diagonal (the same diagonal in every cell, so neighbours meet
//! face to face); a polyhedral cell into the tetrahedra of [`crate::section`] (cell centre, face
//! centre, two points of a face edge). Vertices on shared edges are one vertex, so the surface is
//! connected and gets smooth normals: the area-weighted mean of the triangles around each vertex.
//! Triangles and normals face toward lower values of the field: out of a vortex core, up out of
//! the water.

use crate::data::{FieldSet, Zone, ZoneMesh};
use crate::geom::{cell_key, cube_corner, face_key, march_tet, orient_toward, point_key, snap, sub, weld, EdgeCut, Frame, Lattice, Piece, Valued, Welded, KUHN, V3};
use crate::interp;
use crate::prim::TriSurface;
use fluidcraft_mesh::PolyMesh;
use rayon::prelude::*;

/// The isosurface `value` of a field given per zone as cell values (None for a zone without it),
/// coloured by `colour` (per zone, like `field`; no `colour`: one colour).
pub fn isosurface(set: &FieldSet, field: &[Option<Vec<f64>>], value: f64, colour: Option<&[Option<Vec<f64>>]>) -> Valued<TriSurface> {
    let mut out = Valued::<TriSurface>::default();
    if !value.is_finite() {
        return out;
    }
    for (zi, zone) in set.zones.iter().enumerate() {
        let Some(f) = field.get(zi).and_then(|v| v.as_deref()).filter(|v| v.len() == zone.n_cells()) else { continue };
        // values within round-off of the iso value are on it
        let tol = 1e-12 * f.iter().filter(|x| x.is_finite()).fold(value.abs(), |m, x| m.max(x.abs()));
        let col = colour.and_then(|c| c.get(zi)).and_then(|v| v.as_deref()).filter(|v| v.len() == zone.n_cells());
        let w = match &zone.mesh {
            ZoneMesh::Lattice { dims, origin, spacing } => iso_lattice(zone, &Lattice { dims: *dims, origin: *origin, h: *spacing }, f, value, tol, col),
            ZoneMesh::Poly(mesh) => iso_poly(zone, mesh, f, value, tol, col),
        };
        out.append(Valued::from_welded(&w, &Frame::new(&zone.transform), true, colour.is_some()));
    }
    out
}

/// The surface where `level` (a function of the global position, e.g. a signed distance) is
/// zero, cut out of the drawn cells of every zone, coloured by `colour` as in [`isosurface`].
/// Triangles face toward lower values. The level is evaluated at the mesh's own corners, so the
/// surface follows the mesh's resolution and ends where the flow does.
pub fn implicit(set: &FieldSet, level: &(dyn Fn(V3) -> f64 + Sync), colour: Option<&[Option<Vec<f64>>]>) -> Valued<TriSurface> {
    let mut out = Valued::<TriSurface>::default();
    for (zi, zone) in set.zones.iter().enumerate() {
        let frame = Frame::new(&zone.transform);
        let col = colour.and_then(|c| c.get(zi)).and_then(|v| v.as_deref()).filter(|v| v.len() == zone.n_cells());
        let at = |p: V3| level(frame.to_global(p));
        let w = match &zone.mesh {
            ZoneMesh::Lattice { dims, origin, spacing } => {
                let lat = Lattice { dims: *dims, origin: *origin, h: *spacing };
                let tol = 1e-9 * lat.h;
                let levels: Vec<f64> = (0..lat.n_nodes())
                    .into_par_iter()
                    .map(|n| {
                        let [i, j, k] = lat.node_ijk(n);
                        snap(at(lat.node_pos(i, j, k)), tol)
                    })
                    .collect();
                march_lattice(zone, &lat, &levels, col)
            }
            ZoneMesh::Poly(mesh) => {
                let (lo, hi) = zone.mesh.bounds();
                let tol = 1e-12 * (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max);
                let lp: Vec<f64> = mesh.points().par_iter().map(|p| snap(at(*p), tol)).collect();
                let lf: Vec<f64> = mesh.face_centres().par_iter().map(|p| snap(at(*p), tol)).collect();
                let lc: Vec<f64> = mesh.cell_centres().par_iter().map(|p| snap(at(*p), tol)).collect();
                march_poly(zone, mesh, &lc, &lf, &lp, col)
            }
        };
        out.append(Valued::from_welded(&w, &frame, true, colour.is_some()));
    }
    out
}

/// Smooth the shape of a surface with `rounds` rounds of Taubin smoothing: each vertex moves
/// toward the mean of its neighbours (factor 0.5) and then a little back out (-0.53), so the
/// staircase from the mesh goes but the shape does not shrink. Vertices on an open edge (where
/// the surface meets a wall or the domain's end) stay put. Values stay on their vertices; normals
/// are recomputed from the new shape.
pub fn smooth_geometry(s: &mut Valued<TriSurface>, rounds: u32) {
    let n = s.prim.positions.len();
    if rounds == 0 || n == 0 {
        return;
    }
    let mut nbrs: Vec<Vec<u32>> = vec![vec![]; n];
    let mut edge_count: std::collections::HashMap<(u32, u32), u32> = std::collections::HashMap::new();
    for t in s.prim.indices.chunks_exact(3) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *edge_count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            nbrs[a as usize].push(b);
            nbrs[b as usize].push(a);
        }
    }
    let mut fixed = vec![false; n];
    for (&(a, b), &c) in &edge_count {
        if c == 1 {
            fixed[a as usize] = true;
            fixed[b as usize] = true;
        }
    }
    for v in &mut nbrs {
        v.sort_unstable();
        v.dedup();
    }
    let mut pos = s.prim.positions.clone();
    let mut next = pos.clone();
    for _ in 0..rounds {
        for factor in [0.5f32, -0.53] {
            for i in 0..n {
                if fixed[i] || nbrs[i].is_empty() {
                    next[i] = pos[i];
                    continue;
                }
                let mut m = [0.0f32; 3];
                for &j in &nbrs[i] {
                    for k in 0..3 {
                        m[k] += pos[j as usize][k];
                    }
                }
                let c = nbrs[i].len() as f32;
                for k in 0..3 {
                    next[i][k] = pos[i][k] + factor * (m[k] / c - pos[i][k]);
                }
            }
            std::mem::swap(&mut pos, &mut next);
        }
    }
    s.prim.normals = crate::model::smooth_normals(&pos, &s.prim.indices);
    // triangles are wound toward lower values, so the normals keep that sense
    s.prim.positions = pos;
}

/// Orient a triangle of tetrahedron corners `p4` with levels `d4` toward its lower corners.
#[inline]
fn orient_down(ids: &mut [u32; 3], t: &[EdgeCut; 3], p4: &[V3; 4], d4: &[f64; 4]) {
    let Some(low) = (0..4).find(|&i| d4[i] < 0.0) else { return };
    let tri = t.map(|e| e.point(p4));
    let c = [0, 1, 2].map(|k| (tri[0][k] + tri[1][k] + tri[2][k]) / 3.0);
    orient_toward(ids, tri, sub(p4[low], c));
}

fn iso_lattice(zone: &Zone, lat: &Lattice, f: &[f64], iso: f64, tol: f64, colour: Option<&[f64]>) -> Welded {
    let nodes = interp::lattice_node_values(&zone.mask, lat, f.as_chunks::<1>().0, None);
    let levels: Vec<f64> = nodes.par_iter().map(|v| snap(v[0] - iso, tol)).collect();
    march_lattice(zone, lat, &levels, colour)
}

/// Marching tetrahedra through the drawn cells of a lattice, on `levels` at its nodes.
fn march_lattice(zone: &Zone, lat: &Lattice, levels: &[f64], colour: Option<&[f64]>) -> Welded {
    let cnodes = colour.map(|c| interp::lattice_node_values(&zone.mask, lat, c.as_chunks::<1>().0, None));
    let d = lat.dims;
    let pieces: Vec<Piece<u64>> = (0..d[2])
        .into_par_iter()
        .map(|k| {
            let mut piece = Piece::default();
            let mut tris = vec![];
            for j in 0..d[1] {
                for i in 0..d[0] {
                    if !zone.drawn(lat.cell(i, j, k)) {
                        continue;
                    }
                    let mut node = [0usize; 8];
                    let mut val = [0.0; 8];
                    let mut up = 0;
                    for b in 0..8 {
                        let o = cube_corner(b);
                        node[b] = lat.node(i + o[0], j + o[1], k + o[2]);
                        val[b] = levels[node[b]];
                        up += (val[b] >= 0.0) as usize;
                    }
                    if up == 0 || up == 8 || val.iter().any(|v| v.is_nan()) {
                        continue;
                    }
                    let pos: [V3; 8] = std::array::from_fn(|b| {
                        let o = cube_corner(b);
                        lat.node_pos(i + o[0], j + o[1], k + o[2])
                    });
                    let cval: [f64; 8] = std::array::from_fn(|b| cnodes.as_ref().map_or(f64::NAN, |c| c[node[b]][0]));
                    for tet in &KUHN {
                        let d4 = tet.map(|b| val[b]);
                        let ups = d4.iter().filter(|x| **x >= 0.0).count();
                        if ups == 0 || ups == 4 {
                            continue;
                        }
                        let p4 = tet.map(|b| pos[b]);
                        let v4 = tet.map(|b| cval[b]);
                        // a Kuhn edge runs from a corner to one whose bits include its own: key it
                        // by the lower node and the direction bits
                        let key = |e: &EdgeCut| {
                            let (ca, cb) = (tet[e.a as usize], tet[e.b as usize]);
                            let (lo, hi) = if ca <= cb { (ca, cb) } else { (cb, ca) };
                            node[lo] as u64 * 8 + (lo ^ hi) as u64
                        };
                        tris.clear();
                        march_tet(&d4, &mut tris);
                        for t in &tris {
                            let mut ids = t.map(|e| piece.vertex(key(&e), || (e.point(&p4), e.value(&v4))));
                            orient_down(&mut ids, t, &p4, &d4);
                            piece.tri(ids);
                        }
                    }
                }
            }
            piece
        })
        .collect();
    weld(pieces)
}

fn iso_poly(zone: &Zone, mesh: &std::sync::Arc<PolyMesh>, f: &[f64], iso: f64, tol: f64, colour: Option<&[f64]>) -> Welded {
    let k = interp::corners(zone, f.as_chunks::<1>().0, None, None, true);
    let lp: Vec<f64> = k.points.par_iter().map(|v| snap(v[0] - iso, tol)).collect();
    let lf: Vec<f64> = k.faces.par_iter().map(|v| snap(v[0] - iso, tol)).collect();
    let lc: Vec<f64> = f.par_iter().map(|v| snap(v - iso, tol)).collect();
    march_poly(zone, mesh, &lc, &lf, &lp, colour)
}

/// Marching tetrahedra through the drawn cells of a polyhedral mesh, on levels at the cell
/// centres `lc`, face centres `lf` and points `lp`.
fn march_poly(zone: &Zone, mesh: &std::sync::Arc<PolyMesh>, lc: &[f64], lf: &[f64], lp: &[f64], colour: Option<&[f64]>) -> Welded {
    let kc = colour.map(|c| interp::corners(zone, c.as_chunks::<1>().0, None, None, true));
    let (pts, fc, cc) = (mesh.points(), mesh.face_centres(), mesh.cell_centres());
    let n = mesh.n_cells();
    let chunk = (n / (4 * rayon::current_num_threads())).max(256);
    let pieces: Vec<Piece<(u64, u64)>> = (0..n.div_ceil(chunk))
        .into_par_iter()
        .map(|ch| {
            let mut piece = Piece::default();
            let mut tris = vec![];
            for c in ch * chunk..((ch + 1) * chunk).min(n) {
                let dc = lc[c];
                if !zone.drawn(c) || dc.is_nan() {
                    continue;
                }
                // quick test: does the level change sign over the cell's corners?
                let (mut up, mut down) = (dc >= 0.0, dc < 0.0);
                for &fa in mesh.cell_faces(c) {
                    let df = lf[fa];
                    up |= df >= 0.0;
                    down |= df < 0.0;
                    for &p in mesh.face(fa) {
                        let dp = lp[p];
                        up |= dp >= 0.0;
                        down |= dp < 0.0;
                    }
                }
                if !(up && down) {
                    continue;
                }
                let vc = colour.map_or(f64::NAN, |v| v[c]);
                for &fa in mesh.cell_faces(c) {
                    let face = mesh.face(fa);
                    let df = lf[fa];
                    for i in 0..face.len() {
                        let (pa, pb) = (face[i], face[(i + 1) % face.len()]);
                        let d4 = [dc, df, lp[pa], lp[pb]];
                        if d4.iter().any(|x| x.is_nan()) {
                            continue;
                        }
                        let ups = d4.iter().filter(|x| **x >= 0.0).count();
                        if ups == 0 || ups == 4 {
                            continue;
                        }
                        let keys = [cell_key(c), face_key(fa), point_key(pa), point_key(pb)];
                        let p4 = [cc[c], fc[fa], pts[pa], pts[pb]];
                        let v4 = match &kc {
                            Some(q) => [vc, q.faces[fa][0], q.points[pa][0], q.points[pb][0]],
                            None => [f64::NAN; 4],
                        };
                        tris.clear();
                        march_tet(&d4, &mut tris);
                        for t in &tris {
                            let mut ids = t.map(|e| piece.vertex(e.key(&keys), || (e.point(&p4), e.value(&v4))));
                            orient_down(&mut ids, t, &p4, &d4);
                            piece.tri(ids);
                        }
                    }
                }
            }
            piece
        })
        .collect();
    weld(pieces)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{dot, norm, unit};
    use crate::interp::tests::{lattice_set, poly_set};
    use std::f64::consts::PI;

    fn per_zone(set: &FieldSet) -> Vec<Option<Vec<f64>>> {
        set.zones.iter().map(|z| z.field("f").map(|f| f.values.to_vec())).collect()
    }

    #[test]
    fn the_isosurface_of_a_linear_field_is_its_plane() {
        // f = x + 2y: the surface f = 0.8 is the plane x + 2y = 0.8 across the box
        let f = |x: V3| x[0] + 2.0 * x[1];
        let n = unit([1.0, 2.0, 0.0]);
        for set in [lattice_set([10, 8, 4], [0.0; 3], 0.1, f, |_| [0.0; 3]), poly_set([10, 8, 4], [0.0; 3], [1.0, 0.8, 0.4], 0.3, f, |_| [0.0; 3])] {
            let s = isosurface(&set, &per_zone(&set), 0.8, Some(&per_zone(&set)));
            assert!(s.triangles() > 0);
            for (p, v) in s.prim.positions.iter().zip(&s.values) {
                let p = p.map(|x| x as f64);
                assert!((f(p) - 0.8).abs() < 1e-5, "{p:?} is not on the plane");
                assert!((v - 0.8).abs() < 1e-9, "coloured by itself: {v}");
            }
            // the plane runs from (0.8, 0, z) to (0, 0.4, z): length √(0.8² + 0.4²), height 0.4
            let area = (0.8f64 * 0.8 + 0.4 * 0.4).sqrt() * 0.4;
            assert!((s.area() - area).abs() < 1e-4 * area, "{} vs {area}", s.area());
            // normals face toward lower values
            for nv in &s.prim.normals {
                let nv = nv.map(|x| x as f64);
                assert!((dot(nv, n) + 1.0).abs() < 1e-4, "{nv:?}");
            }
        }
    }

    #[test]
    fn a_sphere_isosurface_has_the_sphere_area() {
        let c = [0.5, 0.5, 0.5];
        let r = 0.3;
        let dist = move |x: V3| norm(sub(x, c));
        let lat = lattice_set([40, 40, 40], [0.0; 3], 1.0 / 40.0, dist, |_| [0.0; 3]);
        let poly = poly_set([24, 24, 24], [0.0; 3], [1.0; 3], 0.2, dist, |_| [0.0; 3]);
        for (set, name) in [(lat, "lattice"), (poly, "poly")] {
            let s = isosurface(&set, &per_zone(&set), r, None);
            let exact = 4.0 * PI * r * r;
            let err = (s.area() - exact).abs() / exact;
            eprintln!("{name}: sphere area error {:.3} %", 100.0 * err);
            assert!(err < 0.02, "{name}: area {} vs {exact} ({:.2} %)", s.area(), 100.0 * err);
            // closed: every edge is shared by two triangles
            let mut edges = std::collections::HashMap::new();
            for t in s.prim.indices.as_chunks::<3>().0 {
                for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                }
            }
            assert!(edges.values().all(|n| *n == 2), "{name}: the surface has holes");
            // normals point toward lower values: inwards
            for (p, nv) in s.prim.positions.iter().zip(&s.prim.normals) {
                let p = p.map(|x| x as f64);
                assert!(dot(nv.map(|x| x as f64), sub(c, p)) > 0.0, "{name}");
            }
        }
    }

    #[test]
    fn smoothing_the_geometry_keeps_the_sphere_size_and_rounds_it() {
        let c = [0.5, 0.5, 0.5];
        let r = 0.3;
        let lat = lattice_set([20, 20, 20], [0.0; 3], 1.0 / 20.0, move |x: V3| norm(sub(x, c)), |_| [0.0; 3]);
        let mut s = isosurface(&lat, &per_zone(&lat), r, None);
        let dev = |s: &Valued<TriSurface>| {
            s.prim.positions.iter().map(|p| (norm(sub(p.map(|x| x as f64), c)) - r).abs()).fold(0.0, f64::max)
        };
        let (before, area0) = (dev(&s), s.area());
        smooth_geometry(&mut s, 5);
        let area1 = s.area();
        assert!((area1 - area0).abs() / area0 < 0.03, "shrank: {area0} -> {area1}");
        assert!(dev(&s) <= before * 1.01);
        for (p, nv) in s.prim.positions.iter().zip(&s.prim.normals) {
            assert!(dot(nv.map(|x| x as f64), sub(c, p.map(|x| x as f64))) > 0.0);
        }
    }

    #[test]
    fn no_surface_when_the_value_is_out_of_range() {
        let set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |x| x[0], |_| [0.0; 3]);
        assert_eq!(isosurface(&set, &per_zone(&set), 5.0, None).triangles(), 0);
        assert_eq!(isosurface(&set, &[None], 0.5, None).triangles(), 0);
    }
}
