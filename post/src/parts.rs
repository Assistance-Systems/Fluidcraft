// SPDX-License-Identifier: AGPL-3.0-or-later
//! Derived parts: shapes made once and used by any displayer ("Derived parts" in STAR-CCM+,
//! "Surfaces" in Fluent). A scene names one where it names a boundary: scalars are drawn on
//! it, arrows put on it, streamlines seeded from it or traced along it.
//!
//! | Part | How it is made |
//! |---|---|
//! | Plane | [`crate::section`] |
//! | Isosurface, threshold | [`crate::iso`], [`crate::threshold`] |
//! | Sphere, box, cylinder | the zero level of a signed distance, cut cell by cell out of the mesh ([`crate::iso::implicit`]): it follows the mesh's resolution and ends where the flow ends |
//! | Surface from a file | its own triangles, split to about the cell size, kept where they lie in the flow, coloured by the values at their corners |
//! | Line | points along it; the runs in the flow are drawn as lines |
//! | Point | a small cross |
//!
//! Signed distances are negative inside the shape. The cut surfaces face outward.

use crate::data::FieldSet;
use crate::geom::{add, cross, dot, f32s, norm, perpendicular, scale, sub, unit, Frame, Valued, V3};
use crate::interp::Sampler;
use crate::prim::{LineSet, TriSurface};
use crate::scene::Geometry;
use crate::surface::BoundaryFace;
use fluidcraft_case::scene::PartShape;
use rayon::prelude::*;

/// Points along a line probe when none are set.
pub const LINE_POINTS: u32 = 200;

/// Most triangles a surface from a file is split into.
const MAX_TRIANGLES: usize = 2_000_000;

/// The signed distance of a closed shape (sphere, box, cylinder): negative inside, positive
/// outside, zero on its surface. None for other parts and for shapes with no size.
pub fn signed_distance(shape: &PartShape) -> Option<Box<dyn Fn(V3) -> f64 + Sync>> {
    match *shape {
        PartShape::Sphere { centre, radius } if radius > 0.0 => Some(Box::new(move |p| norm(sub(p, centre)) - radius)),
        PartShape::Cuboid { min, max } => {
            let c = [0, 1, 2].map(|a| 0.5 * (min[a] + max[a]));
            let h = [0, 1, 2].map(|a| 0.5 * (max[a] - min[a]).abs());
            if h.iter().any(|x| *x <= 0.0) {
                return None;
            }
            Some(Box::new(move |p| {
                let q = [0, 1, 2].map(|a| (p[a] - c[a]).abs() - h[a]);
                let outside = norm(q.map(|x| x.max(0.0)));
                outside + q[0].max(q[1]).max(q[2]).min(0.0)
            }))
        }
        PartShape::TurnedBox { centre, size, turn } => {
            let half = size.map(|s| 0.5 * s);
            let level = signed_distance(&PartShape::Cuboid { min: half.map(|h| -h), max: half })?;
            Some(Box::new(move |p| level(turned_back(sub(p, centre), turn))))
        }
        PartShape::Cylinder { from, to, radius } => {
            let axis = sub(to, from);
            let len = norm(axis);
            if len <= 0.0 || radius <= 0.0 {
                return None;
            }
            let u = scale(axis, 1.0 / len);
            Some(Box::new(move |p| {
                let r = sub(p, from);
                let t = dot(r, u);
                let radial = norm(sub(r, scale(u, t))) - radius;
                let along = (t - 0.5 * len).abs() - 0.5 * len;
                let outside = (radial.max(0.0).powi(2) + along.max(0.0).powi(2)).sqrt();
                outside + radial.max(along).min(0.0)
            }))
        }
        _ => None,
    }
}

/// The direction `v` along the sides of a box turned `turn` degrees about the vertical.
pub(crate) fn turned_back(v: V3, turn: f64) -> V3 {
    fluidcraft_case::setup::turned_by(v, -turn)
}

/// The points of a line probe, both ends included (`points` 0: [`LINE_POINTS`]).
pub fn line_points(from: V3, to: V3, points: u32) -> Vec<V3> {
    let n = if points == 0 { LINE_POINTS } else { points.max(2) } as usize;
    (0..n).map(|i| add(from, scale(sub(to, from), i as f64 / (n - 1) as f64))).collect()
}

/// Finds which points lie in the flow (in a drawn cell of some zone).
pub fn locator(set: &FieldSet) -> Sampler<1> {
    let zeros: Vec<Option<Vec<f64>>> = set.zones.iter().map(|z| Some(vec![0.0; z.n_cells()])).collect();
    Sampler::from_cells(set, &zeros)
}

/// A line through `pts`: the runs of points in the flow, coloured by `colour` at each point.
pub fn polyline(set: &FieldSet, pts: &[V3], colour: Option<&Sampler<1>>) -> Valued<LineSet> {
    let inside = locator(set);
    let mut out = Valued::<LineSet>::default();
    let mut run: Vec<V3> = vec![];
    let mut vals: Vec<f64> = vec![];
    let mut hint = None;
    let flush = |run: &mut Vec<V3>, vals: &mut Vec<f64>, out: &mut Valued<LineSet>| {
        out.push(run, colour.map(|_| vals.as_slice()));
        run.clear();
        vals.clear();
    };
    for p in pts {
        hint = inside.locate(*p, hint);
        if hint.is_some() {
            run.push(*p);
            vals.push(colour.and_then(|c| c.at(*p)).map_or(f64::NAN, |v| v[0]));
        } else {
            flush(&mut run, &mut vals, &mut out);
        }
    }
    flush(&mut run, &mut vals, &mut out);
    out
}

/// A small cross marking point `p`, `size` across, coloured by the value at the point.
pub fn marker(p: V3, size: f64, colour: Option<&Sampler<1>>) -> Valued<LineSet> {
    let mut out = Valued::<LineSet>::default();
    let v = colour.map(|c| c.at(p).map_or(f64::NAN, |v| v[0]));
    for a in 0..3 {
        let mut d = [0.0; 3];
        d[a] = 0.5 * size;
        let vals = v.map(|v| [v, v]);
        out.push(&[sub(p, d), add(p, d)], vals.as_ref().map(|x| x.as_slice()));
    }
    out
}

/// A typical cell size of the solution: the side of a cube with the mean cell volume.
pub fn typical_cell(set: &FieldSet) -> f64 {
    let (mut vol, mut n) = (0.0, 0usize);
    for z in &set.zones {
        let (a, b) = z.mesh.bounds();
        vol += (0..3).map(|k| (b[k] - a[k]).abs().max(1e-30)).product::<f64>();
        n += z.n_cells();
    }
    if n == 0 {
        return 0.0;
    }
    (vol / n as f64).cbrt()
}

/// A surface given by triangles (a surface from a file), split so no edge is much longer than
/// a cell, with the triangles whose corners all lie in the flow kept and coloured by `colour`
/// at their corners.
pub fn triangles_in_flow(set: &FieldSet, g: &Geometry, colour: Option<&Sampler<1>>) -> Valued<TriSurface> {
    let frame = Frame::new(&g.transform);
    let tris: Vec<[V3; 3]> = g.triangles.iter().map(|t| t.map(|p| frame.to_global(p.map(|x| x as f64)))).collect();
    let mut h = typical_cell(set);
    // split no finer than MAX_TRIANGLES allows
    let area: f64 = tris.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum();
    if h > 0.0 && area / (0.5 * h * h) > MAX_TRIANGLES as f64 {
        h = (2.0 * area / MAX_TRIANGLES as f64).sqrt();
    }
    let inside = locator(set);
    let pieces: Vec<(Vec<V3>, Vec<f64>, Vec<V3>)> = tris
        .par_iter()
        .map(|t| {
            let longest = (0..3).map(|i| norm(sub(t[(i + 1) % 3], t[i]))).fold(0.0, f64::max);
            let n = if h > 0.0 { (longest / h).ceil().clamp(1.0, 256.0) as usize } else { 1 };
            let nrm = unit(cross(sub(t[1], t[0]), sub(t[2], t[0])));
            let at = |i: usize, j: usize| add(t[0], add(scale(sub(t[1], t[0]), i as f64 / n as f64), scale(sub(t[2], t[0]), j as f64 / n as f64)));
            let mut pos = vec![];
            let mut val = vec![];
            let mut nor = vec![];
            let mut push = |a: V3, b: V3, c: V3| {
                let ok = [a, b, c].iter().all(|p| inside.at(*p).is_some());
                if ok {
                    for p in [a, b, c] {
                        pos.push(p);
                        val.push(colour.and_then(|s| s.at(p)).map_or(f64::NAN, |v| v[0]));
                        nor.push(nrm);
                    }
                }
            };
            for i in 0..n {
                for j in 0..n - i {
                    push(at(i, j), at(i + 1, j), at(i, j + 1));
                    if i + j + 1 < n {
                        push(at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
                    }
                }
            }
            (pos, val, nor)
        })
        .collect();
    let mut out = Valued::<TriSurface>::default();
    for (pos, val, nor) in pieces {
        let base = out.prim.positions.len() as u32;
        out.prim.indices.extend((0..pos.len() as u32).map(|i| base + i));
        out.prim.positions.extend(pos.into_iter().map(f32s));
        out.prim.normals.extend(nor.into_iter().map(f32s));
        if colour.is_some() {
            out.values.extend(val);
        }
    }
    out
}

/// Most points a sample grid takes along one side.
pub const MAX_GRID: u32 = 2000;

/// A finite rectangle sampled on an even grid ("Presentation grid"): corner `origin`, sides `u`
/// and `v`, `res` points along each (at least 2). The squares whose four corners lie in the flow
/// are drawn, each as two triangles, coloured by `colour` at the grid points.
pub fn grid_in_flow(set: &FieldSet, origin: V3, u: V3, v: V3, res: [u32; 2], colour: Option<&Sampler<1>>) -> Valued<TriSurface> {
    let [nu, nv] = res.map(|n| n.clamp(2, MAX_GRID) as usize);
    let nrm = unit(cross(u, v));
    let mut out = Valued::<TriSurface>::default();
    if nrm == [0.0; 3] {
        return out;
    }
    let inside = locator(set);
    let at = |i: usize, j: usize| add(origin, add(scale(u, i as f64 / (nu - 1) as f64), scale(v, j as f64 / (nv - 1) as f64)));
    let pts: Vec<(V3, bool, f64)> = (0..nu * nv)
        .into_par_iter()
        .map(|k| {
            let p = at(k % nu, k / nu);
            let ok = inside.at(p).is_some();
            let val = if ok { colour.and_then(|s| s.at(p)).map_or(f64::NAN, |x| x[0]) } else { f64::NAN };
            (p, ok, val)
        })
        .collect();
    // keep the points used by a square in the flow, numbered as they are kept
    let id = |i: usize, j: usize| j * nu + i;
    let mut keep = vec![u32::MAX; nu * nv];
    for j in 0..nv - 1 {
        for i in 0..nu - 1 {
            let q = [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)];
            if !q.iter().all(|k| pts[*k].1) {
                continue;
            }
            for k in q {
                if keep[k] == u32::MAX {
                    keep[k] = out.prim.positions.len() as u32;
                    out.prim.positions.push(f32s(pts[k].0));
                    out.prim.normals.push(f32s(nrm));
                    if colour.is_some() {
                        out.values.push(pts[k].2);
                    }
                }
            }
            let [a, b, c, d] = q.map(|k| keep[k]);
            out.prim.indices.extend_from_slice(&[a, b, c, a, c, d]);
        }
    }
    out
}

/// The triangles of a drawn surface as faces for seeds, arrows and surface streamlines: on the
/// surface itself (no cell size, so nothing is lifted off it).
pub fn faces_of(s: &TriSurface) -> Vec<BoundaryFace> {
    let p = |i: u32| s.positions[i as usize].map(|x| x as f64);
    s.indices
        .as_chunks::<3>()
        .0
        .iter()
        .filter_map(|t| {
            let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
            let n = cross(sub(b, a), sub(c, a));
            let area = 0.5 * norm(n);
            (area > 0.0).then(|| BoundaryFace { corners: vec![a, b, c], centre: scale(add(add(a, b), c), 1.0 / 3.0), normal: unit(n), area, cell_size: 0.0 })
        })
        .collect()
}

/// Points as faces with no area, for arrows along a line or at a point; `along` is the line's
/// direction (the arrow heads face across it).
pub fn point_faces(pts: &[V3], along: V3) -> Vec<BoundaryFace> {
    let n = perpendicular(unit(along));
    pts.iter().map(|p| BoundaryFace { corners: vec![*p], centre: *p, normal: n, area: 0.0, cell_size: 0.0 }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::lattice_set;

    #[test]
    fn signed_distances_are_negative_inside() {
        let s = signed_distance(&PartShape::Sphere { centre: [1.0, 0.0, 0.0], radius: 0.5 }).unwrap();
        assert!((s([1.0, 0.0, 0.0]) + 0.5).abs() < 1e-12 && (s([2.0, 0.0, 0.0]) - 0.5).abs() < 1e-12);
        let b = signed_distance(&PartShape::Cuboid { min: [0.0; 3], max: [2.0, 1.0, 1.0] }).unwrap();
        assert!((b([1.0, 0.5, 0.5]) + 0.5).abs() < 1e-12, "{}", b([1.0, 0.5, 0.5]));
        assert!((b([3.0, 0.5, 0.5]) - 1.0).abs() < 1e-12);
        assert!((b([3.0, 2.0, 0.5]) - 2f64.sqrt()).abs() < 1e-12, "corner distance");
        // the same box turned a third of a right angle about its middle: as far from a point turned with it
        let t = signed_distance(&PartShape::TurnedBox { centre: [4.0, 1.0, 0.5], size: [2.0, 1.0, 1.0], turn: 30.0 }).unwrap();
        for p in [[1.0, 0.5, 0.5], [3.0, 0.5, 0.5], [3.0, 2.0, 0.5], [0.4, -0.3, 1.2]] {
            let d = fluidcraft_case::setup::turned_by(sub(p, [1.0, 0.5, 0.5]), 30.0);
            assert!((t([4.0 + d[0], 1.0 + d[1], 0.5 + d[2]]) - b(p)).abs() < 1e-12, "{p:?}");
        }
        let c = signed_distance(&PartShape::Cylinder { from: [0.0; 3], to: [0.0, 0.0, 2.0], radius: 0.5 }).unwrap();
        assert!((c([0.0, 0.0, 1.0]) + 0.5).abs() < 1e-12);
        assert!((c([1.0, 0.0, 1.0]) - 0.5).abs() < 1e-12);
        assert!((c([0.0, 0.0, 3.0]) - 1.0).abs() < 1e-12);
        assert!((c([0.0, 0.0, 1.9]) + 0.1).abs() < 1e-12, "near an end");
        assert!(signed_distance(&PartShape::Sphere { centre: [0.0; 3], radius: 0.0 }).is_none());
        assert!(signed_distance(&PartShape::Point { at: [0.0; 3] }).is_none());
    }

    #[test]
    fn a_sample_grid_is_cut_to_the_flow_and_carries_values() {
        let set = lattice_set([10, 10, 10], [0.0; 3], 0.1, |x| x[1], |_| [1.0, 0.0, 0.0]);
        let f = crate::interp::Sampler::scalar(&set, &set, &fluidcraft_case::scene::FieldRef::new("f")).unwrap();
        // half of it out of the domain along x
        let g = grid_in_flow(&set, [0.5, 0.0, 0.5], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [21, 11], Some(&f));
        assert!(g.triangles() > 0);
        assert!(g.prim.positions.iter().all(|p| p[0] <= 1.0 + 1e-6));
        assert!(g.area() > 0.3 && g.area() < 0.5 + 1e-6, "area {}", g.area());
        for (p, v) in g.prim.positions.iter().zip(&g.values) {
            assert!((v - p[1] as f64).abs() < 1e-5);
        }
        assert_eq!(grid_in_flow(&set, [0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [5, 5], None).triangles(), 0, "flat grid");
    }

    #[test]
    fn a_line_is_drawn_where_it_runs_in_the_flow() {
        let set = lattice_set([10, 10, 10], [0.0; 3], 0.1, |x| x[0], |_| [1.0, 0.0, 0.0]);
        let f = crate::interp::Sampler::scalar(&set, &set, &fluidcraft_case::scene::FieldRef::new("f")).unwrap();
        let pts = line_points([-0.5, 0.5, 0.5], [1.5, 0.5, 0.5], 41);
        let l = polyline(&set, &pts, Some(&f));
        assert_eq!(l.lines(), 1);
        assert!(l.prim.positions.iter().all(|p| (0.0..=1.0).contains(&p[0])));
        for (p, v) in l.prim.positions.iter().zip(&l.values) {
            assert!((v - p[0] as f64).abs() < 1e-5);
        }
        assert_eq!(line_points([0.0; 3], [1.0; 3], 0).len(), LINE_POINTS as usize);
    }
}
