// SPDX-License-Identifier: AGPL-3.0-or-later
//! Vector arrows ("Vector displayer" with glyphs in STAR-CCM+, "Vectors" in Fluent) on a section
//! plane or on boundary surfaces.
//!
//! On a section the arrows stand on a regular grid in the plane, `spacing` apart (0: about 40
//! across the cut), at the grid points that lie in the flow; on surfaces at face centres, thinned
//! to one per `spacing` (0: about 40 across the surfaces), with the value read half a cell out
//! into the fluid. Each arrow starts at its site and is `scale` × the vector long (0: automatic,
//! so the 95th-percentile arrow is about one spacing long).
//!
//! Arrows are lines: a shaft and two head strokes. The strokes lie in the plane through the shaft
//! that faces the section's normal (on surfaces, the face's normal), so the heads show when the
//! plane is seen face on; a vector along the normal gets them in a fixed plane through it. With
//! `solid`, arrows are also drawn as a cone on a thin shaft (triangles).

use crate::data::FieldSet;
use crate::geom::{add, cross, dot, f32s, norm, perpendicular, plane_basis, scale, sub, unit, Frame, Valued, V3};
use crate::interp::{Location, Sampler};
use crate::prim::{LineSet, TriSurface};
use crate::surface::BoundaryFace;
use rayon::prelude::*;

/// Arrows of a vector field.
#[derive(Clone, Debug, Default)]
pub struct Arrows {
    pub lines: Valued<LineSet>,
    /// Cones on thin shafts, when asked for.
    pub solid: Option<Valued<TriSurface>>,
    /// Arrows drawn (sites with a vector that is not zero).
    pub count: usize,
    /// Distance between sites used, m.
    pub spacing: f64,
    /// Arrow length per unit of the field used.
    pub scale: f64,
}

/// How arrows are drawn: as lines, or also as cones on shafts; the whole vector or only its part
/// across the site's facing direction (in the plane, along the surface); scaled by size or all
/// the same length.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ArrowStyle {
    pub solid: bool,
    pub projected: bool,
    pub uniform: bool,
}

impl From<bool> for ArrowStyle {
    fn from(solid: bool) -> Self {
        ArrowStyle { solid, ..Default::default() }
    }
}

/// Most sites one displayer draws; a finer spacing is widened to this.
const MAX_SITES: f64 = 250_000.0;

/// A place for an arrow: where it starts, where its value is read, and which way the head faces.
struct Site {
    tail: V3,
    sample: V3,
    facing: V3,
    hint: Option<Location>,
}

/// Arrows on the plane through `origin` facing `normal` (global frame).
#[allow(clippy::too_many_arguments)]
pub fn on_section(set: &FieldSet, field: &Sampler<3>, origin: V3, normal: V3, spacing: f64, scale_: f64, colour: Option<&Sampler<1>>, style: impl Into<ArrowStyle>) -> Arrows {
    let n = unit(normal);
    if n == [0.0; 3] {
        return Arrows::default();
    }
    let (u, v) = plane_basis(n);
    // the plane's extent: where it crosses the edges of every zone's box
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for z in &set.zones {
        let f = Frame::new(&z.transform);
        let (a, b) = z.mesh.bounds();
        let corner = |c: usize| f.to_global([if c & 1 == 0 { a[0] } else { b[0] }, if c & 2 == 0 { a[1] } else { b[1] }, if c & 4 == 0 { a[2] } else { b[2] }]);
        for (p, q) in crate::geom::CUBE_EDGES.iter().map(|(p, q, _)| (corner(*p), corner(*q))) {
            let (dp, dq) = (dot(sub(p, origin), n), dot(sub(q, origin), n));
            if (dp >= 0.0) != (dq >= 0.0) || dp == 0.0 {
                let x = if dp == dq { p } else { crate::geom::lerp(p, q, dp / (dp - dq)) };
                let r = sub(x, origin);
                let (s, t) = (dot(r, u), dot(r, v));
                lo = [lo[0].min(s), lo[1].min(t)];
                hi = [hi[0].max(s), hi[1].max(t)];
            }
        }
    }
    if lo[0] > hi[0] {
        return Arrows::default();
    }
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    let mut h = if spacing > 0.0 { spacing } else { extent / 40.0 };
    if h.is_nan() || h <= 0.0 {
        return Arrows::default();
    }
    if ((hi[0] - lo[0]) / h + 1.0) * ((hi[1] - lo[1]) / h + 1.0) > MAX_SITES {
        h = ((hi[0] - lo[0] + h) * (hi[1] - lo[1] + h) / MAX_SITES).sqrt();
    }
    // a grid through the origin, so arrows keep their places when the domain changes
    let (i0, i1) = ((lo[0] / h).ceil() as i64, (hi[0] / h).floor() as i64);
    let (j0, j1) = ((lo[1] / h).ceil() as i64, (hi[1] / h).floor() as i64);
    let grid: Vec<V3> = (j0..=j1).flat_map(|j| (i0..=i1).map(move |i| add(origin, add(scale(u, i as f64 * h), scale(v, j as f64 * h))))).collect();
    let sites: Vec<Site> = grid.into_par_iter().filter_map(|p| field.locate(p, None).map(|at| Site { tail: p, sample: p, facing: n, hint: Some(at) })).collect();
    build(field, &sites, h, scale_, colour, style.into())
}

/// Arrows at the centres of boundary faces, thinned to one per `spacing`.
pub fn on_surfaces(faces: &[BoundaryFace], field: &Sampler<3>, spacing: f64, scale_: f64, colour: Option<&Sampler<1>>, style: impl Into<ArrowStyle>) -> Arrows {
    if faces.is_empty() {
        return Arrows::default();
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for f in faces {
        for k in 0..3 {
            lo[k] = lo[k].min(f.centre[k]);
            hi[k] = hi[k].max(f.centre[k]);
        }
    }
    let extent = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max);
    let mut h = if spacing > 0.0 { spacing } else { extent / 40.0 };
    if h.is_nan() || h <= 0.0 {
        h = faces.iter().map(|f| f.area.sqrt()).fold(0.0, f64::max).max(1e-9);
    }
    // one face per cube of the spacing: the first in each
    let mut taken = crate::geom::FastMap::<[i64; 3], ()>::default();
    let mut picked = vec![];
    for f in faces {
        let key = f.centre.map(|x| (x / h).floor() as i64);
        if taken.insert(key, ()).is_none() {
            picked.push(f);
        }
    }
    let sites: Vec<Site> = picked
        .into_par_iter()
        .filter_map(|f| {
            let sample = add(f.centre, scale(f.normal, 0.5 * f.cell_size));
            field.locate(sample, None).map(|at| Site { tail: f.centre, sample, facing: f.normal, hint: Some(at) })
        })
        .collect();
    build(field, &sites, h, scale_, colour, style.into())
}

fn build(field: &Sampler<3>, sites: &[Site], spacing: f64, scale_: f64, colour: Option<&Sampler<1>>, style: ArrowStyle) -> Arrows {
    let solid = style.solid;
    let vecs: Vec<(V3, f64)> = sites
        .par_iter()
        .map(|s| {
            let at = s.hint.or_else(|| field.locate(s.sample, None));
            let mut v = at.map_or([f64::NAN; 3], |a| field.value(a, s.sample));
            if style.projected {
                let n = unit(s.facing);
                v = sub(v, scale(n, dot(v, n)));
            }
            let c = colour.map_or(f64::NAN, |c| c.locate(s.sample, None).map_or(f64::NAN, |a| c.value(a, s.sample)[0]));
            (v, c)
        })
        .collect();
    let mut mags: Vec<f64> = vecs.iter().map(|(v, _)| norm(*v)).filter(|m| m.is_finite() && *m > 0.0).collect();
    mags.sort_by(f64::total_cmp);
    let k = if scale_ > 0.0 {
        scale_
    } else if mags.is_empty() {
        1.0
    } else {
        spacing / mags[((0.95 * (mags.len() - 1) as f64).round() as usize).min(mags.len() - 1)]
    };
    let mut out = Arrows { spacing, scale: k, ..Default::default() };
    let mut cones = Valued::<TriSurface>::default();
    for (s, (v, c)) in sites.iter().zip(&vecs) {
        let m = norm(*v);
        if !(m.is_finite() && m > 0.0) {
            continue;
        }
        let len = if style.uniform { 0.8 * spacing } else { k * m };
        let d = scale(*v, 1.0 / m);
        let tip = add(s.tail, scale(d, len));
        let mut w = unit(cross(s.facing, d));
        if w == [0.0; 3] {
            w = perpendicular(d);
        }
        let back = sub(tip, scale(d, 0.3 * len));
        let left = add(back, scale(w, 0.15 * len));
        let right = sub(back, scale(w, 0.15 * len));
        let vals = colour.map(|_| [*c; 3]);
        out.lines.push(&[s.tail, tip], vals.as_ref().map(|x| &x[..2]));
        out.lines.push(&[left, tip, right], vals.as_ref().map(|x| &x[..]));
        if solid {
            solid_arrow(&mut cones, s.tail, d, len, colour.map(|_| *c));
        }
        out.count += 1;
    }
    if solid {
        out.solid = Some(cones);
    }
    out
}

/// A cone on a thin six-sided shaft from `tail` along unit `d`, `len` long.
fn solid_arrow(out: &mut Valued<TriSurface>, tail: V3, d: V3, len: f64, value: Option<f64>) {
    let (e1, e2) = plane_basis(d);
    let ring = |centre: V3, r: f64, i: usize, n: usize| {
        let a = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
        let radial = add(scale(e1, a.cos()), scale(e2, a.sin()));
        (add(centre, scale(radial, r)), radial)
    };
    let mut tri = |p: [V3; 3], n: [V3; 3]| {
        let b = out.prim.positions.len() as u32;
        for k in 0..3 {
            out.prim.positions.push(f32s(p[k]));
            out.prim.normals.push(f32s(n[k]));
            if let Some(v) = value {
                out.values.push(v);
            }
        }
        out.prim.indices.extend_from_slice(&[b, b + 1, b + 2]);
    };
    let (rs, rh, lh) = (0.04 * len, 0.12 * len, 0.3 * len);
    let base = add(tail, scale(d, len - lh));
    let tip = add(tail, scale(d, len));
    for i in 0..6 {
        let ((a0, n0), (a1, n1)) = (ring(tail, rs, i, 6), ring(tail, rs, i + 1, 6));
        let ((b0, _), (b1, _)) = (ring(base, rs, i, 6), ring(base, rs, i + 1, 6));
        tri([a0, a1, b1], [n0, n1, n1]);
        tri([a0, b1, b0], [n0, n1, n0]);
    }
    for i in 0..8 {
        let ((c0, r0), (c1, r1)) = (ring(base, rh, i, 8), ring(base, rh, i + 1, 8));
        let side = |r: V3| unit(add(scale(r, lh), scale(d, rh)));
        tri([c0, c1, tip], [side(r0), side(r1), side(scale(add(r0, r1), 0.5))]);
        let back = scale(d, -1.0);
        tri([c1, c0, base], [back, back, back]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::{lattice_set, poly_set};
    use crate::surface::boundary_faces;
    use fluidcraft_case::scene::FieldRef;

    #[test]
    fn projected_and_uniform_arrows() {
        // a flow with a part across the plane z = 0.25 and a size that grows with x
        let set = lattice_set([20, 10, 10], [0.0; 3], 0.05, |x| x[1], |x| [1.0 + x[0], 0.0, 1.0]);
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        let style = ArrowStyle { projected: true, uniform: true, ..Default::default() };
        let a = on_section(&set, &u, [0.5, 0.25, 0.25], [0.0, 0.0, 1.0], 0.1, 0.0, None, style);
        assert!(a.count > 10);
        let p = &a.lines.prim;
        for seg in p.strips.windows(2).step_by(2) {
            let (t, h) = (p.positions[seg[0] as usize], p.positions[seg[1] as usize - 1]);
            assert!((h[2] - t[2]).abs() < 1e-6, "in the plane: {t:?} -> {h:?}");
            let l = ((h[0] - t[0]).powi(2) + (h[1] - t[1]).powi(2)).sqrt();
            assert!((l - 0.08).abs() < 1e-4, "same length: {l}");
        }
        // without projection the arrows leave the plane
        let b = on_section(&set, &u, [0.5, 0.25, 0.25], [0.0, 0.0, 1.0], 0.1, 0.0, None, false);
        let q = &b.lines.prim;
        assert!((q.positions[1][2] - q.positions[0][2]).abs() > 1e-3);
    }

    #[test]
    fn arrows_on_a_section_grid() {
        let lat = lattice_set([20, 10, 10], [0.0; 3], 0.05, |x| x[1], |_| [2.0, 0.0, 0.0]);
        let poly = poly_set([20, 10, 10], [0.0; 3], [1.0, 0.5, 0.5], 0.3, |x| x[1], |_| [2.0, 0.0, 0.0]);
        for set in [lat, poly] {
            let u = Sampler::vector(&set, &set, "Velocity").unwrap();
            let c = Sampler::scalar(&set, &set, &FieldRef::new("f")).unwrap();
            // the mid plane z = 0.25: a 1 × 0.5 cut; spacing 0.1 from the origin (0.5, 0.25): 11 × 5
            let a = on_section(&set, &u, [0.5, 0.25, 0.25], [0.0, 0.0, 1.0], 0.1, 0.0, Some(&c), true);
            assert_eq!(a.count, 11 * 5);
            assert_eq!(a.lines.lines(), 2 * a.count);
            // uniform flow: every arrow one spacing long (automatic scale), along x
            assert!((a.scale - 0.05).abs() < 1e-12);
            let p = &a.lines.prim.positions;
            for s in a.lines.prim.strips.windows(2).step_by(2) {
                let (t, h) = (p[s[0] as usize], p[s[0] as usize + 1]);
                assert!(((h[0] - t[0]) as f64 - 0.1).abs() < 1e-6 && (h[1] - t[1]).abs() < 1e-6 && (h[2] - t[2]).abs() < 1e-6);
            }
            // heads open in the section plane
            assert!(p.iter().all(|q| (q[2] - 0.25).abs() < 1e-6));
            // coloured by y at the site
            for (q, v) in p.iter().zip(&a.lines.values).step_by(5) {
                assert!((v - q[1] as f64).abs() < 1e-5, "{q:?} {v}");
            }
            let cones = a.solid.unwrap();
            assert_eq!(cones.triangles(), a.count * (12 + 16));
            // the automatic spacing: about 40 across the cut
            let b = on_section(&set, &u, [0.5, 0.25, 0.25], [0.0, 0.0, 1.0], 0.0, 0.5, None, false);
            assert!((b.spacing - 1.0 / 40.0).abs() < 1e-12 && (b.scale - 0.5).abs() < 1e-12);
            assert_eq!(b.count, 41 * 21);
        }
    }

    #[test]
    fn arrows_on_surfaces_are_thinned_to_the_spacing() {
        use fluidcraft_mesh::block::BlockMesh;
        use fluidcraft_mesh::PatchKind;
        let mut set = poly_set([8, 8, 4], [0.0; 3], [1.0, 1.0, 0.5], 0.0, |_| 0.0, |x| [x[2], 0.0, 0.0]);
        let m = BlockMesh::new([8, 8, 4], [0.0; 3], [1.0, 1.0, 0.5]).side(4, "Floor", PatchKind::Wall).build().unwrap();
        set.zones[0].mesh = crate::data::ZoneMesh::Poly(std::sync::Arc::new(m));
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        let (faces, _) = boundary_faces(&set, &[], &[]);
        assert_eq!(faces.len(), 64);
        let a = on_surfaces(&faces, &u, 0.25, 1.0, None, false);
        // one face in each 0.25 square of the floor
        assert_eq!(a.count, 16);
        // the near-wall flow, half a cell (0.0625) up: u = 0.0625, scale 1
        let p = &a.lines.prim.positions;
        let (t, h) = (p[0], p[1]);
        assert!(((h[0] - t[0]) as f64 - 0.0625).abs() < 1e-6, "{t:?} {h:?}");
    }
}
