// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a scene does to the primitives of a displayer after they are made: clip planes cut away
//! what lies on one side, and mirrors add reflected copies (a half model drawn whole). They work
//! on the finished triangles and lines, so the GPU view, Save picture and the CPU raster
//! (`scene.render`) draw exactly the same.

use crate::prim::{LineSet, Primitive, Scale, Source, TriSurface};
use fluidcraft_case::scene::{ClipPlane, Mirror};

/// Signed distance of `p` from plane `c`, positive on the side that is hidden (f32; NaN for a
/// plane with no normal).
fn dist(c: &ClipPlane, p: [f32; 3]) -> f32 {
    c.distance(p.map(|v| v as f64)) as f32
}

/// The usable planes: enabled and with a normal.
pub fn live_planes(planes: &[ClipPlane]) -> Vec<ClipPlane> {
    planes.iter().filter(|c| c.enabled && !c.distance(c.point).is_nan() && c.point.iter().all(|v| v.is_finite())).copied().take(fluidcraft_case::scene::MAX_CLIP_PLANES).collect()
}

/// A triangle corner as it goes into the clipped surface: the source vertex or a new one made
/// on a plane.
#[derive(Clone, Copy)]
struct Corner {
    p: [f32; 3],
    n: [f32; 3],
    v: f32,
    raw: f32,
    d: f32,
}

fn lerp3(a: [f32; 3], b: [f32; 3], t: f32) -> [f32; 3] {
    [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]))
}

fn lerp_value(a: f32, b: f32, t: f32) -> f32 {
    if a.is_nan() || b.is_nan() {
        f32::NAN
    } else {
        a + t * (b - a)
    }
}

fn mix(a: &Corner, b: &Corner, t: f32) -> Corner {
    Corner { p: lerp3(a.p, b.p, t), n: lerp3(a.n, b.n, t), v: lerp_value(a.v, b.v, t), raw: lerp_value(a.raw, b.raw, t), d: 0.0 }
}

/// The part of the polygon `poly` that is not hidden by plane `c` (its corners' `d` set).
fn keep(poly: &[Corner]) -> Vec<Corner> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    for i in 0..poly.len() {
        let (a, b) = (&poly[i], &poly[(i + 1) % poly.len()]);
        let (ia, ib) = (a.d <= 0.0, b.d <= 0.0);
        if ia {
            out.push(*a);
        }
        if ia != ib {
            let t = a.d / (a.d - b.d);
            out.push(mix(a, b, t));
        }
    }
    out
}

/// `t` with what lies on the hidden side of each plane cut away, the cut edges placed on the
/// planes. Values, normals and the raw values of `source` follow. Returns the surface, its source
/// (when it had one) and whether anything changed.
pub fn clip_triangles(t: &TriSurface, source: Option<&Source>, planes: &[ClipPlane]) -> (TriSurface, Option<Source>, bool) {
    let n = t.positions.len();
    let has_n = t.normals.len() == n;
    let has_v = t.values.len() == n;
    let raw = source.map(|s| &s.values).filter(|v| v.len() == n);
    let corner = |i: u32| {
        let i = i as usize;
        Corner { p: t.positions[i], n: if has_n { t.normals[i] } else { [0.0; 3] }, v: if has_v { t.values[i] } else { 0.0 }, raw: raw.map_or(0.0, |r| r[i]), d: 0.0 }
    };
    let mut out = TriSurface { scale: t.scale, color: t.color, ..Default::default() };
    let mut raw_out: Vec<f32> = vec![];
    let mut names: Vec<(u32, String)> = vec![];
    let mut changed = false;
    for (ti, tri) in t.indices.as_chunks::<3>().0.iter().enumerate() {
        if tri.iter().any(|i| *i as usize >= n) {
            continue;
        }
        let mut poly: Vec<Corner> = tri.iter().map(|i| corner(*i)).collect();
        let before = poly.len();
        let mut cut = false;
        for c in planes {
            for q in poly.iter_mut() {
                q.d = dist(c, q.p);
            }
            if poly.iter().all(|q| q.d <= 0.0 || q.d.is_nan()) {
                continue;
            }
            cut = true;
            poly = keep(&poly);
            if poly.len() < 3 {
                poly.clear();
                break;
            }
        }
        if cut {
            changed = true;
        }
        if poly.len() < 3 {
            continue;
        }
        debug_assert!(before == 3);
        let base = out.positions.len() as u32;
        for q in &poly {
            out.positions.push(q.p);
            if has_n {
                out.normals.push(q.n);
            }
            if has_v {
                out.values.push(q.v);
            }
            if raw.is_some() {
                raw_out.push(q.raw);
            }
        }
        for k in 1..poly.len() as u32 - 1 {
            out.indices.extend([base, base + k, base + k + 1]);
            if let Some(s) = source {
                let name = s.surface(ti).unwrap_or_default();
                let first = (out.indices.len() / 3 - 1) as u32;
                if names.last().is_none_or(|l| l.1 != name) {
                    names.push((first, name.to_string()));
                }
            }
        }
    }
    let src = source.map(|s| Source { values: if raw.is_some() { raw_out } else { vec![] }, surfaces: if s.surfaces.is_empty() { vec![] } else { names } });
    (out, src, changed)
}

/// `l` with what lies on the hidden side of each plane cut away: polylines are cut where they
/// cross a plane and may fall into several.
pub fn clip_lines(l: &LineSet, planes: &[ClipPlane]) -> (LineSet, bool) {
    let has_v = l.values.len() == l.positions.len();
    let mut out = LineSet { scale: l.scale, color: l.color, width: l.width, ..Default::default() };
    out.strips.push(0);
    let mut changed = false;
    for w in l.strips.windows(2) {
        let (a, b) = (w[0] as usize, (w[1] as usize).min(l.positions.len()));
        if a >= b {
            continue;
        }
        // the polyline as a list of points still to cut, kept in runs
        let pts: Vec<([f32; 3], f32)> = (a..b).map(|i| (l.positions[i], if has_v { l.values[i] } else { 0.0 })).collect();
        let mut runs: Vec<Vec<([f32; 3], f32)>> = vec![pts.clone()];
        for c in planes {
            let mut next = vec![];
            for run in &runs {
                let mut cur: Vec<([f32; 3], f32)> = vec![];
                for i in 0..run.len() {
                    let d = dist(c, run[i].0);
                    let inside = d <= 0.0 || d.is_nan();
                    if i > 0 {
                        let dp = dist(c, run[i - 1].0);
                        let was = dp <= 0.0 || dp.is_nan();
                        if was != inside {
                            let t = dp / (dp - d);
                            let q = (lerp3(run[i - 1].0, run[i].0, t), lerp_value(run[i - 1].1, run[i].1, t));
                            if was {
                                cur.push(q);
                                next.push(std::mem::take(&mut cur));
                            } else {
                                cur.push(q);
                            }
                        }
                    }
                    if inside {
                        cur.push(run[i]);
                    }
                }
                if !cur.is_empty() {
                    next.push(cur);
                }
            }
            runs = next;
        }
        if runs.len() != 1 || runs[0].iter().zip(&pts).any(|(x, y)| x.0 != y.0) || runs[0].len() != pts.len() {
            changed = true;
        }
        for run in runs.into_iter().filter(|r| r.len() >= 2) {
            for (p, v) in run {
                out.positions.push(p);
                if has_v {
                    out.values.push(v);
                }
            }
            out.strips.push(out.positions.len() as u32);
        }
    }
    (out, changed)
}

/// Clip every primitive `range` of `d` (primitives, sources) by `planes`, in place.
pub fn clip_range(prims: &mut [Primitive], sources: &mut [Source], planes: &[ClipPlane]) {
    if planes.is_empty() {
        return;
    }
    for (i, p) in prims.iter_mut().enumerate() {
        match p {
            Primitive::Triangles(t) => {
                let src = sources.get(i).filter(|s| !s.values.is_empty() || !s.surfaces.is_empty());
                let (nt, ns, changed) = clip_triangles(t, src, planes);
                if changed {
                    *t = nt;
                    if let (Some(s), Some(slot)) = (ns, sources.get_mut(i)) {
                        *slot = s;
                    }
                }
            }
            Primitive::Lines(l) => {
                let (nl, changed) = clip_lines(l, planes);
                if changed {
                    *l = nl;
                }
            }
        }
    }
}

/// The value a scale position stands for, before the scale clamped it: the inverse of
/// [`Scale::position`] (NaN on a log scale: a mirrored value is negative there).
fn value_of(s: &Scale, pos: f32) -> f64 {
    if pos.is_nan() || s.log {
        return f64::NAN;
    }
    let t = if s.reversed { 1.0 - pos as f64 } else { pos as f64 };
    s.min + t * (s.max - s.min)
}

/// The mirror copy of a triangle surface: points reflected, winding turned back, normals
/// reflected, and the colour values of a field component that flips recomputed on `scale`.
pub fn mirror_triangles(t: &TriSurface, source: Option<&Source>, m: &Mirror, flip: bool, scale: Option<&Scale>) -> (TriSurface, Option<Source>) {
    let mut out = t.clone();
    for p in out.positions.iter_mut() {
        *p = m.point(*p);
    }
    for n in out.normals.iter_mut() {
        *n = m.direction(*n);
    }
    for tri in out.indices.as_chunks_mut::<3>().0 {
        tri.swap(1, 2);
    }
    let raw = source.map(|s| &s.values).filter(|v| v.len() == t.positions.len());
    if flip && out.values.len() == t.positions.len() {
        if let Some(s) = scale {
            for (i, v) in out.values.iter_mut().enumerate() {
                let value = raw.map_or_else(|| value_of(s, *v), |r| r[i] as f64);
                *v = s.position(-value);
            }
        }
    }
    let src = source.map(|s| Source { values: if flip { s.values.iter().map(|v| -v).collect() } else { s.values.clone() }, surfaces: s.surfaces.clone() });
    (out, src)
}

/// The mirror copy of a set of lines.
pub fn mirror_lines(l: &LineSet, m: &Mirror, flip: bool, scale: Option<&Scale>) -> LineSet {
    let mut out = l.clone();
    for p in out.positions.iter_mut() {
        *p = m.point(*p);
    }
    if flip && out.values.len() == l.positions.len() {
        if let Some(s) = scale {
            for v in out.values.iter_mut() {
                *v = s.position(-value_of(s, *v));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::scene::{Component, MirrorAxis};

    fn quad() -> TriSurface {
        // a unit square in the plane z = 0, x and y from -1 to 1
        TriSurface {
            positions: vec![[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]],
            indices: vec![0, 1, 2, 0, 2, 3],
            values: vec![0.0, 0.0, 1.0, 1.0],
            color: [1.0; 4],
            ..Default::default()
        }
    }

    fn area(t: &TriSurface) -> f32 {
        t.indices
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| {
                let (a, b, d) = (t.positions[c[0] as usize], t.positions[c[1] as usize], t.positions[c[2] as usize]);
                let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [d[0] - a[0], d[1] - a[1], d[2] - a[2]]);
                0.5 * ((u[1] * v[2] - u[2] * v[1]).powi(2) + (u[2] * v[0] - u[0] * v[2]).powi(2) + (u[0] * v[1] - u[1] * v[0]).powi(2)).sqrt()
            })
            .sum()
    }

    #[test]
    fn a_clip_plane_cuts_a_surface_in_half_and_keeps_its_values() {
        let t = quad();
        assert!((area(&t) - 4.0).abs() < 1e-5);
        // hide X > 0
        let (c, _, changed) = clip_triangles(&t, None, &[ClipPlane::across(0, 0.0, true)]);
        assert!(changed && (area(&c) - 2.0).abs() < 1e-5, "{}", area(&c));
        assert!(c.positions.iter().all(|p| p[0] <= 1e-6));
        // values are blended to the cut
        assert!(c.values.iter().all(|v| (0.0..=1.0).contains(v)) && c.values.len() == c.positions.len());
        // hide X < 0 keeps the other half; both together leave nothing
        let (d, _, _) = clip_triangles(&t, None, &[ClipPlane::across(0, 0.0, false)]);
        assert!(d.positions.iter().all(|p| p[0] >= -1e-6) && (area(&d) - 2.0).abs() < 1e-5);
        let (e, _, _) = clip_triangles(&t, None, &[ClipPlane::across(0, 0.0, true), ClipPlane::across(0, 0.0, false)]);
        assert_eq!(area(&e), 0.0);
        // a plane off the surface changes nothing
        let (_, _, changed) = clip_triangles(&t, None, &[ClipPlane::across(2, 5.0, true)]);
        assert!(!changed);
    }

    #[test]
    fn lines_are_cut_where_they_cross() {
        let l = LineSet { positions: vec![[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-0.5, 1.0, 0.0]], strips: vec![0, 2, 3], ..Default::default() };
        let (c, changed) = clip_lines(&l, &[ClipPlane::across(0, 0.0, true)]);
        assert!(changed);
        // the first line ends at the plane; the second (one point) is dropped
        assert_eq!(c.strips, vec![0, 2]);
        assert!((c.positions[1][0]).abs() < 1e-6);
    }

    #[test]
    fn a_mirror_reflects_points_and_flips_what_points_across() {
        let m = Mirror { normal: MirrorAxis::Y, at: 0.5 };
        assert_eq!(m.point([1.0, 2.0, 3.0]), [1.0, -1.0, 3.0]);
        assert_eq!(m.direction([1.0, 2.0, 3.0]), [1.0, -2.0, 3.0]);
        assert!(m.flips(Component::Y) && !m.flips(Component::X) && !m.flips(Component::Magnitude));
        // a tensor component flips when exactly one index is across: xy and yz, not yy or xz
        assert!(m.flips(Component::Xy) && m.flips(Component::Yz) && !m.flips(Component::Yy) && !m.flips(Component::Xz));
        let t = quad();
        let (r, _) = mirror_triangles(&t, None, &Mirror { normal: MirrorAxis::Y, at: 0.0 }, false, None);
        assert!((area(&r) - area(&t)).abs() < 1e-5);
        // winding turned back
        assert_eq!(r.indices[..3], [0, 2, 1]);
    }

    #[test]
    fn a_flipping_component_is_recoloured() {
        let s = Scale { min: -1.0, max: 1.0, ..Default::default() };
        let t = TriSurface {
            positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            indices: vec![0, 1, 2],
            values: vec![s.position(0.5), s.position(0.5), s.position(0.5)],
            scale: Some(0),
            color: [1.0; 4],
            ..Default::default()
        };
        let (r, _) = mirror_triangles(&t, None, &Mirror { normal: MirrorAxis::Y, at: 0.0 }, true, Some(&s));
        assert!((r.values[0] - s.position(-0.5)).abs() < 1e-6);
        let (same, _) = mirror_triangles(&t, None, &Mirror { normal: MirrorAxis::Y, at: 0.0 }, false, Some(&s));
        assert_eq!(same.values, t.values);
    }
}
