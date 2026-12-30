// SPDX-License-Identifier: AGPL-3.0-or-later
//! Picking: which triangle of a picture a ray from the eye meets first, for a click or a hover
//! in a 3D view ("Pick", the hover probe) and for `scene.pick`.
//!
//! A bounding volume hierarchy over the triangles ([`Bvh`]) is built once per drawing and answers
//! a ray in about log n steps, so hovering stays smooth on millions of triangles. Each node holds
//! the box around its triangles; a node is split at the middle of its longest side (by triangle
//! centre) until a few triangles are left. A ray walks the nodes nearer first and skips those
//! whose box lies beyond the nearest triangle met so far. [`DrawingPick`] does it for the
//! surfaces of a [`Drawing`] and reads the value of the field drawn at the point met.

use crate::prim::{Drawing, Primitive};
use fluidcraft_case::units::{self, ShownAs};

pub type V3 = [f32; 3];

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Where the ray from `o` along `d` meets triangle `t` (either side), as (distance in lengths of
/// `d`, u, v): the point is `t[0] + u (t[1] − t[0]) + v (t[2] − t[0])`. None when it misses, runs
/// along the triangle's plane or meets it behind `o` (Möller and Trumbore, 1997).
pub fn ray_triangle(o: V3, d: V3, t: &[V3; 3]) -> Option<(f32, f32, f32)> {
    let (e1, e2) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let p = cross(d, e2);
    let det = dot(e1, p);
    let scale = dot(e1, e1).max(dot(e2, e2)) * dot(d, d).sqrt();
    if det.is_nan() || det.abs() <= 1e-12 * scale {
        return None;
    }
    let inv = 1.0 / det;
    let s = sub(o, t[0]);
    let u = dot(s, p) * inv;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = dot(d, q) * inv;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let dist = dot(e2, q) * inv;
    (dist >= 0.0).then_some((dist, u, v))
}

/// Where a ray met a triangle of a [`Bvh`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    /// The triangle, as numbered in [`Bvh::new`]'s list.
    pub tri: usize,
    /// Distance along the ray, in lengths of its direction.
    pub t: f32,
    /// The point as `(1 − u − v) a + u b + v c` of the triangle's corners.
    pub u: f32,
    pub v: f32,
}

/// A node: its box, and either its first triangle and how many (a leaf) or, with `count` 0, its
/// children at `start` and `start + 1`.
#[derive(Clone, Copy, Debug)]
struct Node {
    lo: V3,
    hi: V3,
    start: u32,
    count: u32,
}

/// Triangles in a leaf, at most.
const LEAF: usize = 4;

/// A bounding volume hierarchy over triangles: built once, then asked for the nearest triangle
/// along any number of rays.
#[derive(Clone, Debug, Default)]
pub struct Bvh {
    nodes: Vec<Node>,
    /// The triangles in the order the leaves hold them.
    tris: Vec<[V3; 3]>,
    /// Each one's number in the list it was built from.
    ids: Vec<u32>,
}

fn grow(lo: &mut V3, hi: &mut V3, p: V3) {
    for a in 0..3 {
        lo[a] = lo[a].min(p[a]);
        hi[a] = hi[a].max(p[a]);
    }
}

impl Bvh {
    /// The hierarchy of `tris`; triangles with a corner that is not finite are left out.
    pub fn new(tris: &[[V3; 3]]) -> Bvh {
        let keep: Vec<u32> = (0..tris.len() as u32).filter(|&i| tris[i as usize].iter().flatten().all(|x| x.is_finite())).collect();
        let centre = |i: u32| {
            let t = &tris[i as usize];
            [0, 1, 2].map(|a| (t[0][a] + t[1][a] + t[2][a]) / 3.0)
        };
        let mut b = Bvh { nodes: Vec::with_capacity(2 * keep.len() / LEAF + 1), tris: vec![], ids: keep };
        if b.ids.is_empty() {
            return b;
        }
        b.nodes.push(Node { lo: [0.0; 3], hi: [0.0; 3], start: 0, count: b.ids.len() as u32 });
        let mut todo = vec![0usize];
        while let Some(n) = todo.pop() {
            let (start, count) = (b.nodes[n].start as usize, b.nodes[n].count as usize);
            let ids = &mut b.ids[start..start + count];
            let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
            let (mut clo, mut chi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
            for &i in ids.iter() {
                for p in tris[i as usize] {
                    grow(&mut lo, &mut hi, p);
                }
                grow(&mut clo, &mut chi, centre(i));
            }
            b.nodes[n].lo = lo;
            b.nodes[n].hi = hi;
            let axis = (0..3).max_by(|&a, &c| (chi[a] - clo[a]).total_cmp(&(chi[c] - clo[c]))).unwrap_or(0);
            if count <= LEAF || chi[axis] <= clo[axis] {
                continue;
            }
            // the middle triangle by centre along the longest side of the centres' box
            let half = count / 2;
            ids.select_nth_unstable_by(half, |&x, &y| centre(x)[axis].total_cmp(&centre(y)[axis]));
            let first = b.nodes.len();
            b.nodes.push(Node { lo, hi, start: start as u32, count: half as u32 });
            b.nodes.push(Node { lo, hi, start: (start + half) as u32, count: (count - half) as u32 });
            b.nodes[n].start = first as u32;
            b.nodes[n].count = 0;
            todo.extend([first, first + 1]);
        }
        b.tris = b.ids.iter().map(|&i| tris[i as usize]).collect();
        b
    }

    /// How many triangles it holds.
    pub fn len(&self) -> usize {
        self.tris.len()
    }

    pub fn is_empty(&self) -> bool {
        self.tris.is_empty()
    }

    /// The nearest triangle the ray from `o` along `d` meets in front of `o`.
    pub fn hit(&self, o: V3, d: V3) -> Option<Hit> {
        if self.nodes.is_empty() || dot(d, d) == 0.0 || !o.iter().chain(&d).all(|x| x.is_finite()) {
            return None;
        }
        let inv = d.map(|x| 1.0 / x);
        // where the ray enters and leaves a node's box (slabs), None when it misses or the box is
        // beyond `limit`
        let enter = |n: &Node, limit: f32| -> Option<f32> {
            let (mut t0, mut t1) = (0.0f32, limit);
            for a in 0..3 {
                let (mut ta, mut tb) = ((n.lo[a] - o[a]) * inv[a], (n.hi[a] - o[a]) * inv[a]);
                if ta > tb {
                    std::mem::swap(&mut ta, &mut tb);
                }
                // NaN (a ray along a face of the box) counts as inside
                t0 = if ta > t0 { ta } else { t0 };
                t1 = if tb < t1 { tb } else { t1 };
            }
            (t0 <= t1).then_some(t0)
        };
        let mut best: Option<Hit> = None;
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let limit = best.map_or(f32::INFINITY, |b| b.t);
            let n = &self.nodes[i];
            if enter(n, limit).is_none() {
                continue;
            }
            if n.count > 0 {
                for k in n.start as usize..(n.start + n.count) as usize {
                    if let Some((t, u, v)) = ray_triangle(o, d, &self.tris[k]) {
                        if t < best.map_or(f32::INFINITY, |b| b.t) {
                            best = Some(Hit { tri: self.ids[k] as usize, t, u, v });
                        }
                    }
                }
                continue;
            }
            // the nearer child is looked at first: it goes on the stack last
            let (a, b) = (n.start as usize, n.start as usize + 1);
            match (enter(&self.nodes[a], limit), enter(&self.nodes[b], limit)) {
                (Some(ta), Some(tb)) if ta <= tb => stack.extend([b, a]),
                (Some(_), Some(_)) => stack.extend([a, b]),
                (Some(_), None) => stack.push(a),
                (None, Some(_)) => stack.push(b),
                (None, None) => {}
            }
        }
        best
    }
}

/// What a ray met in a drawing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DrawingHit {
    /// The primitive (an index into [`Drawing::primitives`]) and its triangle.
    pub prim: usize,
    pub tri: usize,
    /// The point met, in the drawing's frame.
    pub point: V3,
    /// Weights of the triangle's three corners at the point.
    pub weights: [f32; 3],
    /// Distance along the ray, in lengths of its direction.
    pub t: f32,
}

/// The surfaces of a drawing, ready to be picked.
#[derive(Clone, Debug, Default)]
pub struct DrawingPick {
    bvh: Bvh,
    /// The primitive and triangle of each triangle of `bvh`.
    at: Vec<(u32, u32)>,
}

impl DrawingPick {
    /// The triangles of the surfaces of `d` that can be seen (opacity above zero).
    pub fn new(d: &Drawing) -> DrawingPick {
        let (mut tris, mut at) = (vec![], vec![]);
        for (p, prim) in d.primitives.iter().enumerate() {
            let Primitive::Triangles(t) = prim else { continue };
            if t.color[3] <= 0.0 {
                continue;
            }
            let n = t.positions.len();
            for (k, c) in t.indices.as_chunks::<3>().0.iter().enumerate() {
                if c.iter().all(|&i| (i as usize) < n) {
                    tris.push([t.positions[c[0] as usize], t.positions[c[1] as usize], t.positions[c[2] as usize]]);
                    at.push((p as u32, k as u32));
                }
            }
        }
        DrawingPick { bvh: Bvh::new(&tris), at }
    }

    /// The nearest surface of `d` (the drawing it was made from) the ray from `o` along `dir`
    /// meets.
    pub fn hit(&self, d: &Drawing, o: V3, dir: V3) -> Option<DrawingHit> {
        let h = self.bvh.hit(o, dir)?;
        let (prim, tri) = self.at[h.tri];
        let Some(Primitive::Triangles(t)) = d.primitives.get(prim as usize) else { return None };
        let c = t.indices.get(3 * tri as usize..3 * tri as usize + 3)?;
        let w = [1.0 - h.u - h.v, h.u, h.v];
        let p = |a: usize| t.positions[c[0] as usize][a] * w[0] + t.positions[c[1] as usize][a] * w[1] + t.positions[c[2] as usize][a] * w[2];
        Some(DrawingHit { prim: prim as usize, tri: tri as usize, point: [p(0), p(1), p(2)], weights: w, t: h.t })
    }

    /// How many triangles it holds.
    pub fn len(&self) -> usize {
        self.bvh.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bvh.is_empty()
    }
}

/// What the hover probe reads where a ray met a drawing: the point, the surface it lies on and
/// the value there of the field the surface is coloured by, as drawn.
#[derive(Clone, Debug, PartialEq)]
pub struct Reading {
    /// The point met, in the drawing's frame (m).
    pub point: V3,
    /// The boundary, part on a lattice or derived part it lies on, when the drawing says
    /// ([`crate::prim::Source::surfaces`]); the caller names the displayer otherwise.
    pub surface: Option<String>,
    /// The displayer that drew it (an index into the scene's displayers), when the drawing came
    /// from a scene.
    pub displayer: Option<usize>,
    /// The field the surface is coloured by, as its colour bar titles it, and its unit; None for
    /// a surface in one colour.
    pub field: Option<(String, String)>,
    /// The unit the colour bar is read in, when that is another ([`crate::prim::Scale::shown`]).
    pub shown: Option<ShownAs>,
    /// The field's value at the point as drawn: between the triangle's corners, or the cell's
    /// value where the displayer shows cell values. NaN where there is none.
    pub value: f64,
}

/// What the hit `h` on `d` reads.
pub fn read(d: &Drawing, h: &DrawingHit) -> Reading {
    let source = d.sources.get(h.prim);
    let t = match d.primitives.get(h.prim) {
        Some(Primitive::Triangles(t)) => Some(t),
        _ => None,
    };
    let scale = t.and_then(|t| t.scale).and_then(|s| d.scales.get(s));
    let field = scale.map(|s| (s.title.clone(), s.unit.clone()));
    let corners = t.and_then(|t| t.indices.get(3 * h.tri..3 * h.tri + 3));
    let value = match (source, corners) {
        (Some(s), Some(c)) if field.is_some() && !s.values.is_empty() => c
            .iter()
            .zip(h.weights)
            // a corner the point does not lean on cannot spoil it with no value of its own
            .filter(|(_, w)| *w > 1e-6)
            .map(|(i, w)| s.values.get(*i as usize).map_or(f64::NAN, |v| *v as f64) * w as f64)
            .sum(),
        _ => f64::NAN,
    };
    Reading {
        point: h.point,
        surface: source.and_then(|s| s.surface(h.tri)).map(str::to_string),
        displayer: d.origins.get(h.prim).copied().flatten(),
        field,
        shown: scale.and_then(|s| s.shown.clone()),
        value,
    }
}

impl Reading {
    /// In words: "Pressure: −312.4 Pa at X 1.204, Y 0.000, Z 0.315 m (Hull/deck)", the value in the
    /// unit the colour bar is read in, the position in the preferred unit of length with `decimals`
    /// places ([`decimals`]) and `on` (the surface, or the displayer where the drawing names none) in
    /// brackets.
    pub fn text(&self, on: Option<&str>, decimals: usize) -> String {
        let length = lengths();
        let [x, y, z] = self.point.map(|c| coordinate(length.of(c.into()), decimals));
        let at = format!("X {x}, Y {y}, Z {z} {}", length.unit);
        let mut s = match &self.field {
            // "Velocity: x" reads "Velocity x: 2.1 m/s"
            Some((title, unit)) => {
                let title = title.replace(": ", " ");
                let (v, unit) = self.shown.as_ref().map_or((self.value, unit), |s| (s.of(self.value), &s.unit));
                if v.is_finite() {
                    let v = number(v);
                    if unit.trim().is_empty() {
                        format!("{title}: {v} at {at}")
                    } else {
                        format!("{title}: {v} {unit} at {at}")
                    }
                } else {
                    format!("{title}: no value at {at}")
                }
            }
            None => at,
        };
        if let Some(on) = on.filter(|n| !n.trim().is_empty()) {
            s += &format!(" ({on})");
        }
        s
    }
}

/// A value for people: four significant digits ("−312.4", "0.0123", "101325"), with a true minus
/// sign; very small and very large ones as "1.234e-7".
pub fn number(v: f64) -> String {
    if v.is_nan() {
        return "no value".into();
    }
    let a = v.abs();
    let s = if a == 0.0 {
        "0".to_string()
    } else if (1e-3..1e7).contains(&a) {
        let places = (3 - a.log10().floor() as i32).clamp(0, 6) as usize;
        let s = format!("{v:.places$}");
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    } else {
        format!("{v:.3e}")
    };
    s.replace('-', "\u{2212}")
}

/// How lengths are read: in the preferred unit (Settings > Units).
fn lengths() -> ShownAs {
    units::in_unit("m", false, units::shown_in("m")).unwrap_or_else(|_| ShownAs::own("m"))
}

/// A coordinate with `decimals` places and a true minus sign ("−0.315"; never "−0.000").
fn coordinate(x: f64, decimals: usize) -> String {
    let s = format!("{x:.decimals$}");
    if s.starts_with('-') && s.trim_start_matches('-').chars().all(|c| c == '0' || c == '.') {
        s[1..].to_string()
    } else {
        s.replace('-', "\u{2212}")
    }
}

/// Places after the point that show positions in `d` to about a thousandth of its size, in the
/// preferred unit of length: 3 for a drawing a metre or two across, 1 for one of a hundred metres.
pub fn decimals(d: &Drawing) -> usize {
    let size = d.bounds.map_or(1.0, |(lo, hi)| (0..3).map(|k| hi[k] - lo[k]).fold(0.0f32, f32::max)) as f64;
    if size.is_nan() || size <= 0.0 || size.is_infinite() {
        return 3;
    }
    // (less a hair, so a size of 0.01 kept in f32 is not taken for a little less)
    (-(lengths().of(size) / 1000.0).log10() - 1e-6).ceil().clamp(0.0, 9.0) as usize
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prim::TriSurface;

    #[test]
    fn a_ray_meets_a_triangle_where_it_should() {
        let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let (d, u, v) = ray_triangle([0.25, 0.5, 2.0], [0.0, 0.0, -1.0], &t).unwrap();
        assert!((d - 2.0).abs() < 1e-6 && (u - 0.25).abs() < 1e-6 && (v - 0.5).abs() < 1e-6);
        // from below too, and with a direction that is not a unit vector
        let (d, _, _) = ray_triangle([0.1, 0.1, -1.0], [0.0, 0.0, 4.0], &t).unwrap();
        assert!((d - 0.25).abs() < 1e-6);
        // beside it, behind the start, along its plane
        assert!(ray_triangle([0.9, 0.9, 1.0], [0.0, 0.0, -1.0], &t).is_none());
        assert!(ray_triangle([0.2, 0.2, 1.0], [0.0, 0.0, 1.0], &t).is_none());
        assert!(ray_triangle([-1.0, 0.2, 0.0], [1.0, 0.0, 0.0], &t).is_none());
    }

    /// A sphere of `n` × 2n quads (radius 1 at `c`), as triangles.
    fn sphere(c: V3, n: usize) -> Vec<[V3; 3]> {
        let at = |i: usize, j: usize| {
            let (th, ph) = (std::f32::consts::PI * j as f32 / n as f32, std::f32::consts::PI * i as f32 / n as f32);
            [c[0] + th.sin() * ph.cos(), c[1] + th.sin() * ph.sin(), c[2] + th.cos()]
        };
        let mut v = vec![];
        for j in 0..n {
            for i in 0..2 * n {
                v.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
                v.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
            }
        }
        v
    }

    /// The nearest hit by trying every triangle.
    fn brute(tris: &[[V3; 3]], o: V3, d: V3) -> Option<(usize, f32)> {
        tris.iter().enumerate().filter_map(|(i, t)| ray_triangle(o, d, t).map(|h| (i, h.0))).min_by(|a, b| a.1.total_cmp(&b.1))
    }

    #[test]
    fn the_hierarchy_finds_the_nearest_triangle_as_trying_them_all_does() {
        // two spheres one behind the other, and a stray triangle far off
        let mut tris = sphere([0.0; 3], 24);
        tris.extend(sphere([3.0, 0.0, 0.0], 24));
        tris.push([[100.0, 0.0, 0.0], [101.0, 0.0, 0.0], [100.0, 1.0, 0.0]]);
        let b = Bvh::new(&tris);
        assert_eq!(b.len(), tris.len());
        let mut met = 0;
        for k in 0..400 {
            let a = k as f32 * 0.7;
            let o = [-5.0 + (a * 1.3).sin(), 1.5 * (a * 0.37).cos(), 1.5 * (a * 0.91).sin()];
            let d = [1.0, -0.3 * o[1] + 0.05 * a.cos(), -0.3 * o[2] + 0.05 * a.sin()];
            let want = brute(&tris, o, d);
            let got = b.hit(o, d).map(|h| (h.tri, h.t));
            match (want, got) {
                (None, None) => {}
                (Some(w), Some(g)) => {
                    assert!((w.1 - g.1).abs() < 1e-4, "ray {k}: {w:?} vs {g:?}");
                    met += 1;
                }
                _ => panic!("ray {k}: {want:?} vs {got:?}"),
            }
        }
        assert!(met > 100, "only {met} rays met a sphere");
        // the near sphere hides the far one; the far triangle is met on its own
        let h = b.hit([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
        assert!(h.tri < tris.len() / 2 && (h.t - 4.0).abs() < 1e-2, "{h:?}");
        let h = b.hit([100.2, 0.2, 5.0], [0.0, 0.0, -1.0]).unwrap();
        assert_eq!((h.tri, h.t), (tris.len() - 1, 5.0));
        // nothing to meet
        assert!(Bvh::new(&[]).hit([0.0; 3], [1.0, 0.0, 0.0]).is_none());
        assert!(b.hit([0.0; 3], [0.0; 3]).is_none());
        // a triangle with a corner that is not finite is left out
        assert_eq!(Bvh::new(&[[[f32::NAN, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]]).len(), 0);
    }

    #[test]
    fn a_million_triangles_are_built_once_and_picked_quickly() {
        // about a million triangles; each ray takes a small part of the time trying them all
        // would (that is about 4 · 10⁶ tests)
        let tris = sphere([0.0; 3], 500);
        assert!(tris.len() > 990_000, "{}", tris.len());
        let t0 = std::time::Instant::now();
        let b = Bvh::new(&tris);
        let built = t0.elapsed();
        let t1 = std::time::Instant::now();
        let mut met = 0;
        for k in 0..1000 {
            let a = k as f32 * 0.01;
            if b.hit([-3.0, 0.5 * a.sin(), 0.5 * a.cos()], [1.0, 0.0, 0.0]).is_some() {
                met += 1;
            }
        }
        let per_ray = t1.elapsed() / 1000;
        assert_eq!(met, 1000);
        assert!(per_ray < std::time::Duration::from_millis(2), "{per_ray:?} a ray (built in {built:?})");
    }

    #[test]
    fn a_drawing_is_picked_at_its_seen_surfaces() {
        let square = |z: f32, alpha: f32| {
            Primitive::Triangles(TriSurface {
                positions: vec![[0.0, 0.0, z], [1.0, 0.0, z], [1.0, 1.0, z], [0.0, 1.0, z]],
                indices: vec![0, 1, 2, 0, 2, 3],
                color: [1.0, 1.0, 1.0, alpha],
                ..Default::default()
            })
        };
        let d = Drawing { primitives: vec![square(2.0, 0.0), square(1.0, 1.0), square(0.0, 1.0)], ..Default::default() };
        let p = DrawingPick::new(&d);
        // the hidden square is not seen: the one below it is met
        assert_eq!(p.len(), 4);
        let h = p.hit(&d, [0.75, 0.25, 5.0], [0.0, 0.0, -1.0]).unwrap();
        assert_eq!((h.prim, h.tri), (1, 0));
        assert!((h.point[0] - 0.75).abs() < 1e-6 && (h.point[1] - 0.25).abs() < 1e-6 && (h.point[2] - 1.0).abs() < 1e-6);
        assert!((h.weights.iter().sum::<f32>() - 1.0).abs() < 1e-6);
        // from below the lowest is met first
        assert_eq!(p.hit(&d, [0.25, 0.75, -5.0], [0.0, 0.0, 1.0]).unwrap().prim, 2);
        assert!(p.hit(&d, [3.0, 3.0, 5.0], [0.0, 0.0, -1.0]).is_none());
    }

    #[test]
    fn the_probe_reads_the_value_as_drawn_and_says_where() {
        use crate::prim::{Scale, Source};
        use fluidcraft_case::scene::Colormap;
        // two squares side by side, "Hull/deck" and "Hull/side", coloured by pressure = 100 x
        // (the scale clamps at 50, the probe does not); the first triangle of the second square
        // has a corner without a value
        let positions = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0]];
        let values = vec![0.0, 100.0, 100.0, 0.0, f32::NAN, 200.0];
        let scale = Scale {
            title: "Pressure".into(),
            unit: "Pa".into(),
            map: Colormap::BlueRed,
            min: 0.0,
            max: 50.0,
            levels: 0,
            log: false,
            reversed: false,
            labels: 0,
            hidden: false,
            ..Default::default()
        };
        let t = TriSurface {
            values: values.iter().map(|v| scale.position(*v as f64)).collect(),
            positions,
            indices: vec![0, 1, 2, 0, 2, 3, 1, 4, 5, 1, 5, 2],
            scale: Some(0),
            color: [1.0; 4],
            ..Default::default()
        };
        let source = Source { values, surfaces: vec![(0, "Hull/deck".into()), (2, "Hull/side".into())] };
        let mut d = Drawing { primitives: vec![Primitive::Triangles(t)], scales: vec![scale], sources: vec![source], origins: vec![Some(1)], ..Default::default() };
        d.fit_bounds();
        let p = DrawingPick::new(&d);
        let r = read(&d, &p.hit(&d, [0.6, 0.3, 1.0], [0.0, 0.0, -1.0]).unwrap());
        assert!((r.value - 60.0).abs() < 1e-3, "{r:?}");
        assert_eq!((r.surface.as_deref(), r.displayer), (Some("Hull/deck"), Some(1)));
        assert_eq!(r.text(r.surface.as_deref(), decimals(&d)), "Pressure: 60 Pa at X 0.600, Y 0.300, Z 0.000 m (Hull/deck)");
        // in words it is in the unit the colour bar is read in, and by itself in the field's own
        let mut bar = d.clone();
        bar.scales[0].shown = units::in_unit("Pa", false, "kPa").ok();
        let r = read(&bar, &p.hit(&bar, [0.6, 0.3, 1.0], [0.0, 0.0, -1.0]).unwrap());
        assert!((r.value - 60.0).abs() < 1e-3 && r.field == Some(("Pressure".into(), "Pa".into())), "{r:?}");
        assert_eq!(r.text(None, 1), "Pressure: 0.06 kPa at X 0.6, Y 0.3, Z 0.0 m");
        // and where it is, in the unit of length you prefer, as finely as in metres
        let mm = units::Preferred::preset("SI (mm, km/h, °C, kN)").unwrap();
        assert_eq!(units::preferring(mm, || r.text(None, decimals(&bar))), "Pressure: 0.06 kPa at X 600, Y 300, Z 0 mm");
        // the second square: no value where a corner it leans on has none, a value where not
        let r = read(&d, &p.hit(&d, [1.6, 0.2, 1.0], [0.0, 0.0, -1.0]).unwrap());
        assert!(r.value.is_nan() && r.surface.as_deref() == Some("Hull/side"), "{r:?}");
        assert_eq!(r.text(Some("Hull/side"), 2), "Pressure: no value at X 1.60, Y 0.20, Z 0.00 m (Hull/side)");
        let r = read(&d, &p.hit(&d, [1.2, 0.9, 1.0], [0.0, 0.0, -1.0]).unwrap());
        assert!((r.value - 120.0).abs() < 1e-3, "{r:?}");
        // in one colour: where it is, and on what
        let mut one = d.clone();
        if let Primitive::Triangles(t) = &mut one.primitives[0] {
            (t.scale, t.values) = (None, vec![]);
        }
        let r = read(&one, &p.hit(&one, [0.6, 0.3, 1.0], [0.0, 0.0, -1.0]).unwrap());
        assert_eq!((r.field.clone(), r.text(Some("Cut"), 1)), (None, "X 0.6, Y 0.3, Z 0.0 m (Cut)".to_string()));
    }

    #[test]
    fn numbers_read_well() {
        let cases = [(-312.41, "\u{2212}312.4"), (0.53, "0.53"), (101325.0, "101325"), (2.0, "2"), (0.0123, "0.0123"), (0.0, "0"), (1.5e-7, "1.500e\u{2212}7"), (2.5e9, "2.500e9")];
        for (v, want) in cases {
            assert_eq!(number(v), want, "{v}");
        }
        assert_eq!(number(f64::NAN), "no value");
        assert_eq!((coordinate(-0.0001, 3), coordinate(-1.25, 1), coordinate(3.0, 0)), ("0.000".to_string(), "\u{2212}1.2".to_string(), "3".to_string()));
        let sized = |size: f32| decimals(&Drawing { bounds: Some(([0.0; 3], [size, 0.5 * size, 0.2 * size])), ..Default::default() });
        assert_eq!((sized(2.0), sized(1.0), sized(10.0), sized(150.0), sized(0.01)), (3, 3, 2, 1, 5));
    }
}
