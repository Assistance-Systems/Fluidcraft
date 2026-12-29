// SPDX-License-Identifier: AGPL-3.0-or-later
//! The surface mesh the layers start from: even triangles on the part's surface, whose sharp edges
//! are lines of mesh edges and whose corners are mesh points.
//!
//! A surface from a file has the triangles its CAD program needed to draw it: two for the side of a
//! box, needles along a cylinder. [`Reference`] welds them, cuts them off at the sides of the domain
//! and finds the lines that must stay: where the surface turns by more than [`SHARP`], where one
//! named face meets another, and where the part ends on a side of the domain. The lines cut the
//! surface into regions. [`remesh`] then splits long edges, collapses short ones, flips edges and
//! slides the points along the surface until the triangles have the size asked for. Every point
//! stays on its own region, line or corner of the reference.
//!
//! Method: M. Botsch and L. Kobbelt, "A remeshing approach to multiresolution modeling", Symposium
//! on Geometry Processing 2004, with the lines and corners kept, and the flips of a Delaunay
//! surface in the last rounds.

use super::delaunay::side;
use super::unite::Soup;
use crate::features::closest_on_segment;
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::progress::Progress;
use crate::search::{Aabb, Bvh};
use crate::snap::closest_on_triangle;
use crate::{MeshError, V3};
use std::collections::{BinaryHeap, HashMap, HashSet};

/// An edge where the surface turns by more than this, degrees, is sharp.
pub const SHARP: f64 = 35.0;

/// A line that turns by more than this at a point has a corner there, degrees.
const CORNER_TURN: f64 = 35.0;

/// Between two sides that are flat, or two pieces of a line that are straight, for as long as this
/// many cells, a turn of more than this many degrees is an edge or a corner too: the part has it, and
/// does not come out round. A cell across it would have its middle outside itself.
const WIDE: f64 = 1.0;
const SLIGHT: f64 = 18.0;
/// What turns by less than this is flat or straight, degrees.
const FLAT: f64 = 5.0;

/// A surface that turns by this much within a cell gets smaller ones there, degrees.
const TURN: f64 = 60.0;
/// The size of the smallest of those, for the one asked for.
const BENT: f64 = 0.25;

pub(crate) fn unit(v: V3) -> V3 {
    let l = norm(v);
    if l > 0.0 { scale(v, 1.0 / l) } else { [0.0; 3] }
}

pub(crate) fn normal_of(t: [V3; 3]) -> V3 {
    cross(sub(t[1], t[0]), sub(t[2], t[0]))
}

fn key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// The surface of the parts as it was given, welded, cut to the domain, with its lines found.
pub struct Reference {
    pub x: Vec<V3>,
    pub tris: Vec<[u32; 3]>,
    normal: Vec<V3>,
    /// The part surface each triangle is of.
    pub patch: Vec<u32>,
    size: Vec<f64>,
    /// The region of each triangle: a piece of one surface with no sharp edge inside it.
    pub region: Vec<u32>,
    /// The edges on lines: the two points, the line, the finest size beside it.
    segs: Vec<([u32; 2], u32, f64)>,
    corner: Vec<bool>,
    /// The sides of the domain each line runs along, as bits (−x, +x, −y, …); 0 for most.
    pub curve_side: Vec<u8>,
    tri_bvh: Bvh,
    seg_bvh: Bvh,
    /// Where long triangles run together, the size that goes round the part there.
    finer: Option<Finer>,
}

fn unsupported(why: impl Into<String>) -> MeshError {
    MeshError::Topology(why.into())
}

/// The sides of the box `lo`..`hi` that `p` lies on, as bits.
pub(crate) fn sides_of(p: V3, lo: V3, hi: V3) -> u8 {
    (0..3).fold(0, |s, a| s | u8::from(p[a] == lo[a]) << (2 * a) | u8::from(p[a] == hi[a]) << (2 * a + 1))
}

impl Reference {
    /// `soup`: the triangles of every surface, with the surface each is of and the cell size on it.
    pub fn new(soup: &Soup, lo: V3, hi: V3) -> Result<Reference, MeshError> {
        let all = Aabb::of_points(soup.tris.iter().flatten());
        let length = (0..3).map(|a| all.hi[a] - all.lo[a]).fold(0.0, f64::max);
        if !(length.is_finite() && length > 0.0) {
            return Err(unsupported("the part has no size"));
        }
        let near = 1e-6 * length;
        let quantum = 1e-7 * length;
        let mut ids: HashMap<[i64; 3], u32> = HashMap::new();
        let mut seen: HashSet<[u32; 3]> = HashSet::new();
        let mut x: Vec<V3> = vec![];
        let (mut tris, mut patch, mut size) = (vec![], vec![], vec![]);
        for (t, &(k, h)) in soup.tris.iter().zip(&soup.from) {
            // what lies on a side of the domain to within rounding lies on it
            let mut poly: Vec<V3> = t.iter().map(|p| [0, 1, 2].map(|a| if (p[a] - lo[a]).abs() < near { lo[a] } else if (p[a] - hi[a]).abs() < near { hi[a] } else { p[a] })).collect();
            for a in 0..3 {
                poly = cut(&poly, a, lo[a], 1.0);
                poly = cut(&poly, a, hi[a], -1.0);
            }
            // a face lying on a side of the domain has no flow at it
            if poly.len() < 3 || poly.iter().fold(63, |s, &p| s & sides_of(p, lo, hi)) != 0 {
                continue;
            }
            let at: Vec<u32> = poly
                .iter()
                .map(|&p| {
                    *ids.entry(p.map(|v| (v / quantum).round() as i64)).or_insert_with(|| {
                        x.push(p);
                        x.len() as u32 - 1
                    })
                })
                .collect();
            for i in 1..at.len() - 1 {
                let t = [at[0], at[i], at[i + 1]];
                let mut sorted = t;
                sorted.sort_unstable();
                // a second copy of a triangle does not count
                if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] && seen.insert(sorted) {
                    tris.push(t);
                    patch.push(k);
                    size.push(h);
                }
            }
        }
        if tris.is_empty() {
            return Err(unsupported("no surface of the part lies inside the domain"));
        }
        face_outwards(&x, &mut tris, lo, hi);
        let normals: Vec<V3> = tris.iter().map(|t: &[u32; 3]| unit(normal_of(t.map(|p| x[p as usize])))).collect();
        let mut edges: HashMap<(u32, u32), Vec<(u32, bool)>> = HashMap::new();
        for (i, t) in tris.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                edges.entry(key(a, b)).or_default().push((i as u32, a < b));
            }
        }
        // How far the surface goes on flat from the middle of an edge of triangle `t`, square to it.
        let flat = |e: (u32, u32), t: u32, far: f64| {
            let (a, b) = (x[e.0 as usize], x[e.1 as usize]);
            let (n, from) = (normals[t as usize], scale(add(a, b), 0.5));
            let along = unit(sub(b, a));
            let mut way = cross(n, along);
            let third = |t: u32, e: (u32, u32)| tris[t as usize].into_iter().find(|&p| p != e.0 && p != e.1).unwrap_or(e.0);
            if dot(way, sub(x[third(t, e) as usize], from)) < 0.0 {
                way = scale(way, -1.0);
            }
            // out over the edge that the way crosses, one triangle after the other
            let (mut e, mut t) = (e, t);
            for _ in 0..200 {
                let c = third(t, e);
                let side = |p: u32| dot(sub(x[p as usize], from), along);
                let next = if (side(e.0) > 0.0) == (side(c) > 0.0) { key(e.1, c) } else { key(e.0, c) };
                let (u, v) = (side(next.0), side(next.1));
                let k = if u == v { 0.5 } else { (u / (u - v)).clamp(0.0, 1.0) };
                let d = dot(sub(add(x[next.0 as usize], scale(sub(x[next.1 as usize], x[next.0 as usize]), k)), from), way);
                if d >= far {
                    return true;
                }
                let Some(&(u, _)) = edges[&next].iter().find(|u| u.0 != t) else { return false };
                if dot(normals[u as usize], n) < FLAT.to_radians().cos() {
                    return false;
                }
                (e, t) = (next, u);
            }
            false
        };
        // the lines
        let (cos, slight) = (SHARP.to_radians().cos(), SLIGHT.to_radians().cos());
        let mut on_line: Vec<((u32, u32), f64, u8)> = vec![];
        let mut parent: Vec<u32> = (0..tris.len() as u32).collect();
        for (&e, ts) in &edges {
            let border = sides_of(x[e.0 as usize], lo, hi) & sides_of(x[e.1 as usize], lo, hi);
            let finest = ts.iter().map(|t| size[t.0 as usize]).fold(f64::INFINITY, f64::min);
            match ts[..] {
                [_] if border != 0 => on_line.push((e, finest, border)),
                [_] => return Err(unsupported("the part's surface is not closed")),
                [(i, up), (j, down)] if up != down => {
                    let (n, m) = (normals[i as usize], normals[j as usize]);
                    let turned = norm(n) > 0.0 && norm(m) > 0.0 && dot(n, m) < slight;
                    if patch[i as usize] != patch[j as usize] || (turned && (dot(n, m) < cos || flat(e, i, WIDE * finest) && flat(e, j, WIDE * finest))) {
                        on_line.push((e, finest, 0));
                    } else {
                        let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                        parent[a.max(b) as usize] = a.min(b);
                    }
                }
                _ => return Err(unsupported("parts of the surface touch along an edge, or face different ways")),
            }
        }
        on_line.sort_unstable_by_key(|e| e.0);
        let region: Vec<u32> = (0..tris.len() as u32).map(|i| root(&mut parent, i)).collect();
        // corners: where lines end, meet, or turn
        let mut at: HashMap<u32, Vec<usize>> = HashMap::new();
        for (i, (e, ..)) in on_line.iter().enumerate() {
            at.entry(e.0).or_default().push(i);
            at.entry(e.1).or_default().push(i);
        }
        let mut corner = vec![false; x.len()];
        let mut line: Vec<u32> = (0..on_line.len() as u32).collect();
        let mut around: Vec<(&u32, &Vec<usize>)> = at.iter().collect();
        around.sort_unstable();
        for (&v, es) in around {
            let far = |k: usize, v: u32| if on_line[k].0 .0 == v { on_line[k].0 .1 } else { on_line[k].0 .0 };
            let way = |k: usize, v: u32| unit(sub(x[far(k, v) as usize], x[v as usize]));
            // does the line go on straight from here, by way of its piece `k`?
            let straight = |k: usize| {
                let (first, mut k, mut p) = (way(k, v), k, v);
                for _ in 0..200 {
                    p = far(k, p);
                    if dot(sub(x[p as usize], x[v as usize]), first) >= WIDE * on_line[k].1 {
                        return true;
                    }
                    let [a, b] = at[&p][..] else { return false };
                    k = if a == k { b } else { a };
                    if dot(way(k, p), first) < FLAT.to_radians().cos() {
                        return false;
                    }
                }
                false
            };
            let turns = |i: usize, j: usize| {
                let on = -dot(way(i, v), way(j, v));
                on < CORNER_TURN.to_radians().cos() || on < slight && straight(i) && straight(j)
            };
            if es.len() != 2 || on_line[es[0]].2 != on_line[es[1]].2 || turns(es[0], es[1]) {
                corner[v as usize] = true;
            } else {
                let (a, b) = (root(&mut line, es[0] as u32), root(&mut line, es[1] as u32));
                line[a.max(b) as usize] = a.min(b);
            }
        }
        let mut curve_side = vec![0; on_line.len()];
        let segs: Vec<([u32; 2], u32, f64)> = (0..on_line.len())
            .map(|i| {
                let (e, h, s) = on_line[i];
                let c = root(&mut line, i as u32);
                curve_side[c as usize] = s;
                ([e.0, e.1], c, h)
            })
            .collect();
        let tri_bvh = Bvh::new(tris.iter().map(|t: &[u32; 3]| Aabb::of_points(t.map(|p| x[p as usize]).iter())).collect());
        let seg_bvh = Bvh::new(segs.iter().map(|s| Aabb::of_points(s.0.map(|p| x[p as usize]).iter())).collect());
        let mut r = Reference { x, tris, normal: normals, patch, size, region, segs, corner, curve_side, tri_bvh, seg_bvh, finer: None };
        if r.crosses_itself() {
            return Err(unsupported("parts of the surface run through each other"));
        }
        r.bends(&edges);
        Ok(r)
    }

    /// How far it is from `c` on triangle `i` to where the surface has turned by `TURN`, if less than `h`.
    /// With `about` only a turn about that direction counts.
    fn turn(&self, edges: &HashMap<(u32, u32), Vec<(u32, bool)>>, i: usize, c: V3, h: f64, about: Option<V3>) -> Option<f64> {
        // outwards from the triangle, the nearest first
        let mut next = BinaryHeap::from([(std::cmp::Reverse(0u64), i as u32)]);
        let mut seen = HashSet::from([i as u32]);
        while let Some((std::cmp::Reverse(d), t)) = next.pop() {
            let n = self.normal[t as usize];
            if dot(n, self.normal[i]) < TURN.to_radians().cos() && norm(n) > 0.0 && about.is_none_or(|e| dot(n, e).abs() < 0.5) {
                return Some(d as f64 * 1e-6 * h);
            }
            let v = self.tris[t as usize];
            for e in [key(v[0], v[1]), key(v[1], v[2]), key(v[2], v[0])] {
                for &(u, _) in &edges[&e] {
                    if self.region[u as usize] == self.region[i] && seen.insert(u) {
                        let d = norm(sub(closest_on_triangle(c, &self.tri(u as usize)), c));
                        if d < h {
                            next.push((std::cmp::Reverse((d / h * 1e6) as u64), u));
                        }
                    }
                }
            }
        }
        None
    }

    /// Smaller cells where the surface or a line turns within less than one: a triangle across the
    /// nose of a wing would cut it off, and the layers on its two sides would run apart.
    fn bends(&mut self, edges: &HashMap<(u32, u32), Vec<(u32, bool)>>) {
        use rayon::prelude::*;
        let cos = TURN.to_radians().cos();
        let least = |s: f64, h: f64| h.min(s.max(BENT * h));
        // of small triangles that lie together and face alike, one speaks for all
        let centre = |i: usize| self.tri(i).iter().fold([0.0; 3], |s, &p| add(s, scale(p, 1.0 / 3.0)));
        let mut alike: HashMap<(u32, [i64; 3], [i64; 3]), Vec<u32>> = HashMap::new();
        for i in 0..self.tris.len() {
            let g = 0.25 * BENT * self.size[i];
            let large = norm(normal_of(self.tri(i))) > g * g;
            let place = if large { [i as i64, i64::MAX, 0] } else { centre(i).map(|v| (v / g).floor() as i64) };
            alike.entry((self.region[i], place, self.normal[i].map(|v| (4.0 * v).round() as i64))).or_default().push(i as u32);
        }
        let sizes: Vec<(Vec<u32>, f64)> = alike
            .into_values()
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|group| {
                let i = group[0] as usize;
                let h = self.size[i];
                let s = self.turn(edges, i, centre(i), h, None).map_or(h, |d| least(d, h));
                (group, s)
            })
            .collect();
        // the long triangles of a cone run from where it is wide to where it is narrower than a cell: from the
        // narrow ends of their sides, as far as it is
        let mut near: Vec<(V3, f64)> = vec![];
        let mut seen = HashSet::new();
        for i in 0..self.tris.len() {
            let (v, h) = (self.tris[i], self.size[i]);
            let step = BENT * h;
            for (a, b) in [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] {
                let [p, q] = [a, b].map(|p| self.x[p as usize]);
                let l = norm(sub(q, p));
                let round = |&(u, _): &(u32, bool)| u as usize != i && self.region[u as usize] == self.region[i] && dot(self.normal[u as usize], self.normal[i]) < 1.0 - 1e-6;
                if l < h || !edges[&key(a, b)].iter().any(round) {
                    continue;
                }
                let turn = |c: V3| self.turn(edges, i, c, h, Some(scale(sub(q, p), 1.0 / l)));
                let (from, to) = match (turn(p), turn(q)) {
                    (Some(_), None) => (p, q),
                    (None, Some(_)) => (q, p),
                    _ => continue,
                };
                for k in 0..=(l / step) as usize {
                    let c = add(from, scale(sub(to, from), k as f64 * step / l));
                    // of those that lie together and face alike, one speaks for all
                    if !seen.insert((self.region[i], c.map(|v| (v / step).floor() as i64), self.normal[i].map(|v| (4.0 * v).round() as i64))) {
                        continue;
                    }
                    let Some(d) = turn(c) else { break };
                    near.push((c, d.max(Finer::LEAST * h)));
                }
            }
        }
        self.finer = Finer::new(near);
        for (group, h) in sizes {
            group.into_iter().for_each(|i| self.size[i as usize] = self.size[i as usize].min(h));
        }
        let mut at: HashMap<u32, Vec<u32>> = HashMap::new();
        for (i, s) in self.segs.iter().enumerate() {
            s.0.iter().for_each(|&p| at.entry(p).or_default().push(i as u32));
        }
        let sizes: Vec<f64> = (0..self.segs.len())
            .into_par_iter()
            .map(|i| {
                let (ends, _, h) = self.segs[i];
                let [a, b] = ends.map(|p| self.x[p as usize]);
                let (mid, mut s) = (scale(add(a, b), 0.5), h);
                for (from, to) in [(ends[0], ends[1]), (ends[1], ends[0])] {
                    let way = unit(sub(self.x[to as usize], self.x[from as usize]));
                    let (mut on, mut p) = (i as u32, to);
                    while !self.corner[p as usize] {
                        let Some(&j) = at[&p].iter().find(|&&j| j != on) else { break };
                        let v = self.segs[j as usize].0;
                        let q = if v[0] == p { v[1] } else { v[0] };
                        let d = norm(sub(closest_on_segment(mid, self.x[p as usize], self.x[q as usize]), mid));
                        if d >= h || j as usize == i {
                            break;
                        }
                        if dot(way, unit(sub(self.x[q as usize], self.x[p as usize]))) < cos {
                            s = s.min(least(d, h));
                            break;
                        }
                        (on, p) = (j, q);
                    }
                }
                s
            })
            .collect();
        for (s, h) in self.segs.iter_mut().zip(sizes) {
            s.2 = h;
        }
    }

    pub fn tri(&self, i: usize) -> [V3; 3] {
        self.tris[i].map(|p| self.x[p as usize])
    }

    /// Does an edge of the surface go through a triangle it has no point in common with, by more than
    /// parts that were made one can be off where they meet?
    fn crosses_itself(&self) -> bool {
        use rayon::prelude::*;
        let all = Aabb::of_points(self.x.iter());
        let off = 5e-5 * (0..3).map(|a| all.hi[a] - all.lo[a]).fold(0.0, f64::max);
        (0..self.tris.len()).into_par_iter().any(|i| {
            let (t, p) = (self.tris[i], self.tri(i));
            let mut hit = false;
            self.tri_bvh.query_box(&Aabb::of_points(p.iter()), |j| {
                if hit || i == j || self.tris[j].iter().any(|q| t.contains(q)) {
                    return;
                }
                let q = self.tri(j);
                let off = off * norm(normal_of(q));
                hit = (0..3).any(|k| {
                    let (a, b) = (p[k], p[(k + 1) % 3]);
                    let (s, r) = (side(q[0], q[1], q[2], a), side(q[0], q[1], q[2], b));
                    if s * r >= 0.0 || s.abs().min(r.abs()) < off {
                        return false;
                    }
                    let o = [0, 1, 2].map(|e| side(a, b, q[e], q[(e + 1) % 3]));
                    o.iter().all(|&v| v >= 0.0) || o.iter().all(|&v| v <= 0.0)
                });
            });
            hit
        })
    }

    /// The nearest point to `p` of the triangles `wanted`, and which triangle; the search starts
    /// with the distance `r`.
    pub fn nearest(&self, p: V3, r: f64, wanted: impl Fn(usize) -> bool) -> Option<(V3, usize)> {
        search(&self.tri_bvh, p, r, |i| wanted(i).then(|| closest_on_triangle(p, &self.tri(i))))
    }

    /// The nearest place of a region that faces about the way `way` does: at a thin trailing edge the
    /// other side of the same smooth surface may be the nearer one.
    pub fn on_region(&self, region: u32, p: V3, way: V3, r: f64) -> Option<(V3, f64)> {
        self.nearest(p, r, |i| self.region[i] == region && dot(self.normal[i], way) > 0.3).map(|(q, i)| (q, self.size[i]))
    }

    /// The nearest place of any line.
    pub fn on_line(&self, p: V3, r: f64) -> Option<V3> {
        search(&self.seg_bvh, p, r, |i| Some(closest_on_segment(p, self.x[self.segs[i].0[0] as usize], self.x[self.segs[i].0[1] as usize]))).map(|q| q.0)
    }

    fn on_curve(&self, curve: u32, p: V3, r: f64) -> Option<(V3, f64)> {
        let near = search(&self.seg_bvh, p, r, |i| (self.segs[i].1 == curve).then(|| closest_on_segment(p, self.x[self.segs[i].0[0] as usize], self.x[self.segs[i].0[1] as usize])));
        near.map(|(q, i)| (q, self.segs[i].2))
    }
}

fn search(bvh: &Bvh, p: V3, r: f64, at: impl Fn(usize) -> Option<V3>) -> Option<(V3, usize)> {
    let all = bvh.bounds();
    let far = 2.0 * (all.diagonal() + norm(sub(all.centre(), p)));
    let mut r = r.max(1e-9 * far);
    loop {
        let mut best: Option<(f64, V3, usize)> = None;
        bvh.query_box(&Aabb { lo: p.map(|v| v - r), hi: p.map(|v| v + r) }, |i| {
            if let Some(q) = at(i) {
                let d = norm(sub(q, p));
                if d <= r && best.is_none_or(|b| d < b.0 || (d == b.0 && i < b.2)) {
                    best = Some((d, q, i));
                }
            }
        });
        if let Some((_, q, i)) = best {
            return Some((q, i));
        }
        if r > far {
            return None;
        }
        r *= 3.0;
    }
}

/// Turn the triangles of each piece of the surface the same way, and out of the solid. What closes a
/// piece at the sides of the domain is not there, and has no part in its volume seen from a point
/// on those sides.
fn face_outwards(x: &[V3], tris: &mut [[u32; 3]], lo: V3, hi: V3) {
    let mut edges: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        for k in 0..3 {
            edges.entry(key(t[k], t[(k + 1) % 3])).or_default().push(i as u32);
        }
    }
    let runs = |t: [u32; 3], a: u32, b: u32| (0..3).any(|k| t[k] == a && t[(k + 1) % 3] == b);
    let mut done = vec![false; tris.len()];
    for first in 0..tris.len() {
        if done[first] {
            continue;
        }
        done[first] = true;
        let mut piece = vec![first];
        let (mut k, mut open) = (0, 0u8);
        while k < piece.len() {
            let t = tris[piece[k]];
            k += 1;
            for e in 0..3 {
                let (a, b) = (t[e], t[(e + 1) % 3]);
                let on = &edges[&key(a, b)];
                if on.len() == 1 {
                    open |= sides_of(x[a as usize], lo, hi) & sides_of(x[b as usize], lo, hi);
                }
                for &u in on.iter().filter(|_| on.len() == 2) {
                    if !done[u as usize] {
                        done[u as usize] = true;
                        if runs(tris[u as usize], a, b) {
                            tris[u as usize].swap(1, 2);
                        }
                        piece.push(u as usize);
                    }
                }
            }
        }
        let from = [0, 1, 2].map(|a| if open >> (2 * a + 1) & 1 == 1 { hi[a] } else { lo[a] });
        let volume: f64 = piece.iter().map(|&t| tris[t].map(|p| sub(x[p as usize], from))).map(|p| dot(p[0], cross(p[1], p[2]))).sum();
        if volume < 0.0 {
            for t in piece {
                tris[t].swap(1, 2);
            }
        }
    }
}

fn root(parent: &mut [u32], mut i: u32) -> u32 {
    while parent[i as usize] != i {
        parent[i as usize] = parent[parent[i as usize] as usize];
        i = parent[i as usize];
    }
    i
}

/// The part of the polygon where `sign * (p[a] - at)` is not below zero. The point on an edge does
/// not depend on which way the edge runs, so that neighbours are cut alike.
pub(crate) fn cut(poly: &[V3], a: usize, at: f64, sign: f64) -> Vec<V3> {
    let d = |p: V3| sign * (p[a] - at);
    let mut out = vec![];
    for i in 0..poly.len() {
        let (p, q) = (poly[i], poly[(i + 1) % poly.len()]);
        if d(p) >= 0.0 {
            out.push(p);
        }
        if d(p) * d(q) < 0.0 {
            let (u, w) = if p < q { (p, q) } else { (q, p) };
            let s = d(u) / (d(u) - d(w));
            let mut c = add(u, scale(sub(w, u), s));
            c[a] = at;
            out.push(c);
        }
    }
    out
}

/// What a point of the surface mesh may do.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hold {
    /// Slide on its region.
    Region(u32),
    /// Slide along its line.
    Curve(u32),
    /// Stay.
    Corner,
}

/// A surface mesh of triangles that can be changed bit by bit.
#[derive(Clone)]
pub struct SurfaceMesh {
    pub x: Vec<V3>,
    pub hold: Vec<Hold>,
    /// The size asked for at each point.
    pub h: Vec<f64>,
    pub tris: Vec<[u32; 3]>,
    pub region: Vec<u32>,
    pub alive: Vec<bool>,
    /// The way each triangle faces; what it was cut from says so while it is too thin to tell.
    way: Vec<V3>,
    /// The triangles round each point.
    pub of: Vec<Vec<u32>>,
    /// The edges on lines, and which line.
    pub lines: HashMap<(u32, u32), u32>,
}

impl SurfaceMesh {
    pub fn tri(&self, t: u32) -> [V3; 3] {
        self.tris[t as usize].map(|p| self.x[p as usize])
    }

    pub fn live(&self) -> impl Iterator<Item = u32> + '_ {
        (0..self.tris.len() as u32).filter(|&t| self.alive[t as usize])
    }

    /// The triangles on edge `a`–`b`.
    pub fn on_edge(&self, a: u32, b: u32) -> Vec<u32> {
        self.of[a as usize].iter().copied().filter(|&t| self.tris[t as usize].contains(&b)).collect()
    }

    /// Which corner of `t` `p` is.
    fn at(&self, t: u32, p: u32) -> usize {
        self.tris[t as usize].iter().position(|&q| q == p).unwrap_or(0)
    }

    pub fn third(&self, t: u32, a: u32, b: u32) -> u32 {
        self.tris[t as usize].iter().copied().find(|&p| p != a && p != b).unwrap_or(a)
    }

    pub fn round(&self, a: u32) -> Vec<u32> {
        let mut n: Vec<u32> = self.of[a as usize].iter().flat_map(|&t| self.tris[t as usize]).filter(|&p| p != a).collect();
        n.sort_unstable();
        n.dedup();
        n
    }

    pub fn edges(&self) -> Vec<(u32, u32)> {
        let mut e: Vec<(u32, u32)> = self.live().flat_map(|t| { let v = self.tris[t as usize]; [key(v[0], v[1]), key(v[1], v[2]), key(v[2], v[0])] }).collect();
        e.sort_unstable();
        e.dedup();
        e
    }

    pub fn is_line(&self, a: u32, b: u32) -> bool {
        self.lines.contains_key(&key(a, b))
    }

    fn ratio(&self, a: u32, b: u32) -> f64 {
        norm(sub(self.x[a as usize], self.x[b as usize])) / (0.5 * (self.h[a as usize] + self.h[b as usize]))
    }

    fn put(&mut self, t: [u32; 3], region: u32, way: V3) -> u32 {
        let id = self.tris.len() as u32;
        self.tris.push(t);
        self.way.push(way);
        self.region.push(region);
        self.alive.push(true);
        for p in t {
            self.of[p as usize].push(id);
        }
        self.look(id);
        id
    }

    /// Take the way of a triangle from its corners, unless it is too thin or turned over.
    fn look(&mut self, t: u32) {
        let v = self.tri(t);
        let n = normal_of(v);
        if norm(n) > THIN * longest(v).powi(2) && dot(n, self.way[t as usize]) > 0.0 {
            self.way[t as usize] = unit(n);
        }
    }

    pub fn drop(&mut self, t: u32) {
        self.alive[t as usize] = false;
        for p in self.tris[t as usize] {
            self.of[p as usize].retain(|&u| u != t);
        }
    }

    /// Another point where `p` is, with no triangles yet.
    pub fn copy(&mut self, p: u32) -> u32 {
        let p = p as usize;
        self.x.push(self.x[p]);
        self.h.push(self.h[p]);
        self.hold.push(self.hold[p]);
        self.of.push(vec![]);
        self.x.len() as u32 - 1
    }

    /// Give triangle `t` the corners `v`, which lie where its own do.
    pub fn replace(&mut self, t: u32, v: [u32; 3]) {
        self.drop(t);
        self.alive[t as usize] = true;
        self.tris[t as usize] = v;
        for p in v {
            self.of[p as usize].push(t);
        }
    }

    /// Add a triangle without area; its number.
    pub fn append(&mut self, v: [u32; 3], region: u32) -> u32 {
        self.put(v, region, [0.0; 3])
    }

    /// Split edge `a`–`b` at `at`; the new point's number.
    pub fn split(&mut self, a: u32, b: u32, at: V3, h: f64) -> u32 {
        let m = self.x.len() as u32;
        let on = self.on_edge(a, b);
        let line = self.lines.remove(&key(a, b));
        self.x.push(at);
        self.h.push(h);
        self.of.push(vec![]);
        self.hold.push(match line {
            Some(c) => Hold::Curve(c),
            None => Hold::Region(on.first().map_or(0, |&t| self.region[t as usize])),
        });
        if let Some(c) = line {
            self.lines.insert(key(a, m), c);
            self.lines.insert(key(m, b), c);
        }
        for t in on {
            let (v, r, w) = (self.tris[t as usize], self.region[t as usize], self.way[t as usize]);
            self.drop(t);
            self.put(v.map(|p| if p == b { m } else { p }), r, w);
            self.put(v.map(|p| if p == a { m } else { p }), r, w);
        }
        m
    }

    /// The two triangles edge `a`–`b` would have after a flip, when it can be flipped.
    pub fn flipped(&self, a: u32, b: u32) -> Option<([u32; 2], [[u32; 3]; 2])> {
        let on = self.on_edge(a, b);
        if on.len() != 2 || self.is_line(a, b) {
            return None;
        }
        // the triangle that runs from a to b, and the other
        let runs = |t: u32| { let v = self.tris[t as usize]; (0..3).any(|k| v[k] == a && v[(k + 1) % 3] == b) };
        let (t, u) = if runs(on[0]) { (on[0], on[1]) } else { (on[1], on[0]) };
        let (c, d) = (self.third(t, a, b), self.third(u, a, b));
        if c == d || self.of[c as usize].iter().any(|&w| self.tris[w as usize].contains(&d)) {
            return None;
        }
        Some(([t, u], [[a, d, c], [d, b, c]]))
    }

    pub fn flip(&mut self, a: u32, b: u32) -> bool {
        let Some((on, new)) = self.flipped(a, b) else { return false };
        let r = self.region[on[0] as usize];
        let w = unit(add(self.way[on[0] as usize], self.way[on[1] as usize]));
        for t in on {
            self.drop(t);
        }
        for t in new {
            self.put(t, r, w);
        }
        true
    }

    /// The way `tris` face on the whole.
    fn facing(&self, tris: &[u32]) -> V3 {
        unit(tris.iter().fold([0.0; 3], |s, &t| add(s, self.way[t as usize])))
    }

    /// Would the triangles round `a` stay turned the same way with `a` at `to`, and well shaped, or no
    /// thinner than the thinnest of them is? The parts can come with bundles of needles, which are
    /// thinned out one by one.
    fn may_move(&self, a: u32, to: V3, skip: Option<u32>) -> bool {
        let shape = |v: [V3; 3]| norm(normal_of(v)) / longest(v).powi(2);
        let least = self.of[a as usize].iter().map(|&t| shape(self.tri(t))).fold(THIN, f64::min);
        self.of[a as usize].iter().filter(|&&t| skip.is_none_or(|b| !self.tris[t as usize].contains(&b))).all(|&t| {
            let old = self.tri(t);
            let v = self.tris[t as usize];
            let new = [0, 1, 2].map(|k| if v[k] == a { to } else { old[k] });
            let n = normal_of(new);
            norm(n) > least * longest(new).powi(2) && dot(n, self.way[t as usize]) > 0.7 * norm(n)
        })
    }

    /// Take `a` out by moving it onto its neighbour `b`, when the surface stays what it is.
    fn collapse(&mut self, a: u32, b: u32) -> bool {
        let line = self.lines.get(&key(a, b)).copied();
        let free = match self.hold[a as usize] {
            Hold::Corner => false,
            Hold::Curve(_) => line.is_some(),
            Hold::Region(_) => true,
        };
        if !free {
            return false;
        }
        let on = self.on_edge(a, b);
        let (na, nb) = (self.round(a), self.round(b));
        if na.iter().filter(|p| nb.contains(p)).count() != on.len() || na.len() < 3 {
            return false;
        }
        // the points beside the edge keep enough triangles
        if on.iter().any(|&t| self.of[self.third(t, a, b) as usize].len() <= 3) {
            return false;
        }
        if na.iter().any(|&p| p != b && self.ratio(p, b) > 1.4) || !self.may_move(a, self.x[b as usize], Some(b)) {
            return false;
        }
        // the line goes on from b to a's other neighbour on it
        if let Some(c) = line {
            let next: Vec<u32> = na.iter().copied().filter(|&p| p != b && self.is_line(a, p)).collect();
            if next.len() != 1 || self.is_line(b, next[0]) {
                return false;
            }
            self.lines.remove(&key(a, b));
            self.lines.remove(&key(a, next[0]));
            self.lines.insert(key(b, next[0]), c);
        }
        for t in on {
            self.drop(t);
        }
        for t in self.of[a as usize].clone() {
            let (v, r, w) = (self.tris[t as usize], self.region[t as usize], self.way[t as usize]);
            self.drop(t);
            self.put(v.map(|p| if p == a { b } else { p }), r, w);
        }
        true
    }

    /// The angle opposite edge `a`–`b` in triangle `t`, radians.
    fn opposite(&self, t: u32, a: u32, b: u32) -> f64 {
        angle(self.x[self.third(t, a, b) as usize], self.x[a as usize], self.x[b as usize])
    }

    /// Only the triangles and points in use, numbered afresh.
    pub fn compact(&mut self) {
        let mut new = vec![u32::MAX; self.x.len()];
        let mut n = 0;
        for p in 0..self.x.len() {
            if !self.of[p].is_empty() {
                new[p] = n as u32;
                self.x[n] = self.x[p];
                self.h[n] = self.h[p];
                self.hold[n] = self.hold[p];
                n += 1;
            }
        }
        self.x.truncate(n);
        self.h.truncate(n);
        self.hold.truncate(n);
        let live: Vec<u32> = self.live().collect();
        self.tris = live.iter().map(|&t| self.tris[t as usize].map(|p| new[p as usize])).collect();
        self.region = live.iter().map(|&t| self.region[t as usize]).collect();
        self.way = live.iter().map(|&t| self.way[t as usize]).collect();
        self.alive = vec![true; live.len()];
        self.of = vec![vec![]; n];
        for (i, t) in self.tris.iter().enumerate() {
            for &p in t {
                self.of[p as usize].push(i as u32);
            }
        }
        self.lines = self.lines.iter().map(|(&(a, b), &c)| (key(new[a as usize], new[b as usize]), c)).collect();
    }
}

fn longest(t: [V3; 3]) -> f64 {
    (0..3).map(|k| norm(sub(t[k], t[(k + 1) % 3]))).fold(0.0, f64::max)
}

/// The angle at `p` between `a` and `b`, radians.
pub(crate) fn angle(p: V3, a: V3, b: V3) -> f64 {
    let (u, v) = (sub(a, p), sub(b, p));
    norm(cross(u, v)).atan2(dot(u, v))
}

/// A triangle whose doubled area is a smaller share than this of its longest side squared is thin.
const THIN: f64 = 0.02;

/// How fast the size of the triangles may change along the surface.
const GRADING: f64 = 0.2;

/// Rounds of splitting, collapsing, flipping and sliding.
const ROUNDS: usize = 12;

/// Places with smaller cells than those asked for.
struct Finer {
    at: Vec<(V3, f64)>,
    bvh: Bvh,
}

impl Finer {
    /// The size of the cells for the room between two walls.
    const SHARE: f64 = 0.7;
    /// The smallest size there, for that asked for.
    const LEAST: f64 = 0.125;

    fn new(at: Vec<(V3, f64)>) -> Option<Finer> {
        (!at.is_empty()).then(|| Finer { bvh: Bvh::new(at.iter().map(|a| Aabb { lo: a.0, hi: a.0 }).collect()), at })
    }

    /// Where two walls face each other nearer than their cells are wide, the size that fits.
    ///
    /// The layers of both walls and a row of cells between them share that room. With wall cells wider
    /// than it, those of one wall would reach through the layers of the other.
    fn narrow(m: &SurfaceMesh) -> Option<Finer> {
        use rayon::prelude::*;
        let live: Vec<u32> = m.live().collect();
        let bvh = Bvh::new(live.iter().map(|&t| Aabb::of_points(m.tri(t).iter())).collect());
        let at = (0..m.x.len() as u32)
            .into_par_iter()
            .filter(|&p| matches!(m.hold[p as usize], Hold::Region(_)) && !m.of[p as usize].is_empty())
            .filter_map(|p| {
                let (x, h) = (m.x[p as usize], m.h[p as usize]);
                let n = m.facing(&m.of[p as usize]);
                let mut room = f64::INFINITY;
                bvh.query_ray(x, n, h / Self::SHARE, |k| {
                    let t = live[k];
                    // a wall that looks back at this one
                    if !m.tris[t as usize].contains(&p) && dot(n, unit(normal_of(m.tri(t)))) < -0.8 {
                        room = room.min(super::stack::ray(x, n, m.tri(t)).unwrap_or(f64::INFINITY));
                    }
                });
                (room * Self::SHARE < h).then(|| (x, (Self::SHARE * room).max(Self::LEAST * h)))
            })
            .collect();
        Finer::new(at)
    }

    /// `h`, or less near one of them.
    fn limit(&self, p: V3, h: f64) -> f64 {
        let r = h / GRADING;
        let mut out = h;
        self.bvh.query_box(&Aabb { lo: p.map(|v| v - r), hi: p.map(|v| v + r) }, |i| {
            let (x, s) = self.at[i];
            out = out.min(s + GRADING * norm(sub(x, p)));
        });
        out
    }
}

/// An even mesh of the reference surface.
pub fn remesh(r: &Reference, most: usize, progress: &Progress) -> Result<SurfaceMesh, MeshError> {
    let n = r.x.len();
    let mut m = SurfaceMesh {
        x: r.x.clone(),
        hold: vec![Hold::Corner; n],
        h: vec![f64::INFINITY; n],
        tris: r.tris.clone(),
        region: r.region.clone(),
        alive: vec![true; r.tris.len()],
        way: r.normal.clone(),
        of: vec![vec![]; n],
        lines: r.segs.iter().map(|s| (key(s.0[0], s.0[1]), s.1)).collect(),
    };
    for (i, t) in r.tris.iter().enumerate() {
        for &p in t {
            m.of[p as usize].push(i as u32);
            m.h[p as usize] = m.h[p as usize].min(r.size[i]);
            if !r.corner[p as usize] {
                m.hold[p as usize] = Hold::Region(r.region[i]);
            }
        }
    }
    for s in &r.segs {
        for p in s.0 {
            if !r.corner[p as usize] {
                m.hold[p as usize] = Hold::Curve(s.1);
            }
        }
    }
    if let Some(f) = &r.finer {
        (0..n).for_each(|p| m.h[p] = f.limit(m.x[p], m.h[p]));
    }
    // the place on the part for a point at `p`; there is none across the tip of a cone, say
    let place = |narrow: &Option<Finer>, hold: Hold, p: V3, way: V3, h: f64| {
        let (p, h) = match hold {
            Hold::Region(g) => r.on_region(g, p, way, 0.2 * h),
            Hold::Curve(c) => r.on_curve(c, p, 0.2 * h),
            Hold::Corner => None,
        }?;
        Some((p, [&r.finer, narrow].into_iter().flatten().fold(h, |h, n| n.limit(p, h))))
    };
    let mut narrow: Option<Finer> = None;
    loop {
        for round in 0..ROUNDS {
            progress.check()?;
            // the size changes gently
            let edges = m.edges();
            for _ in 0..50 {
                let mut changed = false;
                for &(a, b) in &edges {
                    let l = GRADING * norm(sub(m.x[a as usize], m.x[b as usize]));
                    for (a, b) in [(a, b), (b, a)] {
                        if m.h[a as usize] > (m.h[b as usize] + l) * 1.0001 {
                            m.h[a as usize] = m.h[b as usize] + l;
                            changed = true;
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
            // split what is too long, the longest first
            let rank = |v: f64| (v * 1e6) as u64;
            let mut long: BinaryHeap<(u64, u32, u32)> = edges.iter().filter(|e| m.ratio(e.0, e.1) > 4.0 / 3.0).map(|&(a, b)| (rank(m.ratio(a, b)), a, b)).collect();
            // those that stay whole, for want of a place at their middle
            let mut whole: HashSet<(u32, u32)> = HashSet::new();
            while let Some((_, a, b)) = long.pop() {
                let on = m.on_edge(a, b);
                if on.is_empty() || m.ratio(a, b) <= 4.0 / 3.0 {
                    continue;
                }
                let l = norm(sub(m.x[a as usize], m.x[b as usize]));
                // the other two sides of a triangle whose longest stays whole would be split in turn without
                // end: from the middle of one to the far end of the other is as far as before
                let beside = |t: u32| { let c = m.third(t, a, b); [key(a, c), key(b, c)] };
                if on.iter().flat_map(|&t| beside(t)).any(|e| whole.contains(&e) && norm(sub(m.x[e.0 as usize], m.x[e.1 as usize])) >= l) {
                    whole.insert((a, b));
                    continue;
                }
                if m.x.len() > most {
                    return Err(unsupported(format!("the surface needs more than {most} points at this cell size")));
                }
                let mid = scale(add(m.x[a as usize], m.x[b as usize]), 0.5);
                let hold = match m.lines.get(&(a, b)) {
                    Some(&c) => Hold::Curve(c),
                    None => Hold::Region(m.region[on[0] as usize]),
                };
                let to = place(&narrow, hold, mid, m.facing(&on), m.h[a as usize].min(m.h[b as usize]));
                // an edge across the tip of a cone: the place next to its middle can be one of its ends
                let Some((at, h)) = to.filter(|to| norm(sub(to.0, mid)) <= 0.45 * l) else {
                    whole.insert((a, b));
                    continue;
                };
                let h = h.min(m.h[a as usize].min(m.h[b as usize]) + GRADING * 0.5 * l);
                // the points round it follow at once: with smaller triangles only on one side, a point on
                // a flat triangle's long side would be split from its ends without end
                let mut lower = vec![m.split(a, b, at, h)];
                while let Some(p) = lower.pop() {
                    for q in m.round(p) {
                        let most = m.h[p as usize] + GRADING * norm(sub(m.x[p as usize], m.x[q as usize]));
                        if m.h[q as usize] > most * 1.0001 {
                            m.h[q as usize] = most;
                            lower.push(q);
                        }
                        let k = m.ratio(p, q);
                        if k > 4.0 / 3.0 {
                            long.push((rank(k), p.min(q), p.max(q)));
                        }
                    }
                }
            }
            progress.check()?;
            // collapse what is too short, the shortest first
            let mut short: Vec<(f64, u32, u32)> = m.edges().into_iter().map(|(a, b)| (m.ratio(a, b), a, b)).filter(|e| e.0 < 0.75).collect();
            short.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
            for (_, a, b) in short {
                if m.on_edge(a, b).is_empty() || m.ratio(a, b) >= 0.75 {
                    continue;
                }
                if !m.collapse(a, b) {
                    m.collapse(b, a);
                }
            }
            // flip: for even numbers of neighbours first, for a Delaunay surface at the end
            let late = round + 5 >= ROUNDS;
            for _ in 0..if late { 6 } else { 1 } {
                let mut flips = 0;
                for (a, b) in m.edges() {
                    flips += usize::from(better_flipped(&m, a, b, late) && m.flip(a, b));
                }
                if flips == 0 {
                    break;
                }
            }
            // slide
            for _ in 0..3 {
                for p in 0..m.x.len() as u32 {
                    if m.of[p as usize].is_empty() {
                        continue;
                    }
                    let here = m.x[p as usize];
                    let round: Vec<u32> = match m.hold[p as usize] {
                        Hold::Corner => continue,
                        Hold::Curve(_) => m.round(p).into_iter().filter(|&q| m.is_line(p, q)).collect(),
                        Hold::Region(_) => m.round(p),
                    };
                    // the middle of the neighbours, those with small triangles weighing more
                    let (mut s, mut w) = ([0.0; 3], 0.0);
                    for &q in &round {
                        let k = 1.0 / m.h[q as usize];
                        s = add(s, scale(m.x[q as usize], k));
                        w += k;
                    }
                    let mid = scale(s, 1.0 / w);
                    let way = m.facing(&m.of[p as usize]);
                    let Some((to, h)) = place(&narrow, m.hold[p as usize], mid, way, m.h[p as usize]) else { continue };
                    for part in [1.0, 0.5, 0.2] {
                        let to = if part == 1.0 { Some(to) } else { place(&narrow, m.hold[p as usize], add(here, scale(sub(to, here), part)), way, h).map(|q| q.0) };
                        let Some(to) = to else { continue };
                        if m.may_move(p, to, None) {
                            m.x[p as usize] = to;
                            for t in m.of[p as usize].clone() {
                                m.look(t);
                            }
                            break;
                        }
                    }
                    m.h[p as usize] = h;
                }
            }
        }
        // what the last slide left crowded: points with three triangles, points close together and
        // points close to the edge across a triangle
        for _ in 0..10 {
            let mut taken = 0;
            for p in 0..m.x.len() as u32 {
                if !matches!(m.hold[p as usize], Hold::Region(_)) || m.of[p as usize].is_empty() {
                    continue;
                }
                let mut to: Vec<(f64, u32)> = m.round(p).into_iter().map(|q| (m.ratio(p, q), q)).collect();
                to.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
                let low = m.of[p as usize].iter().any(|&t| { let v = m.tri(t); norm(normal_of(v)) < 0.35 * m.h[p as usize] * longest(v) && longest(v) == norm(sub(v[(m.at(t, p) + 1) % 3], v[(m.at(t, p) + 2) % 3])) });
                if to.len() == 3 || to[0].0 < 0.5 || low {
                    taken += usize::from(to.into_iter().any(|(_, q)| m.collapse(p, q)));
                }
            }
            for (a, b) in m.edges() {
                taken += usize::from(better_flipped(&m, a, b, true) && m.flip(a, b));
            }
            if taken == 0 {
                break;
            }
        }
        // once more with smaller triangles where another wall is near ahead
        if narrow.is_some() {
            break;
        }
        match Finer::narrow(&m) {
            Some(n) => narrow = Some(n),
            None => break,
        }
        for p in 0..m.x.len() {
            m.h[p] = narrow.as_ref().map_or(m.h[p], |n| n.limit(m.x[p], m.h[p]));
        }
    }
    m.compact();
    Ok(m)
}

fn better_flipped(m: &SurfaceMesh, a: u32, b: u32, delaunay: bool) -> bool {
    let Some((on, new)) = m.flipped(a, b) else { return false };
    let (c, d) = (new[0][2], new[0][1]);
    // the four corners must make a convex and nearly flat patch
    let n = on.map(|t| normal_of(m.tri(t)));
    let k = new.map(|t| normal_of(t.map(|p| m.x[p as usize])));
    let mean = unit(add(unit(n[0]), unit(n[1])));
    if k.iter().any(|&v| dot(unit(v), mean) < 0.8 || norm(v) < 1e-3 * (norm(n[0]) + norm(n[1]))) {
        return false;
    }
    let opposite = m.opposite(on[0], a, b) + m.opposite(on[1], a, b);
    if delaunay {
        return opposite > std::f64::consts::PI + 1e-6;
    }
    let off = |p: u32, change: i64| {
        let want = match m.hold[p as usize] {
            Hold::Region(_) => 6,
            // as many as the angle the surface has there makes room for
            _ => {
                let sum: f64 = m.of[p as usize].iter().map(|&t| { let v = m.tris[t as usize]; let o: Vec<u32> = v.into_iter().filter(|&q| q != p).collect(); angle(m.x[p as usize], m.x[o[0] as usize], m.x[o[1] as usize]) }).sum();
                (sum / (std::f64::consts::PI / 3.0)).round().max(1.0) as i64
            }
        };
        (m.of[p as usize].len() as i64 + change - want).pow(2)
    };
    let now = off(a, 0) + off(b, 0) + off(c, 0) + off(d, 0);
    let then = off(a, -1) + off(b, -1) + off(c, 1) + off(d, 1);
    then < now && opposite > 0.6 * std::f64::consts::PI
}

/// The points of `m` that no triangle uses do not count; every edge must have two triangles, or
/// one on a line along a side of the domain.
pub fn check(m: &SurfaceMesh, r: &Reference) -> Result<(), MeshError> {
    let mut seen: HashMap<(u32, u32), u32> = HashMap::new();
    for t in m.live() {
        let v = m.tris[t as usize];
        for k in 0..3 {
            *seen.entry(key(v[k], v[(k + 1) % 3])).or_default() += 1;
        }
    }
    let open = |e: &(u32, u32)| m.lines.get(e).is_some_and(|&c| r.curve_side[c as usize] != 0);
    if seen.iter().any(|(e, &n)| n != if open(e) { 1 } else { 2 }) {
        return Err(unsupported("the surface mesh is not closed"));
    }
    let used: HashSet<&(u32, u32)> = seen.keys().collect();
    if m.lines.keys().any(|e| !used.contains(e)) {
        return Err(unsupported("the surface mesh lost a sharp edge"));
    }
    Ok(())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub fn cube(lo: V3, hi: V3) -> Vec<[V3; 3]> {
        let c = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] });
        [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]].iter().flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]]).collect()
    }

    fn soup(tris: Vec<[V3; 3]>, h: f64) -> Soup {
        let from = vec![(0, h); tris.len()];
        Soup { tris, from }
    }

    #[test]
    fn a_box_keeps_its_edges_and_corners_and_gets_even_triangles() {
        let t = cube([0.0; 3], [1.0, 0.4, 0.3]);
        let r = Reference::new(&soup(t, 0.05), [-1.0; 3], [2.0; 3]).unwrap();
        let m = remesh(&r, 1_000_000, &Progress::NONE).unwrap();
        check(&m, &r).unwrap();
        assert_eq!(m.hold.iter().filter(|h| **h == Hold::Corner).count(), 8);
        let on_lines: f64 = m.lines.keys().map(|&(a, b)| norm(sub(m.x[a as usize], m.x[b as usize]))).sum();
        assert!((on_lines - 4.0 * 1.7).abs() < 1e-9, "{on_lines}");
        let area: f64 = m.live().map(|t| 0.5 * norm(normal_of(m.tri(t)))).sum();
        assert!((area - 2.0 * (0.4 + 0.3 + 0.12)).abs() < 1e-9, "{area}");
        let worst = m.live().map(|t| { let p = m.tri(t); (0..3).map(|k| angle(p[k], p[(k + 1) % 3], p[(k + 2) % 3])).fold(9.0, f64::min).to_degrees() }).fold(180.0, f64::min);
        assert!(worst > 25.0, "smallest angle {worst}");
    }

    #[test]
    fn a_box_through_the_floor_ends_on_it() {
        let t = cube([0.0, 0.0, -0.1], [1.0, 0.4, 0.3]);
        let (lo, hi) = ([-1.0, -1.0, 0.0], [2.0; 3]);
        let r = Reference::new(&soup(t, 0.05), lo, hi).unwrap();
        let m = remesh(&r, 1_000_000, &Progress::NONE).unwrap();
        check(&m, &r).unwrap();
        let foot: f64 = m.lines.iter().filter(|(_, &c)| r.curve_side[c as usize] == 16).map(|(&(a, b), _)| norm(sub(m.x[a as usize], m.x[b as usize]))).sum();
        assert!((foot - 2.8).abs() < 1e-9, "{foot}");
    }

    #[test]
    fn what_has_no_clear_inside_is_refused() {
        let mut t = cube([0.0; 3], [1.0; 3]);
        let mut two = t.clone();
        two.extend(cube([0.5; 3], [1.5; 3]));
        let new = |t: Vec<[V3; 3]>| { Reference::new(&soup(t, 0.1), [-9.0; 3], [9.0; 3]) };
        assert!(matches!(new(two), Err(MeshError::Topology(e)) if e.contains("run through each other")));
        t.pop();
        assert!(matches!(new(t), Err(MeshError::Topology(e)) if e.contains("not closed")));
    }

    #[test]
    fn cells_are_smaller_where_the_surface_turns_within_one() {
        // a bar 1 m long with a round nose of 2 cm, and cells of 5 cm asked for
        let n = 24;
        let (r, h) = (0.02, 0.05);
        let mut outline: Vec<[f64; 2]> = (0..=n).map(|i| { let a = std::f64::consts::PI * (0.5 + i as f64 / n as f64); [r * a.cos(), r * a.sin()] }).collect();
        outline.extend([[1.0, -0.2], [1.0, 0.2]]);
        let at = |i: usize, y: f64| { let p = outline[i % outline.len()]; [p[0], y, p[1]] };
        let mut t = vec![];
        for i in 0..outline.len() {
            t.push([at(i, 0.0), at(i + 1, 1.0), at(i, 1.0)]);
            t.push([at(i, 0.0), at(i + 1, 0.0), at(i + 1, 1.0)]);
        }
        for i in 1..outline.len() - 1 {
            t.push([at(0, 0.0), at(i + 1, 0.0), at(i, 0.0)]);
            t.push([at(0, 1.0), at(i, 1.0), at(i + 1, 1.0)]);
        }
        let r = Reference::new(&soup(t, h), [-3.0; 3], [3.0; 3]).unwrap();
        let m = remesh(&r, 1_000_000, &Progress::NONE).unwrap();
        check(&m, &r).unwrap();
        let longest = |on: &dyn Fn(V3) -> bool| m.live().map(|t| m.tri(t)).filter(|t| t.iter().all(|&p| on(p))).flat_map(|t| (0..3).map(move |k| norm(sub(t[k], t[(k + 1) % 3])))).fold(0.0, f64::max);
        let (nose, back) = (longest(&|p| p[0] < -0.01 && (0.1..0.9).contains(&p[1])), longest(&|p| p[0] > 0.999));
        assert!(nose < 0.6 * h && back > 0.8 * h, "{nose} {back}");
        // and the nose is still round: no point of it is a tenth of the radius off
        let furthest = m.live().flat_map(|t| m.tri(t)).fold(0.0, |s: f64, p| s.min(p[0]));
        assert!(furthest < -0.018, "{furthest}");
        // the triangles along it are long, but it is as round at one end as at the other
        assert!(r.finer.is_none());
    }

    /// A cone goes from many cells round to less than one. Whether an edge that lies across it near its
    /// tip could be split was a matter of the last digit, and where it could not, the triangles beside it
    /// were split without end (found on macOS, whose sines differ there).
    #[test]
    fn a_cone_keeps_its_tip_whatever_the_rounding() {
        for (sides, radius, height, h) in [(48, 0.18, 1.0, 1.0 / 24.0), (24, 0.3, 0.5, 0.05), (12, 0.2, 0.8, 0.0625)] {
            let rim: Vec<[f64; 2]> = (0..sides).map(|i| { let (s, c) = (std::f64::consts::TAU * f64::from(i) / f64::from(sides)).sin_cos(); [radius * c, radius * s] }).collect();
            let cone: Vec<[V3; 3]> = (0..rim.len()).flat_map(|i| { let (a, b) = (rim[i], rim[(i + 1) % rim.len()]); [[[a[0], a[1], 0.0], [b[0], b[1], 0.0], [0.0, 0.0, height]], [[b[0], b[1], 0.0], [a[0], a[1], 0.0], [0.0; 3]]] }).collect();
            let volume = |t: &mut dyn Iterator<Item = [V3; 3]>| t.map(|t| dot(t[0], cross(t[1], t[2])) / 6.0).sum::<f64>();
            for k in 0..40 {
                let (s, c) = (0.35 + f64::from(k) * 1e-15).sin_cos();
                let t: Vec<[V3; 3]> = cone.iter().map(|t| t.map(|p| [c * p[0] + s * p[2], p[1], c * p[2] - s * p[0]])).collect();
                let whole = volume(&mut t.iter().copied());
                let r = Reference::new(&soup(t, h), [-3.0; 3], [3.0; 3]).unwrap();
                let m = remesh(&r, 20_000, &Progress::NONE).unwrap();
                check(&m, &r).unwrap();
                let share = volume(&mut m.live().map(|t| m.tri(t))) / whole;
                let tip = [s * height, 0.0, c * height];
                let off = m.live().flat_map(|t| m.tri(t)).map(|p| norm(sub(p, tip))).fold(f64::INFINITY, f64::min);
                // how wide the cone is where the mesh of it ends
                let width = 2.0 * off * radius / height;
                assert!(share > 0.96 && width < 0.7 * h, "{sides} sides, turn {k}: {share} of the volume, {width} m wide at the tip");
            }
        }
    }
}
