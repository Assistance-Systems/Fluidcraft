// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where closed surfaces run through each other, cut along the line they meet in.
//!
//! A corner of the cut is where an edge of one surface goes through a triangle of the other, or
//! where three surfaces meet, and it is known by those, not by its place: all the triangles there
//! have the very same corner. Whether an edge goes through a triangle is told by exact tests, which
//! two triangles that share the edge answer alike. So the pieces fit together whatever the angle: a
//! wing that runs almost along a body gives thin triangles, but no gaps and no overlaps. Each
//! triangle is then divided with the cuts as edges (S. W. Sloan, "A fast algorithm for generating
//! constrained Delaunay triangulations", Computers & Structures 47, 1993).
//!
//! Faces that lie in each other, or corners that touch a face, have no such clear answer. Then
//! nothing is returned, and [`super::unite`] cuts by distances.

use super::delaunay::side;
use super::surface::{angle, normal_of, unit};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::snap::closest_on_triangle;
use crate::V3;
use robust::{orient2d, Coord};
use std::collections::{HashMap, HashSet};

type Edge = (u32, u32);

/// Two triangles that run through each other, and the two ends of the line they meet in: each an
/// edge of one and the other triangle.
type Line = ((u32, u32), [(Edge, u32); 2]);

fn key(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}

/// The surfaces after the cut.
pub struct Cut {
    pub x: Vec<V3>,
    /// So many of the points, the first, are corners the surfaces came with.
    pub given: usize,
    /// The pieces, each with the triangle it is of.
    pub tris: Vec<([u32; 3], u32)>,
    /// Pieces that hang together without a cut between have the same number.
    pub group: Vec<u32>,
}

/// Does the edge from `p` to `q` go through the inside of `t`? Nothing when it touches its rim.
fn through(x: &[V3], (p, q): Edge, t: [u32; 3]) -> Option<bool> {
    let at = |i: u32| x[i as usize];
    let s = [(0, 1), (1, 2), (2, 0)].map(|(i, j)| side(at(p), at(q), at(t[i]), at(t[j])));
    let (up, down) = (s.iter().any(|&v| v > 0.0), s.iter().any(|&v| v < 0.0));
    if up && down {
        return Some(false);
    }
    s.iter().all(|&v| v != 0.0).then_some(true)
}

/// Where two triangles run through each other: the two ends of the line, each an edge and the
/// triangle it goes through.
fn line(x: &[V3], tris: &[[u32; 3]], i: usize, j: usize, near: f64) -> Option<Option<[(Edge, u32); 2]>> {
    let p = [i, j].map(|t| tris[t].map(|v| x[v as usize]));
    let mut ends = vec![];
    for (a, b) in [(0, 1), (1, 0)] {
        let n = unit(normal_of(p[b]));
        // a corner on the other's face is no clear case
        if p[a].iter().any(|&v| dot(sub(v, p[b][0]), n).abs() < near && norm(sub(closest_on_triangle(v, &p[b]), v)) < near) {
            return None;
        }
    }
    for (a, b) in [(i, j), (j, i)] {
        let (t, w) = (tris[a], tris[b].map(|v| x[v as usize]));
        let s = t.map(|v| side(w[0], w[1], w[2], x[v as usize]));
        if s.iter().all(|&v| v > 0.0) || s.iter().all(|&v| v < 0.0) {
            return Some(None);
        }
        for k in 0..3 {
            let l = (k + 1) % 3;
            if s[k] * s[l] < 0.0 || (s[k] < 0.0) != (s[l] < 0.0) && s[k] != 0.0 && s[l] != 0.0 {
                let e = key(t[k], t[l]);
                if through(x, e, tris[b])? {
                    ends.push((e, b as u32));
                }
            } else if s[k] == 0.0 && s[l] == 0.0 {
                return None;
            }
        }
    }
    match ends[..] {
        [] => Some(None),
        [a, b] => Some(Some([a, b])),
        _ => None,
    }
}

/// `tris`, of the solids `shell`, cut where solids run through each other.
pub fn cut(mut x: Vec<V3>, tris: &[[u32; 3]], shell: &[u32], near: f64) -> Option<Cut> {
    use rayon::prelude::*;
    let given = x.len();
    let room = |t: &[u32; 3]| {
        let b = Aabb::of_points(t.map(|p| x[p as usize]).iter());
        Aabb { lo: b.lo.map(|v| v - near), hi: b.hi.map(|v| v + near) }
    };
    let bvh = Bvh::new(tris.iter().map(room).collect());
    let found: Vec<Option<Vec<Line>>> = (0..tris.len())
        .into_par_iter()
        .map(|i| {
            let mut other = vec![];
            bvh.query_box(&Aabb::of_points(tris[i].map(|p| x[p as usize]).iter()), |j| {
                if j > i && shell[j] != shell[i] {
                    other.push(j);
                }
            });
            let mut out = vec![];
            for j in other {
                if let Some(ends) = line(&x, tris, i, j, near)? {
                    out.push(((i as u32, j as u32), ends));
                }
            }
            Some(out)
        })
        .collect();
    let mut lines: Vec<Line> = found.into_iter().collect::<Option<Vec<_>>>()?.into_iter().flatten().collect();
    lines.sort_unstable();
    // the corners of the cuts, and those on each edge in their order
    let mut id: HashMap<(Edge, u32), u32> = HashMap::new();
    let mut on: HashMap<Edge, Vec<(f64, u32)>> = HashMap::new();
    let away = |x: &[V3], t: u32, p: V3| {
        let w = tris[t as usize].map(|v| x[v as usize]);
        dot(sub(p, w[0]), unit(normal_of(w)))
    };
    let mut segments: Vec<((u32, u32), Vec<u32>)> = vec![];
    for (pair, ends) in lines {
        let ends = ends.map(|(e, t)| {
            *id.entry((e, t)).or_insert_with(|| {
                let (p, q) = (x[e.0 as usize], x[e.1 as usize]);
                let (a, b) = (away(&x, t, p), away(&x, t, q));
                let s = (a / (a - b)).clamp(0.0, 1.0);
                x.push(add(p, scale(sub(q, p), s)));
                on.entry(e).or_default().push((s, x.len() as u32 - 1));
                x.len() as u32 - 1
            })
        });
        segments.push((pair, ends.to_vec()));
    }
    for v in on.values_mut() {
        v.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        if v[0].0 <= 0.0 || v[v.len() - 1].0 >= 1.0 || v.windows(2).any(|w| w[0].0 == w[1].0) {
            return None;
        }
    }
    // where three solids meet
    let number: HashMap<(u32, u32), usize> = segments.iter().enumerate().map(|(k, s)| (s.0, k)).collect();
    let mut of: HashMap<u32, Vec<(u32, usize)>> = HashMap::new();
    for (k, s) in segments.iter().enumerate() {
        of.entry(s.0 .0).or_default().push((s.0 .1, k));
        of.entry(s.0 .1).or_default().push((s.0 .0, k));
    }
    let mut firsts: Vec<u32> = of.keys().copied().collect();
    firsts.sort_unstable();
    for &i in &firsts {
        let flat = Flat::of(tris[i as usize].map(|p| x[p as usize]));
        let own: Vec<(u32, usize)> = of[&i].iter().copied().filter(|o| o.0 > i).collect();
        for (n, &(j, a)) in own.iter().enumerate() {
            for &(k, b) in &own[n + 1..] {
                if shell[j as usize] == shell[k as usize] {
                    continue;
                }
                let [p, q, r, s] = [segments[a].1[0], segments[a].1[1], segments[b].1[0], segments[b].1[1]].map(|v| flat.at(x[v as usize]));
                let turns = [turn(p, q, r), turn(p, q, s), turn(r, s, p), turn(r, s, q)];
                if turns.contains(&0.0) {
                    return None;
                }
                if (turns[0] > 0.0) != (turns[1] > 0.0) && (turns[2] > 0.0) != (turns[3] > 0.0) {
                    let c = *number.get(&(j.min(k), j.max(k)))?;
                    let (e, f) = (x[segments[a].1[0] as usize], x[segments[a].1[1] as usize]);
                    let (u, v) = (away(&x, k, e), away(&x, k, f));
                    x.push(add(e, scale(sub(f, e), (u / (u - v)).clamp(0.0, 1.0))));
                    [a, b, c].iter().for_each(|&l| segments[l].1.push(x.len() as u32 - 1));
                }
            }
        }
    }
    for (_, s) in &mut segments {
        // from the first end to the second
        let (first, last) = (s[0], s[1]);
        let way = sub(x[last as usize], x[first as usize]);
        s.sort_by(|&a, &b| dot(sub(x[a as usize], x[first as usize]), way).total_cmp(&dot(sub(x[b as usize], x[first as usize]), way)));
        if s[0] != first || s[s.len() - 1] != last {
            return None;
        }
    }
    // divide each triangle
    let pieces: Vec<Option<Vec<[u32; 3]>>> = (0..tris.len() as u32)
        .into_par_iter()
        .map(|i| {
            let t = tris[i as usize];
            let cuts: Vec<&[u32]> = of.get(&i).into_iter().flatten().map(|&(_, k)| &segments[k].1[..]).collect();
            if cuts.is_empty() && !(0..3).any(|k| on.contains_key(&key(t[k], t[(k + 1) % 3]))) { Some(vec![t]) } else { divided(&x, t, &on, &cuts) }
        })
        .collect();
    let fixed: HashSet<Edge> = segments.iter().flat_map(|s| s.1.windows(2).map(|w| key(w[0], w[1]))).collect();
    let mut out: Vec<([u32; 3], u32)> = vec![];
    for (i, p) in pieces.into_iter().enumerate() {
        out.extend(p?.into_iter().map(|t| (t, i as u32)));
    }
    // what hangs together
    let mut group: Vec<u32> = (0..out.len() as u32).collect();
    let mut first: HashMap<Edge, u32> = HashMap::new();
    for (i, (t, _)) in out.iter().enumerate() {
        for k in 0..3 {
            let e = key(t[k], t[(k + 1) % 3]);
            if !fixed.contains(&e) {
                let j = *first.entry(e).or_insert(i as u32);
                let (a, b) = (root(&mut group, i as u32), root(&mut group, j));
                group[a.max(b) as usize] = a.min(b);
            }
        }
    }
    let group = (0..out.len() as u32).map(|i| root(&mut group, i)).collect();
    Some(Cut { x, given, tris: out, group })
}

fn root(parent: &mut [u32], mut i: u32) -> u32 {
    while parent[i as usize] != i {
        parent[i as usize] = parent[parent[i as usize] as usize];
        i = parent[i as usize];
    }
    i
}

/// Places in the plane of a triangle, as shares of its first two edges.
struct Flat {
    o: V3,
    u: V3,
    v: V3,
}

impl Flat {
    fn of(t: [V3; 3]) -> Flat {
        let (a, b) = (sub(t[1], t[0]), sub(t[2], t[0]));
        let n = cross(a, b);
        let l = dot(n, n);
        Flat { o: t[0], u: scale(cross(b, n), 1.0 / l), v: scale(cross(n, a), 1.0 / l) }
    }

    fn at(&self, p: V3) -> [f64; 2] {
        let d = sub(p, self.o);
        [dot(d, self.u), dot(d, self.v)]
    }
}

/// Above zero when the way from `a` over `b` to `c` turns left; exact in its sign.
fn turn(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    let p = |v: [f64; 2]| Coord { x: v[0], y: v[1] };
    orient2d(p(a), p(b), p(c))
}

/// The triangle `t` divided so that the lines `cuts` and the corners on its edges are edges and
/// corners of the pieces.
fn divided(x: &[V3], t: [u32; 3], on: &HashMap<Edge, Vec<(f64, u32)>>, cuts: &[&[u32]]) -> Option<Vec<[u32; 3]>> {
    let mut ids: Vec<u32> = t.to_vec();
    let mut p: Vec<[f64; 2]> = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
    let mut tris: Vec<[usize; 3]> = vec![[0, 1, 2]];
    let mut own: HashMap<u32, usize> = t.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    // the corners on its edges, at places that are on them to the last digit
    for k in 0..3 {
        let (a, b) = (t[k], t[(k + 1) % 3]);
        for &(s, v) in on.get(&key(a, b)).into_iter().flatten() {
            let whole = 2f64.powi(53);
            let s = (s * whole).round() / whole;
            let s = if a < b { s } else { 1.0 - s };
            own.insert(v, p.len());
            ids.push(v);
            p.push([[s, 0.0], [1.0 - s, s], [0.0, 1.0 - s]][k]);
            put(&p, &mut tris)?;
        }
    }
    let flat = Flat::of(t.map(|v| x[v as usize]));
    for &v in cuts.iter().flat_map(|c| c.iter()) {
        if let std::collections::hash_map::Entry::Vacant(e) = own.entry(v) {
            e.insert(p.len());
            ids.push(v);
            p.push(flat.at(x[v as usize]));
            put(&p, &mut tris)?;
        }
    }
    let mut fixed: HashSet<(usize, usize)> = HashSet::new();
    for c in cuts {
        for w in c.windows(2) {
            let (a, b) = (own[&w[0]], own[&w[1]]);
            join(&p, &mut tris, a, b, &fixed)?;
            fixed.insert((a.min(b), a.max(b)));
        }
    }
    better(&ids.iter().map(|&v| x[v as usize]).collect::<Vec<_>>(), &p, &mut tris, &fixed);
    Some(tris.into_iter().map(|t| t.map(|i| ids[i])).collect())
}

/// Divide the triangles the last of the points lies in.
fn put(p: &[[f64; 2]], tris: &mut Vec<[usize; 3]>) -> Option<()> {
    let n = p.len() - 1;
    let mut hit = false;
    for i in 0..tris.len() {
        let t = tris[i];
        let s = [0, 1, 2].map(|k| turn(p[t[k]], p[t[(k + 1) % 3]], p[n]));
        if s.iter().any(|&v| v < 0.0) {
            continue;
        }
        if s.iter().filter(|v| **v == 0.0).count() > 1 {
            return None;
        }
        hit = true;
        let mut new = (0..3).filter(|&k| s[k] > 0.0).map(|k| [t[k], t[(k + 1) % 3], n]);
        tris[i] = new.next()?;
        tris.extend(new);
    }
    hit.then_some(())
}

/// The two triangles at an edge, by number and by the corner across.
fn beside(tris: &[[usize; 3]], a: usize, b: usize) -> Vec<(usize, usize)> {
    tris.iter().enumerate().filter(|(_, t)| t.contains(&a) && t.contains(&b)).map(|(i, t)| (i, t[0] + t[1] + t[2] - a - b)).collect()
}

/// Turn the edge from `a` to `b` to go between the corners across it, if both triangles stay upright.
fn flip(p: &[[f64; 2]], tris: &mut [[usize; 3]], a: usize, b: usize) -> Option<(usize, usize)> {
    let [(i, c), (j, d)] = beside(tris, a, b)[..] else { return None };
    let (a, b) = if turn(p[a], p[b], p[c]) > 0.0 { (a, b) } else { (b, a) };
    if turn(p[d], p[b], p[c]) <= 0.0 || turn(p[a], p[d], p[c]) <= 0.0 {
        return None;
    }
    tris[i] = [d, b, c];
    tris[j] = [a, d, c];
    Some((c.min(d), c.max(d)))
}

/// Make the line from `a` to `b` an edge.
fn join(p: &[[f64; 2]], tris: &mut [[usize; 3]], a: usize, b: usize, fixed: &HashSet<(usize, usize)>) -> Option<()> {
    let crosses = |(c, d): (usize, usize)| -> Option<bool> {
        if [c, d].contains(&a) || [c, d].contains(&b) {
            return Some(false);
        }
        let (s, t) = (turn(p[a], p[b], p[c]), turn(p[a], p[b], p[d]));
        let (u, v) = (turn(p[c], p[d], p[a]), turn(p[c], p[d], p[b]));
        if (s > 0.0) == (t > 0.0) && s != 0.0 && t != 0.0 || (u > 0.0) == (v > 0.0) && u != 0.0 && v != 0.0 {
            return Some(false);
        }
        // a corner on the line is no clear case
        (s != 0.0 && t != 0.0 && u != 0.0 && v != 0.0).then_some(true)
    };
    let mut todo = std::collections::VecDeque::new();
    let mut seen = HashSet::new();
    for t in tris.iter() {
        for k in 0..3 {
            let e = (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3]));
            if seen.insert(e) && crosses(e)? {
                todo.push_back(e);
            }
        }
    }
    let mut left = 50 * (todo.len() + 1) * (todo.len() + 1);
    while let Some(e) = todo.pop_front() {
        left = left.checked_sub(1)?;
        if fixed.contains(&e) {
            return None;
        }
        match flip(p, tris, e.0, e.1) {
            Some(new) if crosses(new)? => todo.push_back(new),
            Some(_) => (),
            None => todo.push_back(e),
        }
    }
    (!beside(tris, a, b).is_empty()).then_some(())
}

/// Turn edges for wider angles, those that are cuts left alone.
fn better(x: &[V3], p: &[[f64; 2]], tris: &mut [[usize; 3]], fixed: &HashSet<(usize, usize)>) {
    for _ in 0..8 {
        let mut same = true;
        let mut edges: Vec<(usize, usize)> = tris.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).map(|(a, b)| (a.min(b), a.max(b))).collect();
        edges.sort_unstable();
        edges.dedup();
        for (a, b) in edges.into_iter().filter(|e| !fixed.contains(e)) {
            let [(_, c), (_, d)] = beside(tris, a, b)[..] else { continue };
            if angle(x[c], x[a], x[b]) + angle(x[d], x[a], x[b]) > std::f64::consts::PI + 1e-9 && flip(p, tris, a, b).is_some() {
                same = false;
            }
        }
        if same {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn volume(x: &[V3], tris: &[([u32; 3], u32)]) -> f64 {
        tris.iter().map(|(t, _)| { let [a, b, c] = t.map(|p| x[p as usize]); dot(a, cross(b, c)) / 6.0 }).sum()
    }

    #[test]
    fn three_boxes_askew_are_cut_without_gaps() {
        let corners = |by: V3, turn: f64| -> Vec<V3> {
            let (s, c) = turn.sin_cos();
            (0..8).map(|i| { let p = [0, 1, 2].map(|a| (i >> a & 1) as f64 - 0.5); add([c * p[0] - s * p[1], s * p[0] + c * p[1] + 0.1 * p[2], p[2] - 0.13 * p[0]], by) }).collect()
        };
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let (mut x, mut tris, mut shell) = (vec![], vec![], vec![]);
        for (k, (by, turn)) in [([0.0; 3], 0.1), ([0.4, 0.31, 0.27], 0.7), ([0.13, 0.52, -0.22], 1.2)].into_iter().enumerate() {
            let n = x.len() as u32;
            x.extend(corners(by, turn));
            for q in quads {
                tris.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]].map(|t| t.map(|v: u32| v + n)));
                shell.extend([k as u32; 2]);
            }
        }
        let before = volume(&x, &tris.iter().map(|&t| (t, 0)).collect::<Vec<_>>());
        let c = cut(x, &tris, &shell, 1e-9).expect("a clear case");
        assert!(c.tris.len() > 100);
        assert!((volume(&c.x, &c.tris) - before).abs() < 1e-12);
        // every solid is as closed as it was
        let mut sides: HashMap<(Edge, u32), i32> = HashMap::new();
        for (t, of) in &c.tris {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *sides.entry((key(a, b), shell[*of as usize])).or_default() += if a < b { 1 } else { -1 };
            }
        }
        assert!(sides.values().all(|&n| n == 0));
        assert!(c.group.iter().collect::<HashSet<_>>().len() > 3);
    }

    #[test]
    fn a_face_in_a_face_is_no_clear_case() {
        let x: Vec<V3> = vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.2, 0.2, 0.0], [0.4, 0.2, 0.0], [0.2, 0.4, 0.0]];
        assert!(cut(x, &[[0, 1, 2], [3, 4, 5]], &[0, 1], 1e-9).is_none());
    }
}
