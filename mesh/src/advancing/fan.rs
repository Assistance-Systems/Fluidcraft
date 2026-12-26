// SPDX-License-Identifier: AGPL-3.0-or-later
//! Layers that go round every outward edge like a fan, and over every outward corner like a cap.
//!
//! With one way out from each point of a sharp edge, the layers of its two sides meet in the plane
//! midway between them. Cells there lean, and the line between two of them passes inside the part:
//! at the edge of a box by an eighth of a wall cell where the cells are a hundredth of one high, at
//! the trailing edge of a wing by far more. So a point on an outward edge gets several ways out, from
//! square to one side to square to the other, and a corner where such edges meet gets a whole cap of
//! them. The layers keep their thickness all the way round, and every prism stands upright.
//!
//! In the surface mesh each such point becomes several points at one place. The edge between two of
//! them turns into a strip of triangles without area, a corner into a patch of them, and the surface
//! is still closed. Only the ends of their stacks lie apart. Everything after this step then treats
//! them like any other triangle; the prisms on them touch the part along an edge or at a corner and
//! have no wall face.
//!
//! Several normals at one point are common in advancing layers: M. S. Shephard, R. V. Garimella,
//! "Boundary layer mesh generation for viscous flow simulations", Int. J. Numer. Meth. Engng 49,
//! 2000, and for corners with several edges R. Aubry, R. Löhner, "Generation of viscous grids at
//! ridges and corners", Int. J. Numer. Meth. Engng 77, 2009.

use super::stack::{sector_normal, shortest, Fronts, MITRE};
use super::surface::{normal_of, sides_of, unit, SurfaceMesh};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::V3;
use std::collections::{HashMap, HashSet};

/// An edge the surface turns outwards round by more than this gets a fan, degrees.
const SHARPER: f64 = 50.0;

/// The most the way out turns from one point of a fan to the next, degrees.
const STEP: f64 = 45.0;

/// The cells at an edge end where it bends by more than this, as a cosine: 18°. With a layer on the
/// wall much thinner than the wall's cells are wide, a cell that goes round a bend has its middle
/// outside itself.
const BEND: f64 = 0.95;

/// At a corner a side of the part that is wider than this between its two edges has a cell of its own,
/// degrees: together with the first of the fans it would have its middle too far to the side.
const BROAD: f64 = 100.0;

/// An inward edge that a fan has come to parts the cells on its two sides from here on, as a cosine: 35°.
const INWARD: f64 = 0.82;

/// The longest step of the outermost layer round an edge, in cells of the wall.
const LONGEST: f64 = 1.2;

/// The most steps round one edge.
const MOST: usize = 8;

/// Whether triangle `t` has no area on the part, being between copies of the points of an edge.
pub fn is_strip(m: &SurfaceMesh, t: u32) -> bool {
    let v = m.tri(t);
    let longest = (0..3).map(|k| norm(sub(v[k], v[(k + 1) % 3]))).fold(0.0, f64::max);
    norm(normal_of(v)) <= 1e-9 * longest * longest
}

/// The triangles round a point in order, and what lies between each and the next.
struct Round {
    /// Each triangle with the far point of its edge to the next one.
    tris: Vec<(u32, u32)>,
    /// Whether the first follows the last.
    closed: bool,
    /// The side of the surface each triangle is on: sides end at lines.
    side: Vec<usize>,
    normal: Vec<V3>,
    /// The way along the edge after each triangle.
    along: Vec<V3>,
    /// The places in `tris` after which the surface turns outwards sharply, by how much, and the way
    /// out in the middle of the turn.
    fans: Vec<(usize, f64, V3)>,
}

impl Round {
    /// `None` where no edge with a fan comes to `p`.
    fn new(m: &SurfaceMesh, p: u32, flat: impl Fn(V3) -> V3) -> Option<Round> {
        // each triangle runs from p to a to b, and the next one starts at b
        let ends = |t: u32| { let v = m.tris[t as usize]; let k = v.iter().position(|&q| q == p).unwrap_or(0); (v[(k + 1) % 3], v[(k + 2) % 3]) };
        let of = &m.of[p as usize];
        let first = of.iter().copied().find(|&t| !of.iter().any(|&u| ends(u).1 == ends(t).0));
        let closed = first.is_none();
        let mut t = first.or(of.first().copied())?;
        let mut tris = vec![];
        while tris.len() < of.len() {
            let b = ends(t).1;
            tris.push((t, b));
            match of.iter().copied().find(|&u| ends(u).0 == b) {
                Some(u) if u != tris[0].0 => t = u,
                _ => break,
            }
        }
        if tris.len() != of.len() {
            // two pieces of the surface touch in this point
            return None;
        }
        let n = tris.len();
        let mut side = vec![0; n];
        for i in 1..n {
            side[i] = side[i - 1] + usize::from(m.is_line(p, tris[i - 1].1));
        }
        if closed && !m.is_line(p, tris[n - 1].1) {
            let last = side[n - 1];
            side.iter_mut().filter(|s| **s == last).for_each(|s| *s = 0);
        }
        let count = side.iter().max().map_or(0, |s| s + 1);
        let normal: Vec<V3> = (0..count).map(|s| { let on: Vec<u32> = (0..n).filter(|&i| side[i] == s).map(|i| tris[i].0).collect(); unit(flat(sector_normal(m, &m.x, p, &on))) }).collect();
        let mut fans = vec![];
        for i in 0..if closed { n } else { n - 1 } {
            let ((t, w), (u, _)) = (tris[i], tris[(i + 1) % n]);
            let (a, b) = (side[i], side[(i + 1) % n]);
            if a == b || !m.is_line(p, w) {
                continue;
            }
            let e = unit(sub(m.x[w as usize], m.x[p as usize]));
            let away = |t: u32| { let d = sub(m.x[p as usize], m.x[m.third(t, p, w) as usize]); unit(sub(d, scale(e, dot(d, e)))) };
            let turn = angle(normal[a], normal[b]);
            // outwards: the one side looks away from the other
            if turn > SHARPER.to_radians() && dot(normal[a], away(u)) > 0.0 {
                fans.push((i, turn, unit(flat(add(away(t), away(u))))));
            }
        }
        let along = tris.iter().map(|&(_, w)| unit(sub(m.x[w as usize], m.x[p as usize]))).collect();
        (!fans.is_empty()).then_some(Round { tris, closed, side, normal, along, fans })
    }
}

impl Round {
    /// How much of the way round the point each triangle takes, degrees.
    fn widths(&self, m: &SurfaceMesh, p: u32) -> Vec<f64> {
        let far = |t: u32| m.tris[t as usize].into_iter().filter(|&q| q != p).map(|q| m.x[q as usize]).collect::<Vec<V3>>();
        self.tris.iter().map(|&(t, _)| { let o = far(t); super::surface::angle(m.x[p as usize], o[0], o[1]).to_degrees() }).collect()
    }

    /// The edges that part a side where it goes round the point by much more than half a turn, as
    /// the end of a wall does at an inward corner of its outline: a cell round the whole of it would
    /// have its middle behind the corner. Given by the triangles before them.
    fn parts(&self, m: &SurfaceMesh, p: u32) -> Vec<usize> {
        const WIDE: f64 = 200.0;
        const PART: f64 = 150.0;
        let n = self.tris.len();
        let width = self.widths(m, p);
        let mut out = vec![];
        for s in 0..self.normal.len() {
            // in order, from where the side begins
            let Some(first) = (0..n).find(|&i| self.side[i] == s && self.side[(i + n - 1) % n] != s) else { continue };
            let on: Vec<usize> = (0..n).map(|k| (first + k) % n).take_while(|&i| self.side[i] == s).collect();
            let mut sum = 0.0;
            let to: Vec<f64> = on.iter().map(|&i| { sum += width[i]; sum }).collect();
            if sum < WIDE {
                continue;
            }
            let parts = (sum / PART).ceil();
            for k in 1..parts as usize {
                let want = sum * k as f64 / parts;
                if let Some(i) = (0..on.len() - 1).min_by(|&i, &j| (to[i] - want).abs().total_cmp(&(to[j] - want).abs())) {
                    out.push(on[i]);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

fn angle(a: V3, b: V3) -> f64 {
    norm(cross(a, b)).atan2(dot(a, b))
}

/// The ways from `a` to `b` in `steps` equal turns, by way of `out` where they are nearly opposite.
fn turned(a: V3, b: V3, out: V3, steps: usize) -> Vec<V3> {
    let (u, w) = (unit(a), unit(b));
    let turn = angle(u, w);
    let to = if turn < 2.9 { w } else { out };
    let v = unit(sub(to, scale(u, dot(to, u))));
    (0..=steps)
        .map(|k| {
            if k == steps {
                return b;
            }
            let s = k as f64 / steps as f64;
            let l = norm(a) * (1.0 - s) + norm(b) * s;
            scale(add(scale(u, (s * turn).cos()), scale(v, (s * turn).sin())), l)
        })
        .collect()
}

/// The ways out of a point and which of them each triangle has.
struct Ways {
    dir: Vec<V3>,
    /// The way out of each triangle of the round.
    of: Vec<usize>,
    /// From each triangle to the next: all the ways between theirs, both ends included.
    path: Vec<Vec<usize>>,
    /// Triangles between the ways, that close a corner.
    cap: Vec<[usize; 3]>,
}

fn ways(r: &Round, steps: &[usize]) -> Option<Ways> {
    let n = r.tris.len();
    let next = |i: usize| (i + 1) % n;
    let mut of = vec![0; n];
    let mut path: Vec<Vec<usize>> = vec![vec![]; n];
    if r.closed && r.fans.len() == 1 {
        // One edge that ends here, at a wall it runs into: its fan goes up to that wall, each way out
        // as far as the wall's own layers are high.
        let (at, _, out) = r.fans[0];
        let (a, b) = (r.side[at], r.side[next(at)]);
        let rest: Vec<V3> = (0..r.normal.len()).filter(|&k| k != a && k != b).map(|k| r.normal[k]).collect();
        // Each way out goes on along the edge until it is as far off that wall: the fan is as round
        // there as along the edge. Where the edge leaves the wall at a flat angle that is too far.
        let k = steps[0];
        let e = r.along[at];
        let up = |t: V3| rest.iter().map(|&n| (1.0 - dot(n, t)) / dot(n, e)).fold(0.0, f64::max);
        if rest.iter().any(|&n| dot(n, e) < 0.1) {
            return None;
        }
        let dir: Vec<V3> = turned(r.normal[a], r.normal[b], out, k).into_iter().map(|t| add(t, scale(e, up(t)))).collect();
        if dir.iter().any(|&d| norm(d) > MITRE) {
            return None;
        }
        // Round the point on the wall that is met: from one way out to the next where the wall's edge
        // looks the most that way.
        let mut now = k;
        let mut i = next(at);
        of[i] = k;
        let free = |i: usize| r.side[i] != r.side[next(i)] || r.side[i] != a && r.side[i] != b;
        let last = (0..n).map(|j| (at + 1 + j) % n).take_while(|&j| j != at).filter(|&j| free(j)).collect::<Vec<_>>();
        let mut cuts = vec![0; n];
        let mut from = 0;
        for j in (1..=k).rev() {
            let to = add(unit(dir[j]), unit(dir[j - 1]));
            let (mut best, mut most) = (from, f64::NEG_INFINITY);
            for (l, &e) in last.iter().enumerate().skip(from) {
                let v = dot(to, r.along[e]);
                if v > most + 1e-9 {
                    (best, most) = (l, v);
                }
            }
            from = best;
            cuts[*last.get(from)?] += 1;
        }
        while i != at {
            path[i] = (now - cuts[i]..=now).rev().collect();
            now -= cuts[i];
            i = next(i);
            of[i] = now;
        }
        path[at] = (0..=k).collect();
        return Some(Ways { dir, of, path, cap: vec![] });
    }
    // what lies between two fans has one way out
    let count = r.fans.len() + usize::from(!r.closed);
    let mut arc = vec![0; n];
    for (i, a) in arc.iter_mut().enumerate() {
        *a = r.fans.iter().filter(|f| f.0 < i).count() % count;
    }
    let mut dir: Vec<V3> = vec![];
    for a in 0..count {
        let mut sides: Vec<usize> = (0..n).filter(|&i| arc[i] == a).map(|i| r.side[i]).collect();
        sides.sort_unstable();
        sides.dedup();
        dir.push(shortest(&sides.iter().map(|&s| r.normal[s]).collect::<Vec<_>>()).filter(|d| norm(*d) <= MITRE)?);
    }
    for i in 0..n {
        of[i] = arc[i];
        path[i] = vec![arc[i]];
    }
    let mut between: Vec<Vec<usize>> = vec![];
    for (k, &(at, _, out)) in r.fans.iter().enumerate() {
        let (a, b) = (arc[at], arc[next(at)]);
        // two edges between the same two sides, as at any point along an edge, share one fan
        if r.closed && r.fans.len() == 2 && k == 1 {
            path[at] = between[0].iter().rev().copied().collect();
            continue;
        }
        let (steps, out) = if r.closed && r.fans.len() == 2 { (steps[0].max(steps[1]), unit(add(out, r.fans[1].2))) } else { (steps[k], out) };
        let all = turned(dir[a], dir[b], out, steps);
        let mut p = vec![a];
        for d in &all[1..steps] {
            p.push(dir.len());
            dir.push(*d);
        }
        p.push(b);
        path[at].clone_from(&p);
        between.push(p);
    }
    let mut cap = vec![];
    if r.closed && r.fans.len() > 2 {
        let ring: Vec<usize> = between.iter().flat_map(|p| p[..p.len() - 1].iter().copied()).collect();
        let (more, tris) = closed_over(&ring.iter().map(|&i| dir[i]).collect::<Vec<_>>())?;
        let first = dir.len();
        dir.extend(more);
        cap = tris.into_iter().map(|t| t.map(|i| if i < ring.len() { ring[i] } else { first + i - ring.len() })).collect();
    }
    Some(Ways { dir, of, path, cap })
}

/// Triangles over the ways `ring`, which go round a corner anticlockwise seen from outside, with more
/// ways inside where there is room: the new ways, numbered after those of the ring, and the triangles.
/// `None` when they cannot all be turned outwards, as at a corner that is part outward, part inward.
fn closed_over(ring: &[V3]) -> Option<(Vec<V3>, Vec<[usize; 3]>)> {
    let n = ring.len();
    let mut p: Vec<V3> = ring.to_vec();
    let up = |p: &[V3], t: [usize; 3]| { let v = t.map(|i| unit(p[i])); dot(v[0], cross(v[1], v[2])) };
    if n == 3 {
        return (up(&p, [0, 1, 2]) > 1e-3).then(|| (vec![], vec![[0, 1, 2]]));
    }
    // the middle: square to the ring as a whole
    let mut c = [0.0; 3];
    for i in 0..n {
        c = add(c, cross(unit(ring[i]), unit(ring[(i + 1) % n])));
    }
    p.push(unit(c));
    let mut tris: Vec<[usize; 3]> = (0..n).map(|i| [i, (i + 1) % n, n]).collect();
    if norm(c) == 0.0 || tris.iter().any(|&t| up(&p, t) < 1e-3) {
        return None;
    }
    let far = |p: &[V3], a: usize, b: usize| angle(p[a], p[b]);
    for _ in 0..12 {
        // the longest edge inside, if it is too long
        let mut long: Option<(f64, usize, usize)> = None;
        for t in &tris {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let l = far(&p, a, b);
                if (a >= n || b >= n || (a + 1) % n != b && (b + 1) % n != a) && l > 1.35 * STEP.to_radians() && long.is_none_or(|x| l > x.0 + 1e-9) {
                    long = Some((l, a, b));
                }
            }
        }
        let Some((_, a, b)) = long else { break };
        let new = p.len();
        p.push(scale(unit(add(unit(p[a]), unit(p[b]))), 0.5 * (norm(p[a]) + norm(p[b]))));
        tris = tris.into_iter().flat_map(|t| if t.contains(&a) && t.contains(&b) { vec![t.map(|i| if i == a { new } else { i }), t.map(|i| if i == b { new } else { i })] } else { vec![t] }).collect();
        for _ in 0..4 {
            flip(&p, &mut tris);
            // each way inside to the middle of those round it
            for i in n..p.len() {
                let mut s = [0.0; 3];
                let (mut l, mut k) = (0.0, 0.0);
                for j in tris.iter().filter(|t| t.contains(&i)).flatten().copied().filter(|&j| j != i) {
                    s = add(s, unit(p[j]));
                    l += norm(p[j]);
                    k += 1.0;
                }
                let old = p[i];
                p[i] = scale(unit(s), l / k);
                if tris.iter().any(|&t| t.contains(&i) && up(&p, t) < 1e-3) {
                    p[i] = old;
                }
            }
        }
    }
    tris.iter().all(|&t| up(&p, t) > 1e-3).then(|| (p[n..].to_vec(), tris))
}

/// Flip edges until the triangles of a cap are Delaunay.
fn flip(p: &[V3], tris: &mut [[usize; 3]]) {
    let at = |a: usize, b: usize, c: usize| super::surface::angle(unit(p[a]), unit(p[b]), unit(p[c]));
    for _ in 0..20 {
        let mut done = true;
        for i in 0..tris.len() {
            for k in 0..3 {
                let (a, b, c) = (tris[i][k], tris[i][(k + 1) % 3], tris[i][(k + 2) % 3]);
                let Some(j) = (0..tris.len()).find(|&j| (0..3).any(|l| tris[j][l] == b && tris[j][(l + 1) % 3] == a)) else { continue };
                let Some(&d) = tris[j].iter().find(|&&q| q != a && q != b) else { continue };
                let up = |t: [usize; 3]| { let v = t.map(|i| unit(p[i])); dot(v[0], cross(v[1], v[2])) };
                if at(c, a, b) + at(d, a, b) > std::f64::consts::PI + 1e-6 && up([a, d, c]) > 1e-3 && up([d, b, c]) > 1e-3 {
                    tris[i] = [a, d, c];
                    tris[j] = [d, b, c];
                    done = false;
                    break;
                }
            }
        }
        if done {
            break;
        }
    }
}

/// The triangles between the copies `p` of one point and the copies `q` of the next along an edge.
fn strip(p: &[u32], q: &[u32]) -> Vec<[u32; 3]> {
    let mut out = vec![];
    let (mut i, mut j) = (0, 0);
    while i + 1 < p.len() || j + 1 < q.len() {
        // on along the chain that is behind
        if j + 1 == q.len() || i + 1 < p.len() && (2 * i + 1) * (q.len() - 1) <= (2 * j + 1) * (p.len() - 1) {
            out.push([q[j], p[i], p[i + 1]]);
            i += 1;
        } else {
            out.push([q[j], p[i], q[j + 1]]);
            j += 1;
        }
    }
    out
}

/// Put a point in the middle of the edge `a`–`b` of the part, with as many copies as those at its
/// ends have: the fan stays as regular as it was. `free` says whether the triangles of a point may
/// change. Returns the pairs of points the new ones are between, or nothing when they may not or
/// when the steps along the edge would get shorter than those round it.
pub fn split(m: &mut SurfaceMesh, reach: &[V3], a: u32, b: u32, free: impl Fn(u32) -> bool) -> Option<Vec<(u32, u32)>> {
    let x = |m: &SurfaceMesh, p: u32| m.x[p as usize];
    let (at, to) = (x(m, a), x(m, b));
    let within = |m: &SurfaceMesh, t: u32| { let v = m.tri(t); v.iter().all(|&p| p == at || p == to) };
    // each step crosses an edge from one end to the other
    let sorted = |m: &SurfaceMesh, e: (u32, u32)| if x(m, e.0) == at { e } else { (e.1, e.0) };
    let next = |m: &SurfaceMesh, t: u32, e: (u32, u32)| {
        let c = m.third(t, e.0, e.1);
        if x(m, c) == at { (c, e.1) } else { (e.0, c) }
    };
    let walk = |m: &SurfaceMesh, mut t: u32, mut e: (u32, u32)| -> Vec<((u32, u32), Option<u32>)> {
        // over the edges, each with the triangle on its other side
        let mut out = vec![];
        loop {
            e = next(m, t, e);
            let u = m.on_edge(e.0, e.1).into_iter().find(|&u| u != t);
            out.push((e, u));
            match u {
                Some(u) if within(m, u) && out.len() < 1000 => t = u,
                _ => return out,
            }
        }
    };
    let e = sorted(m, (a, b));
    let first = m.on_edge(a, b).into_iter().find(|&t| within(m, t))?;
    let end = walk(m, first, e);
    let (e, _) = end[end.len() - 1];
    let last = m.on_edge(e.0, e.1).into_iter().find(|&t| within(m, t))?;
    let mut rungs = vec![(e, m.on_edge(e.0, e.1).into_iter().find(|&t| t != last))];
    rungs.extend(walk(m, last, e));
    let old: Vec<u32> = std::iter::once(last).chain(rungs[1..rungs.len() - 1].iter().filter_map(|r| r.1)).collect();
    let outside: Vec<u32> = [rungs[0].1, rungs[rungs.len() - 1].1].into_iter().flatten().collect();
    if !old.iter().chain(&outside).all(|&t| m.tris[t as usize].iter().all(|&p| free(p))) {
        return Some(vec![]);
    }
    let mut p: Vec<u32> = rungs.iter().map(|r| r.0 .0).collect();
    let mut q: Vec<u32> = rungs.iter().map(|r| r.0 .1).collect();
    p.dedup();
    q.dedup();
    let round = p.windows(2).chain(q.windows(2)).map(|w| norm(sub(reach[w[0] as usize], reach[w[1] as usize]))).fold(0.0, f64::max);
    if norm(sub(at, to)) < 1.2 * round {
        return None;
    }
    let region = m.region[last as usize];
    // a strip runs from the second point to the first where it begins
    let v = m.tris[last as usize];
    if (0..3).any(|k| v[k] == p[0] && v[(k + 1) % 3] == q[0]) {
        p.reverse();
        q.reverse();
    }
    let n = p.len().max(q.len());
    let part = |c: &[u32], k: usize| c[(k * (c.len() - 1) + (n - 1) / 2) / (n - 1).max(1)];
    let pairs: Vec<(u32, u32)> = (0..n).map(|k| (part(&p, k), part(&q, k))).collect();
    let r: Vec<u32> = pairs
        .iter()
        .map(|&(i, j)| {
            let new = m.copy(i);
            m.x[new as usize] = scale(add(at, to), 0.5);
            m.h[new as usize] = 0.5 * (m.h[i as usize] + m.h[j as usize]);
            new
        })
        .collect();
    for t in old {
        m.drop(t);
    }
    for (k, end) in [(0, (p[0], q[0])), (n - 1, (p[p.len() - 1], q[q.len() - 1]))] {
        let key = |a: u32, b: u32| (a.min(b), a.max(b));
        if let Some(c) = m.lines.remove(&key(end.0, end.1)) {
            m.lines.insert(key(end.0, r[k]), c);
            m.lines.insert(key(r[k], end.1), c);
        }
        for t in m.on_edge(end.0, end.1) {
            let v = m.tris[t as usize];
            let g = m.region[t as usize];
            m.replace(t, v.map(|w| if w == end.1 { r[k] } else { w }));
            m.append(v.map(|w| if w == end.0 { r[k] } else { w }), g);
        }
    }
    for t in strip(&p, &r).into_iter().chain(strip(&r, &q)) {
        m.append(t, region);
    }
    Some(pairs)
}

/// Give the points on outward edges and corners their fans and caps. `total` is the height of a whole
/// stack, `patch` the part surface of each region. The points `barred` keep one way out.
pub fn open(m: &mut SurfaceMesh, fronts: &mut Fronts, lo: V3, hi: V3, total: f64, patch: impl Fn(u32) -> u32, barred: &HashSet<u32>) {
    let mut on_lines: Vec<u32> = m.lines.keys().flat_map(|e| [e.0, e.1]).collect();
    on_lines.sort_unstable();
    on_lines.dedup();
    let rounds: Vec<(u32, Round)> = on_lines
        .into_iter()
        .filter(|&p| fronts.share[p as usize] > 0.0 && !barred.contains(&p))
        .filter_map(|p| {
            // a point on a side of the domain stays on it
            let on = sides_of(m.x[p as usize], lo, hi);
            Some((p, Round::new(m, p, |v| [0, 1, 2].map(|a| if on >> (2 * a) & 3 != 0 { 0.0 } else { v[a] }))?))
        })
        .collect();
    let key = |a: u32, b: u32| (a.min(b), a.max(b));
    // as many steps all along a line
    let mut steps: HashMap<u32, usize> = HashMap::new();
    for (p, r) in &rounds {
        for &(at, turn, _) in &r.fans {
            let k = (turn / STEP.to_radians() - 1e-6).max(turn * total / (LONGEST * m.h[*p as usize])).ceil().clamp(1.0, MOST as f64) as usize;
            let s = steps.entry(m.lines[&key(*p, r.tris[at].1)]).or_insert(k);
            *s = (*s).max(k);
        }
    }
    // the copies: of each triangle at a point, and from it to the next one round the point
    let mut copy: HashMap<(u32, u32), u32> = HashMap::new();
    let mut path: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    let mut new: Vec<([u32; 3], u32, u32)> = vec![];
    let mut new_steps: HashMap<(u32, u32), u32> = HashMap::new();
    // lines on the part to its corners, each with a triangle beside it
    let mut parted: Vec<(u32, u32, u32, u32)> = vec![];
    for (p, r) in &rounds {
        let k: Vec<usize> = r.fans.iter().map(|f| steps[&m.lines[&key(*p, r.tris[f.0].1)]]).collect();
        let w = ways(r, &k);
        let Some(w) = w else { continue };
        let ids: Vec<u32> = w
            .dir
            .iter()
            .enumerate()
            .map(|(k, &d)| {
                if k == 0 {
                    fronts.dir[*p as usize] = d;
                    return *p;
                }
                fronts.dir.push(d);
                fronts.share.push(fronts.share[*p as usize]);
                m.copy(*p)
            })
            .collect();
        for (i, &(t, far)) in r.tris.iter().enumerate() {
            copy.insert((*p, t), ids[w.of[i]]);
            path.insert((*p, far), w.path[i].iter().map(|&k| ids[k]).collect());
            if w.path[i].len() > 1 && !m.is_line(*p, far) {
                new_steps.insert(key(*p, far), m.lines[&key(*p, r.tris[r.fans[0].0].1)]);
            }
        }
        let curve = m.lines[&key(*p, r.tris[r.fans[0].0].1)];
        parted.extend(r.parts(m, *p).into_iter().filter(|&i| w.path[i].len() == 1).map(|i| (*p, r.tris[i].1, r.tris[i].0, curve)));
        if !w.cap.is_empty() {
            let width = r.widths(m, *p);
            let broad = |i: usize| (0..r.tris.len()).filter(|&j| r.side[j] == r.side[i]).map(|j| width[j]).sum::<f64>() > BROAD;
            for &(at, ..) in &r.fans {
                let far = r.tris[at].1;
                parted.extend([at, (at + 1) % r.tris.len()].into_iter().filter(|&i| broad(i)).map(|i| (*p, far, r.tris[i].0, m.lines[&key(*p, far)])));
            }
        }
        let (t, far) = r.tris[r.fans[0].0];
        new.extend(w.cap.iter().map(|c| (c.map(|i| ids[i]), m.region[t as usize], m.lines[&key(*p, far)])));
    }
    if copy.is_empty() {
        return;
    }
    // the strips, while the triangles still have the points they had
    let at = |p: u32, t: u32| copy.get(&(p, t)).copied().unwrap_or(p);
    let mut lines: Vec<((u32, u32), u32)> = m.lines.iter().map(|(&e, &c)| (e, c)).filter(|(e, _)| path.contains_key(e) || path.contains_key(&(e.1, e.0)) || copy.contains_key(&(e.0, m.on_edge(e.0, e.1)[0])) || copy.contains_key(&(e.1, m.on_edge(e.0, e.1)[0]))).collect();
    // and the edges on a wall that a fan ends at
    lines.extend(new_steps);
    lines.sort_unstable();
    for ((a, b), curve) in lines {
        let line = m.lines.remove(&(a, b)).is_some();
        let on = m.on_edge(a, b);
        // the triangle that runs from a to b comes first
        let runs = |t: u32| { let v = m.tris[t as usize]; (0..3).any(|k| v[k] == a && v[(k + 1) % 3] == b) };
        let (t, u) = match on[..] {
            [t, u] => if runs(t) { (t, u) } else { (u, t) },
            [t] => {
                m.lines.insert(key(at(a, t), at(b, t)), curve);
                continue;
            }
            _ => continue,
        };
        // round a the other triangle comes before this one, round b after it
        let p: Vec<u32> = path.get(&(a, b)).map_or(vec![a], |v| v.iter().rev().copied().collect());
        let q: Vec<u32> = path.get(&(b, a)).cloned().unwrap_or(vec![b]);
        debug_assert!(p[0] == at(a, t) && q[0] == at(b, t) && p[p.len() - 1] == at(a, u) && q[q.len() - 1] == at(b, u));
        if p.len() == 1 && q.len() == 1 {
            if line {
                m.lines.insert(key(p[0], q[0]), curve);
            }
            continue;
        }
        let region = m.region[t as usize];
        new.extend(strip(&p, &q).into_iter().map(|t| (t, region, curve)));
    }
    let live: Vec<u32> = m.live().collect();
    for t in live {
        let v = m.tris[t as usize];
        let w = v.map(|p| at(p, t));
        if v != w {
            m.replace(t, w);
        }
    }
    m.lines.extend(parted.into_iter().map(|(p, far, t, curve)| (key(at(p, t), at(far, t)), curve)));
    let made: Vec<(u32, u32)> = new.iter().map(|&(v, region, curve)| (m.append(v, region), curve)).collect();
    // Where one part surface ends is a line, and so is an inward edge a fan has come to.
    let top = |t: u32| unit(normal_of(m.tris[t as usize].map(|p| add(m.x[p as usize], scale(fronts.dir[p as usize], total)))));
    let out = |p: u32| add(m.x[p as usize], scale(fronts.dir[p as usize], total));
    let inward = |t: u32, u: u32, a: u32| {
        let far = m.tris[u as usize].iter().map(|&p| dot(top(t), sub(out(p), out(a)))).fold(0.0, f64::max);
        far > 1e-6 * total && dot(top(t), top(u)) < INWARD
    };
    let mut more = vec![];
    for (t, curve) in made {
        let v = m.tris[t as usize];
        for k in 0..3 {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            if let [t, u] = m.on_edge(a, b)[..] {
                // between copies of a point where the edge bends: a cell there would go round the bend
                let far = |t: u32| m.tris[t as usize].iter().map(|&p| sub(m.x[p as usize], m.x[a as usize])).max_by(|p, q| norm(*p).total_cmp(&norm(*q)));
                // and so does a corner's cap where the edge begins
                let bend = m.x[a as usize] == m.x[b as usize] && matches!((far(t), far(u)), (Some(p), Some(q)) if (norm(p) > 0.0 || norm(q) > 0.0) && -dot(unit(p), unit(q)) < BEND);
                if bend || patch(m.region[t as usize]) != patch(m.region[u as usize]) || inward(t, u, a) {
                    more.push((key(a, b), curve));
                }
            }
        }
    }
    m.lines.extend(more);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::advancing::{stack, surface, unite::Soup};
    use crate::progress::Progress;

    const TOTAL: f64 = 0.05;

    /// The surface mesh of `tris` with its fans, how many points it had before, and its stacks.
    fn opened(tris: Vec<[V3; 3]>) -> (SurfaceMesh, usize, Fronts) {
        let (lo, hi) = ([-5.0; 3], [5.0; 3]);
        let soup = Soup { from: vec![(0, 0.08); tris.len()], tris };
        let r = surface::Reference::new(&soup, lo, hi).unwrap();
        let mut m = surface::remesh(&r, 100_000, &Progress::NONE).unwrap();
        let mut f = stack::aim(&m, lo, hi, |_| true);
        let before = m.x.len();
        open(&mut m, &mut f, lo, hi, TOTAL, |_| 0, &HashSet::new());
        stack::grow(&m, &mut f, lo, hi, TOTAL);
        assert_eq!((m.x.len(), m.x.len()), (f.reach.len(), f.share.len()));
        // still closed, and all its triangles face the same way across each edge
        let mut half: HashMap<(u32, u32), i32> = HashMap::new();
        for t in m.live() {
            let v = m.tris[t as usize];
            (0..3).for_each(|k| *half.entry((v[k], v[(k + 1) % 3])).or_default() += 1);
        }
        assert!(half.iter().all(|(&(a, b), &n)| n == 1 && half.get(&(b, a)) == Some(&1)));
        (m, before, f)
    }

    /// Where the triangle ends up.
    fn top(m: &SurfaceMesh, f: &Fronts, t: u32) -> [V3; 3] {
        m.tris[t as usize].map(|p| add(m.x[p as usize], f.reach[p as usize]))
    }

    #[test]
    fn the_layers_go_round_the_edges_and_corners_of_a_box_at_their_whole_height() {
        let (m, before, f) = opened(surface::tests::cube([0.0; 3], [1.0; 3]));
        assert!(m.x.len() > before + 100);
        // every way out is one height long, and with whole stacks what they enclose is the box, a slab
        // on each side, a quarter of a cylinder along each edge and an eighth of a ball at each corner
        assert!((0..m.x.len()).filter(|&p| !m.of[p].is_empty()).all(|p| (norm(f.reach[p]) - TOTAL).abs() < 1e-9 && f.share[p] == 1.0));
        let volume: f64 = m.live().map(|t| { let v = top(&m, &f, t); dot(v[0], cross(v[1], v[2])) / 6.0 }).sum();
        let round = 1.0 + 6.0 * TOTAL + 3.0 * std::f64::consts::PI * TOTAL.powi(2) + 4.0 / 3.0 * std::f64::consts::PI * TOTAL.powi(3);
        assert!(volume < round && volume > round - 0.15 * (round - 1.0 - 6.0 * TOTAL), "{volume} {round}");
        // no step of a fan turns by much more than half a right angle
        let furthest = m.live().filter(|&t| is_strip(&m, t)).flat_map(|t| { let v = m.tris[t as usize]; (0..3).map(move |k| (v[k], v[(k + 1) % 3])) }).map(|(a, b)| angle(f.dir[a as usize], f.dir[b as usize]).to_degrees()).fold(0.0, f64::max);
        assert!(furthest < 61.0, "{furthest}");
    }

    #[test]
    fn the_layers_go_round_a_knife_edge() {
        // a wedge 1 m long and wide with an edge of 14° along y
        let (a, b, c) = ([0.0, -0.125], [1.0, 0.0], [0.0, 0.125]);
        let q = |k: [f64; 2], y: f64| [k[0], y, k[1]];
        let mut t = vec![[q(a, 0.0), q(b, 0.0), q(c, 0.0)], [q(a, 1.0), q(c, 1.0), q(b, 1.0)]];
        for (u, v) in [(a, b), (b, c), (c, a)] {
            t.push([q(u, 0.0), q(u, 1.0), q(v, 1.0)]);
            t.push([q(u, 0.0), q(v, 1.0), q(v, 0.0)]);
        }
        let (m, _, f) = opened(t);
        // along the edge the stacks are whole, and those in the middle of the fan look straight ahead
        let on: Vec<usize> = (0..m.x.len()).filter(|&i| !m.of[i].is_empty() && m.x[i][0] > 0.999 && (0.1..0.9).contains(&m.x[i][1])).collect();
        assert!(on.len() > 40 && on.iter().all(|&i| f.share[i] == 1.0 && (norm(f.reach[i]) - TOTAL).abs() < 1e-9));
        assert!(on.iter().any(|&i| f.reach[i][0] > 0.9 * TOTAL));
        assert!(m.live().all(|t| norm(normal_of(top(&m, &f, t))) > 1e-6));
    }

    #[test]
    fn edges_that_are_nearly_flat_get_no_fan() {
        // a bar with two edges cut off at 45°
        let o = [[0.0, 0.0], [1.0, 0.0], [1.0, 0.3], [0.7, 0.6], [0.3, 0.6], [0.0, 0.3]];
        let q = |k: usize, y: f64| [o[k % 6][0], y, o[k % 6][1]];
        let mut t = vec![];
        for i in 0..6 {
            t.push([q(i, 0.0), q(i + 1, 1.0), q(i, 1.0)]);
            t.push([q(i, 0.0), q(i + 1, 0.0), q(i + 1, 1.0)]);
        }
        for i in 1..5 {
            t.push([q(0, 0.0), q(i + 1, 0.0), q(i, 0.0)]);
            t.push([q(0, 1.0), q(i, 1.0), q(i + 1, 1.0)]);
        }
        let (m, _, _) = opened(t);
        let ways = |x: f64, z: f64| {
            let mut n: HashMap<[u64; 3], usize> = HashMap::new();
            for i in (0..m.x.len()).filter(|&i| !m.of[i].is_empty() && (m.x[i][0] - x).abs() < 1e-9 && (m.x[i][2] - z).abs() < 1e-9 && (0.05..0.95).contains(&m.x[i][1])) {
                *n.entry(m.x[i].map(f64::to_bits)).or_default() += 1;
            }
            assert!(!n.is_empty());
            (*n.values().min().unwrap(), *n.values().max().unwrap())
        };
        assert_eq!((ways(0.7, 0.6), ways(1.0, 0.3), ways(1.0, 0.0)), ((1, 1), (1, 1), (3, 3)));
    }
}
