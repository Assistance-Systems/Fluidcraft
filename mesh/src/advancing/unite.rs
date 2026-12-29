// SPDX-License-Identifier: AGPL-3.0-or-later
//! One surface round parts that run through each other or stand against each other.
//!
//! A car drawn as a body, a cabin and four wheels is six closed surfaces, and the flow is outside
//! all of them. Every triangle is cut along the surfaces of the other solids that it meets, and
//! a piece stays when the flow is on one side of it and a solid on the other. Two faces in one
//! plane need no rule of their own: where a cabin stands on a body there is a solid on both sides, and
//! where two sides are flush the piece of the first solid stands for both.
//!
//! The pieces are convex, cut along the whole line of each cut, so that nothing has to be
//! triangulated round holes. A corner that comes to lie on the edge of a neighbour that way is
//! put into the neighbour afterwards.

use super::surface::{cut, normal_of, unit};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::V3;
use std::collections::{HashMap, HashSet};

/// Places nearer to each other than this share of the parts' length are the same.
const NEAR: f64 = 1e-6;

/// The triangles of a set of surfaces, each with the surface it is of and its size.
#[derive(Clone, Debug, Default)]
pub struct Soup {
    pub tris: Vec<[V3; 3]>,
    pub from: Vec<(u32, f64)>,
}

/// `soup` as one surface where its solids meet, or as it is where they keep apart or are not
/// closed.
pub fn unite(soup: Soup) -> Soup {
    use rayon::prelude::*;
    if soup.tris.is_empty() {
        return soup;
    }
    let all = Aabb::of_points(soup.tris.iter().flatten());
    let near = NEAR * (0..3).map(|a| all.hi[a] - all.lo[a]).fold(0.0, f64::max);
    let corners = crate::shells::weld(&soup.tris);
    let without = |keep: &[bool]| -> (Vec<[u32; 3]>, Soup) {
        let kept = || (0..keep.len()).filter(|&i| keep[i]);
        (kept().map(|i| corners[i]).collect(), Soup { tris: kept().map(|i| soup.tris[i]).collect(), from: kept().map(|i| soup.from[i]).collect() })
    };
    // The same triangle twice: where two solids stand against each other it has one on each side, and
    // goes. If that leaves nothing closed it was the file that had it twice, and one stays.
    let mut same: HashMap<[u32; 3], Vec<usize>> = HashMap::new();
    for (i, c) in corners.iter().enumerate().filter(|(_, c)| c[0] != c[1] && c[1] != c[2] && c[2] != c[0]) {
        let mut c = *c;
        c.sort_unstable();
        same.entry(c).or_default().push(i);
    }
    let even = |c: [u32; 3]| (c[0] < c[1]) ^ (c[1] < c[2]) ^ (c[2] < c[0]);
    let (mut once, mut open) = (vec![false; corners.len()], vec![false; corners.len()]);
    for t in same.values() {
        once[t[0]] = true;
        open[t[0]] = !matches!(t[..], [i, j] if even(corners[i]) != even(corners[j]));
    }
    let ((corners, soup), shell) = {
        let (a, b) = (without(&open), without(&once));
        match (shells(&a.0, &a.1), shells(&b.0, &b.1)) {
            (Some(s), _) if !a.0.is_empty() => (a, s),
            (_, Some(s)) => (b, s),
            _ => return b.1,
        }
    };
    let n = shell.iter().max().map_or(0, |&s| s as usize + 1);
    let mut lists: Vec<Vec<usize>> = vec![vec![]; n];
    for (t, &s) in shell.iter().enumerate() {
        lists[s as usize].push(t);
    }
    let boxes: Vec<Aabb> = lists.iter().map(|l| grown(Aabb::of_points(l.iter().flat_map(|&t| &soup.tris[t])), near)).collect();
    let touch = |a: &Aabb, b: &Aabb| (0..3).all(|k| a.lo[k] <= b.hi[k] && b.lo[k] <= a.hi[k]);
    if !(0..n).any(|a| (0..a).any(|b| touch(&boxes[a], &boxes[b]))) {
        return soup;
    }
    // is the place `p` inside a solid?
    let inside = |p: V3| {
        (0..n).any(|s| (0..3).all(|a| p[a] >= boxes[s].lo[a] && p[a] <= boxes[s].hi[a]) && winding(p, lists[s].iter().map(|&t| soup.tris[t])).abs() > 0.5)
    };
    let mut x = vec![[0.0; 3]; corners.iter().flatten().max().map_or(0, |&m| m as usize + 1)];
    for (c, t) in corners.iter().zip(&soup.tris) {
        (0..3).for_each(|k| x[c[k] as usize] = t[k]);
    }
    if let Some(c) = super::meet::cut(x, &corners, &shell, near) {
        return outside(c, &soup, near, inside);
    }
    let bvh = Bvh::new(soup.tris.iter().map(|t| grown(Aabb::of_points(t.iter()), near)).collect());
    // the pieces each triangle falls into, and whether no other solid comes near it
    let cut: Vec<(Vec<Vec<V3>>, bool)> = (0..soup.tris.len())
        .into_par_iter()
        .map(|i| {
            let t = soup.tris[i];
            let mut out = vec![t.to_vec()];
            let mut cuts = vec![];
            bvh.query_box(&Aabb::of_points(t.iter()), |j| {
                if shell[j] != shell[i] {
                    cuts.push(j);
                }
            });
            cuts.sort_unstable();
            let alone = cuts.is_empty();
            for j in cuts {
                for s in meeting(t, soup.tris[j], near) {
                    out = out.into_iter().flat_map(|p| parted(p, s, normal_of(t), near)).collect();
                }
            }
            (out, alone)
        })
        .collect();
    let stays = |i: usize, p: &[V3]| {
        let c = scale(p.iter().fold([0.0; 3], |s, &q| add(s, q)), 1.0 / p.len() as f64);
        let off = scale(unit(normal_of(soup.tris[i])), 3.0 * near);
        if inside(add(c, off)) == inside(sub(c, off)) {
            return false;
        }
        // a face another solid has as well is the first solid's
        let mut twice = false;
        bvh.query_box(&Aabb { lo: c, hi: c }, |j| {
            let q = crate::snap::closest_on_triangle(c, &soup.tris[j]);
            let (a, b) = (unit(normal_of(soup.tris[i])), unit(normal_of(soup.tris[j])));
            twice |= shell[j] < shell[i] && norm(sub(q, c)) < near && dot(a, b).abs() > 0.999;
        });
        !twice
    };
    // triangles no other solid is near and that join each other stay or go together
    let whole = joined(&corners, &cut);
    let mut first: HashMap<usize, usize> = HashMap::new();
    for (i, &w) in whole.iter().enumerate() {
        if cut[i].1 {
            first.entry(w).or_insert(i);
        }
    }
    let answers: HashMap<usize, bool> = first.into_iter().collect::<Vec<_>>().into_par_iter().map(|(w, i)| (w, stays(i, &soup.tris[i]))).collect();
    let kept: Vec<(usize, Vec<V3>)> = (0..cut.len())
        .into_par_iter()
        .flat_map_iter(|i| {
            let (p, alone) = &cut[i];
            let keep: Vec<Vec<V3>> = if *alone { if answers[&whole[i]] { p.clone() } else { vec![] } } else { p.iter().filter(|q| stays(i, q)).cloned().collect() };
            keep.into_iter().map(move |q| (i, q))
        })
        .collect();
    mended(&kept, &soup, near)
}

/// The pieces of `c` that the flow is at one side of.
fn outside(c: super::meet::Cut, soup: &Soup, near: f64, inside: impl Fn(V3) -> bool + Sync) -> Soup {
    use rayon::prelude::*;
    let area = |i: usize| norm(normal_of(c.tris[i].0.map(|p| c.x[p as usize])));
    // the largest of each group answers for it
    let mut large: HashMap<u32, usize> = HashMap::new();
    for (i, &g) in c.group.iter().enumerate() {
        let l = large.entry(g).or_insert(i);
        if area(i) > area(*l) {
            *l = i;
        }
    }
    let stays: HashMap<u32, bool> = large
        .into_par_iter()
        .map(|(g, i)| {
            let (t, of) = c.tris[i];
            let m = scale(t.iter().fold([0.0; 3], |s, &p| add(s, c.x[p as usize])), 1.0 / 3.0);
            let off = scale(unit(normal_of(soup.tris[of as usize])), 0.1 * near);
            (g, inside(add(m, off)) != inside(sub(m, off)))
        })
        .collect();
    let tris: Vec<Tri> = c.tris.iter().zip(&c.group).filter(|t| stays[t.1]).map(|t| (t.0 .0, t.0 .1 as usize)).collect();
    let given: Vec<bool> = (0..c.x.len()).map(|p| p < c.given).collect();
    let tris = tidied(&c.x, tris, |t| scraps(&c.x, &given, t, near));
    Soup { tris: tris.iter().map(|t| t.0.map(|p| c.x[p as usize])).collect(), from: tris.iter().map(|t| soup.from[t.1]).collect() }
}

/// How high a foot is, in cells of the surface.
const FOOT: f64 = 0.5;

/// Give what stands on a side of the domain with a rounded or slanting underside a foot.
///
/// Between a wheel and the ground the room for the flow goes down to nothing, and no cell fits into
/// the end of it. There the part is taken to go straight down from where it is half a cell off the
/// ground. Walls that stand upright on the ground, and slopes that rise from it, stay as they are.
/// Returns how many places got one.
pub fn stand(soup: &mut Soup, lo: V3, hi: V3) -> usize {
    let mut feet = 0;
    for a in 0..3 {
        for (at, up) in [(lo[a], 1.0), (hi[a], -1.0)] {
            feet += stand_on(soup, a, at, up);
        }
    }
    feet
}

fn stand_on(soup: &mut Soup, a: usize, at: f64, up: f64) -> usize {
    let all = Aabb::of_points(soup.tris.iter().flatten());
    let near = NEAR * (0..3).map(|a| all.hi[a] - all.lo[a]).fold(0.0, f64::max);
    let over = |p: V3| (p[a] - at) * up;
    let low = |i: usize| soup.tris[i].iter().map(|&p| over(p)).fold(f64::INFINITY, f64::min);
    // an underside at less than 30 degrees to the side, that meets it
    let tight = |i: usize| {
        let n = unit(normal_of(soup.tris[i]));
        low(i) < near && low(i) > -near && n[a] * up < -0.866 && soup.tris[i].iter().any(|&p| over(p) > near)
    };
    let tights: Vec<usize> = (0..soup.tris.len()).filter(|&i| tight(i)).collect();
    if tights.is_empty() {
        return 0;
    }
    let high = FOOT * tights.iter().map(|&i| soup.from[i].1).fold(f64::INFINITY, f64::min);
    // the pieces of the surface below that height
    let corners = crate::shells::weld(&soup.tris);
    let mut parent: Vec<u32> = (0..soup.tris.len() as u32).collect();
    let mut on: HashMap<(u32, u32), u32> = HashMap::new();
    for (t, c) in corners.iter().enumerate() {
        for k in 0..3 {
            let (i, j) = (k, (k + 1) % 3);
            if over(soup.tris[t][i]).min(over(soup.tris[t][j])) < high {
                let e = (c[i].min(c[j]), c[i].max(c[j]));
                if let Some(&u) = on.get(&e) {
                    let (x, y) = (root(&mut parent, t as u32), root(&mut parent, u));
                    parent[x.max(y) as usize] = x.min(y);
                }
                on.insert(e, t as u32);
            }
        }
    }
    let feet: HashSet<u32> = tights.iter().map(|&t| root(&mut parent, t as u32)).collect();
    let mut out = Soup::default();
    for (t, tri) in soup.tris.iter().enumerate() {
        let from = soup.from[t];
        if low(t) >= high || !feet.contains(&root(&mut parent, t as u32)) {
            out.tris.push(*tri);
            out.from.push(from);
            continue;
        }
        let level = at + up * high;
        let p = cut(tri, a, level, up);
        for i in 1..p.len().max(1) - 1 {
            out.tris.push([p[0], p[i], p[i + 1]]);
            out.from.push(from);
        }
        // straight down from the edge along the cut
        for i in 0..p.len() {
            let (b, c) = (p[i], p[(i + 1) % p.len()]);
            if b[a] == level && c[a] == level && norm(sub(b, c)) > 0.0 && p.len() > 2 {
                let down = |mut q: V3| { q[a] = at; q };
                out.tris.extend([[c, b, down(b)], [c, down(b), down(c)]]);
                out.from.extend([from; 2]);
            }
        }
    }
    *soup = out;
    feet.len()
}

fn grown(b: Aabb, by: f64) -> Aabb {
    Aabb { lo: b.lo.map(|v| v - by), hi: b.hi.map(|v| v + by) }
}

/// The solid each triangle is of: triangles joined by their edges. `None` when a solid is not closed.
fn shells(corners: &[[u32; 3]], soup: &Soup) -> Option<Vec<u32>> {
    let mut edges: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (t, c) in corners.iter().enumerate() {
        for (a, b) in sides(*c) {
            edges.entry((a, b)).or_default().push(t as u32);
        }
    }
    if edges.iter().any(|(e, t)| e.0 != e.1 && t.len() % 2 != 0) {
        return None;
    }
    let mut parent: Vec<u32> = (0..corners.len() as u32).collect();
    let mut join = |a: u32, b: u32| {
        let (a, b) = (root(&mut parent, a), root(&mut parent, b));
        parent[a.max(b) as usize] = a.min(b);
    };
    for (&e, t) in &edges {
        match t[..] {
            [a, b] => join(a, b),
            _ => match pairs(e, t, corners, soup) {
                Some(p) => p.into_iter().for_each(|(a, b)| join(a, b)),
                None => t[1..].iter().for_each(|&u| join(t[0], u)),
            },
        }
    }
    let mut id: HashMap<u32, u32> = HashMap::new();
    Some((0..corners.len() as u32).map(|t| { let r = root(&mut parent, t); let n = id.len() as u32; *id.entry(r).or_insert(n) }).collect())
}

/// Which of the triangles `t` round the edge `e`, where solids touch, belong together: those of one
/// part, or else those with nothing but the inside of a solid between them. `None` when that is
/// not clear, and they stay one.
fn pairs(e: (u32, u32), t: &[u32], corners: &[[u32; 3]], soup: &Soup) -> Option<Vec<(u32, u32)>> {
    let mut of: HashMap<u32, Vec<u32>> = HashMap::new();
    t.iter().for_each(|&t| of.entry(soup.from[t as usize].0).or_default().push(t));
    if of.values().all(|t| t.len() == 2) {
        return Some(of.into_values().map(|t| (t[0], t[1])).collect());
    }
    // round the edge, seen along it: a triangle that runs along it has its solid behind it, one that
    // runs against it before it
    let at = |t: u32, p: u32| soup.tris[t as usize][corners[t as usize].iter().position(|&q| q == p).unwrap_or(0)];
    let from = at(t[0], e.0);
    let along = unit(sub(at(t[0], e.1), from));
    let square = |t: u32| { let c = corners[t as usize].into_iter().find(|&p| p != e.0 && p != e.1).unwrap_or(e.0); let d = sub(at(t, c), from); unit(sub(d, scale(along, dot(d, along)))) };
    let u = square(t[0]);
    let v = cross(along, u);
    let runs = |t: u32| { let c = corners[t as usize]; (0..3).any(|k| c[k] == e.0 && c[(k + 1) % 3] == e.1) };
    let mut round: Vec<(i64, bool, u32)> = t.iter().map(|&t| { let d = square(t); ((dot(d, v).atan2(dot(d, u)) * 1e6).round() as i64, !runs(t), t) }).collect();
    round.sort_unstable();
    let n = round.len();
    let first = round.iter().position(|r| r.1)?;
    (0..n / 2).map(|k| { let (a, b) = (round[(first + 2 * k) % n], round[(first + 2 * k + 1) % n]); (a.1 && !b.1).then_some((a.2, b.2)) }).collect()
}

fn root(parent: &mut [u32], mut i: u32) -> u32 {
    while parent[i as usize] != i {
        parent[i as usize] = parent[parent[i as usize] as usize];
        i = parent[i as usize];
    }
    i
}

/// Groups of triangles that no other solid is near and that share edges.
fn joined(corners: &[[u32; 3]], cut: &[(Vec<Vec<V3>>, bool)]) -> Vec<usize> {
    let mut parent: Vec<u32> = (0..corners.len() as u32).collect();
    let mut at: HashMap<(u32, u32), u32> = HashMap::new();
    for (t, c) in corners.iter().enumerate().filter(|(t, _)| cut[*t].1) {
        for k in 0..3 {
            let (a, b) = (c[k], c[(k + 1) % 3]);
            if let Some(&u) = at.get(&(a.min(b), a.max(b))) {
                let (x, y) = (root(&mut parent, t as u32), root(&mut parent, u));
                parent[x.max(y) as usize] = x.min(y);
            }
            at.insert((a.min(b), a.max(b)), t as u32);
        }
    }
    (0..corners.len() as u32).map(|t| root(&mut parent, t) as usize).collect()
}

/// The winding number of a closed surface about `p`, by the solid angles of its triangles
/// (A. van Oosterom, J. Strackee (1983), *The solid angle of a plane triangle*, IEEE Trans.
/// Biomed. Eng. BME-30, 125–126).
fn winding(p: V3, tris: impl Iterator<Item = [V3; 3]>) -> f64 {
    let mut sum = 0.0;
    for t in tris {
        let [a, b, c] = t.map(|q| sub(q, p));
        let (x, y, z) = (norm(a), norm(b), norm(c));
        sum += dot(a, cross(b, c)).atan2(x * y * z + dot(a, b) * z + dot(b, c) * x + dot(c, a) * y);
    }
    sum / (2.0 * std::f64::consts::PI)
}

/// The lines on triangle `a` along which `b` meets it: one where it goes through, the edges of `b`
/// where both are in one plane.
fn meeting(a: [V3; 3], b: [V3; 3], near: f64) -> Vec<[V3; 2]> {
    let (n, m) = (unit(normal_of(a)), unit(normal_of(b)));
    let da = a.map(|p| dot(sub(p, b[0]), m));
    let db = b.map(|p| dot(sub(p, a[0]), n));
    if db.iter().all(|d| d.abs() < near) || da.iter().all(|d| d.abs() < near) {
        return (0..3).map(|k| [b[k], b[(k + 1) % 3]]).collect();
    }
    if db.iter().all(|&d| d > near) || db.iter().all(|&d| d < -near) || da.iter().all(|&d| d > near) || da.iter().all(|&d| d < -near) {
        return vec![];
    }
    // where each triangle meets the plane of the other, along the line the planes share
    let along = cross(n, m);
    if norm(along) < 1e-12 {
        return vec![];
    }
    let along = unit(along);
    let span = |t: [V3; 3], d: [f64; 3]| {
        let mut ends: Vec<V3> = vec![];
        for k in 0..3 {
            let (i, j) = (k, (k + 1) % 3);
            if d[i].abs() <= near {
                ends.push(t[i]);
            }
            if (d[i] > near && d[j] < -near) || (d[i] < -near && d[j] > near) {
                ends.push(add(t[i], scale(sub(t[j], t[i]), d[i] / (d[i] - d[j]))));
            }
        }
        let by = |p: &V3, q: &V3| dot(*p, along).total_cmp(&dot(*q, along));
        Some((ends.iter().copied().min_by(by)?, ends.iter().copied().max_by(by)?))
    };
    let (Some((p0, p1)), Some((q0, q1))) = (span(a, da), span(b, db)) else { return vec![] };
    let at = |p: V3| dot(p, along);
    let lo = if at(p0) > at(q0) { p0 } else { q0 };
    let hi = if at(p1) < at(q1) { p1 } else { q1 };
    if at(hi) - at(lo) > near { vec![[lo, hi]] } else { vec![] }
}

/// The convex piece `p` in the plane with normal `n`, cut along the line of `s` when `s` runs
/// through its inside.
fn parted(p: Vec<V3>, s: [V3; 2], n: V3, near: f64) -> Vec<Vec<V3>> {
    let along = sub(s[1], s[0]);
    let side = unit(cross(n, along));
    if norm(side) == 0.0 {
        return vec![p];
    }
    let d: Vec<f64> = p.iter().map(|&q| dot(sub(q, s[0]), side)).collect();
    if d.iter().all(|&v| v > -near) || d.iter().all(|&v| v < near) {
        return vec![p];
    }
    let (mut left, mut right, mut on) = (vec![], vec![], vec![]);
    for i in 0..p.len() {
        let j = (i + 1) % p.len();
        if d[i] >= -near {
            left.push(p[i]);
        }
        if d[i] <= near {
            right.push(p[i]);
        }
        if d[i].abs() <= near {
            on.push(p[i]);
        } else if (d[i] > near && d[j] < -near) || (d[i] < -near && d[j] > near) {
            let q = add(p[i], scale(sub(p[j], p[i]), d[i] / (d[i] - d[j])));
            left.push(q);
            right.push(q);
            on.push(q);
        }
    }
    // does the cut itself, and not only its line, come into the piece?
    let l = dot(along, along);
    let at: Vec<f64> = on.iter().map(|&q| dot(sub(q, s[0]), along) / l).collect();
    let (lo, hi) = (at.iter().copied().fold(f64::INFINITY, f64::min).max(0.0), at.iter().copied().fold(f64::NEG_INFINITY, f64::max).min(1.0));
    if (hi - lo) * l.sqrt() <= near { vec![p] } else { vec![left, right] }
}

/// The pieces as triangles that share whole edges.
fn mended(kept: &[(usize, Vec<V3>)], soup: &Soup, near: f64) -> Soup {
    // one place for corners that are the same
    let g = 4.0 * near;
    let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
    let mut x: Vec<V3> = vec![];
    let mut id = |p: V3| -> u32 {
        let c = p.map(|v| (v / g).floor() as i64);
        for i in -1..=1 {
            for j in -1..=1 {
                for k in -1..=1 {
                    if let Some(&q) = grid.get(&[c[0] + i, c[1] + j, c[2] + k]).and_then(|v| v.iter().find(|&&q| norm(sub(x[q as usize], p)) < 2.0 * near)) {
                        return q;
                    }
                }
            }
        }
        x.push(p);
        grid.entry(c).or_default().push(x.len() as u32 - 1);
        x.len() as u32 - 1
    };
    let polys: Vec<(usize, Vec<u32>)> = kept
        .iter()
        .map(|(t, p)| {
            let mut v: Vec<u32> = p.iter().map(|&q| id(q)).collect();
            v.dedup();
            while v.len() > 1 && v[0] == v[v.len() - 1] {
                v.pop();
            }
            (*t, v)
        })
        .filter(|(_, v)| v.len() > 2)
        .collect();
    let points = Bvh::new(x.iter().map(|&p| grown(Aabb { lo: p, hi: p }, near)).collect());
    let mut tris: Vec<Tri> = vec![];
    for (t, v) in polys {
        // the corners that lie on its edges
        let mut full: Vec<u32> = vec![];
        for k in 0..v.len() {
            let (a, b) = (v[k], v[(k + 1) % v.len()]);
            let (p, q) = (x[a as usize], x[b as usize]);
            let along = sub(q, p);
            let l = norm(along);
            full.push(a);
            let mut on: Vec<(f64, u32)> = vec![];
            points.query_box(&grown(Aabb::of_points([p, q].iter()), 2.0 * near), |i| {
                let i = i as u32;
                let r = sub(x[i as usize], p);
                let s = dot(r, along) / (l * l);
                if i != a && i != b && s > 0.0 && s < 1.0 && norm(sub(r, scale(along, s))) < 2.0 * near {
                    on.push((s, i));
                }
            });
            on.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            full.extend(on.into_iter().map(|o| o.1));
        }
        // corners cut off one by one, those that make the best triangles first
        while full.len() > 2 {
            let n = full.len();
            let shape = |k: usize| {
                let c = [(k + n - 1) % n, k, (k + 1) % n].map(|i| x[full[i] as usize]);
                let longest = (0..3).map(|i| dot(sub(c[i], c[(i + 1) % 3]), sub(c[i], c[(i + 1) % 3]))).fold(0.0, f64::max);
                norm(normal_of(c)) / longest
            };
            // the rest must not become a line
            let flat = |k: usize| n > 3 && { let rest: Vec<V3> = (0..n).filter(|&i| i != k).map(|i| x[full[i] as usize]).collect(); (1..rest.len() - 1).all(|i| { let v = [rest[0], rest[i], rest[i + 1]]; norm(normal_of(v)) < 4.0 * near * norm(sub(v[1], v[0])).max(norm(sub(v[2], v[0]))) }) };
            let k = (0..n).filter(|&k| !flat(k)).max_by(|&i, &j| shape(i).total_cmp(&shape(j))).unwrap_or(0);
            tris.push(([(k + n - 1) % n, k, (k + 1) % n].map(|i| full[i]), t));
            full.remove(k);
        }
    }
    let given: HashSet<[u64; 3]> = soup.tris.iter().flatten().map(|p| p.map(f64::to_bits)).collect();
    let given: Vec<bool> = x.iter().map(|p| given.contains(&p.map(f64::to_bits))).collect();
    let tris = tidied(&x, tris, |t| scraps(&x, &given, t, near));
    Soup { tris: tris.iter().map(|t| t.0.map(|p| x[p as usize])).collect(), from: tris.iter().map(|t| soup.from[t.1]).collect() }
}

type Tri = ([u32; 3], usize);

/// What to take out of a surface: edges to draw together, each with the corner that stays first, and
/// which triangles are too flat.
struct Pick {
    short: Vec<(f64, u32, u32)>,
    flat: Vec<bool>,
}

fn sides(c: [u32; 3]) -> [(u32, u32); 3] {
    [(0, 1), (1, 2), (2, 0)].map(|(i, j)| (c[i].min(c[j]), c[i].max(c[j])))
}

/// The height of a triangle over its longest side.
fn height(p: [V3; 3]) -> f64 {
    norm(normal_of(p)) / (0..3).map(|k| norm(sub(p[(k + 1) % 3], p[k]))).fold(1e-300, f64::max)
}

/// What the cuts leave behind that is hardly there.
///
/// Where one part's edge runs along another's surface at a very small angle, the cuts of the
/// triangles on the two sides of it come out a few times the tolerance apart, and slivers lie on each
/// other between them.
fn scraps(x: &[V3], given: &[bool], tris: &[Tri], near: f64) -> Pick {
    const SHORT: f64 = 6.0;
    const FLAT: f64 = 40.0;
    let len = |a: u32, b: u32| norm(sub(x[a as usize], x[b as usize]));
    Pick {
        // a corner the parts came with stays where it is
        short: tris.iter().flat_map(|t| sides(t.0)).filter(|&(a, b)| len(a, b) < SHORT * near && !(given[a as usize] && given[b as usize])).map(|(a, b)| if given[b as usize] { (len(a, b), b, a) } else { (len(a, b), a, b) }).collect(),
        flat: tris.iter().map(|t| height(t.0.map(|p| x[p as usize])) < FLAT * near).collect(),
    }
}

/// The strips between two edges that are far nearer to each other than a cell is wide, as the blunt
/// trailing edge of a wing: the mesh cannot show them, and with one edge in their place the layers
/// go round it as round any other. A sheet so thin that its two sides would become one stays.
fn strips(x: &[V3], size: &[f64], tris: &[Tri]) -> Pick {
    /// The width, in cells.
    const WIDTH: f64 = 0.12;
    /// The length, in cells, from which on it is a strip.
    const LENGTH: f64 = 2.0;
    /// The cosine of the sharpest turn left.
    const TURN: f64 = -0.99;
    let at = |p: u32| x[p as usize];
    let normal: Vec<V3> = tris.iter().map(|t| unit(normal_of(t.0.map(at)))).collect();
    let flat: Vec<bool> = tris.iter().map(|t| height(t.0.map(at)) < WIDTH * size[t.1]).collect();
    let mut on: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    // the faces round each corner that are more than a strip
    let mut round: HashMap<u32, Vec<V3>> = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        sides(t.0).into_iter().for_each(|e| on.entry(e).or_default().push(i));
        if !flat[i] {
            t.0.iter().for_each(|&p| round.entry(p).or_default().push(normal[i]));
        }
    }
    let cos = super::surface::SHARP.to_radians().cos();
    let sharp = |e: &(u32, u32)| matches!(on[e][..], [i, j] if dot(normal[i], normal[j]) < cos);
    let mut line: HashMap<u32, Vec<u32>> = HashMap::new();
    for e in on.keys().filter(|e| sharp(e)) {
        line.entry(e.0).or_default().push(e.1);
        line.entry(e.1).or_default().push(e.0);
    }
    // the strips, whole: the end of a face that narrows to a point is none
    let narrow: Vec<usize> = (0..tris.len()).filter(|&i| flat[i] && tris[i].0.iter().all(|p| line.contains_key(p))).collect();
    let mut parent: Vec<u32> = (0..tris.len() as u32).collect();
    for e in narrow.iter().flat_map(|&i| sides(tris[i].0)) {
        if let [i, j] = on[&e][..] {
            if narrow.binary_search(&i).is_ok() && narrow.binary_search(&j).is_ok() && dot(normal[i], normal[j]) > 0.9 {
                let (a, b) = (root(&mut parent, i as u32), root(&mut parent, j as u32));
                parent[a.max(b) as usize] = a.min(b);
            }
        }
    }
    // how large each is, and how much of its rim is sharp
    let mut span: HashMap<u32, (Aabb, f64, f64)> = HashMap::new();
    for &i in &narrow {
        let b = Aabb::of_points(tris[i].0.map(at).iter());
        let g = root(&mut parent, i as u32);
        let s = span.entry(g).or_insert((b, 0.0, 0.0));
        s.0 = Aabb { lo: [0, 1, 2].map(|k| s.0.lo[k].min(b.lo[k])), hi: [0, 1, 2].map(|k| s.0.hi[k].max(b.hi[k])) };
        for e in sides(tris[i].0) {
            if !on[&e].iter().any(|&j| j != i && narrow.binary_search(&j).is_ok() && root(&mut parent, j as u32) == g) {
                let l = norm(sub(at(e.0), at(e.1)));
                s.1 += l;
                s.2 += if sharp(&e) { l } else { 0.0 };
            }
        }
    }
    let mut strip = vec![false; tris.len()];
    for &i in &narrow {
        let (b, rim, edge) = span[&root(&mut parent, i as u32)];
        strip[i] = norm(sub(b.hi, b.lo)) > LENGTH * size[tris[i].1] && edge > 0.95 * rim;
    }
    let open = |a: &[V3], b: &[V3]| a.iter().all(|&n| b.iter().all(|&m| dot(n, m) > TURN));
    let none = vec![];
    let at_point = |p: u32| round.get(&p).unwrap_or(&none);
    // does the line that comes to `p` go on to `q`?
    let along = |p: u32, q: u32| line[&p].iter().any(|&r| r != q && dot(unit(sub(at(q), at(p))), unit(sub(at(p), at(r)))) > 0.9);
    let short = on
        .iter()
        .filter(|(&(a, b), t)| {
            t.iter().any(|&i| strip[i]) && norm(sub(at(a), at(b))) < WIDTH * t.iter().map(|&i| size[tris[i].1]).fold(f64::INFINITY, f64::min) && !(sharp(&(a, b)) && (along(a, b) || along(b, a))) && open(at_point(a), at_point(b))
        })
        .map(|(&(a, b), _)| (norm(sub(at(a), at(b))), a, b))
        .collect();
    let thin = |i: usize| {
        let c = tris[i].0;
        let long = sides(c).into_iter().max_by(|a, b| norm(sub(at(a.0), at(a.1))).total_cmp(&norm(sub(at(b.0), at(b.1))))).unwrap_or((c[0], c[1]));
        let tip = c.into_iter().find(|&p| p != long.0 && p != long.1).unwrap_or(c[0]);
        let over: Vec<V3> = on[&long].iter().filter(|&&j| j != i).map(|&j| normal[j]).collect();
        strip[i] && sharp(&long) && open(&over, at_point(tip))
    };
    Pick { short, flat: (0..tris.len()).map(thin).collect() }
}

/// Pieces of sharp edges that are far shorter than the cells, as between a wing's trailing edge and the
/// next corner of its outline. A strip drawn together beside them has turned them, and at each such
/// turn there would be a corner.
fn steps(x: &[V3], size: &[f64], tris: &[Tri]) -> Pick {
    /// The length, in cells.
    const STEP: f64 = 0.03;
    let at = |p: u32| x[p as usize];
    let normal: Vec<V3> = tris.iter().map(|t| unit(normal_of(t.0.map(at)))).collect();
    let mut on: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        sides(t.0).into_iter().for_each(|e| on.entry(e).or_default().push(i));
    }
    let cos = super::surface::SHARP.to_radians().cos();
    let mut lines: HashMap<u32, usize> = HashMap::new();
    let mut short = vec![];
    for (&(a, b), t) in on.iter().filter(|(_, t)| matches!(t[..], [i, j] if dot(normal[i], normal[j]) < cos)) {
        *lines.entry(a).or_default() += 1;
        *lines.entry(b).or_default() += 1;
        let l = norm(sub(at(a), at(b)));
        if l < STEP * t.iter().map(|&i| size[tris[i].1]).fold(f64::INFINITY, f64::min) {
            short.push((l, a, b));
        }
    }
    let ends: HashSet<u32> = short.iter().flat_map(|e| [e.1, e.2]).collect();
    let mut round: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        t.0.iter().filter(|p| ends.contains(p)).for_each(|&p| round.entry(p).or_default().push(i));
    }
    // the faces at `p` that `q` is not on look along the way from `q`: outwards (1), back (-1) or both ways
    let looks = |p: u32, q: u32| {
        let e = unit(sub(at(p), at(q)));
        let to = round[&p].iter().filter(|&&i| !tris[i].0.contains(&q)).map(|&i| dot(normal[i], e));
        to.fold([false; 2], |s, d| [s[0] || d > 0.5, s[1] || d < -0.5])
    };
    // no triangle turns over with `b` at `a` where the line goes on past `b`. At a corner of more lines the
    // faces stay as they are, and the way between the two is not through a sheet or across a slit
    let may = |a: u32, b: u32| {
        let corner = lines[&b] > 2;
        let least = if corner { 0.98 } else { 0.5 };
        let (u, v) = (looks(a, b), looks(b, a));
        lines[&b] >= 2
            && !(corner && (u[0] && v[0] || u[1] && v[1]))
            && round[&b].iter().filter(|&&i| !tris[i].0.contains(&a)).all(|&i| {
                let n = normal_of(tris[i].0.map(|p| at(if p == b { a } else { p })));
                dot(n, normal[i]) > least * norm(n)
            })
    };
    let short = short.into_iter().filter_map(|(l, a, b)| if may(a, b) { Some((l, a, b)) } else { may(b, a).then_some((l, b, a)) }).collect();
    Pick { short, flat: vec![false; tris.len()] }
}

/// `soup` without the strips that are far narrower than its cells.
pub fn without_strips(soup: Soup) -> Soup {
    let corners = crate::shells::weld(&soup.tris);
    let mut x = vec![[0.0; 3]; corners.iter().flatten().max().map_or(0, |&m| m as usize + 1)];
    for (c, t) in corners.iter().zip(&soup.tris) {
        (0..3).for_each(|k| x[c[k] as usize] = t[k]);
    }
    let size: Vec<f64> = soup.from.iter().map(|f| f.1).collect();
    let tris = tidied(&x, corners.into_iter().enumerate().map(|(i, c)| (c, i)).collect(), |t| strips(&x, &size, t));
    let tris = tidied(&x, tris, |t| steps(&x, &size, t));
    Soup { tris: tris.iter().map(|t| t.0.map(|p| x[p as usize])).collect(), from: tris.iter().map(|t| soup.from[t.1]).collect() }
}

/// The triangles without the edges and the triangles that `pick` finds, as long as it finds any.
///
/// A short edge is drawn together. A flat triangle goes with one of those on its longest edge, which
/// is then split at the corner between: what is added is the outside of a tetrahedron with hardly any
/// height, so a closed surface stays closed. Two triangles with the same corners take each other
/// away for the same reason.
fn tidied(x: &[V3], mut tris: Vec<Tri>, pick: impl Fn(&[Tri]) -> Pick) -> Vec<Tri> {
    let len = |a: u32, b: u32| norm(sub(x[a as usize], x[b as usize]));
    let sorted = |mut c: [u32; 3]| { c.sort_unstable(); c };
    for _ in 0..30 {
        let mut same = true;
        // the shortest first and each corner once
        let mut short = pick(&tris).short;
        short.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut to: HashMap<u32, u32> = HashMap::new();
        let mut stay: HashSet<u32> = HashSet::new();
        for (_, a, b) in short {
            if !(to.contains_key(&a) || to.contains_key(&b) || stay.contains(&b)) {
                to.insert(b, a);
                stay.insert(a);
                same = false;
            }
        }
        let line = |c: [u32; 3]| c[0] == c[1] || c[1] == c[2] || c[2] == c[0];
        tris.iter_mut().for_each(|t| t.0 = t.0.map(|p| *to.get(&p).unwrap_or(&p)));
        tris.retain(|t| !line(t.0));
        // the flat ones
        let thin = pick(&tris).flat;
        let key = |a: u32, b: u32| (a.min(b), a.max(b));
        let mut on: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
        if thin.contains(&true) {
            for (i, (c, _)) in tris.iter().enumerate() {
                sides(*c).into_iter().for_each(|e| on.entry(e).or_default().push(i));
            }
        }
        let mut done: HashSet<usize> = HashSet::new();
        let mut more = vec![];
        for i in 0..tris.len() {
            let (c, _) = tris[i];
            if !thin[i] || done.contains(&i) {
                continue;
            }
            let k = (0..3).max_by(|&i, &j| len(c[i], c[(i + 1) % 3]).total_cmp(&len(c[j], c[(j + 1) % 3]))).unwrap_or(0);
            let (a, b, tip) = (c[k], c[(k + 1) % 3], c[(k + 2) % 3]);
            // the best of the others there: one that is no sliver itself if there is any
            let other = on[&key(a, b)].iter().copied().filter(|&j| j != i && !done.contains(&j)).min_by_key(|&j| (thin[j], j));
            let Some(j) = other else { continue };
            let (d, from) = tris[j];
            done.extend([i, j]);
            for end in [a, b] {
                // the other one with this end moved to the corner between
                more.push((d.map(|p| if p == end { tip } else { p }), from));
            }
            same = false;
        }
        let mut k = 0;
        tris.retain(|_| { k += 1; !done.contains(&(k - 1)) });
        tris.extend(more);
        // twice the same is nothing, and so is one that has become a line
        tris.retain(|t| !line(t.0));
        let mut seen: HashMap<[u32; 3], usize> = HashMap::new();
        let mut gone = vec![false; tris.len()];
        for (i, (c, _)) in tris.iter().enumerate() {
            if let Some(j) = seen.remove(&sorted(*c)) {
                (gone[i], gone[j]) = (true, true);
                same = false;
            } else {
                seen.insert(sorted(*c), i);
            }
        }
        let mut k = 0;
        tris.retain(|_| { k += 1; !gone[k - 1] });
        if same {
            break;
        }
    }
    tris
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::advancing::surface::tests::cube;

    fn soup(parts: &[Vec<[V3; 3]>]) -> Soup {
        let mut s = Soup::default();
        for (i, p) in parts.iter().enumerate() {
            s.tris.extend(p);
            s.from.extend(p.iter().map(|_| (i as u32, 0.1)));
        }
        s
    }

    fn volume(s: &Soup) -> f64 {
        s.tris.iter().map(|t| dot(t[0], cross(t[1], t[2])) / 6.0).sum()
    }

    fn closed(s: &Soup) -> bool {
        shells(&crate::shells::weld(&s.tris), s).is_some()
    }

    #[test]
    fn solids_that_meet_become_one_closed_surface() {
        let a = cube([0.0; 3], [2.0, 1.0, 1.0]);
        // through a face, standing on a face, and flush with a side
        for (lo, hi, v) in [([0.5, 0.3, 0.6], [1.1, 0.7, 1.4], 2.0 + 0.6 * 0.4 * 0.4), ([0.5, 0.3, 1.0], [1.1, 0.7, 1.4], 2.0 + 0.6 * 0.4 * 0.4), ([0.5, 0.0, 0.6], [1.1, 0.7, 1.4], 2.0 + 0.6 * 0.7 * 0.4)] {
            let u = unite(soup(&[a.clone(), cube(lo, hi)]));
            assert!(closed(&u) && (volume(&u) - v).abs() < 1e-5, "{lo:?}: {} {v}", volume(&u));
        }
        // one inside the other, the same twice, and two that keep apart
        assert!((volume(&unite(soup(&[a.clone(), cube([0.2; 3], [0.4; 3])]))) - 2.0).abs() < 1e-9);
        assert!((volume(&unite(soup(&[a.clone(), a.clone()]))) - 2.0).abs() < 1e-9);
        assert_eq!(unite(soup(&[a.clone(), cube([3.0; 3], [4.0; 3])])).tris.len(), 24);
        // on each other with the same outline, as two parts, as one, and cut along the other diagonal
        let b = cube([0.0, 0.0, 1.0], [2.0, 1.0, 1.5]);
        let turned: Vec<[V3; 3]> = b.iter().map(|t| t.map(|p| [2.0 - p[0], p[1], 2.5 - p[2]])).map(|t| t.map(|p| [p[0], 1.0 - p[1], p[2]])).map(|[a, b, c]| [a, c, b]).collect();
        for parts in [vec![a.clone(), b.clone()], vec![[a.clone(), b].concat()], vec![a.clone(), turned.clone()], vec![[a, turned].concat()]] {
            let u = unite(soup(&parts));
            assert!(closed(&u) && (volume(&u).abs() - 3.0).abs() < 1e-5, "{} parts: {}", parts.len(), volume(&u));
            assert!(crate::shells::weld(&u.tris).iter().flat_map(|&c| sides(c)).fold(HashMap::<_, usize>::new(), |mut m, e| { *m.entry(e).or_default() += 1; m }).values().all(|&n| n == 2));
        }
    }

    /// A bar 2 m long whose section is `outline` in the plane of x and z, anticlockwise seen along y.
    fn bar(outline: &[[f64; 2]], size: f64) -> Soup {
        let at = |i: usize, y: f64| { let p = outline[i % outline.len()]; [p[0], y, p[1]] };
        let n = outline.len();
        let mut tris = vec![];
        for i in 0..n {
            tris.push([at(i, 0.0), at(i + 1, 2.0), at(i, 2.0)]);
            tris.push([at(i, 0.0), at(i + 1, 0.0), at(i + 1, 2.0)]);
        }
        for i in 1..n - 1 {
            tris.push([at(0, 0.0), at(i + 1, 0.0), at(i, 0.0)]);
            tris.push([at(0, 2.0), at(i, 2.0), at(i + 1, 2.0)]);
        }
        Soup { from: vec![(0, size); tris.len()], tris }
    }

    /// The length of the shortest edge.
    fn shortest(s: &Soup) -> f64 {
        s.tris.iter().flat_map(|t| (0..3).map(|k| norm(sub(t[k], t[(k + 1) % 3])))).fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn a_trailing_edge_far_thinner_than_a_cell_becomes_one_edge() {
        let wing = |blunt: f64| bar(&[[0.0, 0.0], [0.5, -0.1], [1.0, -0.5 * blunt], [1.0, 0.5 * blunt], [0.5, 0.1]], 0.1);
        let one = without_strips(wing(0.002));
        assert!(closed(&one) && (volume(&one).abs() - volume(&wing(0.002)).abs()).abs() < 2e-3, "{}", volume(&one));
        assert!(shortest(&one) > 0.1, "{}", shortest(&one));
        // one that the cells can show stays, and so does a sheet as thin as the edge was
        let kept = wing(0.02);
        assert_eq!(without_strips(kept.clone()).tris.len(), kept.tris.len());
        let sheet = bar(&[[0.0, 0.0], [1.0, 0.0], [1.0, 0.002], [0.0, 0.002]], 0.1);
        assert!((volume(&without_strips(sheet)).abs() - 0.004).abs() < 1e-9);
    }

    #[test]
    fn two_corners_far_nearer_than_a_cell_become_one() {
        // a block whose corner is cut off 2 mm along each edge, and one with room for cells on the cut
        let cut = |d: f64| bar(&[[0.0, 0.0], [1.0, 0.0], [1.0, 0.5 - d], [1.0 - d, 0.5], [0.0, 0.5]], 0.1);
        let s = without_strips(cut(0.002));
        assert!(closed(&s) && shortest(&s) > 0.4, "{}", shortest(&s));
        assert_eq!(without_strips(cut(0.02)).tris.len(), cut(0.02).tris.len());
    }

    #[test]
    fn a_piece_of_an_edge_far_shorter_than_a_cell_goes() {
        // the rim of each end has a step of 1 mm in it, too slight to be an edge along the bar
        let s = without_strips(bar(&[[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 0.5], [0.499, 0.5002], [0.0, 0.5002]], 0.1));
        assert!(closed(&s) && shortest(&s) > 0.4, "{}", shortest(&s));
        assert!((volume(&s).abs() - 1.0).abs() < 1e-3, "{}", volume(&s));
    }

    #[test]
    fn a_wing_that_runs_out_of_a_body_at_any_angle_is_one_with_it() {
        let body = cube([0.0; 3], [1.0, 1.0, 1.0]);
        for turn in [0.0f64, 0.02, 0.3, 1.1] {
            let (s, c) = turn.sin_cos();
            let fin = cube([-0.2, -0.15, -0.013], [1.4, 0.15, 0.017]).into_iter().map(|t| t.map(|p| [0.45 + c * p[0] - s * p[2], 0.51 + p[1], 0.47 + s * p[0] + c * p[2]])).collect();
            let u = unite(soup(&[body.clone(), fin]));
            assert!(closed(&u), "{turn}");
            // what sticks out of the body, by the part of the fin's middle line outside it
            let v = volume(&u);
            assert!(v > 1.0 && v < 1.0 + 1.6 * 0.3 * 0.03, "{turn}: {v}");
        }
    }
}
