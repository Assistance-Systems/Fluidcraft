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
    let mut corners = crate::shells::weld(&soup.tris);
    // the same triangle twice counts once
    let mut seen: HashSet<[u32; 3]> = HashSet::new();
    let once: Vec<bool> = corners.iter().map(|c| { let mut c = *c; c.sort_unstable(); c[0] != c[1] && c[1] != c[2] && seen.insert(c) }).collect();
    let mut k = once.iter();
    corners.retain(|_| *k.next().unwrap_or(&false));
    let soup = Soup {
        tris: soup.tris.iter().zip(&once).filter(|x| *x.1).map(|x| *x.0).collect(),
        from: soup.from.iter().zip(&once).filter(|x| *x.1).map(|x| *x.0).collect(),
    };
    let Some(shell) = shells(&corners) else { return soup };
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
    // is the place `p` inside a solid?
    let inside = |p: V3| {
        (0..n).any(|s| (0..3).all(|a| p[a] >= boxes[s].lo[a] && p[a] <= boxes[s].hi[a]) && winding(p, lists[s].iter().map(|&t| soup.tris[t])).abs() > 0.5)
    };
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
fn shells(corners: &[[u32; 3]]) -> Option<Vec<u32>> {
    let mut edges: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (t, c) in corners.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (c[k], c[(k + 1) % 3]);
            edges.entry((a.min(b), a.max(b))).or_default().push(t as u32);
        }
    }
    if edges.iter().any(|(e, t)| e.0 != e.1 && t.len() % 2 != 0) {
        return None;
    }
    let mut parent: Vec<u32> = (0..corners.len() as u32).collect();
    for t in edges.values() {
        // four triangles at an edge are two solids that touch there: which two belong together is
        // not known, and they stay one
        for &u in &t[1..] {
            let (a, b) = (root(&mut parent, t[0]), root(&mut parent, u));
            parent[a.max(b) as usize] = a.min(b);
        }
    }
    let mut id: HashMap<u32, u32> = HashMap::new();
    Some((0..corners.len() as u32).map(|t| { let r = root(&mut parent, t); let n = id.len() as u32; *id.entry(r).or_insert(n) }).collect())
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
    let mut out = Soup::default();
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
            out.tris.push([(k + n - 1) % n, k, (k + 1) % n].map(|i| x[full[i] as usize]));
            out.from.push(soup.from[t]);
            full.remove(k);
        }
    }
    out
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
        shells(&crate::shells::weld(&s.tris)).is_some()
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
    }
}
