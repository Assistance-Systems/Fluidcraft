// SPDX-License-Identifier: AGPL-3.0-or-later
//! The directions and heights of the stacks: every point of the surface mesh moves out into the
//! fluid, and the layers lie between where it was and where it goes.
//!
//! **Direction.** On a smooth surface a point moves along the normal. At a sharp edge it moves so
//! that it stays one layer's height off *each* of the faces that meet there: to where the faces
//! moved out by that height cross. The layers then keep their thickness right up to the edge, on
//! both sides of it, and the outside of the stack has the edge too. Of all moves that are at least
//! one height off every face this is the shortest one, which is how it is found ([`shortest`]). At a
//! knife edge the planes cross far away, and the move is held to [`MITRE`] heights.
//!
//! **Height.** The whole stack, less where there is no room: another wall or a side of the
//! domain ahead, a hollow narrower than the stack, a triangle that would turn over. Heights change
//! gently from point to point. A stack that is thinned keeps all its layers. In a narrow groove they
//! come down to nothing at its bottom: a stack there would go out along the walls, not away from them.

use super::delaunay::side;
use super::fan::is_strip;
use super::surface::{normal_of, sides_of, unit, Hold, SurfaceMesh};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::snap::closest_on_triangle;
use crate::V3;
use std::collections::HashMap;

/// The longest move of a point, in heights of the stack: planes that meet at under 60° cross
/// farther out than this.
pub const MITRE: f64 = 2.0;

/// The share of the way to a wall ahead a stack may take: two facing walls leave a third between
/// them to the core.
const AHEAD: f64 = 0.33;

/// A point is at the bottom of a groove when its way out takes it less than this many heights off a wall
/// it is on: where two walls meet at under 41°, for ways held to [`MITRE`].
const GROOVE: f64 = 0.7;

/// The core between the first points beside the bottom of a groove and the other wall is at least this
/// wide, in cells, or the stacks there are down to [`LEAST`] of the way to that wall.
const CORE: f64 = 0.5;
const LEAST: f64 = 0.15;

/// The most the height changes along the surface, for each length along it.
const SLOPE: f64 = 0.4;

/// The surface mesh with where each of its points ends up.
#[derive(Clone)]
pub struct Fronts {
    /// Which way each point moves, in heights of its stack.
    pub dir: Vec<V3>,
    /// How far each point moves in all.
    pub reach: Vec<V3>,
    /// The share of the planned height each point's stack has.
    pub share: Vec<f64>,
}

impl Fronts {
    /// Add a point midway between `a` and `b`.
    pub fn between(&mut self, a: u32, b: u32) {
        let (a, b) = (a as usize, b as usize);
        self.dir.push(scale(add(self.dir[a], self.dir[b]), 0.5));
        self.reach.push(scale(add(self.reach[a], self.reach[b]), 0.5));
        self.share.push(0.5 * (self.share[a] + self.share[b]));
    }
}

/// The triangles round point `p` in groups with no line between them.
pub fn sectors(m: &SurfaceMesh, p: u32) -> Vec<Vec<u32>> {
    let of = &m.of[p as usize];
    let mut at: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, &t) in of.iter().enumerate() {
        for q in m.tris[t as usize] {
            if q != p && !m.is_line(p, q) {
                at.entry(q).or_default().push(i);
            }
        }
    }
    let mut group = vec![usize::MAX; of.len()];
    let mut out: Vec<Vec<u32>> = vec![];
    for i in 0..of.len() {
        if group[i] != usize::MAX {
            continue;
        }
        let g = out.len();
        group[i] = g;
        let mut list = vec![i];
        let mut k = 0;
        while k < list.len() {
            for q in m.tris[of[list[k]] as usize] {
                for &j in at.get(&q).map_or(&[][..], |v| v) {
                    if group[j] == usize::MAX {
                        group[j] = g;
                        list.push(j);
                    }
                }
            }
            k += 1;
        }
        out.push(list.into_iter().map(|j| of[j]).collect());
    }
    out
}

/// The normal of a group of triangles at `p` with the points at `x`, each weighing as much as its angle there.
pub fn sector_normal(m: &SurfaceMesh, x: &[V3], p: u32, tris: &[u32]) -> V3 {
    let mut n = [0.0; 3];
    for &t in tris {
        let o: Vec<u32> = m.tris[t as usize].into_iter().filter(|&q| q != p).collect();
        let a = super::surface::angle(x[p as usize], x[o[0] as usize], x[o[1] as usize]);
        n = add(n, scale(unit(normal_of(m.tris[t as usize].map(|q| x[q as usize]))), a));
    }
    unit(n)
}

/// The shortest vector whose product with each of `n` is at least 1; `None` when there is none.
/// It is decided by at most three of them, so all choices of three or fewer are tried.
pub fn shortest(n: &[V3]) -> Option<V3> {
    let fits = |d: V3| n.iter().all(|&k| dot(d, k) >= 1.0 - 1e-9);
    let mut best: Option<V3> = None;
    let mut take = |d: V3| {
        if d.iter().all(|v| v.is_finite()) && fits(d) && best.is_none_or(|b| norm(d) < norm(b)) {
            best = Some(d);
        }
    };
    for i in 0..n.len() {
        take(scale(n[i], 1.0 / dot(n[i], n[i])));
        for j in 0..i {
            // the point on both planes nearest to the origin
            let c = cross(n[i], n[j]);
            let l = dot(c, c);
            if l < 1e-12 {
                continue;
            }
            take(scale(add(cross(n[j], c), cross(c, n[i])), 1.0 / l));
            for k in 0..j {
                let v = dot(c, n[k]);
                if v.abs() > 1e-9 {
                    take(scale(add(c, add(cross(n[j], n[k]), cross(n[k], n[i]))), 1.0 / v));
                }
            }
        }
    }
    best
}

/// Where the ray from `o` along `d` meets triangle `t`, in lengths of `d`.
pub fn ray(o: V3, d: V3, t: [V3; 3]) -> Option<f64> {
    let (e, f) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let p = cross(d, f);
    let det = dot(e, p);
    if det.abs() < 1e-14 * norm(d) * norm(e) * norm(f) {
        return None;
    }
    let s = sub(o, t[0]);
    let u = dot(s, p) / det;
    let q = cross(s, e);
    let v = dot(d, q) / det;
    let at = dot(f, q) / det;
    (u >= -1e-6 && v >= -1e-6 && u + v <= 1.0 + 1e-6 && at > 1e-9).then_some(at)
}

/// The way out of every point of `m`. `layered` gives the regions that get layers.
pub fn aim(m: &SurfaceMesh, lo: V3, hi: V3, layered: impl Fn(u32) -> bool) -> Fronts {
    let n = m.x.len();
    let mut dir = vec![[0.0; 3]; n];
    let mut share = vec![1.0f64; n];
    for p in 0..n as u32 {
        let i = p as usize;
        if m.of[i].iter().any(|&t| !layered(m.region[t as usize])) {
            share[i] = 0.0;
            continue;
        }
        // a point on a side of the domain stays on it
        let on = sides_of(m.x[i], lo, hi);
        let flat = |v: V3| [0, 1, 2].map(|a| if on >> (2 * a) & 3 != 0 { 0.0 } else { v[a] });
        let normals: Vec<V3> = sectors(m, p).iter().map(|s| flat(sector_normal(m, &m.x, p, s))).filter(|v| norm(*v) > 0.05).collect();
        dir[i] = match shortest(&normals) {
            Some(d) if norm(d) <= MITRE => d,
            Some(d) => scale(unit(d), MITRE),
            // faces that look away from each other on every side: a point no stack stands on well
            None => {
                share[i] = 0.3;
                unit(normals.iter().fold([0.0; 3], |s, &v| add(s, v)))
            }
        };
        if norm(dir[i]) == 0.0 {
            share[i] = 0.0;
        }
    }
    Fronts { reach: vec![[0.0; 3]; n], dir, share }
}

/// Move every point of `m` out by a stack of `total`, less where there is no room.
pub fn grow(m: &SurfaceMesh, fronts: &mut Fronts, lo: V3, hi: V3, total: f64) {
    let n = m.x.len();
    let Fronts { dir, share, reach } = fronts;
    use rayon::prelude::*;
    // the points at the bottom of a groove, by how far they get off the walls they are on
    let rise = |p: u32| m.of[p as usize].iter().filter(|&&t| !is_strip(m, t)).map(|&t| dot(dir[p as usize], unit(normal_of(m.tri(t))))).fold(1.0, f64::min);
    let groove: Vec<bool> = (0..n as u32).into_par_iter().map(|p| norm(dir[p as usize]) > 0.0 && rise(p) < GROOVE).collect();
    let beside: Vec<bool> = (0..n as u32).into_par_iter().map(|p| m.round(p).into_iter().any(|q| groove[q as usize])).collect();
    give_way(m, dir, &groove);
    let live: Vec<u32> = m.live().collect();
    // the triangles of a fan have no area on the part, and those beside it are in the same place
    let solid: Vec<u32> = live.iter().copied().filter(|&t| !is_strip(m, t)).collect();
    let bvh = Bvh::new(solid.iter().map(|&t| Aabb::of_points(m.tri(t).iter())).collect());
    *share = (0..n)
        .into_par_iter()
        .map(|i| {
            let mut s = share[i];
            let (x, d) = (m.x[i], scale(dir[i], total));
            if s == 0.0 || groove[i] {
                return 0.0;
            }
            for a in 0..3 {
                if d[a] != 0.0 && x[a] != lo[a] && x[a] != hi[a] {
                    let to = if d[a] > 0.0 { hi[a] - x[a] } else { lo[a] - x[a] };
                    s = s.min(2.0 * AHEAD * to / d[a]);
                }
            }
            bvh.query_ray(x, d, 1.0 / AHEAD, |k| {
                let t = m.tri(solid[k]);
                if !t.contains(&x) {
                    if let Some(at) = ray(x, d, t) {
                        let left = 0.5 * (at - CORE * m.h[i] / norm(d));
                        s = s.min(if beside[i] { left.clamp(LEAST * at, AHEAD * at) } else { AHEAD * at });
                    }
                }
            });
            // the end of the stack is no nearer to any wall than the stack is high
            for _ in 0..12 {
                let q = add(x, scale(d, s));
                let r = 0.7 * s * total;
                let mut free = true;
                bvh.query_box(&Aabb { lo: q.map(|v| v - r), hi: q.map(|v| v + r) }, |k| free = free && norm(sub(closest_on_triangle(q, &m.tri(solid[k])), q)) >= r);
                if free {
                    break;
                }
                s *= 0.75;
            }
            s
        })
        .collect();
    let edges = m.edges();
    let even = |share: &mut [f64]| {
        for _ in 0..200 {
            let mut changed = false;
            for &(a, b) in &edges {
                let l = SLOPE * norm(sub(m.x[a as usize], m.x[b as usize])) / total;
                for (a, b) in [(a as usize, b as usize), (b as usize, a as usize)] {
                    if share[a] > share[b] + l + 1e-9 {
                        share[a] = share[b] + l;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    };
    even(share);
    // no triangle turns over or shrinks away on its way out
    for _ in 0..30 {
        let bad: Vec<u32> = solid
            .par_iter()
            .copied()
            .filter(|&t| {
                let v = m.tris[t as usize];
                let base = normal_of(m.tri(t));
                let top = normal_of(v.map(|p| add(m.x[p as usize], scale(dir[p as usize], total * share[p as usize]))));
                v.iter().any(|&p| share[p as usize] > 0.0) && (dot(base, top) < 0.5 * norm(base) * norm(top) || norm(top) < 0.2 * norm(base))
            })
            .collect();
        if bad.is_empty() {
            break;
        }
        let mut points: Vec<u32> = bad.iter().flat_map(|&t| m.tris[t as usize]).collect();
        points.sort_unstable();
        points.dedup();
        for p in points {
            share[p as usize] *= 0.75;
        }
        even(share);
    }
    // and the ends of the stacks make a surface that does not run through itself
    for _ in 0..40 {
        let x: Vec<V3> = (0..n).map(|i| add(m.x[i], scale(dir[i], total * share[i]))).collect();
        let mut points: Vec<u32> = crossing(m, &x, &live).iter().flat_map(|&t| m.tris[t as usize]).filter(|&p| share[p as usize] > 0.0).collect();
        if points.is_empty() {
            break;
        }
        points.sort_unstable();
        points.dedup();
        for p in points {
            share[p as usize] *= 0.75;
        }
        even(share);
    }
    *reach = (0..n).map(|i| scale(dir[i], total * share[i])).collect();
}

/// The points whose triangles run through each other as soon as the stacks have any height.
pub fn tangled(m: &SurfaceMesh, fronts: &Fronts) -> Vec<u32> {
    let x: Vec<V3> = (0..m.x.len()).map(|i| if fronts.share[i] > 0.0 { add(m.x[i], scale(fronts.dir[i], 1e-3 * m.h[i])) } else { m.x[i] }).collect();
    let live: Vec<u32> = m.live().collect();
    // all the copies of a point count as one, the first
    let mut first: HashMap<[u64; 3], u32> = HashMap::new();
    let at: Vec<u32> = (0..m.x.len()).map(|i| *first.entry(m.x[i].map(f64::to_bits)).or_insert(i as u32)).collect();
    // nor may a triangle of a fan look back at the part, or along its own stacks
    let back = |t: &u32| {
        let v = m.tris[*t as usize];
        let n = unit(normal_of(v.map(|p| x[p as usize])));
        is_strip(m, *t) && v.iter().any(|&p| fronts.share[p as usize] > 0.0 && dot(n, unit(fronts.dir[p as usize])) < 0.15)
    };
    let mut points: Vec<u32> = crossing(m, &x, &live)
        .into_iter()
        .chain(live.iter().copied().filter(back))
        .flat_map(|t| {
            let v = m.tris[t as usize];
            let corner = v.iter().any(|&p| m.hold[p as usize] == Hold::Corner);
            v.into_iter().filter(move |&p| if corner { m.hold[p as usize] == Hold::Corner } else { !matches!(m.hold[p as usize], Hold::Region(_)) })
        })
        .map(|p| at[p as usize])
        .collect();
    points.sort_unstable();
    points.dedup();
    points
}

/// The triangles that an edge of another goes through, and those others, with the points at `x`.
pub fn crossing(m: &SurfaceMesh, x: &[V3], live: &[u32]) -> Vec<u32> {
    use rayon::prelude::*;
    let tri = |k: usize| m.tris[live[k] as usize].map(|p| x[p as usize]);
    let bvh = Bvh::new((0..live.len()).map(|k| Aabb::of_points(tri(k).iter())).collect());
    let mut out: Vec<u32> = (0..live.len())
        .into_par_iter()
        .flat_map_iter(|i| {
            let (v, p) = (m.tris[live[i] as usize], tri(i));
            let mut hit = vec![];
            for k in 0..3 {
                let (a, b) = (v[k], v[(k + 1) % 3]);
                let e = [p[k], p[(k + 1) % 3]];
                // each edge once
                if a > b && m.on_edge(a, b).len() == 2 {
                    continue;
                }
                bvh.query_box(&Aabb::of_points(e.iter()), |j| {
                    let w = m.tris[live[j] as usize];
                    if w.contains(&a) || w.contains(&b) {
                        return;
                    }
                    let q = tri(j);
                    if side(q[0], q[1], q[2], e[0]) * side(q[0], q[1], q[2], e[1]) >= 0.0 {
                        return;
                    }
                    let o = [0, 1, 2].map(|k| side(e[0], e[1], q[k], q[(k + 1) % 3]));
                    if o.iter().all(|&v| v >= 0.0) || o.iter().all(|&v| v <= 0.0) {
                        hit.extend([live[i], live[j]]);
                    }
                });
            }
            hit
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Points beside an inward edge move along the surface out of the way of the edge's own points, which
/// come at them by the whole height of the stack: the triangles there would shrink to a third or
/// less. Each point takes over a share of what its neighbours push it by, so that the squeeze is
/// spread over a few rows; how far it moves off the surface stays the same. The bottom of a `groove`
/// stays where it is and pushes nothing.
fn give_way(m: &SurfaceMesh, dir: &mut [V3], groove: &[bool]) {
    const PASS_ON: f64 = 0.6;
    let base = dir.to_vec();
    let free: Vec<u32> = (0..m.x.len() as u32).filter(|&p| matches!(m.hold[p as usize], Hold::Region(_)) && !m.of[p as usize].is_empty() && norm(base[p as usize]) > 0.0).collect();
    let round: Vec<Vec<u32>> = free.iter().map(|&p| m.round(p)).collect();
    // a point on a line gives way along it, and all its copies in a fan as one
    let mut places: HashMap<[u64; 3], Vec<u32>> = HashMap::new();
    for p in (0..m.x.len() as u32).filter(|&p| matches!(m.hold[p as usize], Hold::Curve(_)) && !m.of[p as usize].is_empty() && norm(base[p as usize]) > 0.0) {
        places.entry(m.x[p as usize].map(f64::to_bits)).or_default().push(p);
    }
    let mut lines: Vec<(Vec<u32>, Vec<u32>, V3)> = places
        .into_values()
        .filter_map(|all| {
            let x = m.x[all[0] as usize];
            let mut round: Vec<u32> = all.iter().flat_map(|&p| m.round(p)).filter(|&q| m.x[q as usize] != x).collect();
            round.sort_unstable();
            round.dedup();
            // the next points along the line; under a fan the strips say which those are
            let ends: Vec<V3> = round.iter().filter(|&&q| all.iter().any(|&p| m.is_line(p, q) || m.on_edge(p, q).iter().any(|&t| is_strip(m, t)))).map(|&q| m.x[q as usize]).collect();
            let far = ends.iter().flat_map(|a| ends.iter().map(move |b| sub(*b, *a))).max_by(|a, b| norm(*a).total_cmp(&norm(*b)))?;
            Some((all, round, unit(far)))
        })
        .collect();
    lines.sort_unstable_by_key(|l| l.0[0]);
    for _ in 0..6 {
        let old = dir.to_vec();
        for (all, round, e) in &lines {
            let x = m.x[all[0] as usize];
            let (mut up, mut down) = (0.0f64, 0.0f64);
            for &q in round {
                let (to, d) = (dot(sub(x, m.x[q as usize]), *e), dot(old[q as usize], *e));
                if to > 0.0 { up = up.max(d) } else { down = down.min(d) }
            }
            for &p in all {
                dir[p as usize] = add(base[p as usize], scale(*e, PASS_ON * (up + down)));
            }
        }
        for (&p, round) in free.iter().zip(&round) {
            let p = p as usize;
            let n = unit(base[p]);
            let mut push = [0.0; 3];
            for &q in round.iter().filter(|&&q| !groove[q as usize]) {
                let d = old[q as usize];
                let along = sub(d, scale(n, dot(d, n)));
                let to = unit(sub(m.x[p], m.x[q as usize]));
                // only what comes this way
                push = add(push, scale(to, dot(along, to).max(0.0)));
            }
            // on a flat front two or three of the six neighbours push
            dir[p] = add(base[p], scale(push, PASS_ON / 3.0));
            dir[p] = add(dir[p], scale(n, dot(base[p], n) - dot(dir[p], n)));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shortest_move_is_where_the_moved_faces_cross() {
        let near = |a: Option<V3>, b: V3| assert!(norm(sub(a.unwrap(), b)) < 1e-9, "{a:?} {b:?}");
        near(shortest(&[[0.0, 0.0, 1.0]]), [0.0, 0.0, 1.0]);
        near(shortest(&[[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]), [1.0, 0.0, 1.0]);
        near(shortest(&[[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]), [1.0; 3]);
        // a face between two others adds nothing
        let c = 0.5f64.sqrt();
        near(shortest(&[[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [c, 0.0, c]]), [1.0, 0.0, 1.0]);
        assert!(shortest(&[[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]).is_none());
    }
}
