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
//! gently from point to point. A stack that is thinned keeps all its layers.

use super::surface::{normal_of, sides_of, unit, SurfaceMesh};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::snap::closest_on_triangle;
use crate::V3;
use std::collections::HashMap;

/// The longest move of a point, in heights of the stack: planes that meet at under 60° cross
/// farther out than this.
const MITRE: f64 = 2.0;

/// The share of the way to a wall ahead a stack may take: two facing walls leave a third between
/// them to the core.
const AHEAD: f64 = 0.33;

/// The most the height changes along the surface, for each length along it.
const SLOPE: f64 = 0.4;

/// The surface mesh with where each of its points ends up.
pub struct Fronts {
    /// How far each point moves in all.
    pub reach: Vec<V3>,
    /// The share of the planned height each point's stack has.
    pub share: Vec<f64>,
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

/// The normal of a group of triangles at `p`, each weighing as much as its angle there.
pub fn sector_normal(m: &SurfaceMesh, p: u32, tris: &[u32]) -> V3 {
    let mut n = [0.0; 3];
    for &t in tris {
        let o: Vec<u32> = m.tris[t as usize].into_iter().filter(|&q| q != p).collect();
        let a = super::surface::angle(m.x[p as usize], m.x[o[0] as usize], m.x[o[1] as usize]);
        n = add(n, scale(unit(normal_of(m.tri(t))), a));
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
fn ray(o: V3, d: V3, t: [V3; 3]) -> Option<f64> {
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

/// Move every point of `m` out by a stack of `total`. `depth` gives the regions that get layers.
pub fn grow(m: &SurfaceMesh, lo: V3, hi: V3, total: f64, layered: impl Fn(u32) -> bool) -> Fronts {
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
        let normals: Vec<V3> = sectors(m, p).iter().map(|s| flat(sector_normal(m, p, s))).filter(|v| norm(*v) > 0.05).collect();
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
    give_way(m, &mut dir);
    let live: Vec<u32> = m.live().collect();
    let bvh = Bvh::new(live.iter().map(|&t| Aabb::of_points(m.tri(t).iter())).collect());
    use rayon::prelude::*;
    share = (0..n)
        .into_par_iter()
        .map(|i| {
            let mut s = share[i];
            let (x, d) = (m.x[i], scale(dir[i], total));
            if s == 0.0 {
                return s;
            }
            for a in 0..3 {
                if d[a] != 0.0 && x[a] != lo[a] && x[a] != hi[a] {
                    let to = if d[a] > 0.0 { hi[a] - x[a] } else { lo[a] - x[a] };
                    s = s.min(2.0 * AHEAD * to / d[a]);
                }
            }
            bvh.query_ray(x, d, 1.0 / AHEAD, |k| {
                if !m.tris[live[k] as usize].contains(&(i as u32)) {
                    if let Some(at) = ray(x, d, m.tri(live[k])) {
                        s = s.min(AHEAD * at);
                    }
                }
            });
            // the end of the stack is no nearer to any wall than the stack is high
            for _ in 0..12 {
                let q = add(x, scale(d, s));
                let r = 0.7 * s * total;
                let mut free = true;
                bvh.query_box(&Aabb { lo: q.map(|v| v - r), hi: q.map(|v| v + r) }, |k| free = free && norm(sub(closest_on_triangle(q, &m.tri(live[k])), q)) >= r);
                if free {
                    break;
                }
                s *= 0.75;
            }
            s
        })
        .collect();
    let dbg = std::env::var("FC_DBG_ALM").is_ok();
    if dbg {
        for i in (0..n).filter(|&i| share[i] < 0.9).take(8) {
            eprintln!("   low {:.4?} {:.3} dir {:.3?} of {}", m.x[i], share[i], dir[i], sectors(m, i as u32).len());
        }
    }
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
    even(&mut share);
    // no triangle turns over or shrinks away on its way out
    for _ in 0..30 {
        let bad: Vec<u32> = live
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
        if dbg {
            for &t in bad.iter().take(5) {
                eprintln!("   turns {:.4?} dirs {:.3?}", m.tri(t), m.tris[t as usize].map(|p| dir[p as usize]));
            }
        }
        let mut points: Vec<u32> = bad.iter().flat_map(|&t| m.tris[t as usize]).collect();
        points.sort_unstable();
        points.dedup();
        for p in points {
            share[p as usize] *= 0.75;
        }
        even(&mut share);
    }
    let reach = (0..n).map(|i| scale(dir[i], total * share[i])).collect();
    Fronts { reach, share }
}

/// Points beside an inward edge move along the surface out of the way of the edge's own points, which
/// come at them by the whole height of the stack: the triangles there would shrink to a third or
/// less. Each point takes over a share of what its neighbours push it by, so that the squeeze is
/// spread over a few rows; how far it moves off the surface stays the same.
fn give_way(m: &SurfaceMesh, dir: &mut [V3]) {
    const PASS_ON: f64 = 0.6;
    let base = dir.to_vec();
    let free: Vec<u32> = (0..m.x.len() as u32).filter(|&p| matches!(m.hold[p as usize], super::surface::Hold::Region(_)) && !m.of[p as usize].is_empty() && norm(base[p as usize]) > 0.0).collect();
    let round: Vec<Vec<u32>> = free.iter().map(|&p| m.round(p)).collect();
    for _ in 0..6 {
        let old = dir.to_vec();
        for (&p, round) in free.iter().zip(&round) {
            let p = p as usize;
            let n = unit(base[p]);
            let mut push = [0.0; 3];
            for &q in round {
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
