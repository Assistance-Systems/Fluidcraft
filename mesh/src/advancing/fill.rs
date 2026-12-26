// SPDX-License-Identifier: AGPL-3.0-or-later
//! The room outside the stacks, filled with tetrahedra whose boundary is the outside of the stacks.
//!
//! The points are those of the outermost front, a row of points one cell off it, and the octree's
//! lattice ([`crate::octree::bcc_lattice`]) beyond, inside the parts as well. Their Delaunay
//! tetrahedra ([`super::delaunay`]) have the triangles of the front as faces almost everywhere, since
//! the front is even and the other points keep off it. Where one is missing the front gives way:
//! its edge is flipped to the diagonal the tetrahedra have, or split in the middle, which takes the
//! layers under it along. No front is ever left that the tetrahedra do not have, so the core
//! and the layers meet face to face. What the flow reaches from the far field without crossing
//! the front is the core.

use super::delaunay::{Delaunay, FACES, GHOST};
use super::fan::{self, is_strip};
use super::fit::{fit, Fit};
use super::stack::Fronts;
use super::surface::{normal_of, sides_of, unit, SurfaceMesh};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::octree::BccLattice;
use crate::progress::{Progress, Stage};
use crate::search::{Aabb, Bvh};
use crate::snap::closest_on_triangle;
use crate::{MeshError, V3};
use std::collections::{HashMap, HashSet};

/// The core before it is made into cells.
pub struct Core {
    pub d: Delaunay,
    /// The point of the tetrahedra at the end of each surface point's stack.
    pub id: Vec<u32>,
    /// The surface point under each point of the tetrahedra, `u32::MAX` for none.
    pub wall: Vec<u32>,
    /// Whether each tetrahedron is in the flow.
    pub fluid: Vec<bool>,
}

/// How near to the front the points of the lattice come, in cells of the wall there.
const CLEAR: f64 = 0.62;

/// How far off the front the first row of points is, at most and at least.
const FIRST_ROW: [f64; 2] = [0.85, 0.4];

/// Between the two it is so many times as far as the last layer is high. The cell above that layer goes
/// half the way, so it is a little over twice as high.
const LAST_LAYERS: f64 = 4.5;

fn sorted(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// Points by place, to ask whether one lies near: a grid for each power of two of the size, once with
/// the points of that size alone and once with the smaller ones as well, so that neither a small nor
/// a large distance takes many cells to search.
struct Near {
    own: HashMap<i32, Grid>,
    all: HashMap<i32, Grid>,
    /// The power of two of the largest distance that will be asked for.
    top: i32,
}

type Grid = HashMap<[i64; 3], Vec<V3>>;

impl Near {
    fn new(largest: f64) -> Near {
        Near { own: HashMap::new(), all: HashMap::new(), top: largest.log2().ceil() as i32 }
    }

    fn put(&mut self, p: V3, h: f64) {
        let l = h.log2().floor() as i32;
        let at = |l: i32| p.map(|v| (v / 2f64.powi(l)).floor() as i64);
        self.own.entry(l).or_default().entry(at(l)).or_default().push(p);
        for l in l..=self.top.max(l) {
            self.all.entry(l).or_default().entry(at(l)).or_default().push(p);
        }
    }

    fn any(&self, p: V3, r: f64) -> bool {
        let level = r.log2().ceil() as i32;
        let within = |l: i32, grid: &Grid| {
            let g = 2f64.powi(l);
            let (a, b) = (p.map(|v| ((v - r) / g).floor() as i64), p.map(|v| ((v + r) / g).floor() as i64));
            (a[0]..=b[0]).any(|i| (a[1]..=b[1]).any(|j| (a[2]..=b[2]).any(|k| grid.get(&[i, j, k]).is_some_and(|v| v.iter().any(|&q| norm(sub(q, p)) < r)))))
        };
        self.all.get(&level).is_some_and(|g| within(level, g)) || self.own.iter().any(|(&l, g)| l > level && within(l, g))
    }
}

/// Fill the room outside the stacks of `fronts`. `last` gives how high the last layer of a stack is from
/// the share of the planned height the stack has.
pub fn fill(m: &mut SurfaceMesh, fronts: &mut Fronts, last: impl Fn(f64) -> f64, lattice: &BccLattice, lo: V3, hi: V3, progress: &Progress) -> Result<Core, MeshError> {
    let top: Vec<V3> = m.x.iter().zip(&fronts.reach).map(|(&x, &r)| add(x, r)).collect();
    let live: Vec<u32> = m.live().collect();
    let tri = |k: usize| m.tris[live[k] as usize].map(|p| top[p as usize]);
    let bvh = Bvh::new((0..live.len()).map(|k| Aabb::of_points(tri(k).iter())).collect());
    // is `p` at least `share` of the wall's cells off the front?
    let widest = m.h.iter().copied().fold(0.0, f64::max);
    let clear = |p: V3, share: f64| {
        let r = share * widest;
        let mut ok = true;
        bvh.query_box(&Aabb { lo: p.map(|v| v - r), hi: p.map(|v| v + r) }, |k| {
            if ok {
                let h = m.tris[live[k] as usize].iter().map(|&q| m.h[q as usize]).fold(0.0, f64::max);
                ok = norm(sub(closest_on_triangle(p, &tri(k)), p)) >= share * h;
            }
        });
        ok
    };
    // the distance to the nearest neighbour at each point of the lattice
    let mut space = vec![f64::INFINITY; lattice.points.len()];
    for t in &lattice.tets {
        for i in 0..4 {
            for j in 0..i {
                let l = norm(sub(lattice.points[t[i]], lattice.points[t[j]]));
                space[t[i]] = space[t[i]].min(l);
                space[t[j]] = space[t[j]].min(l);
            }
        }
    }
    // the first row: a point out from each point of the front
    let mut pts: Vec<V3> = vec![];
    let mut near = Near::new(space.iter().copied().filter(|s| s.is_finite()).fold(widest, f64::max));
    let mut around = vec![[0.0; 3]; top.len()];
    for k in 0..live.len() {
        for p in m.tris[live[k] as usize] {
            around[p as usize] = add(around[p as usize], unit(normal_of(tri(k))));
        }
    }
    for p in 0..top.len() {
        let on = sides_of(top[p], lo, hi);
        let n = unit([0, 1, 2].map(|a| if on >> (2 * a) & 3 != 0 { 0.0 } else { around[p][a] }));
        let h = m.h[p];
        let high = last(fronts.share[p]);
        let row = if high > 0.0 { (LAST_LAYERS * high).clamp(FIRST_ROW[1] * h, FIRST_ROW[0] * h) } else { FIRST_ROW[0] * h };
        let q = add(top[p], scale(n, row));
        let inside = (0..3).all(|a| on >> (2 * a) & 3 != 0 || (q[a] > lo[a] + 0.4 * h && q[a] < hi[a] - 0.4 * h));
        if norm(n) > 0.0 && inside && clear(q, 0.95 * CLEAR.min(row / h)) && !near.any(q, 0.6 * h) {
            near.put(q, h);
            pts.push(q);
        }
    }
    progress.check()?;
    // the lattice
    {
        use rayon::prelude::*;
        let kept: Vec<V3> = lattice
            .points
            .par_iter()
            .zip(&space)
            .filter_map(|(&p, &s)| {
                // a side of the domain is met to the last digit
                let p = [0, 1, 2].map(|a| if (p[a] - lo[a]).abs() < 1e-6 * s { lo[a] } else if (p[a] - hi[a]).abs() < 1e-6 * s { hi[a] } else { p[a] });
                (clear(p, CLEAR) && !near.any(p, 0.7 * s)).then_some(p)
            })
            .collect();
        pts.extend(kept);
    }
    progress.check()?;
    progress.at(Stage::Refine, 0.9);
    let mut d = Delaunay::new(lo, hi);
    let n = pts.len() + top.len();
    let first = pts.len();
    pts.extend(&top);
    let ids = d.insert_all(&pts, |k| { progress.at(Stage::Refine, 0.9 + 0.1 * k as f64 / n as f64); progress.cancelled() }).ok_or(MeshError::Cancelled)?;
    let mut core = Core { id: ids[first..].to_vec(), wall: vec![], d, fluid: vec![] };
    core.fluid = recover(m, fronts, &mut core, progress)?;
    core.wall = vec![u32::MAX; core.d.x.len()];
    for (p, &i) in core.id.iter().enumerate() {
        core.wall[i as usize] = p as u32;
    }
    peel(m, &fronts.reach, &mut core);
    Ok(core)
}

/// The edges and faces of the tetrahedra between points of the front.
fn between(core: &Core) -> (HashSet<(u32, u32)>, HashSet<[u32; 3]>) {
    let mut on = vec![false; core.d.x.len()];
    for &i in &core.id {
        on[i as usize] = true;
    }
    let (mut edges, mut faces) = (HashSet::new(), HashSet::new());
    for t in core.d.real() {
        let v = core.d.v[t as usize];
        let w = v.map(|q| on[q as usize]);
        if w.iter().filter(|b| **b).count() < 2 {
            continue;
        }
        for i in 0..4 {
            for j in 0..i {
                if w[i] && w[j] {
                    edges.insert((v[i].min(v[j]), v[i].max(v[j])));
                }
            }
        }
        for f in FACES {
            if f.iter().all(|&k| w[k]) {
                faces.insert(sorted(f.map(|k| v[k])));
            }
        }
    }
    (edges, faces)
}

/// Rounds of flips and splits.
const ROUNDS: usize = 40;

/// Rounds of splits before what is missing is fitted in without, and what share of it a round
/// has to do away with for another one to come first.
const SPLITS: usize = 3;
const WORTH: f64 = 0.25;

/// Make every triangle of the front a face of the tetrahedra, and tell which of them are in the flow.
fn recover(m: &mut SurfaceMesh, fronts: &mut Fronts, core: &mut Core, progress: &Progress) -> Result<Vec<bool>, MeshError> {
    let start = m.x.len();
    let mut before = usize::MAX;
    for round in 0..ROUNDS {
        progress.check()?;
        let (edges, faces) = between(core);
        let has_edge = |core: &Core, a: u32, b: u32| { let (a, b) = (core.id[a as usize], core.id[b as usize]); edges.contains(&(a.min(b), a.max(b))) };
        let has_face = |core: &Core, t: [u32; 3]| faces.contains(&sorted(t.map(|p| core.id[p as usize])));
        // flip to the diagonals the tetrahedra have
        for _ in 0..4 {
            let mut now = 0;
            let missing: Vec<u32> = m.live().filter(|&t| !has_face(core, m.tris[t as usize])).collect();
            for t in missing {
                if !m.alive[t as usize] {
                    continue;
                }
                let v = m.tris[t as usize];
                for k in 0..3 {
                    let (a, b) = (v[k], v[(k + 1) % 3]);
                    if m.flipped(a, b).is_some_and(|(on, new)| new.iter().all(|&f| has_face(core, f)) && flat(m, &fronts.reach, on, new)) && m.flip(a, b) {
                        now += 1;
                        break;
                    }
                }
            }
            if now == 0 {
                break;
            }
        }
        let missing = m.live().filter(|&t| !has_face(core, m.tris[t as usize])).count();
        let left: Option<HashSet<u32>> = if missing == 0 || round >= SPLITS && missing as f64 > (1.0 - WORTH) * before as f64 {
            match fit(m, &core.id, &mut core.d)? {
                Fit::Done(fluid) => return Ok(fluid),
                Fit::Left(t) => Some(t.into_iter().collect()),
            }
        } else {
            None
        };
        before = missing;
        // split what is still missing
        let mut cuts: Vec<(f64, u32, u32)> = vec![];
        for t in m.live() {
            let v = m.tris[t as usize];
            if has_face(core, v) || left.as_ref().is_some_and(|l| !l.contains(&t)) {
                continue;
            }
            let at = |p: u32| add(m.x[p as usize], fronts.reach[p as usize]);
            let mut e: Vec<(bool, f64, u32, u32)> = (0..3).map(|k| { let (a, b) = (v[k], v[(k + 1) % 3]); (has_edge(core, a, b), norm(sub(at(a), at(b))), a.min(b), a.max(b)) }).collect();
            // a missing edge first, the longest of them
            e.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.total_cmp(&a.1)));
            cuts.push((e[0].1, e[0].2, e[0].3));
        }
        cuts.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut touched: HashSet<u32> = HashSet::new();
        for (_, a, b) in cuts {
            let on = m.on_edge(a, b);
            if on.is_empty() || on.iter().any(|&t| m.tris[t as usize].iter().any(|p| touched.contains(p))) {
                continue;
            }
            let at = |m: &SurfaceMesh, p: u32| m.x[p as usize];
            if at(m, a) != at(m, b) && on.iter().any(|&t| is_strip(m, t)) {
                // all of a fan at once
                let first = m.x.len();
                if let Some(pairs) = fan::split(m, &fronts.reach, a, b, |p| !touched.contains(&p)) {
                    for (k, (i, j)) in pairs.into_iter().enumerate() {
                        fronts.between(i, j);
                        core.id.push(core.d.insert(add(m.x[first + k], fronts.reach[first + k])));
                        touched.extend([i, j, (first + k) as u32]);
                    }
                    continue;
                }
            }
            touched.extend(on.iter().flat_map(|&t| m.tris[t as usize]));
            let half = |u: V3, w: V3| scale(add(u, w), 0.5);
            let (i, j) = (a as usize, b as usize);
            let p = m.split(a, b, half(m.x[i], m.x[j]), 0.5 * (m.h[i] + m.h[j]));
            fronts.between(a, b);
            let at = add(m.x[p as usize], fronts.reach[p as usize]);
            core.id.push(core.d.insert(at));
        }
        if m.x.len() > 4 * start + 1000 {
            break;
        }
    }
    Err(MeshError::Topology("the cells could not be fitted to the outside of the prism layers".into()))
}

/// Is the surface under the four corners of a flip flat enough for either diagonal?
fn flat(m: &SurfaceMesh, reach: &[V3], on: [u32; 2], new: [[u32; 3]; 2]) -> bool {
    let base = |t: [u32; 3]| normal_of(t.map(|p| m.x[p as usize]));
    let strip = on.map(|t| is_strip(m, t));
    let n = on.map(|t| base(m.tris[t as usize]));
    if strip[0] || strip[1] {
        // In a fan the triangles have no area on the part. Those between the same two points of an
        // edge may change places, and those that lie on a wall may with that wall's own.
        let places = |t: &[u32]| { let mut p: Vec<[u64; 3]> = t.iter().map(|&p| m.x[p as usize].map(f64::to_bits)).collect(); p.sort_unstable(); p.dedup(); p.len() };
        let all: Vec<u32> = on.iter().flat_map(|&t| m.tris[t as usize]).collect();
        if places(&all) < 3 {
            return places(&all) == 1 || new.iter().all(|t| places(t) == 2);
        }
        let top = |t: [u32; 3]| unit(normal_of(t.map(|p| add(m.x[p as usize], reach[p as usize]))));
        let up = on.map(|t| top(m.tris[t as usize]));
        let wall = add(n[0], n[1]);
        return !(strip[0] && strip[1]) && dot(up[0], up[1]) > 0.985 && new.iter().all(|&t| dot(top(t), up[0]) > 0.9 && (places(&t) < 3 || dot(unit(base(t)), unit(wall)) > 0.8 && norm(base(t)) > 0.02 * norm(wall)));
    }
    let mean = unit(add(unit(n[0]), unit(n[1])));
    let size = n.map(norm);
    new.iter().all(|&t| dot(unit(base(t)), mean) > 0.8 && norm(base(t)) > 0.02 * (size[0] + size[1]))
}

/// Four points of the front in one plane can have a tetrahedron with no height lying on the front.
/// It leaves the flow, and the front takes its other two faces.
fn peel(m: &mut SurfaceMesh, reach: &[V3], core: &mut Core) {
    let mut todo: Vec<u32> = core.d.real().filter(|&t| core.fluid[t as usize] && core.d.v[t as usize].iter().all(|&q| core.wall[q as usize] != u32::MAX)).collect();
    for _ in 0..6 {
        let mut left = vec![];
        for &t in &todo {
            let v = core.d.v[t as usize].map(|q| core.wall[q as usize]);
            // its faces on the front
            let on: Vec<usize> = (0..4).filter(|&i| { let u = core.d.n[t as usize][i]; !core.d.ghost(u) && !core.fluid[u as usize] }).collect();
            if on.len() != 2 {
                left.push(t);
                continue;
            }
            let p = core.d.v[t as usize].map(|q| core.d.x[q as usize]);
            let n = [on[0], on[1]].map(|i| unit(normal_of(FACES[i].map(|k| p[k]))));
            // the edge the two faces share: the corners that are opposite neither
            let e: Vec<usize> = (0..4).filter(|k| !on.contains(k)).collect();
            if dot(n[0], n[1]) > 0.94 && m.flipped(v[e[0]], v[e[1]]).is_some_and(|(o, new)| flat(m, reach, o, new)) && m.flip(v[e[0]], v[e[1]]) {
                core.fluid[t as usize] = false;
            } else {
                left.push(t);
            }
        }
        if left.len() == todo.len() {
            break;
        }
        todo = left;
    }
}

/// Is `t` outside the hull?
pub fn outside(d: &Delaunay, t: u32) -> bool {
    d.v[t as usize].contains(&GHOST)
}

/// Six times the volume of a tetrahedron.
pub fn volume(p: [V3; 4]) -> f64 {
    dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), sub(p[3], p[0]))
}
