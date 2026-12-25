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

use super::delaunay::{side, Delaunay, FACES, GHOST};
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

/// How far off the front the first row of points is.
const FIRST_ROW: f64 = 0.85;

fn sorted(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// Points by place, to ask whether one lies near: a grid for each power of two of the size.
struct Near {
    grids: HashMap<i32, HashMap<[i64; 3], Vec<V3>>>,
}

impl Near {
    fn put(&mut self, p: V3, h: f64) {
        let l = h.log2().floor() as i32;
        let g = 2f64.powi(l);
        self.grids.entry(l).or_default().entry(p.map(|v| (v / g).floor() as i64)).or_default().push(p);
    }

    fn any(&self, p: V3, r: f64) -> bool {
        self.grids.iter().any(|(&l, grid)| {
            let g = 2f64.powi(l);
            let (a, b) = (p.map(|v| ((v - r) / g).floor() as i64), p.map(|v| ((v + r) / g).floor() as i64));
            (a[0]..=b[0]).any(|i| (a[1]..=b[1]).any(|j| (a[2]..=b[2]).any(|k| grid.get(&[i, j, k]).is_some_and(|v| v.iter().any(|&q| norm(sub(q, p)) < r)))))
        })
    }
}

pub fn fill(m: &mut SurfaceMesh, fronts: &mut Fronts, lattice: &BccLattice, lo: V3, hi: V3, progress: &Progress) -> Result<Core, MeshError> {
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
    // the first row: a point out from each point of the front
    let mut pts: Vec<V3> = vec![];
    let mut near = Near { grids: HashMap::new() };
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
        let q = add(top[p], scale(n, FIRST_ROW * h));
        let inside = (0..3).all(|a| on >> (2 * a) & 3 != 0 || (q[a] > lo[a] + 0.4 * h && q[a] < hi[a] - 0.4 * h));
        if norm(n) > 0.0 && inside && clear(q, 0.95 * CLEAR) && !near.any(q, 0.6 * h) {
            near.put(q, h);
            pts.push(q);
        }
    }
    progress.check()?;
    // the lattice, with the distance to its nearest neighbour at each point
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
    recover(m, fronts, &mut core, progress)?;
    core.wall = vec![u32::MAX; core.d.x.len()];
    for (p, &i) in core.id.iter().enumerate() {
        core.wall[i as usize] = p as u32;
    }
    flood(m, &mut core)?;
    peel(m, &mut core);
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

/// Make every triangle of the front a face of the tetrahedra.
fn recover(m: &mut SurfaceMesh, fronts: &mut Fronts, core: &mut Core, progress: &Progress) -> Result<(), MeshError> {
    let start = m.x.len();
    let dbg = std::env::var("FC_DBG_ALM").is_ok();
    for round in 0..ROUNDS {
        progress.check()?;
        let (edges, faces) = between(core);
        let has_edge = |core: &Core, a: u32, b: u32| { let (a, b) = (core.id[a as usize], core.id[b as usize]); edges.contains(&(a.min(b), a.max(b))) };
        let has_face = |core: &Core, t: [u32; 3]| faces.contains(&sorted(t.map(|p| core.id[p as usize])));
        let mut flips = 0;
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
                    if m.flipped(a, b).is_some_and(|(on, new)| new.iter().all(|&f| has_face(core, f)) && flat(m, on, new)) && m.flip(a, b) {
                        now += 1;
                        break;
                    }
                }
            }
            flips += now;
            if now == 0 {
                break;
            }
        }
        // split what is still missing
        let mut cuts: Vec<(f64, u32, u32)> = vec![];
        for t in m.live() {
            let v = m.tris[t as usize];
            if has_face(core, v) {
                continue;
            }
            let at = |p: u32| add(m.x[p as usize], fronts.reach[p as usize]);
            let mut e: Vec<(bool, f64, u32, u32)> = (0..3).map(|k| { let (a, b) = (v[k], v[(k + 1) % 3]); (has_edge(core, a, b), norm(sub(at(a), at(b))), a.min(b), a.max(b)) }).collect();
            // a missing edge first, the longest of them
            e.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.total_cmp(&a.1)));
            cuts.push((e[0].1, e[0].2, e[0].3));
        }
        if dbg {
            eprintln!("front, round {round}: {flips} flips, {} triangles missing of {}", cuts.len(), m.live().count());
        }
        if dbg && (round == 6 || round == 20) {
            for (l, a, b) in cuts.iter().take(12) {
                eprintln!("   {l:.4} {:.4?} {:.4?} wall {:.4?} {:.4?} h {:.4} share {:.2} {:.2} {}", add(m.x[*a as usize], fronts.reach[*a as usize]), add(m.x[*b as usize], fronts.reach[*b as usize]), m.x[*a as usize], m.x[*b as usize], m.h[*a as usize], fronts.share[*a as usize], fronts.share[*b as usize], m.is_line(*a, *b));
            }
        }
        if cuts.is_empty() {
            return Ok(());
        }
        cuts.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut touched: HashSet<u32> = HashSet::new();
        for (_, a, b) in cuts {
            let on = m.on_edge(a, b);
            if on.is_empty() || on.iter().any(|&t| m.tris[t as usize].iter().any(|p| touched.contains(p))) {
                continue;
            }
            touched.extend(on.iter().flat_map(|&t| m.tris[t as usize]));
            let half = |u: V3, w: V3| scale(add(u, w), 0.5);
            let (i, j) = (a as usize, b as usize);
            let p = m.split(a, b, half(m.x[i], m.x[j]), 0.5 * (m.h[i] + m.h[j]));
            fronts.reach.push(half(fronts.reach[i], fronts.reach[j]));
            fronts.share.push(0.5 * (fronts.share[i] + fronts.share[j]));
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
fn flat(m: &SurfaceMesh, on: [u32; 2], new: [[u32; 3]; 2]) -> bool {
    let n = on.map(|t| unit(normal_of(m.tri(t))));
    let mean = unit(add(n[0], n[1]));
    let size = on.map(|t| norm(normal_of(m.tri(t))));
    new.iter().all(|t| { let k = normal_of(t.map(|p| m.x[p as usize])); dot(unit(k), mean) > 0.8 && norm(k) > 0.02 * (size[0] + size[1]) })
}

/// Find the tetrahedra the flow reaches from the first corner of the domain that lies in it.
fn flood(m: &SurfaceMesh, core: &mut Core) -> Result<(), MeshError> {
    let front: HashMap<[u32; 3], u32> = m.live().map(|t| (sorted(m.tris[t as usize].map(|p| core.id[p as usize])), t)).collect();
    let d = &core.d;
    core.fluid = vec![false; d.v.len()];
    // each triangle of the front has the flow on the side its normal points to: every tetrahedron
    // on that side is a start, and none on the other may be reached
    let mut todo: Vec<u32> = vec![];
    let mut solid: Vec<u32> = vec![];
    for t in d.real() {
        for i in 0..4 {
            let f = FACES[i].map(|k| d.v[t as usize][k]);
            if let Some(&w) = front.get(&sorted(f)) {
                let v = m.tris[w as usize].map(|p| d.x[core.id[p as usize] as usize]);
                if side(v[0], v[1], v[2], d.x[d.v[t as usize][i] as usize]) > 0.0 { todo.push(t) } else { solid.push(t) }
            }
        }
    }
    // the pieces of the flow not joined to the far field (the inside of a hollow part) are left out:
    // the far field is what has the most tetrahedra round it
    for &t in &todo {
        core.fluid[t as usize] = true;
    }
    let starts = todo.clone();
    while let Some(t) = todo.pop() {
        for i in 0..4 {
            let u = d.n[t as usize][i];
            if !core.fluid[u as usize] && !d.ghost(u) && !front.contains_key(&sorted(FACES[i].map(|k| d.v[t as usize][k]))) {
                core.fluid[u as usize] = true;
                todo.push(u);
            }
        }
    }
    if starts.is_empty() || solid.iter().any(|&t| core.fluid[t as usize]) {
        return Err(MeshError::Topology("the prism layers do not close round the part".into()));
    }
    Ok(())
}

/// Four points of the front in one plane can have a tetrahedron with no height lying on the front.
/// It leaves the flow, and the front takes its other two faces.
fn peel(m: &mut SurfaceMesh, core: &mut Core) {
    let mut todo: Vec<u32> = core.d.real().filter(|&t| core.fluid[t as usize] && core.d.v[t as usize].iter().all(|&q| core.wall[q as usize] != u32::MAX)).collect();
    let mut count = 0;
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
            if dot(n[0], n[1]) > 0.94 && m.flipped(v[e[0]], v[e[1]]).is_some_and(|(o, new)| flat(m, o, new)) && m.flip(v[e[0]], v[e[1]]) {
                core.fluid[t as usize] = false;
                count += 1;
            } else {
                left.push(t);
            }
        }
        if left.len() == todo.len() {
            break;
        }
        todo = left;
    }
    if std::env::var("FC_DBG_ALM").is_ok() {
        eprintln!("front: {count} flat tetrahedra taken off it, {} with four points on it left", todo.len());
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
