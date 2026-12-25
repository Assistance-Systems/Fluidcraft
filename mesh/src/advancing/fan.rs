// SPDX-License-Identifier: AGPL-3.0-or-later
//! Layers that go round a very sharp edge like a fan.
//!
//! At the edge of a box the layers of both sides meet in the plane midway between them. At the
//! trailing edge of a wing that plane is nearly in line with both sides, and the last cells before it
//! would lean by 75° and be a quarter as thick as asked for. So the points on such an edge get several
//! ways out, from square to one side to square to the other, and the layers go round the edge at
//! their full thickness. (Several normals at one point are common in advancing layers; see Garimella
//! and Shephard, "Boundary layer mesh generation for viscous flow simulations", Int. J. Numer. Meth.
//! Engng 49, 2000.)
//!
//! In the surface mesh each such point becomes a chain of points at one place, and the edge between
//! two of them a strip of triangles without area ([`crate::advancing::surface::SurfaceMesh`] is still
//! closed). Only the ends of their stacks lie apart. Everything after this step, the
//! tetrahedra, the cells and the prisms, then treats them like any other triangle; the prisms on the
//! wall touch it along the edge only and have no wall face.

use super::stack::{sector_normal, sectors, shortest, Fronts, MITRE};
use super::surface::{normal_of, unit, SurfaceMesh};
use crate::geom::{add, dot, norm, scale, sub};
use crate::V3;
use std::collections::HashMap;

/// An edge the surface turns round by more than this gets a fan, degrees.
const SHARPER: f64 = 100.0;

/// The most the way out turns from one point of a chain to the next, degrees.
const STEP: f64 = 45.0;

/// The longest step of the outermost layer round an edge, in cells of the wall.
const LONGEST: f64 = 1.2;

/// An edge of a strip is a sharp edge of the front when the front turns there by more than this, degrees.
const CREASE: f64 = 60.0;

/// A point with several ways out: its copies along the chain, and which of them each triangle has.
struct Chain {
    ids: Vec<u32>,
    of: HashMap<u32, usize>,
}

/// Whether triangle `t` has no area on the part, being in a strip between copies of the points of an edge.
pub fn is_strip(m: &SurfaceMesh, t: u32) -> bool {
    let v = m.tri(t);
    let longest = (0..3).map(|k| norm(sub(v[k], v[(k + 1) % 3]))).fold(0.0, f64::max);
    norm(normal_of(v)) <= 1e-9 * longest * longest
}

/// The ways out from point `p`, from one side of its sharp edge to the other, and the place in that
/// row each of its sectors has. `None` where the point keeps one way out.
fn ways(m: &SurfaceMesh, p: u32, height: f64) -> Option<(Vec<V3>, Vec<(Vec<u32>, usize)>)> {
    let s = sectors(m, p);
    if s.len() < 2 {
        return None;
    }
    let n: Vec<V3> = s.iter().map(|t| sector_normal(m, &m.x, p, t)).collect();
    // the sides of each edge with a fan, and the way out between them
    let mut sharp: Option<(usize, usize, V3)> = None;
    let mut lines = 0;
    for w in m.round(p).into_iter().filter(|&w| m.is_line(p, w)) {
        lines += 1;
        let [t, u] = m.on_edge(p, w)[..] else { continue };
        let (i, j) = (s.iter().position(|x| x.contains(&t))?, s.iter().position(|x| x.contains(&u))?);
        let e = unit(sub(m.x[w as usize], m.x[p as usize]));
        let away = |t: u32| {
            let d = sub(m.x[p as usize], m.x[m.third(t, p, w) as usize]);
            unit(sub(d, scale(e, dot(d, e))))
        };
        let out = add(away(t), away(u));
        if i == j || dot(n[i], n[j]) > SHARPER.to_radians().cos() || dot(n[i], away(u)) < 0.0 {
            continue;
        }
        sharp = match sharp {
            None => Some((i, j, out)),
            Some((a, b, o)) if (a, b) == (i, j) || (a, b) == (j, i) => Some((a, b, add(o, out))),
            // two such edges with other sides meet here
            Some(_) => return None,
        };
    }
    let (i, j, out) = sharp?;
    if s.len() == 2 && lines > 2 {
        return None;
    }
    let turn = dot(n[i], n[j]).clamp(-1.0, 1.0).acos();
    let steps = (turn / STEP.to_radians()).max(turn * height / (LONGEST * m.h[p as usize])).ceil().min(8.0) as usize;
    let side = unit(sub(out, scale(n[i], dot(out, n[i]))));
    let rest: Vec<V3> = (0..s.len()).filter(|&k| k != i && k != j).map(|k| n[k]).collect();
    let mut row = vec![];
    for k in 0..=steps {
        let a = turn * k as f64 / steps as f64;
        let mut all = vec![add(scale(n[i], a.cos()), scale(side, a.sin()))];
        all.extend(&rest);
        row.push(shortest(&all).filter(|d| norm(*d) <= MITRE)?);
    }
    let place = |k: usize| if k == i { 0 } else if k == j { steps } else { steps / 2 };
    Some((row, s.into_iter().enumerate().map(|(k, t)| (t, place(k))).collect()))
}

/// Give the points on very sharp edges their fans. `total` is the height of a whole stack.
pub fn open(m: &mut SurfaceMesh, fronts: &mut Fronts, total: f64) {
    let mut chains: HashMap<u32, Chain> = HashMap::new();
    for p in 0..m.x.len() as u32 {
        let share = fronts.share[p as usize];
        if share == 0.0 {
            continue;
        }
        let Some((row, sides)) = ways(m, p, total * share) else { continue };
        let ids = row
            .iter()
            .enumerate()
            .map(|(k, &d)| {
                let reach = scale(d, total * share);
                if k == 0 {
                    fronts.reach[p as usize] = reach;
                    return p;
                }
                fronts.reach.push(reach);
                fronts.share.push(share);
                m.copy(p)
            })
            .collect();
        chains.insert(p, Chain { ids, of: sides.into_iter().flat_map(|(t, k)| t.into_iter().map(move |t| (t, k))).collect() });
    }
    if chains.is_empty() {
        return;
    }
    // the lines first, while the triangles still have the points they had
    let place = |p: u32, t: u32| chains.get(&p).map_or(0, |c| c.of[&t]);
    let ids = |p: u32, i: usize, j: usize| -> Vec<u32> {
        let Some(c) = chains.get(&p) else { return vec![p] };
        if i <= j { c.ids[i..=j].to_vec() } else { c.ids[j..=i].iter().rev().copied().collect() }
    };
    let mut lines: Vec<((u32, u32), u32)> = m.lines.iter().map(|(&e, &c)| (e, c)).filter(|(e, _)| chains.contains_key(&e.0) || chains.contains_key(&e.1)).collect();
    lines.sort_unstable();
    let mut strips: Vec<([u32; 3], u32, u32)> = vec![];
    for ((a, b), curve) in lines {
        m.lines.remove(&(a, b));
        let on = m.on_edge(a, b);
        // the triangle that runs from a to b comes first
        let runs = |t: u32| { let v = m.tris[t as usize]; (0..3).any(|k| v[k] == a && v[(k + 1) % 3] == b) };
        let (t, u) = match on[..] {
            [t, u] => if runs(t) { (t, u) } else { (u, t) },
            [t] => (t, t),
            _ => continue,
        };
        let (p, q) = (ids(a, place(a, t), place(a, u)), ids(b, place(b, t), place(b, u)));
        if p.len() == 1 && q.len() == 1 {
            m.lines.insert((p[0].min(q[0]), p[0].max(q[0])), curve);
            continue;
        }
        // a strip at a corner belongs to the side that has no fan
        let side = |t: u32| [a, b].iter().any(|p| chains.get(p).is_some_and(|c| c.of[&t] > 0 && c.of[&t] + 1 < c.ids.len()));
        let region = m.region[if side(u) { u } else { t } as usize];
        let (mut i, mut j) = (0, 0);
        while i + 1 < p.len() || j + 1 < q.len() {
            // on along the chain that is behind
            if j + 1 == q.len() || i + 1 < p.len() && (2 * i + 1) * (q.len() - 1) <= (2 * j + 1) * (p.len() - 1) {
                strips.push(([q[j], p[i], p[i + 1]], region, curve));
                i += 1;
            } else {
                strips.push(([q[j], p[i], q[j + 1]], region, curve));
                j += 1;
            }
        }
    }
    let live: Vec<u32> = m.live().collect();
    for t in live {
        let v = m.tris[t as usize];
        let w = v.map(|p| chains.get(&p).map_or(p, |c| c.ids[c.of[&t]]));
        if v != w {
            m.replace(t, w);
        }
    }
    let curve_of: Vec<(u32, u32)> = strips.iter().map(|&(v, region, curve)| (m.append(v, region), curve)).collect();
    // sharp edges of the front, and where one part surface ends, are lines
    let top = |t: u32| unit(normal_of(m.tris[t as usize].map(|p| add(m.x[p as usize], fronts.reach[p as usize]))));
    let mut new = vec![];
    for (t, curve) in curve_of {
        let v = m.tris[t as usize];
        for k in 0..3 {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            if let [t, u] = m.on_edge(a, b)[..] {
                if m.region[t as usize] != m.region[u as usize] || dot(top(t), top(u)) < CREASE.to_radians().cos() {
                    new.push(((a.min(b), a.max(b)), curve));
                }
            }
        }
    }
    m.lines.extend(new);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::advancing::{stack, surface, unite::Soup};
    use crate::progress::Progress;

    /// A wedge 1 m long and wide with an edge of 14° along y.
    fn wedge() -> Vec<[V3; 3]> {
        let p = |x: f64, y: f64, z: f64| [x, y, z];
        let (a, b, c) = ([0.0, -0.125], [1.0, 0.0], [0.0, 0.125]);
        let q = |k: [f64; 2], y: f64| p(k[0], y, k[1]);
        let mut t = vec![[q(a, 0.0), q(b, 0.0), q(c, 0.0)], [q(a, 1.0), q(c, 1.0), q(b, 1.0)]];
        for (u, v) in [(a, b), (b, c), (c, a)] {
            t.push([q(u, 0.0), q(u, 1.0), q(v, 1.0)]);
            t.push([q(u, 0.0), q(v, 1.0), q(v, 0.0)]);
        }
        t
    }

    #[test]
    fn the_layers_go_round_a_knife_edge_at_their_whole_height() {
        let tris = wedge();
        let (lo, hi) = ([-5.0; 3], [5.0; 3]);
        let soup = Soup { from: vec![(0, 0.08); tris.len()], tris };
        let r = surface::Reference::new(&soup, lo, hi).unwrap();
        let mut m = surface::remesh(&r, 100_000, &Progress::NONE).unwrap();
        let total = 0.05;
        let mut f = stack::grow(&m, lo, hi, total, |_| true);
        let before = m.x.len();
        open(&mut m, &mut f, total);
        assert!(m.x.len() > before + 20);
        assert_eq!((m.x.len(), m.x.len()), (f.reach.len(), f.share.len()));
        // still closed, and all its triangles face the same way across each edge
        let mut half: HashMap<(u32, u32), i32> = HashMap::new();
        for t in m.live() {
            let v = m.tris[t as usize];
            for k in 0..3 {
                *half.entry((v[k], v[(k + 1) % 3])).or_default() += 1;
            }
        }
        assert!(half.iter().all(|(&(a, b), &n)| n == 1 && half.get(&(b, a)) == Some(&1)));
        // the front is at least one height off both sides at the edge, and never far beyond it
        for i in (0..m.x.len()).filter(|&i| m.x[i][0] > 0.999 && (0.1..0.9).contains(&m.x[i][1])) {
            assert!((norm(f.reach[i]) - total * f.share[i]).abs() < 1e-9 && f.share[i] == 1.0, "{:?} {}", f.reach[i], f.share[i]);
        }
        // and encloses more than the wedge, with every triangle turned outwards
        let top = |t: u32| m.tris[t as usize].map(|p| add(m.x[p as usize], f.reach[p as usize]));
        let volume: f64 = m.live().map(|t| { let v = top(t); dot(v[0], crate::geom::cross(v[1], v[2])) / 6.0 }).sum();
        assert!(volume > 0.125 + 2.0 * total, "{volume}");
        assert!(m.live().all(|t| norm(normal_of(top(t))) > 1e-6));
    }
}
