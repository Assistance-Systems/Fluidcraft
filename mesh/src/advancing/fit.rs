// SPDX-License-Identifier: AGPL-3.0-or-later
//! The outside of the stacks fitted into Delaunay tetrahedra that do not have all of its triangles.
//!
//! Where two walls meet in a narrow angle, points added on the front to make the tetrahedra follow
//! it only call for more on the other wall, nearer and nearer the corner. So the tetrahedra that a
//! missing triangle runs through are taken out instead, and the pocket they leave on the flow's
//! side of the front is filled anew from the points it has. The idea is that of P. L. George,
//! F. Hecht and E. Saltel, "Automatic mesh generator with specified boundary", Computer Methods in
//! Applied Mechanics and Engineering 92, 1991, and of N. P. Weatherill and O. Hassan, "Efficient
//! three-dimensional Delaunay triangulation with automatic point creation and imposed boundary
//! constraints", International Journal for Numerical Methods in Engineering 37, 1994. A pocket is
//! filled by trial: the face with the fewest points it can be joined to goes first, and a choice
//! that leaves another face with none is taken back. All its tests are exact in their sign.

use super::delaunay::{side, Delaunay, FACES, GHOST};
use super::surface::{normal_of, unit, SurfaceMesh};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::{MeshError, V3};
use robust::{orient2d, Coord};
use std::collections::{HashMap, HashSet};

/// How often a pocket that cannot be filled is made larger by the tetrahedra round it.
const LARGER: usize = 2;
/// How many points may be added to one that still cannot.
const MORE: usize = 12;
/// The most tetrahedra tried in one pocket.
const TRIES: usize = 2000;
/// How many of the points a face can be joined to are kept at a time.
const CHOICES: usize = 8;

fn sorted(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// A face with its smallest corner first, the way round kept.
fn turned(f: [u32; 3]) -> [u32; 3] {
    let k = (0..3).min_by_key(|&k| f[k]).unwrap_or(0);
    [f[k], f[(k + 1) % 3], f[(k + 2) % 3]]
}

fn back(f: [u32; 3]) -> [u32; 3] {
    turned([f[0], f[2], f[1]])
}

/// Does the segment from `p` to `q` meet the triangle `f` anywhere but in a corner or an edge they share?
fn meets(x: &[V3], p: u32, q: u32, f: [u32; 3]) -> bool {
    let (has_p, has_q) = (f.contains(&p), f.contains(&q));
    if has_p && has_q {
        return false;
    }
    let at = |i: u32| x[i as usize];
    let [a, b, c] = f.map(at);
    let (s, t) = (side(a, b, c, at(p)), side(a, b, c, at(q)));
    if s > 0.0 && t > 0.0 || s < 0.0 && t < 0.0 {
        return false;
    }
    if s != 0.0 || t != 0.0 {
        if has_p || has_q {
            return false;
        }
        let o = [(a, b), (b, c), (c, a)].map(|(u, v)| side(at(p), at(q), u, v));
        return o.iter().all(|&v| v >= 0.0) || o.iter().all(|&v| v <= 0.0);
    }
    // all in one plane: seen along the axis nearest its normal
    let n = normal_of([a, b, c]);
    let k = (0..3).max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs())).unwrap_or(0);
    let flat = |i: u32| { let v = at(i); Coord { x: v[(k + 1) % 3], y: v[(k + 2) % 3] } };
    let turn = |i: u32, j: u32, l: u32| orient2d(flat(i), flat(j), flat(l));
    let f = if turn(f[0], f[1], f[2]) > 0.0 { f } else { [f[0], f[2], f[1]] };
    if has_p || has_q {
        let (p, q) = if has_p { (p, q) } else { (q, p) };
        let i = f.iter().position(|&v| v == p).unwrap_or(0);
        return turn(p, f[(i + 1) % 3], q) >= 0.0 && turn(p, q, f[(i + 2) % 3]) >= 0.0;
    }
    let beyond = (0..3).any(|i| { let (u, v) = (f[i], f[(i + 1) % 3]); turn(u, v, p) < 0.0 && turn(u, v, q) < 0.0 });
    let o = f.map(|v| turn(p, q, v));
    !(beyond || o.iter().all(|&v| v > 0.0) || o.iter().all(|&v| v < 0.0))
}

/// Do a tetrahedron and a triangle meet anywhere but in a corner, an edge or a face they share?
fn clash(x: &[V3], t: [u32; 4], f: [u32; 3]) -> bool {
    for a in 0..3 {
        let (u, v) = (t.map(|i| x[i as usize][a]), f.map(|i| x[i as usize][a]));
        let (low, high) = (|w: &[f64]| w.iter().copied().fold(f64::INFINITY, f64::min), |w: &[f64]| w.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        if low(&u) > high(&v) || high(&u) < low(&v) {
            return false;
        }
    }
    // most have a face of the tetrahedron or the triangle itself between them
    let at = |p: u32| x[p as usize];
    let beyond = |g: [u32; 3], p: u32, out: f64| { let s = out * side(at(g[0]), at(g[1]), at(g[2]), at(p)); s > 0.0 || s == 0.0 && g.contains(&p) };
    if FACES.iter().any(|g| { let g = g.map(|k| t[k]); f.iter().all(|&p| beyond(g, p, 1.0)) }) || t.iter().all(|&p| beyond(f, p, 1.0)) || t.iter().all(|&p| beyond(f, p, -1.0)) {
        return false;
    }
    let holds = |p: u32| !t.contains(&p) && FACES.iter().all(|g| { let g = g.map(|k| x[t[k] as usize]); side(g[0], g[1], g[2], x[p as usize]) <= 0.0 });
    f.iter().any(|&p| holds(p))
        || (0..4).any(|i| (0..i).any(|j| meets(x, t[i], t[j], f))) 
        || FACES.iter().any(|g| { let g = g.map(|k| t[k]); (0..3).any(|k| meets(x, f[k], f[(k + 1) % 3], g)) })
}

/// A room to be filled: its faces, each seen anticlockwise from inside, and the points in it.
struct Pocket {
    faces: Vec<[u32; 3]>,
    points: Vec<u32>,
    bvh: Bvh,
}

/// The faces of a pocket not yet covered, each with the points it can be joined to, best first.
type Open = HashMap<[u32; 3], Vec<u32>>;

/// How far the filling of a pocket has come.
#[derive(Default)]
struct Trial {
    tets: Vec<[u32; 4]>,
    /// The faces between them.
    new: Vec<[u32; 3]>,
    tries: usize,
    /// How often each face was left with nothing to join it to.
    stuck: HashMap<[u32; 3], usize>,
}

impl Pocket {
    /// The best few points a face can be joined to without running through the pocket's faces or
    /// those in `new`, by the size of the sphere round the four.
    fn choices(&self, x: &[V3], f: [u32; 3], new: &[[u32; 3]]) -> Vec<u32> {
        let p = f.map(|i| x[i as usize]);
        let n = normal_of(p);
        let mut out: Vec<(f64, u32)> = self
            .points
            .iter()
            .filter(|q| !f.contains(q))
            .filter_map(|&q| {
                let v = x[q as usize];
                if side(p[0], p[1], p[2], v) <= 0.0 {
                    return None;
                }
                // how far off the face the middle of the sphere through all four is: the nearest one
                // has no other point inside, as in a Delaunay mesh
                let (a, b, c) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(v, p[0]));
                let num = [0, 1, 2].map(|k| dot(a, a) * cross(b, c)[k] + dot(b, b) * cross(c, a)[k] + dot(c, c) * cross(a, b)[k]);
                Some((dot(num, n) / dot(c, n), q))
            })
            .collect();
        out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let clear = |q: u32| {
            let t = [f[0], f[1], f[2], q];
            if new.iter().any(|&w| clash(x, t, w)) {
                return false;
            }
            let mut ok = true;
            self.bvh.query_box(&Aabb::of_points(t.map(|i| x[i as usize]).iter()), |k| ok = ok && !clash(x, t, self.faces[k]));
            ok
        };
        out.into_iter().map(|c| c.1).filter(|&q| clear(q)).take(CHOICES).collect()
    }

    /// Tetrahedra that fill the pocket. Where a face finds nothing to be joined to, a point is put
    /// in front of it when `more` allows it.
    fn fill(&mut self, x: &mut Vec<V3>, more: usize) -> Option<Vec<[u32; 4]>> {
        for left in (0..=more).rev() {
            let open: Open = self.faces.iter().map(|&f| (turned(f), self.choices(x, f, &[]))).collect();
            let mut trial = Trial::default();
            for (f, _) in open.iter().filter(|o| o.1.is_empty()) {
                trial.stuck.insert(*f, TRIES);
            }
            if trial.stuck.is_empty() && self.go(x, open, &mut trial) {
                return Some(trial.tets);
            }
            if left == 0 {
                break;
            }
            let mut worst: Vec<([u32; 3], usize)> = trial.stuck.into_iter().collect();
            worst.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            let id = x.len() as u32;
            let place = worst.iter().find_map(|&(f, _)| {
                let p = f.map(|i| x[i as usize]);
                let (mid, n) = (scale(add(add(p[0], p[1]), p[2]), 1.0 / 3.0), unit(normal_of(p)));
                let l = (norm(sub(p[1], p[0])) + norm(sub(p[2], p[1])) + norm(sub(p[0], p[2]))) / 3.0;
                [0.8, 0.4, 0.2, 0.1, 0.05].into_iter().find_map(|k| {
                    x.push(add(mid, scale(n, k * l)));
                    // half as far again has to be clear as well
                    x.push(add(mid, scale(n, 1.5 * k * l)));
                    let ok = [id, id + 1].iter().all(|&q| side(p[0], p[1], p[2], x[q as usize]) > 0.0 && !self.faces.iter().any(|&w| clash(x, [f[0], f[1], f[2], q], w)));
                    x.truncate(id as usize);
                    ok.then(|| add(mid, scale(n, k * l)))
                })
            })?;
            x.push(place);
            self.points.push(id);
        }
        None
    }

    fn go(&self, x: &[V3], open: Open, trial: &mut Trial) -> bool {
        let Some((&f, choices)) = open.iter().min_by_key(|(f, c)| (c.len(), **f)) else { return true };
        for &q in choices {
            trial.tries += 1;
            if trial.tries > TRIES {
                return false;
            }
            let t = [f[0], f[1], f[2], q];
            // its other faces close the pocket or are open themselves
            let mut left = open.clone();
            left.remove(&f);
            let mut fresh = vec![];
            for g in &FACES[..3] {
                let g = g.map(|k| t[k]);
                if left.remove(&back(g)).is_none() {
                    fresh.push(turned(g));
                }
            }
            if fresh.iter().any(|g| left.contains_key(g)) {
                continue;
            }
            let had = trial.new.len();
            trial.new.extend(&fresh);
            let mut dead = vec![];
            for (h, c) in left.iter_mut() {
                let full = c.len() == CHOICES;
                c.retain(|&p| !fresh.iter().any(|&g| clash(x, [h[0], h[1], h[2], p], g)));
                if c.is_empty() && full {
                    *c = self.choices(x, *h, &trial.new);
                }
                if c.is_empty() {
                    dead.push(*h);
                }
            }
            if dead.is_empty() {
                for &g in &fresh {
                    let c = self.choices(x, g, &trial.new);
                    if c.is_empty() {
                        dead.push(g);
                    }
                    left.insert(g, c);
                }
            }
            for &g in dead.iter().filter(|g| self.faces.iter().any(|f| turned(*f) == **g)) {
                *trial.stuck.entry(g).or_default() += 1;
            }
            trial.tets.push(t);
            if dead.is_empty() && self.go(x, left, trial) {
                return true;
            }
            trial.tets.pop();
            trial.new.truncate(had);
        }
        *trial.stuck.entry(f).or_default() += 0;
        false
    }
}

/// What [`fit`] found.
pub enum Fit {
    /// Every triangle of the front is a face now. Whether each tetrahedron is in the flow.
    Done(Vec<bool>),
    /// Triangles that no filling was found for. The tetrahedra are as they were.
    Left(Vec<u32>),
}

/// Make the triangles of the front, whose points are `id` in `d`, faces of the tetrahedra on the flow's side,
/// and tell which of the tetrahedra the flow reaches. Those on the other side have holes afterwards.
pub fn fit(m: &SurfaceMesh, id: &[u32], d: &mut Delaunay) -> Result<Fit, MeshError> {
    let of = |t: u32| m.tris[t as usize].map(|p| id[p as usize]);
    let front: HashMap<[u32; 3], u32> = m.live().map(|t| (sorted(of(t)), t)).collect();
    // where each triangle of the front is among the faces: the tetrahedron on the flow's side
    let mut held: HashMap<u32, [u32; 2]> = HashMap::new();
    for t in d.real() {
        for i in 0..4 {
            if let Some(&w) = front.get(&sorted(FACES[i].map(|k| d.v[t as usize][k]))) {
                let v = of(w).map(|p| d.x[p as usize]);
                let k = (side(v[0], v[1], v[2], d.x[d.v[t as usize][i] as usize]) < 0.0) as usize;
                held.entry(w).or_insert([GHOST; 2])[k] = t;
            }
        }
    }
    let missing: Vec<u32> = m.live().filter(|t| !held.contains_key(t)).collect();
    // the front's own rim on the sides of the domain: the hull has to have it
    let rim: HashSet<[u32; 2]> = m.live().flat_map(|t| { let v = m.tris[t as usize]; [(v[0], v[1]), (v[1], v[2]), (v[2], v[0])] }).filter(|&(a, b)| m.on_edge(a, b).len() == 1).map(|(a, b)| { let (a, b) = (id[a as usize], id[b as usize]); [a.min(b), a.max(b)] }).collect();
    let edges: HashSet<[u32; 2]> = if missing.is_empty() { HashSet::new() } else { d.real().flat_map(|t| { let v = d.v[t as usize]; [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)].map(|(i, j)| [v[i].min(v[j]), v[i].max(v[j])]) }).filter(|e| rim.contains(e)).collect() };
    let bare: Vec<u32> = missing.iter().copied().filter(|&t| { let v = of(t); (0..3).any(|k| { let (a, b) = (v[k], v[(k + 1) % 3]); let e = [a.min(b), a.max(b)]; rim.contains(&e) && !edges.contains(&e) }) }).collect();
    if !bare.is_empty() {
        return Ok(Fit::Left(bare));
    }
    // the tetrahedra the missing ones run through
    let mut star: HashMap<u32, Vec<u32>> = missing.iter().flat_map(|&t| of(t)).map(|p| (p, vec![])).collect();
    if !missing.is_empty() {
        for t in d.real() {
            for p in d.v[t as usize] {
                if let Some(s) = star.get_mut(&p) {
                    s.push(t);
                }
            }
        }
    }
    let mut out: HashSet<u32> = HashSet::new();
    for &w in &missing {
        let f = of(w);
        let mut todo: Vec<u32> = f.iter().flat_map(|p| star[p].iter().copied()).collect();
        let mut seen: HashSet<u32> = todo.iter().copied().collect();
        while let Some(t) = todo.pop() {
            if d.ghost(t) || !clash(&d.x, d.v[t as usize], f) {
                continue;
            }
            out.insert(t);
            todo.extend(d.n[t as usize].iter().filter(|&&u| seen.insert(u)));
        }
    }
    let mut larger = 0;
    loop {
        // the two sides of the front as far as they can be told without the pockets
        let mut sides = [vec![false; d.v.len()], vec![false; d.v.len()]];
        for (k, to) in sides.iter_mut().enumerate() {
            let mut todo: Vec<u32> = held.values().map(|h| h[k]).filter(|t| *t != GHOST && !out.contains(t)).collect();
            todo.iter().for_each(|&t| to[t as usize] = true);
            while let Some(t) = todo.pop() {
                let v = d.v[t as usize];
                let g = v.iter().position(|&q| q == GHOST);
                for i in 0..4 {
                    let u = d.n[t as usize][i];
                    if to[u as usize] || out.contains(&u) {
                        continue;
                    }
                    let shut = match g {
                        // round the hull from one of its faces to the next
                        Some(g) if g != i => { let e: Vec<u32> = (0..4).filter(|&k| k != g && k != i).map(|k| v[k]).collect(); rim.contains(&[e[0].min(e[1]), e[0].max(e[1])]) }
                        Some(_) => false,
                        None => front.contains_key(&sorted(FACES[i].map(|k| v[k]))),
                    };
                    if !shut {
                        to[u as usize] = true;
                        todo.push(u);
                    }
                }
            }
        }
        let [mut fluid, solid] = sides;
        if fluid.iter().zip(&solid).any(|(a, b)| *a && *b) || !fluid.contains(&true) {
            return Err(MeshError::Topology("the prism layers do not close round the part".into()));
        }
        // what lies between pockets, told by neither side, belongs to them
        let lost: Vec<u32> = d.real().filter(|&t| !fluid[t as usize] && !solid[t as usize] && !out.contains(&t)).collect();
        if !lost.is_empty() && !out.is_empty() {
            out.extend(lost);
            continue;
        }
        // the pockets: what is out on the flow's side, by the faces round it
        let mut faces: HashMap<[u32; 3], (u32, usize)> = HashMap::new();
        let mut all: Vec<u32> = out.iter().copied().collect();
        all.sort_unstable();
        for &t in &all {
            for i in 0..4 {
                let u = d.n[t as usize][i];
                let f = FACES[i].map(|k| d.v[t as usize][k]);
                if fluid[u as usize] && !front.contains_key(&sorted(f)) {
                    let j = d.n[u as usize].iter().position(|&w| w == t).unwrap_or(0);
                    faces.insert(back(f), (u, j));
                }
            }
        }
        let mut wall: HashSet<[u32; 3]> = HashSet::new();
        for t in m.live() {
            if held.get(&t).is_none_or(|h| out.contains(&h[0])) {
                wall.insert(turned(of(t)));
            }
        }
        let mut pockets = pockets(d, &all, faces.keys().chain(&wall).copied().collect());
        let mut tets = vec![];
        let mut stuck: HashSet<[u32; 3]> = HashSet::new();
        let had = d.x.len();
        let more = if larger == LARGER { MORE } else { 0 };
        for p in &mut pockets {
            match p.fill(&mut d.x, more) {
                Some(t) => tets.extend(t),
                None => stuck.extend(&p.faces),
            }
        }
        if stuck.is_empty() {
            // a dead tetrahedron stands for all that lies behind the front
            let first = d.v.len() as u32;
            for &t in &all {
                d.alive[t as usize] = false;
                fluid[t as usize] = false;
            }
            for (k, &t) in tets.iter().enumerate() {
                d.v.push(t);
                d.n.push([all[0]; 4]);
                d.alive.push(true);
                fluid.push(true);
                for i in 0..4 {
                    let f = turned(FACES[i].map(|k| t[k]));
                    let me = first + k as u32;
                    if let Some(&(u, j)) = faces.get(&back(f)) {
                        d.n[me as usize][i] = u;
                        d.n[u as usize][j] = me;
                    } else {
                        // the first of two leaves its place for the second
                        faces.insert(f, (me, i));
                    }
                }
            }
            for t in 0..first {
                if d.alive[t as usize] && d.ghost(t) {
                    fluid[t as usize] = false;
                }
            }
            return Ok(Fit::Done(fluid));
        }
        d.x.truncate(had);
        if larger == LARGER {
            let left: Vec<u32> = missing.iter().copied().filter(|&t| stuck.contains(&turned(of(t)))).collect();
            return Ok(Fit::Left(if left.is_empty() { missing } else { left }));
        }
        larger += 1;
        let more: Vec<u32> = stuck.iter().filter_map(|f| faces.get(f)).map(|&(u, _)| u).filter(|&u| !d.ghost(u)).collect();
        out.extend(more);
    }
}

/// The faces round what is taken out, in the pieces that hang together by their edges.
fn pockets(d: &Delaunay, out: &[u32], faces: Vec<[u32; 3]>) -> Vec<Pocket> {
    let mut of: HashMap<[u32; 2], Vec<usize>> = HashMap::new();
    let ring = |f: [u32; 3]| [(0, 1), (1, 2), (2, 0)].map(|(i, j)| [f[i].min(f[j]), f[i].max(f[j])]);
    for (i, &f) in faces.iter().enumerate() {
        for e in ring(f) {
            of.entry(e).or_default().push(i);
        }
    }
    let mut points: Vec<u32> = out.iter().flat_map(|&t| d.v[t as usize]).collect();
    points.sort_unstable();
    points.dedup();
    let on: HashSet<u32> = faces.iter().flatten().copied().collect();
    let loose: Vec<u32> = points.into_iter().filter(|p| !on.contains(p)).collect();
    let mut seen = vec![false; faces.len()];
    let mut all = vec![];
    for i in 0..faces.len() {
        if seen[i] {
            continue;
        }
        seen[i] = true;
        let (mut piece, mut k) = (vec![i], 0);
        while k < piece.len() {
            for e in ring(faces[piece[k]]) {
                for &j in &of[&e] {
                    if !seen[j] {
                        seen[j] = true;
                        piece.push(j);
                    }
                }
            }
            k += 1;
        }
        let mut faces: Vec<[u32; 3]> = piece.into_iter().map(|i| faces[i]).collect();
        faces.sort_unstable();
        let mut points: Vec<u32> = faces.iter().flatten().copied().collect();
        points.sort_unstable();
        points.dedup();
        // points no face has, near this piece
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for &p in &points {
            for a in 0..3 {
                lo[a] = lo[a].min(d.x[p as usize][a]);
                hi[a] = hi[a].max(d.x[p as usize][a]);
            }
        }
        points.extend(loose.iter().filter(|&&p| (0..3).all(|a| d.x[p as usize][a] >= lo[a] && d.x[p as usize][a] <= hi[a])));
        let bvh = Bvh::new(faces.iter().map(|f| Aabb::of_points(f.map(|p| d.x[p as usize]).iter())).collect());
        all.push(Pocket { faces, points, bvh });
    }
    all
}
