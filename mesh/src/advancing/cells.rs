// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells: a polyhedron round every point of the core's tetrahedra, and a stack of prisms on
//! each of its wall faces.
//!
//! As in [`crate::polyhedral`], a cell is bounded by one face for each edge that leaves its point,
//! the polygon through the middles of the tetrahedra round the edge. What differs is the wall:
//!
//! * **At a sharp edge the wall is not one face.** The triangles round a point of the front on
//!   one side of a sharp edge make one wall face, those on the other side another, and both have
//!   the edge itself (the point and the middles of its two edges) as their rim. The edge of the part
//!   is an edge of the mesh, to the last digit.
//! * **A cell does not wrap round an outward edge.** Round the edge of a box the flow takes up three
//!   quarters of the space, and the middle of one cell there lies beside its wall faces and not in
//!   front of them. The cell is cut along the plane midway between the sides, into one for each.
//! * **Prisms.** Every wall face goes down through the layers to the part: a corner of it that is
//!   the middle of a triangle is the middle of the same triangle in each layer.

use super::delaunay::FACES;
use super::fan::is_strip;
use super::fill::Core;
use super::stack::{sector_normal, sectors, Fronts};
use super::surface::{sides_of, unit, SurfaceMesh};
use crate::build::{build, PatchSpec};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::{MeshError, PatchKind, PolyMesh, V3};
use std::collections::HashMap;

/// A side is cut from another where the surface turns outwards by more than this, degrees.
const CUT_FROM: f64 = 40.0;

/// A tetrahedron is flat when six times its volume is less than this share of a cube on its largest face.
const FLAT: f64 = 0.05;

type Edge = (u32, u32);

fn key(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}

fn sorted(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// Corners of the wall's faces, by what they are the middle of.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Node {
    Point(u32),
    Edge(u32, u32),
    Face([u32; 3]),
    /// Two triangles of a fan that make up a square between them.
    Square([u32; 4]),
}

pub struct Made {
    pub mesh: PolyMesh,
    /// Wall faces of the parts, each with a stack of prisms unless there are no layers.
    pub walls: usize,
    /// The core cells come first of each stack: how many prisms there are in all.
    pub prisms: usize,
    /// Points on the part that are on none of its faces, on an edge the layers go round like a fan.
    pub held: Vec<usize>,
}

struct Points {
    x: Vec<V3>,
    of: HashMap<Node, usize>,
    squares: HashMap<[u32; 3], [u32; 4]>,
    lo: V3,
    hi: V3,
}

impl Points {
    /// The square a triangle is half of, or what was asked about.
    fn whole(&self, n: Node) -> Node {
        if let Node::Face(f) = n { self.squares.get(&f).map_or(n, |&s| Node::Square(s)) } else { n }
    }

    fn mean(&self, p: &[V3]) -> V3 {
        let on = p.iter().fold(63, |s, &q| s & sides_of(q, self.lo, self.hi));
        let m = scale(p.iter().fold([0.0; 3], |s, &q| add(s, q)), 1.0 / p.len() as f64);
        // the middle of points on a side of the domain is on it
        [0, 1, 2].map(|a| if on >> (2 * a) & 1 != 0 { self.lo[a] } else if on >> (2 * a + 1) & 1 != 0 { self.hi[a] } else { m[a] })
    }

    fn get(&mut self, n: Node, core: &Core) -> usize {
        let n = self.whole(n);
        if let Some(&i) = self.of.get(&n) {
            return i;
        }
        let x = |q: u32| core.d.x[q as usize];
        let p = match n {
            Node::Point(a) => x(a),
            Node::Edge(a, b) => self.mean(&[x(a), x(b)]),
            Node::Face(f) => self.mean(&f.map(x)),
            Node::Square(f) => self.mean(&f.map(x)),
        };
        self.x.push(p);
        self.of.insert(n, self.x.len() - 1);
        self.x.len() - 1
    }
}

/// The names and kinds of the patches: the parts' surfaces, then the domain's six sides.
pub fn patches(names: &[String]) -> Vec<PatchSpec> {
    let sides = ["domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-", "domain/z+"];
    names.iter().map(|n| PatchSpec::new(n.clone(), PatchKind::Wall)).chain(sides.iter().map(|s| PatchSpec::new(*s, PatchKind::Patch))).collect()
}

/// The cells of `core` and the prisms under it. `levels` are the shares of a stack's height its
/// layers end at, from 0 to 1 (only 0 when there are no layers); `patch` is the part surface each
/// region of the surface mesh is on.
#[allow(clippy::too_many_arguments)]
pub fn cells(m: &SurfaceMesh, fronts: &Fronts, core: &Core, levels: &[f64], names: &[String], patch: impl Fn(u32) -> u32, lo: V3, hi: V3) -> Result<Made, MeshError> {
    let d = &core.d;
    let tets: Vec<u32> = d.real().filter(|&t| core.fluid[t as usize]).collect();
    let mut nr = vec![u32::MAX; d.v.len()];
    for (i, &t) in tets.iter().enumerate() {
        nr[t as usize] = i as u32;
    }
    let mut pts = Points { x: Vec::new(), of: HashMap::new(), squares: squares(m, core), lo, hi };
    pts.x = tets.iter().map(|&t| { let v = d.v[t as usize].map(|q| d.x[q as usize]); scale(add(add(v[0], v[1]), add(v[2], v[3])), 0.25) }).collect();

    // the boundary triangles, and which sheet of the boundary each is on: a side of the domain
    // (0 to 5) or a group of triangles of the front with no line between them round the point
    let front: HashMap<[u32; 3], u32> = m.live().map(|t| (sorted(m.tris[t as usize].map(|p| core.id[p as usize])), t)).collect();
    // where the surface has triangles without area (a fan), the front says how it turns
    let top: Vec<V3> = core.id.iter().map(|&i| d.x[i as usize]).collect();
    let mut sides: HashMap<u32, Vec<Side>> = HashMap::new();
    for p in 0..m.x.len() as u32 {
        if let Some(s) = sides_at(m, &top, p) {
            sides.insert(core.id[p as usize], s);
        }
    }

    // the cell of each corner of each tetrahedron: the corners at one point that join through faces,
    // cut into sides at the outward edges
    let label = labels(m, core, &tets, &nr, &front, &sides, &top);
    let (cell_of, n_cells) = join(core, &tets, &nr, &label);

    // a face of the tetrahedra across which some cell ends has its middle as a corner of the mesh
    let across = |t: u32, i: usize| -> bool {
        let u = d.n[t as usize][i];
        let (a, b) = (nr[t as usize] as usize, nr[u as usize] as usize);
        FACES[i].iter().any(|&k| {
            let q = d.v[t as usize][k];
            let j = d.v[u as usize].iter().position(|&w| w == q).unwrap_or(0);
            cell_of[a][k] != cell_of[b][j]
        })
    };
    let sheet = |t: u32, i: usize| -> i64 {
        // the front by its region (negative), a side of the domain by its number
        let f = FACES[i].map(|k| d.v[t as usize][k]);
        match front.get(&sorted(f)) {
            Some(&w) => -1 - i64::from(w),
            None => i64::from(f.iter().fold(63u8, |s, &q| s & sides_of(d.x[q as usize], lo, hi)).trailing_zeros()),
        }
    };
    let is_line = |a: u32, b: u32| {
        let (p, q) = (core.wall[a as usize], core.wall[b as usize]);
        p != u32::MAX && q != u32::MAX && m.is_line(p, q)
    };

    let mut cells: Vec<Vec<Vec<usize>>> = vec![Vec::new(); n_cells];
    // the edges whose middle is a corner of the mesh
    let mut middle: std::collections::HashSet<Edge> = Default::default();
    // faces of the tetrahedra between two cells of one point: (cells, point) -> faces
    let mut inner: HashMap<(usize, usize, u32), Vec<[u32; 3]>> = HashMap::new();
    // the edges, each with the tetrahedra round it
    let mut edges: Vec<(Edge, u32)> = Vec::with_capacity(6 * tets.len());
    for &t in &tets {
        let v = d.v[t as usize];
        for i in 0..4 {
            for j in 0..i {
                edges.push((key(v[i], v[j]), t));
            }
        }
    }
    {
        use rayon::prelude::*;
        edges.par_sort_unstable();
    }
    let corner = |t: u32, q: u32| d.v[t as usize].iter().position(|&w| w == q).unwrap_or(0);
    let mut s = 0;
    while s < edges.len() {
        let e = edges[s].0;
        let mut z = s;
        while z < edges.len() && edges[z].0 == e {
            z += 1;
        }
        let round: Vec<u32> = edges[s..z].iter().map(|x| x.1).collect();
        s = z;
        let (a, b) = e;
        let mut seen: Vec<u32> = vec![];
        for &first in &round {
            if seen.contains(&first) {
                continue;
            }
            // turn round the edge from `first`, one way and, if that ends at the boundary, the other
            let walk = |from: u32, out: usize| -> (Vec<(u32, usize)>, bool) {
                // (tetrahedron, the face it is left through); true when it closed
                let mut list = vec![];
                let (mut t, mut i) = (from, out);
                loop {
                    list.push((t, i));
                    let u = d.n[t as usize][i];
                    if nr[u as usize] == u32::MAX {
                        return (list, false);
                    }
                    if u == from {
                        return (list, true);
                    }
                    // go on through the face of u that has the edge and is not the one come in by
                    let back = d.n[u as usize].iter().position(|&w| w == t).unwrap_or(0);
                    // two tetrahedra may share two faces only in a degenerate mesh, which this is not
                    i = (0..4).find(|&k| k != back && d.v[u as usize][k] != a && d.v[u as usize][k] != b).unwrap_or(0);
                    t = u;
                }
            };
            let outs: Vec<usize> = (0..4).filter(|&k| d.v[first as usize][k] != a && d.v[first as usize][k] != b).collect();
            let (mut list, closed) = walk(first, outs[0]);
            if !closed {
                // start at the other end
                let (back, _) = walk(first, outs[1]);
                let (t0, i0) = back[back.len() - 1];
                let other = (0..4).find(|&k| k != i0 && d.v[t0 as usize][k] != a && d.v[t0 as usize][k] != b).unwrap_or(0);
                list = walk(t0, other).0;
                // the face it starts at
                list.insert(0, (t0, i0));
            }
            seen.extend(list.iter().map(|x| x.0));
            // the polygon: pieces between the faces where the cell on either side changes
            let face_mid = |t: u32, i: usize| Node::Face(sorted(FACES[i].map(|k| d.v[t as usize][k])));
            let cell = |t: u32| (cell_of[nr[t as usize] as usize][corner(t, a)], cell_of[nr[t as usize] as usize][corner(t, b)]);
            let mut pieces: Vec<((usize, usize), Vec<usize>)> = vec![];
            let ring: &[(u32, usize)] = if closed { &list } else { &list[1..] };
            let mut now: Vec<usize> = vec![];
            if !closed {
                now.push(pts.get(face_mid(list[0].0, list[0].1), core));
            }
            for (k, &(t, i)) in ring.iter().enumerate() {
                now.push(nr[t as usize] as usize);
                let last = k + 1 == ring.len();
                if last && !closed {
                    now.push(pts.get(face_mid(t, i), core));
                    pieces.push((cell(t), std::mem::take(&mut now)));
                    break;
                }
                let u = ring[(k + 1) % ring.len()].0;
                if across(t, i) {
                    let c = pts.get(face_mid(t, i), core);
                    now.push(c);
                    if cell(t) != cell(u) {
                        pieces.push((cell(t), std::mem::take(&mut now)));
                        now.push(c);
                        for (q, (x, y)) in [(a, (cell(t).0, cell(u).0)), (b, (cell(t).1, cell(u).1))] {
                            if x != y {
                                let f = sorted(FACES[i].map(|k| d.v[t as usize][k]));
                                let l = inner.entry((x.min(y), x.max(y), q)).or_default();
                                if !l.contains(&f) {
                                    l.push(f);
                                }
                            }
                        }
                    }
                }
            }
            if closed {
                // what is left belongs to the first piece, which began in the middle of it
                if pieces.is_empty() {
                    pieces.push((cell(ring[0].0), now));
                } else {
                    now.append(&mut pieces[0].1);
                    pieces[0].1 = now;
                }
            }
            let cut = pieces.len() > 1;
            // a corner where two copies of one point of the part meet: the part's edge may turn there
            let one = |a: u32, b: u32| { let (p, q) = (core.wall[a as usize], core.wall[b as usize]); p != u32::MAX && q != u32::MAX && m.x[p as usize] == m.x[q as usize] };
            let rim = !closed && (is_line(a, b) || one(a, b) || {
                let (p, q) = (list[0], list[list.len() - 1]);
                let (x, y) = (sheet(p.0, p.1), sheet(q.0, q.1));
                x != y && (x >= 0 || y >= 0)
            });
            let mid = (cut || rim).then(|| pts.get(Node::Edge(a, b), core));
            if mid.is_some() {
                middle.insert(e);
            }
            for ((ca, cb), mut face) in pieces {
                face.extend(mid);
                let whole = face.len();
                let face = closed_up(face);
                if face.len() < 3 && face.len() < whole {
                    // the diagonal of a square with nothing over it
                    continue;
                }
                if face.len() < 3 {
                    return Err(MeshError::Topology("a face of the core has fewer than three corners".into()));
                }
                cells[ca].push(face.clone());
                cells[cb].push(face);
            }
        }
    }
    drop(edges);
    // the faces between the cells of one point
    let mut between: Vec<_> = inner.into_iter().collect();
    between.sort_unstable();
    for ((x, y, q), faces) in between {
        for f in fans(q, &faces, &middle, |_, _| false) {
            let f: Vec<usize> = f.into_iter().map(|n| pts.get(n, core)).collect();
            cells[x].push(f.clone());
            cells[y].push(f);
        }
    }
    // the boundary faces: (cell, point, sheet) -> triangles
    let mut sheets: HashMap<(usize, u32, i64), Vec<[u32; 3]>> = HashMap::new();
    for &t in &tets {
        for i in 0..4 {
            if nr[d.n[t as usize][i] as usize] != u32::MAX {
                continue;
            }
            let f = FACES[i].map(|k| d.v[t as usize][k]);
            let on = sheet(t, i);
            for &k in &FACES[i] {
                let q = d.v[t as usize][k];
                // on the front the lines part the sheets, not the regions
                let which = if on < 0 { -1 - i64::from(patch(m.region[(-1 - on) as usize])) } else { on };
                sheets.entry((cell_of[nr[t as usize] as usize][k], q, which)).or_default().push(f);
            }
        }
    }
    let mut sheets: Vec<_> = sheets.into_iter().collect();
    sheets.sort_unstable();
    // under each wall face, the corners it has, for the prisms
    let mut stacks: Vec<Vec<(Vec<Node>, u32)>> = vec![vec![]; n_cells];
    let mut walls = 0;
    for ((c, q, which), tris) in sheets {
        for f in fans(q, &tris, &middle, is_line) {
            let mut f: Vec<Node> = f.into_iter().map(|n| pts.whole(n)).collect();
            f.dedup();
            if f.len() > 1 && f[0] == f[f.len() - 1] {
                f.pop();
            }
            cells[c].push(f.iter().map(|&n| pts.get(n, core)).collect());
            if which < 0 {
                walls += 1;
                stacks[c].push((f, (-1 - which) as u32));
            }
        }
    }
    // the layers
    let n = levels.len() - 1;
    let mut lower: HashMap<Node, usize> = HashMap::new();
    let mut bottom: HashMap<Vec<usize>, u32> = HashMap::new();
    let mut out: Vec<Vec<Vec<usize>>> = Vec::with_capacity(n_cells + walls * n);
    // cells that lie near each other get numbers near each other
    let mut order: Vec<usize> = (0..n_cells).filter(|&c| !cells[c].is_empty()).collect();
    {
        let at = |c: usize| { let p = pts.x[cells[c][0][0]]; [0, 1, 2].map(|a| ((p[a] - lo[a]) / (hi[a] - lo[a]) * 1023.0) as u32) };
        let spread = |v: u32| (0..10).fold(0u32, |s, b| s | (v >> b & 1) << (3 * b));
        order.sort_by_cached_key(|&c| { let q = at(c); (spread(q[0]) | spread(q[1]) << 1 | spread(q[2]) << 2, c) });
    }
    // a point without a stack (on a surface that gets none, or at its border) is its own bottom
    let stands = |q: u32| norm(fronts.reach[core.wall[q as usize] as usize]) > 0.0;
    let tall = |k: &Node| match *k {
        Node::Point(a) => stands(a),
        Node::Edge(a, b) => stands(a) || stands(b),
        Node::Face(f) => f.iter().any(|&q| stands(q)),
        Node::Square(f) => f.iter().any(|&q| stands(q)),
    };
    // the corners on the part: by their first number, and by where they are
    let mut base: HashMap<usize, usize> = HashMap::new();
    let mut ground: HashMap<Vec<[u64; 3]>, usize> = HashMap::new();
    let mut held: Vec<usize> = vec![];
    let mut prisms = 0;
    for c in order {
        out.push(std::mem::take(&mut cells[c]));
        for (f, which) in &stacks[c] {
            let top: Vec<usize> = f.iter().map(|&k| pts.get(k, core)).collect();
            if n == 0 || !f.iter().any(tall) {
                let mut k = top;
                k.sort_unstable();
                bottom.insert(k, *which);
                continue;
            }
            let low: Vec<usize> = f
                .iter()
                .map(|&k| {
                    if let Some(&i) = lower.get(&k) {
                        return i;
                    }
                    let first = pts.x.len();
                    let at = |q: u32, s: f64| { let p = core.wall[q as usize] as usize; add(m.x[p], scale(fronts.reach[p], s)) };
                    for &s in &levels[..n] {
                        let x = match k {
                            Node::Point(a) => at(a, s),
                            Node::Edge(a, b) => pts.mean(&[at(a, s), at(b, s)]),
                            Node::Face(f) => pts.mean(&f.map(|q| at(q, s))),
                            Node::Square(f) => pts.mean(&f.map(|q| at(q, s))),
                        };
                        pts.x.push(x);
                    }
                    lower.insert(k, first);
                    // copies of a point are one on the part, and so are the corners between them
                    let mut on: Vec<[u64; 3]> = match k {
                        Node::Point(a) => vec![at(a, 0.0)],
                        Node::Edge(a, b) => vec![at(a, 0.0), at(b, 0.0)],
                        Node::Face(f) => f.map(|q| at(q, 0.0)).to_vec(),
                        Node::Square(f) => f.map(|q| at(q, 0.0)).to_vec(),
                    }
                    .into_iter()
                    .map(|x| x.map(f64::to_bits))
                    .collect();
                    on.sort_unstable();
                    if on[0] == on[on.len() - 1] {
                        on.truncate(1);
                    } else if on.len() == 4 && on[0] == on[1] && on[2] == on[3] {
                        // the middle of a square is the middle of the edge
                        on = vec![on[0], on[2]];
                    }
                    base.insert(first, *ground.entry(on).or_insert(first));
                    first
                })
                .collect();
            let high: Vec<bool> = f.iter().map(tall).collect();
            let level = |i: usize, k: usize| if k == n || !high[i] { top[i] } else if k == 0 { base[&low[i]] } else { low[i] + k };
            let foot = closed_up((0..f.len()).map(|i| level(i, 0)).collect());
            let on_wall = has_area(&foot, &pts.x);
            for k in (0..n).rev() {
                let mut faces: Vec<Vec<usize>> = vec![(0..f.len()).map(|i| level(i, k + 1)).collect()];
                if k > 0 {
                    faces.push((0..f.len()).map(|i| level(i, k)).collect());
                } else if on_wall {
                    faces.push(foot.clone());
                }
                for i in 0..f.len() {
                    let j = (i + 1) % f.len();
                    let side = closed_up(vec![level(i, k), level(j, k), level(j, k + 1), level(i, k + 1)]);
                    if side.len() > 2 {
                        faces.push(side);
                    }
                }
                out.push(faces);
                prisms += 1;
            }
            if on_wall {
                let mut k = foot;
                k.sort_unstable();
                bottom.insert(k, *which);
            } else {
                walls -= 1;
                held.extend((0..f.len()).map(|i| level(i, 0)));
            }
        }
    }
    let specs = patches(names);
    let lost = std::cell::Cell::new(0);
    let mesh = build(pts.x, &out, &specs, |f, x| {
        let on = x.iter().fold(63u8, |s, &q| s & sides_of(q, lo, hi));
        if on != 0 {
            return names.len() + on.trailing_zeros() as usize;
        }
        let mut k = f.to_vec();
        k.sort_unstable();
        bottom.get(&k).map_or_else(|| { lost.set(lost.get() + 1); 0 }, |&p| p as usize)
    })?;
    if lost.get() > 0 {
        return Err(MeshError::Topology(format!("{} faces of the mesh have no cell on their other side", lost.get())));
    }
    Ok(Made { mesh, walls, prisms, held })
}

/// Polygon `p` without the corners that are one with the corner before them.
fn closed_up(mut p: Vec<usize>) -> Vec<usize> {
    p.dedup();
    while p.len() > 1 && p[0] == p[p.len() - 1] {
        p.pop();
    }
    p
}

/// The squares of the fans: near the part they are long and narrow, and cells that met across their
/// diagonals would meet slantwise. Two triangles without area are a square when the edge between
/// them is the longest of both on the front, and they have two points of the part between them.
fn squares(m: &SurfaceMesh, core: &Core) -> HashMap<[u32; 3], [u32; 4]> {
    let top = |p: u32| core.d.x[core.id[p as usize] as usize];
    let diagonal = |t: u32| {
        let v = m.tris[t as usize];
        let l = |k: usize| norm(sub(top(v[k]), top(v[(k + 1) % 3])));
        let k = (0..3).max_by(|&i, &j| l(i).total_cmp(&l(j))).unwrap_or(0);
        key(v[k], v[(k + 1) % 3])
    };
    let mut out = HashMap::new();
    for t in m.live().filter(|&t| is_strip(m, t)) {
        let (a, b) = diagonal(t);
        let [u, w] = m.on_edge(a, b)[..] else { continue };
        let u = if u == t { w } else { u };
        if u < t || m.is_line(a, b) || !is_strip(m, u) || diagonal(u) != (a, b) {
            continue;
        }
        let (c, d) = (m.third(t, a, b), m.third(u, a, b));
        let x = |p: u32| m.x[p as usize];
        if x(a) != x(b) && (x(c) == x(a) && x(d) == x(b) || x(c) == x(b) && x(d) == x(a)) {
            let mut all = [a, b, c, d].map(|p| core.id[p as usize]);
            all.sort_unstable();
            for t in [t, u] {
                out.insert(sorted(m.tris[t as usize].map(|p| core.id[p as usize])), all);
            }
        }
    }
    out
}

/// Whether polygon `p` is more than a line there and back.
fn has_area(p: &[usize], x: &[V3]) -> bool {
    let (mut area, mut round) = ([0.0; 3], 0.0);
    for i in 0..p.len() {
        let (a, b) = (sub(x[p[i]], x[p[0]]), sub(x[p[(i + 1) % p.len()]], x[p[0]]));
        area = add(area, cross(a, b));
        round += norm(sub(b, a));
    }
    norm(area) > 1e-8 * round * round
}

/// The surface on one side of the lines through a point.
struct Side {
    normal: V3,
    tris: Vec<u32>,
    /// Sides with the same number are not cut from each other. A side that meets the others only at
    /// inward edges (the roof a chimney stands on, at the chimney's corner) has none: the cut goes on
    /// across it.
    group: Option<usize>,
}

/// The sides at point `p`; `None` where the space over it is not cut.
fn sides_at(m: &SurfaceMesh, top: &[V3], p: u32) -> Option<Vec<Side>> {
    let s = sectors(m, p);
    if s.len() < 2 {
        return None;
    }
    let x = if m.of[p as usize].iter().any(|&t| is_strip(m, t)) { top } else { &m.x[..] };
    let normal = |t: u32| unit(super::surface::normal_of(m.tris[t as usize].map(|q| x[q as usize])));
    let which = |t: u32| s.iter().position(|x| x.contains(&t));
    let cos = CUT_FROM.to_radians().cos();
    let mut cut = vec![false; s.len()];
    let mut inward = vec![];
    for w in m.round(p).into_iter().filter(|&w| m.is_line(p, w)) {
        let on = m.on_edge(p, w);
        let [t, u] = on[..] else { continue };
        let (Some(i), Some(j)) = (which(t), which(u)) else { continue };
        // outwards when the far corner of one triangle is behind the other
        let far = sub(x[m.third(u, p, w) as usize], x[p as usize]);
        let nt = normal(t);
        let nu = normal(u);
        if dot(nt, far) >= 0.0 || dot(nt, nu) > cos {
            inward.push((i, j));
        } else if i != j {
            (cut[i], cut[j]) = (true, true);
        }
    }
    let mut group: Vec<usize> = (0..s.len()).collect();
    for (i, j) in inward.into_iter().filter(|&(i, j)| cut[i] && cut[j]) {
        let (a, b) = (group[i], group[j]);
        group.iter_mut().filter(|g| **g == b).for_each(|g| *g = a);
    }
    let first = (0..s.len()).find(|&i| cut[i])?;
    if (0..s.len()).all(|i| !cut[i] || group[i] == group[first]) {
        return None;
    }
    Some(s.into_iter().enumerate().map(|(i, t)| Side { normal: sector_normal(m, x, p, &t), tris: t, group: cut[i].then_some(group[i]) }).collect())
}

/// The side that looks the most the way `c` does, and its group.
fn nearest(s: &[Side], c: V3) -> (V3, usize) {
    s.iter()
        .filter_map(|x| Some((x.normal, x.group?)))
        .max_by(|x, y| {
            let (a, b) = (dot(x.0, c), dot(y.0, c));
            // of two sides as near, the one whose normal comes first
            if (a - b).abs() > 1e-6 { a.total_cmp(&b) } else { first(x.0, y.0) }
        })
        .unwrap_or(([0.0; 3], 0))
}

/// The side of the surface each corner of each tetrahedron counts to: 0 where the point has one
/// side or its sides are not cut from each other.
fn labels(m: &SurfaceMesh, core: &Core, tets: &[u32], nr: &[u32], front: &HashMap<[u32; 3], u32>, sides: &HashMap<u32, Vec<Side>>, top: &[V3]) -> Vec<[u8; 4]> {
    let d = &core.d;
    let mut label = vec![[0u8; 4]; tets.len()];
    let mut at: HashMap<u32, Vec<u32>> = HashMap::new();
    for &t in tets {
        for q in d.v[t as usize] {
            if sides.contains_key(&q) {
                at.entry(q).or_default().push(t);
            }
        }
    }
    // A tetrahedron with no height goes with the one across its largest face: a face of a cell that
    // ends in it would have no area.
    let flat = |t: u32| {
        let p = d.v[t as usize].map(|k| d.x[k as usize]);
        let area = FACES.map(|f| norm(super::surface::normal_of(f.map(|k| p[k]))));
        // a face that keeps all its points on sharp edges
        let Some(i) = (0..4).filter(|&i| !sides.contains_key(&d.v[t as usize][i])).max_by(|&i, &j| area[i].total_cmp(&area[j])) else { return None };
        let u = d.n[t as usize][i];
        (super::fill::volume(p).abs() < FLAT * area[i].powf(1.5) && nr[u as usize] != u32::MAX).then_some(u)
    };
    for (&q, round) in &at {
        let s = &sides[&q];
        let which = |t: u32| s.iter().find(|x| x.tris.contains(&t));
        let mut mine: HashMap<u32, usize> = HashMap::new();
        for &t in round {
            let v = d.v[flat(t).unwrap_or(t) as usize];
            // The points of one tetrahedron along a sharp edge count to the same side, or their cells
            // would meet slantwise. A face of the front under the tetrahedron decides, or else the
            // way from their common middle to its own, and which side that is the nearest to at the
            // point with the most sides.
            let on: Vec<u32> = d.v[t as usize].iter().copied().filter(|k| sides.contains_key(k)).collect();
            let mid = scale(on.iter().fold([0.0; 3], |s, &k| add(s, d.x[k as usize])), 1.0 / on.len() as f64);
            let p = v.map(|k| d.x[k as usize]);
            let out = unit(sub(scale(add(add(p[0], p[1]), add(p[2], p[3])), 0.25), mid));
            let mut c = out;
            if let Some(&w) = FACES.iter().find_map(|f| front.get(&sorted(f.map(|k| v[k])))) {
                if on.iter().all(|k| sides[k].iter().all(|x| x.group.is_some() || !x.tris.contains(&w))) {
                    let at = m.tris[w as usize];
                    c = unit(super::surface::normal_of(if is_strip(m, w) { at.map(|p| top[p as usize]) } else { m.tri(w) }));
                }
            }
            if let (true, Some(k)) = (c == out, on.iter().max_by_key(|&&k| (sides[&k].iter().filter(|x| x.group.is_some()).count(), std::cmp::Reverse(k)))) {
                c = nearest(&sides[k], c).0;
            }
            // which may be a side this point does not have
            let (n, g) = nearest(s, c);
            let g = if dot(n, c) > 0.8 { g } else { nearest(s, out).1 };
            let v = d.v[t as usize];
            let stands = (0..4).filter(|&i| v[i] != q).find_map(|i| front.get(&sorted(FACES[i].map(|k| v[k]))).and_then(|&w| which(w)?.group));
            mine.insert(t, stands.unwrap_or(g));
        }
        // a flat tetrahedron between two sides goes with the side most of its neighbours at the point
        // are on, or it would be a piece of a face with no area
        let flips: Vec<(u32, usize)> = round
            .iter()
            .filter(|&&t| flat(t).is_some())
            .filter_map(|&t| {
                let v = d.v[t as usize];
                let by: Vec<usize> = (0..4).filter(|&i| v[i] != q).filter_map(|i| mine.get(&d.n[t as usize][i]).copied()).collect();
                let on_wall = (0..4).any(|i| v[i] != q && front.contains_key(&sorted(FACES[i].map(|k| v[k]))));
                (!on_wall && by.len() == 3).then(|| if by[0] == by[1] || by[0] == by[2] { by[0] } else { by[1] }).map(|g| (t, g))
            })
            .collect();
        mine.extend(flips);
        // a piece that does not hang together with its wall goes to the side it touches most
        for _ in 0..8 {
            let mut done: HashMap<u32, usize> = HashMap::new();
            let mut moved = false;
            for &t in round {
                if done.contains_key(&t) {
                    continue;
                }
                let g = mine[&t];
                let mut piece = vec![t];
                done.insert(t, 0);
                let (mut k, mut wall) = (0, false);
                let mut touch: HashMap<usize, usize> = HashMap::new();
                while k < piece.len() {
                    let t = piece[k];
                    k += 1;
                    for i in (0..4).filter(|&i| d.v[t as usize][i] != q) {
                        let u = d.n[t as usize][i];
                        if nr[u as usize] == u32::MAX {
                            wall |= front.contains_key(&sorted(FACES[i].map(|k| d.v[t as usize][k])));
                        } else if mine[&u] != g {
                            *touch.entry(mine[&u]).or_default() += 1;
                        } else if done.insert(u, 0).is_none() {
                            piece.push(u);
                        }
                    }
                }
                if !wall {
                    if let Some((&to, _)) = touch.iter().max_by_key(|(&g, &n)| (n, std::cmp::Reverse(g))) {
                        for t in piece {
                            mine.insert(t, to);
                        }
                        moved = true;
                    }
                }
            }
            if !moved {
                break;
            }
        }
        for (&t, &g) in &mine {
            let i = d.v[t as usize].iter().position(|&w| w == q).unwrap_or(0);
            label[nr[t as usize] as usize][i] = g as u8 + 1;
        }
    }
    label
}

/// The cell of each corner of each tetrahedron: corners at one point with one label that join
/// through faces.
fn join(core: &Core, tets: &[u32], nr: &[u32], label: &[[u8; 4]]) -> (Vec<[usize; 4]>, usize) {
    let d = &core.d;
    let mut parent: Vec<usize> = (0..4 * tets.len()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for (a, &t) in tets.iter().enumerate() {
        for i in 0..4 {
            let b = nr[d.n[t as usize][i] as usize];
            if b == u32::MAX || b as usize <= a {
                continue;
            }
            let u = tets[b as usize];
            for k in (0..4).filter(|&k| k != i) {
                let j = d.v[u as usize].iter().position(|&w| w == d.v[t as usize][k]).unwrap_or(0);
                if label[a][k] == label[b as usize][j] {
                    let (x, y) = (root(&mut parent, 4 * a + k), root(&mut parent, 4 * b as usize + j));
                    parent[x.max(y)] = x.min(y);
                }
            }
        }
    }
    let mut id = vec![usize::MAX; 4 * tets.len()];
    let mut n = 0;
    let mut out = vec![[0; 4]; tets.len()];
    for i in 0..4 * tets.len() {
        let r = root(&mut parent, i);
        if id[r] == usize::MAX {
            id[r] = n;
            n += 1;
        }
        out[i / 4][i % 4] = id[r];
    }
    (out, n)
}

/// The polygons the triangles `tris` make round `q`, one for each fan of them: from the middle of
/// each to the next, over the middle of the edge between where the mesh has a corner there, and
/// closed over `q` itself where the fan is open. `parted` says of an edge whether the fan ends
/// at it though triangles go on.
fn fans(q: u32, tris: &[[u32; 3]], middle: &std::collections::HashSet<Edge>, parted: impl Fn(u32, u32) -> bool) -> Vec<Vec<Node>> {
    let ends: Vec<[u32; 2]> = tris.iter().map(|t| { let mut o = t.iter().copied().filter(|&p| p != q); [o.next().unwrap_or(q), o.next().unwrap_or(q)] }).collect();
    let next = |i: usize, e: u32, used: &[bool]| -> Option<usize> {
        if parted(q, e) {
            return None;
        }
        let on: Vec<usize> = (0..tris.len()).filter(|&j| ends[j].contains(&e)).collect();
        (on.len() == 2).then(|| if on[0] == i { on[1] } else { on[0] }).filter(|&j| !used[j])
    };
    let none = vec![false; tris.len()];
    let mut used = vec![false; tris.len()];
    let mut out = vec![];
    // the open fans from one end, then the closed
    let mut starts: Vec<(usize, u32, bool)> = vec![];
    for i in 0..tris.len() {
        for e in ends[i] {
            if next(i, e, &none).is_none() {
                starts.push((i, e, true));
            }
        }
    }
    starts.extend((0..tris.len()).map(|i| (i, ends[i][0], false)));
    for (i, e, open) in starts {
        if used[i] {
            continue;
        }
        let mut poly = if open { vec![Node::Point(q)] } else { vec![] };
        let (mut i, mut e) = (i, e);
        loop {
            used[i] = true;
            if open || middle.contains(&key(q, e)) {
                poly.push(Node::Edge(q.min(e), q.max(e)));
            }
            poly.push(Node::Face(sorted(tris[i])));
            e = if ends[i][0] == e { ends[i][1] } else { ends[i][0] };
            match next(i, e, &used) {
                Some(j) => i = j,
                None => {
                    if open {
                        poly.push(Node::Edge(q.min(e), q.max(e)));
                    }
                    break;
                }
            }
        }
        // an edge inside an open fan has a corner only where the mesh has one
        if open {
            let n = poly.len();
            let keep: Vec<Node> = poly.iter().enumerate().filter(|(k, p)| *k < 2 || *k == n - 1 || !matches!(p, Node::Edge(a, b) if !middle.contains(&(*a, *b)))).map(|x| *x.1).collect();
            poly = keep;
        }
        out.push(poly);
    }
    out
}

/// An order of directions that rounding does not change.
fn first(a: V3, b: V3) -> std::cmp::Ordering {
    (0..3).find(|&k| (a[k] - b[k]).abs() > 1e-3).map_or(std::cmp::Ordering::Equal, |k| a[k].total_cmp(&b[k]))
}
