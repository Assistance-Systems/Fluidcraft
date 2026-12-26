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
//! * **Prisms.** Every wall face goes down through the layers to the part: a corner of it that is
//!   the middle of a triangle is the middle of the same triangle in each layer.

use super::delaunay::FACES;
use super::fan::is_strip;
use super::fill::Core;
use super::stack::Fronts;
use super::surface::{normal_of, sides_of, unit, Reference, SurfaceMesh};
use crate::build::{build, PatchSpec};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::{MeshError, PatchKind, PolyMesh, V3};
use std::collections::HashMap;

type Edge = (u32, u32);

/// From this share of its height on, a stack is not moved to make better cells.
const WHOLE: f64 = 0.95;

fn key(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}

fn sorted(mut f: [u32; 3]) -> [u32; 3] {
    f.sort_unstable();
    f
}

/// Corners of the wall's faces, by what they are the middle of.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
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
    /// The points of whole layers but those on their outside.
    pub held: Vec<usize>,
    /// The points of the layers that lie on the part.
    pub base: Vec<usize>,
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

/// A place on the part to the last digit, whichever copy of a point has it.
type Place = [u64; 3];

fn place(x: V3) -> Place {
    x.map(f64::to_bits)
}

/// How far the middles of the triangles of `m` and of their edges lie off the part they stand for,
/// by the places of their corners. Where the part is round the middle of three points on it is under
/// its surface, and the wall would be, too.
fn off_the_part(m: &SurfaceMesh, part: &Reference, lo: V3, hi: V3) -> HashMap<Vec<Place>, V3> {
    use rayon::prelude::*;
    /// The most a middle is moved, for the length of the longest side.
    const MOST: f64 = 0.1;
    let mut edges: HashMap<Vec<Place>, (V3, Vec<u32>)> = HashMap::new();
    let mut faces: Vec<u32> = vec![];
    for t in m.live().filter(|&t| !is_strip(m, t)) {
        faces.push(t);
        let v = m.tri(t);
        for k in 0..3 {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            let mut on = vec![place(a), place(b)];
            on.sort_unstable();
            edges.entry(on).or_insert_with(|| (scale(add(a, b), 0.5), vec![])).1.push(t);
        }
    }
    let shift = |from: V3, to: Option<V3>, long: f64| {
        let d = sub(to?, from);
        let sides = sides_of(from, lo, hi);
        // in the plane of a side of the domain it is on
        let d = [0, 1, 2].map(|a| if sides >> (2 * a) & 3 != 0 { 0.0 } else { d[a] });
        (1e-9 * long..MOST * long).contains(&norm(d)).then_some(d)
    };
    let longest = |t: u32| { let v = m.tri(t); (0..3).map(|k| norm(sub(v[k], v[(k + 1) % 3]))).fold(0.0, f64::max) };
    let mut out: HashMap<Vec<Place>, V3> = faces
        .par_iter()
        .filter_map(|&t| {
            let (v, long) = (m.tri(t), longest(t));
            let mid = scale(v.iter().fold([0.0; 3], |s, &p| add(s, p)), 1.0 / 3.0);
            let to = part.on_region(m.region[t as usize], mid, unit(normal_of(v)), 0.1 * long).map(|q| q.0);
            let mut on = v.map(place).to_vec();
            on.sort_unstable();
            Some((on, shift(mid, to, long)?))
        })
        .collect();
    out.par_extend(edges.into_par_iter().filter_map(|(on, (mid, t))| {
        let long = longest(t[0]);
        let way = |t: u32| unit(normal_of(m.tri(t)));
        let to = match t[..] {
            [a, b] if m.region[a as usize] == m.region[b as usize] && dot(way(a), way(b)) > 0.5 => part.on_region(m.region[a as usize], mid, unit(add(way(a), way(b))), 0.1 * long).map(|q| q.0),
            _ => part.on_line(mid, 0.1 * long),
        };
        Some((on, shift(mid, to, long)?))
    }));
    out
}

/// The names and kinds of the patches: the parts' surfaces, then the domain's six sides.
pub fn patches(names: &[String]) -> Vec<PatchSpec> {
    let sides = ["domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-", "domain/z+"];
    names.iter().map(|n| PatchSpec::new(n.clone(), PatchKind::Wall)).chain(sides.iter().map(|s| PatchSpec::new(*s, PatchKind::Patch))).collect()
}

/// The cells of `core` and the prisms under it, of the layers of `stack` if there are any; `patch` is
/// the part surface each region of the surface mesh is on.
#[allow(clippy::too_many_arguments)]
pub fn cells(m: &SurfaceMesh, fronts: &Fronts, core: &Core, stack: Option<&super::Stack>, names: &[String], part: &Reference, lo: V3, hi: V3) -> Result<Made, MeshError> {
    let patch = |region: u32| part.patch[region as usize];
    let d = &core.d;
    let tets: Vec<u32> = d.real().filter(|&t| core.fluid[t as usize]).collect();
    let mut nr = vec![u32::MAX; d.v.len()];
    for (i, &t) in tets.iter().enumerate() {
        nr[t as usize] = i as u32;
    }
    let mut pts = Points { x: Vec::new(), of: HashMap::new(), squares: squares(m, fronts, core), lo, hi };
    pts.x = tets.iter().map(|&t| { let v = d.v[t as usize].map(|q| d.x[q as usize]); scale(add(add(v[0], v[1]), add(v[2], v[3])), 0.25) }).collect();

    // the boundary triangles, and which sheet of the boundary each is on: a side of the domain
    // (0 to 5) or a group of triangles of the front with no line between them round the point
    let front: HashMap<[u32; 3], u32> = m.live().map(|t| (sorted(m.tris[t as usize].map(|p| core.id[p as usize])), t)).collect();
    // the cell of each corner of each tetrahedron
    let (cell_of, n_cells) = join(core, &tets, &nr);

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
            // the polygon through their middles, from the boundary to the boundary where it does not close
            let mut face: Vec<usize> = vec![];
            let face_mid = |t: u32, i: usize| Node::Face(sorted(FACES[i].map(|k| d.v[t as usize][k])));
            let (t0, _) = list[list.len() - 1];
            let (ca, cb) = (cell_of[nr[t0 as usize] as usize][corner(t0, a)], cell_of[nr[t0 as usize] as usize][corner(t0, b)]);
            if !closed {
                face.push(pts.get(face_mid(list[0].0, list[0].1), core));
            }
            face.extend(list[usize::from(!closed)..].iter().map(|x| nr[x.0 as usize] as usize));
            if !closed {
                let (t, i) = list[list.len() - 1];
                face.push(pts.get(face_mid(t, i), core));
            }
            // a corner where two copies of one point of the part meet: the part's edge may turn there
            let one = |a: u32, b: u32| { let (p, q) = (core.wall[a as usize], core.wall[b as usize]); p != u32::MAX && q != u32::MAX && m.x[p as usize] == m.x[q as usize] };
            let rim = !closed && (is_line(a, b) || one(a, b) || {
                let (p, q) = (list[0], list[list.len() - 1]);
                let (x, y) = (sheet(p.0, p.1), sheet(q.0, q.1));
                x != y && (x >= 0 || y >= 0)
            });
            if rim {
                face.push(pts.get(Node::Edge(a, b), core));
                middle.insert(e);
            }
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
    drop(edges);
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
    let n = stack.map_or(0, |s| s.layers);
    // where the layers of the stack at each point of the surface end
    let levels: Vec<Vec<f64>> = fronts.share.iter().map(|&s| stack.map_or(vec![0.0, 1.0], |t| t.levels(s))).collect();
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
    let off = if n > 0 { off_the_part(m, part, lo, hi) } else { HashMap::new() };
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
                    let at = |q: u32, k: usize| { let p = core.wall[q as usize] as usize; add(m.x[p], scale(fronts.reach[p], levels[p][k])) };
                    let of: Vec<u32> = match k {
                        Node::Point(a) => vec![a],
                        Node::Edge(a, b) => vec![a, b],
                        Node::Face(f) => f.to_vec(),
                        Node::Square(f) => f.to_vec(),
                    };
                    // copies of a point are one on the part, and so are the corners between them
                    let mut on: Vec<Place> = of.iter().map(|&q| place(at(q, 0))).collect();
                    on.sort_unstable();
                    if on[0] == on[on.len() - 1] {
                        on.truncate(1);
                    } else if on.len() == 4 && on[0] == on[1] && on[2] == on[3] {
                        // the middle of a square is the middle of the edge
                        on = vec![on[0], on[2]];
                    }
                    // onto the part, with the layer on it as thick as before
                    let mut places = on.clone();
                    places.dedup();
                    let up = off.get(&places).copied().unwrap_or([0.0; 3]);
                    let level = &levels[core.wall[of[0] as usize] as usize];
                    for s in 0..n {
                        let x = pts.mean(&of.iter().map(|&q| at(q, s)).collect::<Vec<V3>>());
                        let share = if s < 2 { 1.0 } else { (1.0 - level[s]) / (1.0 - level[1]) };
                        pts.x.push(add(x, scale(up, share)));
                    }
                    lower.insert(k, first);
                    base.insert(first, *ground.entry(on).or_insert(first));
                    first
                })
                .collect();
            let high: Vec<bool> = f.iter().map(tall).collect();
            let level = |i: usize, k: usize| if k == n || !high[i] { top[i] } else if k == 0 { base[&low[i]] } else { low[i] + k };
            let feet: Vec<Vec<usize>> = loops((0..f.len()).map(|i| level(i, 0)).collect()).into_iter().filter(|p| has_area(p, &pts.x)).collect();
            for k in (0..n).rev() {
                let mut faces: Vec<Vec<usize>> = vec![(0..f.len()).map(|i| level(i, k + 1)).collect()];
                if k > 0 {
                    faces.push((0..f.len()).map(|i| level(i, k)).collect());
                } else {
                    faces.extend(feet.iter().cloned());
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
            if feet.is_empty() {
                held.extend((0..f.len()).map(|i| level(i, 0)));
            }
            walls = walls + feet.len() - 1;
            for mut k in feet {
                k.sort_unstable();
                bottom.insert(k, *which);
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
    // the layers are as thick as they were asked for, and stay so
    // layers at their whole height stay as they are; of those pressed together the one on the wall does,
    // when it has the thickness asked for, and the others may give way
    let kept = stack.map_or(1.0, |s| (s.layers as f64 * s.first / s.total()).min(WHOLE));
    let share = |k: &Node| {
        let s = |q: &[u32]| q.iter().map(|&q| fronts.share[core.wall[q as usize] as usize]).sum::<f64>() / q.len() as f64;
        match *k { Node::Point(a) => s(&[a]), Node::Edge(a, b) => s(&[a, b]), Node::Face(f) => s(&f), Node::Square(f) => s(&f) }
    };
    held.extend(lower.iter().flat_map(|(k, &i)| if share(k) >= WHOLE { i..i + n } else if share(k) >= kept { i..i + n.min(2) } else { i..i + 1 }));
    let base = lower.into_values().collect();
    Ok(Made { mesh, walls, prisms, held, base })
}

/// Polygon `p` without the corners that are one with the corner before them.
fn closed_up(mut p: Vec<usize>) -> Vec<usize> {
    p.dedup();
    while p.len() > 1 && p[0] == p[p.len() - 1] {
        p.pop();
    }
    p
}

/// Polygon `p` in parts that go through no corner twice. Under a fan the wall has no area: the
/// polygon goes out along an edge there and back, or through a corner of the part from one side to
/// another, and the sides of the prisms meet each other.
fn loops(p: Vec<usize>) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![];
    let mut now: Vec<usize> = vec![];
    for q in closed_up(p) {
        if let Some(i) = now.iter().position(|&w| w == q) {
            out.push(now.split_off(i));
        }
        now.push(q);
    }
    out.push(now);
    out.retain(|p| p.len() > 2);
    out
}

/// The squares of the fans: near the part they are long and narrow, and cells that met across their
/// diagonals would meet slantwise. Two triangles without area are a square when, of all their edges
/// along the part's, the one between them joins the ways out that differ the most.
fn squares(m: &SurfaceMesh, fronts: &Fronts, core: &Core) -> HashMap<[u32; 3], [u32; 4]> {
    let x = |p: u32| m.x[p as usize];
    // how far apart the ways out of `a` and `b` are, seen along the edge between them
    let apart = |a: u32, b: u32| {
        let e = unit(sub(x(b), x(a)));
        let across = |p: u32| { let d = fronts.reach[p as usize]; unit(sub(d, scale(e, dot(d, e)))) };
        norm(sub(across(a), across(b)))
    };
    let diagonal = |t: u32| {
        let v = m.tris[t as usize];
        let e = (0..3).map(|k| key(v[k], v[(k + 1) % 3])).filter(|e| x(e.0) != x(e.1));
        e.max_by(|p, q| apart(p.0, p.1).total_cmp(&apart(q.0, q.1)).then(p.cmp(q)))
    };
    let mut out = HashMap::new();
    for t in m.live().filter(|&t| is_strip(m, t)) {
        let Some((a, b)) = diagonal(t) else { continue };
        let [u, w] = m.on_edge(a, b)[..] else { continue };
        let u = if u == t { w } else { u };
        if u < t || m.is_line(a, b) || !is_strip(m, u) || diagonal(u) != Some((a, b)) {
            continue;
        }
        let (c, d) = (m.third(t, a, b), m.third(u, a, b));
        if x(c) == x(a) && x(d) == x(b) || x(c) == x(b) && x(d) == x(a) {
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

/// The cell of each corner of each tetrahedron: corners at one point that join through faces.
fn join(core: &Core, tets: &[u32], nr: &[u32]) -> (Vec<[usize; 4]>, usize) {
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
                let (x, y) = (root(&mut parent, 4 * a + k), root(&mut parent, 4 * b as usize + j));
                parent[x.max(y)] = x.min(y);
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
    for (i, two) in ends.iter().enumerate() {
        for &e in two {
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
                    if open && poly.len() > 2 && poly[1] == Node::Edge(q.min(e), q.max(e)) {
                        // all the way round: a line that ends in this point
                        poly.remove(0);
                    } else if open {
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
