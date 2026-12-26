// SPDX-License-Identifier: AGPL-3.0-or-later
//! The hollows of a part (the bore of a pipe, the inside of a tank), and a flat lid on each of
//! their openings. A hollow with its lids is a closed volume that
//! [`crate::octree::OctreeSpec::volumes`] can fill, which is how the flow inside a part is meshed
//! from the part itself.
//!
//! **Where the openings are.** The part is a solid with walls that have a thickness, or a sheet: a
//! surface without a thickness, open where the flow goes in and out.
//!
//! * In a solid an opening is a hole in one of its flat faces: the ring at a pipe's end or the
//!   face of a flange has the rim of the bore as its inner outline. The surface is cut along every
//!   such outline, and each piece is closed with flat lids on its cuts. The normals of a solid
//!   point out of its material, so a piece they point into (a negative volume) is a hollow, and
//!   the other pieces are the outside of the part, or a body that stands in a hollow.
//! * Two hollows that share a cut (a wide bore and the narrow one it steps down to) are one, and
//!   so are a hollow and a body inside it (a pin on the wall, the ball of a valve). The cuts left,
//!   between a hollow and the outside, are the openings.
//! * In a sheet the openings are its free edges. A flat ring around one (a flange) is left out.
//! * A closed void in the material is a hollow without openings.
//!
//! **What is left out.** Bolt holes and other details: a hollow under [`SMALL`] of the largest,
//! and, where some hollow has two openings or more, those with fewer, since no flow passes them.
//! A groove or a step in the face around a rim is part of the face.
//!
//! A hole through a curved wall with no flat face around it is not found: close it in the CAD
//! program, or give the volume of the fluid itself as the part.

use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::SurfaceIndex;
use crate::V3;
use std::collections::HashMap;

/// A hollow smaller than this share of the part's largest is a detail (a bolt hole).
pub const SMALL: f64 = 0.05;

/// Neighbouring triangles are one flat face when their normals differ by less than this, degrees.
const FLAT_DEG: f64 = 1.0;

/// ... and their corners are within this share of the part's size of the face's plane.
const FLAT_OFF: f64 = 2e-5;

/// Where a hollow opens to the outside.
#[derive(Clone, Debug, PartialEq)]
pub struct Opening {
    /// The lid on it, with its normal out of the hollow. Its outer edges are the edges of the
    /// wall's triangles along the rim.
    pub lid: Vec<[V3; 3]>,
    pub centre: V3,
    /// Unit normal out of the hollow.
    pub normal: V3,
    /// m².
    pub area: f64,
}

/// One triangle of a hollow's walls.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Wall {
    /// Its index in the part.
    pub triangle: usize,
    /// Whether its normal, wound as the part gives it, points into the hollow.
    pub into: bool,
    /// Whether it is a wall without a thickness, whose other side is the outside of the part.
    pub sheet: bool,
}

/// One hollow of a part.
#[derive(Clone, Debug, PartialEq)]
pub struct Hollow {
    /// The triangles of the part that bound it, bodies that stand in it included.
    pub walls: Vec<Wall>,
    /// From low x to high x, then y, then z.
    pub openings: Vec<Opening>,
    /// m³.
    pub volume: f64,
}

/// What [`find`] found.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Hollows {
    /// The largest first.
    pub hollows: Vec<Hollow>,
    /// Hollows left out as details (bolt holes) or because no flow passes them.
    pub left_out: usize,
    /// The other triangles of the part that it gives with their normals into its material.
    pub inward: Vec<usize>,
}

/// The hollows of the part with the triangles `tris`, with a lid on each opening.
pub fn find(tris: &[[V3; 3]]) -> Hollows {
    let Some(shape) = Shape::new(tris) else { return Hollows::default() };
    let mut found: Vec<Hollow> = Vec::new();
    let pieces = Pieces::cut(&shape);
    for solid in [true, false] {
        found.extend(pieces.hollows(&shape, solid));
    }
    let passed = found.iter().any(|h| h.openings.len() > 1);
    let largest = found.iter().filter(|h| !passed || h.openings.len() > 1).map(|h| h.volume).fold(0.0, f64::max);
    let n = found.len();
    found.retain(|h| h.volume >= SMALL * largest && (!passed || h.openings.len() > 1));
    found.sort_by(|a, b| b.volume.total_cmp(&a.volume));
    let mut wall = vec![false; tris.len()];
    found.iter().flat_map(|h| &h.walls).for_each(|w| wall[w.triangle] = true);
    let inward = (0..tris.len()).filter(|&t| !wall[t] && shape.turned[t] && shape.closed[shape.body[t]]).collect();
    Hollows { left_out: n - found.len(), hollows: found, inward }
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn join(parent: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(parent, a), root(parent, b));
    parent[a.max(b)] = a.min(b);
}

fn volume<'a>(tris: impl IntoIterator<Item = &'a [V3; 3]>, about: V3) -> f64 {
    tris.into_iter().map(|t| dot(sub(t[0], about), cross(sub(t[1], about), sub(t[2], about)))).sum::<f64>() / 6.0
}

/// The part's triangles with shared corners, wound alike.
struct Shape {
    points: Vec<V3>,
    /// The corners of each triangle, wound as its neighbours are (degenerate triangles included).
    corners: Vec<[usize; 3]>,
    /// Whether that is the other way round than the part gives it.
    turned: Vec<bool>,
    /// The triangles of each edge (low corner first), degenerate ones left out.
    edges: HashMap<(usize, usize), Vec<usize>>,
    /// The connected body each triangle belongs to, numbered from 0.
    body: Vec<usize>,
    /// For each body: does every edge of it have two triangles or more?
    closed: Vec<bool>,
    /// The diagonal of the part's box, m, and its middle.
    size: f64,
    middle: V3,
}

impl Shape {
    fn new(tris: &[[V3; 3]]) -> Option<Shape> {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for v in tris.iter().flatten() {
            for a in 0..3 {
                lo[a] = lo[a].min(v[a]);
                hi[a] = hi[a].max(v[a]);
            }
        }
        let size = norm(sub(hi, lo));
        if !(size.is_finite() && size > 0.0) {
            return None;
        }
        let mut ids: HashMap<[i64; 3], usize> = HashMap::new();
        let mut points = Vec::new();
        let mut corners: Vec<[usize; 3]> = tris
            .iter()
            .map(|t| {
                t.map(|v| {
                    *ids.entry(v.map(|x| (x / (size * 1e-7)).round() as i64)).or_insert_with(|| {
                        points.push(v);
                        points.len() - 1
                    })
                })
            })
            .collect();
        let mut edges: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (t, c) in corners.iter().enumerate() {
            if c[0] == c[1] || c[1] == c[2] || c[2] == c[0] {
                continue;
            }
            for k in 0..3 {
                let (a, b) = (c[k], c[(k + 1) % 3]);
                edges.entry((a.min(b), a.max(b))).or_default().push(t);
            }
        }
        let mut parent: Vec<usize> = (0..tris.len()).collect();
        for on in edges.values() {
            on.windows(2).for_each(|w| join(&mut parent, w[0], w[1]));
        }
        let mut number: HashMap<usize, usize> = HashMap::new();
        let body: Vec<usize> = (0..tris.len())
            .map(|t| {
                let n = number.len();
                *number.entry(root(&mut parent, t)).or_insert(n)
            })
            .collect();
        let mut closed = vec![true; number.len()];
        for on in edges.values().filter(|on| on.len() < 2) {
            closed[body[on[0]]] = false;
        }
        let turned = wind_alike(&mut corners, &edges, &body, number.len());
        let mut shape = Shape { points, corners, turned, edges, body, closed, size, middle: scale(add(lo, hi), 0.5) };
        shape.point_out_of_the_material();
        Some(shape)
    }

    fn triangle(&self, t: usize) -> [V3; 3] {
        self.corners[t].map(|c| self.points[c])
    }

    /// The area vector of triangle `t`.
    fn area(&self, t: usize) -> V3 {
        let [a, b, c] = self.triangle(t);
        scale(cross(sub(b, a), sub(c, a)), 0.5)
    }

    fn flip(&mut self, body: usize) {
        for ((c, turned), _) in self.corners.iter_mut().zip(&mut self.turned).zip(&self.body).filter(|(_, b)| **b == body) {
            c.swap(1, 2);
            *turned = !*turned;
        }
    }

    /// Turn each closed body so that its normals point out of the material: out of a body, and
    /// into a void, which is a body inside another (or inside three of them, and so on).
    fn point_out_of_the_material(&mut self) {
        let n = self.closed.len();
        let mut members: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (t, &b) in self.body.iter().enumerate() {
            members[b].push(t);
        }
        let surface: Vec<Option<SurfaceIndex>> = (0..n).map(|b| (self.closed[b] && n > 1).then(|| SurfaceIndex::from_triangles(members[b].iter().map(|&t| self.triangle(t)).collect(), None))).collect();
        for (b, of) in members.iter().enumerate() {
            if !self.closed[b] {
                continue;
            }
            let at = scale(self.triangle(of[0]).iter().fold([0.0; 3], |s, &p| add(s, p)), 1.0 / 3.0);
            let around = surface.iter().enumerate().filter(|(o, s)| *o != b && s.as_ref().is_some_and(|s| s.inside(at))).count();
            let v = volume(&of.iter().map(|&t| self.triangle(t)).collect::<Vec<_>>(), self.middle);
            if (v < 0.0) != (around % 2 == 1) {
                self.flip(b);
            }
        }
    }
}

/// Wind the triangles of each body as their neighbours are, the way most of them were. Returns
/// which triangles that turned round.
fn wind_alike(corners: &mut [[usize; 3]], edges: &HashMap<(usize, usize), Vec<usize>>, body: &[usize], n_bodies: usize) -> Vec<bool> {
    let along = |c: &[usize; 3], a: usize, b: usize| (0..3).any(|k| c[k] == a && c[(k + 1) % 3] == b);
    let mut seen = vec![false; corners.len()];
    let mut turned = vec![false; corners.len()];
    let mut queue = Vec::new();
    for first in 0..corners.len() {
        if seen[first] {
            continue;
        }
        seen[first] = true;
        queue.push(first);
        while let Some(t) = queue.pop() {
            let c = corners[t];
            for k in 0..3 {
                let (a, b) = (c[k], c[(k + 1) % 3]);
                let Some(on) = edges.get(&(a.min(b), a.max(b))) else { continue };
                let [x, y] = on[..] else { continue };
                let other = if x == t { y } else { x };
                if !seen[other] {
                    seen[other] = true;
                    // neighbours run along their edge in opposite directions
                    if along(&corners[other], a, b) {
                        corners[other].swap(1, 2);
                        turned[other] = true;
                    }
                    queue.push(other);
                }
            }
        }
    }
    let mut votes = vec![0i64; n_bodies];
    for (t, &b) in body.iter().enumerate() {
        votes[b] += if turned[t] { -1 } else { 1 };
    }
    for ((c, turned), _) in corners.iter_mut().zip(&mut turned).zip(body).filter(|(_, b)| votes[**b] < 0) {
        c.swap(1, 2);
        *turned = !*turned;
    }
    turned
}

/// An outline the surface is cut along.
struct Rim {
    /// Its corners in order, the way the triangles of `near` run along it.
    ring: Vec<usize>,
    /// Out of the plane of the ring, the way it runs (right-hand rule), with its length the area.
    area: V3,
    /// The pieces on its two sides: that of the flat face it is a hole in (or of the sheet it is a
    /// free edge of), and the other (none at a free edge).
    near: usize,
    far: Option<usize>,
}

/// The surface cut along its rims.
struct Pieces {
    /// The piece of each triangle.
    of: Vec<usize>,
    members: Vec<Vec<usize>>,
    rims: Vec<Rim>,
    /// Whether all of a piece is one flat face.
    flat: Vec<bool>,
}

impl Pieces {
    fn cut(shape: &Shape) -> Pieces {
        let (face, holes) = flat_faces(shape);
        let mut rings: Vec<(Vec<usize>, bool)> = holes.into_iter().map(|r| (r, false)).collect();
        rings.extend(free_edges(shape).into_iter().map(|r| (r, true)));
        let ends = |ring: &[usize], k: usize| (ring[k], ring[(k + 1) % ring.len()]);
        let key = |(a, b): (usize, usize)| (a.min(b), a.max(b));
        // the triangle that runs along an edge from a to b, and the one that runs from b to a
        let along = |a: usize, b: usize| shape.edges[&key((a, b))].iter().copied().find(|&t| (0..3).any(|k| shape.corners[t][k] == a && shape.corners[t][(k + 1) % 3] == b));
        loop {
            let cut: std::collections::HashSet<(usize, usize)> = rings.iter().flat_map(|(r, _)| (0..r.len()).map(|k| key(ends(r, k)))).collect();
            let mut parent: Vec<usize> = (0..shape.corners.len()).collect();
            for on in shape.edges.iter().filter(|(e, _)| !cut.contains(e)).map(|(_, on)| on) {
                on.windows(2).for_each(|w| join(&mut parent, w[0], w[1]));
            }
            let mut number: HashMap<usize, usize> = HashMap::new();
            let of: Vec<usize> = (0..shape.corners.len())
                .map(|t| {
                    let n = number.len();
                    *number.entry(root(&mut parent, t)).or_insert(n)
                })
                .collect();
            // an outline with one piece on both sides cuts nothing off (a hole through a plate whose
            // other end is not in a flat face): the surface is left whole there
            let sides = |ring: &[usize]| {
                let (a, b) = ends(ring, 0);
                (along(a, b).map(|t| of[t]), along(b, a).map(|t| of[t]))
            };
            let before = rings.len();
            rings.retain(|(r, free)| {
                let (near, far) = sides(r);
                near.is_some() && (*free || (far.is_some() && near != far))
            });
            if rings.len() < before {
                continue;
            }
            let mut members: Vec<Vec<usize>> = vec![Vec::new(); number.len()];
            for (t, &p) in of.iter().enumerate() {
                members[p].push(t);
            }
            let flat = members.iter().map(|m| m.iter().all(|&t| face[t] == face[m[0]])).collect();
            let rims = rings
                .iter()
                .map(|(r, free)| {
                    let (near, far) = sides(r);
                    let area = ring_area(&r.iter().map(|&p| shape.points[p]).collect::<Vec<_>>());
                    Rim { ring: r.clone(), area, near: near.unwrap_or(0), far: far.filter(|_| !free) }
                })
                .collect();
            return Pieces { of, members, rims, flat };
        }
    }

    /// The lid on rim `r` that closes `piece`, wound as the piece is.
    fn lid(&self, shape: &Shape, r: &Rim, piece: usize) -> Vec<[V3; 3]> {
        let mut ring: Vec<V3> = r.ring.iter().map(|&p| shape.points[p]).collect();
        // the lid runs along the rim against the piece's own triangles
        if r.near == piece {
            ring.reverse();
        }
        lid(&ring)
    }

    fn rims_of(&self, piece: usize) -> impl Iterator<Item = &Rim> {
        self.rims.iter().filter(move |r| r.near == piece || r.far == Some(piece))
    }

    /// The hollows of the closed bodies (`solid`), or of the sheets.
    fn hollows(&self, shape: &Shape, solid: bool) -> Vec<Hollow> {
        let n = self.members.len();
        let body = |p: usize| shape.body[self.members[p][0]];
        let size: Vec<f64> = (0..n)
            .map(|p| {
                let own: Vec<[V3; 3]> = self.members[p].iter().map(|&t| shape.triangle(t)).chain(self.rims_of(p).flat_map(|r| self.lid(shape, r, p))).collect();
                volume(&own, shape.middle)
            })
            .collect();
        // a body with free edges that has hollows all the same is a solid with a crack in it
        let largest = size.iter().map(|v| v.abs()).fold(0.0, f64::max);
        let tiny = 1e-7 * largest;
        let mut sheet: Vec<bool> = shape.closed.iter().map(|c| !c).collect();
        let mut outwards = vec![0.0; shape.closed.len()];
        for p in (0..n).filter(|&p| sheet[body(p)]) {
            outwards[body(p)] += size[p];
        }
        // the volume within the walls of a piece, whichever way a sheet is wound
        let turned = |p: usize| if outwards[body(p)] < 0.0 { -size[p] } else { size[p] };
        let cracked: Vec<usize> = (0..n).filter(|&p| sheet[body(p)] && !self.flat[p] && turned(p) < -SMALL * outwards[body(p)].abs()).map(body).collect();
        for b in cracked {
            sheet[b] = false;
        }
        let mut hollow: Vec<bool> = (0..n)
            .map(|p| match (solid, sheet[body(p)]) {
                (true, false) => (if shape.closed[body(p)] { size[p] } else { turned(p) }) < -tiny,
                (false, true) => !self.flat[p] && turned(p) > tiny,
                _ => false,
            })
            .collect();
        // a groove or a step in the face around a rim is a hollow of its own whose rim to the
        // outside lies around the other in one plane: part of the face
        let recess: Vec<usize> = (0..n).filter(|&p| solid && hollow[p] && self.is_recess(shape, p, &hollow)).collect();
        for p in recess {
            hollow[p] = false;
        }
        let mut parent: Vec<usize> = (0..n).collect();
        for r in &self.rims {
            if let Some(far) = r.far.filter(|&f| hollow[r.near] && hollow[f]) {
                join(&mut parent, r.near, far);
            }
        }
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut at: HashMap<usize, usize> = HashMap::new();
        for p in (0..n).filter(|&p| hollow[p]) {
            let r = root(&mut parent, p);
            let k = *at.entry(r).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[k].push(p);
        }
        groups.into_iter().map(|g| self.hollow(shape, g, &hollow, solid)).collect()
    }

    /// Whether hollow piece `p` is only a recess in a flat face around another hollow's rim.
    fn is_recess(&self, shape: &Shape, p: usize, hollow: &[bool]) -> bool {
        let to = |r: &Rim| if r.near == p { r.far } else { Some(r.near) };
        let at = |r: &Rim| shape.points[r.ring[0]];
        let rims: Vec<&Rim> = self.rims_of(p).collect();
        rims.iter().filter(|r| to(r).is_some_and(|o| hollow[o])).any(|inner| {
            rims.iter().filter(|r| to(r).is_some_and(|o| !hollow[o])).any(|outer| {
                let n = norm(outer.area);
                norm(inner.area) < n && (dot(sub(at(inner), at(outer)), outer.area) / n).abs() < FLAT_OFF * shape.size
            })
        })
    }

    /// The hollow made of the pieces `group`, with the bodies that stand in it.
    fn hollow(&self, shape: &Shape, group: Vec<usize>, hollow: &[bool], solid: bool) -> Hollow {
        let mut inside = vec![false; self.members.len()];
        for &p in &group {
            inside[p] = true;
        }
        let closed = |inside: &[bool]| -> Vec<[V3; 3]> {
            let mut all: Vec<[V3; 3]> = (0..inside.len()).filter(|&p| inside[p]).flat_map(|p| self.members[p].iter().map(|&t| shape.triangle(t))).collect();
            for r in &self.rims {
                match (inside[r.near], r.far.is_some_and(|f| inside[f])) {
                    (true, false) => all.extend(self.lid(shape, r, r.near)),
                    (false, true) => all.extend(self.lid(shape, r, r.far.unwrap_or(r.near))),
                    _ => {}
                }
            }
            all
        };
        let index = SurfaceIndex::from_triangles(closed(&inside), None);
        let bounds = index.bounds().inflate(1e-6 * shape.size);
        for p in (0..self.members.len()).filter(|&p| !hollow[p] && !self.flat[p]) {
            let m = &self.members[p];
            if !shape.closed[shape.body[m[0]]] || !m.iter().flat_map(|&t| shape.triangle(t)).all(|v| bounds.contains(v)) {
                continue;
            }
            let picked: Vec<usize> = m.iter().copied().step_by(m.len().div_ceil(9)).collect();
            let within = picked.iter().filter(|&&t| index.inside(scale(shape.triangle(t).iter().fold([0.0; 3], |s, &v| add(s, v)), 1.0 / 3.0))).count();
            inside[p] = 2 * within > picked.len();
        }
        let total = volume(&closed(&inside), shape.middle);
        let own: Vec<bool> = (0..self.members.len()).map(|p| group.contains(&p)).collect();
        let walls = (0..self.of.len())
            .filter(|&t| inside[self.of[t]])
            .map(|t| {
                // a solid's normals point out of its material, those of a sheet the way its volume says
                let sheet = !solid && own[self.of[t]];
                Wall { triangle: t, into: (!sheet || total < 0.0) != shape.turned[t], sheet }
            })
            .collect();
        let mut openings: Vec<Opening> = Vec::new();
        for r in &self.rims {
            let own = match (inside[r.near], r.far.is_some_and(|f| inside[f])) {
                (true, false) => r.near,
                (false, true) => r.far.unwrap_or(r.near),
                _ => continue,
            };
            let mut lid = self.lid(shape, r, own);
            // wound as the walls are: into the hollow of a solid, and as the sheet is wound
            let normal = lid.iter().fold([0.0; 3], |s, t| add(s, scale(cross(sub(t[1], t[0]), sub(t[2], t[0])), 0.5)));
            let area = norm(normal);
            openings.push(Opening { centre: centroid(&lid), normal: scale(normal, if area > 0.0 { 1.0 / area } else { 0.0 }), area, lid: std::mem::take(&mut lid) });
        }
        if total < 0.0 {
            for o in &mut openings {
                o.normal = scale(o.normal, -1.0);
                o.lid.iter_mut().for_each(|t| t.swap(1, 2));
            }
        }
        if !solid {
            // cracks in a sheet are no openings
            let widest = openings.iter().map(|o| o.area).fold(0.0, f64::max);
            openings.retain(|o| o.area >= 0.01 * widest);
        }
        let step = 1e-6 * shape.size;
        openings.sort_by_key(|o| o.centre.map(|x| (x / step).round() as i64));
        Hollow { walls, openings, volume: total.abs() }
    }
}

/// The flat face of each triangle, and the outlines of the holes in the flat faces, each as its
/// corners in order, the way the face's triangles run along it.
fn flat_faces(shape: &Shape) -> (Vec<usize>, Vec<Vec<usize>>) {
    let n = shape.corners.len();
    let areas: Vec<V3> = (0..n).map(|t| shape.area(t)).collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| norm(areas[b]).total_cmp(&norm(areas[a])));
    let mut face = vec![usize::MAX; n];
    let mut holes = Vec::new();
    let (cos, off) = (FLAT_DEG.to_radians().cos(), FLAT_OFF * shape.size);
    for (number, &first) in order.iter().enumerate() {
        if face[first] != usize::MAX {
            continue;
        }
        face[first] = number;
        let a = norm(areas[first]);
        if a <= 0.0 {
            continue;
        }
        let normal = scale(areas[first], 1.0 / a);
        let origin = shape.points[shape.corners[first][0]];
        let on_plane = |t: usize| {
            let c = shape.triangle(t);
            let longest = (0..3).map(|k| norm(sub(c[(k + 1) % 3], c[k]))).fold(0.0, f64::max);
            let a = norm(areas[t]);
            // the normal of a sliver says nothing
            c.iter().all(|&p| dot(sub(p, origin), normal).abs() < off) && (dot(areas[t], normal) > cos * a || 2.0 * a < off * longest)
        };
        let mut members = vec![first];
        let mut k = 0;
        while k < members.len() {
            let c = shape.corners[members[k]];
            for e in 0..3 {
                let (a, b) = (c[e], c[(e + 1) % 3]);
                let Some(on) = shape.edges.get(&(a.min(b), a.max(b))).filter(|on| on.len() == 2) else { continue };
                for &t in on {
                    if face[t] == usize::MAX && on_plane(t) {
                        face[t] = number;
                        members.push(t);
                    }
                }
            }
            k += 1;
        }
        // the edges whose other triangle is not in the face
        let mut edges = Vec::new();
        for &t in &members {
            let c = shape.corners[t];
            for e in 0..3 {
                let (a, b) = (c[e], c[(e + 1) % 3]);
                if let Some(on) = shape.edges.get(&(a.min(b), a.max(b))) {
                    if on.len() != 2 || on.iter().any(|&o| face[o] != number) {
                        edges.push((a, b));
                    }
                }
            }
        }
        let rings = chain(shape, &edges, normal);
        if rings.len() > 1 {
            // the outline runs around the face with the normal, the holes against it
            holes.extend(rings.into_iter().filter(|r| dot(ring_area(&r.iter().map(|&p| shape.points[p]).collect::<Vec<_>>()), normal) < -off * off));
        }
    }
    (face, holes)
}

/// The rings of the edges that only one triangle has.
fn free_edges(shape: &Shape) -> Vec<Vec<usize>> {
    let mut edges = Vec::new();
    for (t, c) in shape.corners.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (c[k], c[(k + 1) % 3]);
            if shape.edges.get(&(a.min(b), a.max(b))).is_some_and(|on| on[..] == [t]) {
                edges.push((a, b));
            }
        }
    }
    chain(shape, &edges, [0.0; 3])
}

/// Join edges end to end into rings. Where several leave one corner, the one that turns least from
/// the way back to the face's inside is taken (seen against `normal`), so rings that touch at a
/// corner stay apart. Edges that do not close a ring are dropped.
fn chain(shape: &Shape, edges: &[(usize, usize)], normal: V3) -> Vec<Vec<usize>> {
    let mut from: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, e) in edges.iter().enumerate() {
        from.entry(e.0).or_default().push(i);
    }
    let mut used = vec![false; edges.len()];
    let mut rings = Vec::new();
    for first in 0..edges.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let mut ring = vec![edges[first].0];
        let mut here = edges[first];
        while here.1 != ring[0] {
            let back = sub(shape.points[here.0], shape.points[here.1]);
            // the angle from the way back to the edge, clockwise about the normal
            let angle = |e: usize| {
                let d = sub(shape.points[edges[e].1], shape.points[here.1]);
                let a = dot(cross(d, back), normal).atan2(dot(back, d));
                if a <= 0.0 { a + 2.0 * std::f64::consts::PI } else { a }
            };
            let next = from.get(&here.1).into_iter().flatten().copied().filter(|&e| !used[e]).min_by(|&a, &b| angle(a).total_cmp(&angle(b)));
            let Some(e) = next else { break };
            used[e] = true;
            ring.push(here.1);
            here = edges[e];
        }
        if here.1 == ring[0] && ring.len() > 2 {
            rings.push(ring);
        }
    }
    rings
}

/// The area vector of a closed line.
fn ring_area(ring: &[V3]) -> V3 {
    let o = ring[0];
    scale((0..ring.len()).fold([0.0; 3], |s, k| add(s, cross(sub(ring[k], o), sub(ring[(k + 1) % ring.len()], o)))), 0.5)
}

/// The area-weighted middle of `tris`.
fn centroid(tris: &[[V3; 3]]) -> V3 {
    let (mut sum, mut weight) = ([0.0; 3], 0.0);
    for t in tris {
        let a = norm(cross(sub(t[1], t[0]), sub(t[2], t[0])));
        sum = add(sum, scale(t.iter().fold([0.0; 3], |s, &p| add(s, p)), a / 3.0));
        weight += a;
    }
    scale(sum, if weight > 0.0 { 1.0 / weight } else { 0.0 })
}

/// Triangles that fill the closed line `ring`, wound as it runs: a fan around its middle, or, when
/// the middle does not see all of it, ears cut off one by one.
fn lid(ring: &[V3]) -> Vec<[V3; 3]> {
    let n = ring.len();
    let area = ring_area(ring);
    let size = norm(area);
    let normal = if size > 0.0 { scale(area, 1.0 / size) } else { [0.0, 0.0, 1.0] };
    let turn = |a: V3, b: V3, c: V3| dot(cross(sub(b, a), sub(c, a)), normal);
    // the centroid of the area the line runs around
    let o = ring[0];
    let (mut sum, mut weight) = ([0.0; 3], 0.0);
    for k in 1..n - 1 {
        let w = turn(o, ring[k], ring[k + 1]);
        sum = add(sum, scale(add(o, add(ring[k], ring[k + 1])), w / 3.0));
        weight += w;
    }
    let middle = if weight > 0.0 { scale(sum, 1.0 / weight) } else { o };
    let fan = || (0..n).map(|k| [middle, ring[k], ring[(k + 1) % n]]).collect::<Vec<_>>();
    if n == 3 {
        return vec![[ring[0], ring[1], ring[2]]];
    }
    if (0..n).all(|k| turn(middle, ring[k], ring[(k + 1) % n]) > 1e-9 * size) {
        return fan();
    }
    let mut left: Vec<usize> = (0..n).collect();
    let mut out = Vec::with_capacity(n - 2);
    while left.len() > 3 {
        let m = left.len();
        let ear = (0..m)
            .filter_map(|k| {
                let [a, b, c] = [left[(k + m - 1) % m], left[k], left[(k + 1) % m]].map(|i| ring[i]);
                let t = turn(a, b, c);
                let free = t > 1e-12 * size
                    && left.iter().map(|&i| ring[i]).all(|p| p == a || p == b || p == c || turn(a, b, p) < 0.0 || turn(b, c, p) < 0.0 || turn(c, a, p) < 0.0);
                // the ear with the best shape: area over the square of its longest side
                let side = norm(sub(b, a)).max(norm(sub(c, b))).max(norm(sub(a, c)));
                free.then_some((k, t / (side * side)))
            })
            .max_by(|a, b| a.1.total_cmp(&b.1));
        match ear {
            Some((k, _)) => {
                out.push([left[(k + m - 1) % m], left[k], left[(k + 1) % m]].map(|i| ring[i]));
                left.remove(k);
            }
            // only corners on one line are left, or the line crosses itself
            None => match (0..m).find(|&k| turn(ring[left[(k + m - 1) % m]], ring[left[k]], ring[left[(k + 1) % m]]).abs() <= 1e-12 * size) {
                Some(k) => {
                    out.push([left[(k + m - 1) % m], left[k], left[(k + 1) % m]].map(|i| ring[i]));
                    left.remove(k);
                }
                None => return fan(),
            },
        }
    }
    out.push([ring[left[0]], ring[left[1]], ring[left[2]]]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    type Tris = Vec<[V3; 3]>;

    /// The surface swept by the closed profile `(x, r)` around the x axis (`n` sides), wound with
    /// the profile's left side as the material.
    fn turned(profile: &[(f64, f64)], n: usize) -> Tris {
        let at = |(x, r): (f64, f64), k: usize| {
            let a = 2.0 * PI * (k % n) as f64 / n as f64;
            [x, r * a.cos(), r * a.sin()]
        };
        let mut out = Vec::new();
        for i in 0..profile.len() {
            let (p, q) = (profile[i], profile[(i + 1) % profile.len()]);
            for k in 0..n {
                let (a, b, c, d) = (at(p, k), at(q, k), at(q, k + 1), at(p, k + 1));
                if q.1 > 0.0 {
                    out.push([a, c, b]);
                }
                if p.1 > 0.0 {
                    out.push([a, d, c]);
                }
            }
        }
        out
    }

    fn polygon(r: f64, n: usize) -> f64 {
        0.5 * n as f64 * r * r * (2.0 * PI / n as f64).sin()
    }

    /// A pipe along x from 0 to `length` with an outer radius and a bore.
    fn pipe(length: f64, outer: f64, bore: f64, n: usize) -> Tris {
        turned(&[(0.0, bore), (length, bore), (length, outer), (0.0, outer)], n)
    }

    fn block(lo: V3, hi: V3) -> Tris {
        let p = |x: usize, y: usize, z: usize| [if x == 0 { lo[0] } else { hi[0] }, if y == 0 { lo[1] } else { hi[1] }, if z == 0 { lo[2] } else { hi[2] }];
        let quads = [
            [p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)],
            [p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)],
            [p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)],
            [p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)],
            [p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)],
            [p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)],
        ];
        quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect()
    }

    /// The hollow with its lids is closed (every edge has two triangles), and the normals of its
    /// walls point into it where they are said to.
    fn assert_closed(tris: &[[V3; 3]], h: &Hollow) {
        let mut edges: HashMap<([u64; 3], [u64; 3]), i32> = HashMap::new();
        let bits = |v: V3| v.map(|x| (x + 0.0).to_bits());
        for t in h.walls.iter().map(|w| tris[w.triangle]).chain(h.openings.iter().flat_map(|o| o.lid.iter().copied())) {
            for k in 0..3 {
                let (a, b) = (bits(t[k]), bits(t[(k + 1) % 3]));
                *edges.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        assert!(edges.values().all(|&n| n % 2 == 0), "{} open edges", edges.values().filter(|&&n| n % 2 == 1).count());
        let back = |t: [V3; 3]| [t[0], t[2], t[1]];
        let out: Tris = h.walls.iter().map(|w| if w.into { back(tris[w.triangle]) } else { tris[w.triangle] }).chain(h.openings.iter().flat_map(|o| o.lid.iter().copied())).collect();
        assert!((volume(&out, [0.0; 3]) / h.volume - 1.0).abs() < 1e-9, "{} of {}", volume(&out, [0.0; 3]), h.volume);
    }

    #[test]
    fn a_pipe_has_one_hollow_with_an_opening_at_each_end() {
        let tris = pipe(1.0, 0.06, 0.05, 32);
        let f = find(&tris);
        assert_eq!((f.hollows.len(), f.left_out), (1, 0));
        let h = &f.hollows[0];
        assert_eq!((h.walls.len(), h.openings.len()), (64, 2));
        assert!((h.volume / polygon(0.05, 32) - 1.0).abs() < 1e-9);
        for (o, x) in h.openings.iter().zip([0.0, 1.0]) {
            assert!((o.area / polygon(0.05, 32) - 1.0).abs() < 1e-9 && norm(sub(o.centre, [x, 0.0, 0.0])) < 1e-9);
            assert!((o.normal[0] - (2.0 * x - 1.0)).abs() < 1e-9, "out of the pipe: {:?}", o.normal);
            assert!(o.lid.iter().all(|t| dot(cross(sub(t[1], t[0]), sub(t[2], t[0])), o.normal) > 0.0));
        }
        assert_closed(&tris, h);
    }

    #[test]
    fn the_winding_of_the_file_does_not_matter() {
        let tris = pipe(1.0, 0.06, 0.05, 24);
        let want = find(&tris);
        let turned = |which: &dyn Fn(usize) -> bool| tris.iter().enumerate().map(|(i, t)| if which(i) { [t[0], t[2], t[1]] } else { *t }).collect::<Tris>();
        for other in [turned(&|_| true), turned(&|i| i % 5 == 0)] {
            let got = find(&other);
            assert_eq!(got.hollows.len(), 1);
            // the outside, with what points into the material turned round and the lids on, is a rod
            let mut around: Vec<Option<[V3; 3]>> = other.iter().map(|t| Some(*t)).collect();
            got.inward.iter().for_each(|&t| around[t] = around[t].map(|t| [t[0], t[2], t[1]]));
            got.hollows[0].walls.iter().for_each(|w| around[w.triangle] = None);
            let rod: Tris = around.into_iter().flatten().chain(got.hollows[0].openings.iter().flat_map(|o| o.lid.iter().copied())).collect();
            assert!((volume(&rod, [0.0; 3]) / polygon(0.06, 24) - 1.0).abs() < 1e-9, "{}", volume(&rod, [0.0; 3]));
            let which = |h: &Hollow| h.walls.iter().map(|w| w.triangle).collect::<Vec<_>>();
            assert_eq!(which(&got.hollows[0]), which(&want.hollows[0]));
            assert_closed(&other, &got.hollows[0]);
            assert!(got.hollows[0].openings.iter().zip(&want.hollows[0].openings).all(|(a, b)| dot(a.normal, b.normal) > 0.999));
        }
    }

    /// A step in the bore, a counterbore and a groove in the end face: one hollow from end to end.
    #[test]
    fn a_stepped_bore_is_one_hollow_and_a_groove_belongs_to_the_face() {
        // the bore steps from 50 to 30 mm; the outlet has an O-ring groove around it
        let profile = [(0.0, 0.05), (0.5, 0.05), (0.5, 0.03), (1.0, 0.03), (1.0, 0.04), (0.995, 0.04), (0.995, 0.045), (1.0, 0.045), (1.0, 0.07), (0.0, 0.07)];
        let tris = turned(&profile, 32);
        let f = find(&tris);
        assert_eq!(f.hollows.len(), 1, "{:?}", f.hollows.iter().map(|h| h.volume).collect::<Vec<_>>());
        let h = &f.hollows[0];
        let areas: Vec<f64> = h.openings.iter().map(|o| o.area).collect();
        assert_eq!(areas.len(), 2);
        assert!((areas[0] / polygon(0.05, 32) - 1.0).abs() < 1e-9 && (areas[1] / polygon(0.03, 32) - 1.0).abs() < 1e-9, "{areas:?}");
        assert!((h.volume / (0.5 * polygon(0.05, 32) + 0.5 * polygon(0.03, 32)) - 1.0).abs() < 1e-9);
        assert_closed(&tris, h);
        // a counterbore at the inlet is part of the passage: the opening is its rim
        let counter = turned(&[(0.0, 0.06), (0.01, 0.06), (0.01, 0.05), (1.0, 0.05), (1.0, 0.07), (0.0, 0.07)], 32);
        let f = find(&counter);
        assert_eq!((f.hollows.len(), f.hollows[0].openings.len()), (1, 2));
        assert!((f.hollows[0].openings[0].area / polygon(0.06, 32) - 1.0).abs() < 1e-9);
        assert_closed(&counter, &f.hollows[0]);
    }

    /// A square block with a square passage along x, and in its walls two bolt holes along z.
    #[test]
    fn bolt_holes_are_left_out() {
        let tris = drilled(&[[0.4, 0.9], [1.6, 0.9]]);
        let f = find(&tris);
        assert_eq!((f.hollows.len(), f.left_out), (1, 2));
        let h = &f.hollows[0];
        assert!((h.volume - 2.0 * 0.5 * 0.5).abs() < 1e-9, "{}", h.volume);
        assert_eq!(h.openings.len(), 2);
        assert!((h.openings[1].area - 0.25).abs() < 1e-12 && h.openings[1].normal[0] > 0.999);
        assert_closed(&tris, h);
    }

    /// The block [0, 2] x [0, 1] x [0, 1] with the passage [0, 2] x [0.25, 0.75] x [0.25, 0.75] and
    /// round holes of 5 mm radius along z at each `(x, y)`.
    fn drilled(holes: &[[f64; 2]]) -> Tris {
        let ring = |lo: V3, hi: V3| {
            // the four long sides of a box along x, wound out of it
            block(lo, hi).into_iter().filter(|t| cross(sub(t[1], t[0]), sub(t[2], t[0]))[0] == 0.0).collect::<Tris>()
        };
        let mut out: Tris = ring([0.0; 3], [2.0, 1.0, 1.0]).into_iter().filter(|t| cross(sub(t[1], t[0]), sub(t[2], t[0]))[2] == 0.0).collect();
        out.extend(ring([0.0, 0.25, 0.25], [2.0, 0.75, 0.75]).into_iter().map(|t| [t[0], t[2], t[1]]));
        // the ends: a square ring at x = 0 and at x = 2
        let sq = |lo: f64, hi: f64| [[lo, lo], [hi, lo], [hi, hi], [lo, hi]];
        for (x, out_of) in [(0.0, false), (2.0, true)] {
            let (a, b) = (sq(0.0, 1.0), sq(0.25, 0.75));
            for k in 0..4 {
                let j = (k + 1) % 4;
                let p = |v: [f64; 2]| [x, v[0], v[1]];
                for t in [[p(a[k]), p(a[j]), p(b[j])], [p(a[k]), p(b[j]), p(b[k])]] {
                    out.push(if out_of { t } else { [t[0], t[2], t[1]] });
                }
            }
        }
        // the top and the bottom with the holes in them, and the walls of the holes
        let n = 12;
        let circle = |c: [f64; 2], k: usize| {
            let a = 2.0 * PI * (k % n) as f64 / n as f64;
            [c[0] + 0.005 * a.cos(), c[1] + 0.005 * a.sin()]
        };
        // strips in x with a hole in the middle of each
        let mut xs = vec![0.0];
        xs.extend(holes.windows(2).map(|w| 0.5 * (w[0][0] + w[1][0])));
        xs.push(2.0);
        for (i, &c) in holes.iter().enumerate() {
            let sides = [[xs[i], 0.0], [xs[i + 1], 0.0], [xs[i + 1], 1.0], [xs[i], 1.0]];
            // each corner of the strip sees a quarter of the circle
            for z in [0.0, 1.0] {
                let mut push = |a: [f64; 2], b: [f64; 2], d: [f64; 2]| {
                    let p = |v: [f64; 2]| [v[0], v[1], z];
                    out.push(if z > 0.5 { [p(a), p(b), p(d)] } else { [p(a), p(d), p(b)] });
                };
                for (q, corner) in sides.iter().enumerate() {
                    // the corners are at 225, 315, 45 and 135 degrees
                    let first = (q * 3 + 6) % n;
                    for k in first..first + 3 {
                        push(*corner, circle(c, k + 1), circle(c, k));
                    }
                    push(*corner, sides[(q + 1) % 4], circle(c, first + 3));
                }
            }
            for k in 0..n {
                let (a, b) = (circle(c, k), circle(c, k + 1));
                let p = |v: [f64; 2], z: f64| [v[0], v[1], z];
                out.push([p(a, 0.0), p(b, 1.0), p(b, 0.0)]);
                out.push([p(a, 0.0), p(a, 1.0), p(b, 1.0)]);
            }
        }
        out
    }

    #[test]
    fn a_body_in_the_hollow_is_part_of_its_walls() {
        let mut tris = pipe(1.0, 0.06, 0.05, 32);
        let n = tris.len();
        tris.extend(block([0.4, -0.01, -0.01], [0.5, 0.01, 0.01]));
        // and one beside the pipe, which is not
        tris.extend(block([0.4, 0.2, 0.2], [0.5, 0.3, 0.3]));
        let f = find(&tris);
        assert_eq!(f.hollows.len(), 1);
        assert_eq!(f.hollows[0].walls.len(), 64 + 12);
        let has = |t: usize| f.hollows[0].walls.iter().any(|w| w.triangle == t);
        assert!(has(n) && !has(n + 12));
        assert_closed(&tris, &f.hollows[0]);
        assert!((f.hollows[0].volume - (polygon(0.05, 32) - 0.1 * 0.02 * 0.02)).abs() < 1e-9);
    }

    #[test]
    fn a_sheet_opens_at_its_free_edges() {
        // a bell mouth: a cone, a tube and a flat flange around the outlet, without a thickness
        let line = [(0.0, 0.08), (0.1, 0.05), (1.0, 0.05), (1.0, 0.09)];
        let closed = turned(&line, 32);
        // the last strip closes the profile: leave it out
        let sheet: Tris = closed[..3 * 64].to_vec();
        for tris in [sheet.clone(), sheet.iter().map(|t| [t[0], t[2], t[1]]).collect()] {
            let f = find(&tris);
            assert_eq!((f.hollows.len(), f.left_out), (1, 0));
            let h = &f.hollows[0];
            let areas: Vec<f64> = h.openings.iter().map(|o| o.area).collect();
            assert_eq!(areas.len(), 2, "{areas:?}");
            assert!((areas[0] / polygon(0.08, 32) - 1.0).abs() < 1e-9 && (areas[1] / polygon(0.05, 32) - 1.0).abs() < 1e-9, "{areas:?}");
            assert_eq!(h.walls.len(), 128, "the flange is not a wall of the passage");
            assert!(h.walls.iter().all(|w| w.sheet));
            assert!(h.openings[0].normal[0] < -0.999 && h.openings[1].normal[0] > 0.999);
            assert_closed(&tris, h);
        }
    }

    #[test]
    fn a_closed_tank_has_a_hollow_without_openings_and_a_plain_solid_none() {
        assert_eq!(find(&block([0.0; 3], [1.0; 3])), Hollows::default());
        assert_eq!(find(&[]), Hollows::default());
        let mut tank = block([0.0; 3], [1.0; 3]);
        tank.extend(block([0.1; 3], [0.9; 3]));
        let f = find(&tank);
        assert_eq!(f.hollows.len(), 1);
        assert_eq!((f.hollows[0].walls.len(), f.hollows[0].openings.len()), (12, 0));
        assert!(f.hollows[0].walls.iter().all(|w| !w.sheet));
        assert_closed(&tank, &f.hollows[0]);
        assert!((f.hollows[0].volume - 0.512).abs() < 1e-12);
    }

    #[test]
    fn a_lid_fills_an_outline_its_middle_does_not_see() {
        // a U: the middle is outside of it
        let u = [[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [2.0, 3.0], [2.0, 1.0], [1.0, 1.0], [1.0, 3.0], [0.0, 3.0]].map(|p| [p[0], p[1], 0.5]);
        let t = lid(&u);
        assert_eq!(t.len(), 6);
        let area: f64 = t.iter().map(|t| 0.5 * cross(sub(t[1], t[0]), sub(t[2], t[0]))[2]).sum();
        assert!((area - 7.0).abs() < 1e-12 && t.iter().all(|t| cross(sub(t[1], t[0]), sub(t[2], t[0]))[2] > 0.0), "{area}");
        // a square with points along its sides
        let q = [[0.0, 0.0], [0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]].map(|p| [p[0], p[1], 0.0]);
        assert_eq!(lid(&q).len(), 5);
    }
}
