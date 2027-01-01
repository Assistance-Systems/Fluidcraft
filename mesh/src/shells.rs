// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where the inside of a surface from a file is.
//!
//! An STL file is a list of triangles and nothing more. It may hold several solids that overlap,
//! the same triangle twice, triangles wound the wrong way round, or holes. Counting how often a
//! ray crosses the surface (an odd number: the point is inside) is wrong for the first two, since
//! the part that two solids share comes out as outside. Counting each crossing with its
//! direction, +1 going in and −1 coming out, gives the winding number: how many solids the point
//! is in.
//!
//! That needs triangles that face outwards and leave no holes. Where they do, every edge is used
//! as often one way as the other, and the count is the same along every ray. [`Shells::of`] tells
//! for each shell (triangles joined by their edges) whether that is so, and which triangles to
//! turn round or leave out to make it so. A shell with holes that nothing closes is open: its
//! inside is where the generalised winding number is above a half (A. Jacobson, L. Kavan,
//! O. Sorkine-Hornung (2013), *Robust inside-outside segmentation using generalized winding
//! numbers*, ACM Trans. Graph. 32(4) 33), which closes a flat hole with a flat lid.

use crate::geom::{cross, dot, norm, sub, V3};
use crate::search::Aabb;
use rayon::prelude::*;
use std::collections::HashMap;

/// How the triangles of a surface count where a ray crosses them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Shells {
    /// For each triangle the way it faces: 1 outwards as it is wound, −1 outwards when turned
    /// round (or the wall of a cavity), 0 for one that does not count: a second copy of another
    /// triangle, or one whose corners fall together.
    pub side: Vec<i8>,
    /// For each triangle whether its shell is open.
    pub open: Vec<bool>,
    /// Whether the way the open shells' triangles face can be relied on. If it cannot, only the
    /// number of crossings says anything about them.
    pub outwards: bool,
    /// Edges of the open shells that the triangles do not use as often one way as the other: the
    /// rims of the holes.
    pub open_edges: usize,
    /// Second copies of a triangle that do not count.
    pub copies: usize,
}

/// One side of a triangle: the edge it lies on (its corners, the lower first) and which way it
/// runs along it.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Side {
    edge: (u32, u32),
    triangle: u32,
    way: i8,
}

impl Shells {
    pub fn of(tris: &[[V3; 3]]) -> Shells {
        let corners = weld(tris);
        let mut side: Vec<i8> = corners.iter().map(|c| i8::from(c[0] != c[1] && c[1] != c[2] && c[2] != c[0])).collect();
        // the sides sorted by edge: those that share one stand together
        let mut sides = sides(&corners, |t| side[t] != 0);
        sides.par_sort_unstable();
        let (shell, n) = shells_of(tris.len(), &sides);
        let mut rims = rims(&sides, &side, &shell, n);
        let (mut copies, mut outwards) = (0, true);
        if rims.iter().any(|&r| r > 0) {
            // leave out second copies, then turn triangles round, each where it closes a shell
            // or at least shortens its rims
            let mut fewer = side.clone();
            leave_out_copies(&corners, &shell, &rims, &mut fewer);
            keep_better(&sides, &shell, &mut rims, &mut side, fewer);
            copies = corners.iter().zip(&side).filter(|(c, s)| **s == 0 && c[0] != c[1] && c[1] != c[2] && c[2] != c[0]).count();
            let mut turned = side.clone();
            outwards = turn(tris, &sides, &shell, &rims, &mut turned);
            keep_better(&sides, &shell, &mut rims, &mut side, turned);
        }
        face_outwards(tris, &shell, &rims, &mut side);
        let open = shell.iter().map(|&s| rims[s as usize] > 0).collect();
        Shells { side, open, outwards, open_edges: rims.iter().sum(), copies }
    }

    pub fn has_open(&self) -> bool {
        self.open_edges > 0
    }
}

/// The corners of `tris` welded: the id of each corner, by position (to a tenth of a millionth of
/// the surface's size).
pub fn weld(tris: &[[V3; 3]]) -> Vec<[u32; 3]> {
    let b = Aabb::of_points(tris.iter().flatten());
    let diag = b.diagonal();
    let q = if diag.is_finite() && diag > 0.0 { diag * 1e-7 } else { 1e-9 };
    let mut ids: HashMap<[i64; 3], u32> = HashMap::new();
    tris.iter()
        .map(|t| {
            t.map(|v| {
                let key = v.map(|x| (x / q).round() as i64);
                let n = ids.len() as u32;
                *ids.entry(key).or_insert(n)
            })
        })
        .collect()
}

/// The piece of the surface that each triangle is in: those joined by their edges are one.
pub fn pieces(tris: &[[V3; 3]]) -> Vec<u32> {
    let corners = weld(tris);
    let mut sides = sides(&corners, |_| true);
    sides.par_sort_unstable();
    shells_of(tris.len(), &sides).0
}

/// The smooth faces of a surface, such as the six of a box or the two of a disc and its rim.
pub struct Faces {
    /// The face each triangle is on.
    pub of: Vec<u32>,
    /// How wide each of them is on average: twice its area over the length of its edge.
    pub width: Vec<f64>,
}

impl Faces {
    /// Those of `tris`, whose triangles are on one face where the surface turns by no more than `most` degrees over the
    /// edge they share.
    pub fn new(tris: &[[V3; 3]], most: f64) -> Faces {
        let corners = weld(tris);
        let mut sides = sides(&corners, |_| true);
        sides.par_sort_unstable();
        let normals: Vec<V3> = tris.par_iter().map(|t| cross(sub(t[1], t[0]), sub(t[2], t[0]))).collect();
        let least = most.to_radians().cos();
        let smooth = |s: &[Side]| {
            let [a, b] = s else { return false };
            let (n, m) = (normals[a.triangle as usize], normals[b.triangle as usize]);
            // two that are wound the same way run along their edge in opposite directions
            let turn = -f64::from(a.way) * f64::from(b.way) * dot(n, m);
            let size = norm(n) * norm(m);
            size > 0.0 && turn >= least * size
        };
        let (mut within, mut around) = (vec![], vec![]);
        for s in sides.chunk_by(|a, b| a.edge == b.edge) {
            if smooth(s) { &mut within } else { &mut around }.extend_from_slice(s);
        }
        let (of, n) = shells_of(tris.len(), &within);
        let (mut area, mut edge) = (vec![0.0; n], vec![0.0; n]);
        for (f, n) in of.iter().zip(&normals) {
            area[*f as usize] += 0.5 * norm(*n);
        }
        for s in &around {
            let (t, c) = (tris[s.triangle as usize], corners[s.triangle as usize]);
            let at = |id: u32| t[c.iter().position(|&x| x == id).unwrap_or(0)];
            edge[of[s.triangle as usize] as usize] += norm(sub(at(s.edge.0), at(s.edge.1)));
        }
        let width = area.iter().zip(&edge).map(|(a, e)| if *e > 0.0 { 2.0 * a / e } else { f64::INFINITY }).collect();
        Faces { of, width }
    }
}

/// The solids a surface closes: how thick they are on average and how much surface they have ([`Closed::of`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Closed {
    /// Twice their volume over their surface: the thickness of a thin plate, two thirds of the greatest thickness
    /// of a wing section, half the diameter of a long rod, a third of that of a ball.
    pub thickness: f64,
    /// Their surface.
    pub area: f64,
}

impl Closed {
    /// [`Closed::of`] what `groups` of triangles make up together, where that is thinner than `limit` on average, and
    /// None where it is not.
    pub fn thinner_than(groups: &[&[[V3; 3]]], limit: f64) -> Option<Closed> {
        // most parts are thick, and wound one way all over: then a look at each triangle by itself tells
        let c = Aabb::of_points(groups.iter().flat_map(|g| g.iter()).flatten()).centre();
        let (mut volume, mut area, mut all) = (0.0, 0.0, [0.0; 3]);
        for t in groups.iter().flat_map(|g| g.iter()) {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0])).map(|x| 0.5 * x);
            volume += dot(sub(t[0], c), n) / 3.0;
            area += norm(n);
            (0..3).for_each(|a| all[a] += n[a]);
        }
        // the faces of a closed surface wound one way add up to nothing. A piece of it wound the other way or a cavity
        // takes from the volume, so what is thick by it is
        if norm(all) < 1e-6 * area && 2.0 * f64::abs(volume) >= limit * area {
            return None;
        }
        Closed::of(&groups.concat()).filter(|c| c.thickness < limit)
    }

    /// Those that `tris` closes, several of them together. A cavity counts as a solid of its own, so that the wall of a
    /// housing is not taken for a thin one: the flow round it knows nothing of how hollow it is. None for a surface of
    /// which more than a tenth closes nothing.
    pub fn of(tris: &[[V3; 3]]) -> Option<Closed> {
        let shells = Shells::of(tris);
        let c = Aabb::of_points(tris.iter().flatten()).centre();
        let piece = pieces(tris);
        let mut volume = vec![0.0f64; piece.iter().max().map_or(0, |&p| p as usize + 1)];
        let (mut closed, mut all) = (0.0, 0.0);
        for (i, t) in tris.iter().enumerate() {
            let area = 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])));
            all += area;
            if !shells.open[i] && shells.side[i] != 0 {
                closed += area;
                volume[piece[i] as usize] += f64::from(shells.side[i]) * dot(sub(t[0], c), cross(sub(t[1], c), sub(t[2], c))) / 6.0;
            }
        }
        let thickness = 2.0 * volume.iter().map(|v| v.abs()).sum::<f64>() / closed;
        (closed > 0.9 * all && thickness > 0.0).then_some(Closed { thickness, area: closed })
    }
}

/// The sides of the triangles that `counts` takes.
fn sides(corners: &[[u32; 3]], counts: impl Fn(usize) -> bool + Sync) -> Vec<Side> {
    corners
        .par_iter()
        .enumerate()
        .filter(|(t, _)| counts(*t))
        .flat_map_iter(|(t, c)| [(c[0], c[1]), (c[1], c[2]), (c[2], c[0])].map(|(a, b)| Side { edge: (a.min(b), a.max(b)), triangle: t as u32, way: if a < b { 1 } else { -1 } }))
        .collect()
}

/// The shell each of the `n` triangles is in, numbered in the order of their first triangles, and
/// how many there are.
fn shells_of(n: usize, sides: &[Side]) -> (Vec<u32>, usize) {
    fn root(parent: &mut [u32], mut t: u32) -> u32 {
        while parent[t as usize] != t {
            parent[t as usize] = parent[parent[t as usize] as usize];
            t = parent[t as usize];
        }
        t
    }
    let mut parent: Vec<u32> = (0..n as u32).collect();
    for w in sides.windows(2).filter(|w| w[0].edge == w[1].edge) {
        let (a, b) = (root(&mut parent, w[0].triangle), root(&mut parent, w[1].triangle));
        parent[a.max(b) as usize] = a.min(b);
    }
    let mut shell = vec![0; n];
    let mut count = 0;
    for t in 0..n {
        let r = root(&mut parent, t as u32) as usize;
        shell[t] = if r == t {
            count += 1;
            count - 1
        } else {
            shell[r]
        };
    }
    (shell, count as usize)
}

/// For each of the `n` shells, how many of its edges are not used as often one way as the other.
fn rims(sides: &[Side], side: &[i8], shell: &[u32], n: usize) -> Vec<usize> {
    let mut rims = vec![0; n];
    for edge in sides.chunk_by(|a, b| a.edge == b.edge) {
        if edge.iter().map(|s| i32::from(side[s.triangle as usize] * s.way)).sum::<i32>() != 0 {
            rims[shell[edge[0].triangle as usize] as usize] += 1;
        }
    }
    rims
}

/// Take `changed` for the shells that it leaves with fewer open edges.
fn keep_better(sides: &[Side], shell: &[u32], rims_now: &mut [usize], side: &mut [i8], changed: Vec<i8>) {
    let after = rims(sides, &changed, shell, rims_now.len());
    for ((s, c), &k) in side.iter_mut().zip(changed).zip(shell) {
        if after[k as usize] < rims_now[k as usize] {
            *s = c;
        }
    }
    for (now, after) in rims_now.iter_mut().zip(after) {
        *now = after.min(*now);
    }
}

/// Of the triangles of open shells that have the same corners in the same order, count the first.
fn leave_out_copies(corners: &[[u32; 3]], shell: &[u32], rims: &[usize], side: &mut [i8]) {
    let mut same: Vec<([u32; 3], u32)> = corners
        .iter()
        .enumerate()
        .filter(|(t, _)| side[*t] != 0 && rims[shell[*t] as usize] > 0)
        .map(|(t, c)| {
            let k = if c[0] < c[1] && c[0] < c[2] {
                0
            } else if c[1] < c[2] {
                1
            } else {
                2
            };
            ([c[k], c[(k + 1) % 3], c[(k + 2) % 3]], t as u32)
        })
        .collect();
    same.sort_unstable();
    for w in same.windows(2).filter(|w| w[0].0 == w[1].0) {
        side[w[1].1 as usize] = 0;
    }
}

/// Turn the triangles of open shells round so that neighbours (two triangles that alone share an
/// edge) face the same way, the way most of their area faced before. Returns whether the way they
/// face can be relied on: nearly all agreed as they were, or all hang together.
fn turn(tris: &[[V3; 3]], sides: &[Side], shell: &[u32], rims: &[usize], side: &mut [i8]) -> bool {
    // (triangle, its neighbour, 1 when they face the same way as they are)
    let mut next: Vec<(u32, u32, i8)> = vec![];
    for edge in sides.chunk_by(|a, b| a.edge == b.edge) {
        if rims[shell[edge[0].triangle as usize] as usize] == 0 {
            continue;
        }
        let mut on = edge.iter().filter(|s| side[s.triangle as usize] != 0);
        if let (Some(a), Some(b), None) = (on.next(), on.next(), on.next()) {
            next.push((a.triangle, b.triangle, -a.way * b.way));
            next.push((b.triangle, a.triangle, -a.way * b.way));
        }
    }
    let against = next.iter().filter(|n| n.2 < 0).count();
    next.par_sort_unstable();
    let mut done = vec![false; tris.len()];
    let mut pieces = 0;
    for first in 0..tris.len() {
        if done[first] || side[first] == 0 || rims[shell[first] as usize] == 0 {
            continue;
        }
        pieces += 1;
        done[first] = true;
        let (mut piece, mut k, mut area) = (vec![first], 0, 0.0);
        while k < piece.len() {
            let t = piece[k];
            k += 1;
            area += f64::from(side[t]) * norm(cross(sub(tris[t][1], tris[t][0]), sub(tris[t][2], tris[t][0])));
            for &(_, u, same) in next[next.partition_point(|n| n.0 < t as u32)..].iter().take_while(|n| n.0 == t as u32) {
                let u = u as usize;
                if !done[u] {
                    done[u] = true;
                    side[u] = side[t] * same;
                    piece.push(u);
                }
            }
        }
        if area < 0.0 {
            for t in piece {
                side[t] = -side[t];
            }
        }
    }
    pieces == 1 || 100 * against <= next.len()
}

/// Turn the shells round that are wound inwards though they are no cavity: a cavity lies inside
/// another shell. A surface that is inside out as a whole is turned as a whole, cavities and all.
fn face_outwards(tris: &[[V3; 3]], shell: &[u32], rims: &[usize], side: &mut [i8]) {
    let c = Aabb::of_points(tris.iter().flatten()).centre();
    let mut volume = vec![0.0; rims.len()];
    for (t, (&s, &k)) in tris.iter().zip(side.iter().zip(shell)) {
        volume[k as usize] += f64::from(s) * dot(sub(t[0], c), cross(sub(t[1], c), sub(t[2], c)));
    }
    let of = |open: bool| -> f64 { volume.iter().zip(rims).filter(|(_, &r)| (r > 0) == open).map(|(v, _)| v).sum() };
    let (closed, open) = (of(false), of(true));
    let mut sign: Vec<i8> = rims.iter().map(|&r| if (if r > 0 { open } else { closed }) < 0.0 { -1 } else { 1 }).collect();
    let inwards: Vec<usize> = (0..rims.len()).filter(|&k| rims[k] == 0 && volume[k] * f64::from(sign[k]) < 0.0).collect();
    // (with very many of them the search for what is around each takes too long: cavities, then)
    if !inwards.is_empty() && inwards.len().saturating_mul(rims.len()) < 100_000_000 {
        let mut boxes = vec![Aabb::EMPTY; rims.len()];
        for (t, &k) in tris.iter().zip(shell) {
            for &v in t {
                boxes[k as usize].grow(v);
            }
        }
        for k in inwards {
            let b = &boxes[k];
            let around = |o: &Aabb| (0..3).all(|a| o.lo[a] <= b.lo[a] && o.hi[a] >= b.hi[a]) && o.diagonal() > b.diagonal();
            if !boxes.iter().any(around) {
                sign[k] = -sign[k];
            }
        }
    }
    for (s, &k) in side.iter_mut().zip(shell) {
        *s *= sign[k as usize];
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::search::SurfaceIndex;

    type Tris = Vec<[V3; 3]>;

    /// A box of twelve triangles that face outwards.
    fn cube(lo: V3, hi: V3) -> Tris {
        let p = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 1 { hi[a] } else { lo[a] });
        let quads = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        quads.iter().flat_map(|q| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]]).collect()
    }

    /// The thickness of plates, rods and bodies with a cavity, however they are wound; a surface with a large hole has none.
    #[test]
    fn solids_have_a_mean_thickness() {
        let of = |t: &Tris| Closed::of(t).map(|c| (c.thickness, c.area));
        let near = |got: Option<(f64, f64)>, thickness: f64, area: f64| got.is_some_and(|g| (g.0 / thickness - 1.0).abs() < 1e-9 && (g.1 / area - 1.0).abs() < 1e-9);
        let plate = cube([5.0; 3], [6.0, 7.0, 5.01]);
        let (volume, area) = (0.02, 4.0 + 0.06);
        assert!(near(of(&plate), 2.0 * volume / area, area), "{:?}", of(&plate));
        assert!(near(of(&turned(plate.clone())), 2.0 * volume / area, area));
        // two of them, one apart from the other, are as thick as one
        let other: Tris = plate.iter().map(|t| t.map(|v| [v[0], v[1], v[2] + 3.0])).collect();
        assert!(near(of(&joined(&[plate.clone(), turned(other)])), 2.0 * volume / area, 2.0 * area));
        // a housing of 1 m with walls of 0.1 mm is no thin part
        let cavity = turned(cube([1e-4; 3], [1.0 - 1e-4; 3]));
        let hollow = of(&joined(&[cube([0.0; 3], [1.0; 3]), cavity])).unwrap();
        assert!((hollow.0 - 1.0 / 3.0).abs() < 1e-3, "{hollow:?}");
        // a box without its lid closes nothing, and with a small part of its own it is still open
        let mut open = cube([0.0; 3], [1.0; 3]);
        open.truncate(10);
        assert_eq!(of(&open), None);
        assert_eq!(of(&joined(&[open, cube([3.0; 3], [3.1; 3])])), None);
        assert_eq!(of(&vec![]), None);
        // asked for what is thinner than a limit, in one group of triangles or several, it says the same
        let (one, two) = plate.split_at(5);
        let thin = |groups: &[&[[V3; 3]]], limit: f64| Closed::thinner_than(groups, limit).map(|c| (c.thickness, c.area));
        for wound in [plate.clone(), turned(plate.clone())] {
            assert!(near(thin(&[&wound], 0.01), 2.0 * volume / area, area) && thin(&[&wound], 0.0098).is_none());
        }
        assert!(near(thin(&[one, two], 0.01), 2.0 * volume / area, area) && thin(&[one], 1.0).is_none());
        // a plate with a face wound the wrong way is as thin as it was
        let mut odd = plate.clone();
        odd[0].swap(0, 1);
        assert!(near(thin(&[&odd], 0.01), 2.0 * volume / area, area) && thin(&[&odd], 0.0098).is_none());
        // the walls of the housing are thick through by themselves too
        assert!(thin(&[&joined(&[cube([0.0; 3], [1.0; 3]), turned(cube([1e-4; 3], [1.0 - 1e-4; 3]))])], 0.1).is_none());
        assert_eq!(thin(&[], 1.0), None);
    }

    fn turned(t: Tris) -> Tris {
        t.into_iter().map(|t| [t[0], t[2], t[1]]).collect()
    }

    fn joined(v: &[Tris]) -> Tris {
        v.concat()
    }

    /// The inside test against the boxes that are solid, at points a little off a grid over the
    /// surface; `[lo, hi, solid]`, the last box that holds a point decides.
    fn agrees(name: &str, tris: &Tris, boxes: &[(V3, V3, bool)]) {
        let s = SurfaceIndex::from_triangles(tris.clone(), None);
        let b = s.bounds();
        let n = 13;
        for i in 0..n * n * n {
            let k = [i % n, i / n % n, i / n / n];
            let p = [0, 1, 2].map(|a| b.lo[a] + (b.hi[a] - b.lo[a]) * (1.04 * (k[a] as f64 + 0.4137) / n as f64 - 0.02));
            let solid = boxes.iter().rev().find(|(lo, hi, _)| (0..3).all(|a| p[a] > lo[a] && p[a] < hi[a])).is_some_and(|b| b.2);
            assert_eq!(s.inside(p), solid, "{name}: {p:?}");
        }
    }

    const O: V3 = [0.0; 3];

    #[test]
    fn a_clean_surface_is_taken_as_it_is() {
        let c = cube(O, [2.0, 1.0, 1.0]);
        let s = Shells::of(&c);
        assert_eq!(s, Shells { side: vec![1; 12], open: vec![false; 12], outwards: true, open_edges: 0, copies: 0 });
        agrees("box", &c, &[(O, [2.0, 1.0, 1.0], true)]);
    }

    /// Solids of one file that overlap, touch or hold each other, and a cavity: the inside is what
    /// any solid holds and no cavity takes away.
    #[test]
    fn solids_of_one_file_make_their_union() {
        let (a, b) = ((O, [2.0, 1.0, 1.0]), ([1.3, 0.2, 0.3], [3.0, 1.4, 1.2]));
        let two = |x: (V3, V3), y: (V3, V3)| [(x.0, x.1, true), (y.0, y.1, true)];
        agrees("overlapping", &joined(&[cube(a.0, a.1), cube(b.0, b.1)]), &two(a, b));
        let c = ([2.0, 0.0, 0.0], [3.0, 1.0, 1.0]);
        agrees("touching", &joined(&[cube(a.0, a.1), cube(c.0, c.1)]), &two(a, c));
        // the same foot, so the foot's triangles are there twice, and belong there
        let d = (O, [2.0, 1.0, 2.0]);
        let foot = joined(&[cube(a.0, a.1), cube(d.0, d.1)]);
        assert_eq!(Shells::of(&foot).copies, 0);
        agrees("the same foot", &foot, &two(a, d));
        agrees("twice the same", &joined(&[cube(a.0, a.1), cube(a.0, a.1)]), &two(a, a));
        let e = ([0.5, 0.25, 0.25], [1.5, 0.75, 0.75]);
        agrees("one in the other", &joined(&[cube(a.0, a.1), cube(e.0, e.1)]), &two(a, e));
        let hollow = [(a.0, a.1, true), (e.0, e.1, false)];
        agrees("a cavity", &joined(&[cube(a.0, a.1), turned(cube(e.0, e.1))]), &hollow);
        agrees("a cavity, all inside out", &joined(&[turned(cube(a.0, a.1)), cube(e.0, e.1)]), &hollow);
    }

    /// Triangles wound the wrong way round, copied or without an area.
    #[test]
    fn faults_that_can_be_mended_are() {
        let (lo, hi) = (O, [2.0, 1.0, 1.0]);
        let good = [(lo, hi, true)];
        let c = cube(lo, hi);
        agrees("inside out", &turned(c.clone()), &good);
        let mut mixed = c.clone();
        for t in [0, 5, 6, 11] {
            mixed[t].swap(0, 1);
        }
        let s = Shells::of(&mixed);
        assert_eq!((s.open_edges, s.side.iter().filter(|&&w| w == -1).count()), (0, 4));
        agrees("mixed", &mixed, &good);
        let mut copied = c.clone();
        copied.push([c[3][1], c[3][2], c[3][0]]);
        let s = Shells::of(&copied);
        assert_eq!((s.open_edges, s.copies, s.side[12]), (0, 1, 0));
        agrees("one triangle twice", &copied, &good);
        let mut flat = c.clone();
        flat.push([[0.5, 0.5, 5.0]; 3]);
        assert_eq!(Shells::of(&flat).open_edges, 0);
        // one of two solids that overlap is inside out
        let (l2, h2) = ([1.3, 0.2, 0.3], [3.0, 1.4, 1.2]);
        agrees("one inside out", &joined(&[c, turned(cube(l2, h2))]), &[good[0], (l2, h2, true)]);
    }

    /// A box without one face is filled up to where the face was; a sheet holds nothing.
    #[test]
    fn a_surface_with_a_hole_is_closed_over_it() {
        let c = cube(O, [2.0, 1.0, 1.0]);
        for (name, gone) in [("without a face", 10..12), ("without half a face", 10..11)] {
            let mut t = c.clone();
            t.drain(gone);
            let shells = Shells::of(&t);
            assert!(shells.has_open() && shells.outwards, "{name}");
            agrees(name, &t, &[(O, [2.0, 1.0, 1.0], true)]);
            agrees(&format!("{name}, inside out"), &turned(t), &[(O, [2.0, 1.0, 1.0], true)]);
        }
        let sheet: Tris = c[..2].to_vec();
        let s = SurfaceIndex::from_triangles(sheet, None);
        assert!(!s.inside([0.0, 0.5, 0.5]) && !s.inside([1e-3, 0.5, 0.5]) && !s.inside([-1e-3, 0.5, 0.5]));
    }

    /// Faces that meet without sharing corners (a crack without a width) leave open edges, but the
    /// inside is the same.
    #[test]
    fn faces_that_do_not_share_corners_are_closed_all_the_same() {
        let (lo, hi) = (O, [2.0, 1.0, 1.0]);
        let mut t = cube(lo, hi);
        let top: Tris = t.drain(10..).collect();
        for [a, b, c] in top {
            let m = [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]));
            t.extend([[a, m, c], [m, b, c]]);
        }
        assert!(Shells::of(&t).has_open());
        agrees("cracks", &t, &[(lo, hi, true)]);
        // a solid with cracks and another over it
        let (l2, h2) = ([1.3, 0.2, 0.3], [3.0, 1.4, 1.2]);
        agrees("cracks and overlap", &joined(&[t, cube(l2, h2)]), &[(lo, hi, true), (l2, h2, true)]);
    }

    /// The winding number from grouped triangles against the sum over all of them.
    #[test]
    fn far_triangles_count_together() {
        // a ball of latitude and longitude lines without its cap
        let n = 60;
        let at = |i: usize, j: usize| {
            let (u, v) = (std::f64::consts::PI * i as f64 / n as f64, 2.0 * std::f64::consts::PI * j as f64 / n as f64);
            [u.sin() * v.cos(), u.sin() * v.sin(), u.cos()]
        };
        let t: Tris = (6..n).flat_map(|i| (0..n).flat_map(move |j| [[at(i, j), at(i + 1, j), at(i + 1, j + 1)], [at(i, j), at(i + 1, j + 1), at(i, j + 1)]])).collect();
        let s = SurfaceIndex::from_triangles(t.clone(), None);
        for k in 0..400 {
            let p = [0.61803, 0.41421, 0.73205].map(|x| 2.6 * ((k as f64 + 0.5) * x).fract() - 1.3);
            let exact: f64 = t.iter().map(|t| crate::search::solid_angle(p, t)).sum::<f64>() / (4.0 * std::f64::consts::PI);
            assert!((s.winding_number(p) - exact).abs() < 0.04, "{p:?}: {} against {exact}", s.winding_number(p));
            if (norm(p) - 1.0).abs() > 0.05 && p[2] < 0.9 {
                assert_eq!(s.inside(p), norm(p) < 1.0, "{p:?}");
            }
        }
    }
}
