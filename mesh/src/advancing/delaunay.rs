// SPDX-License-Identifier: AGPL-3.0-or-later
//! Delaunay tetrahedralisation of points in a box, one point at a time.
//!
//! Method: A. Bowyer, "Computing Dirichlet tessellations", and D. F. Watson, "Computing the
//! n-dimensional Delaunay tessellation with application to Voronoi polytopes", both The Computer
//! Journal 24(2), 1981: the tetrahedra whose circumscribed sphere holds the new point go, and the
//! hole they leave is joined to it. The two tests it rests on (which side of a plane, inside which
//! sphere) are exact (J. R. Shewchuk, "Adaptive precision floating-point arithmetic and fast
//! robust geometric predicates", 1997), so points in one plane or on one sphere, of which a
//! lattice has nothing but, need no special care: the hole is always star-shaped.
//!
//! The outside of the hull is covered with tetrahedra that have the point at infinity
//! ([`GHOST`]) as a corner, so that a point on the hull is like any other.

use crate::V3;
use robust::{insphere, orient3d, Coord3D};
use std::collections::HashMap;

/// The point at infinity.
pub const GHOST: u32 = u32::MAX;
const NONE: u32 = u32::MAX;

fn c(p: V3) -> Coord3D<f64> {
    Coord3D { x: p[0], y: p[1], z: p[2] }
}

/// Above zero when `d` is on the side of the plane `a`, `b`, `c` its normal (right-hand rule)
/// points to; exact in its sign.
pub fn side(a: V3, b: V3, cc: V3, d: V3) -> f64 {
    -orient3d(c(a), c(b), c(cc), c(d))
}

/// The faces of a tetrahedron, each opposite the corner of its number and seen anticlockwise from
/// outside when the tetrahedron has a positive volume.
pub const FACES: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

pub struct Delaunay {
    pub x: Vec<V3>,
    /// The corners: `side(v0, v1, v2, v3) > 0`. A tetrahedron outside the hull has one [`GHOST`].
    pub v: Vec<[u32; 4]>,
    /// The neighbour across the face opposite each corner.
    pub n: Vec<[u32; 4]>,
    pub alive: Vec<bool>,
    free: Vec<u32>,
    last: u32,
    seed: u64,
    mark: Vec<u32>,
    stamp: u32,
}

impl Delaunay {
    /// The box `lo`..`hi`: its eight corners are the first eight points. Every later point must lie
    /// in it.
    pub fn new(lo: V3, hi: V3) -> Delaunay {
        let x: Vec<V3> = (0..8).map(|i| [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] })).collect();
        let mut d = Delaunay { x: vec![x[0], x[1], x[2], x[4]], v: vec![], n: vec![], alive: vec![], free: vec![], last: 0, seed: 0x9e37_79b9_7f4a_7c15, mark: vec![], stamp: 0 };
        // the first tetrahedron and the four behind its faces; the corners 3, 5, 6 and 7 follow
        let t = [0u32, 1, 2, 3];
        debug_assert!(side(d.x[0], d.x[1], d.x[2], d.x[3]) > 0.0);
        d.v.push(t);
        d.n.push([NONE; 4]);
        for f in FACES {
            // the point at infinity is on the side the face's normal points to
            d.v.push([t[f[0]], t[f[1]], t[f[2]], GHOST]);
            d.n.push([NONE; 4]);
        }
        d.alive = vec![true; 5];
        d.mark = vec![0; 5];
        let mut open: HashMap<[u32; 3], (u32, usize)> = HashMap::new();
        for t in 0..5u32 {
            d.join(t, 0..4, &mut open);
        }
        for i in [3, 5, 6, 7] {
            d.insert(x[i]);
        }
        d
    }

    fn face(&self, t: u32, i: usize) -> [u32; 3] {
        let v = self.v[t as usize];
        FACES[i].map(|k| v[k])
    }

    fn join(&mut self, t: u32, faces: impl Iterator<Item = usize>, open: &mut HashMap<[u32; 3], (u32, usize)>) {
        for i in faces {
            let mut k = self.face(t, i);
            k.sort_unstable();
            if let Some((u, j)) = open.remove(&k) {
                self.n[t as usize][i] = u;
                self.n[u as usize][j] = t;
            } else {
                open.insert(k, (t, i));
            }
        }
    }

    pub fn ghost(&self, t: u32) -> bool {
        self.v[t as usize].contains(&GHOST)
    }

    /// Is `p` strictly inside the circumscribed sphere of `t` (for one outside the hull: beyond its
    /// face, or on the face's plane and inside its circle)?
    fn conflict(&self, t: u32, p: V3) -> bool {
        let v = self.v[t as usize];
        let at = |i: usize| self.x[v[i] as usize];
        if let Some(g) = v.iter().position(|&q| q == GHOST) {
            let f = FACES[g].map(at);
            // the face seen from the point at infinity: outwards is away from it
            let s = side(f[0], f[1], f[2], p);
            return if s == 0.0 { self.conflict(self.n[t as usize][g], p) } else { s < 0.0 };
        }
        insphere(c(at(0)), c(at(2)), c(at(1)), c(at(3)), c(p)) > 0.0
    }

    fn random(&mut self) -> usize {
        self.seed ^= self.seed << 13;
        self.seed ^= self.seed >> 7;
        self.seed ^= self.seed << 17;
        (self.seed >> 33) as usize
    }

    /// The tetrahedron `p` lies in, or one outside the hull it is on.
    fn locate(&mut self, p: V3) -> u32 {
        let mut t = self.last;
        if self.ghost(t) {
            let g = self.v[t as usize].iter().position(|&q| q == GHOST).unwrap_or(0);
            t = self.n[t as usize][g];
        }
        'walk: loop {
            if self.ghost(t) {
                return t;
            }
            let from = self.random();
            for k in 0..4 {
                let i = (from + k) % 4;
                let f = self.face(t, i).map(|q| self.x[q as usize]);
                if side(f[0], f[1], f[2], p) > 0.0 {
                    t = self.n[t as usize][i];
                    continue 'walk;
                }
            }
            return t;
        }
    }

    /// Put in a point and return its number; the number of the point already there when there is one.
    pub fn insert(&mut self, p: V3) -> u32 {
        let t0 = self.locate(p);
        if let Some(&q) = self.v[t0 as usize].iter().find(|&&q| q != GHOST && self.x[q as usize] == p) {
            return q;
        }
        let id = self.x.len() as u32;
        self.x.push(p);
        self.stamp += 1;
        let stamp = self.stamp;
        let mut hole = vec![t0];
        self.mark[t0 as usize] = stamp;
        let mut rim: Vec<([u32; 3], u32, usize)> = vec![];
        let mut k = 0;
        while k < hole.len() {
            let t = hole[k];
            k += 1;
            for i in 0..4 {
                let u = self.n[t as usize][i];
                if self.mark[u as usize] == stamp {
                    continue;
                }
                if self.conflict(u, p) {
                    self.mark[u as usize] = stamp;
                    hole.push(u);
                } else {
                    let j = self.n[u as usize].iter().position(|&w| w == t).unwrap_or(0);
                    rim.push((self.face(t, i), u, j));
                }
            }
        }
        for &t in &hole {
            self.alive[t as usize] = false;
        }
        self.free.extend(hole);
        let mut open: HashMap<[u32; 2], (u32, usize)> = HashMap::with_capacity(2 * rim.len());
        for (f, u, j) in rim {
            // the face is seen anticlockwise from outside the hole: turned, the point is above it
            let v = [f[0], f[2], f[1], id];
            let t = match self.free.pop() {
                Some(t) => {
                    self.v[t as usize] = v;
                    self.alive[t as usize] = true;
                    t
                }
                None => {
                    self.v.push(v);
                    self.n.push([NONE; 4]);
                    self.alive.push(true);
                    self.mark.push(0);
                    self.v.len() as u32 - 1
                }
            };
            self.mark[t as usize] = 0;
            self.n[t as usize][3] = u;
            self.n[u as usize][j] = t;
            for i in 0..3 {
                let (a, b) = (v[(i + 1) % 3], v[(i + 2) % 3]);
                let e = [a.min(b), a.max(b)];
                if let Some((w, k)) = open.remove(&e) {
                    self.n[t as usize][i] = w;
                    self.n[w as usize][k] = t;
                } else {
                    open.insert(e, (t, i));
                }
            }
            self.last = t;
        }
        id
    }

    /// Put in many points, in an order that keeps each near the one before it, and return their
    /// numbers in the order they came.
    pub fn insert_all(&mut self, pts: &[V3], mut stop: impl FnMut(usize) -> bool) -> Option<Vec<u32>> {
        let order = spatial_order(pts);
        let mut ids = vec![0; pts.len()];
        for (k, &i) in order.iter().enumerate() {
            if k % 4096 == 0 && stop(k) {
                return None;
            }
            ids[i] = self.insert(pts[i]);
        }
        Some(ids)
    }

    /// The tetrahedra inside the hull.
    pub fn real(&self) -> impl Iterator<Item = u32> + '_ {
        (0..self.v.len() as u32).filter(|&t| self.alive[t as usize] && !self.ghost(t))
    }
}

/// Rounds of growing size, drawn by chance, each along a space-filling curve (N. Amenta, S. Choi,
/// G. Rote, "Incremental constructions con BRIO", 2003).
fn spatial_order(pts: &[V3]) -> Vec<usize> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in pts {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let size = (0..3).map(|a| hi[a] - lo[a]).fold(1e-300, f64::max);
    let spread = |v: u64| -> u64 { (0..21).fold(0, |s, b| s | (v >> b & 1) << (3 * b)) };
    let mut keyed: Vec<(u32, u64, usize)> = pts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let h = (i as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            let h = (h ^ h >> 29).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            // half of the points in the last round, a quarter in the one before, ...
            let round = 40 - ((h ^ h >> 32).trailing_zeros()).min(14);
            let q = [0, 1, 2].map(|a| (((p[a] - lo[a]) / size) * 2_097_151.0) as u64);
            (round, spread(q[0]) | spread(q[1]) << 1 | spread(q[2]) << 2, i)
        })
        .collect();
    keyed.sort_unstable();
    keyed.into_iter().map(|k| k.2).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{cross, dot, sub};

    fn check(d: &Delaunay, volume: f64) {
        let mut sum = 0.0;
        for t in d.real() {
            let v = d.v[t as usize].map(|q| d.x[q as usize]);
            assert!(side(v[0], v[1], v[2], v[3]) > 0.0);
            sum += dot(cross(sub(v[1], v[0]), sub(v[2], v[0])), sub(v[3], v[0])) / 6.0;
            for i in 0..4 {
                let u = d.n[t as usize][i];
                assert!(d.alive[u as usize] && d.n[u as usize].contains(&t));
                if let Some(q) = d.v[u as usize].iter().find(|q| **q != GHOST && !d.v[t as usize].contains(q)) {
                    assert!(!d.conflict(t, d.x[*q as usize]), "not Delaunay");
                }
            }
        }
        assert!((sum - volume).abs() < 1e-9 * volume, "{sum}");
    }

    #[test]
    fn a_regular_grid_of_points_fills_the_box_whatever_its_ties() {
        let mut d = Delaunay::new([0.0; 3], [4.0, 3.0, 2.0]);
        check(&d, 24.0);
        let pts: Vec<V3> = (0..5 * 4 * 3).map(|i| [(i % 5) as f64, (i / 5 % 4) as f64, (i / 20) as f64]).collect();
        let ids = d.insert_all(&pts, |_| false).unwrap();
        assert_eq!(d.x.len(), 60, "the corners were there already");
        assert!(pts.iter().zip(&ids).all(|(p, &i)| d.x[i as usize] == *p));
        check(&d, 24.0);
    }

    #[test]
    fn scattered_points_are_delaunay() {
        let mut d = Delaunay::new([0.0; 3], [1.0; 3]);
        let mut s = 1u64;
        let mut r = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut pts: Vec<V3> = (0..2000).map(|_| [r(), r(), r()]).collect();
        // and some exactly on a side of the box
        pts.extend((0..200).map(|_| [r(), r(), 0.0]));
        d.insert_all(&pts, |_| false).unwrap();
        check(&d, 1.0);
    }
}
