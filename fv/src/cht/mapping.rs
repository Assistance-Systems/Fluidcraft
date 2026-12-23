// SPDX-License-Identifier: AGPL-3.0-or-later
//! Which faces of one boundary overlap which faces of another, and by how much: the map between
//! the fluid's wall faces and a solid's boundary faces on the surface they share.
//!
//! The fluid mesh and the solid mesh are made separately, so their faces on the shared surface
//! need not match. Each face is cut into small triangles (a fan around its centre, each fan
//! triangle split into 4ⁿ by its edge midpoints); each small triangle gives its area to the face
//! of the other side nearest to its centroid. Doing this from both sides and taking the mean,
//! every pair of faces (a, b) gets an overlap area `A_ab`; for faces that match one to one it
//! is exactly the face area. This is a sampled form of the area-weighted ("supermesh")
//! intersection used for conservative interpolation between non-matching grids (Farrell &
//! Maddison 2011, Comput. Methods Appl. Mech. Engrg. 200, 89–100).
//!
//! The two sides of an interface face each other: the normals of both point out of their own mesh.
//! [`Overlap::facing`] never pairs faces whose normals point the same way, which keeps the far side
//! of a thin wall (a pipe's outside, on the same surface of the part as its bore) from taking the
//! heat of the near one.
//!
//! The two sampled estimates are then balanced by iterative proportional fitting (alternately
//! scaling each face's pairs on one side and on the other, Deming & Stephan 1940, Ann. Math.
//! Statist. 11, 427–444) so that every face is covered by just its own area wherever the two
//! sides cover the same surface: a uniform heat flux then stays uniform across the interface.
//!
//! The coupling uses each pair once: the heat a pair carries leaves one side and enters the other
//! with the same number, so the total heat flow is conserved exactly whatever the overlap areas
//! ([`Overlap::spread`] does the same for any per-face amount).

use crate::V3;
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub};
use fluidcraft_mesh::search::{Aabb, Bvh};
use fluidcraft_mesh::snap::closest_on_triangle;
use std::collections::HashMap;

/// A boundary face as its corner points (in order).
pub type Polygon = Vec<V3>;

/// Overlap areas between the faces of side A and side B.
#[derive(Clone, Debug, Default)]
pub struct Overlap {
    /// (face of A, face of B, overlap area m²), each pair once.
    pub pairs: Vec<(usize, usize, f64)>,
    /// Area of each face of A and of B, m².
    pub area_a: Vec<f64>,
    pub area_b: Vec<f64>,
    /// Share of the area (of A and of B) that found no face on the other side within reach.
    pub unmatched_a: f64,
    pub unmatched_b: f64,
}

/// The centre (mean of the corners) and the fan triangles of a polygon.
fn fan(p: &[V3]) -> (V3, Vec<[V3; 3]>) {
    let c = scale(
        p.iter().fold([0.0; 3], |s, &q| add(s, q)),
        1.0 / p.len().max(1) as f64,
    );
    let tris = if p.len() == 3 {
        vec![[p[0], p[1], p[2]]]
    } else {
        (0..p.len())
            .map(|k| [c, p[k], p[(k + 1) % p.len()]])
            .collect()
    };
    (c, tris)
}

fn tri_area(t: &[V3; 3]) -> f64 {
    0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))
}

/// Faces whose unit normals have a larger product than this look the same way: they lie on the two
/// sides of a wall, not on the two sides of one surface.
const SAME_WAY: f64 = 0.5;

/// The unit normal of a polygon.
fn normal(p: &[V3]) -> V3 {
    let n = fan(p).1.iter().fold([0.0; 3], |s, t| add(s, cross(sub(t[1], t[0]), sub(t[2], t[0]))));
    scale(n, 1.0 / norm(n).max(1e-300))
}

/// Area of a polygon (the sum of its fan triangles).
pub fn polygon_area(p: &[V3]) -> f64 {
    fan(p).1.iter().map(tri_area).sum()
}

/// The 4^`level` sub-triangles of `t`, as (centroid, area).
fn samples(t: &[V3; 3], level: u32, out: &mut Vec<(V3, f64)>) {
    if level == 0 {
        out.push((scale(add(add(t[0], t[1]), t[2]), 1.0 / 3.0), tri_area(t)));
        return;
    }
    let m = |a: V3, b: V3| scale(add(a, b), 0.5);
    let (a, b, c) = (t[0], t[1], t[2]);
    let (ab, bc, ca) = (m(a, b), m(b, c), m(c, a));
    for s in [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]] {
        samples(&s, level - 1, out);
    }
}

/// Nearest-face search over one side's faces.
struct Nearest {
    tris: Vec<([V3; 3], usize)>,
    bvh: Bvh,
    /// The faces' unit normals, when only faces that look the other way are found.
    normals: Option<Vec<V3>>,
}

impl Nearest {
    fn new(faces: &[Polygon], facing: bool) -> Nearest {
        let tris: Vec<([V3; 3], usize)> = faces
            .iter()
            .enumerate()
            .flat_map(|(i, p)| fan(p).1.into_iter().map(move |t| (t, i)))
            .collect();
        let bvh = Bvh::new(
            tris.iter()
                .map(|(t, _)| Aabb::of_points(t.iter()))
                .collect(),
        );
        Nearest {
            tris,
            bvh,
            normals: facing.then(|| faces.iter().map(|p| normal(p)).collect()),
        }
    }

    /// The face nearest to `p`, a point of a face with unit normal `n`, within `reach`, if any.
    fn find(&self, p: V3, n: V3, start: f64, reach: f64) -> Option<usize> {
        let mut r = start.min(reach);
        loop {
            let mut best = (f64::INFINITY, usize::MAX);
            self.bvh.query_box(&Aabb { lo: p, hi: p }.inflate(r), |k| {
                if self.normals.as_ref().is_some_and(|m| dot(n, m[self.tris[k].1]) > SAME_WAY) {
                    return;
                }
                let d = norm(sub(closest_on_triangle(p, &self.tris[k].0), p));
                if d < best.0 {
                    best = (d, self.tris[k].1);
                }
            });
            if best.0 <= r {
                return Some(best.1);
            }
            if r >= reach {
                return None;
            }
            r = (2.0 * r).min(reach);
        }
    }
}

/// Typical face size: the square root of the median face area.
fn typical_size(areas: &[f64]) -> f64 {
    let mut a: Vec<f64> = areas.iter().copied().filter(|x| *x > 0.0).collect();
    if a.is_empty() {
        return 0.0;
    }
    a.sort_by(f64::total_cmp);
    a[a.len() / 2].sqrt()
}

/// Sample every face of `from` and give each sample's area to the nearest face of `to`.
/// Returns the areas by (face of `from`, face of `to`) and the unmatched area.
fn one_way(
    from: &[Polygon],
    to: &Nearest,
    level: u32,
    start: f64,
    reach: f64,
) -> (HashMap<(usize, usize), f64>, f64) {
    use rayon::prelude::*;
    let per_face: Vec<(Vec<(usize, f64)>, f64)> = from
        .par_iter()
        .map(|p| {
            let mut s = vec![];
            for t in fan(p).1 {
                samples(&t, level, &mut s);
            }
            let n = normal(p);
            let mut got: Vec<(usize, f64)> = vec![];
            let mut lost = 0.0;
            for (x, a) in s {
                match to.find(x, n, start, reach) {
                    Some(j) => match got.iter_mut().find(|(k, _)| *k == j) {
                        Some(e) => e.1 += a,
                        None => got.push((j, a)),
                    },
                    None => lost += a,
                }
            }
            (got, lost)
        })
        .collect();
    let mut m = HashMap::new();
    let mut lost = 0.0;
    for (i, (got, l)) in per_face.into_iter().enumerate() {
        lost += l;
        for (j, a) in got {
            *m.entry((i, j)).or_insert(0.0) += a;
        }
    }
    (m, lost)
}

/// Scale the overlap areas so that the pairs of each face of A add up to `want_a` and those
/// of each face of B to `want_b` (iterative proportional fitting). When the two sides cover
/// different areas (two discretisations of a curved surface) both cannot hold; the last scaling
/// is the one of side A, the fluid's.
fn balance(pairs: &mut [(usize, usize, f64)], want_a: &[f64], want_b: &[f64]) {
    let sums = |pairs: &[(usize, usize, f64)], side_a: bool, n: usize| {
        let mut v = vec![0.0; n];
        for p in pairs {
            v[if side_a { p.0 } else { p.1 }] += p.2;
        }
        v
    };
    // (slivers that neither side's samples saw can leave the two sets of totals out of reach
    // of each other: the scaling then creeps, and a part in a million is close enough)
    for _ in 0..500 {
        let col = sums(pairs, false, want_b.len());
        for p in pairs.iter_mut() {
            if col[p.1] > 0.0 {
                p.2 *= want_b[p.1] / col[p.1];
            }
        }
        let row = sums(pairs, true, want_a.len());
        let mut worst: f64 = 0.0;
        for p in pairs.iter_mut() {
            if row[p.0] > 0.0 {
                let f = want_a[p.0] / row[p.0];
                worst = worst.max((f - 1.0).abs());
                p.2 *= f;
            }
        }
        if worst < 1e-12 {
            break;
        }
    }
}

impl Overlap {
    /// The overlap of faces `a` and `b` lying on one surface. Faces farther apart than `gap`
    /// (m) plus their size never pair.
    pub fn build(a: &[Polygon], b: &[Polygon], gap: f64) -> Overlap {
        Overlap::of(a, b, gap, false)
    }

    /// The same for faces of two meshes that meet: those whose normals point the same way (out of
    /// their own mesh) lie on the two sides of a wall and are no pair, however close.
    pub fn facing(a: &[Polygon], b: &[Polygon], gap: f64) -> Overlap {
        Overlap::of(a, b, gap, true)
    }

    fn of(a: &[Polygon], b: &[Polygon], gap: f64, facing: bool) -> Overlap {
        let area_a: Vec<f64> = a.iter().map(|p| polygon_area(p)).collect();
        let area_b: Vec<f64> = b.iter().map(|p| polygon_area(p)).collect();
        if a.is_empty() || b.is_empty() {
            let total = |v: &[f64]| if v.is_empty() { 0.0 } else { 1.0 };
            return Overlap {
                pairs: vec![],
                unmatched_a: total(&area_a),
                unmatched_b: total(&area_b),
                area_a,
                area_b,
            };
        }
        let (ha, hb) = (typical_size(&area_a), typical_size(&area_b));
        let level = |own: f64, other: f64| {
            ((own / other.max(1e-300)).log2().ceil().max(0.0) as u32 + 1).min(4)
        };
        let reach = gap.max(0.0) + 2.0 * (ha + hb);
        let (na, nb) = (Nearest::new(a, facing), Nearest::new(b, facing));
        let (ab, lost_a) = one_way(a, &nb, level(ha, hb), 0.25 * hb.max(1e-12), reach);
        let (ba, lost_b) = one_way(b, &na, level(hb, ha), 0.25 * ha.max(1e-12), reach);
        // the area of each face that found a face on the other side
        let (mut want_a, mut want_b) = (vec![0.0; a.len()], vec![0.0; b.len()]);
        for (&(i, _), x) in &ab {
            want_a[i] += x;
        }
        for (&(j, _), x) in &ba {
            want_b[j] += x;
        }
        let mut sum: HashMap<(usize, usize), f64> = HashMap::new();
        for ((i, j), x) in ab {
            *sum.entry((i, j)).or_insert(0.0) += 0.5 * x;
        }
        for ((j, i), x) in ba {
            *sum.entry((i, j)).or_insert(0.0) += 0.5 * x;
        }
        let mut pairs: Vec<(usize, usize, f64)> =
            sum.into_iter().map(|((i, j), x)| (i, j, x)).collect();
        pairs.sort_by_key(|p| (p.0, p.1));
        balance(&mut pairs, &want_a, &want_b);
        let total = |v: &[f64]| v.iter().sum::<f64>().max(1e-300);
        Overlap {
            pairs,
            unmatched_a: lost_a / total(&area_a),
            unmatched_b: lost_b / total(&area_b),
            area_a,
            area_b,
        }
    }

    /// Overlap area of each face of A with all of B.
    pub fn covered_a(&self) -> Vec<f64> {
        let mut v = vec![0.0; self.area_a.len()];
        for &(i, _, x) in &self.pairs {
            v[i] += x;
        }
        v
    }

    /// Overlap area of each face of B with all of A.
    pub fn covered_b(&self) -> Vec<f64> {
        let mut v = vec![0.0; self.area_b.len()];
        for &(_, j, x) in &self.pairs {
            v[j] += x;
        }
        v
    }

    /// Spread an amount per face of A (a heat flow, W) over the faces of B in proportion to the
    /// overlap areas. The total is kept exactly (faces of A that overlap nothing keep theirs,
    /// which the second value returns).
    pub fn spread(&self, per_a: &[f64]) -> (Vec<f64>, f64) {
        let cover = self.covered_a();
        let mut out = vec![0.0; self.area_b.len()];
        let mut kept = 0.0;
        for &(i, j, x) in &self.pairs {
            out[j] += per_a[i] * x / cover[i];
        }
        for (i, c) in cover.iter().enumerate() {
            if *c <= 0.0 {
                kept += per_a[i];
            }
        }
        (out, kept)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rectangle [x0, x1] × [y0, y1] at z = 0 cut into nx × ny quads.
    fn grid(nx: usize, ny: usize, x: (f64, f64), y: (f64, f64)) -> Vec<Polygon> {
        let mut v = vec![];
        for j in 0..ny {
            for i in 0..nx {
                let xa = x.0 + (x.1 - x.0) * i as f64 / nx as f64;
                let xb = x.0 + (x.1 - x.0) * (i + 1) as f64 / nx as f64;
                let ya = y.0 + (y.1 - y.0) * j as f64 / ny as f64;
                let yb = y.0 + (y.1 - y.0) * (j + 1) as f64 / ny as f64;
                v.push(vec![
                    [xa, ya, 0.0],
                    [xb, ya, 0.0],
                    [xb, yb, 0.0],
                    [xa, yb, 0.0],
                ]);
            }
        }
        v
    }

    #[test]
    fn matching_faces_pair_one_to_one() {
        let a = grid(4, 3, (0.0, 1.0), (0.0, 0.6));
        let o = Overlap::build(&a, &a, 1e-9);
        assert_eq!(o.pairs.len(), 12);
        for &(i, j, x) in &o.pairs {
            assert_eq!(i, j);
            assert!((x - o.area_a[i]).abs() < 1e-14);
        }
    }

    #[test]
    fn mapping_between_non_matching_faces_conserves_the_heat_flow() {
        // 7 × 5 faces against 4 × 9 on the same plate
        let a = grid(7, 5, (0.0, 1.0), (0.0, 0.5));
        let b = grid(4, 9, (0.0, 1.0), (0.0, 0.5));
        let o = Overlap::build(&a, &b, 1e-9);
        assert!(o.unmatched_a == 0.0 && o.unmatched_b == 0.0);
        // the overlap areas add up to the plate, cover every face by just its own area and come
        // close to the exact intersections
        let total: f64 = o.pairs.iter().map(|p| p.2).sum();
        assert!((total - 0.5).abs() < 1e-12, "{total}");
        for (c, ar) in o.covered_a().iter().zip(&o.area_a) {
            assert!((c - ar).abs() < 1e-12 * ar, "{c} against {ar}");
        }
        for (c, ar) in o.covered_b().iter().zip(&o.area_b) {
            assert!((c - ar).abs() < 1e-6 * ar, "{c} against {ar}");
        }
        let rect = |p: &Polygon| (p[0][0], p[2][0], p[0][1], p[2][1]);
        for &(i, j, x) in &o.pairs {
            let (ra, rb) = (rect(&a[i]), rect(&b[j]));
            let w = (ra.1.min(rb.1) - ra.0.max(rb.0)).max(0.0);
            let h = (ra.3.min(rb.3) - ra.2.max(rb.2)).max(0.0);
            assert!(
                (x - w * h).abs() < 0.2 * o.area_a[i].min(o.area_b[j]),
                "pair {i} {j}: {x} against {}",
                w * h
            );
        }
        // a heat flow of 3 W/m² + x varies across the plate: spread from A to B, the total is kept to round-off
        let q: Vec<f64> = a
            .iter()
            .zip(&o.area_a)
            .map(|(p, ar)| (3.0 + fan(p).0[0]) * ar)
            .collect();
        let (on_b, kept) = o.spread(&q);
        let (sa, sb): (f64, f64) = (q.iter().sum(), on_b.iter().sum());
        assert_eq!(kept, 0.0);
        assert!((sa - sb).abs() < 1e-14 * sa.abs(), "{sa} against {sb}");
        // and back
        let back = Overlap::build(&b, &a, 1e-9).spread(&on_b).0;
        assert!((back.iter().sum::<f64>() - sa).abs() < 1e-13 * sa.abs());
    }

    #[test]
    fn the_far_side_of_a_thin_wall_is_no_pair() {
        // a plate 1 mm thick between z = −1 mm and 0, its faces 0.1 m wide, against a fluid above it
        let turned = |z: f64| grid(10, 10, (0.0, 1.0), (0.0, 1.0)).into_iter().map(move |p| p.into_iter().rev().map(|x| [x[0], x[1], z]).collect::<Polygon>());
        let fluid: Vec<Polygon> = turned(0.0).collect();
        let near = grid(8, 8, (0.0, 1.0), (0.0, 1.0));
        let plate: Vec<Polygon> = near.iter().cloned().chain(turned(-1e-3)).collect();
        let o = Overlap::facing(&fluid, &plate, 0.0);
        assert!(o.pairs.iter().all(|p| p.1 < near.len()), "a face of the far side takes heat");
        assert!(o.unmatched_a == 0.0 && (o.unmatched_b - 0.5).abs() < 1e-12, "{} {}", o.unmatched_a, o.unmatched_b);
        assert!((o.pairs.iter().map(|p| p.2).sum::<f64>() - 1.0).abs() < 1e-12);
        // without looking at which way they face, the far side would take some of it
        assert!(Overlap::build(&fluid, &plate, 0.0).unmatched_b < 0.1);
    }

    #[test]
    fn faces_out_of_reach_stay_unmatched() {
        let a = grid(2, 2, (0.0, 1.0), (0.0, 1.0));
        let b = grid(2, 2, (5.0, 6.0), (0.0, 1.0));
        let o = Overlap::build(&a, &b, 0.0);
        assert!(o.pairs.is_empty());
        assert!((o.unmatched_a - 1.0).abs() < 1e-12);
    }
}
