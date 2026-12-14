// SPDX-License-Identifier: AGPL-3.0-or-later
//! Closed triangle surfaces from implicit shapes: a signed distance function (negative inside)
//! is sampled on a regular grid and its zero level set is cut out cell by cell with marching
//! tetrahedra (each grid cube split into six tetrahedra around its main diagonal). The surface
//! is watertight, because every edge of the grid is cut at one point whichever cell cuts it.
//!
//! Primitives and the smooth union of [`Sdf`] build organic shapes for tests and demos (a
//! reindeer, a sleigh) without a CAD file.

use crate::geom::{cross, dot, norm, sub, V3};
use rayon::prelude::*;

/// Triangulate the zero level set of `sdf` (negative inside) over the box `min`–`max` with grid
/// spacing `h`. The triangles face outwards (right-hand rule). The shape must lie inside the box.
pub fn triangulate(sdf: &(dyn Fn(V3) -> f64 + Sync), min: V3, max: V3, h: f64) -> Vec<[V3; 3]> {
    let n: [usize; 3] = std::array::from_fn(|a| (((max[a] - min[a]) / h).ceil() as usize).max(1));
    let (nx, ny, nz) = (n[0] + 1, n[1] + 1, n[2] + 1);
    let point = |i: usize, j: usize, k: usize| [min[0] + i as f64 * h, min[1] + j as f64 * h, min[2] + k as f64 * h];
    let values: Vec<f64> = (0..nx * ny * nz)
        .into_par_iter()
        .map(|id| {
            let (i, j, k) = (id % nx, (id / nx) % ny, id / (nx * ny));
            let v = sdf(point(i, j, k));
            // a grid point exactly on the surface counts as outside, so no cut lands on a corner
            if v == 0.0 {
                1e-12 * h
            } else {
                v
            }
        })
        .collect();
    let id = |i: usize, j: usize, k: usize| i + nx * (j + ny * k);
    // cube corners in the usual order: bit 0 = x, bit 1 = y, bit 2 = z
    const CORNER: [[usize; 3]; 8] = [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [1, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [0, 1, 1],
        [1, 1, 1],
    ];
    // six tetrahedra around the diagonal from corner 0 to corner 7
    const TETS: [[usize; 4]; 6] = [
        [0, 1, 3, 7],
        [0, 3, 2, 7],
        [0, 2, 6, 7],
        [0, 6, 4, 7],
        [0, 4, 5, 7],
        [0, 5, 1, 7],
    ];
    (0..n[0] * n[1] * n[2])
        .into_par_iter()
        .flat_map_iter(|c| {
            let (i, j, k) = (c % n[0], (c / n[0]) % n[1], c / (n[0] * n[1]));
            let ids: [usize; 8] = std::array::from_fn(|q| id(i + CORNER[q][0], j + CORNER[q][1], k + CORNER[q][2]));
            let mut out = Vec::new();
            let any_in = ids.iter().any(|&g| values[g] < 0.0);
            let any_out = ids.iter().any(|&g| values[g] > 0.0);
            if !(any_in && any_out) {
                return out;
            }
            let pos = |g: usize| {
                let (a, b, cz) = (g % nx, (g / nx) % ny, g / (nx * ny));
                point(a, b, cz)
            };
            // the cut on the edge between grid points a and b, the same from every cell
            let cut = |a: usize, b: usize| -> V3 {
                let (a, b) = if a < b { (a, b) } else { (b, a) };
                let (va, vb) = (values[a], values[b]);
                let t = va / (va - vb);
                let (pa, pb) = (pos(a), pos(b));
                [
                    pa[0] + t * (pb[0] - pa[0]),
                    pa[1] + t * (pb[1] - pa[1]),
                    pa[2] + t * (pb[2] - pa[2]),
                ]
            };
            for t in TETS {
                let g = t.map(|q| ids[q]);
                let inside: Vec<usize> = (0..4).filter(|&q| values[g[q]] < 0.0).collect();
                let outside: Vec<usize> = (0..4).filter(|&q| values[g[q]] > 0.0).collect();
                let tris: Vec<[V3; 3]> = match inside.len() {
                    1 | 3 => {
                        let (lone, others) = if inside.len() == 1 {
                            (inside[0], &outside)
                        } else {
                            (outside[0], &inside)
                        };
                        vec![[
                            cut(g[lone], g[others[0]]),
                            cut(g[lone], g[others[1]]),
                            cut(g[lone], g[others[2]]),
                        ]]
                    }
                    2 => {
                        let (a, b) = (inside[0], inside[1]);
                        let (c2, d) = (outside[0], outside[1]);
                        let (p0, p1, p2, p3) = (cut(g[a], g[c2]), cut(g[a], g[d]), cut(g[b], g[d]), cut(g[b], g[c2]));
                        vec![[p0, p1, p2], [p0, p2, p3]]
                    }
                    _ => vec![],
                };
                // face away from the inside corners
                let cin = centroid(inside.iter().map(|&q| pos(g[q])));
                let cout = centroid(outside.iter().map(|&q| pos(g[q])));
                let out_dir = sub(cout, cin);
                for tri in tris {
                    let nrm = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0]));
                    if norm(nrm) <= 1e-14 * h * h {
                        continue;
                    }
                    out.push(if dot(nrm, out_dir) >= 0.0 {
                        tri
                    } else {
                        [tri[0], tri[2], tri[1]]
                    });
                }
            }
            out
        })
        .collect()
}

fn centroid(points: impl Iterator<Item = V3>) -> V3 {
    let mut s = [0.0; 3];
    let mut n = 0.0;
    for p in points {
        for a in 0..3 {
            s[a] += p[a];
        }
        n += 1.0;
    }
    [s[0] / n, s[1] / n, s[2] / n]
}

/// Signed distance functions of simple shapes (negative inside), and ways to combine them.
pub mod sdf {
    use crate::geom::{dot, norm, sub, V3};

    pub fn sphere(p: V3, centre: V3, r: f64) -> f64 {
        norm(sub(p, centre)) - r
    }

    /// An ellipsoid with semi-axes `r` along x, y and z (an approximate distance, exact on the
    /// axes; good enough for a level set).
    pub fn ellipsoid(p: V3, centre: V3, r: V3) -> f64 {
        let q = sub(p, centre);
        let k0 = norm([q[0] / r[0], q[1] / r[1], q[2] / r[2]]);
        let k1 = norm([q[0] / (r[0] * r[0]), q[1] / (r[1] * r[1]), q[2] / (r[2] * r[2])]);
        if k1 == 0.0 {
            -r[0].min(r[1]).min(r[2])
        } else {
            k0 * (k0 - 1.0) / k1
        }
    }

    /// A cylinder with round ends (a capsule) from `a` to `b` with radius `r`.
    pub fn capsule(p: V3, a: V3, b: V3, r: f64) -> f64 {
        capsule2(p, a, b, r, r)
    }

    /// A capsule whose radius goes from `ra` at `a` to `rb` at `b` (approximate distance).
    pub fn capsule2(p: V3, a: V3, b: V3, ra: f64, rb: f64) -> f64 {
        let ab = sub(b, a);
        let t = (dot(sub(p, a), ab) / dot(ab, ab)).clamp(0.0, 1.0);
        let c = [a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]];
        norm(sub(p, c)) - (ra + t * (rb - ra))
    }

    /// A box with half-sizes `half` and edges rounded by `r`.
    pub fn round_box(p: V3, centre: V3, half: V3, r: f64) -> f64 {
        let q = sub(p, centre);
        let d = [
            q[0].abs() - half[0] + r,
            q[1].abs() - half[1] + r,
            q[2].abs() - half[2] + r,
        ];
        let outside = norm([d[0].max(0.0), d[1].max(0.0), d[2].max(0.0)]);
        outside + d[0].max(d[1]).max(d[2]).min(0.0) - r
    }

    /// Smooth union of two shapes, blended over the distance `k` (polynomial smooth minimum).
    pub fn smooth_union(a: f64, b: f64, k: f64) -> f64 {
        if k <= 0.0 {
            return a.min(b);
        }
        let h = (0.5 + 0.5 * (b - a) / k).clamp(0.0, 1.0);
        b + (a - b) * h - k * h * (1.0 - h)
    }

    /// Shape `a` with shape `b` cut away.
    pub fn subtract(a: f64, b: f64) -> f64 {
        a.max(-b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn volume(tris: &[[V3; 3]]) -> f64 {
        tris.iter().map(|t| dot(t[0], cross(t[1], t[2])) / 6.0).sum()
    }

    #[test]
    fn a_sphere_is_closed_and_has_the_right_volume() {
        let r = 1.0;
        let tris = triangulate(&|p| sdf::sphere(p, [0.1, -0.2, 0.3], r), [-1.5; 3], [1.5; 3], 0.05);
        let v = volume(&tris);
        let exact = 4.0 / 3.0 * std::f64::consts::PI * r * r * r;
        assert!((v / exact - 1.0).abs() < 2e-3, "{v} vs {exact}");
        // watertight: every edge is used once in each direction
        let mut edges = std::collections::HashMap::new();
        let key = |p: V3| p.map(|x| (x * 1e9).round() as i64);
        for t in &tris {
            for e in 0..3 {
                *edges.entry((key(t[e]), key(t[(e + 1) % 3]))).or_insert(0i32) += 1;
            }
        }
        for ((a, b), n) in &edges {
            assert_eq!(edges.get(&(*b, *a)), Some(n), "open edge");
        }
    }

    #[test]
    fn smooth_union_joins_two_spheres() {
        let f = |p: V3| {
            sdf::smooth_union(
                sdf::sphere(p, [-0.6, 0.0, 0.0], 0.5),
                sdf::sphere(p, [0.6, 0.0, 0.0], 0.5),
                0.5,
            )
        };
        assert!(f([0.0, 0.0, 0.0]) < 0.0, "the blend fills the neck");
        let tris = triangulate(&f, [-1.3, -0.7, -0.7], [1.3, 0.7, 0.7], 0.04);
        assert!(volume(&tris) > 2.0 * 4.0 / 3.0 * std::f64::consts::PI * 0.125);
        assert!((sdf::capsule([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], 0.5) - 0.5).abs() < 1e-12);
        assert!((sdf::round_box([2.0, 0.0, 0.0], [0.0; 3], [1.0; 3], 0.1) - 1.0).abs() < 1e-12);
        assert!((sdf::ellipsoid([3.0, 0.0, 0.0], [0.0; 3], [2.0, 1.0, 1.0]) - 1.0).abs() < 0.3);
    }
}
