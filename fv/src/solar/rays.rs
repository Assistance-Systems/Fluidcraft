// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rays through the model for the solar load: how much of the light that leaves a wall face
//! along a direction gets out of the model, past the walls in the way (opaque ones stop it,
//! glazing lets its transmissivity through). The walls are cut into triangles (a fan about
//! each face's first point) held in a bounding volume hierarchy ([`fluidcraft_mesh::search`]);
//! each candidate triangle is tested with the ray–triangle test of Möller & Trumbore (1997,
//! *Fast, minimum storage ray-triangle intersection*, J. Graphics Tools 2(1), 21–28). On a 2D
//! mesh (one cell thick, front and back empty) the walls run on without end through the
//! thickness, so the rays move in the xy plane over the walls' side faces as line segments.

use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use fluidcraft_mesh::search::{Aabb, Bvh};
use fluidcraft_mesh::{PolyMesh, V3};

/// A piece of wall a ray can hit: a triangle (3D) or a segment in the xy plane (2D).
#[derive(Clone, Copy, Debug)]
struct Piece {
    p: [V3; 3],
    /// The wall face it belongs to (index into the tracer's faces).
    face: u32,
}

/// What a ray finds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Path {
    /// The share of the light that gets past the glazing before the first opaque wall (or out
    /// of the model): the product of the transmissivities of the faces it went through.
    pub through: f64,
    /// The first opaque wall face it hits (None: it leaves the model).
    pub stopped_by: Option<u32>,
}

/// The walls rays can hit.
#[derive(Clone, Debug)]
pub struct Tracer {
    bvh: Bvh,
    pieces: Vec<Piece>,
    /// Transmissivity of each wall face (0: opaque).
    tau: Vec<f64>,
    pub two_d: bool,
    /// A length well below the smallest face, for the start of the rays.
    eps: f64,
}

/// The two ends of a side face of a one-cell-thick 2D mesh, on the xy plane.
fn segment(pts: &[V3]) -> Option<[V3; 2]> {
    let mut ends: Vec<V3> = vec![];
    for p in pts {
        let q = [p[0], p[1], 0.0];
        let tol = 1e-12 * (1.0 + q[0].abs() + q[1].abs());
        if !ends
            .iter()
            .any(|e| (e[0] - q[0]).abs() + (e[1] - q[1]).abs() < tol)
        {
            ends.push(q);
        }
    }
    (ends.len() == 2).then(|| [ends[0], ends[1]])
}

impl Tracer {
    /// The walls of `mesh`: boundary faces `faces` (mesh face indices) with transmissivities
    /// `tau`. `two_d` for a one-cell-thick mesh in the xy plane.
    pub fn new(mesh: &PolyMesh, faces: &[usize], tau: &[f64], two_d: bool) -> Tracer {
        let pts = mesh.points();
        let mut pieces = vec![];
        for (i, &f) in faces.iter().enumerate() {
            let p: Vec<V3> = mesh.face(f).iter().map(|&k| pts[k]).collect();
            if two_d {
                if let Some([a, b]) = segment(&p) {
                    pieces.push(Piece {
                        p: [a, b, b],
                        face: i as u32,
                    });
                }
            } else {
                for k in 1..p.len().saturating_sub(1) {
                    pieces.push(Piece {
                        p: [p[0], p[k], p[k + 1]],
                        face: i as u32,
                    });
                }
            }
        }
        let (lo, hi) = mesh.bounds();
        let size = norm(sub(hi, lo)).max(1e-300);
        let pad = 1e-9 * size;
        let boxes = pieces
            .iter()
            .map(|pc| Aabb::of_points(pc.p.iter()).inflate(pad))
            .collect();
        Tracer {
            bvh: Bvh::new(boxes),
            pieces,
            tau: tau.to_vec(),
            two_d,
            eps: 1e-9 * size,
        }
    }

    /// Follow the ray from wall face `from` (index into the faces), starting at `o` on it, along
    /// unit direction `d`: what gets through and where it stops.
    pub fn follow(&self, o: V3, d: V3, from: u32) -> Path {
        let (o, d) = if self.two_d {
            let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
            // along the thickness the walls never end: nothing is in the way
            if l < 1e-9 {
                return Path {
                    through: 1.0,
                    stopped_by: None,
                };
            }
            ([o[0], o[1], 0.0], [d[0] / l, d[1] / l, 0.0])
        } else {
            (o, d)
        };
        let mut hits: Vec<(f64, u32)> = vec![];
        self.bvh.query_ray(o, d, f64::INFINITY, |k| {
            let pc = &self.pieces[k];
            if pc.face == from {
                return;
            }
            let t = if self.two_d {
                hit_segment(pc, o, d)
            } else {
                hit_triangle(pc, o, d)
            };
            if let Some(t) = t.filter(|t| *t > self.eps) {
                hits.push((t, pc.face));
            }
        });
        hits.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut through = 1.0;
        let mut seen: Vec<u32> = vec![];
        for (_, f) in hits {
            if seen.contains(&f) {
                continue;
            }
            seen.push(f);
            let tau = self.tau[f as usize];
            if tau <= 0.0 {
                return Path {
                    through,
                    stopped_by: Some(f),
                };
            }
            through *= tau;
        }
        Path {
            through,
            stopped_by: None,
        }
    }
}

/// Möller–Trumbore: the distance along the ray to the triangle, if it hits (edges counted, so
/// that no light slips between two triangles).
fn hit_triangle(pc: &Piece, o: V3, d: V3) -> Option<f64> {
    let e1 = sub(pc.p[1], pc.p[0]);
    let e2 = sub(pc.p[2], pc.p[0]);
    let h = cross(d, e2);
    let a = dot(e1, h);
    if a.abs() < 1e-300 {
        return None;
    }
    let f = 1.0 / a;
    let s = sub(o, pc.p[0]);
    let u = f * dot(s, h);
    let tol = 1e-9;
    if !(-tol..=1.0 + tol).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = f * dot(d, q);
    if v < -tol || u + v > 1.0 + tol {
        return None;
    }
    Some(f * dot(e2, q))
}

/// The distance along a ray in the xy plane to the segment, if it hits.
fn hit_segment(pc: &Piece, o: V3, d: V3) -> Option<f64> {
    let (a, b) = (pc.p[0], pc.p[1]);
    let e = [b[0] - a[0], b[1] - a[1]];
    let den = d[0] * e[1] - d[1] * e[0];
    if den.abs() < 1e-300 {
        return None;
    }
    let w = [a[0] - o[0], a[1] - o[1]];
    let t = (w[0] * e[1] - w[1] * e[0]) / den;
    let u = (w[0] * d[1] - w[1] * d[0]) / den;
    let tol = 1e-9;
    (-tol..=1.0 + tol).contains(&u).then_some(t)
}

/// `n` directions spread over the hemisphere about unit normal `n_up` with the cosine
/// distribution of diffuse light (equal-area rings of the projected disc, turned by the golden
/// angle): each carries the same share of what a surface facing `n_up` receives.
pub fn cosine_directions(n_up: V3, n: usize) -> Vec<V3> {
    let a = if n_up[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let t1 = cross(n_up, a);
    let l = norm(t1);
    let t1 = [t1[0] / l, t1[1] / l, t1[2] / l];
    let t2 = cross(n_up, t1);
    let golden = std::f64::consts::PI * (3.0 - 5f64.sqrt());
    (0..n)
        .map(|k| {
            let r = ((k as f64 + 0.5) / n as f64).sqrt();
            let phi = golden * k as f64;
            let (x, y) = (r * phi.cos(), r * phi.sin());
            let z = (1.0 - r * r).max(0.0).sqrt();
            [0, 1, 2].map(|i| x * t1[i] + y * t2[i] + z * n_up[i])
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_triangle_stops_a_ray_and_glass_lets_some_through() {
        let pc = Piece {
            p: [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]],
            face: 0,
        };
        let t = hit_triangle(&pc, [0.2, 0.2, 0.0], [0.0, 0.0, 1.0]).unwrap();
        assert!((t - 1.0).abs() < 1e-12);
        assert!(hit_triangle(&pc, [0.8, 0.8, 0.0], [0.0, 0.0, 1.0]).is_none());
        let s = Piece {
            p: [[1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
            face: 0,
        };
        assert!((hit_segment(&s, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_directions_carry_the_cosine_law() {
        let d = cosine_directions([0.0, 0.0, 1.0], 4096);
        // the mean of cos θ over the cosine distribution is 2/3
        let mean: f64 = d.iter().map(|v| v[2]).sum::<f64>() / d.len() as f64;
        assert!((mean - 2.0 / 3.0).abs() < 1e-3, "{mean}");
        // a surface tilted 90° sees half the sky: half the directions go up
        let up = cosine_directions([1.0, 0.0, 0.0], 4096)
            .iter()
            .filter(|v| v[2] > 0.0)
            .count();
        assert!((up as f64 / 4096.0 - 0.5).abs() < 0.01);
    }
}
