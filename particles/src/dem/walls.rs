// SPDX-License-Identifier: AGPL-3.0-or-later
//! The walls the particles touch: the mesh's boundary faces of the patches that keep particles
//! in, cut into triangles round each face's centre, with a bounding-volume hierarchy to find
//! the triangles near a particle.
//!
//! A sphere touches a triangle where its closest point on the triangle is nearer than its
//! radius. The closest point is found from the Voronoi regions of the triangle's corners, edges
//! and face (Ericson 2004, "Real-Time Collision Detection", Morgan Kaufmann, §5.1.5); walls
//! made of triangles in DEM go back to Kremmer and Favier (2001), "A method for representing
//! boundaries in discrete element modelling — part I: Geometry and contact detection", Int. J.
//! Numer. Meth. Engng 51, 1407–1421.
//!
//! A sphere on a flat wall cut into triangles overlaps several of them, and each gives a
//! contact: the one under its centre on its face, the others on their edges or corners with
//! tilted normals. Only the first is real (the others are parts of the same flat contact), so
//! the contacts are sorted, face contacts before edge and corner ones and the deepest first,
//! and a contact is dropped when
//!
//! * its normal lies within 5° of a kept contact's (the same wall seen through two triangles),
//! * or its point lies in the plane of a kept face contact, or of a kept contact's triangle
//!   when the two triangles are coplanar (a part of a flat contact already counted).
//!
//! A sphere in a corner keeps one contact per wall; one over a convex edge, one contact.

use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};
use fluidcraft_mesh::search::{Aabb, Bvh};
use fluidcraft_mesh::PolyMesh;

/// Contacts whose normals are closer than this (cos 5°) are the same contact.
const SAME_NORMAL: f64 = 0.996;
/// Triangles whose normals are closer than this are coplanar.
const COPLANAR: f64 = 1.0 - 1e-9;

/// Which part of a triangle is nearest a point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Feature {
    Face,
    Edge,
    Corner,
}

/// One wall triangle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tri {
    pub a: V3,
    pub b: V3,
    pub c: V3,
    /// Unit normal into the domain.
    pub n: V3,
    /// The mesh patch it belongs to.
    pub patch: u32,
}

/// A contact of a sphere with a wall triangle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallTouch {
    pub tri: u32,
    pub patch: u32,
    /// Unit normal from the wall to the sphere's centre.
    pub n: V3,
    /// The point of the triangle nearest the sphere's centre.
    pub q: V3,
    pub overlap: f64,
    pub feature: Feature,
}

/// The wall triangles of a mesh.
#[derive(Clone, Debug)]
pub struct Walls {
    pub tris: Vec<Tri>,
    bvh: Bvh,
}

impl Walls {
    /// The triangles of the boundary faces of the patches `on` says keep particles in.
    pub fn from_mesh(mesh: &PolyMesh, on: &[bool]) -> Walls {
        let pts = mesh.points();
        let mut tris = vec![];
        for (k, p) in mesh.patches().iter().enumerate() {
            if !on.get(k).copied().unwrap_or(false) {
                continue;
            }
            for f in p.faces() {
                let s = mesh.face_areas()[f];
                let l = norm(s);
                if l <= 0.0 {
                    continue;
                }
                let n = scale(s, -1.0 / l);
                let c = mesh.face_centres()[f];
                let face = mesh.face(f);
                for i in 0..face.len() {
                    let (a, b) = (pts[face[i]], pts[face[(i + 1) % face.len()]]);
                    if norm(cross(sub(a, c), sub(b, c))) > 0.0 {
                        tris.push(Tri { a: c, b: a, c: b, n, patch: k as u32 });
                    }
                }
            }
        }
        Walls::new(tris)
    }

    pub fn new(tris: Vec<Tri>) -> Walls {
        let boxes = tris.iter().map(|t| Aabb::of_points([&t.a, &t.b, &t.c])).collect();
        Walls { bvh: Bvh::new(boxes), tris }
    }

    pub fn is_empty(&self) -> bool {
        self.tris.is_empty()
    }

    /// The triangles whose boxes come within `reach` of `x`, into `out` (cleared first).
    pub fn near(&self, x: V3, reach: f64, out: &mut Vec<u32>) {
        out.clear();
        let q = Aabb { lo: x, hi: x }.inflate(reach);
        self.bvh.query_box(&q, |t| out.push(t as u32));
    }

    /// The contacts of a sphere at `x` of radius `r` with the triangles `cand`, one per wall
    /// direction (see the module notes), into `out` (cleared first).
    pub fn touches(&self, x: V3, r: f64, cand: &[u32], out: &mut Vec<WallTouch>) {
        out.clear();
        for &t in cand {
            let tri = &self.tris[t as usize];
            let (q, feature) = closest_on_triangle(x, tri.a, tri.b, tri.c);
            let d = sub(x, q);
            let dist = norm(d);
            let above = dot(d, tri.n);
            let (n, overlap) = if feature == Feature::Face && above <= 0.0 {
                // the centre is behind the wall (a contact the step missed): push it back out
                (tri.n, r + dist)
            } else if dist > 0.0 {
                (scale(d, 1.0 / dist), r - dist)
            } else {
                (tri.n, r)
            };
            if overlap > 0.0 {
                out.push(WallTouch { tri: t, patch: tri.patch, n, q, overlap, feature });
            }
        }
        if out.len() < 2 {
            return;
        }
        out.sort_by(|a, b| a.feature.cmp(&b.feature).then(b.overlap.total_cmp(&a.overlap)));
        let tol = 1e-9 * r;
        let mut kept: Vec<WallTouch> = Vec::with_capacity(out.len());
        for w in out.iter() {
            let nw = self.tris[w.tri as usize].n;
            let same = kept.iter().any(|k| {
                let nk = self.tris[k.tri as usize].n;
                let flat = k.feature == Feature::Face || dot(nk, nw) > COPLANAR;
                dot(k.n, w.n) > SAME_NORMAL || (flat && dot(sub(w.q, k.q), nk).abs() <= tol)
            });
            if !same {
                kept.push(*w);
            }
        }
        *out = kept;
    }
}

/// The point of triangle (a, b, c) nearest `p`, and which part of the triangle it is on
/// (Ericson 2004, §5.1.5).
pub fn closest_on_triangle(p: V3, a: V3, b: V3, c: V3) -> (V3, Feature) {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return (a, Feature::Corner);
    }
    let bp = sub(p, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return (b, Feature::Corner);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return (add(a, scale(ab, v)), Feature::Edge);
    }
    let cp = sub(p, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return (c, Feature::Corner);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return (add(a, scale(ac, w)), Feature::Edge);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (add(b, scale(sub(c, b), w)), Feature::Edge);
    }
    let denom = 1.0 / (va + vb + vc);
    let (v, w) = (vb * denom, vc * denom);
    (add(a, add(scale(ab, v), scale(ac, w))), Feature::Face)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    #[test]
    fn closest_points() {
        let (a, b, c) = ([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let (q, f) = closest_on_triangle([0.2, 0.2, 1.0], a, b, c);
        assert!(f == Feature::Face && norm(sub(q, [0.2, 0.2, 0.0])) < 1e-15);
        assert_eq!(closest_on_triangle([-1.0, -1.0, 0.5], a, b, c), (a, Feature::Corner));
        assert_eq!(closest_on_triangle([0.5, -1.0, 0.0], a, b, c), ([0.5, 0.0, 0.0], Feature::Edge));
        let (q, f) = closest_on_triangle([1.0, 1.0, 0.0], a, b, c);
        assert_eq!(f, Feature::Edge);
        assert!(norm(sub(q, [0.5, 0.5, 0.0])) < 1e-15);
    }

    /// A sphere on the floor of a box mesh touches it once, however the floor's faces are cut
    /// into triangles; in a corner it touches the floor and the two walls.
    #[test]
    fn one_contact_per_wall() {
        let m = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).build().unwrap();
        let w = Walls::from_mesh(&m, &vec![true; m.patches().len()]);
        let mut cand = vec![];
        let mut out = vec![];
        // over a face centre, over a face edge, over a face corner
        for x in [[0.125, 0.125, 0.05], [0.25, 0.4, 0.05], [0.5, 0.5, 0.05]] {
            w.near(x, 0.1, &mut cand);
            w.touches(x, 0.1, &cand, &mut out);
            assert_eq!(out.len(), 1, "{x:?}: {out:?}");
            assert!((out[0].overlap - 0.05).abs() < 1e-12 && (out[0].n[2] - 1.0).abs() < 1e-12);
        }
        let x = [0.05, 0.06, 0.07];
        w.near(x, 0.1, &mut cand);
        w.touches(x, 0.1, &cand, &mut out);
        assert_eq!(out.len(), 3, "{out:?}");
        let mut o: Vec<f64> = out.iter().map(|t| t.overlap).collect();
        o.sort_by(f64::total_cmp);
        assert!((o[0] - 0.03).abs() < 1e-12 && (o[1] - 0.04).abs() < 1e-12 && (o[2] - 0.05).abs() < 1e-12, "{o:?}");
    }
}
