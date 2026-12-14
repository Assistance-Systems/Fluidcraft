//! Vector helpers and the face and cell geometry of a polyhedral mesh.
//!
//! Faces may be non-planar polygons. A face is split into triangles around the mean of its
//! points; its area vector is the sum of the triangle area vectors and its centre is the
//! area-weighted mean of the triangle centroids. A cell is split into pyramids, one per face,
//! with their apex at an estimate of the cell centre. Both steps are exact for planar faces
//! and for convex or star-shaped cells, and they make the discrete divergence of a linear field
//! exact, which is what second-order finite volumes need.

use crate::PolyMesh;
use rayon::prelude::*;

pub type V3 = [f64; 3];

#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
#[inline]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// Centre and area vector of a polygon given by its points (right-hand rule).
pub fn polygon(pts: &[V3]) -> (V3, V3) {
    let n = pts.len();
    if n == 3 {
        let c = scale(add(add(pts[0], pts[1]), pts[2]), 1.0 / 3.0);
        let a = scale(cross(sub(pts[1], pts[0]), sub(pts[2], pts[0])), 0.5);
        return (c, a);
    }
    let mut mean = [0.0; 3];
    for p in pts {
        mean = add(mean, *p);
    }
    mean = scale(mean, 1.0 / n as f64);
    // First pass: total area vector, to weigh the triangles by their projected area.
    let mut total = [0.0; 3];
    for i in 0..n {
        let (a, b) = (pts[i], pts[(i + 1) % n]);
        total = add(total, cross(sub(a, mean), sub(b, mean)));
    }
    let unit = {
        let l = norm(total);
        if l > 0.0 {
            scale(total, 1.0 / l)
        } else {
            [0.0; 3]
        }
    };
    let mut sum_w = 0.0;
    let mut sum_wc = [0.0; 3];
    for i in 0..n {
        let (a, b) = (pts[i], pts[(i + 1) % n]);
        let w = dot(cross(sub(a, mean), sub(b, mean)), unit);
        let c = scale(add(add(a, b), mean), 1.0 / 3.0);
        sum_w += w;
        sum_wc = add(sum_wc, scale(c, w));
    }
    let centre = if sum_w.abs() > 0.0 {
        scale(sum_wc, 1.0 / sum_w)
    } else {
        mean
    };
    (centre, scale(total, 0.5))
}

pub(crate) fn face_geometry(m: &PolyMesh) -> (Vec<V3>, Vec<V3>) {
    let pts = m.points();
    (0..m.n_faces())
        .into_par_iter()
        .map(|f| {
            let fp: Vec<V3> = m.face(f).iter().map(|&p| pts[p]).collect();
            polygon(&fp)
        })
        .unzip()
}

pub(crate) fn cell_geometry(m: &PolyMesh) -> (Vec<V3>, Vec<f64>) {
    let fc = m.face_centres();
    let fa = m.face_areas();
    let own = m.owner();
    // each cell sees a coupled face (periodic, interface) from its own side
    let seen = |f: usize, c: usize| -> (V3, V3) {
        if own[f] == c {
            (fc[f], fa[f])
        } else if let Some(cf) = m.coupled_face(f) {
            (cf.centre, scale(cf.area, -1.0))
        } else {
            (fc[f], scale(fa[f], -1.0))
        }
    };
    (0..m.n_cells())
        .into_par_iter()
        .map(|c| {
            let faces = m.cell_faces(c);
            let mut est = [0.0; 3];
            for &f in faces {
                est = add(est, seen(f, c).0);
            }
            est = scale(est, 1.0 / faces.len() as f64);
            let mut vol3 = 0.0;
            let mut ctr = [0.0; 3];
            for &f in faces {
                let (x, s) = seen(f, c);
                // Three times the pyramid volume, and the pyramid centroid.
                let v = dot(s, sub(x, est));
                let pc = add(scale(x, 0.75), scale(est, 0.25));
                vol3 += v;
                ctr = add(ctr, scale(pc, v));
            }
            if vol3.abs() > 1e-300 {
                (scale(ctr, 1.0 / vol3), vol3 / 3.0)
            } else {
                (est, 0.0)
            }
        })
        .unzip()
}
