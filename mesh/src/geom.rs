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

/// Is the face not flat: some point of it off the plane through the face centre with the face's
/// area vector by more than a billionth of the face's size?
fn warped(m: &PolyMesh, f: usize, centre: V3, area: V3) -> bool {
    let pts = m.face(f);
    if pts.len() < 4 {
        return false;
    }
    let a = norm(area);
    if a <= 0.0 {
        return false;
    }
    let (p, size) = (m.points(), a.sqrt());
    pts.iter().any(|&q| (dot(sub(p[q], centre), area) / a).abs() > 1e-9 * size)
}

/// A cell is thin when its volume is under this fraction of its largest face's area times that
/// area's square root: its thickness is under a tenth of its width.
const THIN_CELL: f64 = 0.1;

pub(crate) fn cell_geometry(m: &PolyMesh) -> (Vec<V3>, Vec<f64>) {
    let fc = m.face_centres();
    let fa = m.face_areas();
    let own = m.owner();
    let pts = m.points();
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
            // A flat face is one pyramid. A warped one (a snapped wall quad, the side of a prism
            // over a curved wall) is cut into the triangles round its points' mean that its area
            // vector and centre are made of, a pyramid on each: the plane through the centre
            // misplaces the centre of a thin cell by more than its thickness, and the first
            // prism layer's centre then lies behind the wall it grows from.
            let exact = faces.iter().any(|&f| (own[f] == c || m.coupled_face(f).is_none()) && warped(m, f, fc[f], fa[f]));
            let mut vol3 = 0.0;
            let mut ctr = [0.0; 3];
            for &f in faces {
                if exact && (own[f] == c || m.coupled_face(f).is_none()) {
                    let sign = if own[f] == c { 0.5 } else { -0.5 };
                    let fp = m.face(f);
                    let mut mean = [0.0; 3];
                    for &q in fp {
                        mean = add(mean, pts[q]);
                    }
                    mean = scale(mean, 1.0 / fp.len() as f64);
                    for i in 0..fp.len() {
                        let (a, b) = (pts[fp[i]], pts[fp[(i + 1) % fp.len()]]);
                        let s = scale(cross(sub(a, mean), sub(b, mean)), sign);
                        let x = scale(add(add(a, b), mean), 1.0 / 3.0);
                        let v = dot(s, sub(x, est));
                        vol3 += v;
                        ctr = add(ctr, scale(add(scale(x, 0.75), scale(est, 0.25)), v));
                    }
                    continue;
                }
                let (x, s) = seen(f, c);
                // Three times the pyramid volume, and the pyramid centroid.
                let v = dot(s, sub(x, est));
                let pc = add(scale(x, 0.75), scale(est, 0.25));
                vol3 += v;
                ctr = add(ctr, scale(pc, v));
            }
            if vol3.abs() > 1e-300 {
                // The volume centroid of a thin cell over a warped face lies off the face's
                // surface by more than the cell is thick (the triangles of the warped faces
                // weigh differently in the volume than in the area), and may lie behind the
                // wall. The thin cell's centre is where its faces' centres are: the mean of
                // them weighted by area, half a thickness from the wall face.
                if vol3 > 0.0 {
                    let (mut widest, mut total, mut mid) = (0.0f64, 0.0f64, [0.0; 3]);
                    for &f in faces {
                        let (x, s) = seen(f, c);
                        let a = norm(s);
                        widest = widest.max(a);
                        total += a;
                        mid = add(mid, scale(x, a));
                    }
                    if total > 0.0 && vol3 / 3.0 < THIN_CELL * widest * widest.sqrt() {
                        return (scale(mid, 1.0 / total), vol3 / 3.0);
                    }
                }
                (scale(ctr, 1.0 / vol3), vol3 / 3.0)
            } else {
                (est, 0.0)
            }
        })
        .unzip()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build::{build, PatchSpec};
    use crate::PatchKind;

    /// A hexahedron over a warped quad, `t` thick (the top is the base lifted by `t`, with a slope).
    fn slab(t: f64) -> PolyMesh {
        let base = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.05], [1.0, 1.0, 0.45], [0.0, 1.0, 0.0]];
        let mut pts: Vec<V3> = base.to_vec();
        // the thickness grows across the slab, as a wall's prism does where the stack is thinned
        for (i, b) in base.iter().enumerate() {
            pts.push([b[0], b[1], b[2] + t * (0.7 + 0.2 * i as f64)]);
        }
        let cell = vec![
            vec![0, 3, 2, 1],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ];
        build(pts, &[cell], &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap()
    }

    #[test]
    fn the_centre_of_a_thin_cell_over_a_warped_face_lies_between_its_faces() {
        for t in [1e-2, 1e-3, 1e-5] {
            let m = slab(t);
            let (fc, fa, cc) = (m.face_centres(), m.face_areas(), m.cell_centres()[0]);
            let (mut bottom, mut top) = (None, None);
            for (f, a) in fa.iter().enumerate() {
                let n = scale(*a, 1.0 / norm(*a));
                if n[2] < -0.5 {
                    bottom = Some(f);
                } else if n[2] > 0.5 {
                    top = Some(f);
                }
            }
            let (b, u) = (bottom.unwrap(), top.unwrap());
            // along the normal of the wall face, from its centre to the cell's centre
            let up = scale(fa[u], 1.0 / norm(fa[u]));
            let height = dot(sub(cc, fc[b]), up);
            let gap = dot(sub(fc[u], fc[b]), up);
            assert!(height > 0.0 && height < gap, "t = {t}: centre {height:e} above the wall face, the faces are {gap:e} apart");
            assert!(m.cell_volumes()[0] > 0.0);
        }
    }
}
