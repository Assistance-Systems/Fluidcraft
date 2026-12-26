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

/// The area of a surface of triangles, and the length of its rim: the edges only one of the
/// triangles has (corners at one place have the same three numbers).
pub fn area_and_rim(tris: &[[V3; 3]]) -> (f64, f64) {
    let area = tris.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum();
    let mut edges: Vec<([[u64; 3]; 2], f64)> = Vec::with_capacity(3 * tris.len());
    for t in tris {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            // (0 and −0 are one place)
            let mut ends = [a, b].map(|p| p.map(|x| (x + 0.0).to_bits()));
            ends.sort_unstable();
            edges.push((ends, norm(sub(b, a))));
        }
    }
    // summed in an order of their own: in that of a hash map, the last digit would differ from run
    // to run, and the cells sized from it with it
    edges.sort_unstable_by_key(|e| e.0);
    let rim = edges.chunk_by(|a, b| a.0 == b.0).filter(|e| e.len() == 1).map(|e| e[0].1).sum();
    (area, rim)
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

/// A cell is thin when its volume is under this fraction of its largest face's area times that
/// area's square root: its thickness is under a tenth of its width.
const THIN_CELL: f64 = 0.1;

/// Where the geometry of one cell comes from: the mesh as it is ([`cell_geometry`]), or a mesh with
/// one point moved (the trial moves of the optimiser). The rule that makes a centre and a volume
/// of it, [`cell_centre_volume`], is one and the same, so that a mesh the optimiser has improved is
/// the mesh the solver sees.
pub(crate) trait CellSource {
    /// Centre and area vector of face `f` as cell `c` sees it, outwards (a coupled face from its
    /// own side).
    fn seen(&self, f: usize, c: usize) -> (V3, V3);
    /// Centre and area vector of face `f` as its own points make them (its owner's view).
    fn face(&self, f: usize) -> (V3, V3);
    /// Does cell `c` have face `f` with the face's own points: it owns the face, or the face is not
    /// coupled?
    fn own_points(&self, f: usize, c: usize) -> bool;
    /// Does cell `c` own face `f`?
    fn owns(&self, f: usize, c: usize) -> bool;
    /// The points of face `f`, in the face's order.
    fn face_points(&self, f: usize) -> &[usize];
    /// Where point `q` is.
    fn point(&self, q: usize) -> V3;

    /// Is face `f` not flat: some point of it off the plane through the face centre with the
    /// face's area vector by more than a billionth of the face's size?
    fn warped(&self, f: usize) -> bool {
        let pts = self.face_points(f);
        if pts.len() < 4 {
            return false;
        }
        let (centre, area) = self.face(f);
        let a = norm(area);
        if a <= 0.0 {
            return false;
        }
        let size = a.sqrt();
        pts.iter().any(|&q| (dot(sub(self.point(q), centre), area) / a).abs() > 1e-9 * size)
    }
}

/// The cells of a mesh as they are.
struct OfMesh<'a> {
    m: &'a PolyMesh,
    fc: &'a [V3],
    fa: &'a [V3],
}

impl CellSource for OfMesh<'_> {
    fn seen(&self, f: usize, c: usize) -> (V3, V3) {
        if self.m.owner()[f] == c {
            (self.fc[f], self.fa[f])
        } else if let Some(cf) = self.m.coupled_face(f) {
            (cf.centre, scale(cf.area, -1.0))
        } else {
            (self.fc[f], scale(self.fa[f], -1.0))
        }
    }
    fn face(&self, f: usize) -> (V3, V3) {
        (self.fc[f], self.fa[f])
    }
    fn own_points(&self, f: usize, c: usize) -> bool {
        self.m.owner()[f] == c || self.m.coupled_face(f).is_none()
    }
    fn owns(&self, f: usize, c: usize) -> bool {
        self.m.owner()[f] == c
    }
    fn face_points(&self, f: usize) -> &[usize] {
        self.m.face(f)
    }
    fn point(&self, q: usize) -> V3 {
        self.m.points()[q]
    }
}

/// Recompute a cell after refreshing its faces, including the other side of coupled faces.
#[inline]
pub(crate) fn cell_geometry_at(m: &PolyMesh, c: usize) -> (V3, f64) {
    let src = OfMesh { m, fc: m.face_centres(), fa: m.face_areas() };
    cell_centre_volume(&src, c, m.cell_faces(c))
}

pub(crate) fn cell_geometry(m: &PolyMesh) -> (Vec<V3>, Vec<f64>) {
    (0..m.n_cells()).into_par_iter().map(|c| cell_geometry_at(m, c)).unzip()
}

/// Centre and volume of cell `c`, which has the faces `faces`.
pub(crate) fn cell_centre_volume<S: CellSource>(src: &S, c: usize, faces: &[usize]) -> (V3, f64) {
    let mut est = [0.0; 3];
    for &f in faces {
        est = add(est, src.seen(f, c).0);
    }
    est = scale(est, 1.0 / faces.len() as f64);
    let mut vol3 = 0.0;
    let mut ctr = [0.0; 3];
    for &f in faces {
        let (x, s) = src.seen(f, c);
        // Three times the pyramid volume, and the pyramid centroid.
        let v = dot(s, sub(x, est));
        let pc = add(scale(x, 0.75), scale(est, 0.25));
        vol3 += v;
        ctr = add(ctr, scale(pc, v));
    }
    // A thin cell (a prism layer: its thickness under a tenth of its width) is the one
    // case where the pyramids above fail when its faces are warped (a snapped or merged
    // wall, the sides of a prism over a curved wall): one plane per warped face misplaces
    // the volume of a cell by more than its thickness, and the volume centroid of a thin
    // cell lies off the surface by more than the cell is thick (the triangles of a warped
    // face weigh differently in the volume than in the area), so the first layer's centre
    // can lie behind the wall it grows from. And where a thin cell is thicker on one side
    // than on the other, its volume centroid sits to the thick side of the centre of the
    // faces round it: between two such layers the line of the cells' centres then misses the
    // face between them by far more than the cells are thick. A thin cell has its volume
    // from the triangles round each warped face's points' mean (the ones its area vector
    // and centre are made of), and its centre where its faces' centres are: the mean of
    // them weighted by area, half a thickness from the wall face. The same rule for every
    // thin cell of a stack keeps the centres of neighbouring layers consistent. Thick
    // cells are left as they were, with warped faces or not: the pyramids are close
    // enough there.
    let mut exact3 = vol3;
    if faces.iter().any(|&f| src.own_points(f, c) && src.warped(f)) {
        exact3 = 0.0;
        for &f in faces {
            if src.own_points(f, c) {
                let sign = if src.owns(f, c) { 0.5 } else { -0.5 };
                let fp = src.face_points(f);
                let mut mean = [0.0; 3];
                for &q in fp {
                    mean = add(mean, src.point(q));
                }
                mean = scale(mean, 1.0 / fp.len() as f64);
                for i in 0..fp.len() {
                    let (a, b) = (src.point(fp[i]), src.point(fp[(i + 1) % fp.len()]));
                    let s = scale(cross(sub(a, mean), sub(b, mean)), sign);
                    let x = scale(add(add(a, b), mean), 1.0 / 3.0);
                    exact3 += dot(s, sub(x, est));
                }
            } else {
                let (x, s) = src.seen(f, c);
                exact3 += dot(s, sub(x, est));
            }
        }
    }
    if exact3 > 0.0 {
        let (mut widest, mut total, mut mid) = (0.0f64, 0.0f64, [0.0; 3]);
        for &f in faces {
            let (x, s) = src.seen(f, c);
            let a = norm(s);
            widest = widest.max(a);
            total += a;
            mid = add(mid, scale(x, a));
        }
        if total > 0.0 && exact3 / 3.0 < THIN_CELL * widest * widest.sqrt() {
            let centre = scale(mid, 1.0 / total);
            // Where the pyramids give the same volume and a centre within a tenth of the
            // cell's thickness of this one (a box or a slab with parallel faces: any
            // thin cell of a structured mesh), they stay: their result is the cell's own.
            let thickness = exact3 / 3.0 / widest;
            let same = vol3 > 0.0 && (vol3 - exact3).abs() <= 0.1 * exact3 && norm(sub(centre, scale(ctr, 1.0 / vol3))) <= 0.1 * thickness;
            if !same {
                return (centre, exact3 / 3.0);
            }
        }
    }
    if vol3.abs() > 1e-300 {
        (scale(ctr, 1.0 / vol3), vol3 / 3.0)
    } else {
        (est, 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build::{build, PatchSpec};
    use crate::PatchKind;

    #[test]
    fn a_surface_has_the_same_rim_every_time() {
        // a round lid 0.2 m wide: 97 triangles around its middle
        let n = 97;
        let at = |k: usize| {
            let a = 2.0 * std::f64::consts::PI * (k % n) as f64 / n as f64;
            [0.1 * a.cos(), 0.1 * a.sin(), 0.0]
        };
        let lid: Vec<[V3; 3]> = (0..n).map(|k| [[0.0; 3], at(k), at(k + 1)]).collect();
        let half = std::f64::consts::PI / n as f64;
        let (area, rim) = area_and_rim(&lid);
        assert!((area - 0.01 * n as f64 * half.sin() * half.cos()).abs() < 1e-15 && (rim - 0.2 * n as f64 * half.sin()).abs() < 1e-13);
        // to the last digit, whichever way round the triangles come
        let other: Vec<[V3; 3]> = lid.iter().rev().map(|t| [t[2], t[0], t[1]]).collect();
        assert!((0..50).all(|_| area_and_rim(&lid).1 == rim) && area_and_rim(&other).1 == rim);
        // two lids that share an edge have it no more, and a closed surface has no rim
        let square: Vec<[V3; 3]> = vec![[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], [[-0.0; 3], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]];
        assert_eq!(area_and_rim(&square), (1.0, 4.0));
        let closed: Vec<[V3; 3]> = square.iter().flat_map(|t| [*t, [t[0], t[2], t[1]]]).collect();
        assert_eq!(area_and_rim(&closed).1, 0.0);
    }

    /// One hexahedron on the points `pts` (bottom quad 0-3, top quad 4-7 above it, as a wall cell).
    fn one_cell(pts: Vec<V3>) -> PolyMesh {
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

    /// A hexahedron over a warped quad, `t` thick (the top is the base lifted by `t`, with a slope).
    fn slab(t: f64) -> PolyMesh {
        let base = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.05], [1.0, 1.0, 0.45], [0.0, 1.0, 0.0]];
        let mut pts: Vec<V3> = base.to_vec();
        // the thickness grows across the slab, as a wall's prism does where the stack is thinned
        for (i, b) in base.iter().enumerate() {
            pts.push([b[0], b[1], b[2] + t * (0.7 + 0.2 * i as f64)]);
        }
        one_cell(pts)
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

    /// A thin slab with parallel faces, skewed and not square: the centre of the faces round it
    /// is its volume centroid, and it keeps what the pyramids on its faces give, bit for bit.
    #[test]
    fn a_thin_slab_with_parallel_faces_keeps_the_centre_of_its_pyramids() {
        for t in [1e-2, 1e-5] {
            let base = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.5, 1.0, 0.0], [0.5, 1.0, 0.0]];
            let mut pts: Vec<V3> = base.to_vec();
            for b in base {
                pts.push([b[0] + 0.3 * t, b[1], b[2] + t]);
            }
            let m = one_cell(pts);
            let (c, v) = (m.cell_centres()[0], m.cell_volumes()[0]);
            let (est, vol3, ctr) = pyramids(&m);
            let _ = est;
            assert_eq!(v, vol3 / 3.0);
            assert_eq!(c, scale(ctr, 1.0 / vol3));
        }
    }

    /// Two thin layers over a flat wall that are twice as thick at x = 1 as at x = 0, the upper
    /// 1.5 times the lower: the volume centroid of such a layer lies to its thick side, a tenth of
    /// the width from the centre of its faces, and the line between the two centres would miss the
    /// face between them by thousands of times the layers' thickness. The centres lie where the
    /// faces' centres are, and the face between them is hit near its middle.
    #[test]
    fn two_thin_tapered_layers_have_their_centres_in_line_with_the_face_between_them() {
        for t in [1e-3, 1e-6] {
            let mut pts: Vec<V3> = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
            for k in [1.0, 2.5] {
                for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                    pts.push([x, y, k * t * (1.0 + x)]);
                }
            }
            let lower = vec![
                vec![0, 3, 2, 1],
                vec![4, 5, 6, 7],
                vec![0, 1, 5, 4],
                vec![1, 2, 6, 5],
                vec![2, 3, 7, 6],
                vec![3, 0, 4, 7],
            ];
            let upper = vec![
                vec![4, 7, 6, 5],
                vec![8, 9, 10, 11],
                vec![4, 5, 9, 8],
                vec![5, 6, 10, 9],
                vec![6, 7, 11, 10],
                vec![7, 4, 8, 11],
            ];
            let m = build(pts, &[lower, upper], &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap();
            assert_eq!(m.n_internal_faces(), 1);
            let (fc, fa, cc) = (m.face_centres(), m.face_areas(), m.cell_centres());
            let d = sub(m.neighbour_centre(0), cc[m.owner()[0]]);
            let s = fa[0];
            // where the line of the centres crosses the plane of the face between the layers
            let along = dot(sub(fc[0], cc[m.owner()[0]]), s) / dot(d, s);
            let hit = add(cc[m.owner()[0]], scale(d, along));
            let skew = norm(sub(fc[0], hit)) / norm(d);
            assert!(skew < 1.0, "t = {t}: the line of the centres misses the face between the layers by {skew:e} times the distance between them");
        }
    }

    /// What the pyramids on the faces' planes give for the first cell of `m`: their apex, three
    /// times their volume and the volume-weighted sum of their centroids.
    fn pyramids(m: &PolyMesh) -> (V3, f64, V3) {
        let (fc, fa) = (m.face_centres(), m.face_areas());
        let mut est = [0.0; 3];
        for x in fc {
            est = add(est, *x);
        }
        est = scale(est, 1.0 / fc.len() as f64);
        let (mut vol3, mut ctr) = (0.0, [0.0; 3]);
        for (x, s) in fc.iter().zip(fa) {
            let v = dot(*s, sub(*x, est));
            vol3 += v;
            ctr = add(ctr, scale(add(scale(*x, 0.75), scale(est, 0.25)), v));
        }
        (est, vol3, ctr)
    }

    /// A cell with a warped face that is not thin keeps what the pyramids on its faces' planes give.
    #[test]
    fn a_thick_cell_with_a_warped_face_keeps_the_centre_of_its_pyramids() {
        let m = slab(0.5);
        let (_, vol3, ctr) = pyramids(&m);
        let (c, v) = (m.cell_centres()[0], m.cell_volumes()[0]);
        assert_eq!(v, vol3 / 3.0);
        assert_eq!(c, scale(ctr, 1.0 / vol3));
    }
}
