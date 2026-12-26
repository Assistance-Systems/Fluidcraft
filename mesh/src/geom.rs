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

/// A cell is thin along a direction when its thickness is under this fraction of its length that way (see
/// [`lengths`]). From there to twice that it is thin in part.
const THIN_CELL: f64 = 0.1;

/// The volumes and the centres that the two rules of [`cell_centre_volume`] give a cell are the same
/// when they differ by no more than this share of the volume and of the cell's thickness.
const ROUNDING: f64 = 1e-6;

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
    // and centre are made of), and its centre where its faces' centres are ([`middle`]), half a
    // thickness from the wall face. The same rule for every thin cell of a stack keeps the
    // centres of neighbouring layers consistent. Thick cells are left as they were, with
    // warped faces or not: the pyramids are close enough there.
    //
    // Nothing may switch from one rule to the other between two neighbours. The two centres lie a little
    // apart along the layer. Where the pressure changes along the wall, two cells on top of each other
    // that go by different rules see a difference in pressure across the layer that is not there: a few
    // pascals, but over the thickness of a layer that is a steep gradient. A cell whose two centres
    // were within a tenth of its thickness used to keep its pyramids', and where the taper of the
    // layers passed that limit, the air at the wall of a nozzle (cells of 1 mm by 50 mm) went from 130
    // to 147 m/s from one cell to the next, and the run never came to rest. So every thin cell goes by
    // the one rule, and from there its centre goes over into the other one little by little. Its volume
    // stays the triangles' all that way: neighbours that both have it that way add up to the volume of
    // the two together, whatever moves between them.
    //
    // Each direction goes by itself. At the edge of a propeller's blade the cells are 23 mm long,
    // 0.13 mm wide and 0.02 to 0.1 mm thick: thin along the blade, all of them, but only the lowest ones
    // across it. By the thickness and the width alone the centres of two layers on top of each other lay
    // 0.2 mm apart along the blade and 0.04 mm across it. The gradient that is fitted through such
    // neighbours takes what changes across the layers for a slope along the blade, and coarse grids round a
    // propeller and a wind turbine were lost after some 60 iterations.
    //
    // A tetrahedron or a pyramid that comes to a point over its widest face is no layer, however thin it
    // is, and the middle of its faces lies far from its centre. The wedges where a layer ends are
    // of the same two shapes and belong to it ([`layered`]).
    let mut exact3 = vol3;
    let mut moment = ctr;
    if faces.iter().any(|&f| src.own_points(f, c) && src.warped(f)) {
        (exact3, moment) = (0.0, [0.0; 3]);
        let mut pyramid = |x: V3, s: V3| {
            let v = dot(s, sub(x, est));
            exact3 += v;
            moment = add(moment, scale(add(scale(x, 0.75), scale(est, 0.25)), v));
        };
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
                    pyramid(scale(add(add(a, b), mean), 1.0 / 3.0), scale(cross(sub(a, mean), sub(b, mean)), sign));
                }
            } else {
                let (x, s) = src.seen(f, c);
                pyramid(x, s);
            }
        }
    }
    if exact3 > 0.0 {
        let (short, ways) = lengths(faces.iter().map(|&f| src.seen(f, c).1));
        // how thin along each way: 1 up to THIN_CELL, 0 from twice that; across the cell itself as along the
        // shorter of the other two, so that a layer has all of its centre in the middle of its faces
        let layer = layered(src, c, faces);
        let mut thin = short.map(|x| layer * (2.0 - x / THIN_CELL).clamp(0.0, 1.0));
        thin[0] = thin[1];
        if thin[2] > 0.0 {
            let (mid, widest) = middle(src, c, faces);
            if vol3 <= 0.0 {
                return (mid, exact3 / 3.0);
            }
            let own = scale(ctr, 1.0 / vol3);
            // a strip that is thin along itself alone keeps the centroid of the volume between its triangles in the
            // other two directions, and a thick cell its pyramids'
            let base = add(own, scale(sub(scale(moment, 1.0 / exact3), own), thin[2]));
            let way = sub(mid, base);
            let centre = (0..3).fold(base, |x, i| add(x, scale(ways[i], thin[i] * dot(way, ways[i]))));
            // a box or a slab with parallel faces: the two are the same but for the rounding, and
            // the pyramids' stays
            let thickness = exact3 / 3.0 / widest;
            let same = (vol3 - exact3).abs() <= ROUNDING * exact3 && norm(sub(centre, own)) <= ROUNDING * thickness;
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

/// How much of a layer the cell `c` is, from 0 to 1. A layer has two wide faces, one over the other. A tetrahedron or a
/// pyramid comes to a point: all of its faces but one meet there, and three or four of them share what lies over the
/// widest. But where a layer of triangles ends, and one or two edges of its last prism have no length left, the wedge
/// comes to a point too, with one face over the whole of its widest. That is what it is taken by.
fn layered<S: CellSource>(src: &S, c: usize, faces: &[usize]) -> f64 {
    let point = |q: &usize| faces.iter().filter(|&&f| !src.face_points(f).contains(q)).take(2).count() < 2;
    if !faces.iter().take(2).flat_map(|&f| src.face_points(f)).any(point) {
        return 1.0;
    }
    let widest = faces.iter().map(|&f| src.seen(f, c).1).fold([0.0; 3], |a, s| if dot(s, s) > dot(a, a) { s } else { a });
    let (mut most, mut all) = (0.0f64, 0.0);
    for &f in faces {
        let over = -dot(src.seen(f, c).1, widest);
        if over > 0.0 {
            most = most.max(over);
            all += over;
        }
    }
    if all > 0.0 {
        (10.0 * most / all - 8.0).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// The middle of the faces of cell `c`, and the area of its widest face: the mean of the faces' centres, each weighing by
/// its area, which for a layer is the middle of its two wide faces, and for a long strip that gets narrower and thinner
/// lies between the middle of its wide faces and that of its sides, by how wide and thick it is.
///
/// That mean alone would draw the centre of a prism on a triangle off the line between its two ends, by a quarter of its
/// thickness on a triangle of 30, 60 and 90 degrees, and another way in each prism. So it only counts how far the
/// taper of the cell takes the centre of each face, from the mean of the face's corners. The rest is the
/// middle of these means, each weighing by the face's area as seen along the normal of the widest: the sides
/// of a prism weigh nothing.
fn middle<S: CellSource>(src: &S, c: usize, faces: &[usize]) -> (V3, f64) {
    let (mut widest, mut along) = (0.0f64, [0.0; 3]);
    for &f in faces {
        let s = src.seen(f, c).1;
        let a = norm(s);
        if a > widest {
            (widest, along) = (a, scale(s, 1.0 / a));
        }
    }
    let (mut total, mut seen, mut mid, mut taper) = (0.0f64, 0.0f64, [0.0; 3], [0.0; 3]);
    for &f in faces {
        let (x, s) = src.seen(f, c);
        // the corners of a triangle have their mean in its centre, and those of a face with more than four say nothing about
        // its taper; of the other side of a coupled face only the centre is known
        let fp = src.face_points(f);
        let corners = if fp.len() == 4 && src.own_points(f, c) { scale(fp.iter().fold([0.0; 3], |a, &q| add(a, src.point(q))), 0.25) } else { x };
        let (a, b) = (norm(s), dot(s, along).abs());
        total += a;
        seen += b;
        mid = add(mid, scale(corners, b));
        taper = add(taper, scale(sub(x, corners), a));
    }
    (add(scale(mid, 1.0 / seen), scale(taper, 1.0 / total)), widest)
}

/// The three directions of a cell with the outward areas `faces`, the way across it first and the way along it last, and how
/// long the cell is across as a share of how long it is each way (1 across, then falling). The length of a box
/// is its volume over the area it shows that way, so the shares are those of the areas: the eigenvalues of
/// Σ S⊗S/|S|, with their eigenvectors for the directions.
fn lengths(faces: impl Iterator<Item = V3>) -> ([f64; 3], [V3; 3]) {
    let mut a = [[0.0f64; 3]; 3];
    for s in faces {
        let size = norm(s);
        if size > 0.0 {
            (0..3).for_each(|i| (0..3).for_each(|j| a[i][j] += s[i] * s[j] / size));
        }
    }
    let (values, vectors) = eigen(a);
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| values[j].total_cmp(&values[i]));
    let most = values[order[0]].max(f64::MIN_POSITIVE);
    (order.map(|i| values[i] / most), order.map(|i| vectors[i]))
}

/// The eigenvalues and the unit eigenvectors of the symmetric matrix `a`, by the rotations of Jacobi (1846) that make its largest
/// elements off the diagonal zero in turn.
fn eigen(mut a: [[f64; 3]; 3]) -> ([f64; 3], [V3; 3]) {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let size = a[0][0].abs() + a[1][1].abs() + a[2][2].abs();
    // three or four rounds bring a matrix of three rows down to the rounding
    for _ in 0..8 {
        let mut turned = false;
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q].abs() <= 1e-15 * size {
                continue;
            }
            turned = true;
            let cot = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = 1f64.copysign(cot) / (cot.abs() + (cot * cot + 1.0).sqrt());
            let c = 1.0 / (t * t + 1.0).sqrt();
            let s = t * c;
            for k in 0..3 {
                (a[k][p], a[k][q]) = (c * a[k][p] - s * a[k][q], s * a[k][p] + c * a[k][q]);
            }
            for k in 0..3 {
                (a[p][k], a[q][k]) = (c * a[p][k] - s * a[q][k], s * a[p][k] + c * a[q][k]);
                (v[p][k], v[q][k]) = (c * v[p][k] - s * v[q][k], s * v[p][k] + c * v[q][k]);
            }
        }
        if !turned {
            break;
        }
    }
    ([a[0][0], a[1][1], a[2][2]], v)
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

    /// A layer along a flat wall, one cell deep, that gets thinner along the wall, slowly at first and then
    /// faster, as in a nozzle: every cell's centre is over the middle of its wall face. Cells of so little
    /// taper that their volume centroid lay within a tenth of their thickness of there had their centre
    /// in the centroid, and their neighbours not: a step along the wall from one cell to the next.
    #[test]
    fn a_layer_that_tapers_more_and_more_has_all_its_centres_by_one_rule() {
        let n = 40;
        let thick = |i: usize| 0.02 * (1.0 - 0.45 * (0.5 - 0.5 * (std::f64::consts::PI * i as f64 / n as f64).cos()));
        let pts: Vec<V3> = (0..=n).flat_map(|i| [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(y, up)| [i as f64, y, up * thick(i)])).collect();
        let cells: Vec<Vec<Vec<usize>>> = (0..n)
            .map(|i| {
                // the points at the start (a) and the end (b) of the cell: bottom, bottom, top, top
                let (a, b) = ([4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3], [4 * i + 4, 4 * i + 5, 4 * i + 6, 4 * i + 7]);
                vec![
                    vec![a[0], a[1], b[1], b[0]],
                    vec![a[3], b[3], b[2], a[2]],
                    vec![a[0], a[3], a[2], a[1]],
                    vec![b[0], b[1], b[2], b[3]],
                    vec![a[0], b[0], b[3], a[3]],
                    vec![a[1], a[2], b[2], b[1]],
                ]
            })
            .collect();
        let m = build(pts, &cells, &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap();
        for c in 0..n {
            let (x, h) = (m.cell_centres()[c], 0.5 * (thick(c) + thick(c + 1)));
            assert!(m.cell_volumes()[c] > 0.0 && (m.cell_volumes()[c] / h - 1.0).abs() < 1e-9);
            assert!((x[0] - (c as f64 + 0.5)).abs() < 0.01 * h, "cell {c}: its centre is {:.3} of its thickness along the wall from its middle", (x[0] - (c as f64 + 0.5)) / h);
            assert!((x[2] - 0.5 * h).abs() < 0.01 * h, "cell {c}: its centre is {:.3} of its thickness above the wall", x[2] / h);
        }
    }

    /// The same taper on cells from thin to thick: the centre goes over from the middle of the faces to the
    /// volume centroid (a sixtieth of the width away here) without a step.
    #[test]
    fn a_tapered_cell_goes_over_from_thin_to_thick_little_by_little() {
        let along = |t: f64| {
            let mut pts: Vec<V3> = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
            for (x, y) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
                pts.push([x, y, t * (0.9 + 0.2 * x)]);
            }
            one_cell(pts).cell_centres()[0][0] - 0.5
        };
        assert!(along(0.02).abs() < 2e-3 && (along(0.5) - 0.2 / 12.0).abs() < 1e-3, "{} {}", along(0.02), along(0.5));
        let mut t = 0.02;
        while t < 0.5 {
            let (a, b) = (along(t), along(1.01 * t));
            assert!((b - a).abs() < 0.005 * t, "{t:.3} thick: the centre goes from {a:.4} to {b:.4} along the cell when it gets one per cent thicker");
            t *= 1.01;
        }
    }

    /// Six layers at the edge of a propeller's blade: strips 23 mm long along it, 0.13 mm wide, the lowest 16 µm thick and each
    /// thicker than the one below, by more at the end where the stack is higher. All are thin along the blade, only the
    /// lowest ones across it as well. The centres of two layers on top of each other lie no further apart along the blade
    /// than some times the distance between them. (By the thickness and the width alone it was seven times at one pair.)
    #[test]
    fn long_strips_have_their_centres_over_each_other_whether_they_are_flat_or_not() {
        let (length, layers) = (23e-3, 6);
        // the corners across a strip (0 and 1 at one end, 2 and 3 at the other) at every height of the stack
        let height = |k: i32, grows: f64| 16e-6 * (grows.powi(k) - 1.0) / (grows - 1.0);
        let pts: Vec<V3> =
            (0..=layers).flat_map(|k| [(0.0, 0.0, 1.5), (0.0, 0.13e-3, 1.5), (length, 0.12e-3, 1.65), (length, 0.0, 1.65)].map(|(x, y, grows)| [x, y, height(k, grows)])).collect();
        let cells: Vec<Vec<Vec<usize>>> = (0..layers as usize)
            .map(|k| {
                let (a, b) = ([4 * k, 4 * k + 1, 4 * k + 2, 4 * k + 3], [4 * k + 4, 4 * k + 5, 4 * k + 6, 4 * k + 7]);
                let mut cell = vec![vec![a[0], a[1], a[2], a[3]], vec![b[0], b[3], b[2], b[1]]];
                cell.extend((0..4).map(|i| vec![a[i], b[i], b[(i + 1) % 4], a[(i + 1) % 4]]));
                cell
            })
            .collect();
        let m = build(pts, &cells, &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap();
        assert!(m.cell_volumes().iter().all(|v| *v > 0.0));
        for f in 0..m.n_internal_faces() {
            let d = sub(m.neighbour_centre(f), m.cell_centres()[m.owner()[f]]);
            let lean = d[0].abs() / d[2].abs();
            assert!(lean < 3.0, "layers {f} and {}: their centres are {:.1} µm apart along the blade and {:.1} µm across the layers", f + 1, 1e6 * d[0].abs(), 1e6 * d[2].abs());
        }
    }

    /// The three directions of a turned box and its lengths, whichever way it lies.
    #[test]
    fn a_turned_box_shows_its_three_directions_and_lengths() {
        let ways = [[0.36, 0.48, -0.8], [-0.8, 0.6, 0.0], [0.48, 0.64, 0.6]];
        let sizes = [0.5, 10.0, 2.0];
        let faces = (0..3).flat_map(|i| {
            let area = sizes.iter().product::<f64>() / sizes[i];
            [scale(ways[i], area), scale(ways[i], -area)]
        });
        let (short, found) = lengths(faces);
        for (k, i) in [0, 2, 1].into_iter().enumerate() {
            assert!((short[k] - 0.5 / sizes[i]).abs() < 1e-12, "{short:?}");
            assert!((dot(found[k], ways[i]).abs() - 1.0).abs() < 1e-12, "{found:?}");
        }
    }

    /// Flat tetrahedra and pyramids and long tetrahedra have their centre where the volume has it, whatever way they lean: a
    /// quarter of the way from the middle of the base to the top. (A long pyramid is a strip that gets narrower,
    /// with one side over the other.)
    #[test]
    fn a_thin_cell_that_comes_to_a_point_keeps_its_centroid() {
        let base = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.8, 0.0], [0.0, 0.8, 0.0]];
        for top in [[0.4, 0.3, 0.02], [2.5, 0.9, 0.05], [0.5, 0.4, 12.0], [9.0, 0.0, 9.0]] {
            for n in if top[2] < 1.0 { vec![3, 4] } else { vec![3] } {
                let middle = scale(base[..n].iter().fold([0.0; 3], |a, &p| add(a, p)), 1.0 / n as f64);
                let right = add(scale(middle, 0.75), scale(top, 0.25));
                let mut pts = base[..n].to_vec();
                pts.push(top);
                let mut cell = vec![(0..n).rev().collect::<Vec<usize>>()];
                cell.extend((0..n).map(|i| vec![i, (i + 1) % n, n]));
                // as it is, and with a point in the middle of each edge at the base, as where smaller cells lie beside it
                for halved in [false, true] {
                    if halved {
                        pts.extend((0..n).map(|i| scale(add(pts[i], pts[(i + 1) % n]), 0.5)).collect::<Vec<V3>>());
                        cell = vec![(0..n).rev().flat_map(|i| [n + 1 + i, i]).collect()];
                        cell.extend((0..n).map(|i| vec![i, n + 1 + i, (i + 1) % n, n]));
                    }
                    let m = build(pts.clone(), &[cell.clone()], &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap();
                    let off = norm(sub(m.cell_centres()[0], right));
                    assert!(off < 1e-9, "{n} corners under {top:?}: the centre is {off:.3e} m off");
                    let area = if n == 3 { 0.4 } else { 0.8 };
                    assert!((m.cell_volumes()[0] / (area * top[2] / 3.0) - 1.0).abs() < 1e-9);
                }
            }
        }
    }

    /// Where a layer of triangles ends, one or two edges of its last prism have no length left, and the wedge has the shape of a
    /// pyramid or a tetrahedron. It is a part of the layer: its centre is between its two wide faces, under that
    /// of the prism on top of it.
    #[test]
    fn the_wedge_where_a_layer_ends_has_its_centre_between_its_wide_faces() {
        let (t, base) = (0.02, [(0.0, 0.0), (1.0, 0.0), (0.2, 0.9)]);
        for left in [1, 2] {
            // the corners at the wall, those over the wedge (its first `left` edges have a length) and those over the prism
            let mut pts: Vec<V3> = base.iter().map(|&(x, y)| [x, y, 0.0]).collect();
            pts.extend(base[..left].iter().map(|&(x, y)| [x, y, t]));
            pts.extend(base.iter().enumerate().map(|(i, &(x, y))| [x, y, if i < left { 2.0 * t } else { t }]));
            let (over, top) = ([3, if left == 2 { 4 } else { 1 }, 2], [3 + left, 4 + left, 5 + left]);
            let mut wedge = vec![vec![0, 2, 1], over.to_vec()];
            let mut prism = vec![vec![over[0], over[2], over[1]], top.to_vec()];
            for i in 0..3 {
                let j = (i + 1) % 3;
                let mut side = vec![i, j, over[j], over[i]];
                side.dedup();
                if side.len() > 2 && side[0] == *side.last().unwrap() {
                    side.pop();
                }
                if side.len() > 2 {
                    wedge.push(side);
                }
                prism.push(vec![over[i], over[j], top[j], top[i]]);
            }
            assert_eq!(wedge.len(), 3 + left);
            let m = build(pts, &[wedge, prism], &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap();
            let (a, b) = (m.cell_centres()[0], m.cell_centres()[1]);
            let height = t * left as f64 / 6.0;
            assert!(norm(sub(a, [0.4, 0.3, height])) < 0.02 * t, "{left} edges left: the wedge has its centre in {a:?}");
            assert!((0..2).all(|i| (a[i] - b[i]).abs() < 0.02 * t), "{left} edges left: {a:?} under {b:?}");
        }
    }

    /// A thin prism with parallel ends on a triangle of 30, 60 and 90 degrees keeps its centroid.
    #[test]
    fn a_thin_prism_on_a_triangle_has_its_centre_in_its_centroid() {
        for t in [1e-2, 1e-4] {
            let base = [(0.0, 0.0), (1.0, 0.0), (0.0, 3f64.sqrt())];
            let pts: Vec<V3> = [0.0, t].iter().flat_map(|&z| base.map(|(x, y)| [x, y, z])).collect();
            let cell = vec![vec![0, 2, 1], vec![3, 4, 5], vec![0, 1, 4, 3], vec![1, 2, 5, 4], vec![2, 0, 3, 5]];
            let m = build(pts, &[cell], &[PatchSpec::new("wall", PatchKind::Wall)], |_, _| 0).unwrap();
            let off = norm(sub(m.cell_centres()[0], [1.0 / 3.0, 1.0 / 3f64.sqrt(), 0.5 * t]));
            assert!(off < 1e-6 * t, "{t} thick: the centre is {:.3} of the thickness from the centroid", off / t);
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
