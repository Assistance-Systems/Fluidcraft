// SPDX-License-Identifier: AGPL-3.0-or-later
//! Spatial search: which cell holds a point, and is a point inside a closed surface.
//!
//! Used by overset hole cutting and donor search, probes, field initialisation and the mesher.
//!
//! * [`Bvh`]          – a bounding volume hierarchy over axis-aligned boxes (median split).
//! * [`CellIndex`]    – point location in a [`PolyMesh`]: BVH over cell boxes, then an exact
//!   point-in-cell test against the cell's faces.
//! * [`SurfaceIndex`] – inside/outside test against the boundary faces of chosen patches, by ray
//!   parity (three rays, majority vote) over a triangle BVH, with the generalised winding number
//!   as tie breaker. On 2D meshes (with an `Empty` patch) the rays stay in the mesh plane, so an
//!   extruded wall works without front and back faces.
//!
//! Both index types have `locate` and `inside`; `fluidcraft-case` implements its shared
//! `SpatialIndex` contract for them.

use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::{PatchKind, PolyMesh};

/// Axis-aligned box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aabb {
    pub lo: V3,
    pub hi: V3,
}

impl Aabb {
    pub const EMPTY: Aabb = Aabb { lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3] };
    pub fn of_points<'a>(pts: impl IntoIterator<Item = &'a V3>) -> Aabb {
        let mut b = Aabb::EMPTY;
        for p in pts {
            b.grow(*p);
        }
        b
    }
    pub fn grow(&mut self, p: V3) {
        for (k, v) in p.iter().enumerate() {
            self.lo[k] = self.lo[k].min(*v);
            self.hi[k] = self.hi[k].max(*v);
        }
    }
    pub fn union(&self, o: &Aabb) -> Aabb {
        let mut b = *self;
        b.grow(o.lo);
        b.grow(o.hi);
        b
    }
    pub fn inflate(&self, d: f64) -> Aabb {
        Aabb { lo: [self.lo[0] - d, self.lo[1] - d, self.lo[2] - d], hi: [self.hi[0] + d, self.hi[1] + d, self.hi[2] + d] }
    }
    pub fn contains(&self, p: V3) -> bool {
        (0..3).all(|k| p[k] >= self.lo[k] && p[k] <= self.hi[k])
    }
    pub fn centre(&self) -> V3 {
        scale(add(self.lo, self.hi), 0.5)
    }
    pub fn diagonal(&self) -> f64 {
        norm(sub(self.hi, self.lo))
    }
    /// Does the ray `o + t d`, `t ∈ [0, t_max]`, hit the box? (slab test)
    pub fn hit_ray(&self, o: V3, inv_d: V3, t_max: f64) -> bool {
        let (mut t0, mut t1) = (0.0f64, t_max);
        for k in 0..3 {
            let a = (self.lo[k] - o[k]) * inv_d[k];
            let b = (self.hi[k] - o[k]) * inv_d[k];
            let (a, b) = if a <= b { (a, b) } else { (b, a) };
            // NaN (0 * inf) means the ray runs inside the slab plane: no constraint.
            if !a.is_nan() {
                t0 = t0.max(a);
            }
            if !b.is_nan() {
                t1 = t1.min(b);
            }
            if t0 > t1 {
                return false;
            }
        }
        true
    }
}

#[derive(Clone, Debug)]
struct Node {
    bbox: Aabb,
    /// Leaf: items `start .. start + count` of `order`. Inner node (`count == 0`): its children
    /// are `nodes[left]` and `nodes[left + 1]`.
    left: usize,
    start: usize,
    count: usize,
}

/// Bounding volume hierarchy over a list of boxes. Queries return item indices.
#[derive(Clone, Debug)]
pub struct Bvh {
    nodes: Vec<Node>,
    order: Vec<usize>,
    boxes: Vec<Aabb>,
}

const LEAF: usize = 4;

impl Bvh {
    pub fn new(boxes: Vec<Aabb>) -> Bvh {
        let n = boxes.len();
        let mut order: Vec<usize> = (0..n).collect();
        let centres: Vec<V3> = boxes.iter().map(|b| b.centre()).collect();
        let mut nodes = Vec::with_capacity(2 * n / LEAF + 2);
        nodes.push(Node { bbox: Aabb::EMPTY, left: 0, start: 0, count: n });
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let (start, count) = (nodes[i].start, nodes[i].count);
            let items = &mut order[start..start + count];
            let mut bb = Aabb::EMPTY;
            let mut cb = Aabb::EMPTY;
            for &it in items.iter() {
                bb = bb.union(&boxes[it]);
                cb.grow(centres[it]);
            }
            nodes[i].bbox = bb;
            if count <= LEAF {
                continue;
            }
            let ext = sub(cb.hi, cb.lo);
            let axis = if ext[0] >= ext[1] && ext[0] >= ext[2] {
                0
            } else if ext[1] >= ext[2] {
                1
            } else {
                2
            };
            if ext[axis] <= 0.0 {
                continue; // all centres coincide: keep as a (large) leaf
            }
            let mid = count / 2;
            items.select_nth_unstable_by(mid, |a, b| centres[*a][axis].total_cmp(&centres[*b][axis]));
            let left = nodes.len();
            nodes.push(Node { bbox: Aabb::EMPTY, left: 0, start, count: mid });
            nodes.push(Node { bbox: Aabb::EMPTY, left: 0, start: start + mid, count: count - mid });
            nodes[i].left = left;
            nodes[i].count = 0;
            stack.push(left);
            stack.push(left + 1);
        }
        Bvh { nodes, order, boxes }
    }

    pub fn len(&self) -> usize {
        self.boxes.len()
    }
    pub fn is_empty(&self) -> bool {
        self.boxes.is_empty()
    }
    pub fn bounds(&self) -> Aabb {
        self.nodes.first().map(|n| n.bbox).unwrap_or(Aabb::EMPTY)
    }

    /// Visit every item whose box contains `p`. Stop early when `visit` returns `true`.
    pub fn query_point(&self, p: V3, mut visit: impl FnMut(usize) -> bool) -> bool {
        if self.boxes.is_empty() {
            return false;
        }
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let nd = &self.nodes[i];
            if !nd.bbox.contains(p) {
                continue;
            }
            if nd.count > 0 || nd.left == 0 {
                for &it in &self.order[nd.start..nd.start + nd.count] {
                    if self.boxes[it].contains(p) && visit(it) {
                        return true;
                    }
                }
            } else {
                stack.push(nd.left);
                stack.push(nd.left + 1);
            }
        }
        false
    }

    /// Visit every item whose box may be hit by the ray `o + t d`, `t ∈ [0, t_max]`.
    pub fn query_ray(&self, o: V3, d: V3, t_max: f64, mut visit: impl FnMut(usize)) {
        if self.boxes.is_empty() {
            return;
        }
        let inv = [1.0 / d[0], 1.0 / d[1], 1.0 / d[2]];
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let nd = &self.nodes[i];
            if !nd.bbox.hit_ray(o, inv, t_max) {
                continue;
            }
            if nd.count > 0 || nd.left == 0 {
                for &it in &self.order[nd.start..nd.start + nd.count] {
                    if self.boxes[it].hit_ray(o, inv, t_max) {
                        visit(it);
                    }
                }
            } else {
                stack.push(nd.left);
                stack.push(nd.left + 1);
            }
        }
    }

    /// Visit every item whose box overlaps `q`.
    pub fn query_box(&self, q: &Aabb, mut visit: impl FnMut(usize)) {
        if self.boxes.is_empty() {
            return;
        }
        let overlaps = |b: &Aabb| (0..3).all(|k| b.lo[k] <= q.hi[k] && b.hi[k] >= q.lo[k]);
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let nd = &self.nodes[i];
            if !overlaps(&nd.bbox) {
                continue;
            }
            if nd.count > 0 || nd.left == 0 {
                for &it in &self.order[nd.start..nd.start + nd.count] {
                    if overlaps(&self.boxes[it]) {
                        visit(it);
                    }
                }
            } else {
                stack.push(nd.left);
                stack.push(nd.left + 1);
            }
        }
    }
}

/// Point location in a polyhedral mesh.
///
/// Every cell is split into tetrahedra: one per face edge, made of the cell centre, the face
/// centre and the edge's two points. Neighbouring cells split their shared face the same way, so
/// the tetrahedra tile the mesh without gaps or overlaps even where faces are warped, and a point
/// is inside a cell exactly when it is inside one of its tetrahedra (for star-shaped cells, which
/// covers hexahedra, prisms, tetrahedra, pyramids and the mesher's polyhedra).
#[derive(Clone, Debug)]
pub struct CellIndex {
    bvh: Bvh,
    /// Tetrahedra of cell `c`: `tets[tet_start[c] .. tet_start[c + 1]]`, as (face centre, a, b)
    /// with the cell centre as fourth corner.
    tet_start: Vec<usize>,
    tets: Vec<[V3; 3]>,
    centres: Vec<V3>,
    /// Largest cell box diagonal (search radius scale for `locate_nearest`).
    h_max: f64,
}

/// Tolerance of the point-in-cell test, in barycentric units (relative to the tetrahedron).
pub const CELL_TOL: f64 = 1e-10;

impl CellIndex {
    pub fn new(mesh: &PolyMesh) -> CellIndex {
        let pts = mesh.points();
        let fc = mesh.face_centres();
        let n = mesh.n_cells();
        let mut boxes = Vec::with_capacity(n);
        let mut tet_start = Vec::with_capacity(n + 1);
        let mut tets = Vec::new();
        let mut h_max: f64 = 0.0;
        tet_start.push(0);
        for c in 0..n {
            let bb = Aabb::of_points(mesh.cell_points(c).iter().map(|&p| &pts[p]));
            h_max = h_max.max(bb.diagonal());
            boxes.push(bb.inflate(bb.diagonal() * 1e-9));
            for &f in mesh.cell_faces(c) {
                let face = mesh.face(f);
                for i in 0..face.len() {
                    tets.push([fc[f], pts[face[i]], pts[face[(i + 1) % face.len()]]]);
                }
            }
            tet_start.push(tets.len());
        }
        CellIndex { bvh: Bvh::new(boxes), tet_start, tets, centres: mesh.cell_centres().to_vec(), h_max }
    }

    pub fn n_cells(&self) -> usize {
        self.centres.len()
    }

    /// How far `p` lies outside cell `c`, in barycentric units of its nearest tetrahedron
    /// (≤ 0 means inside): the smallest over the tetrahedra of the most negative barycentric
    /// coordinate, negated.
    pub fn outside_by(&self, c: usize, p: V3) -> f64 {
        let x0 = self.centres[c];
        let mut best = f64::INFINITY;
        for t in &self.tets[self.tet_start[c]..self.tet_start[c + 1]] {
            if let Some(b) = barycentric(x0, t[0], t[1], t[2], p) {
                let m = -b.iter().copied().fold(f64::INFINITY, f64::min);
                best = best.min(m);
                if best <= 0.0 {
                    break;
                }
            }
        }
        best
    }

    /// Is `p` inside cell `c`?
    pub fn cell_contains(&self, c: usize, p: V3) -> bool {
        self.outside_by(c, p) <= CELL_TOL
    }

    /// All cells whose box holds `p` (candidates for location).
    pub fn candidates(&self, p: V3) -> Vec<usize> {
        let mut v = Vec::new();
        self.bvh.query_point(p, |c| {
            v.push(c);
            false
        });
        v
    }

    /// The cell holding `p`, if any. On a shared face either neighbour may be returned.
    pub fn locate_strict(&self, p: V3) -> Option<usize> {
        let mut found = None;
        self.bvh.query_point(p, |c| {
            if self.cell_contains(c, p) {
                found = Some(c);
                true
            } else {
                false
            }
        });
        found
    }

    /// Like [`locate_strict`](Self::locate_strict), but a point that falls in a sliver between
    /// cells (warped faces, round-off) is given to the candidate it is least outside of, as long
    /// as that is within `tol` in barycentric units (roughly a fraction of the cell size).
    pub fn locate_nearest(&self, p: V3, tol: f64) -> Option<usize> {
        if let Some(c) = self.locate_strict(p) {
            return Some(c);
        }
        let mut best: Option<(f64, usize)> = None;
        let q = Aabb { lo: p, hi: p }.inflate(tol * self.h_max);
        self.bvh.query_box(&q, |c| {
            let r = self.outside_by(c, p);
            if r <= tol && best.is_none_or(|(b, _)| r < b) {
                best = Some((r, c));
            }
        });
        best.map(|(_, c)| c)
    }

    pub fn centre(&self, c: usize) -> V3 {
        self.centres[c]
    }
    /// All cells whose box overlaps `q`.
    pub fn cells_in_box(&self, q: &Aabb) -> Vec<usize> {
        let mut v = Vec::new();
        self.bvh.query_box(q, |c| v.push(c));
        v
    }
    pub fn bounds(&self) -> Aabb {
        self.bvh.bounds()
    }
}

impl CellIndex {
    /// The cell holding `p` (points on the boundary or in round-off slivers included).
    pub fn locate(&self, p: V3) -> Option<usize> {
        self.locate_nearest(p, 1e-6)
    }
    /// Is `p` inside the meshed domain?
    pub fn inside(&self, p: V3) -> bool {
        self.locate(p).is_some()
    }
}

/// Inside/outside test against a closed surface made of boundary faces of a mesh (or any
/// triangle soup).
#[derive(Clone, Debug)]
pub struct SurfaceIndex {
    tris: Vec<[V3; 3]>,
    bvh: Bvh,
    /// Normal of the 2D plane, if the surface is an extruded 2D wall without end caps.
    plane_normal: Option<V3>,
    diag: f64,
}

impl SurfaceIndex {
    /// The surface formed by the boundary faces of the named patches. On a 2D mesh (one with an
    /// `Empty` patch) the test works in the mesh plane.
    pub fn from_patches(mesh: &PolyMesh, patches: &[&str]) -> SurfaceIndex {
        let pts = mesh.points();
        let fc = mesh.face_centres();
        let mut tris = Vec::new();
        for p in mesh.patches().iter().filter(|p| patches.contains(&p.name.as_str())) {
            for f in p.faces() {
                let face = mesh.face(f);
                if face.len() == 3 {
                    tris.push([pts[face[0]], pts[face[1]], pts[face[2]]]);
                } else {
                    for i in 0..face.len() {
                        tris.push([fc[f], pts[face[i]], pts[face[(i + 1) % face.len()]]]);
                    }
                }
            }
        }
        let plane_normal = mesh.patches().iter().find(|p| p.kind == PatchKind::Empty && p.len > 0).map(|p| {
            let s = mesh.face_areas()[p.start];
            scale(s, 1.0 / norm(s))
        });
        SurfaceIndex::from_triangles(tris, plane_normal)
    }

    /// A surface from triangles. `plane_normal` makes the test two-dimensional (rays stay
    /// perpendicular to it), for extruded surfaces without end caps.
    pub fn from_triangles(tris: Vec<[V3; 3]>, plane_normal: Option<V3>) -> SurfaceIndex {
        let boxes: Vec<Aabb> = tris.iter().map(|t| Aabb::of_points(t.iter())).collect();
        let bvh = Bvh::new(boxes);
        let diag = bvh.bounds().diagonal();
        SurfaceIndex { tris, bvh, plane_normal, diag }
    }

    pub fn n_triangles(&self) -> usize {
        self.tris.len()
    }
    pub fn bounds(&self) -> Aabb {
        self.bvh.bounds()
    }

    /// Ray directions: three fixed, irrational-ish directions (unlikely to graze edges).
    fn directions(&self) -> [V3; 3] {
        let base = [[0.5773, 0.6123, 0.5401], [-0.7013, 0.1234, 0.6964], [0.2301, -0.8812, 0.4129]];
        match self.plane_normal {
            None => base.map(|d| scale(d, 1.0 / norm(d))),
            Some(n) => base.map(|d| {
                let t = sub(d, scale(n, dot(d, n)));
                scale(t, 1.0 / norm(t))
            }),
        }
    }

    /// Number of surface crossings of the ray from `p` along `d`; `None` if the ray grazes an
    /// edge or vertex (ambiguous).
    fn crossings(&self, p: V3, d: V3) -> Option<usize> {
        let t_max = 4.0 * self.diag + norm(sub(p, self.bvh.bounds().centre())) * 2.0;
        let mut count = 0;
        let mut ambiguous = false;
        self.bvh.query_ray(p, d, t_max, |i| {
            if ambiguous {
                return;
            }
            match ray_triangle(p, d, &self.tris[i]) {
                Hit::Yes => count += 1,
                Hit::No => {}
                Hit::Edge => ambiguous = true,
            }
        });
        if ambiguous {
            None
        } else {
            Some(count)
        }
    }

    /// Generalised winding number: the solid angle the surface subtends at `p`, over 4π
    /// (1 inside a closed, outward-oriented surface, 0 outside, ±½ on it; robust to small holes).
    /// Meaningless for an open extruded 2D wall, so 2D tests use ray parity only.
    pub fn winding_number(&self, p: V3) -> f64 {
        let mut w = 0.0;
        for t in &self.tris {
            let a = sub(t[0], p);
            let b = sub(t[1], p);
            let c = sub(t[2], p);
            let (la, lb, lc) = (norm(a), norm(b), norm(c));
            let num = dot(a, cross(b, c));
            let den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
            w += 2.0 * num.atan2(den);
        }
        w / (4.0 * std::f64::consts::PI)
    }
}

impl SurfaceIndex {
    /// Is `p` inside the closed surface?
    pub fn inside(&self, p: V3) -> bool {
        if self.tris.is_empty() || !self.bvh.bounds().inflate(1e-12 * self.diag).contains(p) {
            return false;
        }
        let mut votes = 0;
        let mut decided = 0;
        for d in self.directions() {
            if let Some(n) = self.crossings(p, d) {
                decided += 1;
                if n % 2 == 1 {
                    votes += 1;
                }
            }
        }
        if decided == 0 || 2 * votes == decided {
            return self.plane_normal.is_none() && self.winding_number(p) > 0.5;
        }
        2 * votes > decided
    }
}

enum Hit {
    Yes,
    No,
    Edge,
}

/// Möller–Trumbore ray/triangle test for `t > 0`; reports hits within a small tolerance of an
/// edge as ambiguous.
fn ray_triangle(o: V3, d: V3, t: &[V3; 3]) -> Hit {
    let e1 = sub(t[1], t[0]);
    let e2 = sub(t[2], t[0]);
    let pv = cross(d, e2);
    let det = dot(e1, pv);
    let scale_ = norm(e1) * norm(e2);
    if det.abs() <= 1e-14 * scale_ {
        return Hit::No; // parallel (an in-plane ray of a 2D wall misses the end-cap-free surface)
    }
    let inv = 1.0 / det;
    let tv = sub(o, t[0]);
    let u = dot(tv, pv) * inv;
    let qv = cross(tv, e1);
    let v = dot(d, qv) * inv;
    let dist = dot(e2, qv) * inv;
    const E: f64 = 1e-10;
    if dist <= 0.0 || u < -E || v < -E || u + v > 1.0 + E {
        return Hit::No;
    }
    if u < E || v < E || u + v > 1.0 - E {
        return Hit::Edge;
    }
    Hit::Yes
}

/// Barycentric coordinates of `p` in the tetrahedron `a b c d`, or `None` if it is degenerate.
pub fn barycentric(a: V3, b: V3, c: V3, d: V3, p: V3) -> Option<[f64; 4]> {
    let (ab, ac, ad, ap) = (sub(b, a), sub(c, a), sub(d, a), sub(p, a));
    let vol = dot(ab, cross(ac, ad));
    let scale_ = norm(ab) * norm(ac) * norm(ad);
    if vol.abs() <= 1e-14 * scale_ {
        return None;
    }
    let l1 = dot(ap, cross(ac, ad)) / vol;
    let l2 = dot(ab, cross(ap, ad)) / vol;
    let l3 = dot(ab, cross(ac, ap)) / vol;
    Some([1.0 - l1 - l2 - l3, l1, l2, l3])
}
