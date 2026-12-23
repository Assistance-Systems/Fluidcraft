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
//!   extruded wall works without front and back faces. The triangles of a file are looked over
//!   first ([`crate::shells`]): solids that overlap make their union, and a surface with holes is
//!   judged by its winding number.
//!
//! Both index types have `locate` and `inside`; `fluidcraft-case` implements its shared
//! `SpatialIndex` contract for them.

use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::shells::Shells;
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
    /// How each triangle counts where a ray crosses it; empty: all by parity.
    counts: Vec<Count>,
    /// The shells with holes, when the way their triangles face can be relied on.
    open: Option<Winding>,
}

/// How a triangle counts where a ray crosses it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Count {
    /// By its direction: the way the triangle faces, 1 outwards as wound.
    Way(i8),
    /// By number: inside after an odd one.
    Parity,
    /// Not at all.
    Skip,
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
        SurfaceIndex::new(tris, plane_normal, vec![], None)
    }

    /// A surface from triangles, such as a part's from a file. `plane_normal` makes the test
    /// two-dimensional (rays stay perpendicular to it), for extruded surfaces without end caps.
    pub fn from_triangles(tris: Vec<[V3; 3]>, plane_normal: Option<V3>) -> SurfaceIndex {
        if plane_normal.is_some() {
            return SurfaceIndex::new(tris, plane_normal, vec![], None);
        }
        let shells = Shells::of(&tris);
        SurfaceIndex::from_shells(tris, &shells)
    }

    /// A surface from triangles whose shells are known.
    pub fn from_shells(tris: Vec<[V3; 3]>, shells: &Shells) -> SurfaceIndex {
        let count = |(&side, &open): (&i8, &bool)| match (side, open) {
            (0, _) => Count::Skip,
            (_, true) if shells.outwards => Count::Skip,
            (_, true) => Count::Parity,
            (s, false) => Count::Way(s),
        };
        let counts = shells.side.iter().zip(&shells.open).map(count).collect();
        let open = (shells.outwards && shells.has_open()).then(|| {
            let turned = |((t, &s), _): ((&[V3; 3], &i8), &bool)| if s < 0 { [t[0], t[2], t[1]] } else { *t };
            Winding::new(tris.iter().zip(&shells.side).zip(&shells.open).filter(|((_, &s), &o)| o && s != 0).map(turned).collect())
        });
        SurfaceIndex::new(tris, None, counts, open)
    }

    fn new(tris: Vec<[V3; 3]>, plane_normal: Option<V3>, counts: Vec<Count>, open: Option<Winding>) -> SurfaceIndex {
        let boxes: Vec<Aabb> = tris.iter().map(|t| Aabb::of_points(t.iter())).collect();
        let bvh = Bvh::new(boxes);
        let diag = bvh.bounds().diagonal();
        SurfaceIndex { tris, bvh, plane_normal, diag, counts, open }
    }

    fn count(&self, triangle: usize) -> Count {
        self.counts.get(triangle).copied().unwrap_or(Count::Parity)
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

    /// Whether the crossings of the ray from `p` along `d` say that `p` is inside; `None` if the
    /// ray grazes an edge or vertex (ambiguous).
    fn ray_says(&self, p: V3, d: V3) -> Option<bool> {
        let t_max = 4.0 * self.diag + norm(sub(p, self.bvh.bounds().centre())) * 2.0;
        let (mut odd, mut winding) = (false, 0i32);
        let mut ambiguous = false;
        self.bvh.query_ray(p, d, t_max, |i| {
            let count = self.count(i);
            if ambiguous || count == Count::Skip {
                return;
            }
            match (ray_triangle(p, d, &self.tris[i]), count) {
                (Hit::Yes(out), Count::Way(side)) => winding += i32::from(out * side),
                (Hit::Yes(_), _) => odd = !odd,
                (Hit::No, _) => {}
                (Hit::Edge, _) => ambiguous = true,
            }
        });
        (!ambiguous).then_some(odd || winding != 0)
    }

    /// How far `p` is into the shells with holes, by their winding number: 1 deep inside, 0 far
    /// outside, a half on the surface and on the lids over its holes. `None` where there are none,
    /// or the way their triangles face says nothing.
    pub fn depth(&self, p: V3) -> Option<f64> {
        self.open.as_ref().map(|o| o.at(p, 4.0))
    }

    /// Where between `a`, in the flow, and `b`, in the solid, an open shell is closed over its hole,
    /// as a share of the way: its winding number is a half there. Where it is less at both ends or
    /// more at both, the lid is at the end it is nearest to. `None` far from the shell.
    pub fn lid(&self, a: V3, b: V3) -> Option<f64> {
        let open = self.open.as_ref()?;
        let at = |t: f64| open.at(add(a, scale(sub(b, a), t)), 4.0) - 0.5;
        let ((mut lo, mut f_lo), (mut hi, mut f_hi)) = ((0.0, at(0.0)), (1.0, at(1.0)));
        if f_hi < -0.45 {
            return None;
        }
        match (f_lo > 0.0, f_hi > 0.0) {
            (false, true) => {}
            (false, false) => return Some(1.0),
            (true, true) => return Some(0.0),
            (true, false) => return None,
        }
        // false position, halving the weight of an end that stays (the Illinois rule)
        let mut kept = 0;
        for _ in 0..8 {
            let t = (lo * f_hi - hi * f_lo) / (f_hi - f_lo);
            let f = at(t);
            if f.abs() < 1e-3 || hi - lo < 1e-3 {
                return Some(t);
            }
            if f > 0.0 {
                (hi, f_hi) = (t, f);
                if kept == 1 {
                    f_lo *= 0.5;
                }
                kept = 1;
            } else {
                (lo, f_lo) = (t, f);
                if kept == -1 {
                    f_hi *= 0.5;
                }
                kept = -1;
            }
        }
        Some(0.5 * (lo + hi))
    }

    /// How far from `p` along the unit vector `d` the surface is, up to `reach`.
    pub fn first_hit(&self, p: V3, d: V3, reach: f64) -> Option<f64> {
        let mut nearest = None;
        self.bvh.query_ray(p, d, reach, |i| {
            if self.count(i) != Count::Skip || self.open.is_some() {
                if let Some(t) = distance(p, d, &self.tris[i]).filter(|&t| t <= nearest.unwrap_or(reach)) {
                    nearest = Some(t);
                }
            }
        });
        nearest
    }

    /// Generalised winding number: the solid angle the surface subtends at `p`, over 4π
    /// (1 inside a closed, outward-oriented surface, 0 outside, ±½ on it; robust to small holes).
    /// Meaningless for an open extruded 2D wall, so 2D tests use ray parity only.
    pub fn winding_number(&self, p: V3) -> f64 {
        let mut w = 0.0;
        for (i, t) in self.tris.iter().enumerate() {
            w += match self.count(i) {
                Count::Way(side) => f64::from(side) * solid_angle(p, t),
                Count::Parity => solid_angle(p, t),
                Count::Skip => 0.0,
            };
        }
        w / (4.0 * std::f64::consts::PI) + self.open.as_ref().map_or(0.0, |o| o.at(p, 2.0))
    }
}

/// The solid angle of triangle `t` seen from `p`, positive from behind (from the inside, when `t`
/// faces outwards).
pub(crate) fn solid_angle(p: V3, t: &[V3; 3]) -> f64 {
    let a = sub(t[0], p);
    let b = sub(t[1], p);
    let c = sub(t[2], p);
    let (la, lb, lc) = (norm(a), norm(b), norm(c));
    let num = dot(a, cross(b, c));
    let den = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
    2.0 * num.atan2(den)
}

/// The winding number of a surface with holes, for many points: triangles that are far away for
/// their extent count together, as one flat piece (G. Barill, N. G. Dickson, R. Schmidt,
/// D. I. W. Levin, A. Jacobson (2018), *Fast winding numbers for soups and clouds*, ACM Trans.
/// Graph. 37(4) 43; their first-order terms).
#[derive(Clone, Debug)]
struct Winding {
    tris: Vec<[V3; 3]>,
    bvh: Bvh,
    /// For each node of `bvh` its triangles as one: their area vector, centre and reach from it.
    far: Vec<(V3, V3, f64)>,
}

impl Winding {
    fn new(tris: Vec<[V3; 3]>) -> Winding {
        let bvh = Bvh::new(tris.iter().map(|t| Aabb::of_points(t.iter())).collect());
        // (area vector, area, area × centre) of each node, from the leaves up: a node's children
        // come after it
        let mut sums = vec![([0.0; 3], 0.0, [0.0; 3]); bvh.nodes.len()];
        for (i, nd) in bvh.nodes.iter().enumerate().rev() {
            let mut sum = ([0.0; 3], 0.0, [0.0; 3]);
            let mut take = |(v, a, ac): (V3, f64, V3)| sum = (add(sum.0, v), sum.1 + a, add(sum.2, ac));
            if nd.left == 0 {
                for &t in &bvh.order[nd.start..nd.start + nd.count] {
                    let [a, b, c] = tris[t];
                    let v = scale(cross(sub(b, a), sub(c, a)), 0.5);
                    take((v, norm(v), scale(add(add(a, b), c), norm(v) / 3.0)));
                }
            } else {
                take(sums[nd.left]);
                take(sums[nd.left + 1]);
            }
            sums[i] = sum;
        }
        let far = bvh
            .nodes
            .iter()
            .zip(sums)
            .map(|(nd, (v, a, ac))| {
                let c = if a > 0.0 { scale(ac, 1.0 / a) } else { nd.bbox.centre() };
                (v, c, norm([0, 1, 2].map(|k| (nd.bbox.hi[k] - c[k]).max(c[k] - nd.bbox.lo[k]))))
            })
            .collect();
        Winding { tris, bvh, far }
    }

    /// The winding number at `p`. A node's triangles count as one from `far` times its reach on:
    /// 2 gives a few hundredths, 4 a few thousandths in three times the time.
    fn at(&self, p: V3, far: f64) -> f64 {
        let mut w = 0.0;
        let mut stack = vec![0usize];
        while let Some(i) = stack.pop() {
            let (area, centre, reach) = self.far[i];
            let d = sub(centre, p);
            let r = norm(d);
            let nd = &self.bvh.nodes[i];
            if r > far * reach {
                w += dot(area, d) / (r * r * r);
            } else if nd.left == 0 {
                w += self.bvh.order[nd.start..nd.start + nd.count].iter().map(|&t| solid_angle(p, &self.tris[t])).sum::<f64>();
            } else {
                stack.extend([nd.left, nd.left + 1]);
            }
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
        if self.open.as_ref().is_some_and(|o| o.at(p, 2.0) > 0.5) {
            return true;
        }
        let mut votes = 0;
        let mut decided = 0;
        for d in self.directions() {
            if let Some(inside) = self.ray_says(p, d) {
                decided += 1;
                votes += usize::from(inside);
            }
            if votes == 2 || decided - votes == 2 {
                break; // the third ray cannot change it
            }
        }
        if decided == 0 || 2 * votes == decided {
            return self.plane_normal.is_none() && self.winding_number(p) > 0.5;
        }
        2 * votes > decided
    }
}

enum Hit {
    /// Through the triangle: 1 along the way it faces (out of a solid), −1 against it.
    Yes(i8),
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
    // `det` is the ray's direction against the normal
    Hit::Yes(if det < 0.0 { 1 } else { -1 })
}

/// Where the ray from `o` along `d` meets triangle `t`, its edges included: the distance in `d`s.
fn distance(o: V3, d: V3, t: &[V3; 3]) -> Option<f64> {
    let (e1, e2) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let pv = cross(d, e2);
    let det = dot(e1, pv);
    if det.abs() <= 1e-14 * norm(e1) * norm(e2) {
        return None;
    }
    let tv = sub(o, t[0]);
    let qv = cross(tv, e1);
    let (u, v, dist) = (dot(tv, pv) / det, dot(d, qv) / det, dot(e2, qv) / det);
    const E: f64 = 1e-9;
    (dist > 0.0 && u >= -E && v >= -E && u + v <= 1.0 + E).then_some(dist)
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
