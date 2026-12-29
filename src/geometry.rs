//! Grid description, analytic shapes and triangle meshes.
//!
//! Every shape answers two questions: is a point inside the solid, and where along a lattice
//! link does the surface cut it. The second answer gives the exact wall distance `q` used by the
//! interpolated bounce-back, which is what makes curved walls accurate on a cartesian grid.

use fluidcraft_mesh::search::SurfaceIndex;
use fluidcraft_mesh::shells::Shells;
use rayon::prelude::*;
use std::collections::HashMap;
use std::ops::Range;
use std::sync::OnceLock;

pub type V3 = [f64; 3];

#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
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

/// The point a fraction `t` of the way from `a` to `b`.
#[inline]
pub(crate) fn along(a: V3, b: V3, t: f64) -> V3 {
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}

/// `a` at length one; `None` for a vector without a length.
pub(crate) fn unit(a: V3) -> Option<V3> {
    let l = dot(a, a).sqrt();
    (l > 0.0 && l.is_finite()).then(|| a.map(|x| x / l))
}

/// A uniform cartesian grid. Cell `(x, y, z)` has its centre at `origin + (x, y, z) * dx`.
#[derive(Clone, Copy, Debug)]
pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub origin: V3,
    pub dx: f64,
}

impl Grid {
    pub fn new(dims: [usize; 3], origin: V3, dx: f64) -> Self {
        Grid { nx: dims[0], ny: dims[1], nz: dims[2], origin, dx }
    }
    /// How many cells; the most a number holds when it is more, so that a grid far too large can
    /// be told from one that fits.
    #[inline]
    pub fn n(&self) -> usize {
        self.nx.saturating_mul(self.ny).saturating_mul(self.nz)
    }
    #[inline]
    pub fn dims(&self) -> [usize; 3] {
        [self.nx, self.ny, self.nz]
    }
    #[inline]
    pub fn idx(&self, x: usize, y: usize, z: usize) -> usize {
        x + self.nx * (y + self.ny * z)
    }
    #[inline]
    pub fn coords3(&self, idx: usize) -> [usize; 3] {
        let x = idx % self.nx;
        let r = idx / self.nx;
        [x, r % self.ny, r / self.ny]
    }
    #[inline]
    pub fn center(&self, x: usize, y: usize, z: usize) -> V3 {
        [
            self.origin[0] + x as f64 * self.dx,
            self.origin[1] + y as f64 * self.dx,
            self.origin[2] + z as f64 * self.dx,
        ]
    }
    /// Inclusive index range of cell centres lying in `[lo, hi]` along axis `a`.
    pub fn range(&self, a: usize, lo: f64, hi: f64) -> Option<(usize, usize)> {
        let n = self.dims()[a] as i64;
        let o = self.origin[a];
        let i0 = if lo.is_finite() { ((lo - o) / self.dx).ceil() as i64 } else { 0 };
        let i1 = if hi.is_finite() { ((hi - o) / self.dx).floor() as i64 } else { n - 1 };
        let (i0, i1) = (i0.max(0), i1.min(n - 1));
        if i0 > i1 {
            None
        } else {
            Some((i0 as usize, i1 as usize))
        }
    }
}

pub trait Shape: Send + Sync {
    /// True if `p` lies inside the solid.
    fn inside(&self, p: V3) -> bool;
    /// Fraction `t ∈ [0, 1]` along the segment `a → b` where it first crosses the surface
    /// (`a` is in the fluid, `b` in the solid).
    fn hit(&self, a: V3, b: V3) -> Option<f64>;
    /// Axis-aligned bounds of the solid (may be infinite).
    fn bounds(&self) -> (V3, V3);
    /// Names of the surfaces wall links can be placed on; empty: none.
    fn surface_names(&self) -> &[String] {
        &[]
    }
    /// Index into `surface_names()` of the surface the segment `a → b` first crosses.
    fn hit_surface(&self, _a: V3, _b: V3) -> Option<u32> {
        None
    }
    /// The unit normal, either way round, of the surface where the segment `a → b` first crosses it (`None`: not known).
    fn hit_normal(&self, _a: V3, _b: V3) -> Option<V3> {
        None
    }
    /// Build acceleration structures for a given grid (optional).
    fn prepare(&self, _grid: &Grid) {}
    /// Indices of all cells whose centre is inside the solid.
    fn voxelize(&self, grid: &Grid) -> Vec<usize> {
        let (lo, hi) = self.bounds();
        let (Some((x0, x1)), Some((y0, y1)), Some((z0, z1))) =
            (grid.range(0, lo[0], hi[0]), grid.range(1, lo[1], hi[1]), grid.range(2, lo[2], hi[2]))
        else {
            return Vec::new();
        };
        (z0..=z1)
            .into_par_iter()
            .flat_map_iter(|z| {
                let mut v = Vec::new();
                for y in y0..=y1 {
                    for x in x0..=x1 {
                        if self.inside(grid.center(x, y, z)) {
                            v.push(grid.idx(x, y, z));
                        }
                    }
                }
                v
            })
            .collect()
    }
}

/// Solid sphere.
pub struct Sphere {
    pub c: V3,
    pub r: f64,
}

impl Shape for Sphere {
    fn inside(&self, p: V3) -> bool {
        let d = sub(p, self.c);
        dot(d, d) < self.r * self.r
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        let d = sub(b, a);
        let m = sub(a, self.c);
        let qa = dot(d, d);
        let qb = 2.0 * dot(m, d);
        let qc = dot(m, m) - self.r * self.r;
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 {
            return None;
        }
        let t = (-qb - disc.sqrt()) / (2.0 * qa);
        (-1e-12..=1.0 + 1e-12).contains(&t).then_some(t.clamp(0.0, 1.0))
    }
    fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
        let t = self.hit(a, b)?;
        unit(sub(along(a, b, t), self.c))
    }
    fn bounds(&self) -> (V3, V3) {
        let r = self.r;
        ([self.c[0] - r, self.c[1] - r, self.c[2] - r], [self.c[0] + r, self.c[1] + r, self.c[2] + r])
    }
}

/// Infinite circular cylinder along the z axis.
pub struct Cylinder {
    pub cx: f64,
    pub cy: f64,
    pub r: f64,
}

impl Shape for Cylinder {
    fn inside(&self, p: V3) -> bool {
        let (dx, dy) = (p[0] - self.cx, p[1] - self.cy);
        dx * dx + dy * dy < self.r * self.r
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        let d = [b[0] - a[0], b[1] - a[1]];
        let m = [a[0] - self.cx, a[1] - self.cy];
        let qa = d[0] * d[0] + d[1] * d[1];
        if qa == 0.0 {
            return None;
        }
        let qb = 2.0 * (m[0] * d[0] + m[1] * d[1]);
        let qc = m[0] * m[0] + m[1] * m[1] - self.r * self.r;
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < 0.0 {
            return None;
        }
        let t = (-qb - disc.sqrt()) / (2.0 * qa);
        (-1e-12..=1.0 + 1e-12).contains(&t).then_some(t.clamp(0.0, 1.0))
    }
    fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
        let p = along(a, b, self.hit(a, b)?);
        unit([p[0] - self.cx, p[1] - self.cy, 0.0])
    }
    fn bounds(&self) -> (V3, V3) {
        (
            [self.cx - self.r, self.cy - self.r, f64::NEG_INFINITY],
            [self.cx + self.r, self.cy + self.r, f64::INFINITY],
        )
    }
}

/// Axis-aligned box; use infinite bounds for a prism that spans the domain.
pub struct Cuboid {
    pub lo: V3,
    pub hi: V3,
}

impl Shape for Cuboid {
    fn inside(&self, p: V3) -> bool {
        (0..3).all(|a| p[a] > self.lo[a] && p[a] < self.hi[a])
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        let d = sub(b, a);
        let (mut t0, mut t1) = (f64::NEG_INFINITY, f64::INFINITY);
        for k in 0..3 {
            if d[k] == 0.0 {
                if a[k] <= self.lo[k] || a[k] >= self.hi[k] {
                    return None;
                }
            } else {
                let (u, v) = ((self.lo[k] - a[k]) / d[k], (self.hi[k] - a[k]) / d[k]);
                t0 = t0.max(u.min(v));
                t1 = t1.min(u.max(v));
            }
        }
        (t0 <= t1 && (-1e-12..=1.0 + 1e-12).contains(&t0)).then_some(t0.clamp(0.0, 1.0))
    }
    fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
        let p = along(a, b, self.hit(a, b)?);
        // of the six planes, the one the point lies on
        let off = |k: usize| (p[k] - self.lo[k]).abs().min((p[k] - self.hi[k]).abs());
        let k = (0..3).filter(|&k| a[k] != b[k]).min_by(|&j, &k| off(j).total_cmp(&off(k)))?;
        Some(std::array::from_fn(|i| if i == k { 1.0 } else { 0.0 }))
    }
    fn bounds(&self) -> (V3, V3) {
        (self.lo, self.hi)
    }
}

/// Half-space `n · p > d` (solid side).
pub struct HalfSpace {
    pub n: V3,
    pub d: f64,
}

impl Shape for HalfSpace {
    fn inside(&self, p: V3) -> bool {
        dot(self.n, p) > self.d
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        let den = dot(self.n, sub(b, a));
        if den.abs() < 1e-300 {
            return None;
        }
        let t = (self.d - dot(self.n, a)) / den;
        (-1e-12..=1.0 + 1e-12).contains(&t).then_some(t.clamp(0.0, 1.0))
    }
    fn hit_normal(&self, _a: V3, _b: V3) -> Option<V3> {
        unit(self.n)
    }
    fn bounds(&self) -> (V3, V3) {
        let mut lo = [f64::NEG_INFINITY; 3];
        let mut hi = [f64::INFINITY; 3];
        let nz: Vec<usize> = (0..3).filter(|&a| self.n[a] != 0.0).collect();
        if nz.len() == 1 {
            let a = nz[0];
            let v = self.d / self.n[a];
            if self.n[a] > 0.0 {
                lo[a] = v;
            } else {
                hi[a] = v;
            }
        }
        (lo, hi)
    }
}

/// Triangle mesh of one or more solids (e.g. from STL). Voxelised along grid lines, counting each
/// crossing with the way its triangle faces, so solids that overlap make their union; a surface
/// with holes is closed over them as well as its grid lines and its winding number can tell
/// ([`fluidcraft_mesh::shells`]). Wall distances by exact segment/triangle intersection.
pub struct TriMesh {
    pub tris: Vec<[V3; 3]>,
    lo: V3,
    hi: V3,
    buckets: OnceLock<Buckets>,
    /// Per triangle an index into `group_names`; empty: the mesh has no named surfaces.
    tri_group: Vec<u32>,
    group_names: Vec<String>,
    /// Per triangle whether it belongs to a solid ([`TriMesh::with_solids`]); empty: none does.
    solid: Vec<bool>,
    /// The parts of the mesh ([`TriMesh::with_parts`]); empty: it is one part.
    parts: Vec<Range<usize>>,
    interior: OnceLock<Interior>,
}

/// Where the inside of a [`TriMesh`] is.
struct Interior {
    /// Per triangle the way it faces: 1 outwards as wound, −1 the other way, 0 for one that says
    /// nothing or belongs to an open shell.
    side: Vec<i8>,
    /// The open shells, those of a part together.
    open: Vec<OpenShells>,
}

/// A part's shells with holes.
struct OpenShells {
    /// Their triangles, facing outwards when `outwards`.
    tris: Vec<[V3; 3]>,
    /// Whether the way they face can be relied on.
    outwards: bool,
    index: SurfaceIndex,
}

struct Buckets {
    origin: V3,
    dx: f64,
    map: HashMap<(i32, i32, i32), Vec<u32>>,
}

impl TriMesh {
    pub fn new(tris: Vec<[V3; 3]>) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for t in &tris {
            for v in t {
                for a in 0..3 {
                    lo[a] = lo[a].min(v[a]);
                    hi[a] = hi[a].max(v[a]);
                }
            }
        }
        TriMesh { tris, lo, hi, buckets: OnceLock::new(), tri_group: vec![], group_names: vec![], solid: vec![], parts: vec![], interior: OnceLock::new() }
    }

    /// Names the mesh's surfaces: `tri_group[i]` is the index into `names` of triangle `i`'s surface.
    /// Panics unless there is one index per triangle and every index is below `names.len()`.
    pub fn with_groups(mut self, tri_group: Vec<u32>, names: Vec<String>) -> Self {
        assert_eq!(tri_group.len(), self.tris.len(), "one surface index per triangle");
        assert!(tri_group.iter().all(|&g| (g as usize) < names.len()), "surface index out of range");
        self.tri_group = tri_group;
        self.group_names = names;
        self
    }

    /// Takes the triangles of `ranges` as solids of their own: each range is one or more closed,
    /// outward-wound solids, which may overlap each other or share faces (buildings from a map).
    /// The inside of the solids is where the winding number is not zero, their union. They are
    /// taken as they are, without looking for triangles to mend.
    pub fn with_solids(mut self, ranges: &[Range<usize>]) -> Self {
        if ranges.iter().all(|r| r.is_empty()) {
            self.solid.clear();
            return self;
        }
        self.solid = vec![false; self.tris.len()];
        for r in ranges {
            self.solid[r.clone()].fill(true);
        }
        self
    }

    fn is_solid(&self, triangle: usize) -> bool {
        self.solid.get(triangle).copied().unwrap_or(false)
    }

    /// Takes the triangles of each of `ranges` as a part of its own: what is wrong with one (a
    /// hole, triangles that face inwards) does not change how the others are read. Triangles in no
    /// range are one more part.
    pub fn with_parts(mut self, ranges: &[Range<usize>]) -> Self {
        self.parts = ranges.to_vec();
        self
    }

    fn interior(&self) -> &Interior {
        self.interior.get_or_init(|| {
            let n = self.tris.len();
            let mut part = vec![0u32; n];
            for (k, r) in self.parts.iter().enumerate() {
                part[r.clone()].fill(k as u32 + 1);
            }
            let mut members: Vec<Vec<usize>> = vec![vec![]; self.parts.len() + 1];
            for t in (0..n).filter(|&t| !self.is_solid(t)) {
                members[part[t] as usize].push(t);
            }
            let mut side: Vec<i8> = (0..n).map(|t| i8::from(self.is_solid(t))).collect();
            let mut open = vec![];
            for m in members.into_iter().filter(|m| !m.is_empty()) {
                let shells = Shells::of(&m.iter().map(|&t| self.tris[t]).collect::<Vec<_>>());
                for (&t, (&s, &o)) in m.iter().zip(shells.side.iter().zip(&shells.open)) {
                    side[t] = if o { 0 } else { s };
                }
                if shells.has_open() {
                    let mine = m.iter().zip(shells.side.iter().zip(&shells.open)).filter(|(_, (&s, &o))| o && s != 0);
                    let tris: Vec<[V3; 3]> = mine.map(|(&t, (&s, _))| if s < 0 { [self.tris[t][0], self.tris[t][2], self.tris[t][1]] } else { self.tris[t] }).collect();
                    let all = Shells { side: vec![1; tris.len()], open: vec![true; tris.len()], ..shells };
                    open.push(OpenShells { index: SurfaceIndex::from_shells(tris.clone(), &all), tris, outwards: all.outwards });
                }
            }
            Interior { side, open }
        })
    }

    /// The surface of a triangle, an index into the names; `None` when the mesh has none.
    pub fn group_of(&self, triangle: usize) -> Option<usize> {
        self.tri_group.get(triangle).map(|&g| g as usize)
    }

    /// The same mesh with no named surfaces.
    pub fn without_groups(mut self) -> Self {
        self.tri_group.clear();
        self.group_names.clear();
        self
    }

    /// Scale about the origin, then translate. Named surfaces are kept.
    pub fn transformed(self, scale: f64, offset: V3) -> Self {
        let TriMesh { tris, tri_group, group_names, solid, parts, .. } = self;
        let tris = tris.into_iter().map(|t| t.map(|v| [v[0] * scale + offset[0], v[1] * scale + offset[1], v[2] * scale + offset[2]])).collect();
        let mut m = TriMesh::new(tris);
        m.tri_group = tri_group;
        m.group_names = group_names;
        m.solid = solid;
        m.parts = parts;
        m
    }

    /// Enclosed volume (divergence theorem; sign-independent).
    pub fn volume(&self) -> f64 {
        self.tris.iter().map(|t| dot(t[0], cross(t[1], t[2]))).sum::<f64>().abs() / 6.0
    }

    pub fn aabb(&self) -> (V3, V3) {
        (self.lo, self.hi)
    }

    /// Which of its named surfaces each triangle is on; empty when it has none.
    pub(crate) fn groups(&self) -> &[u32] {
        &self.tri_group
    }

    fn key(origin: V3, dx: f64, p: V3) -> (i32, i32, i32) {
        (
            ((p[0] - origin[0]) / dx).round() as i32,
            ((p[1] - origin[1]) / dx).round() as i32,
            ((p[2] - origin[2]) / dx).round() as i32,
        )
    }

    /// The nearest triangle the segment `a → b` crosses, wherever it starts and however long it is; of several at the same
    /// distance, the first in the mesh.
    fn nearest(&self, a: V3, b: V3) -> Option<usize> {
        let d = sub(b, a);
        let mut best: Option<(f64, usize)> = None;
        let mut look = |i: usize| {
            if let Some(t) = seg_tri(a, d, &self.tris[i]).filter(|t| best.is_none_or(|(b, _)| *t < b)) {
                best = Some((t, i));
            }
        };
        match self.buckets.get() {
            Some(bk) => {
                // (a bucket has all that a link from the middle of its cell can meet, and no more: it takes the next ones too
                // for a segment that is longer, or starts between the cells)
                let pieces = (d.iter().fold(0.0, |m: f64, v| m.max(v.abs())) / bk.dx - 1e-6).ceil().max(1.0);
                for k in 0..=pieces as usize {
                    let at = along(a, b, k as f64 / pieces);
                    bk.map.get(&TriMesh::key(bk.origin, bk.dx, at)).into_iter().flatten().for_each(|&i| look(i as usize));
                }
            }
            None => (0..self.tris.len()).for_each(look),
        }
        best.map(|(_, i)| i)
    }
}

/// Where the ray `(·, py, pz)` along +x pierces triangle `t`, if it does: the x-coordinate, and
/// how the number of solids around the ray changes there (1 going in, -1 coming out, for a
/// triangle wound outwards).
#[inline]
fn ray_x(t: &[V3; 3], py: f64, pz: f64) -> Option<(f64, i32)> {
    let e = |a: V3, b: V3| (b[1] - a[1]) * (pz - a[2]) - (b[2] - a[2]) * (py - a[1]);
    let d1 = e(t[0], t[1]);
    let d2 = e(t[1], t[2]);
    let d3 = e(t[2], t[0]);
    let neg = d1 < 0.0 || d2 < 0.0 || d3 < 0.0;
    let pos = d1 > 0.0 || d2 > 0.0 || d3 > 0.0;
    if neg && pos {
        return None;
    }
    let area = d1 + d2 + d3;
    if area.abs() < 1e-300 {
        return None;
    }
    // `area` is the normal's x component (times a positive factor): against the ray going in
    let step = if area < 0.0 { 1 } else { -1 };
    Some(((d2 * t[0][0] + d3 * t[1][0] + d1 * t[2][0]) / area, step))
}

/// Möller–Trumbore segment/triangle intersection, returns t along `a + t (b - a)`.
#[inline]
fn seg_tri(a: V3, d: V3, t: &[V3; 3]) -> Option<f64> {
    let e1 = sub(t[1], t[0]);
    let e2 = sub(t[2], t[0]);
    let p = cross(d, e2);
    let det = dot(e1, p);
    if det.abs() < 1e-300 {
        return None;
    }
    let inv = 1.0 / det;
    let s = sub(a, t[0]);
    let u = dot(s, p) * inv;
    if !(-1e-12..=1.0 + 1e-12).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = dot(d, q) * inv;
    if v < -1e-12 || u + v > 1.0 + 1e-12 {
        return None;
    }
    let tt = dot(e2, q) * inv;
    (-1e-9..=1.0 + 1e-9).contains(&tt).then_some(tt.clamp(0.0, 1.0))
}

/// The triangles over each cell of the plane of the grid's axes `b` and `c`, between the cells
/// `lo` and `hi` (both included) along them: those whose bounds, `slack` cells wider, hold the grid
/// line there.
fn over_lines(tris: &[[V3; 3]], grid: &Grid, [b, c]: [usize; 2], lo: [usize; 2], hi: [usize; 2], slack: f64) -> Vec<Vec<u32>> {
    let nb = hi[0] + 1 - lo[0];
    let mut lines: Vec<Vec<u32>> = vec![vec![]; nb * (hi[1] + 1 - lo[1])];
    for (ti, t) in tris.iter().enumerate() {
        let of = |a: usize| t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v[a]), h.max(v[a])));
        let ((bl, bh), (cl, ch)) = (of(b), of(c));
        let (bl, bh, cl, ch) = (bl - slack * grid.dx, bh + slack * grid.dx, cl - slack * grid.dx, ch + slack * grid.dx);
        let (Some((j0, j1)), Some((k0, k1))) = (grid.range(b, bl, bh), grid.range(c, cl, ch)) else { continue };
        for k in k0.max(lo[1])..=k1.min(hi[1]) {
            for j in j0.max(lo[0])..=j1.min(hi[0]) {
                lines[j - lo[0] + nb * (k - lo[1])].push(ti as u32);
            }
        }
    }
    lines
}

/// How far a grid line is moved off the cell centres, in cells along the two other axes: a line
/// through an edge or a corner would meet two triangles there, or none.
const OFF_CENTRE: [f64; 2] = [1.234_567e-7, 2.345_678e-7];

/// Bounds this many cells wider hold every triangle that a grid line meets, however far off the
/// centres it is moved, also one whose edge lies on the centres but for rounding.
const SLACK: f64 = 1e-3;

/// How far from a cell's centre the winding number is taken, in cells along each axis.
const BESIDE: f64 = 1e-4;

impl OpenShells {
    /// The cells whose centres are inside. The grid lines through a cell along the three axes
    /// decide where they agree. A line that comes in or goes out through a hole says nothing; where
    /// that leaves too few, or they disagree, the winding number decides.
    fn cells(&self, grid: &Grid) -> Vec<usize> {
        let b = self.index.bounds();
        let [Some(rx), Some(ry), Some(rz)] = [0, 1, 2].map(|a| grid.range(a, b.lo[a], b.hi[a])) else { return vec![] };
        let r = [rx, ry, rz];
        let lines = [0, 1, 2].map(|a| self.lines(grid, a, &r));
        let says = |a: usize, at: [usize; 3]| -> Option<bool> {
            let (b, c) = ((a + 1) % 3, (a + 2) % 3);
            let along = &lines[a][at[b] - r[b].0 + (r[b].1 + 1 - r[b].0) * (at[c] - r[c].0)];
            let inside = along.iter().flatten().flatten().any(|&(i0, i1)| (i0..=i1).contains(&at[a]));
            (inside || along.iter().all(Option::is_some)).then_some(inside)
        };
        (rz.0..=rz.1)
            .into_par_iter()
            .flat_map_iter(|z| {
                let mut v = vec![];
                for y in ry.0..=ry.1 {
                    for x in rx.0..=rx.1 {
                        let said = [0, 1, 2].map(|a| says(a, [x, y, z]));
                        let (yes, no) = (said.iter().filter(|s| **s == Some(true)).count(), said.iter().filter(|s| **s == Some(false)).count());
                        let inside = match (yes, no) {
                            (2 | 3, 0) => true,
                            (0, 2 | 3) => false,
                            _ => {
                                let c = grid.center(x, y, z);
                                // beside the centre, as no triangle goes right through there
                                let depth = |side: f64| self.index.depth([c[0] + side * BESIDE * grid.dx, c[1] + BESIDE * grid.dx, c[2] + BESIDE * grid.dx]);
                                match (depth(-1.0), depth(1.0)) {
                                    // right on the lid of a hole
                                    (Some(a), Some(b)) if (a.max(b) - 0.5).abs() < 0.01 => said[0].unwrap_or(true),
                                    (Some(a), Some(b)) => a.max(b) > 0.5,
                                    _ => self.index.inside(c),
                                }
                            }
                        };
                        if inside {
                            v.push(grid.idx(x, y, z));
                        }
                    }
                }
                v
            })
            .collect()
    }

    /// For each grid line along axis `a` in the box `r` its stretches of cells inside, or `None`
    /// when it goes through a hole. Where a closed shell ends along x right on the cell centres,
    /// those cells are in the solid at both ends ([`Shape::voxelize`] goes along x): for the same
    /// here, a line along y or z is taken twice, on either side of the centres along x.
    #[allow(clippy::type_complexity)]
    fn lines(&self, grid: &Grid, a: usize, r: &[(usize, usize); 3]) -> Vec<Vec<Option<Vec<(usize, usize)>>>> {
        let (b, c) = ((a + 1) % 3, (a + 2) % 3);
        let nb = r[b].1 + 1 - r[b].0;
        let sides: &[f64] = if a == 0 { &[1.0] } else { &[-1.0, 1.0] };
        over_lines(&self.tris, grid, [b, c], [r[b].0, r[c].0], [r[b].1, r[c].1], SLACK)
            .into_par_iter()
            .enumerate()
            .map(|(l, over)| {
                let along = |side: f64| {
                    let [ob, oc] = [(b, OFF_CENTRE[0]), (c, OFF_CENTRE[1])].map(|(axis, off)| if axis == 0 { side * off } else { off });
                    let y = grid.origin[b] + ((r[b].0 + l % nb) as f64 + ob) * grid.dx;
                    let z = grid.origin[c] + ((r[c].0 + l / nb) as f64 + oc) * grid.dx;
                    let mut xs: Vec<(f64, i32)> = over.iter().filter_map(|&t| ray_x(&self.tris[t as usize].map(|v| [v[a], v[b], v[c]]), y, z)).collect();
                    xs.sort_by(|p, q| p.0.total_cmp(&q.0).then(q.1.cmp(&p.1)));
                    Some(self.spans(&xs)?.into_iter().filter_map(|(p, q)| grid.range(a, p, q)).collect())
                };
                sides.iter().map(|&s| along(s)).collect()
            })
            .collect()
    }

    /// The stretches inside of a line that crosses triangles at `xs`, each with the way it goes
    /// through; `None` when it comes in or goes out through a hole.
    fn spans(&self, xs: &[(f64, i32)]) -> Option<Vec<(f64, f64)>> {
        if !self.outwards {
            return xs.len().is_multiple_of(2).then(|| xs.chunks_exact(2).map(|p| (p[0].0, p[1].0)).collect());
        }
        let mut spans = vec![];
        let (mut winding, mut start) = (0, 0.0);
        for &(x, step) in xs {
            if winding == 0 {
                start = x;
            }
            winding += step;
            if winding < 0 {
                return None;
            }
            if winding == 0 {
                spans.push((start, x));
            }
        }
        (winding == 0).then_some(spans)
    }
}

impl Shape for TriMesh {
    fn inside(&self, p: V3) -> bool {
        let (py, pz) = (p[1] + 1.234_567e-9, p[2] + 2.345_678e-9);
        let interior = self.interior();
        let counts = |(t, &s): (&[V3; 3], &i8)| if s == 0 { None } else { ray_x(t, py, pz).filter(|&(x, _)| x > p[0]).map(|(_, step)| step * i32::from(s)) };
        self.tris.iter().zip(&interior.side).filter_map(counts).sum::<i32>() != 0 || interior.open.iter().any(|o| o.index.inside(p))
    }

    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        let d = sub(b, a);
        let best = |ids: &mut dyn Iterator<Item = usize>| {
            ids.filter_map(|i| seg_tri(a, d, &self.tris[i])).fold(None, |m: Option<f64>, t| Some(m.map_or(t, |m| m.min(t))))
        };
        match self.buckets.get() {
            Some(bk) => {
                let k = TriMesh::key(bk.origin, bk.dx, a);
                bk.map.get(&k).and_then(|ids| best(&mut ids.iter().map(|&i| i as usize)))
            }
            None => best(&mut (0..self.tris.len())),
        }
        // through a hole: where the surface is closed over it
        .or_else(|| self.interior().open.iter().filter_map(|o| o.index.lid(a, b)).min_by(f64::total_cmp))
    }

    fn bounds(&self) -> (V3, V3) {
        (self.lo, self.hi)
    }

    fn surface_names(&self) -> &[String] {
        &self.group_names
    }

    fn hit_surface(&self, a: V3, b: V3) -> Option<u32> {
        if self.tri_group.is_empty() {
            return None;
        }
        self.nearest(a, b).map(|i| self.tri_group[i])
    }

    fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
        let t = &self.tris[self.nearest(a, b)?];
        unit(cross(sub(t[1], t[0]), sub(t[2], t[0])))
    }

    fn prepare(&self, grid: &Grid) {
        self.buckets.get_or_init(|| {
            let (origin, dx) = (grid.origin, grid.dx);
            let reach = 1.8 * dx; // a link (length ≤ √3 dx with D3Q27) starts within half a cell diagonal of its key
            let mut map: HashMap<(i32, i32, i32), Vec<u32>> = HashMap::new();
            for (ti, t) in self.tris.iter().enumerate() {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for v in t {
                    for a in 0..3 {
                        lo[a] = lo[a].min(v[a]);
                        hi[a] = hi[a].max(v[a]);
                    }
                }
                let k0 = TriMesh::key(origin, dx, lo);
                let k1 = TriMesh::key(origin, dx, hi);
                let nrm = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                let len = dot(nrm, nrm).sqrt();
                for kz in k0.2 - 1..=k1.2 + 1 {
                    for ky in k0.1 - 1..=k1.1 + 1 {
                        for kx in k0.0 - 1..=k1.0 + 1 {
                            if len > 0.0 {
                                let c = [
                                    origin[0] + kx as f64 * dx,
                                    origin[1] + ky as f64 * dx,
                                    origin[2] + kz as f64 * dx,
                                ];
                                if (dot(nrm, sub(c, t[0])) / len).abs() > reach {
                                    continue;
                                }
                            }
                            map.entry((kx, ky, kz)).or_default().push(ti as u32);
                        }
                    }
                }
            }
            Buckets { origin, dx, map }
        });
    }

    fn voxelize(&self, grid: &Grid) -> Vec<usize> {
        let (ny, nz) = (grid.ny, grid.nz);
        let interior = self.interior();
        let over = |slack: f64| over_lines(&self.tris, grid, [1, 2], [0, 0], [ny - 1, nz - 1], slack);
        let (cols, wide) = (over(0.0), OnceLock::new());
        // the stretches of a grid line along x inside the closed shells: from where the winding
        // number leaves zero to where it is zero again, going in before coming out where two solids
        // meet; and whether the line got out of all of them
        let along_x = |cols: &[Vec<u32>], col: usize, off: f64| -> (Vec<(usize, usize)>, bool) {
            let c = grid.center(0, col % ny, col / ny);
            let (y, z) = (c[1] + grid.dx * off * OFF_CENTRE[0], c[2] + grid.dx * off * OFF_CENTRE[1]);
            let step = |&t: &u32| match interior.side[t as usize] {
                0 => None,
                s => ray_x(&self.tris[t as usize], y, z).map(|(x, step)| (x, step * i32::from(s))),
            };
            let mut ws: Vec<(f64, i32)> = cols[col].iter().filter_map(step).collect();
            ws.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
            let mut spans = vec![];
            let (mut winding, mut start) = (0i32, 0.0);
            for &(x, step) in &ws {
                if winding == 0 {
                    start = x;
                }
                winding += step;
                if winding == 0 {
                    spans.extend(grid.range(0, start, x));
                }
            }
            (spans, winding == 0)
        };
        let mut cells: Vec<usize> = (0..ny * nz)
            .into_par_iter()
            .flat_map_iter(|col| {
                let (mut spans, out) = along_x(&cols, col, 1.0);
                if !out {
                    // the line met an edge after all, or rounding left a triangle out: again with
                    // every triangle near it, and a little beside
                    let wide = wide.get_or_init(|| over(SLACK));
                    if let Some((beside, _)) = [1.0, 37.0, 1009.0].iter().map(|&off| along_x(wide, col, off)).find(|(_, out)| *out) {
                        spans = beside;
                    }
                }
                spans.sort_unstable();
                let mut out = Vec::new();
                let mut next = 0;
                for (i0, i1) in spans {
                    out.extend((i0.max(next)..=i1).map(|i| grid.idx(i, col % ny, col / ny)));
                    next = next.max(i1 + 1);
                }
                out
            })
            .collect();
        if !interior.open.is_empty() {
            cells.extend(interior.open.iter().flat_map(|o| o.cells(grid)));
            cells.par_sort_unstable();
            cells.dedup();
        }
        cells
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stl::icosphere;

    #[test]
    fn cuboid_hit() {
        let c = Cuboid { lo: [0.0, 0.0, f64::NEG_INFINITY], hi: [1.0, 1.0, f64::INFINITY] };
        assert!((c.hit([-0.25, 0.5, 0.0], [0.25, 0.5, 0.0]).unwrap() - 0.5).abs() < 1e-12);
        assert!(c.hit([-0.1, -0.3, 0.0], [0.1, -0.1, 0.0]).is_none());
        assert!((c.hit([1.2, 1.1, 0.0], [0.8, 0.7, 0.0]).unwrap() - 0.5).abs() < 1e-12);
    }

    #[test]
    fn sphere_hit_axis() {
        let s = Sphere { c: [0.0; 3], r: 1.0 };
        let t = s.hit([1.3, 0.0, 0.0], [0.3, 0.0, 0.0]).unwrap();
        assert!((t - 0.3).abs() < 1e-12);
    }

    #[test]
    fn mesh_matches_analytic_sphere() {
        let mesh = TriMesh::new(icosphere([0.1, -0.2, 0.05], 1.0, 5));
        let exact = 4.0 / 3.0 * std::f64::consts::PI;
        assert!((mesh.volume() - exact).abs() / exact < 2e-3);

        let dx = 0.05;
        let n = (2.6 / dx) as usize;
        let grid = Grid::new([n, n, n], [-1.3, -1.3, -1.3], dx);
        let a = Sphere { c: [0.1, -0.2, 0.05], r: 1.0 }.voxelize(&grid).len() as f64;
        let b = mesh.voxelize(&grid).len() as f64;
        assert!((a - b).abs() / a < 5e-3, "analytic {a} vs mesh {b}");

        mesh.prepare(&grid);
        let p = [1.1 + 0.1 - 0.02, -0.2, 0.05];
        let q = mesh.hit(p, [p[0] - dx, p[1], p[2]]);
        assert!(q.is_none() || q.unwrap() >= 0.0);
        let p2 = [1.02 + 0.1, -0.2, 0.05];
        let q2 = mesh.hit(p2, [p2[0] - dx, p2[1], p2[2]]).unwrap();
        assert!((q2 - 0.4).abs() < 0.02, "q = {q2}");
    }

    /// Two balls that overlap, as buildings do: parity would leave the shared part empty.
    #[test]
    fn overlapping_solids_voxelise_as_their_union() {
        let mut tris = icosphere([0.0; 3], 1.0, 4);
        let first = tris.len();
        tris.extend(icosphere([0.8, 0.0, 0.0], 1.0, 4));
        let both = tris.len();
        // a third ball apart from them, wound inwards: not a solid of the list, so it is turned round
        tris.extend(icosphere([4.0, 0.0, 0.0], 0.5, 4).into_iter().map(|t| [t[0], t[2], t[1]]));
        let dx = 0.05;
        let grid = Grid::new([140, 48, 48], [-1.2, -1.2, -1.2], dx);
        let exact = {
            let pi = std::f64::consts::PI;
            let (r, d) = (1.0f64, 0.8f64);
            let lens = pi * (4.0 * r + d) * (2.0 * r - d).powi(2) / 12.0;
            2.0 * 4.0 / 3.0 * pi * r.powi(3) - lens + 4.0 / 3.0 * pi * 0.125
        };

        let solids = [0..first, first..both];
        let mesh = TriMesh::new(tris).with_solids(&solids);
        for p in [[0.4, 0.0, 0.0], [-0.5, 0.0, 0.0], [1.5, 0.0, 0.0], [4.0, 0.0, 0.0]] {
            assert!(mesh.inside(p), "{p:?} is solid");
        }
        assert!(!mesh.inside([2.5, 0.0, 0.0]));
        let cells = mesh.voxelize(&grid);
        let mut unique = cells.clone();
        unique.sort_unstable();
        unique.dedup();
        assert_eq!(unique.len(), cells.len(), "each solid cell once");
        let volume = cells.len() as f64 * dx.powi(3);
        assert!((volume / exact - 1.0).abs() < 0.01, "{volume} against {exact}");
        // a moved mesh keeps its solids
        let moved = mesh.transformed(2.0, [1.0, 0.0, 0.0]);
        assert!(moved.inside([1.8, 0.0, 0.0]));

        // the same without a word on which triangles are solids, as from one STL file, and as two parts
        let one = TriMesh::new(moved.tris.iter().map(|t| t.map(|v| [(v[0] - 1.0) / 2.0, v[1] / 2.0, v[2] / 2.0])).collect());
        assert!(one.voxelize(&grid) == cells);
        let tris = one.tris.clone();
        assert!(TriMesh::new(tris).with_parts(&[0..first, first..both]).voxelize(&grid) == cells);
    }

    /// The cells between the first and second, third and fourth, ... crossing of each grid line
    /// along x: right for a surface without faults, whichever way it is wound.
    fn by_parity(tris: &[[V3; 3]], grid: &Grid) -> Vec<usize> {
        let mut cells = vec![];
        for (j, k) in (0..grid.nz).flat_map(|k| (0..grid.ny).map(move |j| (j, k))) {
            let c = grid.center(0, j, k);
            let over = |t: &[V3; 3], a: usize, i: usize| {
                let (lo, hi) = t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v[a]), h.max(v[a])));
                grid.range(a, lo, hi).is_some_and(|(i0, i1)| (i0..=i1).contains(&i))
            };
            let crossed = tris.iter().filter(|t| over(t, 1, j) && over(t, 2, k)).filter_map(|t| ray_x(t, c[1] + grid.dx * 1.234_567e-7, c[2] + grid.dx * 2.345_678e-7));
            let mut xs: Vec<f64> = crossed.map(|(x, _)| x).collect();
            xs.sort_by(f64::total_cmp);
            for p in xs.chunks_exact(2) {
                cells.extend(grid.range(0, p[0], p[1]).into_iter().flat_map(|(a, b)| a..=b).map(|i| grid.idx(i, j, k)));
            }
        }
        cells
    }

    /// A surface without faults gives the cells it always gave, in the same order: a ball, a ball
    /// turned inside out and a hollow one.
    #[test]
    fn a_clean_surface_voxelises_as_by_parity() {
        let grid = Grid::new([50, 48, 46], [-1.2, -1.15, -1.1], 0.05);
        let ball = icosphere([0.03, 0.01, 0.02], 1.0, 4);
        let turn = |t: &[[V3; 3]]| -> Vec<[V3; 3]> { t.iter().map(|t| [t[0], t[2], t[1]]).collect() };
        let hollow = [ball.clone(), turn(&icosphere([0.1, 0.0, 0.0], 0.5, 3))].concat();
        for (name, tris) in [("a ball", ball.clone()), ("inside out", turn(&ball)), ("hollow", hollow)] {
            let (cells, before) = (TriMesh::new(tris.clone()).voxelize(&grid), by_parity(&tris, &grid));
            let first = cells.iter().zip(&before).position(|(a, b)| a != b);
            assert!(cells.len() > 20_000 && cells == before, "{name}: {} cells, {} by parity, first other cell {first:?}", cells.len(), before.len());
        }
    }

    /// A surface with faults a file often has: the cells are those of the clean one, but for a
    /// layer of a cell at most where a hole was.
    #[test]
    fn a_surface_with_faults_voxelises_as_the_clean_one() {
        let grid = Grid::new([50, 48, 46], [-1.2, -1.15, -1.1], 0.05);
        let ball = icosphere([0.03, 0.01, 0.02], 1.0, 4);
        let clean = TriMesh::new(ball.clone()).voxelize(&grid);
        let share = |name: &str, tris: Vec<[V3; 3]>, most: usize| {
            let cells = TriMesh::new(tris).voxelize(&grid);
            let mut differ: std::collections::HashSet<usize> = clean.iter().copied().collect();
            for c in cells {
                if !differ.remove(&c) {
                    differ.insert(c);
                }
            }
            assert!(differ.len() <= most, "{name}: {} of {} cells differ", differ.len(), clean.len());
        };
        // each triangle with a crack round it (corners that are not quite shared), and every other
        // one the wrong way round
        let cracked = |turn: usize| {
            ball.iter()
                .enumerate()
                .map(|(i, t)| {
                    let v = t.map(|v| v.map(|x| x * (1.0 + 1e-6 * (i % 7) as f64)));
                    if turn > 0 && i % turn == 0 {
                        [v[0], v[2], v[1]]
                    } else {
                        v
                    }
                })
                .collect::<Vec<_>>()
        };
        share("cracks", cracked(0), 0);
        share("no triangle joined to another, some turned", cracked(3), 40);
        let mut mixed = ball.clone();
        mixed.iter_mut().step_by(3).for_each(|t| t.swap(1, 2));
        share("some turned", mixed, 0);
        share("one triangle gone", ball[1..].to_vec(), 2);
        share("one triangle twice", [&ball[..], &ball[7..8]].concat(), 0);
        share("all twice", [&ball[..], &ball[..]].concat(), 0);
        // without its cap over z = 0.9 (a lid 0.44 across the hole's edge)
        let open: Vec<[V3; 3]> = ball.iter().filter(|t| t.iter().any(|v| v[2] < 0.92)).copied().collect();
        assert!(open.len() < ball.len() - 40);
        let lid = clean.iter().filter(|&&c| grid.coords3(c)[2] as f64 * 0.05 - 1.1 > 0.8).count();
        share("without its cap", open, lid);
    }

    /// An edge right on a row of cell centres, but for rounding: the row is not lost. The front of
    /// this body has an edge there and its back has none, as a car's has on its plane of symmetry.
    #[test]
    fn an_edge_on_the_cell_centres_keeps_its_row() {
        let grid = Grid::new([50, 48, 46], [-1.2, -1.15, -1.1], 0.05);
        assert!(grid.range(2, -0.5, 1.0).unwrap().0 == 13 && grid.center(0, 0, 12)[2] <= -0.5, "rounding leaves row 12 out");
        let outline = [[0.0, -0.5], [0.3, -1.0], [0.8, -1.0], [0.8, 0.0], [0.3, 0.0]];
        let at = |i: usize, y: f64| [outline[i % 5][0] + 0.01, y, outline[i % 5][1]];
        let mut tris = vec![];
        for i in 0..5 {
            tris.extend([[at(i, -0.51), at(i + 1, -0.51), at(i + 1, 0.51)], [at(i, -0.51), at(i + 1, 0.51), at(i, 0.51)]]);
        }
        for i in 1..4 {
            tris.extend([[at(0, -0.51), at(i + 1, -0.51), at(i, -0.51)], [at(0, 0.51), at(i, 0.51), at(i + 1, 0.51)]]);
        }
        let mesh = TriMesh::new(tris);
        let row = |k: usize| mesh.voxelize(&grid).into_iter().filter(|&c| grid.coords3(c)[2] == k).count();
        assert!(row(12) > 300 && row(12) >= row(11) && row(12) >= row(13), "{} {} {}", row(11), row(12), row(13));
    }

    /// The wall over a hole is where the missing face was: a link through it is cut there.
    #[test]
    fn a_hole_is_closed_where_its_face_was() {
        let ball = icosphere([0.0; 3], 1.0, 4);
        let cut = 0.6;
        // the ball with a flat top at z = 0.6, and the same without its lid
        let mut open = vec![];
        for t in &ball {
            let below: Vec<V3> = t.iter().filter(|v| v[2] < cut).copied().collect();
            let at = |a: V3, b: V3| add(a, sub(b, a).map(|d| d * (cut - a[2]) / (b[2] - a[2])));
            let k = (0..3).find(|&k| (t[k][2] < cut) != (t[(k + 1) % 3][2] < cut) && (t[k][2] < cut) != (t[(k + 2) % 3][2] < cut));
            match (below.len(), k) {
                (3, _) => open.push(*t),
                (1, Some(k)) => open.push([t[k], at(t[k], t[(k + 1) % 3]), at(t[k], t[(k + 2) % 3])]),
                (2, Some(k)) => {
                    let (a, b) = (t[(k + 1) % 3], t[(k + 2) % 3]);
                    open.extend([[at(t[k], a), a, b], [at(t[k], a), b, at(t[k], b)]]);
                }
                _ => {}
            }
        }
        let mesh = TriMesh::new(open);
        let mut worst = 0f64;
        for (x, y) in [(0.0, 0.0), (0.3, 0.1), (-0.2, 0.4), (0.55, -0.35)] {
            for (up, down) in [(0.02, 0.08), (0.07, 0.03)] {
                let q = mesh.hit([x, y, cut + up], [x, y, cut - down]).expect("cut by the lid");
                worst = worst.max((q - up / (up + down)).abs());
            }
        }
        assert!(worst < 0.05, "{worst}");
        // the lid right on the solid cell, or on the fluid one
        assert!(mesh.hit([0.1, 0.0, cut + 0.1], [0.1, 0.0, cut]).unwrap() > 0.95);
        assert!(mesh.hit([0.1, 0.0, cut], [0.1, 0.0, cut - 0.1]).unwrap() < 0.05);
        // a link far from the ball is not cut
        assert_eq!(mesh.hit([5.0, 0.0, 0.0], [4.9, 0.0, 0.0]), None);
    }

    /// A sheet holds nothing, and says so everywhere.
    #[test]
    fn a_sheet_has_no_inside() {
        let grid = Grid::new([20, 20, 20], [-1.0; 3], 0.1);
        let sheet = vec![[[0.0, -0.5, -0.5], [0.0, 0.5, -0.5], [0.0, 0.5, 0.5]], [[0.0, -0.5, -0.5], [0.0, 0.5, 0.5], [0.0, -0.5, 0.5]]];
        assert!(TriMesh::new(sheet).voxelize(&grid).is_empty());
    }

    /// An icosphere whose triangles are named by the side of x = 0 their centroid is on.
    fn two_sided(c: V3, r: f64) -> TriMesh {
        let tris = icosphere(c, r, 3);
        let side = tris.iter().map(|t| u32::from((t[0][0] + t[1][0] + t[2][0]) / 3.0 >= c[0])).collect();
        TriMesh::new(tris).with_groups(side, vec!["Ball/neg".into(), "Ball/pos".into()])
    }

    #[test]
    fn hit_surface_agrees_with_hit() {
        let r = 1.0;
        let grid = Grid::new([32, 32, 32], [-1.6, -1.6, -1.6], 0.1);
        for prepared in [false, true] {
            let mesh = two_sided([0.0; 3], r);
            assert_eq!(mesh.surface_names(), ["Ball/neg".to_string(), "Ball/pos".to_string()]);
            if prepared {
                mesh.prepare(&grid);
            }
            let (mut crossed, mut sided) = (0, 0);
            for i in 0..300 {
                // a cell centre of the grid just outside the sphere, and a point one cell-diagonal or less towards the centre
                let (u, w) = (i as f64 * 0.618_034, i as f64 * 0.414_214 + 0.3);
                let z = 2.0 * (u - u.floor()) - 1.0;
                let (s, phi) = ((1.0 - z * z).sqrt(), 2.0 * std::f64::consts::PI * (w - w.floor()));
                let n = [s * phi.cos(), s * phi.sin(), z];
                let a = n.map(|v| ((v * (r + 0.08) + 1.6) / 0.1).round() * 0.1 - 1.6);
                let b = [0, 1, 2].map(|k| a[k] - 0.1 * n[k].signum());
                let (t, g) = (mesh.hit(a, b), mesh.hit_surface(a, b));
                assert_eq!(t.is_some(), g.is_some(), "segment {i}, prepared {prepared}");
                let Some(t) = t else { continue };
                crossed += 1;
                let x = a[0] + t * (b[0] - a[0]);
                if x.abs() > 0.1 * r {
                    sided += 1;
                    assert_eq!(g, Some(u32::from(x >= 0.0)), "segment {i}, prepared {prepared}, crossing at x = {x}");
                }
            }
            assert!(crossed > 100 && sided > 80, "{crossed} segments cross the sphere, {sided} away from the seam");
        }

        // segments from far outside to the centre, against every triangle
        let mesh = two_sided([0.0; 3], r);
        for (a, g) in [([-3.0, 0.2, 0.1], 0), ([3.0, -0.1, 0.3], 1), ([-2.0, 1.5, 0.4], 0), ([2.5, 0.3, -1.9], 1)] {
            assert_eq!(mesh.hit_surface(a, [0.0; 3]), Some(g));
        }
        assert_eq!(mesh.hit_surface([-3.0, 0.2, 0.1], [-2.0, 0.2, 0.1]), None);

        let moved = two_sided([0.0; 3], r).transformed(2.0, [5.0, 0.0, 0.0]);
        assert_eq!(moved.surface_names().len(), 2);
        assert_eq!(moved.hit_surface([0.0, 0.2, 0.1], [5.0, 0.0, 0.0]), Some(0));
        assert_eq!(moved.hit_surface([10.0, 0.2, 0.1], [5.0, 0.0, 0.0]), Some(1));

        let bare = moved.without_groups();
        assert!(bare.surface_names().is_empty());
        assert!(bare.hit([0.0, 0.2, 0.1], [5.0, 0.0, 0.0]).is_some());
        assert_eq!(bare.hit_surface([0.0, 0.2, 0.1], [5.0, 0.0, 0.0]), None);

        let plain = TriMesh::new(icosphere([0.0; 3], r, 2));
        assert!(plain.surface_names().is_empty());
        assert_eq!(plain.hit_surface([-3.0, 0.2, 0.1], [0.0; 3]), None);
        assert!(Sphere { c: [0.0; 3], r }.surface_names().is_empty());
    }

    /// The buckets for a grid change nothing of what a segment meets, wherever it starts and however long it is: right
    /// between the cells too, on a box whose sides lie there but for a last digit.
    #[test]
    fn a_segment_from_anywhere_meets_the_same_with_buckets() {
        let grid = Grid::new([20, 20, 20], [0.05; 3], 0.1);
        for off in [0.0, 1e-16, -1e-16, 0.03] {
            let corner = |k: usize| [0, 1, 2].map(|a| if k >> a & 1 == 0 { 0.6 + off } else { 1.4 - off });
            let sides = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
            let tris: Vec<[V3; 3]> = sides.iter().flat_map(|[a, b, c, d]| [[*a, *c, *b], [*a, *d, *c]]).map(|t| t.map(corner)).collect();
            let (bare, mesh) = (TriMesh::new(tris.clone()), TriMesh::new(tris));
            mesh.prepare(&grid);
            let mut met = 0;
            for i in 0..4000 {
                // (steps of half a cell, so that many start and end right between two cells)
                let half = |k: u32| (i as f64 * 0.618_034 * f64::from(k) + 0.1 * f64::from(k)).fract();
                let a = [1, 2, 3].map(|k| 0.3 + 0.05 * (half(k) * 28.0).round());
                let b = [0, 1, 2].map(|k| a[k] + 0.05 * (half(k as u32 + 4) * 12.0 - 6.0).round());
                // (of two sides that it meets at their edge, either)
                let after = |m: &TriMesh| m.nearest(a, b).and_then(|i| seg_tri(a, sub(b, a), &m.tris[i]));
                let (t, has) = (after(&bare), after(&mesh));
                assert!(t.is_some() == has.is_some() && t.zip(has).is_none_or(|(t, has)| (t - has).abs() < 1e-9), "{off:e}: from {a:?} to {b:?}: {has:?} and not {t:?}");
                met += usize::from(t.is_some());
            }
            assert!(met > 200, "{met} of the segments meet the box");
        }
    }

    #[test]
    #[should_panic(expected = "one surface index per triangle")]
    fn with_groups_wants_one_index_per_triangle() {
        let _ = TriMesh::new(icosphere([0.0; 3], 1.0, 1)).with_groups(vec![0, 0], vec!["a".into()]);
    }
}
