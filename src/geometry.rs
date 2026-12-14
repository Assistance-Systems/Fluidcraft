//! Grid description, analytic shapes and triangle meshes.
//!
//! Every shape answers two questions: is a point inside the solid, and where along a lattice
//! link does the surface cut it. The second answer gives the exact wall distance `q` used by the
//! interpolated bounce-back, which is what makes curved walls accurate on a cartesian grid.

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
    #[inline]
    pub fn n(&self) -> usize {
        self.nx * self.ny * self.nz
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

/// Closed triangle mesh (e.g. from STL). Voxelised by ray parity, wall distances by exact
/// segment/triangle intersection. Triangles marked as solids ([`TriMesh::with_solids`]) are
/// voxelised by winding number instead, so solids that overlap make their union.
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
        TriMesh { tris, lo, hi, buckets: OnceLock::new(), tri_group: vec![], group_names: vec![], solid: vec![] }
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
    /// The inside of the solids is where the winding number is not zero, their union; the other
    /// triangles stay under ray parity.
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

    /// The same mesh with no named surfaces.
    pub fn without_groups(mut self) -> Self {
        self.tri_group.clear();
        self.group_names.clear();
        self
    }

    /// Scale about the origin, then translate. Named surfaces are kept.
    pub fn transformed(self, scale: f64, offset: V3) -> Self {
        let TriMesh { tris, tri_group, group_names, solid, .. } = self;
        let tris = tris.into_iter().map(|t| t.map(|v| [v[0] * scale + offset[0], v[1] * scale + offset[1], v[2] * scale + offset[2]])).collect();
        let mut m = TriMesh::new(tris);
        m.tri_group = tri_group;
        m.group_names = group_names;
        m.solid = solid;
        m
    }

    /// Enclosed volume (divergence theorem; sign-independent).
    pub fn volume(&self) -> f64 {
        self.tris.iter().map(|t| dot(t[0], cross(t[1], t[2]))).sum::<f64>().abs() / 6.0
    }

    pub fn aabb(&self) -> (V3, V3) {
        (self.lo, self.hi)
    }

    fn key(origin: V3, dx: f64, p: V3) -> (i32, i32, i32) {
        (
            ((p[0] - origin[0]) / dx).round() as i32,
            ((p[1] - origin[1]) / dx).round() as i32,
            ((p[2] - origin[2]) / dx).round() as i32,
        )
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

impl Shape for TriMesh {
    fn inside(&self, p: V3) -> bool {
        let (py, pz) = (p[1] + 1.234_567e-9, p[2] + 2.345_678e-9);
        let (mut crossings, mut winding) = (0usize, 0i32);
        for (i, t) in self.tris.iter().enumerate() {
            let Some((_, step)) = ray_x(t, py, pz).filter(|&(x, _)| x > p[0]) else { continue };
            if self.is_solid(i) {
                winding += step;
            } else {
                crossings += 1;
            }
        }
        crossings % 2 == 1 || winding != 0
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
    }

    fn bounds(&self) -> (V3, V3) {
        (self.lo, self.hi)
    }

    fn surface_names(&self) -> &[String] {
        &self.group_names
    }

    /// The surface of the nearest triangle the segment crosses; of several at the same distance, the first in the mesh.
    fn hit_surface(&self, a: V3, b: V3) -> Option<u32> {
        if self.tri_group.is_empty() {
            return None;
        }
        let d = sub(b, a);
        let best = |ids: &mut dyn Iterator<Item = usize>| {
            let mut m: Option<(f64, usize)> = None;
            for i in ids {
                if let Some(t) = seg_tri(a, d, &self.tris[i]) {
                    if m.is_none_or(|(bt, _)| t < bt) {
                        m = Some((t, i));
                    }
                }
            }
            m.map(|(_, i)| self.tri_group[i])
        };
        match self.buckets.get() {
            Some(bk) => {
                let k = TriMesh::key(bk.origin, bk.dx, a);
                bk.map.get(&k).and_then(|ids| best(&mut ids.iter().map(|&i| i as usize)))
            }
            None => best(&mut (0..self.tris.len())),
        }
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
        let mut cols: Vec<Vec<u32>> = vec![Vec::new(); ny * nz];
        for (ti, t) in self.tris.iter().enumerate() {
            let ylo = t.iter().map(|v| v[1]).fold(f64::INFINITY, f64::min);
            let yhi = t.iter().map(|v| v[1]).fold(f64::NEG_INFINITY, f64::max);
            let zlo = t.iter().map(|v| v[2]).fold(f64::INFINITY, f64::min);
            let zhi = t.iter().map(|v| v[2]).fold(f64::NEG_INFINITY, f64::max);
            let (Some((j0, j1)), Some((k0, k1))) = (grid.range(1, ylo, yhi), grid.range(2, zlo, zhi)) else {
                continue;
            };
            for k in k0..=k1 {
                for j in j0..=j1 {
                    cols[j + ny * k].push(ti as u32);
                }
            }
        }
        let (ey, ez) = (grid.dx * 1.234_567e-7, grid.dx * 2.345_678e-7);
        (0..ny * nz)
            .into_par_iter()
            .flat_map_iter(|col| {
                let (j, k) = (col % ny, col / ny);
                let c = grid.center(0, j, k);
                // crossings of the triangles under parity, and of the solids' with the side crossed
                let (mut xs, mut ws): (Vec<f64>, Vec<(f64, i32)>) = (vec![], vec![]);
                for &t in &cols[col] {
                    let t = t as usize;
                    let Some((x, step)) = ray_x(&self.tris[t], c[1] + ey, c[2] + ez) else { continue };
                    if self.is_solid(t) {
                        ws.push((x, step));
                    } else {
                        xs.push(x);
                    }
                }
                xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let mut spans: Vec<(usize, usize)> = xs.chunks_exact(2).filter_map(|p| grid.range(0, p[0], p[1])).collect();
                // the solids: from where the winding number leaves zero to where it is zero again,
                // going in before coming out where two solids meet
                ws.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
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
                if !ws.is_empty() {
                    spans.sort_unstable();
                }
                let mut out = Vec::new();
                let mut next = 0;
                for (i0, i1) in spans {
                    out.extend((i0.max(next)..=i1).map(|i| grid.idx(i, j, k)));
                    next = next.max(i1 + 1);
                }
                out
            })
            .collect()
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
        // a third ball apart from them, wound inwards: not a solid of the list, so parity still takes it
        tris.extend(icosphere([4.0, 0.0, 0.0], 0.5, 4).into_iter().map(|t| [t[0], t[2], t[1]]));
        let dx = 0.05;
        let grid = Grid::new([140, 48, 48], [-1.2, -1.2, -1.2], dx);
        let exact = {
            let pi = std::f64::consts::PI;
            let (r, d) = (1.0f64, 0.8f64);
            let lens = pi * (4.0 * r + d) * (2.0 * r - d).powi(2) / 12.0;
            2.0 * 4.0 / 3.0 * pi * r.powi(3) - lens + 4.0 / 3.0 * pi * 0.125
        };

        let parity = TriMesh::new(tris.clone());
        assert!(!parity.inside([0.4, 0.0, 0.0]), "parity takes the overlap for fluid");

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

    #[test]
    #[should_panic(expected = "one surface index per triangle")]
    fn with_groups_wants_one_index_per_triangle() {
        let _ = TriMesh::new(icosphere([0.0; 3], 1.0, 1)).with_groups(vec![0, 0], vec!["a".into()]);
    }
}
