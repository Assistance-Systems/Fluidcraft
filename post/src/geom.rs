// SPDX-License-Identifier: AGPL-3.0-or-later
//! Geometry the shape builders share: small vector maths, the frame that places a zone in the
//! global frame, lattice indexing, the tetrahedra cells are split into, marching tetrahedra, and
//! welding the vertices that neighbouring cells share into one connected surface.

use crate::data::ZoneMesh;
use crate::prim::{LineSet, TriSurface};
use fluidcraft_case::motion::Transform;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hash, Hasher};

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
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// `a` scaled to length 1; a zero (or not finite) vector gives zero.
pub fn unit(a: V3) -> V3 {
    let n = norm(a);
    if n > 0.0 && n.is_finite() {
        scale(a, 1.0 / n)
    } else {
        [0.0; 3]
    }
}

/// The point `t` of the way from `a` to `b`.
#[inline]
pub fn lerp(a: V3, b: V3, t: f64) -> V3 {
    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])]
}

#[inline]
pub fn f32s(p: V3) -> [f32; 3] {
    p.map(|x| x as f32)
}

/// Two unit vectors in the plane with unit normal `n`, with u × v = n. `u` follows the global
/// axis least aligned with `n`, so a plane facing z gets u = x, v = y and one facing x gets
/// u = y, v = z.
pub fn plane_basis(n: V3) -> (V3, V3) {
    let a = if n[0].abs() <= n[1].abs() && n[0].abs() <= n[2].abs() {
        [1.0, 0.0, 0.0]
    } else if n[1].abs() <= n[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let u = unit(sub(a, scale(n, dot(a, n))));
    (u, cross(n, u))
}

/// Any unit vector at right angles to `v` (which need not be a unit vector).
pub fn perpendicular(v: V3) -> V3 {
    plane_basis(unit(v)).0
}

/// The rotation and shift that place a zone in the global frame, as a matrix (quicker than the
/// quaternion when many points are moved). Points and vectors of a zone (vector field values
/// included) are in the zone's frame; `to_global` and `dir_to_global` bring them out.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    r: [[f64; 3]; 3],
    t: V3,
}

impl Frame {
    pub fn new(tr: &Transform) -> Frame {
        let q = tr.rotation;
        let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]).sqrt();
        let [w, x, y, z] = if n > 0.0 && n.is_finite() { q.map(|c| c / n) } else { [1.0, 0.0, 0.0, 0.0] };
        let r = [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
            [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
            [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
        ];
        Frame { r, t: tr.translation }
    }

    #[inline]
    pub fn to_global(&self, p: V3) -> V3 {
        add(self.dir_to_global(p), self.t)
    }

    #[inline]
    pub fn to_zone(&self, p: V3) -> V3 {
        self.dir_to_zone(sub(p, self.t))
    }

    #[inline]
    pub fn dir_to_global(&self, v: V3) -> V3 {
        [dot(self.r[0], v), dot(self.r[1], v), dot(self.r[2], v)]
    }

    #[inline]
    pub fn dir_to_zone(&self, v: V3) -> V3 {
        let r = &self.r;
        [r[0][0] * v[0] + r[1][0] * v[1] + r[2][0] * v[2], r[0][1] * v[0] + r[1][1] * v[1] + r[2][1] * v[2], r[0][2] * v[0] + r[1][2] * v[1] + r[2][2] * v[2]]
    }
}

/// A uniform lattice zone: cell (i, j, k) has index i + nx (j + ny k) and spans
/// origin + h · [i, i + 1] × [j, j + 1] × [k, k + 1]; node (i, j, k), a cell corner, has index
/// i + (nx + 1)(j + (ny + 1) k).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lattice {
    pub dims: [usize; 3],
    pub origin: V3,
    pub h: f64,
}

impl Lattice {
    pub fn of(mesh: &ZoneMesh) -> Option<Lattice> {
        match mesh {
            ZoneMesh::Lattice { dims, origin, spacing } => Some(Lattice { dims: *dims, origin: *origin, h: *spacing }),
            ZoneMesh::Poly(_) => None,
        }
    }

    pub fn n_cells(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }

    pub fn n_nodes(&self) -> usize {
        (self.dims[0] + 1) * (self.dims[1] + 1) * (self.dims[2] + 1)
    }

    #[inline]
    pub fn cell(&self, i: usize, j: usize, k: usize) -> usize {
        i + self.dims[0] * (j + self.dims[1] * k)
    }

    #[inline]
    pub fn node(&self, i: usize, j: usize, k: usize) -> usize {
        i + (self.dims[0] + 1) * (j + (self.dims[1] + 1) * k)
    }

    pub fn cell_ijk(&self, c: usize) -> [usize; 3] {
        let (nx, ny) = (self.dims[0], self.dims[1]);
        [c % nx, (c / nx) % ny, c / (nx * ny)]
    }

    pub fn node_ijk(&self, n: usize) -> [usize; 3] {
        let (nx, ny) = (self.dims[0] + 1, self.dims[1] + 1);
        [n % nx, (n / nx) % ny, n / (nx * ny)]
    }

    #[inline]
    pub fn node_pos(&self, i: usize, j: usize, k: usize) -> V3 {
        [self.origin[0] + self.h * i as f64, self.origin[1] + self.h * j as f64, self.origin[2] + self.h * k as f64]
    }

    pub fn cell_centre(&self, i: usize, j: usize, k: usize) -> V3 {
        [self.origin[0] + self.h * (i as f64 + 0.5), self.origin[1] + self.h * (j as f64 + 0.5), self.origin[2] + self.h * (k as f64 + 0.5)]
    }

    /// The far corner of the lattice box (the origin is the near one).
    pub fn max(&self) -> V3 {
        self.node_pos(self.dims[0], self.dims[1], self.dims[2])
    }

    /// The cell holding `p` (zone frame). Points up to a millionth of a cell outside the box
    /// count as in the outer cells, so points on the box's faces are found.
    pub fn cell_at(&self, p: V3) -> Option<[usize; 3]> {
        if self.n_cells() == 0 {
            return None;
        }
        let mut ijk = [0usize; 3];
        for a in 0..3 {
            let s = (p[a] - self.origin[a]) / self.h;
            let n = self.dims[a] as f64;
            if !(s >= -1e-6 && s <= n + 1e-6) {
                return None;
            }
            ijk[a] = (s.floor().max(0.0) as usize).min(self.dims[a] - 1);
        }
        Some(ijk)
    }
}

/// The corners of a cube by bits: corner `b` is offset by (b & 1, (b >> 1) & 1, (b >> 2) & 1).
#[inline]
pub fn cube_corner(b: usize) -> [usize; 3] {
    [b & 1, (b >> 1) & 1, (b >> 2) & 1]
}

/// The 12 edges of a cube as (corner with the axis bit clear, corner with it set, axis).
pub const CUBE_EDGES: [(usize, usize, usize); 12] =
    [(0, 1, 0), (2, 3, 0), (4, 5, 0), (6, 7, 0), (0, 2, 1), (1, 3, 1), (4, 6, 1), (5, 7, 1), (0, 4, 2), (1, 5, 2), (2, 6, 2), (3, 7, 2)];

/// A cube split into six tetrahedra around its main diagonal (corner 0 to corner 7, Kuhn's
/// split): each runs from corner 0 to 7 along the axes in one order. Every cube of a lattice
/// splits its faces along the same diagonals, so the tetrahedra of neighbours meet face to face.
pub const KUHN: [[usize; 4]; 6] = [[0, 1, 3, 7], [0, 1, 5, 7], [0, 2, 3, 7], [0, 2, 6, 7], [0, 4, 5, 7], [0, 4, 6, 7]];

/// Corner keys of the tetrahedra a polyhedral cell is split into (cell centre, face centre and
/// the two points of a face edge), unique over the mesh.
#[inline]
pub fn point_key(p: usize) -> u64 {
    (p as u64) << 2
}

#[inline]
pub fn face_key(f: usize) -> u64 {
    ((f as u64) << 2) | 1
}

#[inline]
pub fn cell_key(c: usize) -> u64 {
    ((c as u64) << 2) | 2
}

/// Crossings this close to an end of an edge (as a fraction of the edge) are put on that end.
pub const SNAP: f64 = 1e-9;

/// A level (signed distance to a plane, value minus iso value) within `tol` of zero is zero, so
/// corners on the level after round-off are on it, not a hair's breadth on either side (which
/// would cut the edges between them in the middle).
#[inline]
pub fn snap(d: f64, tol: f64) -> f64 {
    if d.abs() <= tol {
        0.0
    } else {
        d
    }
}

/// A point on an edge of a tetrahedron: `t` of the way from corner `a` to corner `b`; `a == b`
/// (and `t` = 0) when the point is the corner itself.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EdgeCut {
    pub a: u8,
    pub b: u8,
    pub t: f64,
}

impl EdgeCut {
    /// Where the level `d` crosses zero between corner `a` (at or above zero) and `b` (below).
    /// A crossing within [`SNAP`] of a corner is that corner, so a level through a corner (or a
    /// hair's breadth from it, after round-off) makes one vertex there, not a cluster of slivers.
    #[inline]
    pub fn new(d: &[f64; 4], a: usize, b: usize) -> EdgeCut {
        let t = d[a] / (d[a] - d[b]);
        if t <= SNAP {
            EdgeCut { a: a as u8, b: a as u8, t: 0.0 }
        } else if t >= 1.0 - SNAP {
            EdgeCut { a: b as u8, b: b as u8, t: 0.0 }
        } else {
            EdgeCut { a: a as u8, b: b as u8, t }
        }
    }

    /// A key for welding: the corner keys of the edge in a fixed order (both the same on a corner).
    #[inline]
    pub fn key(&self, corners: &[u64; 4]) -> (u64, u64) {
        let (ka, kb) = (corners[self.a as usize], corners[self.b as usize]);
        if ka <= kb {
            (ka, kb)
        } else {
            (kb, ka)
        }
    }

    #[inline]
    pub fn point(&self, p: &[V3; 4]) -> V3 {
        lerp(p[self.a as usize], p[self.b as usize], self.t)
    }

    #[inline]
    pub fn value(&self, v: &[f64; 4]) -> f64 {
        let (a, b) = (v[self.a as usize], v[self.b as usize]);
        if self.t == 0.0 {
            a
        } else {
            a + self.t * (b - a)
        }
    }
}

/// Marching tetrahedra: the triangles where a level that is linear inside a tetrahedron, with
/// values `d` at its corners (none NaN), is zero. Corners at zero count as above. Triangles are
/// not oriented; [`orient_toward`] does that.
pub fn march_tet(d: &[f64; 4], tris: &mut Vec<[EdgeCut; 3]>) {
    let above = d.map(|x| x >= 0.0);
    let n = above.iter().filter(|a| **a).count();
    match n {
        1 | 3 => {
            let lone = (0..4).find(|&i| above[i] == (n == 1)).unwrap_or(0);
            let mut o = [0usize; 3];
            let mut m = 0;
            for i in 0..4 {
                if i != lone {
                    o[m] = i;
                    m += 1;
                }
            }
            let e = |x: usize| if n == 1 { EdgeCut::new(d, lone, x) } else { EdgeCut::new(d, x, lone) };
            tris.push([e(o[0]), e(o[1]), e(o[2])]);
        }
        2 => {
            let mut up = [0usize; 2];
            let mut down = [0usize; 2];
            let (mut u, mut w) = (0, 0);
            for (i, &a) in above.iter().enumerate() {
                if a {
                    up[u] = i;
                    u += 1;
                } else {
                    down[w] = i;
                    w += 1;
                }
            }
            let (i, j, k, l) = (up[0], up[1], down[0], down[1]);
            let (ik, il, jl, jk) = (EdgeCut::new(d, i, k), EdgeCut::new(d, i, l), EdgeCut::new(d, j, l), EdgeCut::new(d, j, k));
            tris.push([ik, il, jl]);
            tris.push([ik, jl, jk]);
        }
        _ => {}
    }
}

/// Reorder triangle `t` (of points `p`) so its normal (right-hand rule) points along `dir`.
#[inline]
pub fn orient_toward(t: &mut [u32; 3], p: [V3; 3], dir: V3) {
    if dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), dir) < 0.0 {
        t.swap(1, 2);
    }
}

/// A quick hasher for integer keys (welding maps hold millions of them).
#[derive(Default, Clone, Copy)]
pub struct FastHasher(u64);

impl Hasher for FastHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.write_u64(*b as u64);
        }
    }

    #[inline]
    fn write_u64(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x517c_c1b7_2722_0a95);
    }

    #[inline]
    fn write_u32(&mut self, x: u32) {
        self.write_u64(x as u64);
    }

    #[inline]
    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }
}

pub type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FastHasher>>;

/// Part of a triangle mesh, built by one thread. Vertices are known by a key (a mesh point, a cell
/// edge, ...), so the pieces of neighbouring cells weld into one connected surface.
pub struct Piece<K> {
    pub keys: Vec<K>,
    pub pos: Vec<V3>,
    pub val: Vec<f64>,
    pub tris: Vec<[u32; 3]>,
    map: FastMap<K, u32>,
}

impl<K: Hash + Eq + Copy> Default for Piece<K> {
    fn default() -> Self {
        Piece { keys: vec![], pos: vec![], val: vec![], tris: vec![], map: FastMap::default() }
    }
}

impl<K: Hash + Eq + Copy> Piece<K> {
    /// The vertex with `key`, made by `make` (position, value) the first time.
    #[inline]
    pub fn vertex(&mut self, key: K, make: impl FnOnce() -> (V3, f64)) -> u32 {
        if let Some(i) = self.map.get(&key) {
            return *i;
        }
        let (p, v) = make();
        let i = self.keys.len() as u32;
        self.keys.push(key);
        self.pos.push(p);
        self.val.push(v);
        self.map.insert(key, i);
        i
    }

    /// Add a triangle; one that uses a vertex twice (zero area) is left out.
    #[inline]
    pub fn tri(&mut self, t: [u32; 3]) {
        if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
            self.tris.push(t);
        }
    }
}

/// A welded triangle mesh in one zone's frame: positions, one value per vertex and three indices
/// per triangle.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Welded {
    pub pos: Vec<V3>,
    pub val: Vec<f64>,
    pub idx: Vec<u32>,
}

impl Welded {
    pub fn triangles(&self) -> usize {
        self.idx.len() / 3
    }

    /// Total area of the triangles.
    pub fn area(&self) -> f64 {
        self.idx
            .as_chunks::<3>()
            .0
            .iter()
            .map(|t| 0.5 * norm(cross(sub(self.pos[t[1] as usize], self.pos[t[0] as usize]), sub(self.pos[t[2] as usize], self.pos[t[0] as usize]))))
            .sum()
    }

    /// Unit normals per vertex: the area-weighted mean of the normals of the triangles around it.
    pub fn vertex_normals(&self) -> Vec<V3> {
        let mut n = vec![[0.0; 3]; self.pos.len()];
        for t in self.idx.as_chunks::<3>().0 {
            let (a, b, c) = (t[0] as usize, t[1] as usize, t[2] as usize);
            let f = cross(sub(self.pos[b], self.pos[a]), sub(self.pos[c], self.pos[a]));
            for v in [a, b, c] {
                n[v] = add(n[v], f);
            }
        }
        n.into_iter().map(unit).collect()
    }
}

/// Weld pieces: vertices with the same key become one.
pub fn weld<K: Hash + Eq + Copy>(pieces: Vec<Piece<K>>) -> Welded {
    let total: usize = pieces.iter().map(|p| p.keys.len()).sum();
    let mut out = Welded { pos: Vec::with_capacity(total), val: Vec::with_capacity(total), idx: Vec::with_capacity(3 * pieces.iter().map(|p| p.tris.len()).sum::<usize>()) };
    let mut map: FastMap<K, u32> = FastMap::with_capacity_and_hasher(total, Default::default());
    for p in pieces {
        let remap: Vec<u32> = (0..p.keys.len())
            .map(|i| {
                *map.entry(p.keys[i]).or_insert_with(|| {
                    out.pos.push(p.pos[i]);
                    out.val.push(p.val[i]);
                    (out.pos.len() - 1) as u32
                })
            })
            .collect();
        for t in &p.tris {
            let t = t.map(|i| remap[i as usize]);
            if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
                out.idx.extend_from_slice(&t);
            }
        }
    }
    out
}

/// Drawn geometry with the field value at each of its vertices, before the values are put on a
/// colour scale: `values` has one entry per vertex (NaN where there is none), or is empty when
/// the shape is drawn in one colour. The primitive's own `values` stay empty until then.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Valued<P> {
    pub prim: P,
    pub values: Vec<f64>,
}

impl Valued<TriSurface> {
    /// A surface from a welded mesh of a zone: positions into the global frame through `frame`,
    /// with per-vertex normals when `normals` is true; `coloured` keeps the vertex values.
    pub fn from_welded(w: &Welded, frame: &Frame, normals: bool, coloured: bool) -> Valued<TriSurface> {
        let positions = w.pos.iter().map(|p| f32s(frame.to_global(*p))).collect();
        let normals = if normals { w.vertex_normals().into_iter().map(|n| f32s(frame.dir_to_global(n))).collect() } else { vec![] };
        Valued { prim: TriSurface { positions, normals, indices: w.idx.clone(), ..Default::default() }, values: if coloured { w.val.clone() } else { vec![] } }
    }

    pub fn triangles(&self) -> usize {
        self.prim.indices.len() / 3
    }

    /// Add `o`'s triangles. Normals are kept only when both have them.
    pub fn append(&mut self, o: Valued<TriSurface>) {
        if o.prim.positions.is_empty() {
            return;
        }
        if self.prim.positions.is_empty() {
            let color = self.prim.color;
            *self = o;
            self.prim.color = color;
            return;
        }
        let base = self.prim.positions.len() as u32;
        let both_normals = self.prim.normals.len() == self.prim.positions.len() && o.prim.normals.len() == o.prim.positions.len();
        let both_values = self.values.len() == self.prim.positions.len() && o.values.len() == o.prim.positions.len();
        if !both_values && (!self.values.is_empty() || !o.values.is_empty()) {
            // one side has values and the other not: the side without gets "no value"
            self.values.resize(self.prim.positions.len(), f64::NAN);
            let mut ov = o.values;
            ov.resize(o.prim.positions.len(), f64::NAN);
            self.values.extend(ov);
        } else if both_values {
            self.values.extend(o.values);
        }
        self.prim.positions.extend(o.prim.positions);
        if both_normals {
            self.prim.normals.extend(o.prim.normals);
        } else {
            self.prim.normals.clear();
        }
        self.prim.indices.extend(o.prim.indices.iter().map(|i| i + base));
    }

    /// Total area, for tests and checks.
    pub fn area(&self) -> f64 {
        let p = &self.prim.positions;
        let v = |i: u32| p[i as usize].map(|x| x as f64);
        self.prim.indices.as_chunks::<3>().0.iter().map(|t| 0.5 * norm(cross(sub(v(t[1]), v(t[0])), sub(v(t[2]), v(t[0]))))).sum()
    }
}

impl Valued<LineSet> {
    /// Number of polylines.
    pub fn lines(&self) -> usize {
        self.prim.strips.len().saturating_sub(1)
    }

    /// Add one polyline (global frame) with a value per point (or none).
    pub fn push(&mut self, pts: &[V3], vals: Option<&[f64]>) {
        if pts.len() < 2 {
            return;
        }
        if self.prim.strips.is_empty() {
            self.prim.strips.push(0);
        }
        let before = self.prim.positions.len();
        self.prim.positions.extend(pts.iter().map(|p| f32s(*p)));
        match vals {
            Some(v) => {
                self.values.resize(before, f64::NAN);
                self.values.extend(v.iter().take(pts.len()));
                self.values.resize(self.prim.positions.len(), f64::NAN);
            }
            None if !self.values.is_empty() => self.values.resize(self.prim.positions.len(), f64::NAN),
            None => {}
        }
        self.prim.strips.push(self.prim.positions.len() as u32);
    }

    /// Add `o`'s polylines.
    pub fn append(&mut self, o: Valued<LineSet>) {
        if o.prim.positions.is_empty() {
            return;
        }
        if self.prim.positions.is_empty() {
            let (color, width) = (self.prim.color, self.prim.width);
            *self = o;
            self.prim.color = color;
            self.prim.width = width;
            return;
        }
        let base = self.prim.positions.len() as u32;
        if !self.values.is_empty() || !o.values.is_empty() {
            self.values.resize(self.prim.positions.len(), f64::NAN);
            let mut ov = o.values;
            ov.resize(o.prim.positions.len(), f64::NAN);
            self.values.extend(ov);
        }
        self.prim.positions.extend(o.prim.positions);
        self.prim.strips.extend(o.prim.strips.iter().skip(1).map(|s| s + base));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::motion::quat_axis_angle;

    #[test]
    fn frames_round_trip() {
        let tr = Transform { rotation: quat_axis_angle([0.3, -1.0, 0.5], 0.7), translation: [1.0, 2.0, -3.0] };
        let f = Frame::new(&tr);
        let p = [0.4, -0.2, 1.3];
        let g = f.to_global(p);
        let q = tr.apply(p);
        assert!((0..3).all(|k| (g[k] - q[k]).abs() < 1e-12));
        let back = f.to_zone(g);
        assert!((0..3).all(|k| (back[k] - p[k]).abs() < 1e-12));
    }

    #[test]
    fn plane_bases_are_right_handed() {
        for n in [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0], unit([1.0, 2.0, -0.5])] {
            let (u, v) = plane_basis(n);
            let c = cross(u, v);
            assert!((0..3).all(|k| (c[k] - n[k]).abs() < 1e-12), "{n:?}");
            assert!(dot(u, n).abs() < 1e-12 && dot(v, n).abs() < 1e-12);
        }
        assert_eq!(plane_basis([0.0, 0.0, 1.0]).0, [1.0, 0.0, 0.0]);
    }

    #[test]
    fn marching_tets_cases() {
        let mut t = vec![];
        march_tet(&[1.0, -1.0, -1.0, -1.0], &mut t);
        assert_eq!(t.len(), 1);
        assert!(t[0].iter().all(|e| e.a == 0 && (e.t - 0.5).abs() < 1e-12));
        t.clear();
        march_tet(&[1.0, 1.0, -1.0, -3.0], &mut t);
        assert_eq!(t.len(), 2);
        t.clear();
        march_tet(&[1.0, 1.0, 1.0, 1.0], &mut t);
        assert!(t.is_empty());
        // a corner exactly on the level is that corner
        march_tet(&[0.0, -1.0, -1.0, -1.0], &mut t);
        assert!(t[0].iter().all(|e| e.a == 0 && e.b == 0));
    }
}
