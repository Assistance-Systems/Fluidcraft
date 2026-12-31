// SPDX-License-Identifier: AGPL-3.0-or-later
//! Values between cell centres: at the corners of cells, which sections, isosurfaces and surfaces
//! are drawn with, and at any point, for probes, streamlines and arrows.
//!
//! **Corner values.**
//! * Lattice: each node gets the average of the drawn cells around it. On the outer faces of the
//!   lattice the two layers of cells inside are extrapolated linearly when they are all drawn, so
//!   a linear field is exact right up to the edge.
//! * Polyhedral mesh: each point gets the inverse-distance average of the drawn cells around it,
//!   each cell's value first carried to the point with the cell's least-squares gradient. That
//!   makes linear fields exact on any mesh, distorted or not. Inside the flow the result is kept
//!   within the values of the cells around the point, so it never overshoots. At the boundary it
//!   may go past them, as a linear field does, and there [`Slope::over`] keeps out the gradients
//!   that say nothing about the point. A plate one cell thick, such as a fin, has the values of its
//!   cells on both faces: nothing says how they change across it. Face centres get the same
//!   treatment from the one or two cells of the face.
//!
//! **Values at a point.**
//! * Lattice: trilinear between the eight cell centres around the point, the weights shared out
//!   over the drawn ones.
//! * Polyhedral mesh: the cell holding the point is found (walking from the previous cell when
//!   tracing, otherwise through a bounding volume hierarchy of the cells, `mesh::search::Bvh`).
//!   The cell is split into tetrahedra (cell centre, face centre, two points of a face edge: the
//!   split the point search uses) and the value is the barycentric mix of the cell, face-centre
//!   and corner values of the tetrahedron holding the point. Why corner values rather than the
//!   cell value plus its gradient: the result is continuous from one cell to the next, so a probe
//!   line plots without steps and streamlines turn smoothly, and a probe reads the same corner
//!   values the sections and isosurfaces are drawn with, so it shows what the picture shows.
//!   Linear fields stay exact.
//!
//! The point → cell adjacency and the search tree of a polyhedral mesh are built once and kept
//! while the mesh is in use (keyed by the mesh's `Arc`).
//!
//! Values are generic over `N` numbers per cell: 1 for scalars, 3 for vectors.

use crate::data::{FieldSet, Values, Zone, ZoneMesh};
use crate::geom::{dot, norm, sub, Frame, Lattice, V3};
use crate::grad;
use fluidcraft_case::field::CellType;
use fluidcraft_case::scene::FieldRef;
use fluidcraft_mesh::search::{barycentric, Aabb, Bvh};
use fluidcraft_mesh::PolyMesh;
use rayon::prelude::*;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, Weak};

#[inline]
fn finite<const N: usize>(v: &[f64; N]) -> bool {
    v.iter().all(|x| x.is_finite())
}

/// Is cell `c` drawn? Cells past the end of the mask count as active.
#[inline]
pub fn drawn(mask: &[CellType], c: usize) -> bool {
    mask.get(c).copied().unwrap_or_default().drawn()
}

/// What interpolation needs to know about a polyhedral mesh besides the mesh itself: the cells
/// around each point with their inverse-distance weights, which points lie on the boundary and,
/// built on first use, a search tree of the cells.
pub struct Topology {
    point_start: Vec<usize>,
    point_cells: Vec<u32>,
    point_weight: Vec<f64>,
    boundary: Vec<bool>,
    bvh: OnceLock<Bvh>,
}

impl Topology {
    fn build(mesh: &PolyMesh) -> Topology {
        let (nc, np) = (mesh.n_cells(), mesh.n_points());
        let lists: Vec<Vec<u32>> = (0..nc)
            .into_par_iter()
            .map(|c| {
                let mut v: Vec<u32> = mesh.cell_faces(c).iter().flat_map(|&f| mesh.face(f).iter().map(|&p| p as u32)).collect();
                v.sort_unstable();
                v.dedup();
                v
            })
            .collect();
        let mut start = vec![0usize; np + 1];
        for l in &lists {
            for &p in l {
                start[p as usize + 1] += 1;
            }
        }
        for p in 0..np {
            start[p + 1] += start[p];
        }
        let mut fill = start.clone();
        let mut cells = vec![0u32; start[np]];
        for (c, l) in lists.iter().enumerate() {
            for &p in l {
                cells[fill[p as usize]] = c as u32;
                fill[p as usize] += 1;
            }
        }
        drop(lists);
        let (pts, cc) = (mesh.points(), mesh.cell_centres());
        let mut weight = vec![0.0; cells.len()];
        for p in 0..np {
            for i in start[p]..start[p + 1] {
                weight[i] = 1.0 / norm(sub(cc[cells[i] as usize], pts[p])).max(1e-300);
            }
        }
        let mut boundary = vec![false; np];
        for f in mesh.n_internal_faces()..mesh.n_faces() {
            for &p in mesh.face(f) {
                boundary[p] = true;
            }
        }
        Topology { point_start: start, point_cells: cells, point_weight: weight, boundary, bvh: OnceLock::new() }
    }

    /// The cells around point `p`.
    pub fn cells_of(&self, p: usize) -> &[u32] {
        &self.point_cells[self.point_start[p]..self.point_start[p + 1]]
    }

    /// Is point `p` on the boundary of the mesh?
    pub fn on_boundary(&self, p: usize) -> bool {
        self.boundary[p]
    }

    /// A search tree over the cells' boxes (built the first time it is asked for).
    ///
    /// Built on the thread that asks, without rayon: the first request often comes from inside
    /// a parallel loop (a cell fill's chunks of triangles, glyphs), and a rayon worker building
    /// the tree inside the `OnceLock` could take another chunk of that loop while it waited for
    /// its own pieces of work, ask for the tree again and wait for itself.
    pub fn bvh(&self, mesh: &PolyMesh) -> &Bvh {
        self.bvh.get_or_init(|| {
            let pts = mesh.points();
            let boxes: Vec<Aabb> = (0..mesh.n_cells())
                .map(|c| {
                    let mut b = Aabb::EMPTY;
                    for &f in mesh.cell_faces(c) {
                        for &p in mesh.face(f) {
                            b.grow(pts[p]);
                        }
                    }
                    b.inflate(1e-6 * b.diagonal())
                })
                .collect();
            Bvh::new(boxes)
        })
    }
}

type TopologyCache = Vec<(Weak<PolyMesh>, Arc<Topology>)>;
static TOPOLOGIES: Mutex<TopologyCache> = Mutex::new(Vec::new());

fn cache() -> MutexGuard<'static, TopologyCache> {
    TOPOLOGIES.lock().unwrap_or_else(|e| e.into_inner())
}

fn cached(v: &mut TopologyCache, mesh: &Arc<PolyMesh>) -> Option<Arc<Topology>> {
    // a mesh that is gone leaves its entry; its `Weak` keeps the address from being reused until then
    v.retain(|(w, _)| w.strong_count() > 0);
    v.iter().find(|(w, _)| std::ptr::eq(w.as_ptr(), Arc::as_ptr(mesh))).map(|(_, t)| t.clone())
}

/// The topology of `mesh`, built once per mesh and kept while the mesh lives (the last few meshes).
pub fn topology(mesh: &Arc<PolyMesh>) -> Arc<Topology> {
    if let Some(t) = cached(&mut cache(), mesh) {
        return t;
    }
    let t = Arc::new(Topology::build(mesh));
    let mut v = cache();
    if let Some(t) = cached(&mut v, mesh) {
        return t;
    }
    if v.len() >= 8 {
        v.remove(0);
    }
    v.push((Arc::downgrade(mesh), t.clone()));
    t
}

/// Least-squares sums for one cell's gradient.
#[derive(Clone, Copy)]
struct Lsq<const N: usize> {
    m: [[f64; 3]; 3],
    r: [V3; N],
}

impl<const N: usize> Default for Lsq<N> {
    fn default() -> Self {
        Lsq { m: [[0.0; 3]; 3], r: [[0.0; 3]; N] }
    }
}

/// How a cell's value changes around its centre, per component: its gradient, the most the cell
/// differs from a neighbour the gradient was made from, and the most the gradient misses one by.
#[derive(Clone, Copy, Debug)]
pub struct Slope<const N: usize> {
    gradient: [V3; N],
    most: [f64; N],
    misfit: [f64; N],
}

impl<const N: usize> Default for Slope<N> {
    fn default() -> Self {
        Slope { gradient: [[0.0; 3]; N], most: [0.0; N], misfit: [0.0; N] }
    }
}

/// The neighbours it takes to tell a gradient that holds from one that does not: it gives back
/// three whatever they are.
const JUDGES: usize = 4;

impl<const N: usize> Slope<N> {
    /// The change of component `k` over `d`, from the cell's centre to one of its points. What
    /// the gradient misses a neighbour by grows as the square of the distance, the change as the
    /// distance: it is followed as long as the change is the greater, and past that the cell's
    /// own value stands. A linear field it gives back exactly, and it is followed anywhere.
    ///
    /// A prism cell squeezed at an edge has a neighbour almost on top of it. The difference
    /// between the two, carried to a corner hundreds of times further away, gave 6000 m/s beside
    /// a car in a wind of 30; it misses the other neighbours by as much.
    #[inline]
    fn over(&self, k: usize, d: V3) -> f64 {
        let change = dot(self.gradient[k], d);
        if change.abs() * self.misfit[k] <= self.most[k] * self.most[k] {
            change
        } else {
            0.0
        }
    }
}

impl<const N: usize> Lsq<N> {
    #[inline]
    fn add(&mut self, d: V3, v: &[f64; N], vc: &[f64; N]) {
        let w = 1.0 / dot(d, d);
        if !w.is_finite() {
            return;
        }
        for i in 0..3 {
            for j in 0..3 {
                self.m[i][j] += w * d[i] * d[j];
            }
        }
        for k in 0..N {
            let dv = w * (v[k] - vc[k]);
            for (r, di) in self.r[k].iter_mut().zip(d) {
                *r += dv * di;
            }
        }
    }

    /// The gradient, and how many directions the neighbours reach well ([`grad::inverse`]).
    fn solve(&self, enough: impl Fn(V3) -> bool) -> ([V3; N], usize) {
        let (inv, well) = grad::inverse(self.m, enough);
        (self.r.map(|r| inv.map(|row| dot(row, r))), well)
    }
}

/// Least-squares gradient of each component of the cell values of a polyhedral zone, and how well
/// it holds, from the drawn face neighbours, widened to the cells around the cell's points where
/// the face neighbours do not reach three directions well or are too few to judge the gradient by.
/// Zero for cells not drawn, without a value or beside a drawn cell without one, or where `need` is
/// false, and across a plate one cell thick.
pub fn slopes<const N: usize>(mask: &[CellType], mesh: &PolyMesh, topo: &Topology, cells: &[[f64; N]], need: Option<&[bool]>) -> Vec<Slope<N>> {
    let cc = mesh.cell_centres();
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let ni = nb.len();
    let ok = |c: usize| drawn(mask, c) && finite(&cells[c]);
    let gap = |c: usize| drawn(mask, c) && !finite(&cells[c]);
    let gaps = (0..mesh.n_cells()).into_par_iter().any(gap);
    (0..mesh.n_cells())
        .into_par_iter()
        .map_init(Vec::new, |around: &mut Vec<usize>, c| {
            if need.is_some_and(|n| !n[c]) || !ok(c) {
                return Slope::default();
            }
            let at_points = || mesh.cell_faces(c).iter().flat_map(|&f| mesh.face(f)).flat_map(|&p| topo.cells_of(p)).map(|&n| n as usize);
            // y⁺ and wall shear live in the cells at the walls only: nothing says how they change
            // away from the wall, and the wall's points have such cells all around
            if gaps && at_points().any(gap) {
                return Slope::default();
            }
            let (xc, vc) = (cc[c], cells[c]);
            let fit = |around: &[usize]| {
                let mut acc = Lsq::<N>::default();
                for &n in around {
                    acc.add(sub(cc[n], xc), &cells[n], &vc);
                }
                acc.solve(|e| {
                    let own = mesh.cell_faces(c).iter().flat_map(|&f| mesh.face(f)).map(|&p| mesh.points()[p]);
                    grad::reaches(e, xc, around.iter().map(|&n| cc[n]), own)
                })
            };
            around.clear();
            around.extend(mesh.cell_faces(c).iter().filter(|&&f| f < ni).map(|&f| if own[f] == c { nb[f] } else { own[f] }).filter(|&n| ok(n)));
            let (mut gradient, well) = fit(around);
            if around.len() < JUDGES || well < 3 {
                around.clear();
                around.extend(at_points());
                around.sort_unstable();
                around.dedup();
                around.retain(|&n| n != c && ok(n));
                gradient = fit(around).0;
            }
            let mut slope = Slope { gradient, ..Slope::default() };
            for &n in around.iter() {
                let d = sub(cc[n], xc);
                for k in 0..N {
                    let differs = cells[n][k] - vc[k];
                    slope.most[k] = slope.most[k].max(differs.abs());
                    slope.misfit[k] = slope.misfit[k].max((dot(slope.gradient[k], d) - differs).abs());
                }
            }
            if around.len() < JUDGES {
                // no change past what the cells differ by
                slope.misfit = slope.most;
            }
            slope
        })
        .collect()
}

/// Values at the points of a polyhedral zone (NaN where no drawn cell with a value touches the
/// point, or where `need` is false); see the module notes.
pub fn poly_point_values<const N: usize>(mask: &[CellType], mesh: &PolyMesh, topo: &Topology, cells: &[[f64; N]], slopes: &[Slope<N>], need: Option<&[bool]>) -> Vec<[f64; N]> {
    let (pts, cc) = (mesh.points(), mesh.cell_centres());
    (0..mesh.n_points())
        .into_par_iter()
        .map(|p| {
            if need.is_some_and(|n| !n[p]) {
                return [f64::NAN; N];
            }
            let x = pts[p];
            let mut acc = [0.0; N];
            let mut wsum = 0.0;
            let mut lo = [f64::INFINITY; N];
            let mut hi = [f64::NEG_INFINITY; N];
            let mut all = true;
            for i in topo.point_start[p]..topo.point_start[p + 1] {
                let c = topo.point_cells[i] as usize;
                if !drawn(mask, c) || !finite(&cells[c]) {
                    all = false;
                    continue;
                }
                let w = topo.point_weight[i];
                let d = sub(x, cc[c]);
                for k in 0..N {
                    acc[k] += w * (cells[c][k] + slopes[c].over(k, d));
                    lo[k] = lo[k].min(cells[c][k]);
                    hi[k] = hi[k].max(cells[c][k]);
                }
                wsum += w;
            }
            if wsum.is_nan() || wsum <= 0.0 {
                return [f64::NAN; N];
            }
            let mut v = acc.map(|a| a / wsum);
            if all && !topo.boundary[p] {
                for k in 0..N {
                    v[k] = v[k].clamp(lo[k], hi[k]);
                }
            }
            v
        })
        .collect()
}

/// Values at the face centres of a polyhedral zone, from the drawn cells of each face carried
/// there with their gradients and kept within the values of the face's points and cells (NaN
/// where `need` is false or the face has no drawn cell).
pub fn poly_face_values<const N: usize>(mask: &[CellType], mesh: &PolyMesh, cells: &[[f64; N]], slopes: &[Slope<N>], points: &[[f64; N]], need: Option<&[bool]>) -> Vec<[f64; N]> {
    let (fc, cc) = (mesh.face_centres(), mesh.cell_centres());
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    (0..mesh.n_faces())
        .into_par_iter()
        .map(|f| {
            if need.is_some_and(|n| !n[f]) {
                return [f64::NAN; N];
            }
            let x = fc[f];
            let mut acc = [0.0; N];
            let mut wsum = 0.0;
            let mut lo = [f64::INFINITY; N];
            let mut hi = [f64::NEG_INFINITY; N];
            let sides = [Some(own[f]), nb.get(f).copied()];
            for c in sides.into_iter().flatten() {
                if !drawn(mask, c) || !finite(&cells[c]) {
                    continue;
                }
                let d = sub(x, cc[c]);
                let w = 1.0 / norm(d).max(1e-300);
                for k in 0..N {
                    acc[k] += w * (cells[c][k] + slopes[c].over(k, d));
                    lo[k] = lo[k].min(cells[c][k]);
                    hi[k] = hi[k].max(cells[c][k]);
                }
                wsum += w;
            }
            if wsum.is_nan() || wsum <= 0.0 {
                return [f64::NAN; N];
            }
            for &p in mesh.face(f) {
                if finite(&points[p]) {
                    for k in 0..N {
                        lo[k] = lo[k].min(points[p][k]);
                        hi[k] = hi[k].max(points[p][k]);
                    }
                }
            }
            let mut v = acc.map(|a| a / wsum);
            for k in 0..N {
                v[k] = v[k].clamp(lo[k], hi[k]);
            }
            v
        })
        .collect()
}

#[inline]
fn weight(f: f64, d: usize, two: bool) -> f64 {
    if !two {
        1.0
    } else if d == 0 {
        1.0 - f
    } else {
        f
    }
}

/// Value on a lattice at `s`, in cell coordinates ((p − origin) / h − ½, so cell centres sit at
/// whole numbers): trilinear between the eight cells around. When all eight are drawn this is
/// plain trilinear interpolation, and in the outer half cells a linear extrapolation; otherwise
/// the weights (clamped to the cells) are shared out over the drawn ones. None when no drawn
/// cell with a value has weight.
pub fn lattice_value<const N: usize>(mask: &[CellType], lat: &Lattice, cells: &[[f64; N]], s: V3) -> Option<[f64; N]> {
    let d = lat.dims;
    if lat.n_cells() == 0 {
        return None;
    }
    let mut i0 = [0usize; 3];
    let mut f = [0.0f64; 3];
    let mut two = [false; 3];
    for a in 0..3 {
        if d[a] >= 2 {
            let i = (s[a].floor() as i64).clamp(0, d[a] as i64 - 2);
            i0[a] = i as usize;
            f[a] = s[a] - i as f64;
            two[a] = true;
        }
    }
    let span = two.map(|t| if t { 2 } else { 1 });
    let mut stencil = [(0usize, [0usize; 3]); 8];
    let mut n = 0;
    let mut full = true;
    for dk in 0..span[2] {
        for dj in 0..span[1] {
            for di in 0..span[0] {
                let c = lat.cell(i0[0] + di, i0[1] + dj, i0[2] + dk);
                full &= drawn(mask, c) && finite(&cells[c]);
                stencil[n] = (c, [di, dj, dk]);
                n += 1;
            }
        }
    }
    let mut acc = [0.0; N];
    if full {
        for (c, o) in &stencil[..n] {
            let w = weight(f[0], o[0], two[0]) * weight(f[1], o[1], two[1]) * weight(f[2], o[2], two[2]);
            for k in 0..N {
                acc[k] += w * cells[*c][k];
            }
        }
        return Some(acc);
    }
    let fc = f.map(|x| x.clamp(0.0, 1.0));
    let mut wsum = 0.0;
    for (c, o) in &stencil[..n] {
        if drawn(mask, *c) && finite(&cells[*c]) {
            let w = weight(fc[0], o[0], two[0]) * weight(fc[1], o[1], two[1]) * weight(fc[2], o[2], two[2]);
            for k in 0..N {
                acc[k] += w * cells[*c][k];
            }
            wsum += w;
        }
    }
    (wsum > 1e-12).then(|| acc.map(|a| a / wsum))
}

/// Value at lattice node (i, j, k): the average of the drawn cells around it, extrapolated on the
/// lattice's outer faces (see [`lattice_value`]); NaN when no drawn cell touches it.
#[inline]
pub fn lattice_node<const N: usize>(mask: &[CellType], lat: &Lattice, cells: &[[f64; N]], i: usize, j: usize, k: usize) -> [f64; N] {
    lattice_value(mask, lat, cells, [i as f64 - 0.5, j as f64 - 0.5, k as f64 - 0.5]).unwrap_or([f64::NAN; N])
}

/// Values at every node of a lattice (NaN where `need` is false).
pub fn lattice_node_values<const N: usize>(mask: &[CellType], lat: &Lattice, cells: &[[f64; N]], need: Option<&[bool]>) -> Vec<[f64; N]> {
    (0..lat.n_nodes())
        .into_par_iter()
        .map(|n| {
            if need.is_some_and(|m| !m[n]) {
                return [f64::NAN; N];
            }
            let [i, j, k] = lat.node_ijk(n);
            lattice_node(mask, lat, cells, i, j, k)
        })
        .collect()
}

/// Corner values of one zone: what sections, isosurfaces and surfaces are drawn with.
#[derive(Clone, Debug, Default)]
pub struct Corners<const N: usize> {
    /// Lattice: one per node; polyhedral mesh: one per mesh point.
    pub points: Vec<[f64; N]>,
    /// Polyhedral mesh: one per face, at its centre (empty on a lattice and when not asked for).
    pub faces: Vec<[f64; N]>,
}

/// Corner values of `zone` from its cell values. `need_points` and `need_faces` (None: all)
/// limit the work to the corners a shape uses; `faces` asks for face-centre values at all.
pub fn corners<const N: usize>(zone: &Zone, cells: &[[f64; N]], need_points: Option<&[bool]>, need_faces: Option<&[bool]>, faces: bool) -> Corners<N> {
    match &zone.mesh {
        ZoneMesh::Lattice { dims, origin, spacing } => {
            let lat = Lattice { dims: *dims, origin: *origin, h: *spacing };
            Corners { points: lattice_node_values(&zone.mask, &lat, cells, need_points), faces: vec![] }
        }
        ZoneMesh::Poly(mesh) => {
            let topo = topology(mesh);
            let need_grad = match (need_points, need_faces) {
                (Some(np), Some(nf)) => {
                    let mut g = vec![false; mesh.n_cells()];
                    for (p, _) in np.iter().enumerate().filter(|(_, n)| **n) {
                        for &c in topo.cells_of(p) {
                            g[c as usize] = true;
                        }
                    }
                    if faces {
                        let (own, nb) = (mesh.owner(), mesh.neighbour());
                        for (f, _) in nf.iter().enumerate().filter(|(_, n)| **n) {
                            g[own[f]] = true;
                            if let Some(n) = nb.get(f) {
                                g[*n] = true;
                            }
                        }
                    }
                    Some(g)
                }
                (Some(np), None) if !faces => Some({
                    let mut g = vec![false; mesh.n_cells()];
                    for (p, _) in np.iter().enumerate().filter(|(_, n)| **n) {
                        for &c in topo.cells_of(p) {
                            g[c as usize] = true;
                        }
                    }
                    g
                }),
                _ => None,
            };
            let slopes = slopes(&zone.mask, mesh, &topo, cells, need_grad.as_deref());
            let points = poly_point_values(&zone.mask, mesh, &topo, cells, &slopes, need_points);
            let faces = if faces { poly_face_values(&zone.mask, mesh, cells, &slopes, &points, need_faces) } else { vec![] };
            Corners { points, faces }
        }
    }
}

/// Cell values → values at the mesh points (lattice: at the nodes, index
/// i + (nx + 1)(j + (ny + 1) k)); NaN where no drawn cell touches the point.
pub fn point_values(zone: &Zone, cells: &[f64]) -> Vec<f64> {
    corners(zone, cells.as_chunks::<1>().0, None, None, false).points.into_flattened()
}

/// Cell vectors → vectors at the mesh points, as [`point_values`] (in the zone's frame).
pub fn point_vectors(zone: &Zone, cells: &[[f64; 3]]) -> Vec<[f64; 3]> {
    corners(zone, cells, None, None, false).points
}

/// How far `p` lies outside cell `c` of a polyhedral mesh, in barycentric units of its nearest
/// tetrahedron (≤ 0: inside).
fn outside_by(mesh: &PolyMesh, c: usize, p: V3) -> f64 {
    let (x0, fc, pts) = (mesh.cell_centres()[c], mesh.face_centres(), mesh.points());
    let mut best = f64::INFINITY;
    for &f in mesh.cell_faces(c) {
        let face = mesh.face(f);
        for i in 0..face.len() {
            if let Some(b) = barycentric(x0, fc[f], pts[face[i]], pts[face[(i + 1) % face.len()]], p) {
                let m = -b.iter().copied().fold(f64::INFINITY, f64::min);
                if m < best {
                    best = m;
                    if best <= 0.0 {
                        return best;
                    }
                }
            }
        }
    }
    best
}

/// Inside a cell, in barycentric units.
const INSIDE: f64 = 1e-9;
/// Close enough to a cell to count as in it (round-off at the boundary), in barycentric units.
const NEAR: f64 = 1e-6;

/// The cell of a polyhedral mesh holding `p`: the cell `hint` or one of its face neighbours
/// when it is there (a point traced from there), otherwise found through the search tree.
pub fn locate_poly(mesh: &PolyMesh, topo: &Topology, p: V3, hint: Option<usize>) -> Option<usize> {
    if let Some(c) = hint.filter(|c| *c < mesh.n_cells()) {
        if outside_by(mesh, c, p) <= INSIDE {
            return Some(c);
        }
        let (own, nb) = (mesh.owner(), mesh.neighbour());
        for &f in mesh.cell_faces(c) {
            if f < nb.len() {
                let n = if own[f] == c { nb[f] } else { own[f] };
                if outside_by(mesh, n, p) <= INSIDE {
                    return Some(n);
                }
            }
        }
    }
    if !p.iter().all(|x| x.is_finite()) {
        return None;
    }
    let mut best: Option<(f64, usize)> = None;
    topo.bvh(mesh).query_point(p, |c| {
        let o = outside_by(mesh, c, p);
        if best.is_none_or(|(b, _)| o < b) {
            best = Some((o, c));
        }
        o <= INSIDE
    });
    best.filter(|(o, _)| *o <= NEAR).map(|(_, c)| c)
}

/// Value at `p` in cell `c` of a polyhedral mesh: barycentric in the tetrahedron of the cell that
/// holds `p` (the nearest one when `p` is just outside).
fn poly_value<const N: usize>(mesh: &PolyMesh, cells: &[[f64; N]], corners: &Corners<N>, c: usize, p: V3) -> [f64; N] {
    let (x0, fc, pts) = (mesh.cell_centres()[c], mesh.face_centres(), mesh.points());
    let mut best = (f64::NEG_INFINITY, [0.0; 4], 0usize, 0usize, 0usize);
    'search: for &f in mesh.cell_faces(c) {
        let face = mesh.face(f);
        let n = face.len();
        for i in 0..n {
            let (a, b) = (face[i], face[(i + 1) % n]);
            if let Some(l) = barycentric(x0, fc[f], pts[a], pts[b], p) {
                let m = l.iter().copied().fold(f64::INFINITY, f64::min);
                if m > best.0 {
                    best = (m, l, f, a, b);
                    if m >= 0.0 {
                        break 'search;
                    }
                }
            }
        }
    }
    if best.0 == f64::NEG_INFINITY {
        return cells[c];
    }
    let (_, l, f, a, b) = best;
    let vs = [cells[c], corners.faces[f], corners.points[a], corners.points[b]];
    if !vs.iter().all(finite) {
        return cells[c];
    }
    let mut out = [0.0; N];
    for k in 0..N {
        out[k] = l[0] * vs[0][k] + l[1] * vs[1][k] + l[2] * vs[2][k] + l[3] * vs[3][k];
    }
    out
}

enum Grid<const N: usize> {
    Lattice(Lattice),
    Poly { mesh: Arc<PolyMesh>, topo: Arc<Topology>, corners: Corners<N> },
}

/// One field of one zone, ready to be read at any point.
struct ZoneSampler<const N: usize> {
    zone: usize,
    frame: Frame,
    mask: Arc<Vec<CellType>>,
    cells: Vec<[f64; N]>,
    grid: Grid<N>,
}

impl<const N: usize> ZoneSampler<N> {
    fn new(index: usize, zone: &Zone, cells: Vec<[f64; N]>) -> ZoneSampler<N> {
        let grid = match &zone.mesh {
            ZoneMesh::Lattice { dims, origin, spacing } => Grid::Lattice(Lattice { dims: *dims, origin: *origin, h: *spacing }),
            ZoneMesh::Poly(mesh) => Grid::Poly { mesh: mesh.clone(), topo: topology(mesh), corners: corners(zone, &cells, None, None, true) },
        };
        ZoneSampler { zone: index, frame: Frame::new(&zone.transform), mask: zone.mask.clone(), cells, grid }
    }

    /// The drawn cell holding `p` (zone frame).
    fn locate(&self, p: V3, hint: Option<usize>) -> Option<usize> {
        let c = match &self.grid {
            Grid::Lattice(l) => {
                let [i, j, k] = l.cell_at(p)?;
                l.cell(i, j, k)
            }
            Grid::Poly { mesh, topo, .. } => locate_poly(mesh, topo, p, hint)?,
        };
        drawn(&self.mask, c).then_some(c)
    }

    fn value(&self, c: usize, p: V3) -> [f64; N] {
        match &self.grid {
            Grid::Lattice(l) => {
                let s = [0, 1, 2].map(|a| (p[a] - l.origin[a]) / l.h - 0.5);
                lattice_value(&self.mask, l, &self.cells, s).unwrap_or(self.cells[c])
            }
            Grid::Poly { mesh, corners, .. } => poly_value(mesh, &self.cells, corners, c, p),
        }
    }

    fn cell_size(&self, c: usize) -> f64 {
        match &self.grid {
            Grid::Lattice(l) => l.h,
            Grid::Poly { mesh, .. } => mesh.cell_volumes()[c].abs().cbrt(),
        }
    }
}

/// Where a point lies: a drawn cell of one zone (`zone` indexes `FieldSet::zones`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Location {
    pub zone: usize,
    pub cell: usize,
    slot: usize,
}

/// One field over every zone that has it, readable at any point of the global frame. Vectors
/// come out in the global frame. Where zones overlap (overset), the zone a traced point is
/// already in keeps it while it holds it; otherwise the zone with the smaller cell there wins.
pub struct Sampler<const N: usize> {
    zones: Vec<ZoneSampler<N>>,
    rotate: bool,
}

impl Sampler<1> {
    /// A scalar field (a component or magnitude, a derived field, a field function).
    pub fn scalar(set: &FieldSet, values: &dyn Values, f: &FieldRef) -> Result<Sampler<1>, String> {
        let mut zones = vec![];
        let mut err = None;
        for (zi, z) in set.zones.iter().enumerate() {
            match values.scalar(zi, f) {
                Ok(v) if v.len() == z.n_cells() => zones.push(ZoneSampler::new(zi, z, v.into_iter().map(|x| [x]).collect())),
                Ok(v) => {
                    err.get_or_insert_with(|| format!("\"{}\" has {} values for the {} cells of {}", f.label(), v.len(), z.n_cells(), z.name));
                }
                Err(e) => {
                    err.get_or_insert(e);
                }
            }
        }
        if zones.is_empty() {
            return Err(err.unwrap_or_else(|| "the solution has no zones".into()));
        }
        Ok(Sampler { zones, rotate: false })
    }

    /// A scalar field from cell values already fetched, one entry per zone (None: not in that zone).
    pub fn from_cells(set: &FieldSet, per_zone: &[Option<Vec<f64>>]) -> Sampler<1> {
        let zones = set
            .zones
            .iter()
            .enumerate()
            .filter_map(|(zi, z)| {
                let v = per_zone.get(zi)?.as_ref().filter(|v| v.len() == z.n_cells())?;
                Some(ZoneSampler::new(zi, z, v.iter().map(|x| [*x]).collect()))
            })
            .collect();
        Sampler { zones, rotate: false }
    }
}

impl Sampler<3> {
    /// A vector field, e.g. "Velocity"; its values are in each zone's frame and come out in the
    /// global frame.
    pub fn vector(set: &FieldSet, values: &dyn Values, name: &str) -> Result<Sampler<3>, String> {
        let mut zones = vec![];
        let mut err = None;
        for (zi, z) in set.zones.iter().enumerate() {
            match values.vector(zi, name) {
                Ok(v) if v.len() == z.n_cells() => zones.push(ZoneSampler::new(zi, z, v)),
                Ok(v) => {
                    err.get_or_insert_with(|| format!("\"{name}\" has {} values for the {} cells of {}", v.len(), z.n_cells(), z.name));
                }
                Err(e) => {
                    err.get_or_insert(e);
                }
            }
        }
        if zones.is_empty() {
            return Err(err.unwrap_or_else(|| "the solution has no zones".into()));
        }
        Ok(Sampler { zones, rotate: true })
    }
}

impl<const N: usize> Sampler<N> {
    /// Does any zone have the field?
    pub fn is_empty(&self) -> bool {
        self.zones.is_empty()
    }

    /// The drawn cell holding global point `p`, starting from `hint` (the previous point's place
    /// when tracing). None outside the flow: outside every zone or in a cell that is not drawn.
    pub fn locate(&self, p: V3, hint: Option<Location>) -> Option<Location> {
        if let Some(h) = hint {
            if let Some(z) = self.zones.get(h.slot) {
                if let Some(c) = z.locate(z.frame.to_zone(p), Some(h.cell)) {
                    return Some(Location { zone: z.zone, cell: c, slot: h.slot });
                }
            }
        }
        let mut best: Option<(f64, Location)> = None;
        for (slot, z) in self.zones.iter().enumerate() {
            if hint.is_some_and(|h| h.slot == slot) {
                continue; // searched above, the whole zone
            }
            if let Some(c) = z.locate(z.frame.to_zone(p), None) {
                let size = z.cell_size(c);
                if best.is_none_or(|(s, _)| size < s) {
                    best = Some((size, Location { zone: z.zone, cell: c, slot }));
                }
            }
        }
        best.map(|(_, l)| l)
    }

    /// The value at global point `p` in the cell `at` that holds it.
    pub fn value(&self, at: Location, p: V3) -> [f64; N] {
        let z = &self.zones[at.slot];
        let v = z.value(at.cell, z.frame.to_zone(p));
        if !self.rotate {
            return v;
        }
        let g = z.frame.dir_to_global(std::array::from_fn(|i| if i < N { v[i] } else { 0.0 }));
        let mut out = v;
        for (i, o) in out.iter_mut().enumerate().take(3) {
            *o = g[i];
        }
        out
    }

    /// The value the solver holds for the cell `at` (its zone's frame), not interpolated.
    pub fn cell_value(&self, at: Location) -> [f64; N] {
        self.zones[at.slot].cells[at.cell]
    }

    /// The value at global point `p`; None outside the flow.
    pub fn at(&self, p: V3) -> Option<[f64; N]> {
        let l = self.locate(p, None)?;
        Some(self.value(l, p))
    }

    /// The value of the cell whose centre is nearest global point `p`, wherever that is: what the finite-volume solver samples at
    /// a point. Of the first zone, the flow's; None when that is a lattice.
    pub fn nearest(&self, p: V3) -> Option<[f64; N]> {
        let z = self.zones.first().filter(|z| z.zone == 0)?;
        let Grid::Poly { mesh, .. } = &z.grid else { return None };
        let x = z.frame.to_zone(p);
        let away = |c: &V3| (0..3).map(|a| (c[a] - x[a]).powi(2)).sum::<f64>();
        let (_, v) = mesh.cell_centres().iter().zip(&z.cells).min_by(|a, b| away(a.0).total_cmp(&away(b.0)))?;
        Some(*v)
    }

    /// Size of the cell `at` (lattice spacing, or the cube root of the cell volume).
    pub fn cell_size(&self, at: Location) -> f64 {
        self.zones[at.slot].cell_size(at.cell)
    }

    /// Smallest cell size of the zones (lattice spacing; polyhedral: smallest cube root of a cell volume).
    pub fn smallest_cell(&self) -> f64 {
        self.zones
            .iter()
            .map(|z| match &z.grid {
                Grid::Lattice(l) => l.h,
                Grid::Poly { mesh, .. } => mesh.cell_volumes().iter().map(|v| v.abs().cbrt()).filter(|v| *v > 0.0).fold(f64::INFINITY, f64::min),
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// Largest magnitude of the cell values over drawn cells.
    pub fn max_magnitude(&self) -> f64 {
        self.zones
            .iter()
            .flat_map(|z| z.cells.iter().enumerate().filter(|(c, _)| drawn(&z.mask, *c)).map(|(_, v)| v.iter().map(|x| x * x).sum::<f64>().sqrt()))
            .filter(|m| m.is_finite())
            .fold(0.0, f64::max)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::data::{Field, FieldKind};
    use fluidcraft_case::motion::Transform;
    use fluidcraft_mesh::block::BlockMesh;

    /// A lattice zone of `dims` cells of size `h` from `origin`, every cell active, with a scalar
    /// "f" and a vector "Velocity" from the given functions of the cell centre.
    pub(crate) fn lattice_set(dims: [usize; 3], origin: V3, h: f64, f: impl Fn(V3) -> f64, u: impl Fn(V3) -> V3) -> FieldSet {
        let mesh = ZoneMesh::Lattice { dims, origin, spacing: h };
        let n = dims[0] * dims[1] * dims[2];
        let centres: Vec<V3> = (0..n).map(|c| mesh.cell_centre(c)).collect();
        let fv: Vec<f64> = centres.iter().map(|x| f(*x)).collect();
        let uv: Vec<f64> = centres.iter().flat_map(|x| u(*x)).collect();
        let z = Zone {
            name: "Tunnel".into(),
            mesh,
            transform: Transform::default(),
            mask: Arc::new(vec![CellType::Active; n]),
            fields: vec![Field::new("f", "Pa", FieldKind::Scalar, fv), Field::new("Velocity", "m/s", FieldKind::Vector, uv)],
        };
        FieldSet { zones: vec![z], ..Default::default() }
    }

    /// A distorted block mesh of `n` cells over [min, max], with "f" and "Velocity" as above.
    pub(crate) fn poly_set(n: [usize; 3], min: V3, max: V3, distortion: f64, f: impl Fn(V3) -> f64, u: impl Fn(V3) -> V3) -> FieldSet {
        let mesh = BlockMesh::new(n, min, max).distort(distortion).build().unwrap();
        let fv: Vec<f64> = mesh.cell_centres().iter().map(|x| f(*x)).collect();
        let uv: Vec<f64> = mesh.cell_centres().iter().flat_map(|x| u(*x)).collect();
        let nc = mesh.n_cells();
        let z = Zone {
            name: "Block".into(),
            mesh: ZoneMesh::Poly(Arc::new(mesh)),
            transform: Transform::default(),
            mask: Arc::new(vec![CellType::Active; nc]),
            fields: vec![Field::new("f", "Pa", FieldKind::Scalar, fv), Field::new("Velocity", "m/s", FieldKind::Vector, uv)],
        };
        FieldSet { zones: vec![z], ..Default::default() }
    }

    pub(crate) fn linear(x: V3) -> f64 {
        1.0 + 2.0 * x[0] - 3.0 * x[1] + 0.5 * x[2]
    }

    /// Points located on many rayon workers at once while the first of them builds the search
    /// tree. A worker that built the tree with rayon inside its `OnceLock` could take another
    /// chunk of the loop while it waited, ask for the tree again and wait for itself: the scene
    /// test of cell values hung now and then, and this test hung within ten rounds.
    #[test]
    fn points_located_in_parallel_while_the_search_tree_is_built() {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            // a few chunks of points, as a cell fill hands its triangles out: the workers left
            // over take the tree's own pieces of work
            let chunks = rayon::current_num_threads().max(4);
            for round in 0..60 {
                let mesh = Arc::new(BlockMesh::new([20, 20, 20], [0.0; 3], [1.0; 3]).distort(0.2).build().unwrap());
                let topo = topology(&mesh);
                let found: usize = (0..chunks)
                    .into_par_iter()
                    .map(|k| {
                        (0..64)
                            .filter(|i| {
                                let t = (k * 64 + i) as f64 / (chunks * 64) as f64;
                                locate_poly(&mesh, &topo, [0.01 + 0.98 * t, 0.5 + 0.3 * (7.0 * t).sin(), 0.5], None).is_some()
                            })
                            .count()
                    })
                    .sum();
                assert_eq!(found, chunks * 64, "round {round}");
            }
            let _ = tx.send(());
        });
        match rx.recv_timeout(std::time::Duration::from_secs(120)) {
            Ok(()) => {}
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("locating points in parallel while the search tree is built hung"),
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => panic!("a round failed (see the panic above)"),
        }
    }

    #[test]
    fn corner_values_of_a_linear_field_are_exact() {
        let lat = lattice_set([6, 5, 4], [-1.0, 0.0, 0.5], 0.25, linear, |_| [0.0; 3]);
        let poly = poly_set([6, 5, 4], [-1.0, 0.0, 0.5], [0.5, 1.25, 1.5], 0.3, linear, |_| [0.0; 3]);
        for set in [lat, poly] {
            let z = &set.zones[0];
            let cells = z.field("f").unwrap().values.to_vec();
            let pv = point_values(z, &cells);
            let pts: Vec<V3> = match &z.mesh {
                ZoneMesh::Lattice { .. } => {
                    let l = Lattice::of(&z.mesh).unwrap();
                    (0..l.n_nodes()).map(|n| l.node_ijk(n)).map(|[i, j, k]| l.node_pos(i, j, k)).collect()
                }
                ZoneMesh::Poly(m) => m.points().to_vec(),
            };
            for (p, v) in pts.iter().zip(&pv) {
                assert!((v - linear(*p)).abs() < 1e-9, "{p:?}: {v} vs {}", linear(*p));
            }
        }
    }

    /// On every shape of cell, however stretched: a gradient that is right is followed anywhere.
    #[test]
    fn a_linear_field_is_exact_on_every_shape_of_cell() {
        use fluidcraft_mesh::block::CellShape;
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
            for (distortion, grading) in [(0.0, [1.0; 3]), (0.3, [1.0; 3]), (0.45, [1.0; 3]), (0.3, [8.0, 1.0, 0.125]), (0.0, [50.0, 1.0, 0.02])] {
                let mesh = Arc::new(BlockMesh::new([8, 7, 6], [0.0; 3], [1.0, 0.8, 0.6]).distort(distortion).grading(grading).shape(shape).build().unwrap());
                let mask = vec![CellType::Active; mesh.n_cells()];
                let topo = topology(&mesh);
                for a in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [2.0, -3.0, 0.5], [-0.3, 0.7, 1.0]] {
                    let cells: Vec<[f64; 1]> = mesh.cell_centres().iter().map(|x| [dot(a, *x)]).collect();
                    let points = poly_point_values(&mask, &mesh, &topo, &cells, &slopes(&mask, &mesh, &topo, &cells, None), None);
                    for (x, v) in mesh.points().iter().zip(&points) {
                        assert!((v[0] - dot(a, *x)).abs() < 1e-9, "{shape:?}, distorted {distortion}, graded {grading:?}, {a:?}: {} at {x:?}, not {}", v[0], dot(a, *x));
                    }
                }
            }
        }
    }

    /// The cells of a fin one cell thick lie in a plane but for a hair. What they differ by over
    /// that hair's breadth is not carried out to the faces of the fin, half a cell away.
    #[test]
    fn a_plate_one_cell_thick_has_the_values_of_its_cells_on_both_faces() {
        let f = |x: V3| (0.3 * x[0]).cos() + 0.02 * x[1] * x[1];
        for uneven in [0.0, 1e-6, 1e-4, 1e-3, 1e-2, 5e-2] {
            let mesh = Arc::new(crate::grad::tests::plate(uneven));
            let mask = vec![CellType::Active; mesh.n_cells()];
            let topo = topology(&mesh);
            let cells: Vec<[f64; 1]> = mesh.cell_centres().iter().map(|x| [f(*x)]).collect();
            let points = poly_point_values(&mask, &mesh, &topo, &cells, &slopes(&mask, &mesh, &topo, &cells, None), None);
            let e = mesh.points().iter().zip(&points).map(|(x, v)| (v[0] - f(*x)).abs()).fold(0.0, f64::max);
            assert!(e < 0.05, "uneven by {uneven}: error {e:.3}, where two cells differ by up to 0.4");
        }
    }

    /// A curved field is as right at the boundary as with every gradient followed all the way, and
    /// gets there with the square of the cell size.
    #[test]
    fn a_smooth_field_keeps_its_accuracy_at_the_boundary() {
        use fluidcraft_mesh::block::CellShape;
        let f = |x: V3| (3.0 * x[0]).sin() * (2.0 * x[1]).cos() * (1.0 + x[2] * x[2]);
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
            let errors = [1, 2].map(|n| {
                let mesh = Arc::new(BlockMesh::new([8 * n, 7 * n, 6 * n], [0.0; 3], [1.0, 0.8, 0.6]).distort(0.3).shape(shape).build().unwrap());
                let mask = vec![CellType::Active; mesh.n_cells()];
                let topo = topology(&mesh);
                let cells: Vec<[f64; 1]> = mesh.cell_centres().iter().map(|x| [f(*x)]).collect();
                let judged = slopes(&mask, &mesh, &topo, &cells, None);
                let followed: Vec<Slope<1>> = judged.iter().map(|s| Slope { misfit: [0.0], ..*s }).collect();
                [&judged, &followed].map(|s| {
                    let points = poly_point_values(&mask, &mesh, &topo, &cells, s, None);
                    let at_boundary: Vec<f64> = (0..mesh.n_points()).filter(|p| topo.on_boundary(*p)).map(|p| (points[p][0] - f(mesh.points()[p])).abs()).collect();
                    at_boundary.iter().sum::<f64>() / at_boundary.len() as f64
                })
            });
            for [judged, followed] in errors {
                assert!(judged < 1.01 * followed, "{shape:?}: {judged:.2e}, not {followed:.2e}");
            }
            assert!(errors[1][0] < errors[0][0] / 3.5, "{shape:?}: {errors:?}");
        }
    }

    /// y⁺ has a value in the cells at the walls only, and the walls' points stay within those
    /// around them.
    #[test]
    fn a_field_in_the_wall_cells_only_stays_within_them() {
        use fluidcraft_mesh::block::CellShape;
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
            let mesh = Arc::new(BlockMesh::new([6, 5, 5], [0.0; 3], [1.0, 0.8, 0.6]).distort(0.4).grading([4.0, 1.0, 0.25]).shape(shape).build().unwrap());
            let mask = vec![CellType::Active; mesh.n_cells()];
            let topo = topology(&mesh);
            let ni = mesh.neighbour().len();
            let cells: Vec<[f64; 1]> = (0..mesh.n_cells())
                .map(|c| {
                    let x = mesh.cell_centres()[c];
                    [if mesh.cell_faces(c).iter().any(|&f| f >= ni) { (7.0 * x[0]).sin() + (9.0 * x[1] * x[2]).cos() } else { f64::NAN }]
                })
                .collect();
            let points = poly_point_values(&mask, &mesh, &topo, &cells, &slopes(&mask, &mesh, &topo, &cells, None), None);
            for p in (0..mesh.n_points()).filter(|p| topo.on_boundary(*p)) {
                let around = || topo.cells_of(p).iter().map(|&c| cells[c as usize][0]).filter(|v| v.is_finite());
                let (lo, hi) = (around().fold(f64::MAX, f64::min), around().fold(f64::MIN, f64::max));
                assert!((lo - 1e-12..=hi + 1e-12).contains(&points[p][0]), "{shape:?}, point {p}: {} not within {lo}..{hi}", points[p][0]);
            }
        }
    }

    /// A cell around another, their centres almost in the same place, as layers squeezed at an
    /// edge have them: what the two differ by over that hair's breadth is not carried out to the
    /// corners.
    #[test]
    fn a_cell_almost_on_top_of_another_says_nothing_about_corners_far_away() {
        let corners = |lo: V3, hi: V3| [0, 1, 2, 3, 4, 5, 6, 7].map(|i| [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] }));
        // the sides of a box, normals out of it
        let sides = |at: usize| [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]].map(|f| f.map(|i| at + i).to_vec());
        let points = [corners([-0.5 + 1e-4, -0.5, -0.5], [0.5 + 1e-4, 0.5, 0.5]), corners([-1.0; 3], [1.0; 3])].concat();
        let patch = fluidcraft_mesh::Patch { name: "wall".into(), kind: fluidcraft_mesh::PatchKind::Wall, start: 6, len: 6 };
        let mesh = Arc::new(PolyMesh::new(points, [sides(0), sides(8)].concat(), [[0; 6], [1; 6]].concat(), vec![1; 6], vec![patch]).unwrap());
        let mask = vec![CellType::Active; 2];
        let topo = topology(&mesh);
        let cells = [[30.0], [20.0]];
        let values = poly_point_values(&mask, &mesh, &topo, &cells, &slopes(&mask, &mesh, &topo, &cells, None), None);
        assert!(norm(sub(mesh.cell_centres()[0], mesh.cell_centres()[1])) < 2e-4);
        for (x, v) in mesh.points().iter().zip(&values) {
            assert!((20.0..=30.0).contains(&v[0]), "{} at {x:?}", v[0]);
        }
    }

    #[test]
    fn corner_values_skip_cells_that_are_not_drawn() {
        let mut set = lattice_set([2, 1, 1], [0.0; 3], 1.0, |x| if x[0] < 1.0 { 1.0 } else { 100.0 }, |_| [0.0; 3]);
        Arc::make_mut(&mut set.zones[0].mask)[1] = CellType::Solid;
        let z = &set.zones[0];
        let pv = point_values(z, &z.field("f").unwrap().values);
        // nodes at x = 0 and 1 touch the drawn cell 0 (value 1); those at x = 2 only the solid cell
        let l = Lattice::of(&z.mesh).unwrap();
        for (n, v) in pv.iter().enumerate() {
            if l.node_ijk(n)[0] < 2 {
                assert_eq!(*v, 1.0, "node {n}");
            } else {
                assert!(v.is_nan(), "node {n}: {v}");
            }
        }
    }

    #[test]
    fn values_at_points_of_a_linear_field_are_exact() {
        let lat = lattice_set([8, 6, 5], [0.0; 3], 0.125, linear, |x| [x[1], -x[0], 0.5]);
        let poly = poly_set([7, 6, 5], [0.0; 3], [1.0, 0.75, 0.625], 0.3, linear, |x| [x[1], -x[0], 0.5]);
        for set in [lat, poly] {
            let s = Sampler::scalar(&set, &set, &FieldRef::new("f")).unwrap();
            let u = Sampler::vector(&set, &set, "Velocity").unwrap();
            let mut hint = None;
            for i in 0..=40 {
                // a line through the box, ends on its faces
                let t = i as f64 / 40.0;
                let p = [t, 0.75 * (1.0 - t), 0.625 * t * t];
                let at = s.locate(p, None).expect("inside");
                assert!((s.value(at, p)[0] - linear(p)).abs() < 1e-9, "{p:?}");
                hint = u.locate(p, hint);
                let v = u.value(hint.unwrap(), p);
                assert!((v[0] - p[1]).abs() < 1e-9 && (v[1] + p[0]).abs() < 1e-9 && (v[2] - 0.5).abs() < 1e-9, "{p:?}: {v:?}");
            }
            assert!(s.at([2.0, 0.1, 0.1]).is_none(), "outside the box");
        }
    }

    #[test]
    fn a_point_takes_the_value_of_the_nearest_cell() {
        let set = poly_set([4, 4, 4], [0.0; 3], [1.0; 3], 0.0, linear, |x| [x[1], -x[0], 0.5]);
        let s = Sampler::scalar(&set, &set, &FieldRef::new("f")).unwrap();
        // in a cell, near its edge, and outside the box, where nothing is interpolated
        for (p, centre) in [([0.4, 0.6, 0.1], [0.375, 0.625, 0.125]), ([0.26, 0.49, 0.51], [0.375, 0.375, 0.625]), ([2.0, 0.1, 0.1], [0.875, 0.125, 0.125])] {
            assert!((s.nearest(p).unwrap()[0] - linear(centre)).abs() < 1e-12, "{p:?}");
        }
        assert!(s.at([2.0, 0.1, 0.1]).is_none());
        // a lattice's points are always interpolated
        let lattice = lattice_set([8, 6, 5], [0.0; 3], 0.125, linear, |_| [0.0; 3]);
        assert!(Sampler::scalar(&lattice, &lattice, &FieldRef::new("f")).unwrap().nearest([0.4, 0.6, 0.1]).is_none());
    }

    #[test]
    fn vectors_turn_with_the_zone() {
        let mut set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |_| 0.0, |_| [1.0, 0.0, 0.0]);
        // the zone turned 90° about z and moved by (10, 0, 0)
        set.zones[0].transform = Transform { rotation: fluidcraft_case::motion::quat_axis_angle([0.0, 0.0, 1.0], std::f64::consts::FRAC_PI_2), translation: [10.0, 0.0, 0.0] };
        let u = Sampler::vector(&set, &set, "Velocity").unwrap();
        // zone point (0.5, 0.5, 0.5) is at global (9.5, 0.5, 0.5)
        let v = u.at([9.5, 0.5, 0.5]).expect("inside the moved zone");
        assert!((v[0]).abs() < 1e-12 && (v[1] - 1.0).abs() < 1e-12, "{v:?}");
        assert!(u.at([0.5, 0.5, 0.5]).is_none());
    }

    #[test]
    fn topology_is_shared_per_mesh() {
        let set = poly_set([3, 3, 3], [0.0; 3], [1.0; 3], 0.2, linear, |_| [0.0; 3]);
        let ZoneMesh::Poly(m) = &set.zones[0].mesh else { unreachable!() };
        let a = topology(m);
        let b = topology(m);
        assert!(Arc::ptr_eq(&a, &b));
        // the inner corner point of a 3×3×3 block touches 8 cells
        assert_eq!((0..m.n_points()).map(|p| a.cells_of(p).len()).max(), Some(8));
    }
}
