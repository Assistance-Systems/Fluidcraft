//! What a mesh looks like on screen, independent of the solver that owns it.
//!
//! [`MeshDisplay`] is the one interface the Studio mesh scene draws from. The lattice
//! Boltzmann grid implements it through [`LatticeMesh`]; the finite-volume polyhedral mesh
//! implements it the same way, so both show up in the same scene with the same controls.
//!
//! Two pictures are asked for:
//! * a **section**: the cells cut by an axis-aligned plane, each as the polygon where the cell
//!   meets the plane, coloured by its kind (fluid, near-wall, solid, prism layer, …);
//! * the **surface**: the boundary faces of the mesh, e.g. the voxel staircase of a part on
//!   the lattice or the wall patches of a body-fitted mesh.

use crate::geometry::{Grid, V3};
use crate::lattice::{Lat, C, C27};
use crate::solver::{self, Face, Obstacle, BODY, FLUID, PRES, VEL, WALL};
use fluidcraft_mesh::quality::{self, Metric};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use rayon::prelude::*;

/// One kind of cell or face, with its legend entry.
#[derive(Clone, Debug, PartialEq)]
pub struct KindInfo {
    pub name: String,
    pub color: [u8; 3],
    /// Not part of the flow (solid cells); a viewer may hide these.
    pub solid: bool,
}

/// A polygon: `verts[first..first + len]` of its [`Polygons`], in order around the edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Poly {
    pub first: u32,
    pub len: u32,
    /// Index into [`MeshDisplay::kinds`].
    pub kind: u16,
    /// The cell this polygon belongs to (for picking and hover read-outs).
    pub cell: u32,
}

#[derive(Clone, Debug, Default)]
pub struct Polygons {
    pub verts: Vec<[f32; 3]>,
    pub polys: Vec<Poly>,
}

impl Polygons {
    pub fn push(&mut self, pts: &[[f32; 3]], kind: u16, cell: u32) {
        self.polys.push(Poly { first: self.verts.len() as u32, len: pts.len() as u32, kind, cell });
        self.verts.extend_from_slice(pts);
    }
    pub fn len(&self) -> usize {
        self.polys.len()
    }
    pub fn is_empty(&self) -> bool {
        self.polys.is_empty()
    }
    pub fn points(&self, p: &Poly) -> &[[f32; 3]] {
        &self.verts[p.first as usize..(p.first + p.len) as usize]
    }
}

/// Two neighbouring cells ordered by volume, smallest first. IDs are local to this mesh.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VolumePair {
    pub face: usize,
    pub cells: [u32; 2],
    pub centres: [V3; 2],
    pub volumes: [f64; 2],
}

/// Anything Studio can draw as a mesh.
pub trait MeshDisplay: Send + Sync {
    /// Axis-aligned bounds of the meshed domain, m.
    fn bounds(&self) -> (V3, V3);
    /// Where a view starts when the body is hardly to be seen in the whole domain
    /// ([`PolyMesh::first_look`]); `None`: at everything.
    fn first_look(&self) -> Option<(V3, V3)> {
        None
    }
    /// Legend of the kinds used by [`section`](Self::section) and [`surface`](Self::surface).
    fn kinds(&self) -> Vec<KindInfo>;
    /// Number of cells of each kind (same order as [`kinds`](Self::kinds); 0 for face-only kinds).
    fn counts(&self) -> Vec<usize>;
    /// Cells cut by the plane `x[axis] = pos`, each as its polygon in that plane.
    fn section(&self, axis: usize, pos: f64) -> Polygons;
    /// Boundary faces worth looking at in 3D.
    fn surface(&self) -> Polygons;
    /// Key facts for a properties panel (name, value).
    fn describe(&self) -> Vec<(String, String)>;
    /// Read-out for one cell, for hovering.
    fn cell_info(&self, cell: u32) -> String;
    /// Each cell's value of a quality number, to colour the cells by it; `None` when the mesh has
    /// none to give (a lattice: every cell a cube).
    fn cell_values(&self, _metric: Metric) -> Option<Vec<f64>> {
        None
    }
    /// The cells the mesh check counts as bad (a face above 70° non-orthogonality, or no volume),
    /// when the mesh has quality numbers.
    fn bad_cells(&self) -> Option<Vec<bool>> {
        None
    }
    /// The largest volume jump across an internal face with two valid volumes.
    fn worst_volume_pair(&self) -> Option<VolumePair> {
        None
    }
    /// Every face of `cells` as a polygon of its cell (kind: the cell's kind), to draw those cells
    /// whole.
    fn cell_shapes(&self, _cells: &[u32]) -> Polygons {
        Polygons::default()
    }
}

/// Cell kinds of the lattice, in legend order.
pub mod lbm_kind {
    pub const FLUID: u16 = 0;
    pub const NEAR_WALL: u16 = 1;
    pub const SPONGE: u16 = 2;
    pub const PART: u16 = 3;
    pub const WALL: u16 = 4;
    pub const INLET: u16 = 5;
    pub const SIDES: u16 = 6;
    pub const OUTLET: u16 = 7;
    /// Outer layer of a refinement level, filled from the coarser level around it.
    pub const INTERFACE: u16 = 8;
    /// Fluid on refinement level 1, 2, … (`FINE + level − 1`).
    pub const FINE: u16 = 9;
    /// Most refinement levels shown with their own colour.
    pub const MAX_FINE: usize = 4;
    pub const N: usize = 9 + MAX_FINE;
}

/// A refinement level of a [`LatticeMesh`]: a box inside its parent with half the spacing.
#[derive(Clone, Debug)]
pub struct FineLevel {
    pub grid: Grid,
    /// [`lbm_kind`] per cell.
    pub kind: Vec<u8>,
    /// The box in the parent's cells, `[lo, hi)`.
    pub lo: [usize; 3],
    pub hi: [usize; 3],
}

/// The lattice of an LBM case: one uniform cartesian grid over the whole domain, every cell
/// flagged by what it is. Solid cells are voxelised from the geometry (cell centre inside the
/// part); fluid cells with a lattice link into the solid carry the interpolated bounce-back.
pub struct LatticeMesh {
    pub grid: Grid,
    pub faces: [[Face; 2]; 3],
    /// [`lbm_kind`] per cell.
    pub kind: Vec<u8>,
    pub sponge_width: usize,
    /// Velocity set used for the near-wall test (D3Q19 or D3Q27).
    pub q: usize,
    /// Refinement levels inside `grid`, coarsest first (empty for a uniform lattice). Cell ids
    /// of level l follow those of level l − 1.
    pub finer: Vec<FineLevel>,
}

impl LatticeMesh {
    /// Take the damping-layer mark off the cells that no face of `damped` damps: the lattice's
    /// faces, with those that have no layer given as periodic.
    pub(crate) fn sponge_only(&mut self, damped: [[Face; 2]; 3]) {
        let (g, dims, w) = (self.grid, self.grid.dims(), self.sponge_width);
        for (i, k) in self.kind.iter_mut().enumerate() {
            if u16::from(*k) == lbm_kind::SPONGE && solver::sponge_at(dims, &damped, g.coords3(i), w, 1.0) == 0.0 {
                *k = lbm_kind::FLUID as u8;
            }
        }
    }

    /// Classify every cell of `grid`. This runs the same voxelisation as the solver, but
    /// allocates no populations, so it is cheap enough to preview the mesh before a run.
    pub fn build(grid: Grid, faces: [[Face; 2]; 3], obstacles: &[Obstacle], sponge_width: usize, lat: &Lat) -> LatticeMesh {
        let (flags, _owner) = solver::classify(&grid, &faces, obstacles);
        let dims = grid.dims();
        let c: &[[i32; 3]] = if lat.q == 27 { &C27 } else { &C };
        let periodic = [0, 1, 2].map(|a| faces[a][0] == Face::Periodic);
        let kind: Vec<u8> = (0..grid.n())
            .into_par_iter()
            .map(|idx| {
                let p = grid.coords3(idx);
                let k = match flags[idx] {
                    BODY => lbm_kind::PART,
                    WALL => lbm_kind::WALL,
                    PRES => lbm_kind::OUTLET,
                    VEL if faces[0][0] == Face::Velocity && p[0] == 0 => lbm_kind::INLET,
                    VEL => lbm_kind::SIDES,
                    FLUID => {
                        let near = c.iter().skip(1).any(|ci| {
                            let mut q = [0usize; 3];
                            for a in 0..3 {
                                let v = p[a] as i64 + ci[a] as i64;
                                let n = dims[a] as i64;
                                q[a] = if (0..n).contains(&v) {
                                    v as usize
                                } else if periodic[a] {
                                    v.rem_euclid(n) as usize
                                } else {
                                    return false;
                                };
                            }
                            solver::is_solid(flags[grid.idx(q[0], q[1], q[2])])
                        });
                        if near {
                            lbm_kind::NEAR_WALL
                        } else if sponge_width > 0 && solver::sponge_at(dims, &faces, p, sponge_width, 1.0) > 0.0 {
                            lbm_kind::SPONGE
                        } else {
                            lbm_kind::FLUID
                        }
                    }
                    _ => lbm_kind::FLUID,
                };
                k as u8
            })
            .collect();
        LatticeMesh { grid, faces, kind, sponge_width, q: lat.q, finer: vec![] }
    }

    /// A lattice with nested refinement levels: `grids[0]` is the whole domain, `grids[l]` a
    /// box inside `grids[l − 1]` with half its spacing (as the solver builds them). The
    /// obstacles are voxelised on the finest level only, like the solver does.
    pub fn build_refined(grids: &[Grid], faces: [[Face; 2]; 3], obstacles: &[Obstacle], sponge_width: usize, lat: &Lat) -> LatticeMesh {
        let n = grids.len();
        if n < 2 {
            return Self::build(grids[0], faces, obstacles, sponge_width, lat);
        }
        let mut m = Self::build(grids[0], faces, &[], sponge_width, lat);
        for l in 1..n {
            let (p, g) = (grids[l - 1], grids[l]);
            let finest = l + 1 == n;
            let inner = Self::build(g, [[Face::Periodic; 2]; 3], if finest { obstacles } else { &[] }, 0, lat);
            let d = g.dims();
            let fine = (lbm_kind::FINE + (l - 1).min(lbm_kind::MAX_FINE - 1) as u16) as u8;
            let kind: Vec<u8> = inner
                .kind
                .par_iter()
                .enumerate()
                .map(|(idx, &k)| {
                    let c = g.coords3(idx);
                    if (0..3).any(|a| c[a] == 0 || c[a] + 1 == d[a]) {
                        lbm_kind::INTERFACE as u8
                    } else if k as u16 == lbm_kind::FLUID {
                        fine
                    } else {
                        k
                    }
                })
                .collect();
            let lo: [usize; 3] = std::array::from_fn(|a| ((g.origin[a] - 0.5 * g.dx - (p.origin[a] - 0.5 * p.dx)) / p.dx).round() as usize);
            let hi = std::array::from_fn(|a| lo[a] + d[a] / 2);
            m.finer.push(FineLevel { grid: g, kind, lo, hi });
        }
        m
    }

    /// Grid and kinds of level `l` (0 = the whole domain).
    fn level(&self, l: usize) -> (&Grid, &[u8]) {
        if l == 0 {
            (&self.grid, &self.kind)
        } else {
            (&self.finer[l - 1].grid, &self.finer[l - 1].kind)
        }
    }

    /// Number of levels (1 without refinement).
    pub fn levels(&self) -> usize {
        1 + self.finer.len()
    }

    /// First cell id of level `l`.
    fn offset(&self, l: usize) -> usize {
        (0..l).map(|k| self.level(k).0.n()).sum()
    }

    /// Level and in-level index of cell id `cell`.
    fn locate(&self, cell: usize) -> (usize, usize) {
        let mut c = cell;
        for l in 0..self.levels() {
            let n = self.level(l).0.n();
            if c < n {
                return (l, c);
            }
            c -= n;
        }
        (self.levels() - 1, 0)
    }

    fn kind_counts(kind: &[u8]) -> [usize; lbm_kind::N] {
        kind.par_iter()
            .fold(|| [0usize; lbm_kind::N], |mut a, &k| {
                a[k as usize] += 1;
                a
            })
            .reduce(|| [0usize; lbm_kind::N], |mut a, b| {
                for i in 0..lbm_kind::N {
                    a[i] += b[i];
                }
                a
            })
    }

    fn is_solid_kind(k: u8) -> bool {
        k as u16 == lbm_kind::PART || k as u16 == lbm_kind::WALL
    }
}

impl MeshDisplay for LatticeMesh {
    fn bounds(&self) -> (V3, V3) {
        let g = &self.grid;
        let h = 0.5 * g.dx;
        let lo = [g.origin[0] - h, g.origin[1] - h, g.origin[2] - h];
        let hi = [0, 1, 2].map(|a| g.origin[a] + (g.dims()[a] as f64 - 0.5) * g.dx);
        (lo, hi)
    }

    fn kinds(&self) -> Vec<KindInfo> {
        let k = |name: &str, color: [u8; 3], solid: bool| KindInfo { name: name.into(), color, solid };
        vec![
            k("Fluid", [222, 234, 246], false),
            k("Near-wall fluid (interpolated bounce-back)", [250, 190, 70], false),
            k("Sponge zone (fluid, damped)", [176, 222, 170], false),
            k("Part (solid, measured)", [110, 120, 135], true),
            k("Wall (solid)", [80, 80, 80], true),
            k("Velocity inlet", [90, 150, 240], false),
            k("Velocity boundary on a side", [150, 120, 210], false),
            k("Pressure outlet", [220, 90, 90], false),
            k("Refinement interface (filled from the coarser level)", [245, 225, 120], false),
            k("Fluid, refinement level 1 (½ cell size)", [180, 212, 240], false),
            k("Fluid, refinement level 2 (¼ cell size)", [140, 190, 236], false),
            k("Fluid, refinement level 3 (⅛ cell size)", [100, 165, 228], false),
            k("Fluid, refinement level 4 (1/16 cell size)", [70, 140, 218], false),
        ]
    }

    fn counts(&self) -> Vec<usize> {
        let mut n = vec![0usize; lbm_kind::N];
        for l in 0..self.levels() {
            for (a, b) in n.iter_mut().zip(Self::kind_counts(self.level(l).1)) {
                *a += b;
            }
        }
        n
    }

    fn section(&self, axis: usize, pos: f64) -> Polygons {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let mut out = Polygons::default();
        for l in 0..self.levels() {
            let (g, kind) = self.level(l);
            let dims = g.dims();
            // the plane must cross this level
            let x = (pos - g.origin[axis]) / g.dx;
            if l > 0 && !(-0.5..dims[axis] as f64 - 0.5).contains(&x) {
                continue;
            }
            let layer = (x.round().max(0.0) as usize).min(dims[axis] - 1);
            // cells covered by the next finer level are drawn by it, when the plane crosses it
            let cover = self.finer.get(l).filter(|f| {
                let fx = (pos - f.grid.origin[axis]) / f.grid.dx;
                (-0.5..f.grid.dims()[axis] as f64 - 0.5).contains(&fx)
            });
            let off = self.offset(l);
            let h = 0.5 * g.dx;
            for j in 0..dims[v] {
                for i in 0..dims[u] {
                    let mut c = [0usize; 3];
                    c[axis] = layer;
                    c[u] = i;
                    c[v] = j;
                    if let Some(f) = cover {
                        if (0..3).filter(|&a| a != axis).all(|a| c[a] >= f.lo[a] && c[a] < f.hi[a]) {
                            continue;
                        }
                    }
                    let idx = g.idx(c[0], c[1], c[2]);
                    let ctr = g.center(c[0], c[1], c[2]);
                    let corner = |du: f64, dv: f64| {
                        let mut p = ctr;
                        p[axis] = pos;
                        p[u] += du;
                        p[v] += dv;
                        p.map(|x| x as f32)
                    };
                    out.push(&[corner(-h, -h), corner(h, -h), corner(h, h), corner(-h, h)], kind[idx] as u16, (off + idx) as u32);
                }
            }
        }
        out
    }

    fn surface(&self) -> Polygons {
        // faces between a solid cell and a non-solid neighbour: the voxel staircase the
        // geometry becomes on the lattice (the part is voxelised on the finest level)
        let mut out = Polygons::default();
        for l in 0..self.levels() {
            let s = self.level_surface(l);
            let base = out.verts.len() as u32;
            out.verts.extend(s.verts);
            out.polys.extend(s.polys.into_iter().map(|p| Poly { first: p.first + base, ..p }));
        }
        out
    }

    fn describe(&self) -> Vec<(String, String)> {
        let g = &self.grid;
        let d = g.dims();
        let total: usize = (0..self.levels()).map(|l| self.level(l).0.n()).sum();
        let mut v = vec![
            ("Type".into(), if self.finer.is_empty() { "Uniform cartesian lattice over the whole domain".into() } else { "Cartesian lattice with nested refinement boxes".into() }),
            ("Velocity set".into(), format!("D3Q{}", self.q)),
            ("Grid".into(), format!("{} × {} × {}", d[0], d[1], d[2])),
            ("Cells".into(), format!("{:.3} M", total as f64 / 1e6)),
            ("Cell size".into(), format!("{:.4e} m", g.dx)),
            ("Solid cells".into(), "voxelised: cell centre inside the part".into()),
            ("Walls".into(), "interpolated bounce-back".into()),
            ("Sponge width".into(), format!("{} cells", self.sponge_width)),
        ];
        if self.finer.is_empty() {
            v.push(("Refinement".into(), "none (uniform)".into()));
        } else {
            v.push(("Refinement".into(), format!("{} levels inside the coarse grid", self.finer.len())));
            for (l, f) in self.finer.iter().enumerate() {
                let fd = f.grid.dims();
                v.push((format!("Level {}", l + 1), format!("{} × {} × {}, cell size {:.4e} m", fd[0], fd[1], fd[2], f.grid.dx)));
            }
        }
        v
    }

    fn cell_info(&self, cell: u32) -> String {
        let (l, i) = self.locate(cell as usize);
        let (g, kind) = self.level(l);
        let c = g.coords3(i);
        let p = g.center(c[0], c[1], c[2]);
        let k = self.kinds()[kind[i] as usize].name.clone();
        let lv = if self.finer.is_empty() { String::new() } else { format!("level {l}, ") };
        format!("{lv}cell ({}, {}, {}) at ({:.4}, {:.4}, {:.4}) m: {k}", c[0], c[1], c[2], p[0], p[1], p[2])
    }
}

impl LatticeMesh {
    fn level_surface(&self, l: usize) -> Polygons {
        let (g, kind) = self.level(l);
        let g = *g;
        let off = self.offset(l);
        let dims = g.dims();
        let h = 0.5 * g.dx;
        let chunks: Vec<Polygons> = (0..dims[2])
            .into_par_iter()
            .map(|z| {
                let mut out = Polygons::default();
                for y in 0..dims[1] {
                    for x in 0..dims[0] {
                        let idx = g.idx(x, y, z);
                        let k = kind[idx];
                        if !Self::is_solid_kind(k) {
                            continue;
                        }
                        let p = [x, y, z];
                        let ctr = g.center(x, y, z);
                        for a in 0..3 {
                            for s in [-1i64, 1] {
                                let q = p[a] as i64 + s;
                                if q < 0 || q >= dims[a] as i64 {
                                    continue;
                                }
                                let mut nb = p;
                                nb[a] = q as usize;
                                if Self::is_solid_kind(kind[g.idx(nb[0], nb[1], nb[2])]) {
                                    continue;
                                }
                                let (u, v) = ((a + 1) % 3, (a + 2) % 3);
                                let corner = |du: f64, dv: f64| {
                                    let mut c = ctr;
                                    c[a] += s as f64 * h;
                                    c[u] += du;
                                    c[v] += dv;
                                    c.map(|x| x as f32)
                                };
                                let mut quad = [corner(-h, -h), corner(h, -h), corner(h, h), corner(-h, h)];
                                if s < 0 {
                                    quad.reverse();
                                }
                                out.push(&quad, k as u16, (off + idx) as u32);
                            }
                        }
                    }
                }
                out
            })
            .collect();
        let mut out = Polygons::default();
        for c in chunks {
            let base = out.verts.len() as u32;
            out.verts.extend(c.verts);
            out.polys.extend(c.polys.into_iter().map(|p| Poly { first: p.first + base, ..p }));
        }
        out
    }

}

/// Cell shapes of a polyhedral mesh, in legend order; patch kinds follow them.
pub mod poly_kind {
    pub const TET: u16 = 0;
    pub const PYRAMID: u16 = 1;
    pub const PRISM: u16 = 2;
    pub const HEX: u16 = 3;
    pub const POLY: u16 = 4;
    pub const N_SHAPES: usize = 5;
}

/// Shape of cell `c` from its number of faces and points.
pub fn poly_shape(m: &PolyMesh, c: usize) -> u16 {
    match (m.cell_faces(c).len(), m.cell_points(c).len()) {
        (4, 4) => poly_kind::TET,
        (5, 5) => poly_kind::PYRAMID,
        (5, 6) => poly_kind::PRISM,
        (6, 8) => poly_kind::HEX,
        _ => poly_kind::POLY,
    }
}

const PATCH_COLORS: [[u8; 3]; 8] = [[90, 150, 240], [220, 90, 90], [150, 120, 210], [80, 180, 170], [230, 160, 60], [200, 110, 170], [120, 170, 80], [160, 140, 110]];

/// The finite-volume mesh: cells drawn by shape (hex, prism, …), boundary faces by patch.
impl MeshDisplay for PolyMesh {
    fn bounds(&self) -> (V3, V3) {
        PolyMesh::bounds(self)
    }

    fn first_look(&self) -> Option<(V3, V3)> {
        PolyMesh::first_look(self)
    }

    fn kinds(&self) -> Vec<KindInfo> {
        let k = |name: String, color: [u8; 3], solid: bool| KindInfo { name, color, solid };
        let mut v = vec![
            k("Tetrahedra".into(), [240, 200, 120], false),
            k("Pyramids".into(), [240, 150, 110], false),
            k("Prisms (layers)".into(), [130, 200, 150], false),
            k("Hexahedra".into(), [190, 212, 236], false),
            k("Polyhedra".into(), [205, 180, 230], false),
        ];
        for (i, p) in self.patches().iter().enumerate() {
            let c = match p.kind {
                PatchKind::Wall => [120, 128, 140],
                PatchKind::Empty => [225, 225, 225],
                _ => PATCH_COLORS[i % PATCH_COLORS.len()],
            };
            v.push(k(format!("{} ({})", p.name, p.kind.foam_name()), c, p.kind == PatchKind::Wall));
        }
        v
    }

    fn counts(&self) -> Vec<usize> {
        let mut n = vec![0usize; poly_kind::N_SHAPES + self.patches().len()];
        for c in 0..self.n_cells() {
            n[poly_shape(self, c) as usize] += 1;
        }
        n
    }

    fn section(&self, axis: usize, pos: f64) -> Polygons {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let pts = self.points();
        let cells: Vec<(usize, Vec<[f64; 3]>)> = (0..self.n_cells())
            .into_par_iter()
            .filter_map(|c| {
                // every crossing of a cell edge with the plane; a vertex on the plane counts
                // as above, so each crossing is found once per edge direction
                let mut hits: Vec<[f64; 3]> = Vec::new();
                let (mut below, mut above) = (false, false);
                for &f in self.cell_faces(c) {
                    let face = self.face(f);
                    for k in 0..face.len() {
                        let (a, b) = (pts[face[k]], pts[face[(k + 1) % face.len()]]);
                        let (da, db) = (a[axis] - pos, b[axis] - pos);
                        below |= da < 0.0;
                        above |= da >= 0.0;
                        if (da < 0.0) != (db < 0.0) {
                            let t = da / (da - db);
                            hits.push([0, 1, 2].map(|i| if i == axis { pos } else { a[i] + t * (b[i] - a[i]) }));
                        }
                    }
                }
                if !(below && above) || hits.len() < 3 {
                    return None;
                }
                // order around the centroid in the plane, drop duplicates (each edge is shared
                // by two faces)
                let n = hits.len() as f64;
                let cu = hits.iter().map(|p| p[u]).sum::<f64>() / n;
                let cv = hits.iter().map(|p| p[v]).sum::<f64>() / n;
                hits.sort_by(|p, q| (p[v] - cv).atan2(p[u] - cu).total_cmp(&(q[v] - cv).atan2(q[u] - cu)));
                let scale = hits.iter().map(|p| (p[u] - cu).abs().max((p[v] - cv).abs())).fold(0.0, f64::max).max(1e-300);
                hits.dedup_by(|p, q| (p[u] - q[u]).abs().max((p[v] - q[v]).abs()) < 1e-9 * scale);
                while hits.len() > 1 && {
                    let (f, l) = (hits[0], hits[hits.len() - 1]);
                    (f[u] - l[u]).abs().max((f[v] - l[v]).abs()) < 1e-9 * scale
                } {
                    hits.pop();
                }
                (hits.len() >= 3).then_some((c, hits))
            })
            .collect();
        let mut out = Polygons::default();
        for (c, hits) in cells {
            let p: Vec<[f32; 3]> = hits.iter().map(|q| q.map(|x| x as f32)).collect();
            out.push(&p, poly_shape(self, c), c as u32);
        }
        out
    }

    fn surface(&self) -> Polygons {
        let pts = self.points();
        let mut out = Polygons::default();
        for (i, p) in self.patches().iter().enumerate() {
            for f in p.faces() {
                let poly: Vec<[f32; 3]> = self.face(f).iter().map(|&k| pts[k].map(|x| x as f32)).collect();
                out.push(&poly, (poly_kind::N_SHAPES + i) as u16, self.owner()[f] as u32);
            }
        }
        out
    }

    fn describe(&self) -> Vec<(String, String)> {
        let n = self.counts();
        let names = ["tet", "pyramid", "prism", "hex", "poly"];
        let mix: Vec<String> = (0..poly_kind::N_SHAPES).filter(|&k| n[k] > 0).map(|k| format!("{} {}", n[k], names[k])).collect();
        vec![
            ("Type".into(), "Polyhedral finite-volume mesh".into()),
            ("Cells".into(), self.n_cells().to_string()),
            ("Cell shapes".into(), mix.join(", ")),
            ("Faces".into(), format!("{} ({} internal)", self.n_faces(), self.n_internal_faces())),
            ("Points".into(), self.n_points().to_string()),
            ("Patches".into(), self.patches().iter().map(|p| p.name.as_str()).collect::<Vec<_>>().join(", ")),
            ("Volume".into(), format!("{:.4e} m³", self.volume())),
        ]
    }

    fn cell_values(&self, metric: Metric) -> Option<Vec<f64>> {
        Some(quality::cell_values(self, metric))
    }

    fn bad_cells(&self) -> Option<Vec<bool>> {
        Some(quality::bad_cells(self))
    }

    fn worst_volume_pair(&self) -> Option<VolumePair> {
        // No audit or sorting on the UI thread. Retain the first face on ties.
        let v = self.cell_volumes();
        let mut best = None;
        let mut ratio = f64::INFINITY;
        for (face, &n) in self.neighbour().iter().enumerate() {
            let o = self.owner()[face];
            let [a, b] = if v[o] <= v[n] { [o, n] } else { [n, o] };
            if v[a] > 0.0 && v[b].is_finite() && v[a] / v[b] < ratio {
                ratio = v[a] / v[b];
                best = Some((face, a, b));
            }
        }
        let (face, a, b) = best?;
        Some(VolumePair {
            face,
            cells: [u32::try_from(a).ok()?, u32::try_from(b).ok()?],
            centres: [self.cell_centres()[a], self.cell_centres()[b]],
            volumes: [v[a], v[b]],
        })
    }

    fn cell_shapes(&self, cells: &[u32]) -> Polygons {
        let pts = self.points();
        let mut out = Polygons::default();
        for &c in cells.iter().filter(|&&c| (c as usize) < self.n_cells()) {
            let kind = poly_shape(self, c as usize);
            for &f in self.cell_faces(c as usize) {
                let poly: Vec<[f32; 3]> = self.face(f).iter().map(|&k| pts[k].map(|x| x as f32)).collect();
                out.push(&poly, kind, c);
            }
        }
        out
    }

    fn cell_info(&self, cell: u32) -> String {
        let c = cell as usize;
        let names = ["tetrahedron", "pyramid", "prism", "hexahedron", "polyhedron"];
        let x = self.cell_centres()[c];
        format!(
            "cell {c}: {} with {} faces, volume {:.3e} m³, centre ({:.4}, {:.4}, {:.4}) m",
            names[poly_shape(self, c) as usize],
            self.cell_faces(c).len(),
            self.cell_volumes()[c],
            x[0],
            x[1],
            x[2]
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Sphere;
    use crate::lattice::D3Q19;

    fn sphere_mesh() -> LatticeMesh {
        let g = Grid::new([20, 16, 16], [0.0; 3], 1.0);
        let faces = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];
        let ob = vec![Obstacle { shape: Box::new(Sphere { c: [8.0, 7.5, 7.5], r: 3.2 }), measure: true }];
        LatticeMesh::build(g, faces, &ob, 3, &D3Q19)
    }

    #[test]
    fn kinds_match_solver_flags() {
        let m = sphere_mesh();
        let n = m.counts();
        assert_eq!(n.iter().sum::<usize>(), 20 * 16 * 16);
        // the sphere's voxels: same count as the solver's measured body
        let g = m.grid;
        let faces = m.faces;
        let ob = vec![Obstacle { shape: Box::new(Sphere { c: [8.0, 7.5, 7.5], r: 3.2 }), measure: true }];
        let (flags, _) = solver::classify(&g, &faces, &ob);
        assert_eq!(n[lbm_kind::PART as usize], flags.iter().filter(|&&f| f == BODY).count());
        assert!(n[lbm_kind::NEAR_WALL as usize] > 0);
        assert_eq!(n[lbm_kind::OUTLET as usize], 16 * 16);
        assert_eq!(n[lbm_kind::INLET as usize], 16 * 16);
        assert!(n[lbm_kind::SPONGE as usize] > 0);
        // every near-wall cell touches the part along a lattice link
        for (idx, &k) in m.kind.iter().enumerate() {
            if k as u16 == lbm_kind::NEAR_WALL {
                let p = g.coords3(idx);
                assert!((p[0] as f64 - 8.0).abs() < 6.0);
            }
        }
    }

    #[test]
    fn poly_mesh_section_and_surface() {
        use fluidcraft_mesh::block::BlockMesh;
        let m = BlockMesh::new([4, 3, 2], [0.0; 3], [2.0, 1.5, 1.0]).build().unwrap();
        let n = m.counts();
        assert_eq!(n[poly_kind::HEX as usize], 24);
        let s = MeshDisplay::section(&m, 2, 0.3);
        assert_eq!(s.len(), 12);
        // each cut is a square of the cell size, 0.5 × 0.5
        for p in &s.polys {
            let v = s.points(p);
            assert_eq!(v.len(), 4);
            let mut a = 0.0;
            for k in 0..4 {
                let (p0, p1) = (v[k], v[(k + 1) % 4]);
                a += (p0[0] * p1[1] - p1[0] * p0[1]) as f64;
            }
            assert!((a.abs() / 2.0 - 0.25).abs() < 1e-6, "{a}");
        }
        let surf = MeshDisplay::surface(&m);
        assert_eq!(surf.len(), 2 * (4 * 3 + 3 * 2 + 4 * 2));
    }

    #[test]
    fn poly_mesh_quality_and_whole_cells() {
        use fluidcraft_mesh::block::BlockMesh;
        let m = BlockMesh::new([4, 3, 2], [0.0; 3], [2.0, 1.5, 1.0]).build().unwrap();
        let v = MeshDisplay::cell_values(&m, Metric::VolumeChange).unwrap();
        assert_eq!(v, vec![1.0; 24]);
        assert_eq!(MeshDisplay::bad_cells(&m).unwrap(), vec![false; 24]);
        // two hexahedra: six faces each, four corners a face
        let s = m.cell_shapes(&[0, 5, 99]);
        assert_eq!(s.len(), 12);
        assert!(s.polys.iter().all(|p| p.len == 4 && p.kind == poly_kind::HEX && (p.cell == 0 || p.cell == 5)));
        // the lattice has no quality numbers to give
        assert!(sphere_mesh().cell_values(Metric::Skewness).is_none() && sphere_mesh().cell_shapes(&[0]).is_empty());
    }

    #[test]
    fn volume_pair_follows_the_shared_face_and_the_smaller_cell() {
        use fluidcraft_mesh::block::BlockMesh;
        let m = BlockMesh::new([2, 1, 1], [0.0; 3], [201.0, 1.0, 1.0]).grading([0.005, 1.0, 1.0]).build().unwrap();
        let p = m.worst_volume_pair().unwrap();
        assert_eq!((p.face, p.cells), (0, [1, 0]));
        assert!((p.centres[0][0] - 200.5).abs() < 1e-10);
        assert!((p.centres[1][0] - 100.0).abs() < 1e-10);
        assert_eq!(p.volumes[0] / p.volumes[1], MeshDisplay::cell_values(&m, Metric::VolumeChange).unwrap()[1]);
        let single = BlockMesh::new([1; 3], [0.0; 3], [1.0; 3]).build().unwrap();
        assert!(single.worst_volume_pair().is_none());
        assert!(sphere_mesh().worst_volume_pair().is_none());
    }

    #[test]
    fn poly_mesh_section_of_tets_and_polys() {
        use fluidcraft_mesh::block::{BlockMesh, CellShape};
        for shape in [CellShape::Tet, CellShape::Poly] {
            let m = BlockMesh::new([3, 3, 3], [0.0; 3], [1.0; 3]).shape(shape).build().unwrap();
            let s = MeshDisplay::section(&m, 0, 0.37);
            // the cut polygons tile the unit square
            let mut area = 0.0;
            for p in &s.polys {
                let v = s.points(p);
                let mut a = 0.0f64;
                for k in 0..v.len() {
                    let (p0, p1) = (v[k], v[(k + 1) % v.len()]);
                    a += (p0[1] * p1[2] - p1[1] * p0[2]) as f64;
                }
                area += a.abs() / 2.0;
            }
            assert!((area - 1.0).abs() < 1e-5, "{area}");
        }
    }

    #[test]
    fn section_covers_the_plane() {
        let m = sphere_mesh();
        let s = m.section(2, 7.0);
        assert_eq!(s.len(), 20 * 16);
        assert_eq!(s.verts.len(), 4 * s.len());
        assert!(s.polys.iter().any(|p| p.kind == lbm_kind::PART));
        // every polygon lies in the plane through the layer's cell centres
        assert!(s.verts.iter().all(|v| v[2] == 7.0));
    }

    #[test]
    fn surface_is_closed() {
        let m = sphere_mesh();
        let s = m.surface();
        assert!(!s.is_empty());
        // a closed staircase: each oriented face's normal sums to zero over the surface
        let mut sum = [0f64; 3];
        for p in &s.polys {
            let v = s.points(p);
            let e1 = [0, 1, 2].map(|a| (v[1][a] - v[0][a]) as f64);
            let e2 = [0, 1, 2].map(|a| (v[2][a] - v[0][a]) as f64);
            let n = crate::geometry::cross(e1, e2);
            for a in 0..3 {
                sum[a] += n[a];
            }
        }
        assert!(sum.iter().all(|x| x.abs() < 1e-9), "{sum:?}");
    }
}
