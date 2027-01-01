//! Polyhedral meshes for the FluidCraft finite-volume solver.
//!
//! The mesh is stored face by face, the way most cell-centred finite-volume codes do it:
//! every face knows its corner points, the cell that owns it and, for an internal face, the
//! neighbouring cell. A cell is simply the set of faces around it, so hexahedra, prisms,
//! tetrahedra, pyramids and arbitrary polyhedra all look the same to the solver.
//!
//! Conventions (the same as OpenFOAM's `polyMesh`, so meshes can be exchanged both ways):
//!
//! * Internal faces come first, ordered by owner and then by neighbour, with `owner < neighbour`.
//! * The face normal (right-hand rule over the point list) points from the owner to the neighbour,
//!   and out of the domain on boundary faces.
//! * Boundary faces follow the internal ones, grouped into named [`Patch`]es.
//!
//! * [`build`]   – make a mesh from cells given as lists of faces (used by every generator and reader)
//! * [`block`]   – structured block meshes, optionally graded, distorted, split into tetrahedra or
//!   merged into polyhedra (for tests and simple cases)
//! * [`gmsh`]    – read Gmsh `.msh` files (formats 2.2 and 4.1, ASCII)
//! * [`iges`]    – read IGES B-spline surfaces (hull lines) and triangulate them
//! * [`implicit`] – closed triangle surfaces from signed distance functions (marching tetrahedra)
//! * [`octree`]  – hex-dominant octree mesher: refinement around surfaces, boxes and the free surface
//! * [`advancing`] – prism layers grown out from an even mesh of the surface, polyhedra in the rest
//! * [`foam`]    – read and write OpenFOAM `polyMesh` directories (ASCII)
//! * [`vtk`]     – write VTK unstructured grids (`.vtu`) for ParaView
//! * [`quality`] – non-orthogonality, skewness, closedness and other checks
//! * [`search`]  – spatial search: point location in cells, inside/outside tests (BVH)
//! * [`coupled`] – coupled faces: periodic pairs and non-conformal interfaces, where each of the
//!   two cells sees the face in its own place ([`periodic`] and [`interface`] make them)
//! * [`solid`]   – meshes of the inside of a closed part, for heat conduction in solids
//! * [`shells`]  – which way the triangles of a surface from a file face, and whether it is closed
//! * [`coverage`] – the parts of a surface that a mesh lost, being thinner than its cells
//! * [`memory`]  – how much memory is left, to turn down a grid that cannot fit before it is made

pub mod advancing;
pub mod agglomerate;
pub mod airfoil;
pub mod block;
pub mod build;
pub mod clip;
pub mod coupled;
pub mod coverage;
pub mod features;
pub mod foam;
pub mod geom;
pub mod gmsh;
pub mod hollow;
pub mod iges;
pub mod implicit;
pub mod interface;
pub mod layers;
pub mod memory;
pub mod merge;
pub mod octree;
pub mod offset_layers;
pub mod optimise;
pub mod periodic;
pub mod polyhedral;
pub mod progress;
pub mod quality;
pub mod renumber;
pub mod search;
pub mod shells;
pub mod snap;
pub mod tetmesh;
pub mod solid;
pub mod vtk;

pub use build::build;
pub use geom::V3;

use rayon::prelude::*;
use std::fmt;

/// The geometric kind of a boundary patch. Physical boundary conditions (inlet velocity,
/// outlet pressure, …) are set by name in the case file, not here.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PatchKind {
    /// Generic boundary: inlets, outlets, far field.
    Patch,
    /// Solid wall: no slip, wall distance and wall treatment apply.
    Wall,
    /// Symmetry plane.
    Symmetry,
    /// Front and back of a one-cell-thick 2D mesh: no flux, not solved in that direction.
    Empty,
}

impl PatchKind {
    pub fn foam_name(self) -> &'static str {
        match self {
            PatchKind::Patch => "patch",
            PatchKind::Wall => "wall",
            PatchKind::Symmetry => "symmetryPlane",
            PatchKind::Empty => "empty",
        }
    }

    pub fn from_foam(s: &str) -> PatchKind {
        match s {
            "wall" => PatchKind::Wall,
            "symmetryPlane" | "symmetry" => PatchKind::Symmetry,
            "empty" => PatchKind::Empty,
            _ => PatchKind::Patch,
        }
    }
}

/// A named group of boundary faces `start .. start + len`.
#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    pub name: String,
    pub kind: PatchKind,
    pub start: usize,
    pub len: usize,
}

impl Patch {
    pub fn faces(&self) -> std::ops::Range<usize> {
        self.start..self.start + self.len
    }
}

/// A named subset of cells or faces (porous regions, rotating zones, report surfaces).
#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    pub name: String,
    pub items: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum MeshError {
    Io(String),
    Parse(String),
    Topology(String),
    /// The mesher was asked to stop ([`progress::Progress`]).
    Cancelled,
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            MeshError::Io(s) => write!(f, "I/O error: {s}"),
            MeshError::Parse(s) => write!(f, "cannot read mesh: {s}"),
            MeshError::Topology(s) => write!(f, "invalid mesh: {s}"),
            MeshError::Cancelled => write!(f, "meshing was cancelled"),
        }
    }
}

impl std::error::Error for MeshError {}

impl From<std::io::Error> for MeshError {
    fn from(e: std::io::Error) -> Self {
        MeshError::Io(e.to_string())
    }
}

/// A polyhedral finite-volume mesh with its derived geometry.
#[derive(Clone, Debug)]
pub struct PolyMesh {
    points: Vec<V3>,
    /// Face `f` has the points `face_points[face_start[f] .. face_start[f + 1]]`.
    face_start: Vec<usize>,
    face_points: Vec<usize>,
    owner: Vec<usize>,
    /// One entry per internal face.
    neighbour: Vec<usize>,
    patches: Vec<Patch>,
    n_cells: usize,
    pub cell_zones: Vec<Zone>,
    pub face_zones: Vec<Zone>,

    // Derived data, computed once by `PolyMesh::new`.
    /// Cell `c` has the faces `cell_faces[cell_start[c] .. cell_start[c + 1]]`.
    cell_start: Vec<usize>,
    cell_faces: Vec<usize>,
    face_centre: Vec<V3>,
    face_area: Vec<V3>,
    cell_centre: Vec<V3>,
    cell_volume: Vec<f64>,
    /// Periodic and interface faces: how their neighbour cells see them (see [`coupled`]).
    coupled: Option<Box<coupled::CoupledFaces>>,
}

impl PolyMesh {
    /// Assemble a mesh from raw face-based data and compute its geometry.
    ///
    /// `faces` lists the points of every face, internal faces first. `owner` has one entry per
    /// face, `neighbour` one per internal face. The patches must cover the boundary faces in
    /// order, without gaps. Use [`build`] to make a mesh from cells instead.
    pub fn new(
        points: Vec<V3>,
        faces: Vec<Vec<usize>>,
        owner: Vec<usize>,
        neighbour: Vec<usize>,
        patches: Vec<Patch>,
    ) -> Result<PolyMesh, MeshError> {
        let nf = faces.len();
        let ni = neighbour.len();
        if owner.len() != nf {
            return Err(MeshError::Topology(format!("{} faces but {} owners", nf, owner.len())));
        }
        if ni > nf {
            return Err(MeshError::Topology("more neighbours than faces".into()));
        }
        let mut next = ni;
        for p in &patches {
            if p.start != next {
                return Err(MeshError::Topology(format!(
                    "patch {} starts at face {} but the previous boundary faces end at {}",
                    p.name, p.start, next
                )));
            }
            next = next.checked_add(p.len).ok_or_else(|| MeshError::Topology(format!("patch {} says it has {} faces", p.name, p.len)))?;
        }
        if next != nf {
            return Err(MeshError::Topology(format!(
                "patches cover faces up to {next}, but there are {nf} faces"
            )));
        }
        // every cell has faces, so a cell number past the number of face sides is a mistake (and
        // would take memory for all the cells before it)
        if let Some(c) = owner.iter().chain(&neighbour).find(|&&c| c >= nf + ni) {
            return Err(MeshError::Topology(format!("a face belongs to cell {c}, but {nf} faces cannot bound that many cells")));
        }
        let n_cells = owner.iter().chain(&neighbour).map(|&c| c + 1).max().unwrap_or(0);
        let mut face_start = Vec::with_capacity(nf + 1);
        let mut face_points = Vec::new();
        face_start.push(0);
        for (f, pts) in faces.iter().enumerate() {
            if pts.len() < 3 {
                return Err(MeshError::Topology(format!("face {f} has only {} points", pts.len())));
            }
            if let Some(&p) = pts.iter().find(|&&p| p >= points.len()) {
                return Err(MeshError::Topology(format!(
                    "face {f} uses point {p}, but there are {} points",
                    points.len()
                )));
            }
            face_points.extend_from_slice(pts);
            face_start.push(face_points.len());
        }
        for f in 0..ni {
            if owner[f] >= neighbour[f] {
                return Err(MeshError::Topology(format!(
                    "internal face {f}: owner {} must be lower than neighbour {}",
                    owner[f], neighbour[f]
                )));
            }
        }

        // Cell -> faces.
        let mut count = vec![0usize; n_cells + 1];
        for &c in owner.iter().chain(&neighbour) {
            count[c + 1] += 1;
        }
        for c in 0..n_cells {
            count[c + 1] += count[c];
        }
        let cell_start = count.clone();
        let mut fill = count;
        let mut cell_faces = vec![0usize; cell_start[n_cells]];
        for f in 0..nf {
            let c = owner[f];
            cell_faces[fill[c]] = f;
            fill[c] += 1;
            if f < ni {
                let c = neighbour[f];
                cell_faces[fill[c]] = f;
                fill[c] += 1;
            }
        }

        let mut mesh = PolyMesh {
            points,
            face_start,
            face_points,
            owner,
            neighbour,
            patches,
            n_cells,
            cell_zones: Vec::new(),
            face_zones: Vec::new(),
            cell_start,
            cell_faces,
            face_centre: Vec::new(),
            face_area: Vec::new(),
            cell_centre: Vec::new(),
            cell_volume: Vec::new(),
            coupled: None,
        };
        mesh.update_geometry();
        Ok(mesh)
    }

    /// The mesh with coupled faces (periodic pairs, non-conformal interfaces): their neighbour
    /// cells see them as `coupled` says, and the cell geometry is recomputed.
    pub fn with_coupled(mut self, coupled: coupled::CoupledFaces) -> Result<PolyMesh, MeshError> {
        if coupled.faces().iter().any(|c| c.face >= self.n_internal_faces()) {
            return Err(MeshError::Topology("a coupled face is not an internal face".into()));
        }
        self.coupled = (!coupled.is_empty()).then(|| Box::new(coupled));
        self.update_geometry();
        Ok(self)
    }

    /// The coupled faces, if the mesh has any.
    pub fn coupled(&self) -> Option<&coupled::CoupledFaces> {
        self.coupled.as_deref()
    }

    /// The neighbour's view of internal face `f`, if it is a coupled face.
    pub fn coupled_face(&self, f: usize) -> Option<&coupled::CoupledFace> {
        self.coupled.as_ref().and_then(|c| c.get(f))
    }

    /// Centre of face `f` as cell `c` (its owner or neighbour) sees it.
    pub fn face_centre_seen_by(&self, f: usize, c: usize) -> V3 {
        if self.owner[f] != c {
            if let Some(cf) = self.coupled_face(f) {
                return cf.centre;
            }
        }
        self.face_centre[f]
    }

    /// Centre of the neighbour cell of internal face `f`, in its owner's frame (moved back
    /// across the period for a periodic face).
    pub fn neighbour_centre(&self, f: usize) -> V3 {
        let c = self.cell_centre[self.neighbour[f]];
        match self.coupled.as_ref().and_then(|k| k.transform_of(f)) {
            Some(t) if *t != coupled::Rigid::IDENTITY => t.inverse().apply(c),
            _ => c,
        }
    }

    /// Recompute face and cell geometry, e.g. after moving points.
    pub fn update_geometry(&mut self) {
        let (fc, fa) = geom::face_geometry(self);
        self.face_centre = fc;
        self.face_area = fa;
        if let Some(c) = self.coupled.as_mut() {
            c.refresh(&self.face_centre, &self.face_area);
        }
        let (cc, cv) = geom::cell_geometry(self);
        self.cell_centre = cc;
        self.cell_volume = cv;
    }

    /// Hold the centre of every face as near the mean of its points as the farthest of them is. It lies there anyway, but in a face that is folded, so that
    /// one part of it looks the other way than the rest. The point that carries the area of such a face lies outside it, and where the two parts are
    /// nearly as large as each other many times its size away.
    pub fn hold_face_centres(&mut self) {
        let mut centres = std::mem::take(&mut self.face_centre);
        centres.par_iter_mut().enumerate().for_each(|(f, centre)| {
            let points = || self.face(f).iter().map(|&p| self.points[p]);
            let n = points().len() as f64;
            let mean = points().fold([0.0; 3], geom::add).map(|x| x / n);
            let reach = points().map(|p| geom::norm(geom::sub(p, mean))).fold(0.0, f64::max);
            let off = geom::sub(*centre, mean);
            let far = geom::norm(off);
            if far > reach {
                *centre = geom::add(mean, geom::scale(off, reach / far));
            }
        });
        self.face_centre = centres;
        if let Some(c) = self.coupled.as_mut() {
            c.refresh(&self.face_centre, &self.face_area);
        }
    }

    pub fn n_points(&self) -> usize {
        self.points.len()
    }
    pub fn n_faces(&self) -> usize {
        self.owner.len()
    }
    pub fn n_internal_faces(&self) -> usize {
        self.neighbour.len()
    }
    pub fn n_cells(&self) -> usize {
        self.n_cells
    }
    pub fn points(&self) -> &[V3] {
        &self.points
    }
    /// Move the points (same count and order) and recompute the geometry.
    pub fn set_points(&mut self, points: Vec<V3>) {
        assert_eq!(points.len(), self.points.len());
        self.points = points;
        self.update_geometry();
    }
    pub fn face(&self, f: usize) -> &[usize] {
        &self.face_points[self.face_start[f]..self.face_start[f + 1]]
    }
    pub fn owner(&self) -> &[usize] {
        &self.owner
    }
    pub fn neighbour(&self) -> &[usize] {
        &self.neighbour
    }
    pub fn patches(&self) -> &[Patch] {
        &self.patches
    }
    pub fn patch(&self, name: &str) -> Option<&Patch> {
        self.patches.iter().find(|p| p.name == name)
    }
    /// Say anew what each patch is: `of` gives its name and kind. Patches next to each other that
    /// get the same name become one, of the first one's kind.
    pub fn name_patches(&mut self, of: impl Fn(&Patch) -> (String, PatchKind)) {
        let mut out: Vec<Patch> = Vec::with_capacity(self.patches.len());
        for p in &self.patches {
            let (name, kind) = of(p);
            match out.last_mut().filter(|q| q.name == name) {
                Some(q) => q.len += p.len,
                None => out.push(Patch { name, kind, ..p.clone() }),
            }
        }
        self.patches = out;
    }
    /// The patch a boundary face belongs to, or `None` for an internal face.
    pub fn patch_of_face(&self, f: usize) -> Option<usize> {
        if f < self.n_internal_faces() {
            return None;
        }
        self.patches.iter().position(|p| p.faces().contains(&f))
    }
    /// The faces of cell `c`.
    pub fn cell_faces(&self, c: usize) -> &[usize] {
        &self.cell_faces[self.cell_start[c]..self.cell_start[c + 1]]
    }
    /// The distinct points of cell `c`.
    pub fn cell_points(&self, c: usize) -> Vec<usize> {
        let mut pts: Vec<usize> = self
            .cell_faces(c)
            .iter()
            .flat_map(|&f| self.face(f).iter().copied())
            .collect();
        pts.sort_unstable();
        pts.dedup();
        pts
    }
    /// The points of cell `c` face by face: every point once per face it belongs to (so a
    /// point of several faces repeats), in no allocation. For minima, maxima and other
    /// reductions that do not care about repeats; [`Self::cell_points`] gives distinct ones.
    pub fn cell_face_points(&self, c: usize) -> impl Iterator<Item = usize> + '_ {
        self.cell_faces(c).iter().flat_map(move |&f| self.face(f).iter().copied())
    }
    /// Face centroids.
    pub fn face_centres(&self) -> &[V3] {
        &self.face_centre
    }
    /// Face area vectors: normal to the face, length equal to its area, pointing out of the owner.
    pub fn face_areas(&self) -> &[V3] {
        &self.face_area
    }
    pub fn cell_centres(&self) -> &[V3] {
        &self.cell_centre
    }
    pub fn cell_volumes(&self) -> &[f64] {
        &self.cell_volume
    }
    /// Total volume of the domain.
    pub fn volume(&self) -> f64 {
        self.cell_volume.iter().sum()
    }
    /// Axis-aligned bounding box of the points.
    pub fn bounds(&self) -> (V3, V3) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &self.points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        (lo, hi)
    }

    /// The box round the bodies in the flow: the walls that are inside the mesh, none of them on its
    /// edge (a ground, the walls of a room) or half as long as it. A direction the mesh is thin in,
    /// as a 2D mesh is, does not count. None without such a wall.
    pub fn body_bounds(&self) -> Option<(V3, V3)> {
        let (lo, hi) = self.bounds();
        let size = [0, 1, 2].map(|k| hi[k] - lo[k]);
        let longest = size.iter().copied().fold(0.0, f64::max);
        let mut all: Option<(V3, V3)> = None;
        for p in self.patches.iter().filter(|p| p.kind == PatchKind::Wall && p.len > 0) {
            let (mut a, mut b) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for q in p.faces().flat_map(|f| self.face(f)).map(|&i| self.points[i]) {
                for k in 0..3 {
                    a[k] = a[k].min(q[k]);
                    b[k] = b[k].max(q[k]);
                }
            }
            let edge = 1e-6 * longest;
            let inside = (0..3).all(|k| size[k] < 0.05 * longest || (a[k] > lo[k] + edge && b[k] < hi[k] - edge));
            if inside && (0..3).all(|k| b[k] - a[k] < 0.5 * longest) {
                all = Some(match all {
                    Some((c, d)) => ([0, 1, 2].map(|k| c[k].min(a[k])), [0, 1, 2].map(|k| d[k].max(b[k]))),
                    None => (a, b),
                });
            }
        }
        all
    }

    /// Where a picture of the mesh starts when its bodies are hardly to be seen in all of it, less
    /// than a fiftieth of its length (a wing section in a domain 200 chords across): the box round
    /// them with their own length on every side. None: a picture starts with the whole mesh.
    pub fn first_look(&self) -> Option<(V3, V3)> {
        let (lo, hi) = self.bounds();
        let (a, b) = self.body_bounds()?;
        let longest = |a: V3, b: V3| (0..3).map(|k| b[k] - a[k]).fold(0.0, f64::max);
        let round = longest(a, b);
        (round > 0.0 && longest(lo, hi) > 50.0 * round).then(|| ([0, 1, 2].map(|k| (a[k] - round).max(lo[k])), [0, 1, 2].map(|k| (b[k] + round).min(hi[k]))))
    }

    /// Number of cells with each face count, e.g. `[(4, n_tets), (6, n_hexes), …]`.
    /// Move the faces of patch `name` for which `pick(face centre)` holds into a new patch
    /// `new_name` of the same kind, placed right after it (for example the dry part of a hull,
    /// above the waterline). Cells and points are unchanged; boundary faces are renumbered.
    pub fn split_patch(&self, name: &str, new_name: &str, pick: impl Fn(V3) -> bool) -> Result<PolyMesh, MeshError> {
        let k = self
            .patches
            .iter()
            .position(|p| p.name == name)
            .ok_or_else(|| MeshError::Topology(format!("no patch {name}")))?;
        let fc = self.face_centres();
        let mut order: Vec<usize> = (0..self.n_internal_faces()).collect();
        let mut patches = Vec::new();
        for (i, p) in self.patches.iter().enumerate() {
            if i == k {
                let (keep, moved): (Vec<usize>, Vec<usize>) = p.faces().partition(|&f| !pick(fc[f]));
                patches.push(Patch { name: p.name.clone(), kind: p.kind, start: order.len(), len: keep.len() });
                order.extend(&keep);
                patches.push(Patch { name: new_name.into(), kind: p.kind, start: order.len(), len: moved.len() });
                order.extend(&moved);
            } else {
                patches.push(Patch { name: p.name.clone(), kind: p.kind, start: order.len(), len: p.len });
                order.extend(p.faces());
            }
        }
        let faces = order.iter().map(|&f| self.face(f).to_vec()).collect();
        let owner = order.iter().map(|&f| self.owner[f]).collect();
        let mut m = PolyMesh::new(self.points.clone(), faces, owner, self.neighbour.clone(), patches)?;
        m.cell_zones = self.cell_zones.clone();
        Ok(m)
    }

    pub fn face_count_histogram(&self) -> Vec<(usize, usize)> {
        let mut h = std::collections::BTreeMap::new();
        for c in 0..self.n_cells {
            *h.entry(self.cell_faces(c).len()).or_insert(0) += 1;
        }
        h.into_iter().collect()
    }

    /// The raw face-based arrays, e.g. for writers.
    pub fn faces(&self) -> impl Iterator<Item = &[usize]> + '_ {
        (0..self.n_faces()).map(move |f| self.face(f))
    }
}
