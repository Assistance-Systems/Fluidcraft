//! Finite-volume building blocks for FluidCraft's pressure-based solver.
//!
//! * [`FvMesh`]  – a [`PolyMesh`] plus the interpolation weights and distances every operator needs
//! * [`constraint`] – cells set from outside the equation (overset fringe and hole cells)
//! * [`field`]   – cell fields with per-patch boundary conditions
//! * [`grad`]    – cell gradients (least squares and Green–Gauss)
//! * [`matrix`]  – sparse matrices stored face by face (LDU), the natural layout for FV
//! * [`ops`]     – implicit Laplacian and convection operators with deferred corrections
//! * [`solve`]   – Gauss–Seidel, PCG with DIC or AMG and BiCGStab with DILU, in double or mixed precision
//! * `gpu`       – (cargo feature `gpu`) the solver on the GPU through wgpu: the mesh and
//!   matrix on the device, a matrix product by gather over each cell's faces, Jacobi-preconditioned
//!   CG and BiCGStab (and AMG-PCG) with the recurrences' scalars on the device, in 32- or 64-bit
//!   numbers; the gradient, interpolation, convection, Laplacian, time and source operators on
//!   fields that stay on the device, and a scalar transport step that runs entirely there
//! * [`amg`]     – aggregation algebraic multigrid, the preconditioner of [`solve::pcg`] for big pressure systems
//! * [`simple`]  – steady incompressible flow with SIMPLEC
//! * [`scalar`]  – temperature, passive scalars and species, with Boussinesq buoyancy
//! * [`sources`] – forces on the flow inside cells: physics zones (porous media, propeller
//!   disks, rotating frames)
//! * [`turbulence`] – RANS models, LES subgrid models and detached-eddy simulation
//! * [`stats`]   – time statistics of transient runs (mean, RMS, resolved Reynolds stresses)
//! * [`sem`]     – synthetic inflow turbulence for LES and DES (synthetic eddy method)
//! * [`viscosity`] – non-Newtonian viscosity that follows the shear rate (power law, Carreau, Bingham, …)
//! * [`radiation`] – thermal radiation coupled to the temperature: P-1, discrete ordinates,
//!   surface-to-surface
//! * [`porous`]  – porous media (Darcy–Forchheimer) and nets (screen models) as momentum sources
//! * [`mrf`]     – rotating frames (frozen rotor) and rotating walls, with rotor torque and power
//! * [`cht`]     – conjugate heat transfer: conduction in solids coupled to the fluid's energy
//! * [`actuator_disk`] – propeller disks (body-force propellers) and fans as momentum sources
//! * [`density`] – variable density at low Mach number (ideal-gas mixtures, liquids) for SIMPLEC
//! * [`species`] – gas mixtures, release zones and the density model of a case's physics
//! * [`combustion`] – reactions in the gas mixture: rates (finite rate, eddy dissipation),
//!   species and heat sources with the mixture's own specific heat, ignition zones
//! * [`blade_element`] – propeller disks whose thrust and torque come from their blade sections
//! * [`actuator_line`] – rotors as lines of blade-element forces that turn every time step
//! * [`phase_change`] – solidification and melting (enthalpy–porosity): latent heat and the
//!   Carman–Kozeny sink of the mushy zone
//! * [`mixture`] – the mixture (drift-flux) model: a dispersed phase of bubbles, sediment,
//!   droplets or dust with an algebraic slip velocity, on variable density
//! * [`eulerian`] – Eulerian multiphase, the two-fluid model: a dispersed phase of bubbles,
//!   drops or particles with its own velocity and volume fraction, drag coupled by partial
//!   elimination, a volume-fraction-weighted pressure equation
//! * [`vof`]     – free-surface flow: phase-fraction transport (volume of fluid)
//! * [`compressible`] – density-based compressible flow (Euler) for transonic and supersonic flow
//! * [`periodic`] – periodic pairs and non-conformal interfaces from the case, and the flow
//!   driver that holds the bulk velocity of a periodic flow
//! * [`interface`] – sliding meshes: a rotating zone turned each step and glued again to the
//!   stator through a non-conformal interface
//! * [`mixing`] – mixing planes: steady rotor–stator interfaces that pass each side's flow to
//!   the other averaged around the circumference, band by band
//! * [`film`] – liquid films on walls (thin-film model): a finite-area surface mesh of the walls'
//!   faces, fed at its edges and by spray droplets, pushed by gravity and the gas's shear
//!
//! Everything is second-order accurate on arbitrary polyhedral meshes; the tests check this with
//! manufactured solutions on hexahedral, tetrahedral and polyhedral meshes, straight and distorted.

pub mod actuator_disk;
pub mod actuator_line;
pub mod allmach;
pub mod amg;
pub mod auto_mesh;
pub mod blade_element;
pub mod broadband;
pub mod solar;
pub mod cht;
pub mod combustion;
pub mod compressible;
pub mod constraint;
pub mod density;
pub mod eulerian;
pub mod field;
pub mod film;
pub mod fire;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod grad;
pub mod interface;
pub mod local_viscosity;
pub mod matrix;
pub mod mixing;
pub mod mixture;
pub mod mrf;
pub mod ops;
pub mod par;
pub mod radiation;
pub mod periodic;
pub mod phase_change;
pub mod porous;
pub mod properties;
pub mod scalar;
pub mod scale_resolving;
pub mod sea_mesh;
pub mod sem;
pub mod simple;
pub mod solver;
pub mod solve;
pub mod sources;
pub mod surface_size;
pub mod team;
pub mod species;
pub mod stats;
pub mod turbulence;
pub mod cores;
pub mod ventilation;
pub mod viscosity;
pub mod vof;

pub use constraint::CellConstraint;
pub use field::{Bc, ScalarField};
pub use fluidcraft_mesh::{PatchKind, PolyMesh, V3};
pub use matrix::LduMatrix;

use fluidcraft_mesh::geom::{dot, sub};

/// A mesh prepared for finite-volume operators.
pub struct FvMesh {
    pub mesh: PolyMesh,
    /// Linear interpolation weight of the owner value on each internal face:
    /// φ_f = w φ_P + (1 − w) φ_N.
    pub weight: Vec<f64>,
    /// Owner centre to neighbour centre (internal faces) or to the face centre (boundary faces).
    pub delta: Vec<V3>,
    /// Patch index of each boundary face (indexed by `f − n_internal_faces`).
    pub face_patch: Vec<usize>,
    /// Cells with a face more than [`ops::LIMIT_ABOVE_DEG`] off orthogonal (snapped wall cells
    /// and the prisms over them).
    pub rough: Vec<bool>,
    /// Whether any cell is rough. The non-orthogonal correction and the convection gradient
    /// are then limited everywhere (limiting only around the rough cells let the default
    /// sphere diverge); a better mesh keeps the unlimited second-order schemes.
    pub poor: bool,
    /// Whether every face is orthogonal (its area vector along the line from the owner's centre
    /// to the neighbour's, or to the face centre on the boundary, to round-off): the
    /// non-orthogonal correction is then zero, and a second pressure solve in an iteration
    /// solves the same equation again.
    pub orthogonal: bool,
    /// The factored least-squares gradient matrices (see `grad::least_squares`).
    pub(crate) lsq: std::sync::Mutex<grad::LsqCache>,
    /// Per face the geometry of a diffusive flux (see `ops::diffusion_geometry`).
    diffusion: std::sync::OnceLock<Vec<[f64; 5]>>,
    /// Per cell its internal faces (see [`FvMesh::neighbours`]).
    neighbours: std::sync::OnceLock<Neighbours>,
    /// The internal faces inside each preconditioner block (see `solve::BLOCK`).
    blocks: std::sync::OnceLock<Vec<Vec<u32>>>,
}

/// The internal faces of every cell with the cell across each, in the order of
/// [`PolyMesh::cell_faces`]: what a matrix–vector product walks, without the boundary faces and
/// without looking up the owner and neighbour of each face.
pub struct Neighbours {
    start: Vec<u32>,
    /// Face index, with [`Neighbours::OWNER`] set where the cell owns the face.
    face: Vec<u32>,
    other: Vec<u32>,
}

impl Neighbours {
    pub const OWNER: u32 = 1 << 31;

    fn new(mesh: &PolyMesh) -> Neighbours {
        let (own, nb) = (mesh.owner(), mesh.neighbour());
        let ni = mesh.n_internal_faces();
        assert!(mesh.n_faces() < Self::OWNER as usize, "mesh too large for 32-bit face addressing");
        let mut start = Vec::with_capacity(mesh.n_cells() + 1);
        let (mut face, mut other) = (Vec::with_capacity(2 * ni), Vec::with_capacity(2 * ni));
        start.push(0);
        for c in 0..mesh.n_cells() {
            for &f in mesh.cell_faces(c) {
                if f < ni {
                    if own[f] == c {
                        face.push(f as u32 | Self::OWNER);
                        other.push(nb[f] as u32);
                    } else {
                        face.push(f as u32);
                        other.push(own[f] as u32);
                    }
                }
            }
            start.push(face.len() as u32);
        }
        Neighbours { start, face, other }
    }

    /// The entries of cell `c`: faces (with the owner flag) and the cells across.
    #[inline]
    pub fn of(&self, c: usize) -> (&[u32], &[u32]) {
        let r = self.start[c] as usize..self.start[c + 1] as usize;
        (&self.face[r.clone()], &self.other[r])
    }
}

/// Whether every face's area vector lies along its `delta` to round-off (see
/// [`FvMesh::orthogonal`]).
fn all_orthogonal(mesh: &PolyMesh, delta: &[V3]) -> bool {
    if mesh.coupled().is_some() {
        return false;
    }
    let sf = mesh.face_areas();
    (0..mesh.n_faces()).all(|f| {
        let (s, d) = (sf[f], delta[f]);
        let ds = dot(d, s);
        ds > 0.0 && dot(d, d) * dot(s, s) - ds * ds <= 1e-12 * ds * ds
    })
}

fn rough_cells(mesh: &PolyMesh, delta: &[V3]) -> Vec<bool> {
    let (sf, own, nb) = (mesh.face_areas(), mesh.owner(), mesh.neighbour());
    let ni = mesh.n_internal_faces();
    let mut rough = vec![false; mesh.n_cells()];
    for f in 0..mesh.n_faces() {
        // a wall face under a thin cell (a prism layer) is tilted off the line to the cell
        // centre by any change of the layer's thickness across it, yet the centre still lies
        // over the face, and the correction extrapolates no further than across the face
        // itself; only a centre that lies off to the side of a boundary face counts
        if f >= ni && over_face(sf[f], delta[f]) {
            continue;
        }
        if ops::strongly_non_orthogonal(sf[f], delta[f]) {
            rough[own[f]] = true;
            if f < ni {
                rough[nb[f]] = true;
            }
        }
    }
    rough
}

/// Whether the line from a cell centre down to the plane of its boundary face (area vector `s`,
/// face centre minus cell centre `d`) lands within half the face's size of the face centre.
fn over_face(s: V3, d: V3) -> bool {
    let ss = dot(s, s);
    let ds = dot(d, s);
    if ss <= 0.0 || ds <= 0.0 {
        return false;
    }
    // the part of d along the face, squared, against (½√|S|)² = |S|/4
    let tangential = dot(d, d) - ds * ds / ss;
    tangential <= 0.25 * ss.sqrt()
}

impl FvMesh {
    pub fn new(mesh: PolyMesh) -> FvMesh {
        let (weight, delta) = geometry(&mesh);
        let ni = mesh.n_internal_faces();
        let mut face_patch = vec![0; mesh.n_faces() - ni];
        for (k, p) in mesh.patches().iter().enumerate() {
            for f in p.faces() {
                face_patch[f - ni] = k;
            }
        }
        let rough = rough_cells(&mesh, &delta);
        let poor = rough.iter().any(|&r| r);
        let orthogonal = all_orthogonal(&mesh, &delta);
        FvMesh { mesh, weight, delta, face_patch, rough, poor, orthogonal, lsq: Default::default(), diffusion: Default::default(), neighbours: Default::default(), blocks: Default::default() }
    }

    /// Move the points (same topology) and recompute the geometry. For a moving mesh in a flow
    /// solve use [`simple::Simple::move_mesh`], which also books the swept volumes.
    pub fn set_points(&mut self, points: Vec<V3>) {
        self.mesh.set_points(points);
        let (weight, delta) = geometry(&self.mesh);
        self.weight = weight;
        self.rough = rough_cells(&self.mesh, &delta);
        self.poor = self.rough.iter().any(|&r| r);
        self.orthogonal = all_orthogonal(&self.mesh, &delta);
        self.delta = delta;
        self.lsq.get_mut().unwrap_or_else(|e| e.into_inner()).clear();
        self.diffusion = Default::default();
    }

    /// Per face `|S|²`, `d·S` (floored, see `ops::diffusion_ds`) and the non-orthogonal
    /// vector `k`, kept for the life of the geometry.
    pub(crate) fn diffusion(&self) -> &[[f64; 5]] {
        self.diffusion.get_or_init(|| ops::diffusion_geometry(self))
    }

    /// The internal faces of every cell with the cell across (the topology only, so a moved
    /// mesh keeps it).
    pub fn neighbours(&self) -> &Neighbours {
        self.neighbours.get_or_init(|| Neighbours::new(&self.mesh))
    }

    /// The internal faces inside each preconditioner block (topology only).
    pub(crate) fn block_faces(&self) -> &[Vec<u32>] {
        self.blocks.get_or_init(|| solve::block_faces(self))
    }

    pub fn n_cells(&self) -> usize {
        self.mesh.n_cells()
    }
    pub fn n_internal(&self) -> usize {
        self.mesh.n_internal_faces()
    }
    /// How many faces a cell has on average: 6 to 7 on a mesh of hexahedra, 4 on tetrahedra, 14
    /// on the dual of a tetrahedral mesh.
    pub fn faces_per_cell(&self) -> f64 {
        // an internal face belongs to two cells, a boundary face to one
        (self.mesh.n_faces() + self.n_internal()) as f64 / self.n_cells().max(1) as f64
    }
    /// Patch kind of a boundary face.
    pub fn boundary_kind(&self, f: usize) -> PatchKind {
        self.mesh.patches()[self.face_patch[f - self.n_internal()]].kind
    }

    /// The transform of internal face `f` when it turns vectors (a rotational periodic face;
    /// see [`periodic`]): vectors of one cell must be turned before they are compared with the
    /// other's.
    #[inline]
    pub fn rotation(&self, f: usize) -> Option<&fluidcraft_mesh::coupled::Rigid> {
        self.mesh.coupled().and_then(|c| c.rotation_of(f))
    }

    /// A vector of the neighbour cell of internal face `f`, in its owner's frame.
    #[inline]
    pub fn from_neighbour(&self, f: usize, v: V3) -> V3 {
        match self.rotation(f) {
            Some(t) => t.rotate_back(v),
            None => v,
        }
    }

    /// A vector of the owner cell of internal face `f`, in its neighbour's frame.
    #[inline]
    pub fn from_owner(&self, f: usize, v: V3) -> V3 {
        match self.rotation(f) {
            Some(t) => t.rotate(v),
            None => v,
        }
    }

    /// From the centre of cell `c` (the owner or the neighbour of internal face `f`) to the
    /// other cell's centre, in `c`'s frame: [`FvMesh::delta`] from the owner, its opposite
    /// (turned across a rotational period) from the neighbour.
    #[inline]
    pub fn delta_from(&self, f: usize, c: usize) -> V3 {
        let d = self.delta[f];
        if self.mesh.owner()[f] == c {
            return d;
        }
        let d = self.from_owner(f, d);
        [-d[0], -d[1], -d[2]]
    }

    /// Area vector of internal face `f` as cell `c` (owner or neighbour) sees it, pointing from
    /// the owner to the neighbour (as [`PolyMesh::face_areas`]); it differs from the face's own
    /// only for the neighbour of a coupled face.
    #[inline]
    pub fn area_seen_by(&self, f: usize, c: usize) -> V3 {
        if self.mesh.owner()[f] != c {
            if let Some(cf) = self.mesh.coupled_face(f) {
                return cf.area;
            }
        }
        self.mesh.face_areas()[f]
    }
}

/// Face interpolation weights and centre-to-centre vectors.
fn geometry(mesh: &PolyMesh) -> (Vec<f64>, Vec<V3>) {
    let ni = mesh.n_internal_faces();
    let (cc, fc, sf) = (mesh.cell_centres(), mesh.face_centres(), mesh.face_areas());
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let mut weight = Vec::with_capacity(ni);
    let mut delta = Vec::with_capacity(mesh.n_faces());
    for f in 0..mesh.n_faces() {
        if f < ni {
            if let Some(cf) = mesh.coupled_face(f) {
                // a periodic or interface face: the neighbour is measured from the face as it
                // sees it, and brought into the owner's frame across the period
                let dp = dot(sf[f], sub(fc[f], cc[own[f]])).abs();
                let an = fluidcraft_mesh::geom::norm(cf.area).max(1e-300);
                let dn = (dot(cf.area, sub(cc[nb[f]], cf.centre)) / an).abs() * fluidcraft_mesh::geom::norm(sf[f]);
                weight.push(if dp + dn > 0.0 { dn / (dp + dn) } else { 0.5 });
                delta.push(sub(mesh.neighbour_centre(f), cc[own[f]]));
                continue;
            }
            // Distances measured along the face normal, as is usual for unstructured FV.
            let dp = dot(sf[f], sub(fc[f], cc[own[f]])).abs();
            let dn = dot(sf[f], sub(cc[nb[f]], fc[f])).abs();
            weight.push(if dp + dn > 0.0 { dn / (dp + dn) } else { 0.5 });
            delta.push(sub(cc[nb[f]], cc[own[f]]));
        } else {
            delta.push(sub(fc[f], cc[own[f]]));
        }
    }
    (weight, delta)
}
