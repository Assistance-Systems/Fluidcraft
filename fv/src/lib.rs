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
//! * [`vegetation`] – trees, hedges and other plants: their drag on the wind, the turbulence they
//!   make and break up, the heat they take from the air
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
pub mod functions;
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
pub mod sanity;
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
mod thick;
pub mod turbulence;
pub mod cores;
pub mod vegetation;
pub mod ventilation;
pub mod viscosity;
pub mod vof;

pub use constraint::CellConstraint;
pub use field::{Bc, ScalarField};
pub use fluidcraft_mesh::{PatchKind, PolyMesh, V3};
pub use matrix::LduMatrix;
pub(crate) use sanity::{sane, RUNAWAY};

use fluidcraft_mesh::geom::{dot, sub};

/// A mesh prepared for finite-volume operators.
pub struct FvMesh {
    pub mesh: PolyMesh,
    /// Linear interpolation weight of the owner value on each internal face:
    /// φ_f = w φ_P + (1 − w) φ_N.
    pub weight: Vec<f64>,
    /// Owner centre to neighbour centre (internal faces) or to the face centre (boundary faces; only
    /// straight at the face where a wall layer ends on it askew, see [`to_boundary`]).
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
    /// The internal faces between a crushed cell and a much larger one ([`ops::LOPSIDED`]):
    /// none on most meshes.
    pub lopsided: Vec<usize>,
    /// The cells under them and the faces beside those (see [`FvMesh::crushed`]).
    crushed: std::sync::OnceLock<Crushed>,
    /// The cells that overreach (see [`FvMesh::overreaching`]).
    overreaching: std::sync::OnceLock<Option<Vec<bool>>>,
    /// How much of its slopes each of them keeps (see [`FvMesh::kept_slopes`]).
    kept_slopes: std::sync::OnceLock<Option<Vec<f64>>>,
    /// The cells that send on little of their own value (see [`FvMesh::giving_way`]).
    giving_way: std::sync::OnceLock<Option<Vec<bool>>>,
    /// What each patch is to the fluid, none before a solver has told it (see [`FvMesh::tell_sides`]).
    sides: Vec<grad::walls::Side>,
    /// How much of its slope along an opening a cell's value takes out through each boundary face (see [`FvMesh::kept_along_openings`]).
    kept_along_openings: std::sync::OnceLock<Option<Vec<f64>>>,
    /// The cells with few sides beside a mirror (see [`FvMesh::beside_mirrors`]).
    beside_mirrors: std::sync::OnceLock<Option<Vec<bool>>>,
    /// The thin cells of layers that bend (see `grad::layers`).
    bent_layers: std::sync::OnceLock<Option<grad::layers::BentLayers>>,
    /// Whether they count as any other cell (see [`FvMesh::keep_straight`]).
    straight: bool,
    /// Which shape of which mesh this is: no other mesh has the number, nor has this one when its points have moved. What is made from the geometry and kept
    /// outside the mesh holds on to it, to see when it has to be made again.
    pub(crate) shape: u64,
    /// The thin boxes and what counts as one (see [`FvMesh::thin_boxes`]).
    thin_boxes: std::sync::OnceLock<Option<Vec<bool>>>,
    /// The faces that are not flat (see [`FvMesh::warped_faces`]).
    warped: std::sync::OnceLock<Option<grad::warped::WarpedFaces>>,
    /// Whether there are cells with fewer than six faces (see [`FvMesh::has_few_sided_cells`]).
    few_sided: std::sync::OnceLock<bool>,
    /// Per cell how badly its pressure gradient answers its divergence (see [`FvMesh::mismatch`]).
    mismatch: std::sync::OnceLock<Vec<f64>>,
    /// The size of every cell (see [`FvMesh::cell_sizes`]).
    sizes: std::sync::OnceLock<Vec<f64>>,
    /// The connected part of the mesh that every cell is in (see [`FvMesh::parts`]; the topology only).
    parts: std::sync::OnceLock<Vec<usize>>,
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

/// The stacks of layers crushed against a boundary: those under an [`ops::LOPSIDED`] face. Most of them had no
/// room and were thinned to a tenth of their height or less. A stack with all its height under a cell twenty
/// times as thick as its last layer counts too, and loses nothing by it.
///
/// Their cells are a small part of their width high, and where the wall turns, or the next stack is
/// thicker, the cells beside them lie many times that height out of their plane. What a field does
/// across such a cell says nothing about it so far off: [`grad`] makes their gradients from what stands
/// on their faces.
#[derive(Debug, Default)]
pub struct Crushed {
    /// Their cells, in rising order.
    pub cells: Vec<CrushedCell>,
}

/// A cell of a stack in [`Crushed`].
#[derive(Clone, Debug, PartialEq)]
pub struct CrushedCell {
    pub cell: usize,
    /// The boundary face under the stack, counted from the first boundary face.
    pub under: usize,
    /// The cell's face toward the top of the stack, and the one toward the boundary.
    pub above: usize,
    pub below: usize,
}

impl Crushed {
    /// From each lopsided face of `m` the way goes through the thin cell to the face opposite and on
    /// until the boundary; one that turns, or comes out in a thicker cell, was not in a stack.
    fn of(m: &FvMesh) -> Crushed {
        let (own, nb, sf, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas(), m.n_internal());
        let volumes = m.mesh.cell_volumes();
        let mut found = std::collections::BTreeMap::new();
        for &top in &m.lopsided {
            let mut cell = if m.weight[top] > 0.5 { own[top] } else { nb[top] };
            let (mut above, mut stack) = (top, vec![]);
            loop {
                // the cosine between the ways out of the cell through a face and through the one above
                let out = |f: usize| if own[f] == cell { sf[f] } else { sf[f].map(|s| -s) };
                let along = |f: usize| dot(out(f), out(above)) / (dot(sf[f], sf[f]) * dot(sf[above], sf[above])).sqrt();
                let others = m.mesh.cell_faces(cell).iter().copied().filter(|&f| f != above);
                let Some(below) = others.min_by(|&a, &b| along(a).total_cmp(&along(b))).filter(|&f| along(f) < -0.5) else { break };
                // a layer is widest across the stack: a cell with a larger side is thin another way, and in the stack
                // that goes that way
                let size = |f: usize| dot(sf[f], sf[f]);
                let sides = m.mesh.cell_faces(cell).iter().filter(|&&f| f != above && f != below);
                if sides.map(|&f| size(f)).fold(0.0, f64::max) > size(above).max(size(below)) {
                    break;
                }
                stack.push((cell, above, below));
                if below >= ni {
                    found.extend(stack.iter().map(|&(cell, above, below_it)| (cell, CrushedCell { cell, under: below - ni, above, below: below_it })));
                    break;
                }
                // The next cell. How thick it is beside this one the volumes say, over the same face. The way between the centres does not: where the wall
                // is steep on one side of a cell, the layers end against it as wedges, and the centres of one 0.4 μm thick are up to a micrometre off each
                // other along the wall. Such a stack on a propeller's blade was not taken for one, and the water beside it was lost.
                let next = if own[below] == cell { nb[below] } else { own[below] };
                if volumes[next] > 2.0 * volumes[cell] || stack.iter().any(|&(c, ..)| c == next) {
                    break;
                }
                (cell, above) = (next, below);
            }
        }
        Crushed { cells: found.into_values().collect() }
    }

    /// Whether `cell` is in one of the stacks.
    pub(crate) fn holds(&self, cell: usize) -> bool {
        self.cells.binary_search_by_key(&cell, |k| k.cell).is_ok()
    }
}

fn lopsided_faces(weight: &[f64]) -> Vec<usize> {
    (0..weight.len()).filter(|&f| ops::lopsided(weight[f])).collect()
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

/// A number that no mesh has had ([`FvMesh::shape`]).
fn another_shape() -> u64 {
    static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
}

impl FvMesh {
    pub fn new(mut mesh: PolyMesh) -> FvMesh {
        mesh.hold_face_centres();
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
        let lopsided = lopsided_faces(&weight);
        FvMesh {
            mesh,
            weight,
            delta,
            face_patch,
            rough,
            poor,
            lopsided,
            crushed: Default::default(),
            overreaching: Default::default(),
            kept_slopes: Default::default(),
            giving_way: Default::default(),
            sides: vec![],
            kept_along_openings: Default::default(),
            beside_mirrors: Default::default(),
            bent_layers: Default::default(),
            straight: false,
            shape: another_shape(),
            thin_boxes: Default::default(),
            warped: Default::default(),
            few_sided: Default::default(),
            mismatch: Default::default(),
            sizes: Default::default(),
            parts: Default::default(),
            lsq: Default::default(),
            diffusion: Default::default(),
            neighbours: Default::default(),
            blocks: Default::default(),
        }
    }

    /// A mesh of `cells` cells of which only the addressing counts, for the matrix of several
    /// meshes solved together ([`cht`]): internal face `f` couples cell `owner[f]` to the higher
    /// cell `neighbour[f]`, in the order of the owners. It has no geometry.
    pub(crate) fn addressing(cells: usize, mut owner: Vec<usize>, neighbour: Vec<usize>) -> Result<FvMesh, fluidcraft_mesh::MeshError> {
        let ni = neighbour.len();
        // (one boundary face, on the last cell, tells the mesh how many cells there are)
        owner.push(cells.saturating_sub(1));
        let end = fluidcraft_mesh::Patch { name: "end".into(), kind: PatchKind::Patch, start: ni, len: 1 };
        let mesh = PolyMesh::new(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], vec![vec![0, 1, 2]; ni + 1], owner, neighbour, vec![end])?;
        Ok(FvMesh {
            mesh,
            weight: vec![],
            delta: vec![],
            face_patch: vec![0],
            rough: vec![],
            poor: false,
            lopsided: vec![],
            crushed: Default::default(),
            overreaching: Default::default(),
            kept_slopes: Default::default(),
            giving_way: Default::default(),
            sides: vec![],
            kept_along_openings: Default::default(),
            beside_mirrors: Default::default(),
            bent_layers: Default::default(),
            straight: false,
            shape: another_shape(),
            thin_boxes: Default::default(),
            warped: Default::default(),
            few_sided: Default::default(),
            mismatch: Default::default(),
            sizes: Default::default(),
            parts: Default::default(),
            lsq: Default::default(),
            diffusion: Default::default(),
            neighbours: Default::default(),
            blocks: Default::default(),
        })
    }

    /// Move the points (same topology) and recompute the geometry. For a moving mesh in a flow
    /// solve use [`simple::Simple::move_mesh`], which also books the swept volumes.
    pub fn set_points(&mut self, points: Vec<V3>) {
        self.mesh.set_points(points);
        self.mesh.hold_face_centres();
        let (weight, delta) = geometry(&self.mesh);
        self.lopsided = lopsided_faces(&weight);
        self.weight = weight;
        self.rough = rough_cells(&self.mesh, &delta);
        self.poor = self.rough.iter().any(|&r| r);
        self.delta = delta;
        self.lsq.get_mut().unwrap_or_else(|e| e.into_inner()).clear();
        self.diffusion = Default::default();
        self.crushed = Default::default();
        self.overreaching = Default::default();
        self.kept_slopes = Default::default();
        self.giving_way = Default::default();
        self.kept_along_openings = Default::default();
        self.beside_mirrors = Default::default();
        self.bent_layers = Default::default();
        self.thin_boxes = Default::default();
        self.warped = Default::default();
        self.mismatch = Default::default();
        self.sizes = Default::default();
        self.shape = another_shape();
    }

    /// The stacks of layers crushed against a boundary, kept for the life of the geometry: none on
    /// most meshes.
    pub fn crushed(&self) -> &Crushed {
        self.crushed.get_or_init(|| Crushed::of(self))
    }

    /// The cells where a neighbour's value would count for too much in the value that the cell's
    /// least-squares gradient takes to one of its faces, or the cell's own hardly at all (see
    /// `grad::overreaching_cells`), `None` on a mesh without any. Convection that carries a cell's value on
    /// with its gradient limits it there, but in the thin cells of layers that bend, which have slopes of their own (`grad::layers`).
    ///
    /// They are cells of thin wall layers where the wall bends or the layers get thicker or end: the
    /// centre of the cell beside, or the face to it, lies out of the cell's plane by more than
    /// the cell is thick, so the steep change across the layers is taken along with it. Triangles, tetrahedra and uneven boxes
    /// many times as long as high are among them too. On the default mesh
    /// a neighbour counts up to 3.4 times over at a cube, 5 times at a wing and 2600 times at a car, and
    /// each lost a laminar run in time in its first step.
    pub fn overreaching(&self) -> Option<&[bool]> {
        self.overreaching.get_or_init(|| grad::overreaching_cells(self)).as_deref()
    }

    /// Tell the mesh what its patches are to the fluid, one of `sides` for each. Two rules for cells with few sides hang on it
    /// ([`FvMesh::kept_along_openings`], [`FvMesh::beside_mirrors`]), and neither holds on a mesh that has not been told.
    pub(crate) fn tell_sides(&mut self, sides: Vec<grad::walls::Side>) {
        self.sides = sides;
        self.kept_along_openings = Default::default();
        self.beside_mirrors = Default::default();
    }

    /// What its patches are to the fluid ([`FvMesh::tell_sides`]).
    pub(crate) fn sides(&self) -> &[grad::walls::Side] {
        &self.sides
    }

    /// How much of its slope along an opening a cell's value takes with it out through each boundary face, 1 on all but those of cells that would send
    /// out little of their own (`grad::openings`). `None` on a mesh without any.
    pub(crate) fn kept_along_openings(&self) -> Option<&[f64]> {
        self.kept_along_openings.get_or_init(|| grad::openings::kept_along(self, &self.sides)).as_deref()
    }

    /// The cells with fewer than six faces that have one on a side that lets nothing through and holds nothing back, a mirror. What an iteration keeps of the
    /// latest velocity goes from there to the faces as the rest of HbyA does (`simple::parts`). `None` on a mesh without any.
    pub(crate) fn beside_mirrors(&self) -> Option<&[bool]> {
        self.beside_mirrors.get_or_init(|| simple::parts::beside_mirrors(self, &self.sides)).as_deref()
    }

    /// How much of its slopes every cell keeps where they take its velocity to the faces that the fluid crosses, 1 in all but those that overreach
    /// beside a much thinner cell (`grad::kept_slopes`). `None` on a mesh without any.
    pub(crate) fn kept_slopes(&self) -> Option<&[f64]> {
        self.kept_slopes.get_or_init(|| grad::kept_slopes(self)).as_deref()
    }

    /// The cells that send on less of their own value to one of their faces than of their neighbours' (`grad::giving_way`), `None` on a mesh
    /// without any. The slopes that take the pressure to the middle of their faces are held there.
    pub(crate) fn giving_way(&self) -> Option<&[bool]> {
        self.giving_way.get_or_init(|| grad::giving_way(self)).as_deref()
    }

    /// The thin cells of layers that bend, `None` on a mesh without any. Convection has slopes of its own for them (`grad::layers`).
    pub(crate) fn bent_layers(&self) -> Option<&grad::layers::BentLayers> {
        self.bent_layers.get_or_init(|| grad::layers::BentLayers::find(self).filter(|_| !self.straight)).as_ref()
    }

    /// This mesh without slopes and ways of their own in layers that bend ([`FvMesh::bent_layers`]): in their thin cells convection takes the same as in all
    /// others, held where they overreach. The free-surface solver has it so. In its first steps the water in thin layers on a steep wall goes several times
    /// as fast as the stream, 4.9 m/s down a ridge in one of 1 m/s. With the slopes along the layers, which nothing holds, it went on to 7.3 m/s, and with these
    /// it slows down.
    pub(crate) fn keep_straight(mut self) -> FvMesh {
        self.straight = true;
        self.bent_layers = Default::default();
        self.kept_slopes = Default::default();
        self
    }

    /// The owner's share of the way between the two centres beside the inner face `f`. By these shares the two cells count in the velocity that goes
    /// through the face, and not by the [`FvMesh::weight`] of their values there (`simple/coefficient.rs`).
    pub(crate) fn share_of_way(&self, f: usize) -> f64 {
        1.0 - self.weight[f]
    }

    /// The thin cells with six faces or more, the thin prisms on a triangle that have a side that leans, and the thin wedges that meet in an axis, `None` on a mesh without
    /// any. The pressure pushes the fluid in them by its slope, and in the others through their faces (`grad::through_faces`).
    pub(crate) fn thin_boxes(&self) -> Option<&[bool]> {
        self.thin_boxes.get_or_init(|| grad::layers::thin_boxes(self)).as_deref()
    }

    /// The faces that are not flat, `None` on a mesh without any. An even slope of the pressure pushes aside through them (`grad::warped`).
    pub(crate) fn warped_faces(&self) -> Option<&grad::warped::WarpedFaces> {
        self.warped.get_or_init(|| grad::warped::WarpedFaces::find(self)).as_ref()
    }

    /// Whether some cells have fewer than six faces: tetrahedra, prisms, pyramids and the triangles of a 2D mesh. The velocity without
    /// the pressure's push goes to their faces by its parts (`simple::parts`).
    pub(crate) fn has_few_sided_cells(&self) -> bool {
        *self.few_sided.get_or_init(|| (0..self.n_cells()).any(|c| self.mesh.cell_faces(c).len() < 6))
    }

    /// Whether HbyA goes from the cell `c` to its face `f` by its parts (`simple::parts`): in cells with fewer than six faces, and through the sides of the
    /// thin cells in a layer that bends.
    pub(crate) fn goes_by_parts(&self, f: usize, c: usize) -> bool {
        self.mesh.cell_faces(c).len() < 6 || self.bent_layers().is_some_and(|l| l.has_side(self, f, c))
    }

    /// Whether cell `c` is a thin cell of a layer that bends (`grad::layers`).
    pub fn in_bent_layer(&self, c: usize) -> bool {
        self.bent_layers().is_some_and(|l| l.holds(c))
    }

    /// The way that convection takes the slope of cell `c` along (`grad::for_convection`), where `v` is the straight way from the centre
    /// of the cell to its inner face `f` or to the centre behind it: `v`, but along the layer only through a side of a thin cell in a
    /// layer that bends.
    #[inline]
    pub fn way(&self, f: usize, c: usize, v: V3) -> V3 {
        match self.bent_layers() {
            Some(l) => l.way(self, f, c, v),
            None => v,
        }
    }

    /// The sharp edges of the walls under the thin cells of layers that bend (`grad::edges`), `None` on a mesh without any.
    pub(crate) fn edges(&self) -> Option<&grad::edges::Edges> {
        self.bent_layers().and_then(|l| l.edges())
    }

    /// How badly the pressure gradient of every cell answers its divergence (`grad::mismatch`): 0 on an even, straight mesh, up to
    /// several where thin wall layers bend. A pattern of pressures can give the fluid of a cell energy there.
    pub fn mismatch(&self) -> &[f64] {
        self.mismatch.get_or_init(|| grad::mismatch(self))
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

    /// A tensor of the neighbour cell of internal face `f` (the gradient of a velocity, one row per component), in
    /// its owner's frame.
    #[inline]
    pub fn tensor_from_neighbour(&self, f: usize, g: [V3; 3]) -> [V3; 3] {
        match self.rotation(f) {
            Some(t) => periodic::turned(g, |v| t.rotate_back(v)),
            None => g,
        }
    }

    /// A tensor of the owner cell of internal face `f`, in its neighbour's frame.
    #[inline]
    pub fn tensor_from_owner(&self, f: usize, g: [V3; 3]) -> [V3; 3] {
        match self.rotation(f) {
            Some(t) => periodic::turned(g, |v| t.rotate(v)),
            None => g,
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

/// Face interpolation weights and centre-to-centre vectors, those to the boundary faces as
/// [`to_boundary`] has them.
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
    for p in mesh.patches().iter().filter(|p| p.kind != PatchKind::Empty) {
        for f in p.faces() {
            delta[f] = to_boundary(mesh, f, delta[f]);
        }
    }
    (weight, delta)
}

/// How wide a side of a cell is, over how far the cell reaches back from it, when the cell counts as
/// one of a wall layer that ends there to [`to_boundary`].
const LAYER_END: f64 = 0.2;

/// The vector `d` from the centre of a boundary cell to the centre of its face `f`; where a wall
/// layer ends on that boundary askew, so that the face lies off to the side of the centre of a thin
/// cell, only the part along the face's normal.
///
/// What the boundary does not give (the velocity on an outlet, the speed along a wall for the wall
/// law) is the cell's own value, carried over to the face's normal with the cell's gradient. In the
/// cells of a wall layer that step can lead out of the cell, along a gradient that holds only across
/// it or is wrong along the wall:
///
/// * The mesh lets the walls of a building on the ground slope over the lowest cells, so the layers
///   on them end on the ground askew: a face there can lie 0.1 m to the side of the centre of a cell
///   1.5 mm thick. The wind of 8 m/s, all of it gained within a few such cells, came to 1600 m/s at
///   that distance, the wall law made turbulence of its third power, and a block on rough ground had
///   2.4 times its drag.
/// * In a layer along a curved wall, seen from a cell 16 µm high in a 100 mm pipe its neighbour 9 mm
///   away sits 0.8 mm lower, 50 cells further into the flow, and the fit through both gives a slope
///   along the wall of a tenth of the slope across it. Times the 5 mm to the face that turned the
///   outflow of a few cells round: they drew in what they let out, and turbulent flow through a pipe
///   at 10° to the axes diverged from the second iteration.
///
/// The part along the normal alone leaves the cell its own value there. Every other face has `d` as
/// it is, which the second order of the schemes rests on.
///
/// A layer that ends on the boundary shows in the face, a strip much narrower than the cell reaches
/// back from it. The flatness of the cell would pick others too: a tetrahedron's volume over its
/// largest face is a third of its height, and a cell of a two-dimensional mesh is as flat as that
/// mesh is thick. Both carry their gradient sideways well.
fn to_boundary(mesh: &PolyMesh, f: usize, d: V3) -> V3 {
    let sf = mesh.face_areas()[f];
    let area = fluidcraft_mesh::geom::norm(sf).max(1e-300);
    let n = sf.map(|v| v / area);
    let along = n.map(|v| v * dot(d, n));
    let width = area / length(mesh, f).max(1e-300);
    if width >= LAYER_END * 2.0 * dot(d, n).abs() {
        return d;
    }
    let side = sub(d, along);
    if dot(side, side) <= (0.25 * width).powi(2) {
        return d;
    }
    along
}

/// The length of boundary face `f`, between the two of its points that lie farthest apart; in two
/// dimensions its length across the mesh, so that its width is the one in the plane of the flow.
fn length(mesh: &PolyMesh, f: usize) -> f64 {
    let points = || mesh.face(f).iter().map(|&p| mesh.points()[p]);
    let empty = |g: usize| mesh.patch_of_face(g).is_some_and(|p| mesh.patches()[p].kind == PatchKind::Empty);
    if let Some(&g) = mesh.cell_faces(mesh.owner()[f]).iter().find(|&&g| empty(g)) {
        let across = mesh.face_areas()[g];
        let (lo, hi) = points().map(|x| dot(x, across)).fold((f64::MAX, f64::MIN), |(lo, hi), x| (lo.min(x), hi.max(x)));
        return (hi - lo) / fluidcraft_mesh::geom::norm(across).max(1e-300);
    }
    points().flat_map(|a| points().map(move |b| fluidcraft_mesh::geom::norm(sub(a, b)))).fold(0.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    /// From the centre of the cell of boundary face `f` to the centre of the face.
    fn plain(m: &PolyMesh, f: usize) -> V3 {
        sub(m.face_centres()[f], m.cell_centres()[m.owner()[f]])
    }

    /// A row of cells `height` high and `h` long along x between an inlet and an outlet, with the
    /// points at the outlet moved up by `up`: a wall layer that a side of the box cuts askew.
    fn layer(h: f64, height: f64, up: f64) -> PolyMesh {
        let mut m = BlockMesh::new([3, 1, 1], [0.0; 3], [3.0 * h, h, height]).build().unwrap();
        let points = m.points().iter().map(|p| if p[0] > 2.5 * h { [p[0], p[1], p[2] + up] } else { *p }).collect();
        m.set_points(points);
        m
    }

    #[test]
    fn a_side_takes_what_is_straight_behind_it_where_a_wall_layer_ends_on_it_askew() {
        let out = |m: &PolyMesh| m.patches().iter().find(|p| p.name == "xmax").map(|p| p.start).unwrap();
        // 10 µm high, 5 mm long: the outlet's face lies 0.1 mm above the middle of its cell
        let skewed = layer(5e-3, 1e-5, 2e-4);
        let f = out(&skewed);
        let (fv, straight) = (FvMesh::new(skewed.clone()), plain(&skewed, f));
        assert!(straight[2] > 5e-5, "{straight:?}");
        assert!(fv.delta[f][2].abs() < 1e-12 && (fv.delta[f][0] - straight[0]).abs() < 1e-12, "{:?}", fv.delta[f]);
        // every other face is as it was: the walls the cells lie on, and the inlet the layer meets at a right angle
        for g in (skewed.n_internal_faces()..skewed.n_faces()).filter(|&g| g != f) {
            assert_eq!(fv.delta[g], plain(&skewed, g), "face {g}");
        }
        // a cell as high as it is long carries its gradient sideways well
        let thick = layer(5e-3, 5e-3, 2e-3);
        assert_eq!(FvMesh::new(thick.clone()).delta[out(&thick)], plain(&thick, out(&thick)));
        // the same when the points of the mesh move
        let mut moved = FvMesh::new(layer(5e-3, 1e-5, 0.0));
        assert_eq!(moved.delta[f], plain(&moved.mesh, f));
        moved.set_points(skewed.points().to_vec());
        assert_eq!(moved.delta, fv.delta);
        // the same in two dimensions, whatever the thickness of the mesh
        for deep in [1e-6, 1e-3, 1.0] {
            let mut flat = BlockMesh::new_2d(3, 1, [0.0; 2], [1.5e-2, 1e-5], deep).build().unwrap();
            let points = flat.points().iter().map(|p| if p[0] > 1.25e-2 { [p[0], p[1] + 2e-4, p[2]] } else { *p }).collect();
            flat.set_points(points);
            let (fv, straight) = (FvMesh::new(flat.clone()), plain(&flat, out(&flat)));
            assert!(straight[1] > 5e-5, "{straight:?}");
            assert!(fv.delta[out(&flat)][1].abs() < 1e-12, "{deep} m thick: {:?}", fv.delta[out(&flat)]);
        }
    }

    /// Cells of any other shape are measured to the middle of their sides, or a linear field would
    /// not come out as it is: a tetrahedron's volume over its largest face is a third of its height,
    /// and a cell of a two-dimensional mesh is as flat as the mesh is thick.
    #[test]
    fn cells_that_are_no_wall_layer_keep_the_middle_of_their_sides() {
        let check = |name: &str, m: PolyMesh| {
            let fv = FvMesh::new(m);
            for f in fv.mesh.n_internal_faces()..fv.mesh.n_faces() {
                assert_eq!(fv.delta[f], plain(&fv.mesh, f), "{name}: face {f}");
            }
        };
        for shape in [CellShape::Hex, CellShape::Tet, CellShape::Prism, CellShape::Poly] {
            check(&format!("{shape:?}"), BlockMesh::new([10; 3], [0.0; 3], [1.0; 3]).shape(shape).distort(0.3).build().unwrap());
        }
        for deep in [1e-3, 0.1, 1.0] {
            check(&format!("{deep} m thick"), BlockMesh::new_2d(32, 32, [0.0; 2], [1.0; 2], deep).distort(0.3).build().unwrap());
        }
    }
}
