//! The finite-volume operators on the device: [`FvDevice`].
//!
//! The device versions of [`crate::grad`] and [`crate::ops`], working on fields that stay on the
//! device ([`GpuField`], [`GpuArray`], [`DeviceMatrix`]) so that a whole equation is assembled and
//! solved without the host seeing anything but the convergence scalars of the solver:
//!
//! | CPU | device |
//! |---|---|
//! | [`grad::least_squares`](crate::grad::least_squares) | [`FvDevice::grad_least_squares`] |
//! | [`grad::green_gauss`](crate::grad::green_gauss) | [`FvDevice::grad_green_gauss`] |
//! | [`grad::barth_jespersen`](crate::grad::barth_jespersen), [`grad::cell_limited`](crate::grad::cell_limited), [`grad::for_convection`](crate::grad::for_convection) | [`FvDevice::barth_jespersen`], [`FvDevice::cell_limited`], [`FvDevice::for_convection`] |
//! | [`ops::interpolate`], `ScalarField::face_value` | [`FvDevice::interpolate`], [`FvDevice::interpolate_field`] |
//! | [`ops::laplacian`] (with the non-orthogonal correction) | [`FvDevice::laplacian`] |
//! | [`ops::laplacian_flux`] | [`FvDevice::laplacian_flux`] |
//! | [`ops::convection`] (every [`Convection`] scheme), [`ops::convection_hybrid`], [`ops::convection_by_shares`] | [`FvDevice::convection`], [`FvDevice::convection_hybrid`], [`FvDevice::convection_by_shares`] |
//! | [`ops::divergence`] | [`FvDevice::divergence`] |
//! | [`ops::ddt`] | [`FvDevice::ddt`] |
//! | [`ops::add_source`] | [`FvDevice::add_source`], [`FvDevice::add_source_uniform`] |
//! | [`ops::flux_of`] | [`FvDevice::flux_of_faces`], [`FvDevice::flux_of_cells`], [`FvDevice::flux_of_uniform`] |
//! | `LduMatrix::relax` | [`FvDevice::relax`] |
//! | `LduMatrix::tame_rows` | [`FvDevice::tame_rows`] |
//! | `ScalarField::update_boundary`, `store_old` | [`FvDevice::update_boundary`], [`FvDevice::store_old`] |
//!
//! # Plans
//!
//! A method does not run anything: it appends *steps* to a [`Plan`] (dispatches, copies, clears) whose
//! bind groups and parameters are made once, and [`FvDevice::run`] encodes the whole plan into one
//! submission. A plan can be run again and again (a time step is the same plan every step;
//! [`Ddt`] changes the time step's constants in place). [`FvDevice::exec`] builds, runs and waits, for
//! one-off use.
//!
//! # The matrix terms
//!
//! [`FvDevice::laplacian`], [`FvDevice::convection`], [`FvDevice::ddt`] and [`FvDevice::add_source`]
//! *add* their term to a [`DeviceMatrix`] (zero it first with [`FvDevice::zero_matrix`]), as
//! `LduMatrix::add` of the CPU's separate terms does. A face kernel computes each face's
//! coefficients and its shares of the two cells' rows; a second kernel makes every cell add the
//! shares of its faces, in increasing face order. No atomics, and no dependence on the scheduling.

use super::context::{GpuContext, Precision};
use super::field::{DeviceMatrix, GpuArray, GpuField};
use super::fvk::{FvKernels, Role, P};
use super::geom::{mark, pack, unpack, GpuGeom};
use super::kernels::Kernels;
use super::amgdev::HostTopology;
use super::krylov::{run_jobs, Around, DeviceMethod, Job};
use super::mesh::GpuMesh;
use super::work::{dispatch_dims, Fuse, Work};
use crate::field::Bc;
use crate::ops::{ddt_coefficients, Convection, TimeScheme};
use crate::solve::{Controls, SolveInfo};
use crate::{FvMesh, ScalarField};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, OnceLock};
use wgpu::util::DeviceExt;

use Role::*;

/// Iterations between read-backs after the first block (the workspace's default).
const DEFAULT_BLOCK: usize = 12;

/// Encode `steps`: runs of dispatches in one compute pass each, copies and clears between.
pub(super) fn encode_steps(ctx: &GpuContext, enc: &mut wgpu::CommandEncoder, steps: &[Step]) {
    let mut i = 0;
    while i < steps.len() {
        match &steps[i] {
            Step::Dispatch(_) => {
                let mut pass = ctx.begin_pass(enc);
                while let Some(Step::Dispatch(op)) = steps.get(i) {
                    super::context::note_dispatches(1);
                    note_kernel(op);
                    pass.set_pipeline(&op.pipe);
                    pass.set_bind_group(0, &op.bg, &[]);
                    pass.dispatch_workgroups(op.groups.0, op.groups.1, 1);
                    i += 1;
                }
            }
            Step::Clear(b) => {
                enc.clear_buffer(b, 0, None);
                i += 1;
            }
            Step::Copy { src, dst, bytes } => {
                note_copy(*bytes);
                enc.copy_buffer_to_buffer(src, 0, dst, 0, *bytes);
                i += 1;
            }
        }
    }
}

/// What the dispatches of one kernel asked of the device since [`reset_kernel_stats`]: how many, and the bytes they move by
/// the model of [`FvDevice::op`] (every array a kernel binds counted once, a gather over the cells' faces reading the
/// face arrays twice, a kernel over the boundary faces only the share of the face arrays that is boundary; no cache).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct KernelStat {
    pub dispatches: u64,
    /// Modelled bytes read.
    pub read: u64,
    /// Modelled bytes written.
    pub written: u64,
}

impl KernelStat {
    /// Modelled bytes moved, read plus written.
    pub fn bytes(&self) -> u64 {
        self.read + self.written
    }
}

thread_local! {
    static KERNELS: std::cell::RefCell<std::collections::BTreeMap<&'static str, KernelStat>> = const { std::cell::RefCell::new(std::collections::BTreeMap::new()) };
}

fn note_kernel(op: &Op) {
    KERNELS.with(|k| {
        let mut k = k.borrow_mut();
        let e = k.entry(op.kernel).or_default();
        e.dispatches += 1;
        e.read += op.model.0;
        e.written += op.model.1;
    });
}

/// A buffer copy of a plan is counted under the name `(copy)`, with the bytes read and the same written.
pub const COPY_NAME: &str = "(copy)";

fn note_copy(bytes: u64) {
    KERNELS.with(|k| {
        let mut k = k.borrow_mut();
        let e = k.entry(COPY_NAME).or_default();
        e.dispatches += 1;
        e.read += bytes;
        e.written += bytes;
    });
}

/// The calling thread's per-kernel counts of the dispatches of plans ([`Plan`]s, so the operators, the flow, the phase
/// fraction and the turbulence; not the Krylov solvers' and the multigrid cycle's own programs, which [`stats`](super::stats)
/// counts as dispatches only), by kernel name.
pub fn kernel_stats() -> Vec<(&'static str, KernelStat)> {
    KERNELS.with(|k| k.borrow().iter().map(|(n, s)| (*n, *s)).collect())
}

/// Set the calling thread's per-kernel counts to zero.
pub fn reset_kernel_stats() {
    KERNELS.with(|k| k.borrow_mut().clear());
}

fn chain<'a>(a: &[(Role, &'a wgpu::Buffer)], b: &[(Role, &'a wgpu::Buffer)]) -> Vec<(Role, &'a wgpu::Buffer)> {
    a.iter().chain(b.iter()).copied().collect()
}

/// One dispatch, ready to encode: pipeline, bind group, size, and its parameter buffers. Cheap to
/// clone (it holds handles).
#[derive(Clone)]
pub struct Op {
    pub kernel: &'static str,
    pipe: wgpu::ComputePipeline,
    bg: wgpu::BindGroup,
    groups: (u32, u32),
    sc: wgpu::Buffer,
    _params: wgpu::Buffer,
    ctx: Arc<GpuContext>,
    prec: Precision,
    /// The modelled bytes one dispatch reads and writes (see [`KernelStat`]).
    model: (u64, u64),
}

impl Op {
    /// The modelled bytes one dispatch of the op reads and writes (see [`KernelStat`]).
    pub fn modelled_bytes(&self) -> (u64, u64) {
        self.model
    }

    /// Write the real constants of the op (what [`FvDevice::op`] was given as `scalars`).
    pub fn set_scalars(&self, v: &[f64]) {
        self.ctx.write(&self.sc, 0, &pack(self.prec, v));
    }
}

/// One step of a plan.
#[derive(Clone)]
pub enum Step {
    Dispatch(Op),
    /// Zero a whole buffer.
    Clear(wgpu::Buffer),
    /// Copy the first `bytes` bytes of a buffer into another.
    Copy { src: wgpu::Buffer, dst: wgpu::Buffer, bytes: u64 },
}

/// A list of steps that runs in one submission, in order.
#[derive(Clone, Default)]
pub struct Plan {
    pub steps: Vec<Step>,
}

impl Plan {
    pub fn new() -> Plan {
        Plan::default()
    }

    pub fn push(&mut self, s: Step) {
        self.steps.push(s);
    }

    /// Append the steps of `other`.
    pub fn extend(&mut self, other: &Plan) {
        self.steps.extend(other.steps.iter().cloned());
    }

    /// The names of the dispatched kernels, in order.
    pub fn kernels(&self) -> Vec<&'static str> {
        self.steps.iter().filter_map(|s| if let Step::Dispatch(o) = s { Some(o.kernel) } else { None }).collect()
    }
}

/// The constants of the time term, which change from step to step.
#[derive(Clone)]
pub struct Ddt {
    op: Op,
}

impl Ddt {
    /// Set the time step, the scheme (BDF2 needs `have_old_old`: a second old level, otherwise the
    /// first step is Euler as on the CPU), the coefficient and whether the old-old level is there.
    pub fn set(&self, dt: f64, scheme: TimeScheme, coef: f64, have_old_old: bool) {
        let (c0, c1, c2) = ddt_coefficients(scheme, have_old_old);
        self.op.set_scalars(&[coef, dt, c0, c1, c2, have_old_old as u32 as f64]);
    }
}

/// Face arrays the matrix terms share: the faces' shares of the cells' rows.
pub(super) struct Scratch {
    pub fa: GpuArray,
    pub fb: GpuArray,
    pub fs: GpuArray,
}

/// The operators of one mesh in one precision, and the solver workspace of its matrices.
pub struct FvDevice {
    pub ctx: Arc<GpuContext>,
    pub prec: Precision,
    pub mesh: Arc<GpuMesh>,
    pub geom: Arc<GpuGeom>,
    pub kernels: Arc<FvKernels>,
    solver_kernels: Arc<Kernels>,
    /// The solvers' workspace, made by the first solve.
    pub work: Option<Work>,
    scratch: OnceLock<Scratch>,
    /// The mesh's owner and neighbour lists on the host, for the structure of the AMG hierarchy of
    /// a matrix that is on the device ([`DeviceMethod::PcgAmg`]); set by [`FvDevice::attach_topology`].
    topology: Option<Arc<HostTopology>>,
    pub(super) dummy: wgpu::Buffer,
    /// The most workgroups of one dispatch along one dimension (the device's limit; a smaller one
    /// makes grids of workgroups, for testing the indexing of meshes of over 16 M cells).
    pub max_groups: u32,
    /// Predict the first block of iterations of a solve from the iterations the last solve into the
    /// same array took (a solve in a time step or an outer iteration takes about as many as the one
    /// before), so that the host's one read-back after the first submission is usually all a solve
    /// costs; without it a block is 12 iterations (5 for the AMG's), and a solve that takes 2 leaves
    /// 10 guarded, do-nothing iterations behind it. The answers do not depend on it (the stop is
    /// exact on the device), only the number of read-backs and of wasted iterations.
    pub adaptive_block: bool,
    /// The iterations the last solve into each array took.
    history: HashMap<wgpu::Buffer, usize>,
    /// Workspaces besides [`FvDevice::work`] for solves that run side by side ([`FvDevice::solve_with`]).
    lanes: Vec<Work>,
    /// The fusions of the solvers' programs (see [`Fuse`]).
    fuse: Fuse,
    /// The least-squares gradient's matrices, made once from the geometry when the first gradient asks ([`Lsq`]); `None`
    /// inside when they do not fit a binding.
    lsq: OnceLock<Option<Lsq>>,
    /// Use the kept least-squares matrices (the weighted differences and the inverses of `k_ls_inv`) in the gradients, or make the cell's matrix again in every gradient (what
    /// the kernel `k_grad_ls` does: for tests and for timing the difference). On by default in 64-bit numbers, where the two
    /// agree to round-off (1e-14 of the gradient) and the CPU's answer to the tests' tolerances; off by default in 32-bit
    /// numbers, where the kept inverse rounds differently from the solve of the matrix, which moved the pressure of a
    /// boundary layer mesh at Courant numbers of 25 from 2.8e-3 to 3.5e-3 from the CPU's in `gpu_transient` (its tolerance is
    /// 3e-3): set it for 32-bit speed. Read when a plan (or a [`GpuTwoPhase`](super::GpuTwoPhase)) is made.
    pub lsq_kept: bool,
    /// The first face and the number of faces of every patch, from [`FvDevice::attach_topology`].
    patch_faces: Vec<(usize, usize)>,
    /// The cells whose sides lean over the walls ([`FvDevice::attach_leaning`]); None without any.
    pub(super) leaning: Option<super::leaning::GpuLeaning>,
    /// The cells beside the sharp edges of the walls ([`FvDevice::attach_edges`]); None without any.
    pub(super) edges: Option<super::edges::GpuEdges>,
}

/// The geometry of the least-squares gradient ([`grad::least_squares`](crate::grad::least_squares)) kept on the device: the
/// weighted difference vector `w d` of every face (three planes of faces) and the inverse of every cell's 3 x 3 matrix
/// `sum w d d^T` (six planes of cells: xx, xy, xz, yy, yz, zz), see `k_ls_inv` in fv.wgsl. They depend on the mesh and on
/// which patches are empty, not on the field.
struct Lsq {
    wd: GpuArray,
    inv: GpuArray,
}

/// One solve of [`FvDevice::solve_with`]: `a x = a.source` from the start vector in `x`.
pub struct SolveJob<'a> {
    pub a: &'a DeviceMatrix,
    pub x: &'a GpuArray,
    pub method: DeviceMethod,
    pub c: Controls,
}

/// Work of the caller queued in the submissions of the solves of [`FvDevice::solve_with`], so that
/// it costs no submission and no wait of its own.
#[derive(Default)]
pub struct SolveAround<'a> {
    /// Runs before the solves, in their first submission (the assembly of their matrices).
    pub before: Option<&'a Plan>,
    /// Runs after the solves in every submission, with their solutions in place at the time: it is
    /// run again after every block of iterations, so it must give the same result run again (a
    /// function of what the solves leave and of what it does not change), and only the last run counts.
    pub after: Option<&'a Plan>,
    /// Arrays copied after `after` into the staging buffers ([`GpuArray::staging`]) and read with
    /// the solves' last read-back.
    pub read: &'a [(&'a GpuArray, &'a wgpu::Buffer)],
}

impl FvDevice {
    /// The operators of `m` in precision `prec`, uploading the mesh and its geometry.
    pub fn new(ctx: &Arc<GpuContext>, m: &FvMesh, prec: Precision) -> Result<FvDevice, String> {
        let kernels = Arc::new(FvKernels::new(ctx, prec)?);
        let solver_kernels = Arc::new(Kernels::new(ctx, prec)?);
        let mesh = Arc::new(GpuMesh::upload(ctx, m)?);
        let geom = Arc::new(GpuGeom::upload(ctx, m, prec)?);
        let mut dev = Self::from_parts(ctx, kernels, solver_kernels, mesh, geom)?;
        dev.attach_topology(m);
        Ok(dev)
    }

    /// Keep a host copy of the mesh's owner and neighbour lists: the AMG preconditioner of a matrix
    /// on the device ([`DeviceMethod::PcgAmg`]) builds the structure of its hierarchy from them.
    /// [`FvDevice::new`] and [`with_fv`](super::with_fv) do it.
    pub fn attach_topology(&mut self, m: &FvMesh) {
        self.topology = Some(Arc::new(HostTopology::of(m)));
        self.patch_faces = m.mesh.patches().iter().map(|p| (p.start, p.len)).collect();
    }

    /// Drop the host's copy of the mesh topology: an AMG solve then reads the lists back from the
    /// device the first time it needs them (for tests; the copy saves that one read-back).
    pub fn detach_topology(&mut self) {
        self.topology = None;
    }

    /// The operators from parts that may be shared (see [`with_fv`](super::with_fv)).
    pub fn from_parts(ctx: &Arc<GpuContext>, kernels: Arc<FvKernels>, solver_kernels: Arc<Kernels>, mesh: Arc<GpuMesh>, geom: Arc<GpuGeom>) -> Result<FvDevice, String> {
        if kernels.prec != geom.prec || solver_kernels.prec != geom.prec {
            return Err("the kernels and the geometry are in different precisions".into());
        }
        if mesh.n_cells != geom.n_cells || mesh.n_faces != geom.n_faces || mesh.n_internal != geom.n_internal {
            return Err("the mesh topology and the geometry belong to different meshes".into());
        }
        let prec = geom.prec;
        Ok(FvDevice {
            ctx: ctx.clone(),
            prec: geom.prec,
            mesh,
            geom,
            kernels,
            solver_kernels,
            work: None,
            scratch: OnceLock::new(),
            topology: None,
            dummy: ctx.storage("dummy", 64),
            max_groups: ctx.limits.max_compute_workgroups_per_dimension,
            adaptive_block: true,
            history: HashMap::new(),
            lanes: Vec::new(),
            fuse: Fuse::default(),
            lsq: OnceLock::new(),
            lsq_kept: prec == Precision::F64,
            patch_faces: Vec::new(),
            leaning: None,
            edges: None,
        })
    }

    /// Whether the mesh has periodic faces (translational pairs: see [`GpuGeom`](super::GpuGeom)). The single-phase solver's
    /// operators handle them; the free-surface modules (alpha's compressive flux, level gravity) compare cell centres and
    /// heights across a face without the period and refuse such a mesh.
    pub fn has_periodic_faces(&self) -> bool {
        self.geom.n_coupled > 0
    }

    pub fn n_cells(&self) -> usize {
        self.geom.n_cells
    }
    pub fn n_faces(&self) -> usize {
        self.geom.n_faces
    }
    pub fn n_internal(&self) -> usize {
        self.geom.n_internal
    }
    pub fn n_boundary(&self) -> usize {
        self.geom.n_faces - self.geom.n_internal
    }

    // ---- arrays, fields, matrices ---------------------------------------------------------------

    /// A zeroed scalar array over the cells.
    pub fn cell_scalar(&self, label: &str) -> Result<GpuArray, String> {
        GpuArray::new(&self.ctx, self.prec, label, self.n_cells(), 1)
    }
    /// A zeroed vector array over the cells.
    pub fn cell_vector(&self, label: &str) -> Result<GpuArray, String> {
        GpuArray::new(&self.ctx, self.prec, label, self.n_cells(), 3)
    }
    /// A zeroed scalar array over all faces (fluxes, face coefficients, face values).
    pub fn face_scalar(&self, label: &str) -> Result<GpuArray, String> {
        GpuArray::new(&self.ctx, self.prec, label, self.n_faces(), 1)
    }
    /// A zeroed vector array over all faces.
    pub fn face_vector(&self, label: &str) -> Result<GpuArray, String> {
        GpuArray::new(&self.ctx, self.prec, label, self.n_faces(), 3)
    }

    /// A zeroed matrix.
    pub fn matrix(&self) -> Result<DeviceMatrix, String> {
        DeviceMatrix::new(&self.ctx, self.prec, self.n_cells(), self.n_internal())
    }

    /// A uniform field with `default` on the patches, as [`ScalarField::uniform`]: `Empty` patches
    /// are always `Bc::Empty` and symmetry patches zero gradient.
    pub fn field_uniform(&self, name: &str, value: f64, default: Bc) -> Result<GpuField, String> {
        let bcs = self
            .geom
            .patches
            .iter()
            .map(|(_, kind)| match kind {
                PatchKind::Empty => Bc::Empty,
                PatchKind::Symmetry => Bc::ZeroGradient,
                _ => default.clone(),
            })
            .collect();
        let f = GpuField::new(&self.ctx, self.prec, name, self.n_cells(), self.n_boundary(), bcs)?;
        f.cells.upload(&vec![value; self.n_cells()])?;
        f.boundary.upload(&vec![value; self.n_boundary()])?;
        Ok(f)
    }

    /// A device copy of `f`: cell and boundary values, conditions and old levels.
    pub fn field_from(&self, f: &ScalarField) -> Result<GpuField, String> {
        if f.bcs.len() != self.geom.n_patches {
            return Err(format!("the field has conditions for {} patches, the mesh has {}", f.bcs.len(), self.geom.n_patches));
        }
        let mut g = GpuField::new(&self.ctx, self.prec, &f.name, self.n_cells(), self.n_boundary(), f.bcs.clone())?;
        g.load(f)?;
        Ok(g)
    }

    /// The faces' scratch arrays of the matrix terms, made on first use.
    pub(super) fn scratch(&self) -> Result<&Scratch, String> {
        if let Some(s) = self.scratch.get() {
            return Ok(s);
        }
        let s = Scratch { fa: self.face_scalar("share-a")?, fb: self.face_scalar("share-b")?, fs: self.face_scalar("share-source")? };
        Ok(self.scratch.get_or_init(|| s))
    }

    // ---- ops and plans --------------------------------------------------------------------------

    fn geo(&self, r: Role) -> &wgpu::Buffer {
        match r {
            Own => &self.mesh.owner,
            Nbr => &self.mesh.neighbour,
            Cst => &self.mesh.cell_start,
            Cfc => &self.mesh.cell_faces,
            Fpat => &self.geom.fpat,
            Vol => &self.geom.vol,
            Cc => &self.geom.cc,
            Sf => &self.geom.sf,
            Fc => &self.geom.fc,
            Fcn => self.geom.fcn_buffer(),
            Dlt => &self.geom.dlt,
            Wt => &self.geom.wt,
            Mrk => &self.geom.marks,
            Acr => self.geom.layers.as_ref().unwrap_or(&self.dummy),
            Wpl => self.geom.warped.as_ref().map_or(&self.dummy, |w| &w.place),
            Wsk => self.geom.warped.as_ref().map_or(&self.dummy, |w| &w.aside),
            _ => panic!("{r:?} is not a geometry role"),
        }
    }

    /// An op of the entry point `kernel` over `threads` threads: it binds the geometry roles `geo`
    /// and the arrays `io`, and (when `scalars` is not empty) the real constants `scalars`;
    /// `ints` are the integers `i0 ..` of the parameter block.
    #[allow(clippy::too_many_arguments)]
    pub fn op(&self, kernel: &'static str, geo: &[Role], io: &[(Role, &wgpu::Buffer)], scalars: &[f64], ints: &[u32], threads: usize) -> Result<Op, String> {
        let mut roles: Vec<Role> = geo.iter().copied().chain(io.iter().map(|(r, _)| *r)).collect();
        if !scalars.is_empty() {
            roles.push(Sc);
        }
        let (bgl, pipe) = self.kernels.pipe(kernel, &roles)?;
        let mut p = P { n: threads as u32, nc: self.n_cells() as u32, nf: self.n_faces() as u32, ni: self.n_internal() as u32, i: [0; 12] };
        p.i[..ints.len()].copy_from_slice(ints);
        let params = self.ctx.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(kernel), contents: bytemuck::cast_slice(&p.words()), usage: wgpu::BufferUsages::UNIFORM });
        let mut sc_data = scalars.to_vec();
        sc_data.resize(8.max(scalars.len()), 0.0);
        let sc = self.ctx.storage_from("op-scalars", &pack(self.prec, &sc_data));
        let mut entries: Vec<wgpu::BindGroupEntry> = Vec::with_capacity(roles.len() + 1);
        for r in geo {
            match r.planes() {
                // a face vector: one window for each plane
                Some([r1, r2]) => {
                    let [w0, w1, w2] = self.geom.plane_windows(self.geo(*r));
                    for (role, w) in [(*r, w0), (r1, w1), (r2, w2)] {
                        entries.push(wgpu::BindGroupEntry { binding: role.binding(), resource: wgpu::BindingResource::Buffer(w) });
                    }
                }
                None => entries.push(wgpu::BindGroupEntry { binding: r.binding(), resource: self.geo(*r).as_entire_binding() }),
            }
        }
        for (r, b) in io {
            entries.push(wgpu::BindGroupEntry { binding: r.binding(), resource: b.as_entire_binding() });
        }
        if !scalars.is_empty() {
            entries.push(wgpu::BindGroupEntry { binding: Sc.binding(), resource: sc.as_entire_binding() });
        }
        entries.push(wgpu::BindGroupEntry { binding: super::fvk::PARAMS_BINDING, resource: params.as_entire_binding() });
        let bg = self.ctx.device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some(kernel), layout: &bgl, entries: &entries });
        let model = self.traffic(geo, io, threads);
        Ok(Op { kernel, pipe, bg, groups: dispatch_dims(self.max_groups, threads), sc, _params: params, ctx: self.ctx.clone(), prec: self.prec, model })
    }

    /// The model of the bytes one dispatch moves (see [`KernelStat`]): each array it binds once; a face array (a multiple of
    /// the number of faces) in a kernel over the boundary faces or over the inner faces only for that share of it, a cell
    /// array in a kernel over the boundary faces for at most that many cells; the face arrays a gather over the cells'
    /// faces reads (the topology, the geometry and the face values) twice, once from each side of an inner face.
    fn traffic(&self, geo: &[Role], io: &[(Role, &wgpu::Buffer)], threads: usize) -> (u64, u64) {
        let (nc, nf, ni, nb) = (self.n_cells() as u64, self.n_faces() as u64, self.n_internal() as u64, self.n_boundary() as u64);
        let t = threads as u64;
        let gather = geo.contains(&Cfc);
        let (mut read, mut written) = (0.0f64, 0.0f64);
        let all = geo.iter().map(|r| (*r, self.geo(*r))).chain(io.iter().map(|(r, b)| (*r, *b)));
        for (r, b) in all {
            let elem = if r.is_index() { 4 } else { self.prec.bytes() as u64 };
            // a face vector's buffer is padded between its planes: count the planes' numbers
            let size = if r.planes().is_some() { 3 * nf * elem } else { b.size() };
            if size <= 64 {
                continue;
            }
            let items = size / elem;
            let face_sized = nf > 0 && items >= nf && items % nf == 0 && items / nf <= 3;
            let cell_sized = nc > 0 && items >= nc && items % nc == 0 && items / nc <= 3;
            let mut share = 1.0;
            if t == nb && nb < nf && face_sized {
                share = nb as f64 / nf as f64;
            } else if t == nb && nb < nc && cell_sized && !face_sized {
                share = nb as f64 / nc as f64;
            } else if t == ni && ni < nf && face_sized {
                share = ni as f64 / nf as f64;
            } else if t > 1 && t < nc && t != nb && t != ni && t != nf && items != t {
                // a kernel over a list of cells: its share of every array that is not the list
                share = t as f64 / nc as f64;
            }
            let mut bytes = size as f64 * share;
            if gather && t == nc && !r.writable() && (face_sized || items == ni) {
                bytes *= 2.0;
            }
            if r.writable() {
                written += bytes;
            } else {
                read += bytes;
            }
        }
        (read as u64, written as u64)
    }

    fn push(&self, plan: &mut Plan, op: Result<Op, String>) -> Result<(), String> {
        plan.push(Step::Dispatch(op?));
        Ok(())
    }

    /// Encode `steps`: runs of dispatches in one compute pass each, copies and clears between.
    pub fn encode(&self, enc: &mut wgpu::CommandEncoder, steps: &[Step]) {
        encode_steps(&self.ctx, enc, steps);
    }

    /// Submit `plan` (one command buffer); does not wait.
    pub fn run(&self, plan: &Plan) {
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv-plan") });
        self.encode(&mut enc, &plan.steps);
        self.ctx.submit(enc);
    }

    /// Wait for everything submitted.
    pub fn wait(&self) {
        self.ctx.wait();
    }

    /// Build a plan with `f`, run it and wait. A device error (validation, out of memory) is returned.
    pub fn exec(&self, f: impl FnOnce(&mut Plan) -> Result<(), String>) -> Result<(), String> {
        self.ctx.guarded(|| {
            let mut plan = Plan::new();
            f(&mut plan)?;
            self.run(&plan);
            self.wait();
            Ok(())
        })
    }

    /// The time of each step of `plan` in seconds: every step is run `reps` times in one submission
    /// (after one run to warm up) and the wall time is divided by `reps`, so the cost of a submission
    /// and of the wait is spread out. The matrix terms add to what they find, so timing them
    /// repeatedly changes the matrix: use it for timing, not for results.
    pub fn time_steps(&self, plan: &Plan, reps: usize) -> Vec<(String, f64)> {
        let reps = reps.max(1);
        plan.steps
            .iter()
            .map(|s| {
                let name = match s {
                    Step::Dispatch(o) => o.kernel.to_string(),
                    Step::Clear(_) => "clear".to_string(),
                    Step::Copy { .. } => COPY_NAME.to_string(),
                };
                let once = std::slice::from_ref(s);
                let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv-warm") });
                self.encode(&mut enc, once);
                self.ctx.submit(enc);
                self.wait();
                let many: Vec<Step> = vec![s.clone(); reps];
                let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv-time") });
                self.encode(&mut enc, &many);
                let t = std::time::Instant::now();
                self.ctx.submit(enc);
                self.wait();
                (name, t.elapsed().as_secs_f64() / reps as f64)
            })
            .collect()
    }

    fn expect(&self, what: &str, a: &GpuArray, len: usize, comps: usize) -> Result<(), String> {
        if a.len != len || a.comps != comps || a.prec != self.prec {
            return Err(format!("{what}: expected {len} items of {comps} numbers in {:?}, got {} of {} in {:?}", self.prec, a.len, a.comps, a.prec));
        }
        Ok(())
    }

    fn expect_field(&self, f: &GpuField) -> Result<(), String> {
        self.expect(&format!("field {} cells", f.name), &f.cells, self.n_cells(), 1)?;
        self.expect(&format!("field {} boundary", f.name), &f.boundary, self.n_boundary(), 1)?;
        if f.bcs.len() != self.geom.n_patches {
            return Err(format!("field {} has conditions for {} patches, the mesh has {}", f.name, f.bcs.len(), self.geom.n_patches));
        }
        Ok(())
    }

    // ---- fill, copy, matrix ---------------------------------------------------------------------

    /// Set every number of `a` to `value`.
    pub fn fill(&self, plan: &mut Plan, a: &GpuArray, value: f64) -> Result<(), String> {
        self.push(plan, self.op("k_fill", &[], &[(Oa, &a.buf)], &[value], &[], a.len * a.comps))
    }

    /// Copy `src` into `dst` (same size).
    pub fn copy(&self, plan: &mut Plan, src: &GpuArray, dst: &GpuArray) -> Result<(), String> {
        if src.len != dst.len || src.comps != dst.comps || src.prec != dst.prec {
            return Err("copy: the arrays differ in size or precision".into());
        }
        plan.push(Step::Copy { src: src.buf.clone(), dst: dst.buf.clone(), bytes: src.bytes() });
        Ok(())
    }

    /// Zero a matrix (diagonal, both triangles and the source).
    pub fn zero_matrix(&self, plan: &mut Plan, a: &DeviceMatrix) {
        // a compute kernel per array: `clear_buffer` is slow on some D3D12-backed drivers
        let n = [self.n_cells(), self.n_internal(), self.n_internal(), self.n_cells()];
        for (b, n) in [&a.diag, &a.upper, &a.lower, &a.source].into_iter().zip(n) {
            if n == 0 {
                continue;
            }
            match self.op("k_zero", &[], &[(Oa, &b.buf)], &[], &[], n) {
                Ok(op) => plan.push(Step::Dispatch(op)),
                Err(_) => plan.push(Step::Clear(b.buf.clone())),
            }
        }
    }

    /// Start the next time level: the old level becomes the old-old level and the cell values the
    /// old level (as [`ScalarField::store_old`]). Submits at once; the flags of `f` are updated.
    pub fn store_old(&self, f: &mut GpuField) -> Result<(), String> {
        let mut plan = Plan::new();
        self.store_old_plan(&mut plan, f)?;
        self.run(&plan);
        Ok(())
    }

    /// [`FvDevice::store_old`] as steps of a plan, to share a submission with other work (the start of
    /// a time step shifts the levels of several fields at once). The flags of `f` are updated now, as
    /// the plan will have it by the time it has run: the old-old level is there if there was an old
    /// level, as on the host (`ScalarField::store_old` takes the old level, which may be none).
    pub fn store_old_plan(&self, plan: &mut Plan, f: &mut GpuField) -> Result<(), String> {
        if f.has_old {
            self.copy(plan, &f.old, &f.old_old)?;
        }
        f.has_old_old = f.has_old;
        self.copy(plan, &f.cells, &f.old)?;
        f.has_old = true;
        Ok(())
    }

    // ---- gradients --------------------------------------------------------------------------------

    /// The kept least-squares geometry ([`Lsq`]) when it can serve `phi`: made on the first call (two dispatches and a wait),
    /// `None` when [`FvDevice::lsq_kept`] is off, when the field has other empty patches than the mesh (the matrix of a
    /// cell depends on which of its patches are empty, and the kept one is the mesh's) or when the arrays do not fit.
    fn lsq_for(&self, phi: &GpuField) -> Option<&Lsq> {
        if !self.lsq_kept || !self.empty_as_the_mesh(phi) {
            return None;
        }
        if let Some(l) = self.lsq.get() {
            return l.as_ref();
        }
        let made = self.make_lsq().ok();
        self.lsq.get_or_init(|| made).as_ref()
    }

    /// The weighted difference vectors of the faces, w d with w = 1/(d·d) (3 planes of the faces), as [`Lsq`] keeps them.
    pub(super) fn weighted_differences(&self) -> Result<&GpuArray, String> {
        self.always_lsq().map(|l| &l.wd)
    }

    /// The inverses of the cells' least-squares matrices (6 planes of the cells), as [`Lsq`] keeps them.
    pub(super) fn inverse_matrices(&self) -> Result<&GpuArray, String> {
        self.always_lsq().map(|l| &l.inv)
    }

    /// [`Lsq`] whether [`FvDevice::lsq_kept`] is on or not.
    fn always_lsq(&self) -> Result<&Lsq, String> {
        let kept = self.lsq.get_or_init(|| self.make_lsq().ok());
        kept.as_ref().ok_or_else(|| format!("the least-squares matrices of this mesh do not fit a buffer of {}", self.ctx.adapter_name))
    }

    /// Whether `phi` is empty on the mesh's empty patches and on no other.
    fn empty_as_the_mesh(&self, phi: &GpuField) -> bool {
        phi.bcs.len() == self.geom.patches.len() && phi.bcs.iter().zip(&self.geom.patches).all(|(b, (_, kind))| (*b == Bc::Empty) == (*kind == PatchKind::Empty))
    }

    /// Append the gradient `out` of `phi` in the cells of crushed stacks ([`FvMesh::crushed`]), made from what stands on
    /// their faces, after the least-squares gradient of all cells. (A field with other empty patches than the mesh keeps
    /// that one: its gradient has other faces than the list.)
    fn gradient_by_faces(&self, plan: &mut Plan, phi: &GpuField, out: &GpuArray) -> Result<(), String> {
        let Some(l) = self.geom.by_faces.as_ref().filter(|_| self.empty_as_the_mesh(phi)) else { return Ok(()) };
        let buffers = [(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ig, &l.buf), (Oa, &out.buf)];
        self.push(plan, self.op("k_grad_by_faces", &[Own, Nbr, Cst, Cfc], &buffers, &[], &[l.stride as u32, 0], l.len))
    }

    fn make_lsq(&self) -> Result<Lsq, String> {
        let (nc, nf) = (self.n_cells(), self.n_faces());
        let l = Lsq { wd: GpuArray::new(&self.ctx, self.prec, "ls-weighted-differences", nf, 3)?, inv: GpuArray::new(&self.ctx, self.prec, "ls-inverse", nc, 6)? };
        self.fill_lsq(&l)?;
        Ok(l)
    }

    /// Make the kept arrays from the geometry on the device (two dispatches and a wait), into the buffers they have, so that
    /// the plans that bind them stay valid.
    fn fill_lsq(&self, l: &Lsq) -> Result<(), String> {
        let (nc, nf) = (self.n_cells(), self.n_faces());
        // the conditions of the mesh: only which patches are empty matters to the matrix
        let table: Vec<f64> = self.geom.patches.iter().flat_map(|(_, kind)| [if *kind == PatchKind::Empty { 3.0 } else { 1.0 }, 0.0]).collect();
        let conditions = self.ctx.storage_from("ls-conditions", &pack(self.prec, &table));
        let mut plan = Plan::new();
        self.push(&mut plan, self.op("k_ls_wd", &[Dlt], &[(Oa, &l.wd.buf)], &[], &[], nf))?;
        self.push(&mut plan, self.op("k_ls_inv", &[Cst, Cfc, Fpat, Sf, Dlt], &[(Ia, &l.wd.buf), (Ic, &conditions), (Oa, &l.inv.buf)], &[], &[], nc))?;
        self.run(&plan);
        self.wait();
        Ok(())
    }

    /// Make what the device keeps of the mesh's geometry again, for a mesh whose geometry buffers have changed (a moving
    /// mesh): the least-squares matrices, in place, so that plans made before stay valid. Nothing to do (and no
    /// dispatch) while no gradient has asked for them yet. (The lists of crushed stacks stay as they were uploaded.)
    pub fn refresh_geometry(&self) -> Result<(), String> {
        match self.lsq.get() {
            Some(Some(l)) => self.fill_lsq(l),
            _ => Ok(()),
        }
    }

    /// The weighted least-squares gradient of `phi` into the cell vector `out`
    /// ([`grad::least_squares`](crate::grad::least_squares)). The matrix of every cell's fit is made once for the mesh
    /// and kept inverted ([`FvDevice::lsq_kept`]): a gradient is then three multiply-adds a face; the answer is the
    /// CPU's to round-off either way.
    pub fn grad_least_squares(&self, plan: &mut Plan, phi: &GpuField, out: &GpuArray) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("gradient", out, self.n_cells(), 3)?;
        let op = match self.lsq_for(phi) {
            Some(l) => self.op(
                "k_grad_lsi",
                &[Own, Nbr, Cst, Cfc, Fpat],
                &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, &l.wd.buf), (Ie, &l.inv.buf), (Oa, &out.buf)],
                &[],
                &[],
                self.n_cells(),
            ),
            None => self.op(
                "k_grad_ls",
                &[Own, Nbr, Cst, Cfc, Fpat, Sf, Dlt],
                &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Oa, &out.buf)],
                &[],
                &[],
                self.n_cells(),
            ),
        };
        self.push(plan, op)?;
        self.gradient_by_faces(plan, phi, out)
    }

    /// The least-squares gradient of `phi` again after [`FvDevice::update_boundary`] with that gradient has changed the
    /// boundary values the gradient `out` was made with: only the cells with a boundary face can differ, so only they are
    /// made again (the other cells' gradients stay as they are, which is what making them again would give). Call it
    /// where the full gradient would follow `grad_least_squares(phi, out)` and `update_boundary(phi, Some(out))`; with
    /// the kept least-squares geometry unavailable, or without the host's copy of the mesh topology, it is the full
    /// gradient. A mesh with no boundary cell that has a non-empty boundary face costs no dispatch.
    pub fn grad_least_squares_again(&self, plan: &mut Plan, phi: &GpuField, out: &GpuArray) -> Result<(), String> {
        let (Some(_), Some(topo)) = (self.lsq_for(phi), self.topology.as_ref()) else {
            return self.grad_least_squares(plan, phi, out);
        };
        // a whole number is exact in a 32-bit real up to 2^24
        if self.prec == Precision::F32 && self.n_cells() >= 1 << 24 {
            return self.grad_least_squares(plan, phi, out);
        }
        // the cells with a boundary face on a patch that is not empty, whatever the conditions of the patch are now
        // (a plan outlives a change of them)
        let mut cells: Vec<usize> = Vec::new();
        for ((start, len), (_, kind)) in self.patch_faces.iter().zip(&self.geom.patches) {
            if *kind != PatchKind::Empty {
                cells.extend((*start..*start + *len).map(|f| topo.own[f]));
            }
        }
        cells.sort_unstable();
        cells.dedup();
        if cells.is_empty() {
            return Ok(());
        }
        let list = self.ctx.storage_from("ls-boundary-cells", &pack(self.prec, &cells.iter().map(|&c| c as f64).collect::<Vec<_>>()));
        self.grad_least_squares_in(plan, phi, &list, cells.len(), out).map(|_| ())
    }

    /// The least-squares gradient of `phi` in the `n` cells of `list` only (whole numbers in reals); the rest of `out` stays as it is.
    /// False, and nothing done, without the kept least-squares geometry.
    pub(super) fn grad_least_squares_in(&self, plan: &mut Plan, phi: &GpuField, list: &wgpu::Buffer, n: usize, out: &GpuArray) -> Result<bool, String> {
        let Some(l) = self.lsq_for(phi) else { return Ok(false) };
        self.expect_field(phi)?;
        self.expect("gradient", out, self.n_cells(), 3)?;
        let op = self.op(
            "k_grad_lsl",
            &[Own, Nbr, Cst, Cfc, Fpat],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, &l.wd.buf), (Ie, &l.inv.buf), (Ig, list), (Oa, &out.buf)],
            &[],
            &[],
            n,
        );
        self.push(plan, op)?;
        self.gradient_by_faces(plan, phi, out)?;
        Ok(true)
    }

    /// The Green-Gauss gradient of `phi` ([`grad::green_gauss`](crate::grad::green_gauss)).
    pub fn grad_green_gauss(&self, plan: &mut Plan, phi: &GpuField, out: &GpuArray) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("gradient", out, self.n_cells(), 3)?;
        let op = self.op(
            "k_grad_gg",
            &[Own, Nbr, Cst, Cfc, Fpat, Vol, Sf, Wt],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Oa, &out.buf)],
            &[],
            &[],
            self.n_cells(),
        );
        self.push(plan, op)
    }

    /// The Barth-Jespersen limited gradient `out` of the gradient `g` of `phi`, on any mesh
    /// ([`grad::barth_jespersen`](crate::grad::barth_jespersen)).
    pub fn barth_jespersen(&self, plan: &mut Plan, phi: &GpuField, g: &GpuArray, out: &GpuArray) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("gradient", g, self.n_cells(), 3)?;
        self.expect("limited gradient", out, self.n_cells(), 3)?;
        let op = self.op(
            "k_bj",
            &[Own, Nbr, Cst, Cfc, Cc, Fc, Fcn],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ie, &g.buf), (Oa, &out.buf)],
            &[],
            &[],
            self.n_cells(),
        );
        self.push(plan, op)
    }

    /// [`grad::cell_limited`](crate::grad::cell_limited): the limited gradient on a poor mesh
    /// ([`FvMesh::poor`]), the gradient itself on a good one.
    pub fn cell_limited(&self, plan: &mut Plan, phi: &GpuField, g: &GpuArray, out: &GpuArray) -> Result<(), String> {
        if self.geom.poor {
            self.barth_jespersen(plan, phi, g, out)
        } else {
            self.copy(plan, g, out)
        }
    }

    /// [`grad::for_convection`](crate::grad::for_convection): the gradient `g` of `phi` as convection with `scheme` takes it.
    /// It is [`FvDevice::cell_limited`], for a `scheme` that carries a cell's value to its faces the limited one in the cells
    /// that overreach too, and in the thin cells of layers that bend a slope of their own.
    pub fn for_convection(&self, plan: &mut Plan, phi: &GpuField, g: &GpuArray, scheme: Convection, out: &GpuArray) -> Result<(), String> {
        if self.geom.poor {
            return self.limited_for_convection(plan, phi, g, out);
        }
        if self.geom.has(mark::OVERREACHES) && crate::grad::extrapolates(scheme) {
            self.limit_marked(plan, phi, g, [mark::OVERREACHES | mark::LAYER, mark::OVERREACHES], out)?;
        } else {
            self.copy(plan, g, out)?;
        }
        self.layer_slopes(plan, phi, out)
    }

    /// [`grad::limited_for_convection`](crate::grad::limited_for_convection): [`FvDevice::for_convection`] with the gradient limited in every
    /// cell, but the thin ones of layers that bend.
    pub fn limited_for_convection(&self, plan: &mut Plan, phi: &GpuField, g: &GpuArray, out: &GpuArray) -> Result<(), String> {
        if self.geom.layers.is_none() {
            return self.barth_jespersen(plan, phi, g, out);
        }
        self.limit_marked(plan, phi, g, [mark::LAYER, 0], out)?;
        self.layer_slopes(plan, phi, out)
    }

    /// [`grad::unlimited_for_convection`](crate::grad::unlimited_for_convection): [`FvDevice::for_convection`] without a limiter anywhere. On a
    /// mesh without layers that bend that is `g` itself: then `out` is left as it is, and the answer is false.
    pub fn unlimited_for_convection(&self, plan: &mut Plan, phi: &GpuField, g: &GpuArray, out: &GpuArray) -> Result<bool, String> {
        if self.geom.layers.is_none() {
            return Ok(false);
        }
        self.copy(plan, g, out)?;
        self.layer_slopes(plan, phi, out)?;
        Ok(true)
    }

    /// `periodic::slopes_to_faces` of the processor: the gradient `g` of a component `phi` of the velocity as it takes it to the faces, with `hold` a part of
    /// it in cells that overreach beside a much thinner one, and in the thin cells of layers that bend a slope of its own. In `out`, or `g` itself where there are no
    /// such cells.
    pub(super) fn to_faces<'a>(&self, plan: &mut Plan, phi: &GpuField, g: &'a GpuArray, hold: bool, out: &'a GpuArray) -> Result<&'a GpuArray, String> {
        if let Some(kept) = self.geom.kept_slopes.as_ref().filter(|_| hold) {
            self.push(plan, self.op("k_kept_slopes", &[], &[(Ia, kept), (Ie, &g.buf), (Oa, &out.buf)], &[], &[], self.n_cells()))?;
        } else if self.geom.layers.is_none() {
            return Ok(g);
        } else {
            self.copy(plan, g, out)?;
        }
        self.layer_slopes(plan, phi, out)?;
        Ok(out)
    }

    /// The gradient `g` of `phi` as the convection of a turbulence model's field takes it (`grad::unlimited_for_convection` of the processor): `g` itself, or
    /// on a mesh with layers that bend `spare`, an array of [`FvDevice::spare_slopes`], with those of their thin cells put in.
    pub(super) fn along_layers<'a>(&self, plan: &mut Plan, phi: &GpuField, g: &'a GpuArray, spare: &'a Option<GpuArray>) -> Result<&'a GpuArray, String> {
        match spare {
            Some(out) if self.unlimited_for_convection(plan, phi, g, out)? => Ok(out),
            _ => Ok(g),
        }
    }

    /// The array that [`FvDevice::along_layers`] needs on this mesh, if any.
    pub(super) fn spare_slopes(&self) -> Result<Option<GpuArray>, String> {
        self.geom.layers.as_ref().map(|_| self.cell_vector("slopes-in-layers")).transpose()
    }

    /// The gradient `g`, limited in the cells whose marks ([`mark`]) under the mask `which[0]` are `which[1]`.
    fn limit_marked(&self, plan: &mut Plan, phi: &GpuField, g: &GpuArray, which: [u32; 2], out: &GpuArray) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("gradient", g, self.n_cells(), 3)?;
        self.expect("limited gradient", out, self.n_cells(), 3)?;
        let io = [(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ie, &g.buf), (Oa, &out.buf)];
        self.push(plan, self.op("k_bj_marked", &[Own, Nbr, Cst, Cfc, Cc, Fc, Fcn, Mrk], &io, &[], &which, self.n_cells()))
    }

    /// Put the slopes of the thin cells of layers that bend in `out`, which has the least-squares gradient of `phi` there
    /// (`grad::layers`). Nothing on a mesh without such layers.
    fn layer_slopes(&self, plan: &mut Plan, phi: &GpuField, out: &GpuArray) -> Result<(), String> {
        if self.geom.layers.is_none() {
            return Ok(());
        }
        let io = [(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Oa, &out.buf)];
        self.push(plan, self.op("k_layer_slope", &[Own, Nbr, Cst, Cfc, Fpat, Vol, Sf, Wt, Acr], &io, &[], &[], self.n_cells()))
    }

    // ---- faces ------------------------------------------------------------------------------------

    /// Linear interpolation of the cell values `v` to all faces; a boundary face takes the owner's
    /// value ([`ops::interpolate`](crate::ops::interpolate)).
    pub fn interpolate(&self, plan: &mut Plan, v: &GpuArray, out: &GpuArray) -> Result<(), String> {
        self.expect("cell values", v, self.n_cells(), 1)?;
        self.expect("face values", out, self.n_faces(), 1)?;
        let op = self.op("k_interp", &[Own, Nbr, Wt], &[(Ia, &v.buf), (Ib, &self.dummy), (Oa, &out.buf)], &[], &[0], self.n_faces());
        self.push(plan, op)
    }

    /// [`FvDevice::interpolate`] with each cell counting by its share of the way (`simple::coefficient::mean_by_way`).
    pub(crate) fn mean_by_way(&self, plan: &mut Plan, v: &GpuArray, out: &GpuArray) -> Result<(), String> {
        self.expect("cell values", v, self.n_cells(), 1)?;
        self.expect("face values", out, self.n_faces(), 1)?;
        let op = self.op("k_interp", &[Own, Nbr, Wt], &[(Ia, &v.buf), (Ib, &self.dummy), (Oa, &out.buf)], &[], &[0, 1], self.n_faces());
        self.push(plan, op)
    }

    /// The face values of a field: interpolated on inner faces, the boundary values on boundary
    /// faces ([`ScalarField::face_value`]).
    pub fn interpolate_field(&self, plan: &mut Plan, phi: &GpuField, out: &GpuArray) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("face values", out, self.n_faces(), 1)?;
        let op = self.op("k_interp", &[Own, Nbr, Wt], &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Oa, &out.buf)], &[], &[1], self.n_faces());
        self.push(plan, op)
    }

    /// Volume fluxes `S_f . u` from the velocity `u` given on the faces (3 numbers per face)
    /// ([`ops::flux_of`](crate::ops::flux_of)).
    pub fn flux_of_faces(&self, plan: &mut Plan, u: &GpuArray, out: &GpuArray) -> Result<(), String> {
        self.expect("face velocity", u, self.n_faces(), 3)?;
        self.expect("flux", out, self.n_faces(), 1)?;
        let op = self.op("k_flux_faces", &[Sf], &[(Ia, &u.buf), (Oa, &out.buf)], &[], &[], self.n_faces());
        self.push(plan, op)
    }

    /// [`FvDevice::flux_of_faces`] with the face velocity as three arrays of one number a face (its components), so that no
    /// array is longer than the faces: what a big mesh needs under a small binding limit.
    pub fn flux_of_face_planes(&self, plan: &mut Plan, u: [&GpuArray; 3], out: &GpuArray) -> Result<(), String> {
        for c in u {
            self.expect("face velocity component", c, self.n_faces(), 1)?;
        }
        self.expect("flux", out, self.n_faces(), 1)?;
        let op = self.op("k_flux_face_planes", &[Sf], &[(Ia, &u[0].buf), (Ib, &u[1].buf), (Ic, &u[2].buf), (Oa, &out.buf)], &[], &[], self.n_faces());
        self.push(plan, op)
    }

    /// Volume fluxes from the cell velocity `u`, linearly interpolated to the faces (a boundary
    /// face takes the owner's velocity).
    pub fn flux_of_cells(&self, plan: &mut Plan, u: &GpuArray, out: &GpuArray) -> Result<(), String> {
        self.expect("cell velocity", u, self.n_cells(), 3)?;
        self.expect("flux", out, self.n_faces(), 1)?;
        let op = self.op("k_flux_cells", &[Own, Nbr, Wt, Sf], &[(Ia, &u.buf), (Oa, &out.buf)], &[], &[], self.n_faces());
        self.push(plan, op)
    }

    /// Volume fluxes of the uniform velocity `u`.
    pub fn flux_of_uniform(&self, plan: &mut Plan, u: [f64; 3], out: &GpuArray) -> Result<(), String> {
        self.expect("flux", out, self.n_faces(), 1)?;
        let op = self.op("k_flux_const", &[Sf], &[(Oa, &out.buf)], &u, &[], self.n_faces());
        self.push(plan, op)
    }

    /// Net outflow of the face flux from every cell ([`ops::divergence`](crate::ops::divergence)).
    pub fn divergence(&self, plan: &mut Plan, flux: &GpuArray, out: &GpuArray) -> Result<(), String> {
        self.expect("flux", flux, self.n_faces(), 1)?;
        self.expect("divergence", out, self.n_cells(), 1)?;
        let op = self.op("k_div", &[Own, Cst, Cfc], &[(Ia, &flux.buf), (Oa, &out.buf)], &[], &[], self.n_cells());
        self.push(plan, op)
    }

    /// Bring the boundary values of the patches that are not fixed up to date with the cell values
    /// and, if given, the gradient ([`ScalarField::update_boundary`]).
    pub fn update_boundary(&self, plan: &mut Plan, phi: &GpuField, grad: Option<&GpuArray>) -> Result<(), String> {
        self.expect_field(phi)?;
        if let Some(g) = grad {
            self.expect("gradient", g, self.n_cells(), 3)?;
        }
        let g = grad.map(|g| &g.buf).unwrap_or(&self.dummy);
        let op = self.op(
            "k_update_bnd",
            &[Own, Fpat, Sf, Dlt],
            &[(Ia, &phi.cells.buf), (Ic, &phi.bc_table), (Ie, g), (Oa, &phi.boundary.buf)],
            &[],
            &[grad.is_some() as u32],
            self.n_boundary(),
        );
        self.push(plan, op)?;
        if grad.is_some() && phi.carried {
            self.keep_along_openings(plan, phi)?;
        }
        Ok(())
    }

    /// Take as much of the gradient along the openings out of the boundary values of `phi`, just made with it, as would leave the cells behind them with little
    /// of their own value there ([`kept_along_openings`](crate::FvMesh::kept_along_openings)).
    fn keep_along_openings(&self, plan: &mut Plan, phi: &GpuField) -> Result<(), String> {
        let Some(kept) = &self.geom.kept_along_openings else { return Ok(()) };
        let io = [(Ia, &phi.cells.buf), (Ic, &phi.bc_table), (Id, kept), (Oa, &phi.boundary.buf)];
        self.push(plan, self.op("k_keep_along", &[Own, Fpat], &io, &[], &[], self.n_boundary()))
    }

    /// After [`FvDevice::update_boundary`] of a quantity that the face flux `flux` carries: what comes in through an opening that
    /// gives no value of its own is like the fluid in the cell it comes into ([`ScalarField::update_carried`]). `walls` are the
    /// patches that hold the fluid.
    pub fn carry_in(&self, plan: &mut Plan, phi: &GpuField, flux: &GpuArray, walls: &[usize]) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        let held: Vec<f64> = (0..phi.bcs.len().max(1)).map(|k| f64::from(walls.contains(&k))).collect();
        let held = self.ctx.storage_from("walls", &pack(self.prec, &held));
        if !phi.carried {
            self.keep_along_openings(plan, phi)?;
        }
        let io = [(Ia, &phi.cells.buf), (Ib, &flux.buf), (Ic, &phi.bc_table), (Id, &held), (Oa, &phi.boundary.buf)];
        let op = self.op("k_carry_in", &[Own, Fpat], &io, &[], &[], self.n_boundary());
        self.push(plan, op)
    }

    // ---- matrix terms -----------------------------------------------------------------------------

    /// The step that makes every cell add the shares of its faces (written by the face kernels
    /// into the scratch arrays) to the matrix's diagonal and source.
    pub(crate) fn gather(&self, plan: &mut Plan, a: &DeviceMatrix) -> Result<(), String> {
        let s = self.scratch()?;
        let op = self.op("k_gather", &[Own, Cst, Cfc], &[(Ia, &s.fa.buf), (Ib, &s.fb.buf), (Ic, &s.fs.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf)], &[], &[], self.n_cells());
        self.push(plan, op)
    }

    fn expect_matrix(&self, a: &DeviceMatrix) -> Result<(), String> {
        self.expect("diag", &a.diag, self.n_cells(), 1)?;
        self.expect("upper", &a.upper, self.n_internal(), 1)?;
        self.expect("lower", &a.lower, self.n_internal(), 1)?;
        self.expect("source", &a.source, self.n_cells(), 1)
    }

    /// Add `-∇·(Γ ∇φ)` to `a` ([`ops::laplacian`](crate::ops::laplacian)): `gamma` per face; with a
    /// cell gradient `grad` the explicit non-orthogonal correction (limited on a poor mesh).
    pub fn laplacian(&self, plan: &mut Plan, a: &DeviceMatrix, gamma: &GpuArray, phi: &GpuField, grad: Option<&GpuArray>) -> Result<(), String> {
        self.laplacian_by(plan, a, gamma, phi, grad, None)
    }

    /// [`FvDevice::laplacian`] where the owner's gradient weighs `owners` in the slanted part of each inner face (`ops::laplacian_by`).
    pub(crate) fn laplacian_by(
        &self,
        plan: &mut Plan,
        a: &DeviceMatrix,
        gamma: &GpuArray,
        phi: &GpuField,
        grad: Option<&GpuArray>,
        owners: Option<&GpuArray>,
    ) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        self.expect("gamma", gamma, self.n_faces(), 1)?;
        if let Some(g) = grad {
            self.expect("gradient", g, self.n_cells(), 3)?;
        }
        let s = self.scratch()?;
        let g = grad.map(|g| &g.buf).unwrap_or(&self.dummy);
        let flags = [grad.is_some() as u32, self.geom.poor as u32];
        let mut io = vec![(Ia, &phi.cells.buf), (Id, &gamma.buf), (Ie, g), (Oa, &a.upper.buf), (Ob, &a.lower.buf), (Oc, &s.fa.buf), (Od, &s.fb.buf), (Oe, &s.fs.buf)];
        let int = match owners {
            Some(owners) => {
                self.expect("owners' parts", owners, self.n_internal(), 1)?;
                io.push((Ig, &owners.buf));
                self.op("k_lap_int_by", &[Own, Nbr, Sf, Dlt], &io, &[], &flags, self.n_internal())
            }
            None => self.op("k_lap_int", &[Own, Nbr, Sf, Dlt, Wt], &io, &[], &flags, self.n_internal()),
        };
        self.push(plan, int)?;
        let bnd = self.op(
            "k_lap_bnd",
            &[Own, Fpat, Sf, Dlt],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, &gamma.buf), (Ie, g), (Oc, &s.fa.buf), (Oe, &s.fs.buf)],
            &[],
            &flags,
            self.n_boundary(),
        );
        self.push(plan, bnd)?;
        self.gather(plan, a)
    }

    /// The face fluxes `Γ ∇φ·S_f` that [`FvDevice::laplacian`] uses, for the current `phi`, positive
    /// out of the owner ([`ops::laplacian_flux`](crate::ops::laplacian_flux)); written to `out`
    /// (one number per face). With a cell gradient `grad` the non-orthogonal correction is included.
    pub fn laplacian_flux(&self, plan: &mut Plan, out: &GpuArray, gamma: &GpuArray, phi: &GpuField, grad: Option<&GpuArray>) -> Result<(), String> {
        self.laplacian_flux_after(plan, out, gamma, phi, grad, &phi.cells)
    }

    /// [`FvDevice::laplacian_flux`] of the `phi` that a solve gave, where the matrix was made with the
    /// cell values `before` ([`ops::laplacian_flux_after`](crate::ops::laplacian_flux_after)): the
    /// fluxes close in every cell as far as the system was solved.
    pub fn laplacian_flux_after(&self, plan: &mut Plan, out: &GpuArray, gamma: &GpuArray, phi: &GpuField, grad: Option<&GpuArray>, before: &GpuArray) -> Result<(), String> {
        self.laplacian_flux_by(plan, out, gamma, phi, grad, before, None)
    }

    /// [`FvDevice::laplacian_flux_after`] of a matrix that [`FvDevice::laplacian_by`] made (`ops::laplacian_flux_by`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn laplacian_flux_by(
        &self,
        plan: &mut Plan,
        out: &GpuArray,
        gamma: &GpuArray,
        phi: &GpuField,
        grad: Option<&GpuArray>,
        before: &GpuArray,
        owners: Option<&GpuArray>,
    ) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("gamma", gamma, self.n_faces(), 1)?;
        self.expect("Laplacian flux", out, self.n_faces(), 1)?;
        self.expect("values before the solve", before, self.n_cells(), 1)?;
        if let Some(g) = grad {
            self.expect("gradient", g, self.n_cells(), 3)?;
        }
        let g = grad.map(|g| &g.buf).unwrap_or(&self.dummy);
        let flags = [grad.is_some() as u32, self.geom.poor as u32];
        let mut io = vec![(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, &gamma.buf), (Ie, g), (Ig, &before.buf), (Oa, &out.buf)];
        let op = match owners {
            Some(owners) => {
                self.expect("owners' parts", owners, self.n_internal(), 1)?;
                io.push((Ih, &owners.buf));
                self.op("k_lap_flux_by", &[Own, Nbr, Fpat, Sf, Dlt], &io, &[], &flags, self.n_faces())
            }
            None => self.op("k_lap_flux", &[Own, Nbr, Fpat, Sf, Dlt, Wt], &io, &[], &flags, self.n_faces()),
        };
        self.push(plan, op)
    }

    /// Add `∇·(F φ)` to `a` ([`ops::convection`](crate::ops::convection)) with the face fluxes `flux`
    /// (positive out of the owner): implicit upwind and the scheme's explicit correction. The
    /// schemes that need the cell gradient `grad` (linear upwind, bounded central, limited linear)
    /// reduce to what the CPU's do without one (upwind, central, upwind) when it is `None`.
    pub fn convection(&self, plan: &mut Plan, a: &DeviceMatrix, flux: &GpuArray, phi: &GpuField, scheme: Convection, grad: Option<&GpuArray>) -> Result<(), String> {
        self.convection_of(plan, None, a, flux, phi, scheme, grad)
    }

    /// [`FvDevice::convection`], where `phi` is the component `i` of the velocity: what comes over a sharp edge then passes the cells behind it with its own
    /// ([`FvDevice::look_over_edges`] has been there).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn convection_of(
        &self,
        plan: &mut Plan,
        i: Option<usize>,
        a: &DeviceMatrix,
        flux: &GpuArray,
        phi: &GpuField,
        scheme: Convection,
        grad: Option<&GpuArray>,
    ) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        if let Some(g) = grad {
            self.expect("gradient", g, self.n_cells(), 3)?;
        }
        let s = self.scratch()?;
        let ni = self.n_internal();
        if let Some(g) = grad.filter(|_| self.geom.layers.is_some() && scheme != Convection::Upwind) {
            // along the layers that bend: upwind in the matrix, and then the scheme's correction
            self.upwind(plan, a, flux)?;
            let op = match scheme {
                Convection::LinearUpwind => self.op("k_ways_lu", &[Own, Nbr, Sf, Acr, Fc, Fcn, Cc], &[(Id, &flux.buf), (Ie, &g.buf), (Oe, &s.fs.buf)], &[], &[], ni),
                _ => {
                    let code = match scheme {
                        Convection::Central => 2,
                        Convection::LimitedLinear => 4,
                        _ => 3,
                    };
                    let io = [(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &g.buf), (Oe, &s.fs.buf)];
                    self.op("k_ways_blend", &[Own, Nbr, Wt, Dlt, Sf, Acr], &io, &[], &[code], ni)
                }
            };
            self.push(plan, op)?;
            return self.convection_boundary_and_gather(plan, i, a, flux, phi);
        }
        let out = [(Oa, &a.upper.buf), (Ob, &a.lower.buf), (Oc, &s.fa.buf), (Od, &s.fb.buf), (Oe, &s.fs.buf)];
        let op = match (scheme, grad) {
            (Convection::Upwind, _) | (Convection::LinearUpwind, None) | (Convection::LimitedLinear, None) => {
                return self.upwind(plan, a, flux).and_then(|_| self.convection_boundary_and_gather(plan, i, a, flux, phi))
            }
            (Convection::LinearUpwind, Some(g)) => self.op("k_conv_lu", &[Own, Nbr, Fc, Fcn, Cc], &chain(&[(Id, &flux.buf), (Ie, &g.buf)], &out), &[], &[], ni),
            (Convection::Central, _) | (Convection::BoundedCentral | Convection::Hybrid, None) => {
                self.op("k_conv_central", &[Own, Nbr, Wt], &chain(&[(Ia, &phi.cells.buf), (Id, &flux.buf)], &out), &[], &[], ni)
            }
            (Convection::BoundedCentral | Convection::Hybrid, Some(g)) => {
                self.op("k_conv_bounded", &[Own, Nbr, Wt, Dlt], &chain(&[(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &g.buf)], &out), &[], &[], ni)
            }
            (Convection::LimitedLinear, Some(g)) => {
                self.op("k_conv_limited", &[Own, Nbr, Wt, Dlt], &chain(&[(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &g.buf)], &out), &[], &[], ni)
            }
        };
        self.push(plan, op)?;
        self.convection_boundary_and_gather(plan, i, a, flux, phi)
    }

    /// Upwind on the inner faces: its shares of the matrix, and nothing yet in the source's.
    fn upwind(&self, plan: &mut Plan, a: &DeviceMatrix, flux: &GpuArray) -> Result<(), String> {
        let s = self.scratch()?;
        let io = [(Id, &flux.buf), (Oa, &a.upper.buf), (Ob, &a.lower.buf), (Oc, &s.fa.buf), (Od, &s.fb.buf), (Oe, &s.fs.buf)];
        self.push(plan, self.op("k_conv_up", &[], &io, &[], &[], self.n_internal()))
    }

    /// The rest of the convection of `phi`, the component `i` of the velocity or another field (`None`), after the kernel of a scheme.
    fn convection_boundary_and_gather(&self, plan: &mut Plan, i: Option<usize>, a: &DeviceMatrix, flux: &GpuArray, phi: &GpuField) -> Result<(), String> {
        let s = self.scratch()?;
        if let Some(i) = i {
            self.let_pass(plan, i, flux, phi, &s.fs)?;
        }
        let bnd = self.op(
            "k_conv_bnd",
            &[Own, Fpat],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, &flux.buf), (Oc, &s.fa.buf), (Oe, &s.fs.buf)],
            &[],
            &[],
            self.n_boundary(),
        );
        self.push(plan, bnd)?;
        self.gather(plan, a)
    }

    /// Component `i` of the velocity, `phi` with the gradient `grad` as convection takes it, adds its part to `change`: the two numbers per inner
    /// face that a scheme that weighs compares ([`ops::velocity_shares`](crate::ops::velocity_shares)). Component 0 comes first and starts
    /// them afresh.
    pub fn weigh_change(&self, plan: &mut Plan, i: usize, flux: &GpuArray, phi: &GpuField, grad: &GpuArray, change: &GpuArray) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        self.expect("gradient", grad, self.n_cells(), 3)?;
        self.expect("change", change, self.n_internal(), 2)?;
        let io = [(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &grad.buf), (Oa, &change.buf)];
        let op = match self.geom.layers {
            None => self.op("k_conv_change", &[Own, Nbr, Dlt], &io, &[], &[i as u32], self.n_internal()),
            Some(_) => self.op("k_ways_change", &[Own, Nbr, Dlt, Sf, Acr], &io, &[], &[i as u32], self.n_internal()),
        };
        self.push(plan, op)
    }

    /// Add to the source of `a`, which has the upwind convection of the component `phi` of a velocity, number `i`, what `scheme`
    /// ([`Convection::weighs`]) gives beyond it ([`ops::convection_by_shares`](crate::ops::convection_by_shares)), when every component has
    /// added its part to `change` ([`FvDevice::weigh_change`]), and what comes over a sharp edge has been looked at ([`FvDevice::look_over_edges`]).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn convection_by_shares(
        &self,
        plan: &mut Plan,
        i: usize,
        a: &DeviceMatrix,
        flux: &GpuArray,
        phi: &GpuField,
        change: &GpuArray,
        scheme: Convection,
    ) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        self.expect("change", change, self.n_internal(), 2)?;
        let s = self.scratch()?;
        let code = if scheme == Convection::LimitedLinear { 4 } else { 3 };
        let io = [(Ia, &phi.cells.buf), (Ib, &change.buf), (Id, &flux.buf), (Oe, &s.fs.buf)];
        self.push(plan, self.op("k_conv_shares", &[Own, Nbr, Wt], &io, &[], &[code], self.n_internal()))?;
        self.let_pass(plan, i, flux, phi, &s.fs)?;
        self.push(plan, self.op("k_gather_source", &[Own, Cst, Cfc], &[(Ic, &s.fs.buf), (Ob, &a.source.buf)], &[], &[], self.n_cells()))
    }

    /// Add `∇·(F φ) - ∇·(Γ ∇φ)` to `a` within bounds ([`ops::transport_bounded`](crate::ops::transport_bounded)):
    /// [`FvDevice::convection`] with the limited linear scheme and [`FvDevice::laplacian`], with the gradients `limited` and
    /// `grad` of theirs, held back where they would take a cell past all its neighbours. `shares` holds four numbers per cell
    /// on the way.
    #[allow(clippy::too_many_arguments)]
    pub fn transport_bounded(
        &self,
        plan: &mut Plan,
        a: &DeviceMatrix,
        flux: &GpuArray,
        gamma: &GpuArray,
        phi: &GpuField,
        grad: &GpuArray,
        limited: &GpuArray,
        shares: &GpuArray,
        steady: bool,
    ) -> Result<(), String> {
        self.convection(plan, a, flux, phi, Convection::LimitedLinear, Some(limited))?;
        self.laplacian(plan, a, gamma, phi, Some(grad))?;
        self.expect("shares", shares, self.n_cells(), 4)?;
        // (the face arrays of the two are free again)
        let s = self.scratch()?;
        let (beyond, conducts) = (&s.fs.buf, &s.fa.buf);
        let io = [(Ia, &phi.cells.buf), (Id, &gamma.buf), (Ie, &grad.buf), (Ig, &limited.buf), (Ih, &flux.buf), (Oa, beyond), (Ob, conducts)];
        let flags = [0, self.geom.poor as u32];
        let faces = match self.geom.layers {
            None => self.op("k_bound_face", &[Own, Nbr, Sf, Dlt, Wt], &io, &[], &flags, self.n_faces()),
            Some(_) => self.op("k_ways_bound", &[Own, Nbr, Sf, Dlt, Wt, Acr], &io, &[], &flags, self.n_faces()),
        };
        self.push(plan, faces)?;
        let cells = self.op(
            "k_bound_share",
            &[Own, Nbr, Cst, Cfc, Fpat],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, conducts), (Ie, &flux.buf), (Ig, beyond), (Oa, &shares.buf)],
            &[],
            &[steady as u32],
            self.n_cells(),
        );
        self.push(plan, cells)?;
        let hold = self.op(
            "k_bound_hold",
            &[Own, Nbr, Cst, Cfc],
            &[(Ia, &phi.cells.buf), (Id, conducts), (Ie, &flux.buf), (Ig, beyond), (Ih, &shares.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf)],
            &[],
            &[steady as u32],
            self.n_cells(),
        );
        self.push(plan, hold)
    }

    /// The source of the plain matrix of a transport equation, `out`: the one that [`FvDevice::convection`] with
    /// [`Convection::Upwind`] and [`FvDevice::laplacian`] without a gradient leave in the source of a zeroed matrix, which the
    /// boundary faces alone make. For the equations that need that source and not the matrix (the linearisation of the
    /// explicit parts of k and ω): the same numbers, bit for bit, without assembling the coefficients.
    pub fn plain_boundary_source(&self, plan: &mut Plan, out: &GpuArray, flux: &GpuArray, gamma: &GpuArray, phi: &GpuField) -> Result<(), String> {
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        self.expect("gamma", gamma, self.n_faces(), 1)?;
        self.expect("source", out, self.n_cells(), 1)?;
        let op = self.op(
            "k_plain_src",
            &[Own, Fpat, Cst, Cfc, Sf, Dlt],
            &[(Ia, &phi.cells.buf), (Ib, &phi.boundary.buf), (Ic, &phi.bc_table), (Id, &flux.buf), (Ie, &gamma.buf), (Oa, &out.buf)],
            &[],
            &[],
            self.n_cells(),
        );
        self.push(plan, op)
    }

    /// Add `∇·(F φ)` with the hybrid scheme of detached-eddy simulation to `a`
    /// ([`ops::convection_hybrid`](crate::ops::convection_hybrid)): `grad` the cell gradient of `phi`,
    /// `sigma` the upwind weight of every cell.
    pub fn convection_hybrid(&self, plan: &mut Plan, a: &DeviceMatrix, flux: &GpuArray, phi: &GpuField, grad: &GpuArray, sigma: &GpuArray) -> Result<(), String> {
        self.convection_hybrid_of(plan, None, a, flux, phi, grad, sigma)
    }

    /// [`FvDevice::convection_hybrid`] of the component `i` of the velocity, as [`FvDevice::convection_of`].
    #[allow(clippy::too_many_arguments)]
    pub(super) fn convection_hybrid_of(
        &self,
        plan: &mut Plan,
        i: Option<usize>,
        a: &DeviceMatrix,
        flux: &GpuArray,
        phi: &GpuField,
        grad: &GpuArray,
        sigma: &GpuArray,
    ) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        self.expect("gradient", grad, self.n_cells(), 3)?;
        self.expect("sigma", sigma, self.n_cells(), 1)?;
        let s = self.scratch()?;
        let ni = self.n_internal();
        // upwind in the matrix, the blended correction in the owner's source share
        self.upwind(plan, a, flux)?;
        let io = [(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &grad.buf), (Ig, &sigma.buf), (Oe, &s.fs.buf)];
        let hy = match self.geom.layers {
            None => self.op("k_conv_hybrid", &[Own, Nbr, Wt, Dlt, Fc, Fcn, Cc], &io, &[], &[], ni),
            Some(_) => self.op("k_ways_hybrid", &[Own, Nbr, Wt, Sf, Acr, Fc, Fcn, Cc], &io, &[], &[], ni),
        };
        self.push(plan, hy)?;
        self.convection_boundary_and_gather(plan, i, a, flux, phi)
    }

    /// Add `∇·(F φ)` for the momentum of a scale-resolving free-surface run to `a`
    /// ([`vof::scale::convection`](crate::vof::scale::convection)): upwind in the matrix, and the explicit correction
    /// of `biased` with the gradient `grad` on the faces of the cells the surface cuts and the ones beside them, that
    /// of `low` ([`Convection::Central`] of an LES, [`Convection::BoundedCentral`] of SAS, or [`Convection::Hybrid`] of a DES with the weights of the cells) with the
    /// limited gradient `grad_low` on the others. `split` is one number per cell: negative in the cells the surface cuts,
    /// else the upwind weight σ of the hybrid scheme.
    #[allow(clippy::too_many_arguments)]
    pub fn convection_split(
        &self,
        plan: &mut Plan,
        a: &DeviceMatrix,
        flux: &GpuArray,
        phi: &GpuField,
        grad: &GpuArray,
        grad_low: &GpuArray,
        split: &GpuArray,
        biased: Convection,
        low: Convection,
    ) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        self.expect("flux", flux, self.n_faces(), 1)?;
        self.expect("gradient", grad, self.n_cells(), 3)?;
        self.expect("limited gradient", grad_low, self.n_cells(), 3)?;
        self.expect("split", split, self.n_cells(), 1)?;
        let code = |c: Convection| match c {
            Convection::Upwind => 0u32,
            Convection::LinearUpwind => 1,
            Convection::Central => 2,
            Convection::BoundedCentral => 3,
            Convection::LimitedLinear => 4,
            Convection::Hybrid => 5,
        };
        // the biased scheme's own hybrid is its bounded central part (face_correction)
        let biased = if biased == Convection::Hybrid { 3 } else { code(biased) };
        let s = self.scratch()?;
        let ni = self.n_internal();
        self.upwind(plan, a, flux)?;
        if self.geom.layers.is_some() {
            // the faces at the surface, and then the others
            for (scheme, g, at_the_surface) in [(biased, grad, 1), (code(low), grad_low, 0)] {
                let io = [(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &g.buf), (Ih, &split.buf), (Oe, &s.fs.buf)];
                let ints = [scheme, at_the_surface];
                let op = match scheme {
                    1 | 5 => self.op("k_split_reach", &[Own, Nbr, Wt, Sf, Acr, Fc, Fcn, Cc], &io, &[], &ints, ni),
                    _ => self.op("k_split_blend", &[Own, Nbr, Wt, Dlt, Sf, Acr], &io, &[], &ints, ni),
                };
                self.push(plan, op)?;
            }
            return self.convection_boundary_and_gather(plan, None, a, flux, phi);
        }
        let sp = self.op(
            "k_conv_split",
            &[Own, Nbr, Wt, Dlt, Fc, Fcn, Cc],
            &[(Ia, &phi.cells.buf), (Id, &flux.buf), (Ie, &grad.buf), (Ig, &grad_low.buf), (Ih, &split.buf), (Oe, &s.fs.buf)],
            &[],
            &[biased, code(low)],
            ni,
        );
        self.push(plan, sp)?;
        self.convection_boundary_and_gather(plan, None, a, flux, phi)
    }

    /// Add the time term `∫ coef ∂φ/∂t dV` to `a` ([`ops::ddt`](crate::ops::ddt)) from the old levels
    /// of `phi`. The returned handle sets the time step and scheme (set it before running the plan).
    pub fn ddt(&self, plan: &mut Plan, a: &DeviceMatrix, phi: &GpuField) -> Result<Ddt, String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        let op = self.op("k_ddt", &[Vol], &[(Ia, &phi.old.buf), (Ib, &phi.old_old.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf)], &[1.0, 1.0, 1.0, 1.0, 0.0, 0.0], &[], self.n_cells())?;
        plan.push(Step::Dispatch(op.clone()));
        Ok(Ddt { op })
    }

    /// [`FvDevice::ddt`], with what it adds to the diagonal added to `own` too, the coefficients
    /// without the sinks ([`FvDevice::tame_rows`]).
    pub fn ddt_own(&self, plan: &mut Plan, a: &DeviceMatrix, phi: &GpuField, own: &GpuArray) -> Result<Ddt, String> {
        self.expect_matrix(a)?;
        self.expect_field(phi)?;
        self.expect("coefficients without the sinks", own, self.n_cells(), 1)?;
        let bufs = [(Ia, &phi.old.buf), (Ib, &phi.old_old.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf), (Oc, &own.buf)];
        let op = self.op("k_ddt_own", &[Vol], &bufs, &[1.0, 1.0, 1.0, 1.0, 0.0, 0.0], &[], self.n_cells())?;
        plan.push(Step::Dispatch(op.clone()));
        Ok(Ddt { op })
    }

    /// Add the source density `s` (per unit volume, one value per cell) times the cell volume to
    /// the source of `a` ([`ops::add_source`](crate::ops::add_source)).
    pub fn add_source(&self, plan: &mut Plan, a: &DeviceMatrix, s: &GpuArray) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect("source density", s, self.n_cells(), 1)?;
        let op = self.op("k_src", &[Vol], &[(Ia, &s.buf), (Ob, &a.source.buf)], &[0.0], &[0], self.n_cells());
        self.push(plan, op)
    }

    /// [`FvDevice::add_source`] with the same density everywhere.
    pub fn add_source_uniform(&self, plan: &mut Plan, a: &DeviceMatrix, value: f64) -> Result<(), String> {
        self.expect_matrix(a)?;
        let op = self.op("k_src", &[Vol], &[(Ia, &self.dummy), (Ob, &a.source.buf)], &[value], &[1], self.n_cells());
        self.push(plan, op)
    }

    /// Implicit under-relaxation with factor `alpha` ([`LduMatrix::relax`](crate::LduMatrix::relax)):
    /// the diagonal made at least the sum of the off-diagonals, divided by `alpha`, and the
    /// difference times the old values `x_old` moved to the source. Returns the op to change `alpha`.
    pub fn relax(&self, plan: &mut Plan, a: &DeviceMatrix, x_old: &GpuArray, alpha: f64) -> Result<Op, String> {
        self.expect_matrix(a)?;
        self.expect("old values", x_old, self.n_cells(), 1)?;
        let op = self.op("k_relax", &[Own, Cst, Cfc], &[(Ia, &a.upper.buf), (Ib, &a.lower.buf), (Ic, &x_old.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf)], &[alpha], &[], self.n_cells())?;
        plan.push(Step::Dispatch(op.clone()));
        Ok(op)
    }

    /// [`FvDevice::relax`] of the momentum equation of component `i`, which holds a cell by `hold` where that is more ([`LduMatrix::relax_held`](crate::LduMatrix::relax_held));
    /// what the diagonal got by it goes to the plane `i` of `kept`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn relax_held(&self, plan: &mut Plan, i: usize, a: &DeviceMatrix, x_old: &GpuArray, alpha: f64, hold: Option<&GpuArray>, kept: &GpuArray) -> Result<Op, String> {
        self.expect_matrix(a)?;
        self.expect("old values", x_old, self.n_cells(), 1)?;
        let io = [(Ia, &a.upper.buf), (Ib, &a.lower.buf), (Ic, &x_old.buf), (Id, hold.map_or(&self.geom.vol, |h| &h.buf)), (Oa, &a.diag.buf), (Ob, &a.source.buf), (Oc, &kept.buf)];
        let op = self.op("k_relax_held", &[Own, Cst, Cfc], &io, &[alpha], &[i as u32, u32::from(hold.is_some())], self.n_cells())?;
        plan.push(Step::Dispatch(op.clone()));
        Ok(op)
    }

    /// The largest and the smallest diagonal of the velocity components' momentum matrices `a`, which the pressure equation
    /// makes its coefficients with ([`Simple::iterate`](crate::simple::Simple::iterate)). They differ beside the patches where
    /// some components of `u` have a value and others a zero gradient (symmetry planes and slip walls); without such a patch
    /// they are the first matrix's own, and nothing is added to the plan.
    pub(super) fn diagonal_span(&self, plan: &mut Plan, u: &[ScalarField; 3], a: &[DeviceMatrix]) -> Result<(GpuArray, GpuArray), String> {
        let fixed = |i: usize, k: usize| u[i].bcs[k] == Bc::Fixed;
        if !(0..u[0].bcs.len()).any(|k| (1..a.len()).any(|i| fixed(i, k) != fixed(0, k))) {
            return Ok((a[0].diag.clone(), a[0].diag.clone()));
        }
        let (most, least) = (self.cell_scalar("largest-diagonal")?, self.cell_scalar("smallest-diagonal")?);
        let of = |i: usize| &a[i.min(a.len() - 1)].diag.buf;
        let op = self.op("k_diag_span", &[], &[(Ia, of(0)), (Ib, of(1)), (Ic, of(2)), (Oa, &most.buf), (Ob, &least.buf)], &[], &[], self.n_cells());
        self.push(plan, op)?;
        Ok((most, least))
    }

    /// Make the rows whose diagonal is over `limit` times `own`, the one without their sinks, count
    /// less in the solve ([`LduMatrix::tame_rows`](crate::LduMatrix::tame_rows)). `share` gets what
    /// each row is scaled by.
    pub fn tame_rows(&self, plan: &mut Plan, a: &DeviceMatrix, own: &GpuArray, share: &GpuArray, limit: f64) -> Result<(), String> {
        self.expect_matrix(a)?;
        self.expect("coefficients without the sinks", own, self.n_cells(), 1)?;
        self.expect("shares of the rows", share, self.n_cells(), 1)?;
        let cells = self.op("k_tame_rows", &[], &[(Ia, &own.buf), (Oa, &a.diag.buf), (Ob, &a.source.buf), (Oc, &share.buf)], &[limit], &[], self.n_cells());
        self.push(plan, cells)?;
        let faces = self.op("k_ke_blend_faces", &[Own, Nbr], &[(Ia, &share.buf), (Oa, &a.upper.buf), (Ob, &a.lower.buf)], &[], &[], self.n_internal());
        self.push(plan, faces)
    }

    // ---- solve ------------------------------------------------------------------------------------

    /// Solve `a x = a.source` on the device from the start vector in `x`, with Jacobi-preconditioned CG
    /// (symmetric matrices), BiCGStab, or CG preconditioned with the aggregation multigrid cycle
    /// ([`DeviceMethod::PcgAmg`]: the structure of the hierarchy is made on the host from a copy
    /// of the first matrix and kept, its values are summed on the device each time), with the rule
    /// and normalisation of [`crate::solve`]: the matrix and the vector stay on the device, only
    /// the convergence scalars are read back.
    pub fn solve(&mut self, a: &DeviceMatrix, x: &GpuArray, method: DeviceMethod, c: &Controls) -> Result<SolveInfo, String> {
        let job = SolveJob { a, x, method, c: *c };
        Ok(self.solve_with(std::slice::from_ref(&job), &SolveAround::default())?.0.remove(0))
    }

    /// Tell the solver how many iterations the next solve into `x` is expected to need, which sizes its first block of
    /// iterations ([`FvDevice::adaptive_block`]). By default it is the count of the last solve into `x`; a caller whose
    /// solves into one vector differ in a known way (the pressure correctors of a time step, each with its own tolerance)
    /// sets what that one needed in the step before.
    pub fn expect_iterations(&mut self, x: &GpuArray, iterations: usize) {
        self.history.insert(x.buf.clone(), iterations);
    }

    /// Change the fusions of the solvers' programs ([`Fuse`]) in all the workspaces.
    pub fn set_fuse(&mut self, fuse: Fuse) {
        self.fuse = fuse;
        for w in self.work.iter_mut().chain(self.lanes.iter_mut()) {
            w.set_fuse(fuse);
        }
    }

    /// Solve several equations that do not depend on each other (the momentum components), each
    /// like [`FvDevice::solve`], with the work of `around` in the same submissions. The host sends
    /// one submission with everything (the assembly of the matrices, every solve's copy of its
    /// matrix, initial residual and first block of iterations, what `around.after` does with the
    /// solutions) and waits once for all the convergence scalars (and the arrays of `around.read`);
    /// another submission and wait only for the solves that need more iterations than their first
    /// block holds, which the iterations of the solve before predict ([`FvDevice::adaptive_block`]).
    /// The solves run on workspaces of their own (the first is [`FvDevice::work`], the others are made
    /// when needed: a few vectors of the mesh's size each). A multigrid solve ([`DeviceMethod::PcgAmg`])
    /// needs a read-back of its own to set up the coarsest level, so with several jobs the
    /// solves run one after the other. The arrays come back as numbers in the order of `around.read`.
    pub fn solve_with(&mut self, jobs: &[SolveJob], around: &SolveAround) -> Result<(Vec<SolveInfo>, Vec<Vec<f64>>), String> {
        for j in jobs {
            self.expect_matrix(j.a)?;
            self.expect("solution", j.x, self.n_cells(), 1)?;
        }
        if jobs.is_empty() {
            return Ok((Vec::new(), Vec::new()));
        }
        if jobs.len() > 1 && jobs.iter().any(|j| j.method.is_amg()) {
            return self.solve_in_turn(jobs, around);
        }
        if self.work.is_none() {
            let mut w = Work::new(&self.ctx, &self.solver_kernels, &self.mesh)?;
            w.fuse = self.fuse;
            self.work = Some(w);
        }
        while self.lanes.len() + 1 < jobs.len() {
            let mut w = Work::with_max_groups(&self.ctx, &self.solver_kernels, &self.mesh, self.max_groups)?;
            w.fuse = self.fuse;
            self.lanes.push(w);
        }
        let ctx = self.ctx.clone();
        let topo = self.topology.clone();
        let adaptive = self.adaptive_block;
        let expects: Vec<usize> = jobs.iter().map(|j| if adaptive { self.history.get(&j.x.buf).copied().unwrap_or(0) } else { 0 }).collect();
        // what the plans and the copies do in the submissions
        let before = around.before.map(|p| {
            let (ctx, p) = (ctx.clone(), p.clone());
            move |enc: &mut wgpu::CommandEncoder| encode_steps(&ctx, enc, &p.steps)
        });
        let after = (around.after.is_some() || !around.read.is_empty()).then(|| {
            let (ctx, p) = (ctx.clone(), around.after.cloned());
            let copies: Vec<(wgpu::Buffer, wgpu::Buffer, u64)> = around.read.iter().map(|(a, s)| (a.buf.clone(), (*s).clone(), a.bytes())).collect();
            move |enc: &mut wgpu::CommandEncoder| {
                if let Some(p) = &p {
                    encode_steps(&ctx, enc, &p.steps);
                }
                for (src, dst, bytes) in &copies {
                    enc.copy_buffer_to_buffer(src, 0, dst, 0, *bytes);
                }
            }
        });
        let extras: Vec<(&wgpu::Buffer, usize)> = around.read.iter().map(|(a, s)| (*s, a.bytes() as usize)).collect();
        let ar = Around { before: before.as_ref().map(|f| f as &dyn Fn(&mut wgpu::CommandEncoder)), after: after.as_ref().map(|f| f as &dyn Fn(&mut wgpu::CommandEncoder)), extras: &extras };
        let prec = self.prec;
        let (infos, raw) = ctx.guarded(|| {
            if let [j] = jobs {
                let w = self.work.as_mut().unwrap();
                w.check_every = DEFAULT_BLOCK;
                w.expect = expects[0];
                if let DeviceMethod::PcgAmg(st) = j.method {
                    // with the host's copy of the topology (FvDevice::attach_topology) or, without, the one
                    // the workspace reads back from the device
                    let topo = match topo {
                        Some(t) => t,
                        None => w.read_topology()?,
                    };
                    let (info, raw) = w.solve_device_amg_around(j.a, j.x, &j.c, &st, &topo, &ar)?;
                    return Ok((vec![info], raw));
                }
                if let DeviceMethod::PcgAmgMixed(st) = j.method {
                    let topo = match topo {
                        Some(t) => t,
                        None => w.read_topology()?,
                    };
                    let (info, raw) = w.solve_device_amg_mixed_around(j.a, j.x, &j.c, &st, &topo, &ar)?;
                    return Ok((vec![info], raw));
                }
            }
            let mut lanes: Vec<&mut Work> = self.work.iter_mut().chain(self.lanes.iter_mut()).take(jobs.len()).collect();
            let mut progs = Vec::new();
            for ((w, j), e) in lanes.iter_mut().zip(jobs).zip(&expects) {
                w.check_every = DEFAULT_BLOCK;
                w.expect = *e;
                w.check_device_args(j.a, j.x)?;
                progs.push(w.take_prog(j.method));
            }
            let run = {
                let js: Vec<Job> = jobs.iter().zip(&progs).map(|(j, p)| Job { prog: p, c: j.c, mean: None, load: Some((j.a, j.x)), store: Some(j.x) }).collect();
                run_jobs(&mut lanes, &js, &ar)
            };
            for ((w, j), p) in lanes.iter_mut().zip(jobs).zip(progs) {
                w.put_prog(j.method, p);
            }
            run
        })?;
        for (j, i) in jobs.iter().zip(&infos) {
            self.history.insert(j.x.buf.clone(), i.iterations);
        }
        let read = raw.iter().map(|b| unpack(prec, b)).collect();
        Ok((infos, read))
    }

    /// [`FvDevice::solve_with`] for solves that cannot share a submission: one after the other, the
    /// plan before the first and the one after the last.
    fn solve_in_turn(&mut self, jobs: &[SolveJob], around: &SolveAround) -> Result<(Vec<SolveInfo>, Vec<Vec<f64>>), String> {
        let mut infos = Vec::new();
        let mut read = Vec::new();
        for (k, j) in jobs.iter().enumerate() {
            let last = k + 1 == jobs.len();
            let one = SolveJob { a: j.a, x: j.x, method: j.method, c: j.c };
            let ar = SolveAround { before: if k == 0 { around.before } else { None }, after: if last { around.after } else { None }, read: if last { around.read } else { &[] } };
            let (mut i, r) = self.solve_with(std::slice::from_ref(&one), &ar)?;
            infos.append(&mut i);
            if last {
                read = r;
            }
        }
        Ok((infos, read))
    }
}
