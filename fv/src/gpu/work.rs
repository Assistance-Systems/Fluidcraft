//! A workspace: one mesh's matrix values and work vectors on the device, and the operations on them.
//!
//! Everything a solve needs is allocated once per mesh and precision and reused: a solve writes the
//! matrix values and the start vector, runs the kernels and reads the answer back. Operations are
//! [`Op`]s: a pipeline, a bind group and a dispatch size, made once and encoded as often as needed
//! (a block of Krylov iterations is the same list of ops encoded many times in one submission).

use super::context::{read_staging, GpuContext, Precision};
use super::kernels::{slot, Kernels, N_SCALARS, WG};
use super::mesh::GpuMesh;
use crate::LduMatrix;
use rayon::prelude::*;
use std::num::NonZeroU64;
use std::sync::Arc;
use wgpu::util::DeviceExt;

/// The parameters of one dispatch (the `P` struct of kernels.wgsl).
#[derive(Clone, Copy, Debug, Default)]
pub struct Params {
    pub n: u32,
    pub i0: u32,
    pub i1: u32,
    pub i2: u32,
    pub sgn: i32,
    pub guard: u32,
    pub b0: u32,
    pub b1: u32,
    pub b2: u32,
    pub b3: u32,
    pub b4: u32,
    pub b5: u32,
}

impl Params {
    fn words(&self) -> [u32; 12] {
        [self.n, self.i0, self.i1, self.i2, self.sgn as u32, self.guard, self.b0, self.b1, self.b2, self.b3, self.b4, self.b5]
    }
}

/// One dispatch, ready to encode (cheap to clone: it holds handles).
#[derive(Clone)]
pub struct Op {
    pipe: wgpu::ComputePipeline,
    bg0: wgpu::BindGroup,
    /// The matrix chunk (group 1) of a matrix product.
    mat: Option<usize>,
    /// Group 1 of an AMG kernel: a level of the hierarchy.
    bg1: Option<wgpu::BindGroup>,
    groups: (u32, u32),
    _params: wgpu::Buffer,
    /// The kernel's entry point, the items it was made for (`Params::n`) and, for the dispatches of the AMG
    /// cycle, the level of the hierarchy: what the per-kernel profile (`prof`) says about the dispatch.
    pub(super) kernel: &'static str,
    pub(super) items: u32,
    pub(super) level: u16,
    /// Of a Chebyshev step (`amg_op_part`): bit 0 stores the direction, bit 1 reads the previous one.
    pub(super) aux: u8,
}

/// The `level` of an op that belongs to no level of the hierarchy.
pub(super) const NO_LEVEL: u16 = u16::MAX;

impl Op {
    /// The entry point of the kernel this dispatch runs.
    pub fn kernel(&self) -> &'static str {
        self.kernel
    }

    /// The level of the AMG hierarchy the dispatch works on (`None` for the CG's own kernels).
    pub fn level(&self) -> Option<usize> {
        (self.level != NO_LEVEL).then_some(self.level as usize)
    }

    /// A handle that tells dispatches apart (the dispatch's parameter buffer: a dispatch the cycle visits again is a clone).
    pub(super) fn id(&self) -> &wgpu::Buffer {
        &self._params
    }

    /// The items (`Params::n`: rows, aggregates, vector entries) the dispatch was made for.
    pub fn items(&self) -> usize {
        self.items as usize
    }
}

/// Seconds the last AMG solve of a workspace spent on its parts (the CPU's work is the hierarchy
/// the device copies; the device's is the rest, `solve`, which includes the wait for it).
#[derive(Clone, Copy, Debug, Default)]
pub struct AmgTimes {
    /// The CPU hierarchy: is the structure still right, is a new one made (aggregation, colouring).
    pub setup: f64,
    /// The CPU's Galerkin sums and factorisation of the coarsest matrix for the new values.
    pub fill: f64,
    /// The structure to the device (zero when the device already has this one).
    pub structure: f64,
    /// The values to the device, without the inverse.
    pub values: f64,
    /// The inverse of the coarsest matrix, on the CPU.
    pub inverse: f64,
    /// The CG iterations on the device, with the matrix and vectors to it and the answer back.
    pub solve: f64,
}

/// Which fusions of dispatches a workspace's programs use. Fusing changes how many dispatches a
/// solve makes, not what it computes: the fused kernels do the arithmetic of the ones they replace
/// in the same order (the Krylov kernels bit for bit; the coarse levels of the AMG cycle too, except
/// the product with the coarsest level's inverse, which sums in another order). The unfused
/// programs are kept for testing and for devices where a fused kernel does not pay.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fuse {
    /// The scalar step after a reduction in the reduction's last pass, the first pass of a
    /// reduction in the vector or matrix kernel before it (see the `krylov` module).
    pub krylov: bool,
    /// The AMG cycle's coarse levels, those of at most this many unknowns (and the coarsest level
    /// when the dense inverse is small enough), in one dispatch of one workgroup that runs the
    /// whole of their part of the cycle; 0 for none (see the `amg` module).
    pub coarse_rows: usize,
}

impl Default for Fuse {
    fn default() -> Self {
        Fuse { krylov: true, coarse_rows: DEFAULT_FUSE_ROWS }
    }
}

/// Levels of at most this many unknowns are fused into the coarse part of the cycle by default.
pub const DEFAULT_FUSE_ROWS: usize = 2048;

/// Per-device experiments. Each option is independent and off by default.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct DispatchOptions {
    pub trim_blocks: bool,
    pub group_colours: bool,
}

pub struct Work {
    pub ctx: Arc<GpuContext>,
    pub kernels: Arc<Kernels>,
    pub mesh: Arc<GpuMesh>,
    pub prec: Precision,
    pub n: usize,
    /// Matrix values: `diag` (n), `upper` and `lower` (internal faces).
    pub diag: wgpu::Buffer,
    pub upper: wgpu::Buffer,
    pub lower: wgpu::Buffer,
    /// Group 1 of each chunk of the matrix product.
    mats: Vec<wgpu::BindGroup>,
    /// The scalars (`slot::*`) and the reductions' partial sums (two arrays of them).
    pub sc: wgpu::Buffer,
    part: wgpu::Buffer,
    stage_sc: wgpu::Buffer,
    /// The scalars a solve starts from, which its first submission copies into `sc`.
    pub(super) sc_init: wgpu::Buffer,
    /// What `sc_init` holds (a solve with the same controls writes nothing).
    pub(super) sc_init_value: std::cell::Cell<[f64; N_SCALARS]>,
    pub(super) dummy_ro: wgpu::Buffer,
    dummy_rw: wgpu::Buffer,
    /// Vectors every method uses: solution, source, residual, the Jacobi preconditioner.
    pub x: wgpu::Buffer,
    pub b: wgpu::Buffer,
    pub r: wgpu::Buffer,
    pub dinv: wgpu::Buffer,
    /// Kernels' dispatch size for a vector of `n`, and the partial sums it makes.
    pub(super) dims: (u32, u32),
    pub(super) max_groups: u32,
    pub(super) pcg: Option<super::krylov::Prog>,
    pub(super) bicg: Option<super::krylov::Prog>,
    pub(super) jacobi: Option<super::krylov::Prog>,
    /// Iterations between read-backs of the convergence scalars (8 to 16 is a good range) after the
    /// first block, which is the next field's when it is set.
    pub check_every: usize,
    /// The iterations the last solve of this kind took, or 0 when nothing is known: the first block
    /// of the next solve is that many and a few more (see the `krylov` module). The answers do
    /// not depend on it. [`FvDevice::solve`](super::FvDevice::solve) sets it.
    pub expect: usize,
    pub(super) dispatch_options: DispatchOptions,
    /// Whole iteration bodies encoded in the last solve, including guarded iterations.
    pub(super) queued_iterations: usize,
    /// The fusions of the programs this workspace builds ([`Work::set_fuse`]).
    pub fuse: Fuse,
    stage_x: Option<wgpu::Buffer>,
    /// The AMG hierarchy on the device (see the `amg` module), made by the first AMG solve.
    pub(super) amg: Option<super::amg::AmgGpu>,
    /// The hierarchy of the matrix last solved with [`Work::solve_device_amg`] (see the `amgdev` module).
    pub(super) damg: Option<super::amgdev::DevAmg>,
    /// The mesh's owner and neighbour lists on the host, for the structure of `damg` (read back from
    /// the device the first time it is needed).
    pub(super) topology: Option<Arc<super::amgdev::HostTopology>>,
    /// The 32-bit side of a mixed-precision pressure solve ([`DeviceMethod::PcgAmgMixed`](super::DeviceMethod),
    /// see the `amgmixed` module), made by the first one.
    pub(super) mixed: Option<Box<super::amgmixed::MixedSide>>,
    /// The most bytes of one window of a hierarchy level's entries (the device's binding limit
    /// unless a test sets it lower to make chunks).
    pub amg_budget: u64,
    /// Where the last AMG solve spent its time.
    pub amg_times: AmgTimes,
}

fn nz(bytes: u64) -> Option<NonZeroU64> {
    NonZeroU64::new(bytes.max(16))
}

/// The window of `len` elements of `elem` bytes from element `first` of `buf`.
fn win(buf: &wgpu::Buffer, first: u32, len: u32, elem: u64) -> wgpu::BufferBinding<'_> {
    wgpu::BufferBinding { buffer: buf, offset: first as u64 * elem, size: nz(len as u64 * elem) }
}

fn whole(buf: &wgpu::Buffer, bytes: u64) -> wgpu::BufferBinding<'_> {
    wgpu::BufferBinding { buffer: buf, offset: 0, size: nz(bytes) }
}

fn entry(binding: u32, buf: &wgpu::Buffer) -> wgpu::BindGroupEntry<'_> {
    wgpu::BindGroupEntry { binding, resource: buf.as_entire_binding() }
}

impl Work {
    pub fn new(ctx: &Arc<GpuContext>, kernels: &Arc<Kernels>, mesh: &Arc<GpuMesh>) -> Result<Work, String> {
        Self::with_max_groups(ctx, kernels, mesh, ctx.limits.max_compute_workgroups_per_dimension)
    }

    /// A workspace whose dispatches have at most `max_groups` workgroups along one dimension (the
    /// device's limit in [`Work::new`]; a smaller one makes grids of workgroups, for testing the
    /// indexing meshes of over 16 M cells need).
    pub fn with_max_groups(ctx: &Arc<GpuContext>, kernels: &Arc<Kernels>, mesh: &Arc<GpuMesh>, max_groups: u32) -> Result<Work, String> {
        let max_groups = max_groups.min(ctx.limits.max_compute_workgroups_per_dimension);
        let prec = kernels.prec;
        let rs = prec.bytes() as u64;
        let n = mesh.n_cells;
        let limit = ctx.max_binding_bytes();
        if (n as u64 + 1) * rs > limit {
            return Err(format!(
                "a vector of {n} cells in {} bytes per number is {} MiB, more than the {} MiB the device binds in one buffer",
                rs,
                (n as u64 * rs) >> 20,
                limit >> 20
            ));
        }
        let max_buffer = ctx.limits.max_buffer_size;
        let ni = mesh.n_internal;
        let gf = (ctx.limits.min_storage_buffer_offset_alignment as usize / 4).max(1);
        let face_bytes = (ni + gf + 4) as u64 * rs;
        if face_bytes > max_buffer {
            return Err(format!("the faces' coefficients take {} MiB, more than the {} MiB of the device's largest buffer", face_bytes >> 20, max_buffer >> 20));
        }
        let dims = dispatch_dims(max_groups, n);
        let np = dims.0 as u64 * dims.1 as u64;
        let diag = ctx.storage("diag", (n as u64 + 1) * rs);
        let upper = ctx.storage("upper", face_bytes);
        let lower = ctx.storage("lower", face_bytes);
        let mut mats = Vec::new();
        for c in &mesh.chunks {
            mats.push(ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("fv-matrix"),
                layout: &kernels.bgl1,
                entries: &[
                    wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(whole(&diag, n as u64 * rs)) },
                    wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::Buffer(win(&upper, c.f_base, c.f_len, rs)) },
                    wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Buffer(win(&lower, c.f_base, c.f_len, rs)) },
                    wgpu::BindGroupEntry { binding: 3, resource: wgpu::BindingResource::Buffer(win(&mesh.entries, c.e_base, c.e_len, 8)) },
                    wgpu::BindGroupEntry { binding: 4, resource: wgpu::BindingResource::Buffer(whole(&mesh.row_start, (n as u64 + 1) * 4)) },
                ],
            }));
        }
        let vec = |label: &str| ctx.storage(label, (n as u64 + 1) * rs);
        Ok(Work {
            ctx: ctx.clone(),
            kernels: kernels.clone(),
            mesh: mesh.clone(),
            prec,
            n,
            diag,
            upper,
            lower,
            mats,
            sc: ctx.storage("scalars", N_SCALARS as u64 * rs),
            part: ctx.storage("partial-sums", 2 * np * rs),
            stage_sc: ctx.staging("scalars-stage", N_SCALARS as u64 * rs),
            sc_init: ctx.storage("scalars-start", N_SCALARS as u64 * rs),
            sc_init_value: std::cell::Cell::new([f64::NAN; N_SCALARS]),
            dummy_ro: ctx.storage("dummy-ro", 16),
            dummy_rw: ctx.storage("dummy-rw", 16),
            x: vec("x"),
            b: vec("b"),
            r: vec("r"),
            dinv: vec("dinv"),
            dims,
            max_groups,
            pcg: None,
            bicg: None,
            jacobi: None,
            check_every: 12,
            expect: 0,
            dispatch_options: DispatchOptions::default(),
            queued_iterations: 0,
            fuse: Fuse::default(),
            stage_x: None,
            amg: None,
            damg: None,
            topology: None,
            mixed: None,
            amg_budget: limit,
            amg_times: AmgTimes::default(),
        })
    }

    /// Change the fusions of the programs; the programs made so far are dropped and made again
    /// by the next solve.
    pub fn set_fuse(&mut self, fuse: Fuse) {
        if fuse == self.fuse {
            return;
        }
        if fuse.coarse_rows != self.fuse.coarse_rows {
            // the fused levels are part of the hierarchy's copy on the device
            self.amg = None;
            self.damg = None;
        }
        self.fuse = fuse;
        self.pcg = None;
        self.bicg = None;
        self.jacobi = None;
        // the 32-bit side of a mixed-precision solve is made again by the next one
        self.mixed = None;
        if let Some(g) = self.amg.as_mut() {
            g.prog = None;
        }
        if let Some(d) = self.damg.as_mut() {
            d.g.prog = None;
        }
    }

    /// A new work vector of the mesh's size.
    pub fn vector(&self, label: &str) -> wgpu::Buffer {
        self.ctx.storage(label, (self.n as u64 + 1) * self.prec.bytes() as u64)
    }

    // ---- host <-> device ---------------------------------------------------------------------

    /// Write `data` (converted to the precision) to `buf` from its start.
    pub fn write_real(&self, buf: &wgpu::Buffer, data: &[f64]) {
        match self.prec {
            Precision::F64 => self.ctx.write(buf, 0, bytemuck::cast_slice(data)),
            Precision::F32 => {
                let v: Vec<f32> = data.par_iter().map(|&x| x as f32).collect();
                self.ctx.write(buf, 0, bytemuck::cast_slice(&v));
            }
        }
    }

    /// Read `n` numbers of `buf` as f64.
    pub fn read_real(&self, buf: &wgpu::Buffer, n: usize) -> Result<Vec<f64>, String> {
        let bytes = self.ctx.read_bytes(buf, 0, (n * self.prec.bytes()) as u64)?;
        Ok(self.decode(&bytes))
    }

    fn decode(&self, bytes: &[u8]) -> Vec<f64> {
        match self.prec {
            Precision::F64 => bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect(),
            Precision::F32 => bytes.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
        }
    }

    /// Write the scalar array (`slot::*`).
    pub fn write_scalars(&self, v: &[f64; N_SCALARS]) {
        self.write_real(&self.sc, v);
    }

    /// Write one scalar.
    pub fn write_scalar(&self, slot: u32, value: f64) {
        let rs = self.prec.bytes() as u64;
        match self.prec {
            Precision::F64 => self.ctx.write(&self.sc, slot as u64 * rs, &value.to_le_bytes()),
            Precision::F32 => self.ctx.write(&self.sc, slot as u64 * rs, &(value as f32).to_le_bytes()),
        }
    }

    /// The scalars as they are now (waits for the device).
    pub fn read_scalars(&self) -> Result<Vec<f64>, String> {
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("scalars") });
        self.copy_scalars(&mut enc);
        self.ctx.submit(enc);
        self.take_scalars()
    }

    /// Queue the copy of the scalars to the staging buffer.
    pub(super) fn copy_scalars(&self, enc: &mut wgpu::CommandEncoder) {
        enc.copy_buffer_to_buffer(&self.sc, 0, &self.stage_sc, 0, (N_SCALARS * self.prec.bytes()) as u64);
    }

    /// The staging buffer the scalars are copied to.
    pub(super) fn stage_sc_buffer(&self) -> &wgpu::Buffer {
        &self.stage_sc
    }

    /// The scalars of the bytes read from [`Work::stage_sc_buffer`].
    pub(super) fn decode_scalars(&self, bytes: &[u8]) -> Vec<f64> {
        self.decode(bytes)
    }

    /// Wait for the staged scalars and read them.
    pub(super) fn take_scalars(&self) -> Result<Vec<f64>, String> {
        let bytes = read_staging(&self.ctx, &self.stage_sc, N_SCALARS * self.prec.bytes())?;
        Ok(self.decode(&bytes))
    }

    /// Copy `n` numbers of `buf` into `out` (waits for the device).
    pub(super) fn download(&mut self, buf: &wgpu::Buffer, out: &mut [f64]) -> Result<(), String> {
        let bytes = (out.len() * self.prec.bytes()) as u64;
        if self.stage_x.is_none() {
            self.stage_x = Some(self.ctx.staging("x-stage", (self.n as u64 + 1) * self.prec.bytes() as u64));
        }
        let stage = self.stage_x.as_ref().unwrap();
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("download") });
        enc.copy_buffer_to_buffer(buf, 0, stage, 0, super::context::round4(bytes));
        self.ctx.submit(enc);
        let raw = read_staging(&self.ctx, stage, bytes as usize)?;
        match self.prec {
            Precision::F64 => {
                for (o, c) in out.iter_mut().zip(raw.chunks_exact(8)) {
                    *o = f64::from_le_bytes(c.try_into().unwrap());
                }
            }
            Precision::F32 => {
                for (o, c) in out.iter_mut().zip(raw.chunks_exact(4)) {
                    *o = f32::from_le_bytes(c.try_into().unwrap()) as f64;
                }
            }
        }
        Ok(())
    }

    /// Write the matrix coefficients to the device (the source is not part of them).
    pub fn load_matrix(&self, a: &LduMatrix) -> Result<(), String> {
        if a.diag.len() != self.n || a.upper.len() != self.mesh.n_internal || a.lower.len() != self.mesh.n_internal {
            return Err(format!(
                "the matrix ({} cells, {} and {} face coefficients) does not belong to the uploaded mesh ({} cells, {} internal faces)",
                a.diag.len(),
                a.upper.len(),
                a.lower.len(),
                self.n,
                self.mesh.n_internal
            ));
        }
        self.write_real(&self.diag, &a.diag);
        self.write_real(&self.upper, &a.upper);
        self.write_real(&self.lower, &a.lower);
        Ok(())
    }

    // ---- ops ---------------------------------------------------------------------------------

    fn bind(&self, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, prm: &wgpu::Buffer) -> wgpu::BindGroup {
        self.bind_with(u, v, w, &self.part, prm)
    }

    /// [`Work::bind`] with `part` (binding 4, the reductions' partial sums) replaced by a buffer of the caller's, for
    /// the kernels of a mixed-precision solve that have no reduction and pass the 32-bit side's scalars through it.
    fn bind_with(&self, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, part: &wgpu::Buffer, prm: &wgpu::Buffer) -> wgpu::BindGroup {
        self.ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("fv-vectors"),
            layout: &self.kernels.bgl0,
            entries: &[
                entry(0, u.unwrap_or(&self.dummy_ro)),
                entry(1, v.unwrap_or(&self.dummy_ro)),
                entry(2, w.unwrap_or(&self.dummy_rw)),
                entry(3, &self.sc),
                entry(4, part),
                entry(5, prm),
            ],
        })
    }

    /// An op of kernel `kernel` on `u`, `v` (read) and `w` (write), unused ones `None`.
    #[allow(clippy::too_many_arguments)]
    pub fn op(&self, kernel: &'static str, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, p: Params, groups: (u32, u32), mat: Option<usize>) -> Op {
        let prm = self.ctx.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some(kernel),
            contents: bytemuck::cast_slice(&p.words()),
            usage: wgpu::BufferUsages::UNIFORM,
        });
        Op { pipe: self.kernels.pipe(kernel), bg0: self.bind(u, v, w, &prm), mat, bg1: None, groups, _params: prm, kernel, items: p.n, level: NO_LEVEL, aux: 0 }
    }

    /// [`Work::op`] with binding 4 (the partial sums) a buffer of the caller's (see `bind_with`).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn op_with_part(&self, kernel: &'static str, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, part: &wgpu::Buffer, p: Params, groups: (u32, u32)) -> Op {
        let prm = self.ctx.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some(kernel),
            contents: bytemuck::cast_slice(&p.words()),
            usage: wgpu::BufferUsages::UNIFORM,
        });
        Op { pipe: self.kernels.pipe(kernel), bg0: self.bind_with(u, v, w, part, &prm), mat: None, bg1: None, groups, _params: prm, kernel, items: p.n, level: NO_LEVEL, aux: 0 }
    }

    /// An op of an AMG kernel (amg.wgsl): group 1 is `level`, a bind group of one level of the hierarchy.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn amg_op(
        &self,
        kernel: &'static str,
        u: Option<&wgpu::Buffer>,
        v: Option<&wgpu::Buffer>,
        w: Option<&wgpu::Buffer>,
        p: Params,
        n_groups: usize,
        level: &wgpu::BindGroup,
    ) -> Op {
        let mut op = self.op(kernel, u, v, w, p, dispatch_dims(self.max_groups, n_groups), None);
        op.bg1 = Some(level.clone());
        op
    }

    /// [`Work::amg_op`] with binding 4 of the vector group (`part`) a buffer of the caller's: the Chebyshev smoother's
    /// direction vector, or the coarse solution the fused prolongation reads.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn amg_op_part(
        &self,
        kernel: &'static str,
        u: Option<&wgpu::Buffer>,
        v: Option<&wgpu::Buffer>,
        w: Option<&wgpu::Buffer>,
        part: &wgpu::Buffer,
        p: Params,
        n_groups: usize,
        level: &wgpu::BindGroup,
    ) -> Op {
        let mut op = self.op_with_part(kernel, u, v, w, part, p, dispatch_dims(self.max_groups, n_groups));
        op.bg1 = Some(level.clone());
        op.aux = (p.b2 != 0) as u8 | ((p.b3 != 0) as u8) << 1;
        op
    }

    /// An element-wise op over the `n` cells: `w = f(u, v, w; sc[i0], sc[i1], sgn)`.
    #[allow(clippy::too_many_arguments)]
    pub fn vec_op(&self, kernel: &'static str, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, i0: u32, i1: u32, sgn: i32, guard: bool) -> Op {
        let p = Params { n: self.n as u32, i0, i1, sgn, guard: guard as u32, ..Default::default() };
        self.op(kernel, u, v, w, p, self.dims, None)
    }

    /// A reduction over the `n` cells into `sc[out]`: `kernel` is `k_dot` (u . v), `k_l1` (sum |u|)
    /// or `k_norm`, followed by the pass that adds the partial sums.
    pub fn reduce_ops(&self, kernel: &'static str, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, out: u32, guard: bool) -> [Op; 2] {
        let first = self.vec_op(kernel, u, v, w, 0, 0, 1, guard);
        let np = self.dims.0 * self.dims.1;
        let fin = self.op("k_final", None, None, None, Params { n: np, i0: out, guard: guard as u32, ..Default::default() }, (1, 1), None);
        [first, fin]
    }

    /// One of the scalar kernels (a single thread that updates the Krylov recurrences).
    pub fn scalar_op(&self, kernel: &'static str) -> Op {
        self.op(kernel, None, None, None, Params { guard: 1, ..Default::default() }, (1, 1), None)
    }

    /// The matrix product `y = A x` (or `y = b - A x` with `residual_b`), one op per chunk of rows.
    pub fn spmv_ops(&self, x: &wgpu::Buffer, y: &wgpu::Buffer, residual_b: Option<&wgpu::Buffer>, guard: bool) -> Vec<Op> {
        self.mesh
            .chunks
            .iter()
            .enumerate()
            .map(|(k, c)| {
                let p = Params { n: c.c1 - c.c0, i0: c.c0, i1: c.e_base, i2: c.f_base, sgn: 1, guard: guard as u32, b0: residual_b.is_some() as u32, ..Default::default() };
                self.op("k_spmv", Some(x), residual_b, Some(y), p, dispatch_dims(self.max_groups, (c.c1 - c.c0) as usize), Some(k))
            })
            .collect()
    }

    /// Encode `ops` into a compute pass.
    pub fn encode(&self, pass: &mut wgpu::ComputePass<'_>, ops: &[Op]) {
        super::context::note_dispatches(ops.len());
        for op in ops {
            pass.set_pipeline(&op.pipe);
            pass.set_bind_group(0, &op.bg0, &[]);
            if let Some(k) = op.mat {
                pass.set_bind_group(1, &self.mats[k], &[]);
            } else if let Some(g) = &op.bg1 {
                pass.set_bind_group(1, g, &[]);
            }
            pass.dispatch_workgroups(op.groups.0, op.groups.1, 1);
        }
    }

    /// Run `ops` once and wait.
    pub fn run(&self, ops: &[Op]) {
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("run") });
        {
            let mut pass = self.ctx.begin_pass(&mut enc);
            self.encode(&mut pass, ops);
        }
        self.ctx.submit(enc);
    }

    // ---- stand-alone operations on host vectors (tests, and callers that do not keep fields on the device) ----

    fn with_vectors(&self, vals: &[(&wgpu::Buffer, &[f64])]) {
        for (b, v) in vals {
            self.write_real(b, v);
        }
    }

    /// `A x` for the matrix loaded last.
    pub fn spmv(&self, x: &[f64]) -> Result<Vec<f64>, String> {
        let y = self.vector("y");
        let xb = self.vector("x-in");
        self.with_vectors(&[(&xb, x)]);
        self.run(&self.spmv_ops(&xb, &y, None, false));
        self.read_real(&y, self.n)
    }

    /// `b - A x` for the matrix loaded last, in one kernel.
    pub fn residual(&self, x: &[f64], b: &[f64]) -> Result<Vec<f64>, String> {
        let (r, xb, bb) = (self.vector("r-out"), self.vector("x-in"), self.vector("b-in"));
        self.with_vectors(&[(&xb, x), (&bb, b)]);
        self.run(&self.spmv_ops(&xb, &r, Some(&bb), false));
        self.read_real(&r, self.n)
    }

    /// `a . b` by the two-pass reduction.
    pub fn dot(&self, a: &[f64], b: &[f64]) -> Result<f64, String> {
        let (ab, bb) = (self.vector("a"), self.vector("b"));
        self.with_vectors(&[(&ab, a), (&bb, b)]);
        self.run(&self.reduce_ops("k_dot", Some(&ab), Some(&bb), None, slot::S0, false));
        Ok(self.read_scalars()?[slot::S0 as usize])
    }

    /// Σ |a|.
    pub fn l1(&self, a: &[f64]) -> Result<f64, String> {
        let ab = self.vector("a");
        self.with_vectors(&[(&ab, a)]);
        self.run(&self.reduce_ops("k_l1", Some(&ab), None, None, slot::S0, false));
        Ok(self.read_scalars()?[slot::S0 as usize])
    }

    /// `y + alpha x`.
    pub fn axpy(&self, alpha: f64, x: &[f64], y: &[f64]) -> Result<Vec<f64>, String> {
        let (xb, yb) = (self.vector("x-in"), self.vector("y-in"));
        self.with_vectors(&[(&xb, x), (&yb, y)]);
        self.write_scalar(slot::S0, alpha);
        self.run(&[self.vec_op("k_axpy", Some(&xb), None, Some(&yb), slot::S0, 0, 1, false)]);
        self.read_real(&yb, self.n)
    }

    /// `x + beta y` (the update of the search direction `p = z + beta p`).
    pub fn xpay(&self, x: &[f64], beta: f64, y: &[f64]) -> Result<Vec<f64>, String> {
        let (xb, yb) = (self.vector("x-in"), self.vector("y-in"));
        self.with_vectors(&[(&xb, x), (&yb, y)]);
        self.write_scalar(slot::S0, beta);
        self.run(&[self.vec_op("k_xpay", Some(&xb), None, Some(&yb), slot::S0, 0, 1, false)]);
        self.read_real(&yb, self.n)
    }

    /// `alpha x`.
    pub fn scale(&self, alpha: f64, x: &[f64]) -> Result<Vec<f64>, String> {
        let xb = self.vector("x-in");
        self.with_vectors(&[(&xb, x)]);
        self.write_scalar(slot::S0, alpha);
        self.run(&[self.vec_op("k_scale", None, None, Some(&xb), slot::S0, 0, 1, false)]);
        self.read_real(&xb, self.n)
    }

    /// A copy of `x` made on the device.
    pub fn copy(&self, x: &[f64]) -> Result<Vec<f64>, String> {
        let (xb, yb) = (self.vector("x-in"), self.vector("y-out"));
        self.with_vectors(&[(&xb, x)]);
        self.run(&[self.vec_op("k_copy", Some(&xb), None, Some(&yb), 0, 0, 1, false)]);
        self.read_real(&yb, self.n)
    }
}

/// The dispatch size for `n` items: a row of workgroups, or a grid when the row would be longer than
/// the device allows. Kernels index with `x + y * num_workgroups.x * WG`.
pub fn dispatch_dims(max_groups: u32, n: usize) -> (u32, u32) {
    let groups = n.div_ceil(WG).max(1) as u64;
    let max = max_groups.max(1) as u64;
    let gx = groups.min(max);
    (gx as u32, groups.div_ceil(gx) as u32)
}
