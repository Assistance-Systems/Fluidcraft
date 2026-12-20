//! AMG for a matrix that lives on the device.
//!
//! The pressure matrices of a solver that runs on the GPU are made there, every outer iteration,
//! and copying one to the host for the CPU's hierarchy would undo what keeping the fields on the
//! device saves. So the hierarchy is split the way [`crate::amg`] splits it:
//!
//! * the **structure** (aggregation, coarse patterns, colouring, the Galerkin sum lists) depends on
//!   the mesh and on which couplings are strong, not on the values. The CPU builds it, from a host
//!   copy of the first matrix (one read-back of its diagonal and its two triangles), exactly as
//!   it does for a host matrix, and the device keeps a copy ([`AmgGpu`]) together with the sum
//!   lists and the flags the aggregation was made for ([`FillG`]);
//! * the **values** are made on the device every solve, from the matrix in the workspace: the fine
//!   level's entries (`f_val0`), the Galerkin sums of the coarse entries down the hierarchy
//!   (`f_galerkin`: every coarse number is one thread's sum over its list, in the CPU's order),
//!   and the row sums and inverse diagonals the cycle reads (`f_ei` for the fine level). A coarse
//!   row's sum is the sum of its members' (`f_esum`, `f_cei`: a piecewise constant prolongation
//!   keeps row sums), and the coarse diagonal follows from it (`f_cdiag`: D = E - the row's
//!   entries), so that nothing in 32-bit numbers cancels a diagonal against its entries the way
//!   the CPU's 64-bit sums may: a pressure matrix with zero-gradient walls has row sums of zero
//!   that 32-bit rounding of `d + sum(a_ij)` would turn into noise on every level. The fine
//!   entries are the CPU's numbers bit for bit, the Galerkin entries of the coarse levels too in
//!   64-bit numbers, the diagonals and row sums agree to rounding. In 32-bit numbers a fine row
//!   sum within 1e-6 of its diagonal (a few ulps of the sum, which is exactly zero for a
//!   zero-gradient row) is taken to be zero, so that the constants stay in the null space of the
//!   pressure matrix of a closed domain (without this the hierarchy of a stiff matrix shifts the
//!   level of the pinned solution by several percent; with it, the 32-bit device path is as
//!   accurate as the host path, see the tests).
//!
//! The CPU's rule for when to build the structure again (`Structure::check`) is applied on the
//! device: a kernel (`f_flags`) counts the fine entries whose strength (`-a_ij >= θ max_k -a_ik`)
//! differs from the one the aggregation was made for, and the rows whose "no off-diagonal entry"
//! flag changed; more than [`FLIP_LIMIT`] of the entries flipped, or any row changed, and the
//! structure is made again from the matrix at hand. The two counters come back with the
//! convergence scalars the solve reads after its set-up, so the check costs no read-back of its own.
//!
//! The coarsest level is solved by a dense matrix-vector product with its inverse (see the `amg`
//! module). Its matrix is small (at most [`AmgSettings::max_coarse`] unknowns, 500 by default):
//! its values come back with the same read-back, the host factorises and inverts it (the CPU's
//! Cholesky, in the same order of operations) and writes the inverse. The hierarchy keeps the
//! input bytes so a new right-hand side can reuse the inverse already on the device. A change
//! of structure drops the key together with its buffer. An exact start skips the factorisation.

use super::amg::{dense_inverse, prog_key, AmgGpu, ProgKey};
use super::context::{read_staging, GpuContext};
use super::field::{DeviceMatrix, GpuArray};
use super::geom::pack;
use super::kernels::{slot, AMG_STORAGE_BUFFERS, N_SCALARS};
use super::krylov::{run_jobs_from, Around, DeviceMethod, Job};
use super::work::{dispatch_dims, Work};
use crate::amg::{self, AmgSettings, Real, FLIP_LIMIT};
use crate::matrix::LduMatrix;
use crate::solve::{Controls, SolveInfo};
use crate::FvMesh;
use rayon::prelude::*;
use std::sync::Arc;
use std::time::Instant;

/// A mesh's owner and neighbour lists on the host: what the CPU's set-up of the hierarchy needs to
/// make the structure for a matrix that is on the device.
#[derive(Clone, Debug)]
pub struct HostTopology {
    pub own: Vec<usize>,
    pub nb: Vec<usize>,
    pub n: usize,
}

impl HostTopology {
    pub fn of(m: &FvMesh) -> HostTopology {
        HostTopology { own: m.mesh.owner().to_vec(), nb: m.mesh.neighbour().to_vec(), n: m.n_cells() }
    }
}

/// One dispatch of a hierarchy-filling kernel (amgfill.wgsl).
pub(super) struct FillOp {
    pipe: wgpu::ComputePipeline,
    bg: wgpu::BindGroup,
    groups: (u32, u32),
    _params: wgpu::Buffer,
}

/// What the device has besides the structure to fill the hierarchy's values.
pub(super) struct FillG {
    /// The refill in order: the fine level, then every level's sums and row sums.
    pub(super) ops: Vec<FillOp>,
    /// The check of the fine level's strong connections.
    pub(super) flags_op: FillOp,
    /// `[matrix unsuitable, strong entries flipped, rows changed, 0]` (unsigned counters).
    pub(super) flags: wgpu::Buffer,
    /// Where the flags and the coarsest level's values are copied to be read.
    stage: wgpu::Buffer,
    /// Slots (entries and diagonal) of the coarsest level, 0 when it has no dense inverse.
    pub(super) coarse_slots: usize,
    pub(super) nnz0: usize,
    /// Buffers behind the bind groups.
    _keep: Vec<wgpu::Buffer>,
}

/// The hierarchy of a matrix on the device: the CPU structure it was made from, its copy on the
/// device and the kernels that fill it.
pub(super) struct DevAmg {
    pub(super) s: amg::Structure,
    pub(super) set: AmgSettings,
    pub(super) g: AmgGpu,
    pub(super) fill: FillG,
    /// The exact inputs of the last inverse uploaded to g.dense. A mixed solve
    /// includes the coarse row sums in this key. Empty until the first upload.
    pub(super) inverse_input: Vec<u8>,
    /// Solves since the structure was made.
    pub(super) solves: usize,
}

impl FillG {
    /// Bytes of the lists and buffers the fill kernels read (Galerkin sums, aggregate members, the fine level's sources).
    pub(super) fn keep_bytes(&self) -> u64 {
        self._keep.iter().map(|b| b.size()).sum()
    }
}

impl DevAmg {
    pub(super) fn fits(&self, st: &AmgSettings) -> bool {
        self.set.theta == st.theta && self.set.max_coarse == st.max_coarse
    }
}

fn u32s(v: &[usize]) -> Vec<u32> {
    v.iter().map(|&x| x as u32).collect()
}

impl Work {
    /// The mesh's owner and neighbour lists, read back from the device (once: kept).
    pub fn read_topology(&mut self) -> Result<Arc<HostTopology>, String> {
        if let Some(t) = &self.topology {
            return Ok(t.clone());
        }
        let m = &self.mesh;
        let words = |buf: &wgpu::Buffer, n: usize| -> Result<Vec<usize>, String> {
            let bytes = self.ctx.read_bytes(buf, 0, (n * 4) as u64)?;
            Ok(bytes.chunks_exact(4).map(|b| u32::from_le_bytes(b.try_into().unwrap()) as usize).collect())
        };
        let t = Arc::new(HostTopology { own: words(&m.owner, m.n_faces)?, nb: words(&m.neighbour, m.n_internal)?, n: self.n });
        self.topology = Some(t.clone());
        Ok(t)
    }

    /// Solve the symmetric `a` (on the device, see [`DeviceMatrix`]) by conjugate gradients
    /// preconditioned with the AMG cycle, from the start vector in `x`, which holds the answer
    /// afterwards. The same cycle, controls, residual and stopping rule as [`Work::pcg_amg`] (the
    /// iteration counts agree with those of the same matrix solved through the host), with the
    /// hierarchy's values made on the device: see the module's documentation. `topo` is the mesh's
    /// topology on the host, for the hierarchy's structure. `Err` when AMG does not suit the matrix
    /// (a row with a non-positive diagonal that couples to others, a non-finite number) or the
    /// device cannot hold the hierarchy.
    pub fn solve_device_amg(&mut self, a: &DeviceMatrix, x: &GpuArray, c: &Controls, st: &AmgSettings, topo: &HostTopology) -> Result<SolveInfo, String> {
        self.solve_device_amg_around(a, x, c, st, topo, &Around::default()).map(|r| r.0)
    }

    /// [`Work::solve_device_amg`] with work of the caller queued around the solve (see [`Around`]):
    /// the solve is two submissions and two waits (the set-up, which the coarsest level's inverse
    /// needs the host for, and the iterations) when the first block of iterations is enough.
    pub(super) fn solve_device_amg_around(&mut self, a: &DeviceMatrix, x: &GpuArray, c: &Controls, st: &AmgSettings, topo: &HostTopology, around: &Around) -> Result<(SolveInfo, Vec<Vec<u8>>), String> {
        let n = self.n;
        self.check_device_args(a, x)?;
        if n == 0 {
            return Ok((SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: true }, Vec::new()));
        }
        if topo.n != n || topo.nb.len() != self.mesh.n_internal {
            return Err(format!("the host topology ({} cells, {} internal faces) is not the mesh of this workspace ({n} cells, {})", topo.n, topo.nb.len(), self.mesh.n_internal));
        }
        if self.ctx.limits.max_storage_buffers_per_shader_stage < AMG_STORAGE_BUFFERS {
            return Err(format!(
                "{} allows {} storage buffers per shader stage; the AMG kernels need {AMG_STORAGE_BUFFERS}",
                self.ctx.adapter_name, self.ctx.limits.max_storage_buffers_per_shader_stage
            ));
        }
        let st = st.clamped();
        let mut times = super::work::AmgTimes::default();
        let t = Instant::now();
        let mut before = around.before;
        let (mut dev, mut fresh) = match self.damg.take() {
            Some(mut d) if d.fits(&st) => {
                d.set = st;
                (d, false)
            }
            _ => {
                // the structure is made from a host copy of the matrix: put it in the workspace
                // (with whatever the caller assembles it by) and read it back
                let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("load-device-matrix") });
                if let Some(b) = before.take() {
                    b(&mut enc);
                }
                self.encode_load(&mut enc, a, x);
                self.ctx.submit(enc);
                (self.build_dev_amg(&st, topo)?, true)
            }
        };
        times.setup = t.elapsed().as_secs_f64();
        let ar = Around { before, after: around.after, extras: around.extras };
        let r = self.solve_amg_loop(&mut dev, &mut fresh, c, &st, topo, &mut times, a, x, &ar);
        match r {
            Ok(res) => {
                dev.solves += 1;
                self.amg_times = times;
                self.damg = Some(dev);
                Ok(res)
            }
            Err(e) => Err(e),
        }
    }

    fn pressure_hierarchy(&mut self, mixed: bool) -> Option<&mut DevAmg> {
        if mixed {
            self.mixed.as_mut()?.w32.damg.as_mut()
        } else {
            self.damg.as_mut()
        }
    }

    /// Only for the immediately following non-orthogonal corrector. The caller
    /// guarantees the same coefficients and no intervening solve. Reload A, b
    /// and x, including the new explicit pressure correction, but keep all level
    /// values, the coarse inverse and the program of the preceding solve.
    pub(super) fn repeat_pressure_amg(
        &mut self, a: &DeviceMatrix, x: &GpuArray, c: &Controls, method: DeviceMethod, around: &Around,
    ) -> Result<Option<(SolveInfo, Vec<Vec<u8>>)>, String> {
        let (mixed, st) = match method {
            DeviceMethod::PcgAmg(s) => (false, s.clamped()),
            DeviceMethod::PcgAmgMixed(s) => (self.prec == super::Precision::F64, s.clamped()),
            _ => return Ok(None),
        };
        self.check_device_args(a, x)?;
        let Some(d) = self.pressure_hierarchy(mixed) else { return Ok(None) };
        // A direct level may have switched to sweeps (singular or no inverse
        // built at startup). In that case take the ordinary setup path.
        if d.solves == 0 || d.set != st || d.g.prog.as_ref().is_none_or(|(key, _)| *key != prog_key(&st, d.s.direct)) {
            return Ok(None);
        }
        let cached = d.g.prog.take().unwrap();
        let t = Instant::now();
        let job = Job { prog: &cached.1, c: *c, mean: None, load: Some((a, x)), store: Some(x) };
        // No host decision about coarsening is needed. Queue the residual
        // and first CG block together, with the usual ACTIVE guards.
        let result = run_jobs_from(&mut [&mut *self], &[job], around, None);
        let elapsed = t.elapsed().as_secs_f64();
        let d = self.pressure_hierarchy(mixed).unwrap();
        d.g.prog = Some(cached);
        let (mut infos, extras) = result?;
        d.solves += 1;
        amg::note(|t| t.solves += 1);
        self.amg_times = super::work::AmgTimes { solve: elapsed, ..Default::default() };
        Ok(Some((infos.remove(0), extras)))
    }

    /// The number of the CPU structure the hierarchy of the last [`Work::solve_device_amg`] was
    /// made from (`None` before the first). It changes when the structure is built again.
    pub fn damg_structure(&self) -> Option<u64> {
        self.damg.as_ref().map(|d| d.s.id)
    }

    /// Solves the current device hierarchy has served.
    pub fn damg_solves(&self) -> usize {
        self.damg.as_ref().map_or(0, |d| d.solves)
    }

    /// Dispatches in one CG iteration of the device hierarchy's program (0 before the first solve).
    pub fn damg_dispatches(&self) -> usize {
        self.damg.as_ref().and_then(|d| d.g.prog.as_ref()).map_or(0, |(_, p)| p.dispatches_per_iteration())
    }

    /// The structure and its copy on the device, made from the matrix in the workspace (read back:
    /// its diagonal and its two triangles).
    pub(super) fn build_dev_amg(&self, st: &AmgSettings, topo: &HostTopology) -> Result<DevAmg, String> {
        let (n, ni) = (self.n, self.mesh.n_internal);
        let a = LduMatrix { diag: self.read_real(&self.diag, n)?, upper: self.read_real(&self.upper, ni)?, lower: self.read_real(&self.lower, ni)?, source: Vec::new() };
        if !amg::suitable(&a) {
            amg::note(|t| t.fallbacks += 1);
            return Err(super::AMG_UNSUITABLE.into());
        }
        let s = amg::Structure::build_topology(&a, &topo.own, &topo.nb, topo.n, st).ok_or("AMG does not suit this matrix (a mesh too big for 32-bit indices, or the matrix does not belong to the mesh)")?;
        let nl = s.levels.last().map_or(0, |l| l.pat.n);
        let (levels, complexity, direct) = (s.levels.len(), s.complexity(), s.direct);
        amg::note(|t| {
            t.setups += 1;
            t.levels = levels;
            t.complexity = complexity;
            t.coarsest = nl;
            t.direct = direct;
        });
        let mut g = self.upload_amg(&s)?;
        if s.direct {
            self.ensure_dense(&mut g, nl)?;
        }
        let fill = self.upload_fill(&s, &g)?;
        Ok(DevAmg { s, set: *st, g, fill, inverse_input: Vec::new(), solves: 0 })
    }

    fn fill_op(&self, kernel: &'static str, bind: [&wgpu::Buffer; 5], flags: &wgpu::Buffer, p: [u32; 4]) -> FillOp {
        let l = self.kernels.fill_layouts();
        let params = self.ctx.uniform(kernel, &p);
        let bg = self.ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some(kernel),
            layout: &l.bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: bind[0].as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: bind[1].as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: bind[2].as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: bind[3].as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: bind[4].as_entire_binding() },
                wgpu::BindGroupEntry { binding: 5, resource: flags.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 6, resource: params.as_entire_binding() },
            ],
        });
        FillOp { pipe: self.kernels.pipe(kernel), bg, groups: dispatch_dims(self.max_groups, p[0] as usize), _params: params }
    }

    /// The sum lists, the fine level's sources and flags, and the kernels' bind groups for the
    /// hierarchy `g` of structure `s`.
    fn upload_fill(&self, s: &amg::Structure, g: &AmgGpu) -> Result<FillG, String> {
        let ctx: &Arc<GpuContext> = &self.ctx;
        let rs = self.prec.bytes() as u64;
        let limit = ctx.max_binding_bytes();
        let nl = s.levels.len();
        // a level's values are bound whole by the sums
        for (l, lv) in g.levels.iter().enumerate() {
            let bytes = (s.levels[l].pat.nnz() + lv.n) as u64 * rs;
            if bytes > limit {
                return Err(format!(
                    "level {l} of the AMG hierarchy has {} MiB of values, over the {} MiB a shader binds in one buffer on {}: use the host matrix path or a smaller mesh",
                    bytes >> 20,
                    limit >> 20,
                    ctx.adapter_name
                ));
            }
        }
        let flags = ctx.storage("amg-flags", 16);
        let dummy_r = &self.dummy_ro;
        let dummy_w = ctx.storage("amg-fill-scratch", 16);
        let mut keep = vec![dummy_w.clone()];
        let mut ops = Vec::new();

        let (src0, iso0, strong0, theta) = s.fine_flags();
        let (n0, nnz0) = (s.levels[0].pat.n, s.levels[0].pat.nnz());
        let src_b = ctx.storage_from("amg-src0", bytemuck::cast_slice(src0));
        let l0 = &g.levels[0];
        ops.push(self.fill_op("f_val0", [&src_b, dummy_r, &self.upper, &self.lower, &l0.val], &flags, [nnz0 as u32, 0, 0, 0]));
        ops.push(self.fill_op("f_copy", [dummy_r, dummy_r, &self.diag, dummy_r, &l0.val], &flags, [n0 as u32, nnz0 as u32, 0, 0]));
        let ei = |w: &Work, ops: &mut Vec<FillOp>, l: usize| {
            let (lv, pat) = (&g.levels[l], &s.levels[l].pat);
            ops.push(w.fill_op("f_ei", [&lv.start, dummy_r, &lv.val, dummy_r, &lv.ei], &flags, [pat.n as u32, pat.nnz() as u32, 0, 0]));
        };
        ei(self, &mut ops, 0);
        for l in 0..nl {
            let Some(tr) = &s.levels[l].tr else { continue };
            let (cp, cl) = (&s.levels[l + 1].pat, &g.levels[l + 1]);
            let gst = ctx.storage_from("amg-gstart", bytemuck::cast_slice(&u32s(&tr.gstart)));
            let gix = ctx.storage_from("amg-gidx", bytemuck::cast_slice(&tr.gidx));
            let mst = ctx.storage_from("amg-mstart", bytemuck::cast_slice(&u32s(&tr.mstart)));
            let mem = ctx.storage_from("amg-members", bytemuck::cast_slice(&tr.members));
            let esum = ctx.storage("amg-esum", (cp.n.max(1) * self.prec.bytes()) as u64);
            // the coarse entries are Galerkin sums; the row sums are the sums of the fine rows'
            // (no cancellation), and the diagonal follows from them: D = E - the row's entries
            ops.push(self.fill_op("f_galerkin", [&gst, &gix, &g.levels[l].val, dummy_r, &cl.val], &flags, [cp.nnz() as u32, 0, 0, 0]));
            ops.push(self.fill_op("f_esum", [&mst, &mem, &g.levels[l].ei, dummy_r, &esum], &flags, [cp.n as u32, 0, 0, 0]));
            ops.push(self.fill_op("f_cdiag", [&cl.start, dummy_r, &esum, dummy_r, &cl.val], &flags, [cp.n as u32, cp.nnz() as u32, 0, 0]));
            ops.push(self.fill_op("f_cei", [&cl.start, dummy_r, &cl.val, &esum, &cl.ei], &flags, [cp.n as u32, cp.nnz() as u32, 0, 0]));
            keep.extend([gst, gix, mst, mem, esum]);
        }

        // the flags the aggregation was made for, as bits: the strong entries, then the rows
        // without entries
        let words_e = nnz0.div_ceil(32);
        let words_r = n0.div_ceil(32);
        let mut bits = vec![0u32; (words_e + words_r).max(1)];
        for (k, &f) in strong0.iter().enumerate() {
            if f != 0 {
                bits[k >> 5] |= 1 << (k & 31);
            }
        }
        for (i, &f) in iso0.iter().enumerate() {
            if f != 0 {
                bits[words_e + (i >> 5)] |= 1 << (i & 31);
            }
        }
        let bits_b = ctx.storage_from("amg-flag-bits", bytemuck::cast_slice(&bits));
        let theta_b = ctx.storage_from("amg-theta", &pack(self.prec, &[theta]));
        let flags_op = self.fill_op("f_flags", [&l0.start, &bits_b, &l0.val, &theta_b, &dummy_w], &flags, [n0 as u32, 0, words_e as u32, 0]);
        keep.push(src_b);
        keep.push(bits_b);
        keep.push(theta_b);

        let last = &s.levels[nl - 1].pat;
        let coarse_slots = if s.direct { last.nnz() + last.n } else { 0 };
        // the scalars, the flags and the coarsest level's values: one read-back
        let stage = ctx.staging("amg-fill-stage", (N_SCALARS as u64 * rs).next_multiple_of(16) + 16 + coarse_slots as u64 * rs);
        keep.push(flags.clone());
        Ok(FillG { ops, flags_op, flags, stage, coarse_slots, nnz0, _keep: keep })
    }

    pub(super) fn encode_fill(pass: &mut wgpu::ComputePass<'_>, ops: &[&FillOp]) {
        super::context::note_dispatches(ops.len());
        for op in ops {
            pass.set_pipeline(&op.pipe);
            pass.set_bind_group(0, &op.bg, &[]);
            pass.dispatch_workgroups(op.groups.0, op.groups.1, 1);
        }
    }

    /// The solve proper: make the values, run the set-up and the initial residual (one submission),
    /// read the convergence scalars, the flags and the coarsest level's values (one read-back),
    /// rebuild the structure if the flags say so, put the coarsest inverse on the device and run the
    /// iterations (blocks, one submission and read-back each).
    #[allow(clippy::too_many_arguments)]
    fn solve_amg_loop(&mut self, dev: &mut DevAmg, fresh: &mut bool, c: &Controls, st: &AmgSettings, topo: &HostTopology, times: &mut super::work::AmgTimes, a: &DeviceMatrix, x: &GpuArray, around: &Around) -> Result<(SolveInfo, Vec<Vec<u8>>), String> {
        let rs = self.prec.bytes();
        let sbytes = (N_SCALARS * rs).next_multiple_of(16);
        let mut before = around.before;
        for attempt in 0..2 {
            let direct = dev.s.direct;
            let set = *st;
            // optimistic: the coarsest matrix factorises (it does unless it is singular)
            self.ensure_poly(&mut dev.g, &set);
            let key: ProgKey = prog_key(&set, direct);
            let prog = match dev.g.prog.take() {
                Some((k, p)) if k == key => p,
                _ => self.build_pcg_amg(&dev.g, &set, direct),
            };
            self.write_template(&prog, c, None);
            let t = Instant::now();
            let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("amg-fill-and-setup") });
            if let Some(b) = before.take() {
                b(&mut enc);
            }
            enc.copy_buffer_to_buffer(&self.sc_init, 0, &self.sc, 0, (N_SCALARS * rs) as u64);
            enc.clear_buffer(&dev.fill.flags, 0, None);
            self.encode_load(&mut enc, a, x);
            {
                let mut pass = self.ctx.begin_pass(&mut enc);
                self.encode(&mut pass, &prog.mean);
                let mut fills: Vec<&FillOp> = dev.fill.ops.iter().collect();
                if !*fresh {
                    fills.insert(2, &dev.fill.flags_op);
                }
                Self::encode_fill(&mut pass, &fills);
                self.encode(&mut pass, &prog.setup);
            }
            // the numbers of the fused coarse levels into their pack
            self.encode_fused_values(&mut enc, &dev.g);
            // one staging buffer: the scalars, the flags, the coarsest level's values
            enc.copy_buffer_to_buffer(&self.sc, 0, &dev.fill.stage, 0, (N_SCALARS * rs) as u64);
            let coarse_bytes = (dev.fill.coarse_slots * rs) as u64;
            enc.copy_buffer_to_buffer(&dev.fill.flags, 0, &dev.fill.stage, sbytes as u64, 16);
            if coarse_bytes > 0 {
                let last = dev.g.levels.last().unwrap();
                enc.copy_buffer_to_buffer(&last.val, 0, &dev.fill.stage, sbytes as u64 + 16, super::context::round4(coarse_bytes));
            }
            self.ctx.submit(enc);
            let raw = read_staging(&self.ctx, &dev.fill.stage, sbytes + 16 + coarse_bytes as usize)?;
            times.fill = t.elapsed().as_secs_f64();
            let sc = self.decode_scalars(&raw[..N_SCALARS * rs]);
            let word = |i: usize| u32::from_le_bytes(raw[sbytes + 4 * i..sbytes + 4 * i + 4].try_into().unwrap());
            if word(0) != 0 {
                amg::note(|t| t.fallbacks += 1);
                return Err("AMG does not suit this matrix (a coarse level without a positive diagonal)".into());
            }
            if !*fresh {
                let (flips, iso) = (word(1) as f64, word(2));
                // the CPU's rule: the structure is made again when a row's "no off-diagonal entries" changed
                // or more than FLIP_LIMIT of the fine entries changed from strong to weak or back
                if iso != 0 || flips > FLIP_LIMIT * dev.fill.nnz0.max(1) as f64 {
                    if attempt == 1 {
                        return Err("the AMG structure was rebuilt twice in one solve".into());
                    }
                    let t = Instant::now();
                    *dev = self.build_dev_amg(st, topo)?;
                    times.setup += t.elapsed().as_secs_f64();
                    *fresh = true;
                    continue;
                }
                amg::note(|t| t.refills += 1);
            }
            amg::note(|t| t.solves += 1);
            // converged by the start vector (or no iterations allowed): the device has stopped itself
            let converged = sc[slot::ACTIVE as usize] == 0.0;
            let mut prog = prog;
            let input = &raw[sbytes + 16..sbytes + 16 + coarse_bytes as usize];
            let mut dense = direct && !input.is_empty() && dev.inverse_input.as_slice() == input;
            if direct && !converged && !dense {
                let t = Instant::now();
                let nl = dev.g.levels.last().map_or(0, |l| l.n);
                let slots: Vec<f64> = match self.prec {
                    super::Precision::F64 => input.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect(),
                    super::Precision::F32 => input.chunks_exact(4).map(|b| f32::from_le_bytes(b.try_into().unwrap()) as f64).collect(),
                };
                if let Some(chol) = amg::factor_coarsest(&dev.s.levels.last().unwrap().pat, slots) {
                    let inv = dense_inverse(nl, &chol);
                    let buf = &dev.g.dense.as_ref().ok_or("no dense buffer")?.0;
                    match self.prec {
                        super::Precision::F64 => self.ctx.write(buf, 0, bytemuck::cast_slice(&inv)),
                        super::Precision::F32 => {
                            let v: Vec<f32> = inv.par_iter().map(|&x| <f32 as Real>::from_f64(x)).collect();
                            self.ctx.write(buf, 0, bytemuck::cast_slice(&v));
                        }
                    }
                    input.clone_into(&mut dev.inverse_input);
                    dense = true;
                }
                times.inverse = t.elapsed().as_secs_f64();
            }
            if dense != direct {
                // the coarsest matrix is singular: its solve is the symmetric sweeps
                prog = self.build_pcg_amg(&dev.g, &set, dense);
            }
            let t = Instant::now();
            let job = Job { prog: &prog, c: *c, mean: None, load: None, store: Some(x) };
            let r = run_jobs_from(&mut [&mut *self], &[job], &Around { before: None, after: around.after, extras: around.extras }, Some(vec![sc]));
            times.solve = t.elapsed().as_secs_f64();
            dev.g.prog = Some((prog_key(&set, dense), prog));
            let (mut infos, extras) = r?;
            return Ok((infos.remove(0), extras));
        }
        Err("the AMG structure was rebuilt twice in one solve".into())
    }
}
