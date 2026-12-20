//! The pressure solve in mixed precision: a 64-bit CG with a 32-bit multigrid cycle.
//!
//! A pressure equation of a flow solver on the device (the p_rgh equation of a free surface, with a
//! density ratio of 800 across the surface) has to be solved to a 64-bit tolerance (1e-12 absolute in the
//! normalised residual of [`crate::solve`]): 32-bit residuals do not go below about 1e-7, a
//! solver that runs entirely in 32-bit numbers stops there and the physics of the step is wrong (the
//! `--gpu-f32` run of the `kcs` example). But about four fifths of the time of such a solve is the
//! multigrid cycle that preconditions the CG, and the cycle is bound by the memory it reads: the
//! entries of the matrices on every level (a column index and a value), the vectors, the sweeps' gathers.
//! [`DeviceMethod::PcgAmgMixed`] therefore keeps what decides the answer in 64-bit numbers and
//! runs only the cycle in 32 bits:
//!
//! * **64 bits**: the matrix as the operators assemble it, the solution `x`, the residual `r`
//!   (recomputed by the recurrence `r -= alpha q` and normalised exactly as in a solve of
//!   [`DeviceMethod::PcgAmg`]), the products `q = A p`, the dot products and the scalars of the
//!   recurrences, so the solve stops on the 64-bit residual and the stopping rule is the same.
//! * **32 bits**: the preconditioner `z = B r`. In every iteration the residual is converted down
//!   (`m_down_r`), the cycle of the hierarchy in 32-bit numbers runs on it (the very kernels of a
//!   32-bit workspace: sweeps, residual, restriction, prolongation, the fused coarse levels, the
//!   dense coarsest solve), and the correction is converted up (`m_up`).
//!
//! An iteration is the 64-bit CG's (8 dispatches with the Krylov kernels fused, 10 with the
//! flexible recurrence) plus the conversions (2), plus the cycle's dispatches, which are the same
//! number as the 64-bit cycle's. The host's cost is the 64-bit solve's: the first submission (the
//! matrix to 32 bits, the hierarchy's values, the initial residual) is read back once for the
//! coarsest matrix and the rebuild decision, the iterations follow in blocks with one read-back each
//! (see [`DeviceMethod::PcgAmg`] and the `amgdev` module).
//!
//! # The 32-bit side
//!
//! `MixedSide` is a 32-bit [`Work`] on the same mesh and the same device (the mesh's topology buffers
//! are the 64-bit workspace's: `GpuMesh` is the same `Arc`, nothing is uploaded twice). It holds the
//! 32-bit copy of the matrix (`diag`, `upper`, `lower`: made from the 64-bit ones by the conversion
//! kernel `m_down` at the start of every solve, in the same submission as the hierarchy's fill), the
//! hierarchy of [`amgdev`](super::amgdev) in 32-bit numbers (structure from the CPU's set-up of a host copy
//! of the first matrix, made as for [`DeviceMethod::PcgAmg`] with the 32-bit numbers read back, then
//! kept by the rule of `Structure::check`), and the cycle's work vectors; its `r` is the cycle's
//! right-hand side and its `x` the cycle's solution. The hierarchy's values are the 32-bit device path's
//! (fine entries copied, the Galerkin sums of the coarse entries, row sums and inverse diagonals made
//! in 32-bit numbers, a fine row sum within 1e-6 of its diagonal taken to be zero: see `amgdev`), made
//! from the 32-bit copy of the matrix. They are made in 32 bits rather than summed in 64 and converted
//! (as the CPU's mixed mode does) because the sums of a pressure matrix are sums of numbers of one sign
//! (an M-matrix: no cancellation, a few ulps of error, not more than the 32-bit copy of the entries
//! has already), which saves the 64-bit hierarchy's values on the device (the 64-bit sums read a
//! 64-bit level and write a 64-bit one, on a GPU that has 1/64 of the 32-bit rate for 64-bit
//! arithmetic) and the conversion of every level. The coarsest matrix comes back as 32-bit numbers, the host
//! factorises and inverts it in 64 bits and writes the inverse in 32 bits, as the 32-bit path does.
//!
//! # Scale and flexibility
//!
//! The cycle is linear, so the residual is scaled on the way down by its 1-norm (the number the CG's last
//! pass left in `sc[RAW]`) and the correction on the way up by the same: the 32-bit numbers of the cycle are
//! of order 1/n whatever the units of the equation and however far the iteration has converged (a residual
//! of 1e-30 is a number of 32-bit range, a residual of 1e40 is not). The scale is a number of the iteration
//! before, which the 64-bit CG has on the device already, so no reduction and no read-back is added.
//!
//! The 32-bit cycle is a symmetric positive-definite operator only to the rounding of its arithmetic
//! (1e-7 relative), and the CG runs to 1e-12: the recurrence is the flexible one (Polak–Ribière: `beta =
//! (r . z - r . z_old) / (r_old . z_old)`), which does not need the orthogonality of the residuals that the
//! rounding of the preconditioner spoils. It costs a vector copy and a dot product per iteration.
//!
//! # What is measured
//!
//! * Per iteration the cycle reads the matrices of the levels (index and value, 8 bytes per entry in 32 bits
//!   against 12 in 64) and moves vectors of half the width: [`Work::mixed_cycle_bytes`] and
//!   [`Work::damg_cycle_bytes`] give the model's bytes per cycle for both hierarchies (an estimate: the
//!   gathers of neighbours' values are taken to come from the cache). It gives the 32-bit cycle 0.61 to 0.63 of the
//!   64-bit cycle's bytes where the two hierarchies have the same levels (0.33 in the case above, where the dense
//!   inverse of the coarsest level of the 64-bit hierarchy, visited 8 times by a W cycle, is most of its bytes).
//!   The CG's own vectors and matrix product stay in 64 bits and the conversions are added, so an iteration as a
//!   whole moves fewer bytes by less than the cycle does: roughly 0.75 of the 64-bit iteration's if the cycle is
//!   four fifths of what an iteration moves (an estimate by hand from the model, not a measurement on a device).
//! * The hierarchy takes 0.54 to 0.76 of the memory in 32 bits ([`Work::mixed_hierarchy_bytes`],
//!   [`Work::damg_hierarchy_bytes`]; box meshes and the two-phase and flow examples measured); the 32-bit side's
//!   workspace (a copy of the matrix and a few vectors, [`Work::mixed_workspace_bytes`]) adds 0.1 to 0.2 of the
//!   64-bit hierarchy's size, so the memory of the mixed solve is 0.65 to 0.95 of the 64-bit solve's. The two
//!   hierarchies are made from the 64-bit matrix and from its 32-bit copy, and where a strength-of-connection
//!   decision rests on the last bits the aggregations differ (a coarsest level of 197 unknowns against 452 in one
//!   measured case, an iteration more or less), which is part of the spread of the numbers.

use super::amg::{dense_inverse, prog_key, AmgGpu, ProgKey};
use super::amgdev::{DevAmg, HostTopology};
use super::context::{read_staging, GpuContext, Precision};
use super::field::{DeviceMatrix, GpuArray};
use super::kernels::{slot, Kernels, AMG_STORAGE_BUFFERS, N_SCALARS};
use super::krylov::{run_jobs_from, Around, Job, Prog};
use super::work::{dispatch_dims, AmgTimes, Op, Params, Work};
use crate::amg::{self, AmgSettings, FLIP_LIMIT};
use crate::solve::{Controls, SolveInfo};
use std::sync::Arc;
use std::time::Instant;

/// The 32-bit side of a mixed-precision solve of a 64-bit workspace.
pub(super) struct MixedSide {
    /// A 32-bit workspace on the same mesh: the matrix in 32 bits, the hierarchy (`damg`), the cycle's
    /// right-hand side `r` and solution `x`.
    pub(super) w32: Work,
    /// The 64-bit workspace's `diag`, `upper` and `lower` into the 32-bit side's.
    down: Vec<Op>,
    /// The staging buffer of the first submission (the 64-bit scalars, the flags, the coarsest level's
    /// 32-bit values and row sums) and its size in bytes.
    stage: Option<(usize, wgpu::Buffer)>,
}

impl Work {
    /// The 32-bit workspace, the kernels (compiled once per 64-bit workspace) and the conversions of the matrix.
    fn make_mixed_side(&self) -> Result<Box<MixedSide>, String> {
        let ctx: &Arc<GpuContext> = &self.ctx;
        let k32 = Arc::new(Kernels::new(ctx, Precision::F32)?);
        let mut w32 = Work::with_max_groups(ctx, &k32, &self.mesh, self.max_groups)?;
        w32.fuse = self.fuse;
        w32.dispatch_options = self.dispatch_options;
        // the cycle's guarded kernels read `ACTIVE` (kept up to date by the conversion of the residual), the
        // W and F cycles' additions `ONE`
        w32.write_scalar(slot::ACTIVE, 1.0);
        w32.write_scalar(slot::ONE, 1.0);
        let (n, ni) = (self.n, self.mesh.n_internal);
        let down = [(&self.diag, &w32.diag, n), (&self.upper, &w32.upper, ni), (&self.lower, &w32.lower, ni)]
            .into_iter()
            .map(|(from, to, len)| self.op("m_down", Some(from), None, Some(to), Params { n: len as u32, ..Default::default() }, dispatch_dims(self.max_groups, len), None))
            .collect();
        Ok(Box::new(MixedSide { w32, down, stage: None }))
    }

    /// [`Work::solve_device_amg_around`] with the cycle in 32-bit numbers (see the module's documentation): the
    /// 64-bit CG of the matrix `a`, from the start vector in `x`, which holds the answer afterwards. A 32-bit
    /// workspace has a 32-bit cycle already and solves as [`Work::solve_device_amg_around`] does.
    pub(super) fn solve_device_amg_mixed_around(&mut self, a: &DeviceMatrix, x: &GpuArray, c: &Controls, st: &AmgSettings, topo: &HostTopology, around: &Around) -> Result<(SolveInfo, Vec<Vec<u8>>), String> {
        if self.prec != Precision::F64 {
            return self.solve_device_amg_around(a, x, c, st, topo, around);
        }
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
        let mut side = match self.mixed.take() {
            Some(s) => s,
            None => self.make_mixed_side()?,
        };
        let r = self.mixed_solve(&mut side, a, x, c, &st.clamped(), topo, around);
        self.mixed = Some(side);
        r
    }

    /// The 64-bit CG with the 32-bit cycle's program: the iterations' dispatches in the order of the
    /// 64-bit flexible CG, the residual converted down, the cycle of `g` in 32-bit numbers (on `w32`'s
    /// vectors), the correction converted up.
    fn build_mixed_pcg(&self, w32: &Work, g: &AmgGpu, st: &AmgSettings, dense: bool) -> Prog {
        let n = self.n as u32;
        // `AmgSettings::fuse_convert`: the conversion up is part of the kernel of the flexible CG's dot products (krylov.rs)
        let fused = st.fuse_convert && self.fuse.krylov;
        self.build_pcg_with_cycle(None, true, fused.then_some(&w32.x), &|z| {
            let down = self.op_with_part("m_down_r", Some(&self.r), None, Some(&w32.r), &w32.sc, Params { n, guard: 1, ..Default::default() }, self.dims);
            let mut ops = vec![down];
            ops.extend(w32.amg_cycle_ops(g, &w32.x, st, dense));
            if !fused {
                ops.push(self.op("m_up", Some(&w32.x), None, Some(z), Params { n, guard: 1, ..Default::default() }, self.dims, None));
            }
            ops
        })
    }

    /// The solve: [`Work::solve_amg_loop`] with the hierarchy on the 32-bit side (see the `amgdev` module for the
    /// structure of the loop).
    #[allow(clippy::too_many_arguments)]
    fn mixed_solve(&mut self, side: &mut MixedSide, a: &DeviceMatrix, x: &GpuArray, c: &Controls, st: &AmgSettings, topo: &HostTopology, around: &Around) -> Result<(SolveInfo, Vec<Vec<u8>>), String> {
        let mut times = AmgTimes::default();
        let t = Instant::now();
        let mut before = around.before;
        let MixedSide { w32, down, stage } = side;
        let (mut dev, mut fresh) = match w32.damg.take() {
            Some(mut d) if d.fits(st) => {
                d.set = *st;
                (d, false)
            }
            _ => {
                // the structure is made from a host copy of the matrix in 32 bits: make it in the 32-bit
                // side (with whatever the caller assembles the 64-bit one by) and read it back
                let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("load-device-matrix-mixed") });
                if let Some(b) = before.take() {
                    b(&mut enc);
                }
                self.encode_load(&mut enc, a, x);
                {
                    let mut pass = self.ctx.begin_pass(&mut enc);
                    self.encode(&mut pass, down);
                }
                self.ctx.submit(enc);
                (w32.build_dev_amg(st, topo)?, true)
            }
        };
        times.setup = t.elapsed().as_secs_f64();
        let rs = self.prec.bytes();
        let sbytes = (N_SCALARS * rs).next_multiple_of(16);
        for attempt in 0..2 {
            let direct = dev.s.direct;
            let set = *st;
            w32.ensure_poly(&mut dev.g, &set);
            let key: ProgKey = prog_key(&set, direct);
            let prog = match dev.g.prog.take() {
                Some((k, p)) if k == key => p,
                _ => self.build_mixed_pcg(w32, &dev.g, &set, direct),
            };
            self.write_template(&prog, c, None);
            // the scalars of the 64-bit method, the flags, the coarsest level's 32-bit values and its row sums: one staging buffer
            let n_coarse = dev.g.levels.last().map_or(0, |l| l.n);
            let coarse_bytes = dev.fill.coarse_slots * 4;
            let sums_bytes = if coarse_bytes > 0 { 2 * n_coarse * 4 } else { 0 };
            let stage_bytes = sbytes + 16 + coarse_bytes + sums_bytes;
            if stage.as_ref().is_none_or(|(bytes, _)| *bytes != stage_bytes) {
                *stage = Some((stage_bytes, self.ctx.staging("mixed-fill-stage", stage_bytes as u64)));
            }
            let stage_buf = &stage.as_ref().unwrap().1;
            let t = Instant::now();
            let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("amg-mixed-fill-and-setup") });
            if let Some(b) = before.take() {
                b(&mut enc);
            }
            enc.copy_buffer_to_buffer(&self.sc_init, 0, &self.sc, 0, (N_SCALARS * rs) as u64);
            enc.clear_buffer(&dev.fill.flags, 0, None);
            self.encode_load(&mut enc, a, x);
            {
                let mut pass = self.ctx.begin_pass(&mut enc);
                self.encode(&mut pass, &prog.mean);
                self.encode(&mut pass, down);
                let mut fills: Vec<&super::amgdev::FillOp> = dev.fill.ops.iter().collect();
                if !fresh {
                    fills.insert(2, &dev.fill.flags_op);
                }
                Work::encode_fill(&mut pass, &fills);
                self.encode(&mut pass, &prog.setup);
            }
            w32.encode_fused_values(&mut enc, &dev.g);
            enc.copy_buffer_to_buffer(&self.sc, 0, stage_buf, 0, (N_SCALARS * rs) as u64);
            enc.copy_buffer_to_buffer(&dev.fill.flags, 0, stage_buf, sbytes as u64, 16);
            if coarse_bytes > 0 {
                let last = dev.g.levels.last().unwrap();
                enc.copy_buffer_to_buffer(&last.val, 0, stage_buf, sbytes as u64 + 16, super::context::round4(coarse_bytes as u64));
                enc.copy_buffer_to_buffer(&last.ei, 0, stage_buf, (sbytes + 16 + coarse_bytes) as u64, sums_bytes as u64);
            }
            self.ctx.submit(enc);
            let raw = read_staging(&self.ctx, stage_buf, stage_bytes)?;
            times.fill = t.elapsed().as_secs_f64();
            let sc = self.decode_scalars(&raw[..N_SCALARS * rs]);
            let word = |i: usize| u32::from_le_bytes(raw[sbytes + 4 * i..sbytes + 4 * i + 4].try_into().unwrap());
            if word(0) != 0 {
                amg::note(|t| t.fallbacks += 1);
                return Err("AMG does not suit this matrix (a coarse level without a positive diagonal)".into());
            }
            if !fresh {
                let (flips, iso) = (word(1) as f64, word(2));
                // the CPU's rule (see amgdev): the structure is made again when a row's "no off-diagonal entries"
                // changed or more than FLIP_LIMIT of the fine entries changed from strong to weak or back
                if iso != 0 || flips > FLIP_LIMIT * dev.fill.nnz0.max(1) as f64 {
                    if attempt == 1 {
                        return Err("the AMG structure was rebuilt twice in one solve".into());
                    }
                    let t = Instant::now();
                    dev = w32.build_dev_amg(st, topo)?;
                    times.setup += t.elapsed().as_secs_f64();
                    fresh = true;
                    continue;
                }
                amg::note(|t| t.refills += 1);
            }
            amg::note(|t| t.solves += 1);
            // converged by the start vector (or no iterations allowed): the device has stopped itself
            let converged = sc[slot::ACTIVE as usize] == 0.0;
            let mut prog = prog;
            // The mixed factorisation rebuilds the diagonal from the row sums.
            // They follow the entries in this read-back and must match too.
            let input = &raw[sbytes + 16..stage_bytes];
            let mut dense = direct && !input.is_empty() && dev.inverse_input.as_slice() == input;
            if direct && !converged && !dense {
                let t = Instant::now();
                let nl = n_coarse;
                let f32s = |bytes: &[u8]| -> Vec<f64> { bytes.chunks_exact(4).map(|b| f32::from_le_bytes(b.try_into().unwrap()) as f64).collect() };
                let slots = f32s(&input[..coarse_bytes]);
                let sums = f32s(&input[coarse_bytes..]);
                let pat = &dev.s.levels.last().unwrap().pat;
                let dense_a = coarsest_matrix(nl, &pat.start, &pat.col, &slots, &sums);
                if let Some(chol) = amg::factor_dense(nl, dense_a) {
                    let inv = dense_inverse(nl, &chol);
                    let v: Vec<f32> = inv.iter().map(|&x| x as f32).collect();
                    let buf = &dev.g.dense.as_ref().ok_or("no dense buffer")?.0;
                    self.ctx.write(buf, 0, bytemuck::cast_slice(&v));
                    input.clone_into(&mut dev.inverse_input);
                    dense = true;
                }
                times.inverse = t.elapsed().as_secs_f64();
            }
            if dense != direct {
                // the coarsest matrix is singular: its solve is the symmetric sweeps
                prog = self.build_mixed_pcg(w32, &dev.g, &set, dense);
            }
            let t = Instant::now();
            let job = Job { prog: &prog, c: *c, mean: None, load: None, store: Some(x) };
            let r = run_jobs_from(&mut [&mut *self], &[job], &Around { before: None, after: around.after, extras: around.extras }, Some(vec![sc]));
            times.solve = t.elapsed().as_secs_f64();
            dev.g.prog = Some((prog_key(&set, dense), prog));
            dev.solves += 1;
            w32.damg = Some(dev);
            self.amg_times = times;
            let (mut infos, extras) = r?;
            return Ok((infos.remove(0), extras));
        }
        Err("the AMG structure was rebuilt twice in one solve".into())
    }

    /// Dispatches in one CG iteration of the mixed-precision program (0 before the first mixed solve): the 64-bit
    /// CG's, the two conversions and the 32-bit cycle's.
    pub fn mixed_dispatches(&self) -> usize {
        self.mixed.as_ref().map_or(0, |m| m.w32.damg_dispatches())
    }

    /// The number of the CPU structure the 32-bit hierarchy of the last mixed-precision solve was made from (`None` before the
    /// first); it changes when the structure is built again.
    pub fn mixed_structure(&self) -> Option<u64> {
        self.mixed.as_ref().and_then(|m| m.w32.damg_structure())
    }

    /// Solves the 32-bit hierarchy of the mixed-precision solves has served.
    pub fn mixed_solves(&self) -> usize {
        self.mixed.as_ref().map_or(0, |m| m.w32.damg_solves())
    }

    /// Bytes of device memory of the hierarchy of the mixed-precision solves, 32-bit numbers (0 before the
    /// first): the structure, the values, the cycle's vectors and the lists the values are made from.
    pub fn mixed_hierarchy_bytes(&self) -> u64 {
        self.mixed.as_ref().and_then(|m| m.w32.damg.as_ref()).map_or(0, |d| d.hierarchy_bytes())
    }

    /// Bytes of device memory the 32-bit side's workspace takes besides the hierarchy: the copy of the
    /// matrix and the vectors of a workspace (`x` and `r` of them are the cycle's).
    pub fn mixed_workspace_bytes(&self) -> u64 {
        self.mixed.as_ref().map_or(0, |m| {
            let w = &m.w32;
            [&w.diag, &w.upper, &w.lower, &w.x, &w.b, &w.r, &w.dinv].iter().map(|b| b.size()).sum()
        })
    }

    /// Bytes of device memory of the hierarchy of the last solve with 64-bit numbers
    /// ([`DeviceMethod::PcgAmg`](super::DeviceMethod)), for the comparison with [`Work::mixed_hierarchy_bytes`].
    pub fn damg_hierarchy_bytes(&self) -> u64 {
        self.damg.as_ref().map_or(0, |d| d.hierarchy_bytes())
    }

    /// The model's bytes the cycle of the mixed-precision hierarchy reads and writes per application
    /// (0 before the first mixed solve), see the module's documentation.
    pub fn mixed_cycle_bytes(&self) -> u64 {
        self.mixed.as_ref().and_then(|m| m.w32.damg.as_ref()).map_or(0, |d| d.cycle_bytes(Precision::F32.bytes()))
    }

    /// The model's bytes the cycle of the 64-bit hierarchy reads and writes per application.
    pub fn damg_cycle_bytes(&self) -> u64 {
        self.damg.as_ref().map_or(0, |d| d.cycle_bytes(self.prec.bytes()))
    }
}

/// The coarsest matrix as the host factorises it: dense, row-major, exactly symmetric, with the row sums of the members. The 32-bit
/// sums that made its entries are not symmetric to the last bit (the entry `(I, J)` adds the fine entries in the order of the pairs
/// `(i, j)`, the entry `(J, I)` in the order of the pairs `(j, i)`) and the diagonal they made is rounded: the factorisation of a
/// matrix that is singular up to 1e-7 of its diagonal succeeds, with an inverse whose gain on the constants is 1e7, so that the
/// correction of a closed domain is a constant many times what it should be, in 32 bits. So the entries are symmetrised and the
/// diagonal made again in 64 bits from them and from the row sums `E` (`sums` holds the (excess, inverse diagonal) pairs of the
/// rows): `D = E - the row's entries`. A singular matrix (`E = 0`) is then singular to 1e-16 and has no factor, as in 64-bit numbers
/// (sweeps stand in for it), and one that is not is the 32-bit sums' to rounding.
fn coarsest_matrix(n: usize, start: &[usize], col: &[u32], entries: &[f64], sums: &[f64]) -> Vec<f64> {
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        for k in start[i]..start[i + 1] {
            a[i * n + col[k] as usize] += entries[k];
        }
    }
    for i in 0..n {
        for j in 0..i {
            let m = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = m;
            a[j * n + i] = m;
        }
    }
    for i in 0..n {
        let off: f64 = (0..n).filter(|&j| j != i).map(|j| a[i * n + j]).sum();
        a[i * n + i] = sums[2 * i] - off;
    }
    a
}

impl DevAmg {
    /// Bytes of device memory the hierarchy takes: the structure and values ([`AmgGpu`]'s) and the lists
    /// the fill kernels sum over (the Galerkin sums, the members, the fine level's sources).
    pub(super) fn hierarchy_bytes(&self) -> u64 {
        self.g.bytes + self.fill.keep_bytes()
    }

    /// A model of the bytes one application of the cycle moves, `rs` bytes per number. Per visit of a
    /// level of `n` rows and `nnz` entries: each smoothing sweep reads the entries (4 bytes of column, `rs` of value) and,
    /// per row, the row start, the row's place in the colour order, the excess and inverse diagonal, the
    /// right-hand side and the solution, and writes the solution (`8 + 5 rs`); the residual of the restriction
    /// the same entries and `4 + 4 rs` per row (it sums into the aggregates: `4` per row of member list and
    /// `rs` per coarse row); the prolongation `4 + 3 rs` per row; the first sweep starts from zero and its zeroing is part
    /// of it. The gathers of the neighbours' values are taken to come from the cache. A V cycle visits each level once,
    /// a W cycle level `l` `2^l` times; the levels of the fused coarse part are counted like the others (they are a
    /// few kilobytes). An estimate, to compare the two hierarchies, not a measurement.
    pub(super) fn cycle_bytes(&self, rs: usize) -> u64 {
        (0..self.s.levels.len()).map(|l| self.level_bytes(l, rs)).sum()
    }

    /// The model's bytes of the visits of one application of the cycle to level `l` (see [`DevAmg::cycle_bytes`]).
    pub(super) fn level_bytes(&self, l: usize, rs: usize) -> u64 {
        let rs = rs as u64;
        let (pre, post) = (self.set.pre_sweeps as u64, self.set.post_sweeps as u64);
        let nl = self.s.levels.len();
        let lv = &self.s.levels[l];
        let (n, nnz) = (lv.pat.n as u64, lv.pat.nnz() as u64);
        let entries = nnz * (4 + rs);
        let visits: u64 = match self.set.cycle {
            amg::Cycle::V => 1,
            // the number of visits of a level: the coarse problem is solved twice by W (and by F's V, F, V: three
            // visits of which the F is one more cycle: counted as W's two, an underestimate)
            amg::Cycle::W | amg::Cycle::F => 1 << l.min(20),
        };
        let top = self.g.fused_first().unwrap_or(nl - 1);
        let bytes = if l + 1 == nl {
            // the dense inverse: n^2 numbers
            n * n * rs + 2 * n * rs
        } else {
            let nc = self.s.levels[l + 1].pat.n as u64;
            let restrict = entries + n * (4 + 4 * rs) + n * 4 + nc * rs;
            let prolong = n * (4 + 3 * rs);
            match self.set.smoother {
                amg::Smoother::Chebyshev { degree, fuse_prolong, .. } if l < top => {
                    // a step reads the entries and per row the row start, the inverse diagonal and excess, the right-hand
                    // side and the iterate, and writes the new iterate (`4 + 5 rs`), and reads and writes the direction
                    // where it keeps one; the first step from zero reads the right-hand side and the inverse diagonal
                    let deg = degree as u64;
                    let step = |use_d: bool, store_d: bool| entries + n * (4 + (5 + use_d as u64 + store_d as u64) * rs);
                    let zero = n * (3 + (deg > 1) as u64) * rs;
                    let pre: u64 = zero + (1..deg).map(|k| step(true, k + 1 < deg)).sum::<u64>();
                    let post: u64 = if deg == 1 && fuse_prolong && self.g.levels[l].has_fused_prolong() {
                        // x~ is made where it is read; the gathers of the neighbours' aggregates and coarse values are taken
                        // to come from the cache, like the neighbours' values: per row the start, the aggregate, the
                        // inverse diagonal and excess, the right-hand side, the iterate, the coarse value, the new iterate
                        entries + n * (8 + 6 * rs)
                    } else {
                        prolong + (0..deg).map(|k| step(k > 0, k + 1 < deg)).sum::<u64>()
                    };
                    pre + restrict + post
                }
                _ => {
                    let sweep = entries + n * (8 + 5 * rs);
                    (pre + post) * sweep + restrict + prolong
                }
            }
        };
        visits * bytes
    }
}
