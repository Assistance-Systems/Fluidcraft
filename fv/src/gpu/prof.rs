//! A per-kernel profile of the multigrid-preconditioned CG iteration on the device.
//!
//! The pressure solve of a flow step is conjugate gradients with the aggregation multigrid cycle
//! (see the `amg` and `amgdev` modules): one iteration is 80 to 130 dispatches, from the sweeps of the
//! finest level to the dot products of the CG. Which of them the time goes to cannot be seen on a
//! software device, so this module times them one by one on the real one ([`Work::profile_amg_iteration`],
//! printed by the example `gpu_amg_profile`).
//!
//! # Method
//!
//! * **The program is the solver's own.** After a solve with [`DeviceMethod::PcgAmg`](super::DeviceMethod) or
//!   [`DeviceMethod::PcgAmgMixed`](super::DeviceMethod) the workspace holds the dispatches of one CG iteration
//!   (`Prog::iter`: the cycle, the CG's vector kernels, the reductions, the conversions of the mixed-precision
//!   solve), each tagged with its kernel and level. The profile restarts the CG from a zero start vector with the
//!   tolerance set to zero (so the iteration cannot stop itself, and the vectors have the values of a real
//!   iteration), then replays.
//! * **Replay.** A dispatch is timed by encoding it `r` times in a row into one compute pass and timing the pass,
//!   for two values of `r`: the slope is the time of one dispatch *including the barrier the next one waits
//!   behind*, which is what it costs in the iteration, and the fixed cost of the pass and of the submission
//!   cancels. The whole iteration is replayed the same way (a few iterations in one pass). The clock is the
//!   GPU's own (timestamp queries at the start and end of the pass: `TIMESTAMP_QUERY`, see
//!   [`GpuContext::new_profiling`](super::GpuContext::new_profiling)) when the device has it, else the host's
//!   (`Instant` around the submission and the wait, the way the other benchmarks time a plan).
//! * **The floor.** A dispatch of one workgroup that does nothing but write a number, replayed in the same
//!   way, is the cost of a dispatch and its barrier on this device and driver (a number of microseconds that the
//!   kernels' own work comes on top of): `floor * dispatches` is what an iteration costs even if every kernel
//!   were free.
//! * **The sum and the gap.** The sum of the dispatches' replay times against the whole iteration's: a
//!   dispatch replayed alone finds its vectors in the caches, and the same dispatches in the iteration's order
//!   do not (the levels' matrices are read once per cycle), so the sum is the lower of the two when the caches help.
//!
//! The replay of one dispatch many times is not the dispatch in the cycle: the coarse levels, whose few
//! hundred kilobytes stay in the cache, come out faster than they are in an iteration. The model of the
//! bytes (`Bytes` below) is the one of [`DevAmg::cycle_bytes`](super::amgdev::DevAmg): the entries of the
//! matrices and the vectors a kernel reads and writes once, the gathers of the neighbours' values from the cache.

use super::amgdev::DevAmg;
use super::context::{read_staging, GpuContext};
use super::kernels::slot;
use super::krylov::Prog;
use super::work::{Op, Params, Work};
use crate::solve::Controls;
use std::collections::HashMap;
use std::fmt;
use std::time::Instant;

/// How the profile is taken.
#[derive(Clone, Copy, Debug)]
pub struct ProfileOptions {
    /// The repetitions of each dispatch in one pass (the slope between this many and three times as many).
    pub reps: usize,
    /// The CG iterations replayed together to time the whole iteration (the slope between this many and twice as many).
    pub iterations: usize,
    /// Time passes on the GPU's clock when the device has timestamp queries; `false` always times the submission on the host's.
    pub gpu_clock: bool,
}

impl Default for ProfileOptions {
    fn default() -> Self {
        ProfileOptions { reps: 20, iterations: 5, gpu_clock: true }
    }
}

/// The dispatches of one kind on one level, as the iteration has them.
#[derive(Clone, Debug)]
pub struct KernelRow {
    pub kernel: &'static str,
    /// The level of the hierarchy (`None`: the CG's own kernels and the conversions).
    pub level: Option<usize>,
    /// Dispatches of this kind per iteration.
    pub dispatches: usize,
    /// Rows, aggregates or vector entries all of them work on, summed.
    pub items: usize,
    /// The time of all of them in one iteration, replayed alone.
    pub seconds: f64,
    /// The model's bytes they move in one iteration.
    pub bytes: u64,
}

/// A level of the hierarchy.
#[derive(Clone, Copy, Debug)]
pub struct LevelInfo {
    pub rows: usize,
    pub entries: usize,
    pub colours: usize,
    pub chunks: usize,
    /// The level is part of the coarse levels the cycle runs in one dispatch.
    pub fused: bool,
}

/// The profile of one iteration of the AMG-PCG of a solve.
#[derive(Clone, Debug)]
pub struct AmgProfile {
    pub label: String,
    /// `"GPU timestamps"` or `"host wall clock"`.
    pub clock: &'static str,
    /// Bytes of a number of the cycle and of the CG.
    pub cycle_bytes_per_number: usize,
    pub cg_bytes_per_number: usize,
    pub levels: Vec<LevelInfo>,
    /// The rows in the order the iteration first meets them.
    pub rows: Vec<KernelRow>,
    pub dispatches: usize,
    /// The sum of the dispatches' replay times, per iteration.
    pub sum: f64,
    /// The whole iteration replayed (seconds per iteration).
    pub iteration: f64,
    /// One dispatch of one workgroup that does nothing, replayed.
    pub floor: f64,
    /// The bytes the model says an iteration moves.
    pub bytes: u64,
}

impl AmgProfile {
    /// The rows that belong to the cycle (the kernels of the hierarchy), not the CG's.
    pub fn cycle_rows(&self) -> impl Iterator<Item = &KernelRow> {
        self.rows.iter().filter(|r| r.kernel.starts_with("a_") || r.kernel.starts_with("c_"))
    }
}

impl fmt::Display for AmgProfile {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mib = |b: u64| b as f64 / 1048576.0;
        writeln!(f, "{} ({} per number in the cycle, {} in the CG; clock: {})", self.label, self.cycle_bytes_per_number, self.cg_bytes_per_number, self.clock)?;
        for (l, v) in self.levels.iter().enumerate() {
            writeln!(
                f,
                "  level {l}: {:>9} rows, {:>10} entries ({:.1} per row), {} colours{}{}",
                v.rows,
                v.entries,
                v.entries as f64 / v.rows.max(1) as f64,
                v.colours,
                if v.chunks > 1 { format!(", {} chunks", v.chunks) } else { String::new() },
                if v.fused { ", in the fused part" } else { "" }
            )?;
        }
        writeln!(f, "  {:<14} {:>5} {:>6} {:>10} {:>10} {:>9} {:>6} {:>9} {:>7}", "kernel", "level", "disp.", "items", "us/disp.", "ms/iter", "%", "model MiB", "GB/s")?;
        let total = self.sum.max(1e-300);
        for r in &self.rows {
            let lvl = r.level.map_or("-".to_string(), |l| l.to_string());
            writeln!(
                f,
                "  {:<14} {:>5} {:>6} {:>10} {:>10.1} {:>9.3} {:>5.1}% {:>9.2} {:>7.0}",
                r.kernel,
                lvl,
                r.dispatches,
                r.items,
                r.seconds / r.dispatches.max(1) as f64 * 1e6,
                r.seconds * 1e3,
                100.0 * r.seconds / total,
                mib(r.bytes),
                r.bytes as f64 / r.seconds.max(1e-300) / 1e9
            )?;
        }
        // by level: where the iteration's time goes in the hierarchy (the CG's own kernels and the conversions are "CG")
        let mut by_level: Vec<(Option<usize>, usize, f64, u64)> = Vec::new();
        for r in &self.rows {
            match by_level.iter_mut().find(|e| e.0 == r.level) {
                Some(e) => {
                    e.1 += r.dispatches;
                    e.2 += r.seconds;
                    e.3 += r.bytes;
                }
                None => by_level.push((r.level, r.dispatches, r.seconds, r.bytes)),
            }
        }
        by_level.sort_by_key(|e| e.0.map_or(usize::MAX, |l| l));
        write!(f, "  by level:")?;
        for (l, d, t, _) in &by_level {
            write!(f, "  {} {} disp. {:.3} ms ({:.0} %);", l.map_or("CG".to_string(), |l| format!("L{l}")), d, t * 1e3, 100.0 * t / total)?;
        }
        writeln!(f)?;
        writeln!(
            f,
            "  {} dispatches an iteration; sum of the dispatches replayed alone {:.3} ms; the whole iteration replayed {:.3} ms (gap {:+.3} ms); model {:.1} MiB an iteration = {:.0} GB/s of the iteration, {:.0} GB/s of the sum",
            self.dispatches,
            self.sum * 1e3,
            self.iteration * 1e3,
            (self.iteration - self.sum) * 1e3,
            mib(self.bytes),
            self.bytes as f64 / self.iteration.max(1e-300) / 1e9,
            self.bytes as f64 / total / 1e9
        )?;
        writeln!(
            f,
            "  an empty dispatch of one workgroup, replayed: {:.1} us; {} of them are {:.3} ms = {:.0} % of the iteration (dispatch and barrier overhead, whatever the kernels do)",
            self.floor * 1e6,
            self.dispatches,
            self.floor * self.dispatches as f64 * 1e3,
            100.0 * self.floor * self.dispatches as f64 / self.iteration.max(1e-300)
        )
    }
}

/// Times a compute pass: on the GPU's clock (timestamp queries) or the host's.
struct Timer<'a> {
    ctx: &'a GpuContext,
    stamps: Option<Stamps>,
}

struct Stamps {
    set: wgpu::QuerySet,
    resolve: wgpu::Buffer,
    stage: wgpu::Buffer,
    /// Seconds per tick.
    period: f64,
}

impl<'a> Timer<'a> {
    fn new(ctx: &'a GpuContext, gpu_clock: bool) -> Timer<'a> {
        let stamps = (gpu_clock && ctx.timestamps).then(|| Stamps {
            set: ctx.device.create_query_set(&wgpu::QuerySetDescriptor { label: Some("profile-timestamps"), ty: wgpu::QueryType::Timestamp, count: 2 }),
            resolve: ctx.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("profile-resolve"),
                size: 16,
                usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            }),
            stage: ctx.staging("profile-stage", 16),
            period: ctx.queue.get_timestamp_period() as f64 * 1e-9,
        });
        Timer { ctx, stamps }
    }

    fn clock(&self) -> &'static str {
        if self.stamps.is_some() {
            "GPU timestamps"
        } else {
            "host wall clock"
        }
    }

    /// Run `record` in one compute pass, submit it and wait: the seconds it took.
    fn pass(&self, record: &dyn Fn(&mut wgpu::ComputePass<'_>)) -> Result<f64, String> {
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("profile") });
        match &self.stamps {
            Some(s) => {
                {
                    let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
                        label: Some("profile"),
                        timestamp_writes: Some(wgpu::ComputePassTimestampWrites { query_set: &s.set, beginning_of_pass_write_index: Some(0), end_of_pass_write_index: Some(1) }),
                    });
                    record(&mut pass);
                }
                enc.resolve_query_set(&s.set, 0..2, &s.resolve, 0);
                enc.copy_buffer_to_buffer(&s.resolve, 0, &s.stage, 0, 16);
                self.ctx.submit(enc);
                let raw = read_staging(self.ctx, &s.stage, 16)?;
                let t0 = u64::from_le_bytes(raw[0..8].try_into().unwrap());
                let t1 = u64::from_le_bytes(raw[8..16].try_into().unwrap());
                Ok(t1.saturating_sub(t0) as f64 * s.period)
            }
            None => {
                {
                    let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor::default());
                    record(&mut pass);
                }
                let t = Instant::now();
                self.ctx.submit(enc);
                self.ctx.wait();
                Ok(t.elapsed().as_secs_f64())
            }
        }
    }

    /// The seconds of one repetition of what `record(pass, r)` encodes `r` times: the slope between `r1` and `r2`
    /// repetitions (the best of three passes each), which leaves out the cost of the pass and the submission.
    fn slope(&self, record: &dyn Fn(&mut wgpu::ComputePass<'_>, usize), r1: usize, r2: usize) -> Result<f64, String> {
        self.pass(&|p| record(p, r1))?;
        let best = |r: usize| -> Result<f64, String> {
            let mut b = f64::INFINITY;
            for _ in 0..3 {
                b = b.min(self.pass(&|p| record(p, r))?);
            }
            Ok(b)
        };
        let (a, b) = (best(r1)?, best(r2)?);
        let s = (b - a) / (r2 - r1) as f64;
        // a negative slope is noise on a dispatch too short to see: take the plain mean
        Ok(if s > 0.0 { s } else { b / r2 as f64 })
    }
}

/// The sizes of a level that the byte model needs.
#[derive(Clone, Copy)]
struct Dims {
    n: u64,
    nnz: u64,
    /// The rows of the next coarser level.
    nc: u64,
    colours: u64,
}

/// The model's bytes of the dispatch `op`. `rs` is the cycle's bytes per number, `cg` the CG's, `ni` the internal faces
/// of the mesh (the LDU matrix product), `dims` the levels. The fused coarse part is counted by the caller.
fn op_bytes(op: &Op, rs: u64, cg: u64, ni: u64, dims: &[Dims]) -> u64 {
    let n_items = op.items() as u64;
    let lv = op.level().map(|l| dims[l]);
    let per_row = |d: Dims| d.nnz as f64 / d.n.max(1) as f64;
    match (op.kernel(), lv) {
        ("a_zero", _) => n_items * rs,
        ("a_smooth" | "a_smooth_small", Some(d)) => (n_items as f64 * (per_row(d) * (4 + rs) as f64 + (8 + 5 * rs) as f64)) as u64,
        ("a_zero_smooth", Some(d)) => {
            // every row zeroed; the first colour's rows (a colour's share) updated
            let first = d.n as f64 / d.colours.max(1) as f64;
            (d.n * (4 + rs)) + (first * (per_row(d) * (4 + rs) as f64 + (4 + 3 * rs) as f64)) as u64
        }
        // the Chebyshev smoother (see `DevAmg::level_bytes`): bit 0 of `aux` stores the direction, bit 1 reads the previous one
        ("a_cheb_zero", Some(_)) => n_items * (3 + (op.aux & 1) as u64) * rs,
        ("a_cheb", Some(d)) => (n_items as f64 * (per_row(d) * (4 + rs) as f64 + (4 + (5 + (op.aux & 1) as u64 + (op.aux >> 1) as u64) * rs) as f64)) as u64,
        ("a_prolong_cheb", Some(d)) => d.nnz * (4 + rs) + d.n * (8 + 6 * rs),
        ("a_resid", Some(d)) => (n_items as f64 * (per_row(d) * (4 + rs) as f64 + (4 + 5 * rs) as f64)) as u64,
        ("a_restrict", Some(d)) => d.nnz * (4 + rs) + d.n * (4 + 4 * rs) + d.n * 4 + d.nc * rs,
        ("a_gather", Some(d)) => d.n * (4 + rs) + d.nc * (4 + rs),
        ("a_prolong", Some(d)) => d.n * (4 + 3 * rs),
        ("a_dense", Some(d)) => d.n * d.n * rs + 2 * d.n * rs,
        ("a_spmv", Some(d)) => d.nnz * (4 + rs) + d.n * (4 + 4 * rs),
        ("a_spmv_dot", Some(d)) => d.nnz * (4 + rs) + d.n * (4 + 5 * rs),
        // the LDU product of the CG: the diagonal, the row start, the vectors in and out, and per entry (two a face) the
        // face and cell of the entry and the coefficient
        ("k_spmv", _) => n_items * (4 + 3 * cg) + 2 * ni * (8 + cg),
        ("k_spmv_dot", _) => n_items * (4 + 4 * cg) + 2 * ni * (8 + cg),
        ("m_down_r", _) => n_items * (8 + 4),
        ("m_up", _) => n_items * (4 + 8),
        // the correction up and the flexible CG's two dot products: the 32-bit correction, the residual, the old z read, the new z written
        ("m_up_dot2", _) => n_items * (4 + 8 + 8 + 8),
        (k, _) => {
            let vectors: u64 = match k {
                "k_fill" => 1,
                "k_l1" | "k_sum" => 1,
                "k_copy" | "k_scale" | "k_recip" | "k_dot" => 2,
                "k_vmul" | "k_axpy" | "k_xpay" | "k_waxpy" | "k_dot2" | "k_norm" | "k_axpy_l1" | "k_waxpy_l1" | "k_vmul_dot" => 3,
                _ => 0,
            };
            n_items * vectors * cg
        }
    }
}

impl Work {
    /// Time the kernels of one CG iteration of the solve this workspace ran last with the multigrid cycle on a
    /// matrix made on the device ([`DeviceMethod::PcgAmg`](super::DeviceMethod), or with `mixed` the mixed-precision
    /// [`DeviceMethod::PcgAmgMixed`](super::DeviceMethod)): see the module's documentation for the method. The solve's
    /// matrix and source stay in the workspace, so call this right after one. The CG is started again from a zero start
    /// vector with no tolerance; the answer of the solve is not touched (it was copied out), but the workspace's vectors
    /// are not the solve's any more: the next solve starts from its own.
    pub fn profile_amg_iteration(&self, mixed: bool, o: &ProfileOptions) -> Result<AmgProfile, String> {
        let (w_cycle, dev): (&Work, &DevAmg) = if mixed {
            let side = self.mixed.as_ref().ok_or("no mixed-precision solve has run on this workspace")?;
            (&side.w32, side.w32.damg.as_ref().ok_or("no mixed-precision hierarchy on this workspace")?)
        } else {
            (self, self.damg.as_ref().ok_or("no solve with the multigrid cycle on a device matrix has run on this workspace")?)
        };
        let prog: &Prog = &dev.g.prog.as_ref().ok_or("the hierarchy has no program yet")?.1;
        let (rs, cg) = (w_cycle.prec.bytes() as u64, self.prec.bytes() as u64);
        let levels: Vec<LevelInfo> = (0..dev.s.levels.len())
            .map(|l| LevelInfo {
                rows: dev.s.levels[l].pat.n,
                entries: dev.s.levels[l].pat.nnz(),
                colours: dev.g.colours(l),
                chunks: dev.g.levels[l].chunks.len(),
                fused: dev.g.fused_first().is_some_and(|f| l >= f),
            })
            .collect();
        let dims: Vec<Dims> = (0..levels.len())
            .map(|l| Dims { n: levels[l].rows as u64, nnz: levels[l].entries as u64, nc: levels.get(l + 1).map_or(0, |v| v.rows as u64), colours: levels[l].colours as u64 })
            .collect();
        let ops: &[Op] = &prog.iter;
        let timer = Timer::new(&self.ctx, o.gpu_clock);
        let (reps, iters) = (o.reps.max(2), o.iterations.max(1));

        // the start of a CG with no tolerance, from a zero start vector (what a solve does after its set-up)
        let c0 = Controls { tolerance: 0.0, rel_tol: 0.0, max_iter: 1 << 30 };
        let restart = || -> Result<(), String> {
            self.ctx.write(&self.x, 0, &vec![0u8; self.n * self.prec.bytes()]);
            self.write_template(prog, &c0, Some(0.0));
            self.write_scalar(slot::ONE, 1.0);
            let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("profile-start") });
            enc.copy_buffer_to_buffer(&self.sc_init, 0, &self.sc, 0, (super::kernels::N_SCALARS * self.prec.bytes()) as u64);
            {
                let mut pass = self.ctx.begin_pass(&mut enc);
                self.encode(&mut pass, &prog.setup);
                self.encode(&mut pass, &prog.init);
            }
            self.ctx.submit(enc);
            self.ctx.wait();
            let sc = self.read_scalars()?;
            if sc[slot::ACTIVE as usize] == 0.0 {
                return Err("the CG stopped at its start (a zero right-hand side?): nothing to profile".into());
            }
            Ok(())
        };
        let check_active = || -> Result<(), String> {
            let sc = self.read_scalars()?;
            if sc[slot::ACTIVE as usize] == 0.0 {
                return Err("the CG stopped itself during the replay (a breakdown or a non-finite number): the times would be those of dispatches that do nothing".into());
            }
            Ok(())
        };

        // the whole iteration
        restart()?;
        let whole = timer.slope(
            &|pass, r| {
                for _ in 0..r {
                    self.encode(pass, ops);
                }
            },
            iters,
            2 * iters,
        )?;
        check_active()?;

        // each distinct dispatch alone, after a fresh start
        restart()?;
        #[allow(clippy::mutable_key_type)] // a buffer is a handle: equal handles are the same buffer
        let mut alone: HashMap<wgpu::Buffer, f64> = HashMap::new();
        for op in ops {
            if alone.contains_key(op.id()) {
                continue;
            }
            let t = timer.slope(&|pass, r| (0..r).for_each(|_| self.encode(pass, std::slice::from_ref(op))), reps, 3 * reps)?;
            alone.insert(op.id().clone(), t);
        }
        check_active()?;

        // the floor: one workgroup, no work
        let scratch = self.vector("profile-scratch");
        let empty = self.op("k_fill", None, None, Some(&scratch), Params { n: 1, i0: slot::ZERO, sgn: 1, ..Default::default() }, (1, 1), None);
        let floor = timer.slope(&|pass, r| (0..r).for_each(|_| self.encode(pass, std::slice::from_ref(&empty))), 4 * reps, 12 * reps)?;

        // the rows: the dispatches of one kind on one level
        let fused_ops = ops.iter().filter(|op| op.kernel() == "c_fused").count().max(1);
        let fused_bytes: u64 = dev.g.fused_first().map_or(0, |first| (first..levels.len()).map(|l| dev.level_bytes(l, rs as usize)).sum());
        let ni = self.mesh.n_internal as u64;
        let mut rows: Vec<KernelRow> = Vec::new();
        let mut at: HashMap<(&'static str, Option<usize>), usize> = HashMap::new();
        for op in ops {
            let key = (op.kernel(), op.level());
            let i = *at.entry(key).or_insert_with(|| {
                rows.push(KernelRow { kernel: op.kernel(), level: op.level(), dispatches: 0, items: 0, seconds: 0.0, bytes: 0 });
                rows.len() - 1
            });
            let r = &mut rows[i];
            r.dispatches += 1;
            r.items += op.items();
            r.seconds += alone[op.id()];
            r.bytes += if op.kernel() == "c_fused" { fused_bytes / fused_ops as u64 } else { op_bytes(op, rs, cg, ni, &dims) };
        }
        let sum = rows.iter().map(|r| r.seconds).sum();
        let bytes = rows.iter().map(|r| r.bytes).sum();
        let label = format!(
            "AMG-PCG iteration, {}, {} rows, {:?} cycle with {} pre and {} post sweeps",
            if mixed { "mixed precision (64-bit CG, 32-bit cycle)" } else if self.prec == super::Precision::F64 { "64-bit" } else { "32-bit" },
            self.n,
            dev.set.cycle,
            dev.set.pre_sweeps,
            dev.set.post_sweeps
        );
        Ok(AmgProfile { label, clock: timer.clock(), cycle_bytes_per_number: rs as usize, cg_bytes_per_number: cg as usize, levels, rows, dispatches: ops.len(), sum, iteration: whole, floor, bytes })
    }
}
