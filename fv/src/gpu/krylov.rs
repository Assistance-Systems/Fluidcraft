//! Preconditioned conjugate gradients and BiCGStab on the device.
//!
//! The vectors, the scalars of the recurrences (`rho`, `alpha`, `beta`, `omega`, the residual, the
//! iteration count) and the stopping rule all live on the device. A block of iterations is the
//! same list of dispatches encoded that many times into one submission; after the block the host
//! reads the scalars (a few hundred bytes) to see whether to go on. The kernels of an iteration
//! do nothing once the method has stopped (`sc[ACTIVE] == 0`, set by the scalar kernel that
//! applies the stopping rule), so the answer is the one a check after every single iteration
//! would give: the same iteration count and the same numbers, whatever the block sizes are.
//!
//! # Latency
//!
//! What a solve costs on a discrete GPU is mostly the host's round trips, so the host does as few
//! as it can (the counts are in [`GpuStats`](super::GpuStats)):
//!
//! * **One submission to start.** The copy of the matrix (when it was made on the device), the
//!   initial residual and its normalisation, the decision whether the controls are met already
//!   (`init_step` in kernels.wgsl: if so, every iteration after it does nothing), and the first
//!   block of iterations are all in the first submission; the host does not read the initial
//!   residual before the iterations are queued.
//! * **A predicted first block.** A solve in a sequence of similar ones (a time step, an outer
//!   iteration) takes about as many iterations as the one before: the first block is that many
//!   and a few more ([`Work::expect`]), so one read-back is usually all a solve costs. A solve
//!   without a prediction starts with `check_every` iterations (5 for the long AMG iterations) and
//!   sizes the next block from the rate of convergence so far.
//! * **Fewer dispatches in an iteration.** The scalar step after a reduction is run by the
//!   reduction's last pass (`k_final`), the reduction's first pass is made by the vector kernel
//!   before it (`k_axpy_l1`, `k_vmul_dot`, ...) or by the matrix product (`k_spmv_dot`), with the
//!   same partial sums, so the numbers are the unfused kernels' bit for bit: a CG iteration is 8
//!   dispatches (14 unfused) and a BiCGStab iteration 14 (27) plus the preconditioner ([`Fuse`](super::Fuse)).
//! * **Solves side by side.** Independent solves (the three momentum equations) run on workspaces
//!   of their own ([`run_jobs`]): one submission with all of them, one read-back of all the scalars.
//!
//! # Other programs on the device
//!
//! A pressure equation on a mesh with thin layers can take hundreds of iterations, seconds of work on
//! a large mesh, and the desktop is drawn by the same device. So a block of iterations leaves in several
//! submissions when it is long, each of no more iterations than the device makes in
//! [`GpuContext::longest_packet`](super::GpuContext::longest_packet) by the time the solve before took
//! ([`Prog::pace`]). They are queued one after the other without a wait between them and the host
//! reads once after the last, so the numbers are the same and the solve takes as long.
//!
//! The rule and the normalisation are those of [`crate::solve`]: the residual is
//! `Σ|b − A x| / Σ(|A x − A x̄| + |b − A x̄|)` with `x̄` the mean of `x` on entry, and added to the sum below what a field that is the
//! same everywhere counts as at least ([`crate::matrix::LduMatrix::norm_factor`]). A solve stops when
//! it is below [`Controls::tolerance`] or [`Controls::rel_tol`] times the initial residual, or after
//! [`Controls::max_iter`] iterations. The preconditioner is Jacobi (the inverse diagonal), which
//! runs in parallel; the iteration counts are those of that preconditioner, not of the CPU's DIC.
//!
//! # Breakdowns
//!
//! BiCGStab can break down, or its residual can grow until the numbers hold nothing of the answer any more (soonest in 32-bit
//! numbers, on cells a thousand times as long as high). The best solution it has had is kept on the device, and the
//! host starts the method again from it as long as that gains something ([`Course`]). So a solve that does not converge
//! never ends with a worse solution than it began with. The residual of the recurrence drifts off the true one by the rounding of the
//! largest it has been on the way: where that is more than the controls ask for, the true one is made before the solve counts as
//! converged. [`crate::solve::bicgstab`] has the same rules.

use super::context::{Packets, Precision};
use super::field::{DeviceMatrix, GpuArray};
use super::kernels::{slot, N_SCALARS};
use super::work::{Op, Params, Work};
use crate::amg::AmgSettings;
use crate::matrix::LduMatrix;
use crate::solve::{Controls, SolveInfo};
use std::cell::Cell;

/// The scalar steps of the Krylov methods that [`k_final`](Work::fin) can run right after the
/// reduction it finishes (one dispatch less each; the numbers are the ones the stand-alone scalar
/// kernels make). The codes are those of `tail` in kernels.wgsl.
mod tail {
    pub const PCG_BETA: u32 = 1;
    pub const PCG_BETA_FLEX: u32 = 2;
    pub const PCG_ALPHA: u32 = 3;
    pub const PCG_CHECK: u32 = 4;
    pub const BI_BETA: u32 = 5;
    pub const BI_ALPHA: u32 = 6;
    pub const BI_HALF: u32 = 7;
    pub const BI_OMEGA: u32 = 8;
    pub const BI_CHECK: u32 = 9;
    pub const INIT: u32 = 10;
    pub const MEAN: u32 = 11;
    pub const BI_AGAIN: u32 = 12;
}

/// A scalar step: the code `k_final` runs it by, and the entry point of the stand-alone kernel.
type Step = Option<(u32, &'static str)>;

const PCG_BETA: Step = Some((tail::PCG_BETA, "s_pcg_beta"));
const PCG_BETA_FLEX: Step = Some((tail::PCG_BETA_FLEX, "s_pcg_beta_flex"));
const PCG_ALPHA: Step = Some((tail::PCG_ALPHA, "s_pcg_alpha"));
const PCG_CHECK: Step = Some((tail::PCG_CHECK, "s_pcg_check"));
const BI_BETA: Step = Some((tail::BI_BETA, "s_bi_beta"));
const BI_ALPHA: Step = Some((tail::BI_ALPHA, "s_bi_alpha"));
const BI_HALF: Step = Some((tail::BI_HALF, "s_bi_half"));
const BI_OMEGA: Step = Some((tail::BI_OMEGA, "s_bi_omega"));
const BI_CHECK: Step = Some((tail::BI_CHECK, "s_bi_check"));
const INIT: Step = Some((tail::INIT, "s_init"));
const MEAN: Step = Some((tail::MEAN, "s_mean"));
const BI_AGAIN: Step = Some((tail::BI_AGAIN, "s_bi_again"));

/// A Krylov method's work vectors and its lists of dispatches.
pub struct Prog {
    _vectors: Vec<wgpu::Buffer>,
    /// The mean of the start vector on the device (a solve that has no host copy of it).
    pub(super) mean: Vec<Op>,
    /// The initial residual and the normalisation, the Jacobi preconditioner, and the step that
    /// decides whether the controls are met already (`init_step` in kernels.wgsl).
    pub(super) setup: Vec<Op>,
    /// What the first iteration needs besides that: the cleared vectors.
    pub(super) init: Vec<Op>,
    /// One iteration.
    pub(super) iter: Vec<Op>,
    /// Puts the better one of the last solution and the one that was put aside back and starts the method again from it (see [`Course`]);
    /// nothing for a method that does not break down.
    again: Vec<Op>,
    /// The rounding of the numbers it computes in.
    rounding: f64,
    /// `rho` of the iteration before the first: 0 for CG (its first `beta` is 0), 1 for BiCGStab.
    rho_old: f64,
    /// The iteration is long (an AMG cycle): read back after a first short block, then after
    /// about as many iterations as the convergence so far says are left, instead of after a fixed
    /// number. The answer does not change (the stop is exact on the device), only how many
    /// guarded, do-nothing iterations are queued behind the last real one.
    adaptive: bool,
    /// The seconds an iteration took in the last block, with its share of all that ran beside it; 0 before the first.
    pace: Cell<f64>,
}

impl Prog {
    /// How many iterations go to the device in one submission that may take `longest` seconds, and how many seconds to count
    /// for each: a few that fill it, as long as the program has not been timed.
    fn packet(&self, longest: f64) -> (usize, f64) {
        match self.pace.get() {
            _ if longest.is_infinite() => (usize::MAX, 0.0),
            0.0 => (FIRST_BLOCK, longest / FIRST_BLOCK as f64),
            pace => (((longest / pace) as usize).max(1), pace),
        }
    }

    /// Dispatches of one iteration.
    pub(super) fn dispatches_per_iteration(&self) -> usize {
        self.iter.len()
    }
}

/// Iterations in the first block of an adaptive program that has no prediction, and in one submission of any
/// program that has not been timed.
const FIRST_BLOCK: usize = 5;

/// The iterations to queue after a read-back that found `res` after `it` iterations from `r0`:
/// what the geometric mean rate so far says is left, plus one, at most `max`.
fn next_block(c: &Controls, r0: f64, it: f64, res: f64, max: usize) -> usize {
    let target = c.tolerance.max(c.rel_tol * r0);
    if it >= 1.0 && res > 0.0 && res < r0 && target > 0.0 && target < res {
        let rate = (res / r0).powf(1.0 / it);
        let left = (target / res).ln() / rate.ln();
        if left.is_finite() {
            return (left.ceil() as usize + 1).clamp(1, max);
        }
    }
    max
}

/// The iterations to queue in the first block when the solve before took `expect`: that many and a
/// few more (the count of a solve in a sequence of similar ones varies a little), so that one
/// read-back is usually all a solve costs.
pub(super) fn predicted_block(expect: usize) -> usize {
    expect + 1 + expect / 8
}

/// What a solve does besides the iterations: where its matrix and start vector come from and
/// where its answer goes (all on the device).
pub(super) struct Job<'a> {
    pub prog: &'a Prog,
    pub c: Controls,
    /// The mean of the start vector if the host has it, `None` to sum it on the device.
    pub mean: Option<f64>,
    /// Copy this matrix, its source and the start vector into the workspace first.
    pub load: Option<(&'a DeviceMatrix, &'a GpuArray)>,
    /// Copy the workspace's solution here at the end of every block (so the last block leaves the answer).
    pub store: Option<&'a GpuArray>,
}

/// Work the caller has queued around a batch of solves in the same submissions.
#[derive(Default)]
pub(super) struct Around<'a> {
    /// Encoded before everything else of the first submission.
    pub before: Option<&'a dyn Fn(&mut wgpu::CommandEncoder)>,
    /// Encoded after the solves in every submission (it must give the same result when run again:
    /// it runs after every block, and the last one counts). It may copy into the `extras`.
    pub after: Option<&'a dyn Fn(&mut wgpu::CommandEncoder)>,
    /// Staging buffers `after` copies into and the bytes of each, read with the last block's scalars.
    pub extras: &'a [(&'a wgpu::Buffer, usize)],
}

fn info_of(last: &[f64]) -> SolveInfo {
    SolveInfo { iterations: last[slot::ITER as usize] as usize, initial_residual: last[slot::R0 as usize], final_residual: last[slot::RES as usize], converged: last[slot::CONV as usize] != 0.0 }
}

impl Work {
    fn np(&self) -> u32 {
        self.dims.0 * self.dims.1
    }

    /// The pass that adds the partial sums of a reduction into `sc[out]` (and, with `out2`, the
    /// second array of partial sums, from `part[np]`, into `sc[out2]`), running the scalar step
    /// `tail` after them when there is one.
    fn fin(&self, out: u32, out2: Option<u32>, guard: bool, tail: u32) -> Op {
        let np = self.np();
        let p = Params { n: np, i0: out, i2: out2.unwrap_or(0), guard: guard as u32, b0: tail, b1: out2.is_some() as u32, b2: np, ..Default::default() };
        self.op("k_final", None, None, None, p, (1, 1), None)
    }

    /// [`Work::fin`] and the scalar step `step`: one dispatch when the Krylov kernels are fused, the
    /// reduction's and then the step's own otherwise.
    fn fin_step(&self, out: u32, out2: Option<u32>, guard: bool, step: Step) -> Vec<Op> {
        match step {
            Some((code, _)) if self.fuse.krylov => vec![self.fin(out, out2, guard, code)],
            Some((_, name)) => vec![self.fin(out, out2, guard, 0), self.scalar_op(name)],
            None => vec![self.fin(out, out2, guard, 0)],
        }
    }

    /// A reduction of kernel `kernel` into `sc[out]` and then the scalar step.
    #[allow(clippy::too_many_arguments)]
    fn reduce_step(&self, kernel: &'static str, u: Option<&wgpu::Buffer>, v: Option<&wgpu::Buffer>, w: Option<&wgpu::Buffer>, out: u32, guard: bool, step: Step) -> Vec<Op> {
        let mut ops = vec![self.vec_op(kernel, u, v, w, 0, 0, 1, guard)];
        ops.extend(self.fin_step(out, None, guard, step));
        ops
    }

    /// The sum of the sizes of the diagonal into `sc[DSUM]`, `r = b - t` and its norm into `sc[RAW]`, then the start of the solve (`init_step`).
    fn residual_setup(&self, b: &wgpu::Buffer, t: &wgpu::Buffer, r: &wgpu::Buffer) -> Vec<Op> {
        let mut ops = Vec::from(self.reduce_ops("k_l1", Some(&self.diag), None, None, slot::DSUM, false));
        ops.extend(self.residual_then(b, t, r, INIT));
        ops
    }

    /// `r = b - t` and its norm into `sc[RAW]`, then the scalar step `then`.
    fn residual_then(&self, b: &wgpu::Buffer, t: &wgpu::Buffer, r: &wgpu::Buffer, then: Step) -> Vec<Op> {
        if self.fuse.krylov {
            let mut ops = vec![self.vec_op("k_waxpy_l1", Some(b), Some(t), Some(r), slot::ONE, 0, -1, false)];
            ops.extend(self.fin_step(slot::RAW, None, false, then));
            ops
        } else {
            let mut ops = vec![self.vec_op("k_waxpy", Some(b), Some(t), Some(r), slot::ONE, 0, -1, false)];
            ops.extend(self.reduce_step("k_l1", Some(r), None, None, slot::RAW, false, then));
            ops
        }
    }

    /// The mean of the start vector into `sc[MEAN]`.
    fn mean_ops(&self) -> Vec<Op> {
        self.reduce_step("k_sum", Some(&self.x), None, None, slot::S0, false, MEAN)
    }

    /// `y = A x` and the partial sums of a dot product in the same dispatch (`mode` 1: `x . y`,
    /// 2: `vv . y`, 3: `y . y` and `vv . y`, see `k_spmv_dot`), when the product is one dispatch
    /// and the Krylov kernels are fused; `None` otherwise. `g` is the hierarchy whose fine level
    /// makes the product in 32-bit numbers (the product in the form of the residual).
    fn spmv_dot_ops(&self, g: Option<&super::amg::AmgGpu>, x: &wgpu::Buffer, y: &wgpu::Buffer, vv: Option<&wgpu::Buffer>, mode: u32) -> Option<Vec<Op>> {
        if !self.fuse.krylov {
            return None;
        }
        let np = self.np();
        match g {
            Some(g) => {
                let lv = &g.levels[0];
                if lv.chunks.len() != 1 {
                    return None;
                }
                let ch = lv.chunks[0];
                let p = Params { n: ch.c1 - ch.c0, i0: ch.c0, i1: ch.e_base, guard: 1, b1: mode, b2: np, ..Default::default() };
                Some(vec![self.amg_op("a_spmv_dot", Some(x), vv, Some(y), p, (ch.c1 - ch.c0) as usize, &lv.mat[0])])
            }
            None => {
                if self.mesh.chunks.len() != 1 {
                    return None;
                }
                let c = self.mesh.chunks[0];
                let p = Params { n: c.c1 - c.c0, i0: c.c0, i1: c.e_base, i2: c.f_base, sgn: 1, guard: 1, b1: mode, b2: np, ..Default::default() };
                Some(vec![self.op("k_spmv_dot", Some(x), vv, Some(y), p, super::work::dispatch_dims(self.max_groups, (c.c1 - c.c0) as usize), Some(0))])
            }
        }
    }

    /// The matrix product `y = A x` and the partial sums of the dot product `mode` stands for (see
    /// [`Work::spmv_dot_ops`]) for the reduction that follows: fused into one dispatch where it can
    /// be, else the product and a dot-product pass.
    fn spmv_with_dot(&self, g: Option<&super::amg::AmgGpu>, x: &wgpu::Buffer, y: &wgpu::Buffer, vv: Option<&wgpu::Buffer>, mode: u32) -> Vec<Op> {
        if let Some(ops) = self.spmv_dot_ops(g, x, y, vv, mode) {
            return ops;
        }
        let mut ops = match g {
            Some(g) if self.prec == Precision::F32 => self.diff_spmv_ops(g, x, y, true),
            _ => self.spmv_ops(x, y, None, true),
        };
        match mode {
            1 => ops.push(self.vec_op("k_dot", Some(x), Some(y), None, 0, 0, 1, true)),
            2 => ops.push(self.vec_op("k_dot", vv, Some(y), None, 0, 0, 1, true)),
            _ => {
                // y . y into part[0 ..] and vv . y into part[np ..]
                let p = Params { n: self.n as u32, sgn: 1, guard: 1, b2: self.np(), ..Default::default() };
                ops.push(self.op("k_dot2", Some(y), Some(y), vv, p, self.dims, None));
            }
        }
        ops
    }

    fn build_pcg(&self) -> Prog {
        let f = self.fuse.krylov;
        let (z, p, q) = (self.vector("z"), self.vector("p"), self.vector("q"));
        let (x, b, r, dinv) = (&self.x, &self.b, &self.r, &self.dinv);
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&z), slot::MEAN, 0, 1, false)];
        setup.extend(self.spmv_ops(x, &q, None, false));
        setup.extend(self.spmv_ops(&z, &p, None, false));
        setup.push(self.vec_op("k_recip", Some(&self.diag), None, Some(dinv), 0, 0, 1, false));
        setup.extend(self.reduce_ops("k_norm", Some(&q), Some(&p), Some(b), slot::NRAW, false));
        setup.extend(self.residual_setup(b, &q, r));

        let mut iter = Vec::new();
        if f {
            // z = dinv r and r . z in one pass
            iter.push(self.vec_op("k_vmul_dot", Some(dinv), Some(r), Some(&z), 0, 0, 1, true));
            iter.extend(self.fin_step(slot::RHO, None, true, PCG_BETA));
        } else {
            iter.push(self.vec_op("k_vmul", Some(dinv), Some(r), Some(&z), 0, 0, 1, true));
            iter.extend(self.reduce_step("k_dot", Some(r), Some(&z), None, slot::RHO, true, PCG_BETA));
        }
        iter.push(self.vec_op("k_xpay", Some(&z), None, Some(&p), slot::BETA, 0, 1, true));
        iter.extend(self.spmv_with_dot(None, &p, &q, None, 1));
        iter.extend(self.fin_step(slot::PQ, None, true, PCG_ALPHA));
        iter.push(self.vec_op("k_axpy", Some(&p), None, Some(x), slot::ALPHA, 0, 1, true));
        iter.extend(self.residual_update(&q, r));
        let init = vec![self.vec_op("k_fill", None, None, Some(&p), slot::ZERO, 0, 1, false)];
        let mean = self.mean_ops();
        Prog { _vectors: vec![z, p, q], mean, setup, init, iter, again: Vec::new(), rounding: self.prec.rounding(), rho_old: 0.0, adaptive: false, pace: Cell::new(0.0) }
    }

    /// `r -= alpha q` and its norm into `sc[RAW]`, then the stopping rule of CG.
    fn residual_update(&self, q: &wgpu::Buffer, r: &wgpu::Buffer) -> Vec<Op> {
        if self.fuse.krylov {
            let mut ops = vec![self.vec_op("k_axpy_l1", Some(q), None, Some(r), slot::ALPHA, 0, -1, true)];
            ops.extend(self.fin_step(slot::RAW, None, true, PCG_CHECK));
            ops
        } else {
            let mut ops = vec![self.vec_op("k_axpy", Some(q), None, Some(r), slot::ALPHA, 0, -1, true)];
            ops.extend(self.reduce_step("k_l1", Some(r), None, None, slot::RAW, true, PCG_CHECK));
            ops
        }
    }

    /// CG preconditioned with the AMG cycle of the hierarchy `g`. With unequal numbers of pre- and
    /// post-sweeps the cycle is not symmetric and the CG is the flexible (Polak–Ribière) one, as on
    /// the CPU.
    pub(super) fn build_pcg_amg(&self, g: &super::amg::AmgGpu, st: &crate::amg::AmgSettings, dense: bool) -> Prog {
        let flexible = st.pre_sweeps != st.post_sweeps;
        self.build_pcg_with_cycle(Some(g), flexible, None, &|z| self.amg_cycle_ops(g, z, st, dense))
    }

    /// CG whose preconditioner is the dispatches `cycle(z)` makes (`z = B r` from the workspace's residual
    /// vector), flexible (Polak–Ribière) or not. `g` is the hierarchy whose fine level makes the matrix
    /// product in 32-bit numbers (`None` in 64-bit numbers, which use the plain product). The 64-bit CG of a
    /// mixed-precision solve brings its own cycle, which runs on the 32-bit side (see `amgmixed`).
    pub(super) fn build_pcg_with_cycle(&self, g: Option<&super::amg::AmgGpu>, flexible: bool, fused_up: Option<&wgpu::Buffer>, cycle: &dyn Fn(&wgpu::Buffer) -> Vec<Op>) -> Prog {
        let f = self.fuse.krylov;
        // `fused_up` is the 32-bit solution of a mixed-precision cycle that the cycle's ops leave unconverted: the kernel
        // that does the conversion up also makes the flexible recurrence's two dot products and keeps the old z (it needs
        // the fused reductions: with `Fuse::krylov` off the conversion stays its own dispatch, made by the caller)
        let fused_up = fused_up.filter(|_| flexible && f);
        let (z, p, q) = (self.vector("z"), self.vector("p"), self.vector("q"));
        let zo = (flexible && fused_up.is_none()).then(|| self.vector("zo"));
        let (x, b, r) = (&self.x, &self.b, &self.r);
        // In 32-bit numbers the matrix product is the hierarchy's form of the residual, which keeps
        // the constants of a singular pressure matrix exact; the 64-bit solver uses the CPU's (and
        // the Jacobi solver's) plain product.
        let g32 = if self.prec == Precision::F32 { g } else { None };
        let spmv = |u: &wgpu::Buffer, y: &wgpu::Buffer, guard: bool| match g32 {
            Some(g) => self.diff_spmv_ops(g, u, y, guard),
            None => self.spmv_ops(u, y, None, guard),
        };
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&z), slot::MEAN, 0, 1, false)];
        setup.extend(spmv(x, &q, false));
        setup.extend(spmv(&z, &p, false));
        setup.extend(self.reduce_ops("k_norm", Some(&q), Some(&p), Some(b), slot::NRAW, false));
        setup.extend(self.residual_setup(b, &q, r));

        let mut iter = Vec::new();
        if let Some(zo) = &zo {
            iter.push(self.vec_op("k_copy", Some(&z), None, Some(zo), 0, 0, 1, true));
        }
        iter.extend(cycle(&z));
        if let Some(x32) = fused_up {
            let p2 = Params { n: self.n as u32, sgn: 1, guard: 1, b2: self.np(), ..Default::default() };
            iter.push(self.op("m_up_dot2", Some(x32), Some(r), Some(&z), p2, self.dims, None));
            iter.extend(self.fin_step(slot::RHO, Some(slot::RZO), true, PCG_BETA_FLEX));
        } else if let Some(zo) = &zo {
            if f {
                // r . z and r . z_old in one pass
                let p2 = Params { n: self.n as u32, sgn: 1, guard: 1, b2: self.np(), ..Default::default() };
                iter.push(self.op("k_dot2", Some(r), Some(&z), Some(zo), p2, self.dims, None));
                iter.extend(self.fin_step(slot::RHO, Some(slot::RZO), true, PCG_BETA_FLEX));
            } else {
                iter.extend(self.reduce_ops("k_dot", Some(r), Some(&z), None, slot::RHO, true));
                iter.extend(self.reduce_step("k_dot", Some(r), Some(zo), None, slot::RZO, true, PCG_BETA_FLEX));
            }
        } else {
            iter.extend(self.reduce_step("k_dot", Some(r), Some(&z), None, slot::RHO, true, PCG_BETA));
        }
        iter.push(self.vec_op("k_xpay", Some(&z), None, Some(&p), slot::BETA, 0, 1, true));
        let dot = self.spmv_dot_ops(g32, &p, &q, None, 1);
        match dot {
            Some(ops) => iter.extend(ops),
            None => {
                iter.extend(spmv(&p, &q, true));
                iter.push(self.vec_op("k_dot", Some(&p), Some(&q), None, 0, 0, 1, true));
            }
        }
        iter.extend(self.fin_step(slot::PQ, None, true, PCG_ALPHA));
        iter.push(self.vec_op("k_axpy", Some(&p), None, Some(x), slot::ALPHA, 0, 1, true));
        iter.extend(self.residual_update(&q, r));
        let mut vectors = vec![z, p.clone(), q];
        vectors.extend(zo);
        let init = vec![self.vec_op("k_fill", None, None, Some(&p), slot::ZERO, 0, 1, false)];
        let mean = self.mean_ops();
        Prog { _vectors: vectors, mean, setup, init, iter, again: Vec::new(), rounding: self.prec.rounding(), rho_old: 0.0, adaptive: true, pace: Cell::new(0.0) }
    }

    fn build_bicgstab(&self) -> Prog {
        let f = self.fuse.krylov;
        let [rhat, p, v, y, s, zz, t, best] = ["rhat", "p", "v", "y", "s", "zz", "t", "best"].map(|l| self.vector(l));
        let (x, b, r, dinv) = (&self.x, &self.b, &self.r, &self.dinv);
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&y), slot::MEAN, 0, 1, false)];
        setup.extend(self.spmv_ops(x, &t, None, false));
        setup.extend(self.spmv_ops(&y, &zz, None, false));
        setup.push(self.vec_op("k_recip", Some(&self.diag), None, Some(dinv), 0, 0, 1, false));
        setup.extend(self.reduce_ops("k_norm", Some(&t), Some(&zz), Some(b), slot::NRAW, false));
        setup.extend(self.residual_setup(b, &t, r));

        let init = vec![
            self.vec_op("k_fill", None, None, Some(&p), slot::ZERO, 0, 1, false),
            self.vec_op("k_fill", None, None, Some(&v), slot::ZERO, 0, 1, false),
            self.vec_op("k_copy", Some(r), None, Some(&rhat), 0, 0, 1, false),
        ];
        let mut iter = Vec::new();
        iter.extend(self.reduce_step("k_dot", Some(&rhat), Some(r), None, slot::RHO, true, BI_BETA));
        iter.push(self.vec_op("k_bicg_p", Some(r), Some(&v), Some(&p), slot::BETA, slot::OMEGA, 1, true));
        iter.push(self.vec_op("k_vmul", Some(dinv), Some(&p), Some(&y), 0, 0, 1, true));
        // v = A y and rhat . v
        iter.extend(self.spmv_with_dot(None, &y, &v, Some(&rhat), 2));
        iter.extend(self.fin_step(slot::RV, None, true, BI_ALPHA));
        // s = r - alpha v and |s|
        if f {
            iter.push(self.vec_op("k_waxpy_l1", Some(r), Some(&v), Some(&s), slot::ALPHA, 0, -1, true));
            iter.extend(self.fin_step(slot::RAW, None, true, BI_HALF));
        } else {
            iter.push(self.vec_op("k_waxpy", Some(r), Some(&v), Some(&s), slot::ALPHA, 0, -1, true));
            iter.extend(self.reduce_step("k_l1", Some(&s), None, None, slot::RAW, true, BI_HALF));
        }
        iter.push(self.vec_op("k_vmul", Some(dinv), Some(&s), Some(&zz), 0, 0, 1, true));
        // t = A zz, t . t and t . s
        if f {
            iter.extend(self.spmv_with_dot(None, &zz, &t, Some(&s), 3));
            iter.extend(self.fin_step(slot::TT, Some(slot::TS), true, BI_OMEGA));
        } else {
            iter.extend(self.spmv_ops(&zz, &t, None, true));
            iter.extend(self.reduce_ops("k_dot", Some(&t), Some(&t), None, slot::TT, true));
            iter.extend(self.reduce_step("k_dot", Some(&t), Some(&s), None, slot::TS, true, BI_OMEGA));
        }
        let step = Params { n: self.n as u32, i0: slot::ALPHA, i1: slot::OMEGA, sgn: 1, guard: 1, ..Default::default() };
        iter.push(self.op_with_part("k_xupd2", Some(&y), Some(&zz), Some(x), &best, step, self.dims));
        if f {
            iter.push(self.vec_op("k_waxpy_l1", Some(&s), Some(&t), Some(r), slot::OMEGA, 0, -1, true));
            iter.extend(self.fin_step(slot::RAW, None, true, BI_CHECK));
        } else {
            iter.push(self.vec_op("k_waxpy", Some(&s), Some(&t), Some(r), slot::OMEGA, 0, -1, true));
            iter.extend(self.reduce_step("k_l1", Some(r), None, None, slot::RAW, true, BI_CHECK));
        }
        let mut again = vec![self.op_with_part("k_better", None, None, Some(x), &best, Params { n: self.n as u32, ..Default::default() }, self.dims)];
        again.extend(self.spmv_ops(x, &t, None, false));
        again.extend(self.residual_then(b, &t, r, BI_AGAIN));
        again.push(self.vec_op("k_fill", None, None, Some(&p), slot::ZERO, 0, 1, false));
        again.push(self.vec_op("k_fill", None, None, Some(&v), slot::ZERO, 0, 1, false));
        again.push(self.vec_op("k_shadow", Some(r), None, Some(&rhat), 0, 0, 1, false));
        let mean = self.mean_ops();
        Prog { _vectors: vec![rhat, p, v, y, s, zz, t, best], mean, setup, init, iter, again, rounding: self.prec.rounding(), rho_old: 1.0, adaptive: false, pace: Cell::new(0.0) }
    }

    /// Jacobi sweeps, `x += D⁻¹ (b − A x)`, for any matrix: the stationary iteration of the same rule as the Krylov
    /// methods', the residual after every sweep the true one (`b − A x` is made for the sweep itself). A sweep is four
    /// dispatches (the update, the matrix product with the residual, the sum of its entries and the rule) and its norm is
    /// the one the rule sees, so there is no recurrence to drift from it. The method is slow where information has to
    /// travel (a cell per sweep) and exact in no more sweeps than the longest chain of the matrix's upwind dependences; what it
    /// does not do is what BiCGStab with the same preconditioner does on a nearly triangular matrix (upwind convection with
    /// no diffusion to speak of: the residual climbs by tens of orders of magnitude between its falls). For a matrix of
    /// that kind it is the safe method, for the symmetric pressure-type matrices it is a poor one.
    fn build_jacobi(&self) -> Prog {
        let [y, zz, t] = ["y", "zz", "t"].map(|l| self.vector(l));
        let (x, b, r, dinv) = (&self.x, &self.b, &self.r, &self.dinv);
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&y), slot::MEAN, 0, 1, false)];
        setup.extend(self.spmv_ops(x, &t, None, false));
        setup.extend(self.spmv_ops(&y, &zz, None, false));
        setup.push(self.vec_op("k_recip", Some(&self.diag), None, Some(dinv), 0, 0, 1, false));
        setup.extend(self.reduce_ops("k_norm", Some(&t), Some(&zz), Some(b), slot::NRAW, false));
        setup.extend(self.residual_setup(b, &t, r));

        let mut iter = vec![self.vec_op("k_vmul_add", Some(dinv), Some(r), Some(x), 0, 0, 1, true)];
        iter.extend(self.spmv_ops(x, r, Some(b), true));
        iter.extend(self.reduce_step("k_l1", Some(r), None, None, slot::RAW, true, PCG_CHECK));
        let mean = self.mean_ops();
        Prog {
            _vectors: vec![y, zz, t],
            mean,
            setup,
            init: Vec::new(),
            iter,
            again: Vec::new(),
            rounding: self.prec.rounding(),
            rho_old: 0.0,
            adaptive: true,
            pace: Cell::new(0.0),
        }
    }

    /// The dispatches of one iteration of the program of `method` as it was last built (0 before the
    /// first solve with it; for [`DeviceMethod::PcgAmg`] the cycle's included).
    pub fn dispatches_per_iteration(&self, method: DeviceMethod) -> usize {
        match method {
            DeviceMethod::Pcg => self.pcg.as_ref().map_or(0, |p| p.dispatches_per_iteration()),
            DeviceMethod::BiCgStab => self.bicg.as_ref().map_or(0, |p| p.dispatches_per_iteration()),
            DeviceMethod::Jacobi => self.jacobi.as_ref().map_or(0, |p| p.dispatches_per_iteration()),
            DeviceMethod::PcgAmg(_) => self.amg_dispatches().max(self.damg_dispatches()),
            DeviceMethod::PcgAmgMixed(_) => self.mixed_dispatches(),
        }
    }

    /// Solve `A x = source` for the symmetric `a` by Jacobi-preconditioned conjugate gradients, from
    /// the start vector `x`. `a` must belong to the mesh of this workspace.
    pub fn pcg(&mut self, a: &LduMatrix, x: &mut [f64], c: &Controls) -> Result<SolveInfo, String> {
        let prog = match self.pcg.take() {
            Some(p) => p,
            None => self.build_pcg(),
        };
        let r = self.run_prog(&prog, a, x, c);
        self.pcg = Some(prog);
        r
    }

    /// Solve `A x = source` by BiCGStab with the Jacobi preconditioner (any matrix).
    pub fn bicgstab(&mut self, a: &LduMatrix, x: &mut [f64], c: &Controls) -> Result<SolveInfo, String> {
        let prog = match self.bicg.take() {
            Some(p) => p,
            None => self.build_bicgstab(),
        };
        let r = self.run_prog(&prog, a, x, c);
        self.bicg = Some(prog);
        r
    }

    /// Solve `A x = source` by Jacobi sweeps (any matrix; see [`DeviceMethod::Jacobi`]): `c.max_iter` is the number of sweeps.
    pub fn jacobi(&mut self, a: &LduMatrix, x: &mut [f64], c: &Controls) -> Result<SolveInfo, String> {
        let prog = match self.jacobi.take() {
            Some(p) => p,
            None => self.build_jacobi(),
        };
        let r = self.run_prog(&prog, a, x, c);
        self.jacobi = Some(prog);
        r
    }

    pub(super) fn run_prog(&mut self, prog: &Prog, a: &LduMatrix, x: &mut [f64], c: &Controls) -> Result<SolveInfo, String> {
        let n = self.n;
        if x.len() != n || a.source.len() != n {
            return Err(format!("{} unknowns and {} source entries for a mesh of {n} cells", x.len(), a.source.len()));
        }
        if n == 0 {
            return Ok(SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: true });
        }
        self.load_matrix(a)?;
        self.write_real(&self.x, x);
        self.write_real(&self.b, &a.source);
        let mean = x.iter().sum::<f64>() / n as f64;
        let job = Job { prog, c: *c, mean: Some(mean), load: None, store: None };
        let info = run_jobs(&mut [&mut *self], &[job], &Around::default())?.0.remove(0);
        if info.iterations > 0 {
            let xb = self.x.clone();
            self.download(&xb, x)?;
        }
        Ok(info)
    }

    // ---- the submissions of a solve -----------------------------------------------------------------

    /// The scalars a solve starts from, which its first submission copies into `sc` (the start of
    /// the iterations is decided on the device: `init_step` in kernels.wgsl).
    pub(super) fn write_template(&self, prog: &Prog, c: &Controls, mean: Option<f64>) {
        let mut s = [0.0; N_SCALARS];
        s[slot::ONE as usize] = 1.0;
        s[slot::NCELL as usize] = self.n as f64;
        s[slot::MEAN as usize] = mean.unwrap_or(0.0);
        s[slot::TOL as usize] = c.tolerance;
        s[slot::RELTOL as usize] = c.rel_tol;
        s[slot::MAXIT as usize] = c.max_iter as f64;
        s[slot::RHO_OLD as usize] = prog.rho_old;
        s[slot::ALPHA as usize] = 1.0;
        s[slot::OMEGA as usize] = 1.0;
        // (NaN is never equal: the first solve writes)
        if self.sc_init_value.get().iter().zip(&s).any(|(a, b)| a.to_bits() != b.to_bits()) {
            self.write_real(&self.sc_init, &s);
            self.sc_init_value.set(s);
        }
    }

    /// Iterations to queue in the first block of a solve.
    fn first_block(&self, prog: &Prog, c: &Controls) -> usize {
        let max_block = self.check_every.max(1);
        let b = if self.expect > 0 {
            predicted_block(self.expect)
        } else if prog.adaptive {
            max_block.min(FIRST_BLOCK)
        } else {
            max_block
        };
        b.min(c.max_iter.max(1))
    }

    /// Iterations to queue in the next block, after a read-back that found the scalars `last`.
    fn next_block_after(&self, prog: &Prog, c: &Controls, last: &[f64]) -> usize {
        let max_block = self.check_every.max(1);
        if prog.adaptive || self.expect > 0 {
            next_block(c, last[slot::R0 as usize], last[slot::ITER as usize], last[slot::RES as usize], max_block)
        } else {
            max_block
        }
    }

    /// Queue the copy of the matrix, source and start vector of a matrix made on the device into
    /// the workspace.
    pub(super) fn encode_load(&self, enc: &mut wgpu::CommandEncoder, a: &DeviceMatrix, x: &GpuArray) {
        let (n, ni, rs) = (self.n, self.mesh.n_internal, self.prec.bytes() as u64);
        enc.copy_buffer_to_buffer(&a.diag.buf, 0, &self.diag, 0, n as u64 * rs);
        if ni > 0 {
            enc.copy_buffer_to_buffer(&a.upper.buf, 0, &self.upper, 0, ni as u64 * rs);
            enc.copy_buffer_to_buffer(&a.lower.buf, 0, &self.lower, 0, ni as u64 * rs);
        }
        enc.copy_buffer_to_buffer(&a.source.buf, 0, &self.b, 0, n as u64 * rs);
        enc.copy_buffer_to_buffer(&x.buf, 0, &self.x, 0, n as u64 * rs);
    }

    /// Queue the copy of the workspace's solution into the device vector `x`.
    pub(super) fn encode_store(&self, enc: &mut wgpu::CommandEncoder, x: &GpuArray) {
        enc.copy_buffer_to_buffer(&self.x, 0, &x.buf, 0, self.n as u64 * self.prec.bytes() as u64);
    }

    fn encoder(&self, label: &'static str) -> wgpu::CommandEncoder {
        self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some(label) })
    }

    /// The start of a solve: the scalars of the controls, the matrix if it is on the
    /// device, the initial residual and the first block of iterations, the answer and the scalars
    /// out. Writes the controls' scalars.
    fn encode_first(&self, j: &Job, to: &mut Packets) {
        self.write_template(j.prog, &j.c, j.mean);
        let mut enc = self.encoder("solve");
        enc.copy_buffer_to_buffer(&self.sc_init, 0, &self.sc, 0, (N_SCALARS * self.prec.bytes()) as u64);
        if let Some((a, x)) = j.load {
            self.encode_load(&mut enc, a, x);
        }
        let mean: &[Op] = if j.mean.is_none() { &j.prog.mean } else { &[] };
        self.encode_block(j, enc, &[mean, &j.prog.setup, &j.prog.init], self.first_block(j.prog, &j.c), to);
    }

    /// Another block of iterations, sized from the scalars `last` of the one
    /// before, or (`start`) the first block after a set-up that was run in a submission of its own
    /// (the AMG's): the start of the iterations (the cleared vectors) and the predicted block.
    fn encode_more(&self, j: &Job, last: &[f64], start: bool, to: &mut Packets) {
        if start {
            self.encode_block(j, self.encoder("iterations"), &[&j.prog.init], self.first_block(j.prog, &j.c), to);
        } else {
            self.encode_block(j, self.encoder("iterations"), &[], self.next_block_after(j.prog, &j.c, last), to);
        }
    }

    /// The method again from the best solution it had, for `block` iterations (none: only that solution).
    fn encode_again(&self, j: &Job, block: usize, to: &mut Packets) {
        self.encode_block(j, self.encoder("again"), &[&j.prog.again], block, to);
    }

    /// Behind what `enc` holds already the dispatches of `head`, `block` iterations, and the answer and the scalars out: in as
    /// many lists of commands as they take submissions.
    fn encode_block(&self, j: &Job, mut enc: wgpu::CommandEncoder, mut head: &[&[Op]], block: usize, to: &mut Packets) {
        let longest = self.ctx.longest_packet();
        let (packet, seconds) = j.prog.packet(longest);
        let mut left = block;
        loop {
            let now = left.min(packet);
            {
                let mut pass = self.ctx.begin_pass(&mut enc);
                for ops in std::mem::take(&mut head) {
                    self.encode(&mut pass, ops);
                }
                for _ in 0..now {
                    self.encode(&mut pass, &j.prog.iter);
                }
            }
            left -= now;
            if left == 0 {
                if let Some(x) = j.store {
                    self.encode_store(&mut enc, x);
                }
                self.copy_scalars(&mut enc);
                to.add(enc, now as f64 * seconds);
                return;
            }
            to.add(std::mem::replace(&mut enc, self.encoder("iterations")), now as f64 * seconds);
        }
    }

    /// The part of a solve after the set-up: blocks of iterations (the first one after the
    /// set-up in one submission) with one read-back each, until the stopping rule has stopped the
    /// method on the device.
    pub(super) fn solve_device_job(&mut self, j: &Job) -> Result<SolveInfo, String> {
        Ok(run_jobs(&mut [&mut *self], std::slice::from_ref(j), &Around::default())?.0.remove(0))
    }

    /// Solve `A x = source` for the matrix `a` that is on the device already (made there by the
    /// operators of [`FvDevice`](super::FvDevice), see [`DeviceMatrix`]), from the start vector in
    /// `x`, which holds the answer afterwards; nothing but the convergence scalars comes back to the host.
    /// The rule, the normalisation and the preconditioner (Jacobi) are those of [`Work::pcg`] and
    /// [`Work::bicgstab`] ([`DeviceMethod::Pcg`] needs a symmetric matrix). The matrix, source and
    /// start vector are copied into the workspace's buffers on the device (a few copies of the
    /// size of the matrix, against iterations that each read it several times). The whole solve
    /// (copies, initial residual, the first block of iterations) is one submission, and the host
    /// waits once if the first block is enough ([`Work::expect`]).
    pub fn solve_device(&mut self, a: &DeviceMatrix, x: &GpuArray, method: DeviceMethod, c: &Controls) -> Result<SolveInfo, String> {
        if let DeviceMethod::PcgAmg(st) = method {
            // the structure of the hierarchy is made on the host: the mesh's lists are read back
            // once (FvDevice::solve passes the host's copy instead, which it keeps)
            let topo = self.read_topology()?;
            return self.solve_device_amg(a, x, c, &st, &topo);
        }
        if let DeviceMethod::PcgAmgMixed(st) = method {
            let topo = self.read_topology()?;
            return self.solve_device_amg_mixed_around(a, x, c, &st, &topo, &Around::default()).map(|r| r.0);
        }
        let n = self.n;
        self.check_device_args(a, x)?;
        if n == 0 {
            return Ok(SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: true });
        }
        let prog = self.take_prog(method);
        let job = Job { prog: &prog, c: *c, mean: None, load: Some((a, x)), store: Some(x) };
        let r = self.solve_device_job(&job);
        self.put_prog(method, prog);
        r
    }

    /// The program of `method` (built when there is none).
    pub(super) fn take_prog(&mut self, method: DeviceMethod) -> Prog {
        match method {
            DeviceMethod::Pcg => self.pcg.take().unwrap_or_else(|| self.build_pcg()),
            DeviceMethod::BiCgStab => self.bicg.take().unwrap_or_else(|| self.build_bicgstab()),
            DeviceMethod::Jacobi => self.jacobi.take().unwrap_or_else(|| self.build_jacobi()),
            DeviceMethod::PcgAmg(_) | DeviceMethod::PcgAmgMixed(_) => unreachable!("the AMG program belongs to its hierarchy"),
        }
    }

    pub(super) fn put_prog(&mut self, method: DeviceMethod, prog: Prog) {
        match method {
            DeviceMethod::Pcg => self.pcg = Some(prog),
            DeviceMethod::BiCgStab => self.bicg = Some(prog),
            DeviceMethod::Jacobi => self.jacobi = Some(prog),
            DeviceMethod::PcgAmg(_) | DeviceMethod::PcgAmgMixed(_) => unreachable!(),
        }
    }

    /// Whether the device matrix and vector belong to this workspace.
    pub(super) fn check_device_args(&self, a: &DeviceMatrix, x: &GpuArray) -> Result<(), String> {
        let n = self.n;
        let ni = self.mesh.n_internal;
        if a.diag.len != n || a.upper.len != ni || a.lower.len != ni || a.source.len != n || x.len != n || x.comps != 1 || a.diag.prec != self.prec || x.prec != self.prec {
            return Err(format!("the device matrix or vector does not belong to this workspace ({n} cells, {ni} internal faces, {:?})", self.prec));
        }
        Ok(())
    }
}

/// Run several solves, one on each of the workspaces `lanes`, in submissions of their own that the
/// host sends together and waits for together: every solve's matrix is copied in, its initial
/// residual made and its first block of iterations queued in the first submission; the host reads
/// all the convergence scalars at once, and sends another block for the solves that are not
/// done, until they all are. The workspaces are separate (vectors, scalars and partial sums), so the
/// solves are independent and a solve that needs another block still has its state. `around` puts
/// work of the caller before the first submission and after every one (see [`Around`]); its
/// `extras` are read with the last block's scalars.
pub(super) fn run_jobs(lanes: &mut [&mut Work], jobs: &[Job], around: &Around) -> Result<(Vec<SolveInfo>, Vec<Vec<u8>>), String> {
    run_jobs_from(lanes, jobs, around, None)
}

/// [`run_jobs`], or (`start` is the scalars each solve's set-up left, which the caller ran and read
/// in a submission of its own, see the AMG) the iterations after that set-up.
pub(super) fn run_jobs_from(lanes: &mut [&mut Work], jobs: &[Job], around: &Around, start: Option<Vec<Vec<f64>>>) -> Result<(Vec<SolveInfo>, Vec<Vec<u8>>), String> {
    assert_eq!(lanes.len(), jobs.len());
    let ctx = lanes[0].ctx.clone();
    let bytes = N_SCALARS * lanes[0].prec.bytes();
    let fresh = start.is_none();
    let mut last: Vec<Vec<f64>> = start.unwrap_or_else(|| lanes.iter().map(|_| vec![1.0; N_SCALARS]).collect());
    let mut pending: Vec<usize> = (0..lanes.len()).filter(|&k| fresh || last[k][slot::ACTIVE as usize] != 0.0).collect();
    let mut extras: Vec<Vec<u8>> = Vec::new();
    let mut courses: Vec<Course> = jobs.iter().map(|_| Course::default()).collect();
    let max_iter = jobs.iter().map(|j| j.c.max_iter).max().unwrap_or(0);
    for round in 0..max_iter + 4 {
        let mut packets = Packets::new(&ctx);
        for &k in &pending {
            if round == 0 && fresh {
                if k == 0 {
                    if let Some(before) = around.before {
                        // before the solve's own commands: the matrix may be made by the caller's plan
                        let mut pre = lanes[0].encoder("before");
                        before(&mut pre);
                        packets.add(pre, 0.0);
                    }
                }
                lanes[k].encode_first(&jobs[k], &mut packets);
            } else if let Some(block) = courses[k].again.take() {
                lanes[k].encode_again(&jobs[k], block, &mut packets);
            } else {
                lanes[k].encode_more(&jobs[k], &last[k], round == 0, &mut packets);
            }
        }
        if let Some(after) = around.after {
            let mut enc = ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("after") });
            after(&mut enc);
            packets.add(enc, 0.0);
        }
        let Some(sent) = packets.send() else { break };
        let mut stages: Vec<(&wgpu::Buffer, usize)> = pending.iter().map(|&k| (lanes[k].stage_sc_buffer(), bytes)).collect();
        stages.extend(around.extras.iter().copied());
        if stages.is_empty() {
            break;
        }
        let mut raw = super::context::read_staging_many(&ctx, &stages)?;
        let seconds = sent.elapsed().as_secs_f64();
        extras = raw.split_off(pending.len());
        let mut made = 0.0;
        for (i, &k) in pending.iter().enumerate() {
            let before = if round == 0 && fresh { 0.0 } else { last[k][slot::ITER as usize] };
            last[k] = lanes[k].decode_scalars(&raw[i]);
            made += last[k][slot::ITER as usize] - before;
        }
        if made > 0.0 {
            // (all of them share the time: an iteration of one lane beside those of the others)
            pending.iter().for_each(|&k| jobs[k].prog.pace.set(seconds / made));
        }
        pending.retain(|&k| courses[k].goes_on(&jobs[k], &last[k]));
        if pending.is_empty() {
            break;
        }
    }
    Ok((last.iter().map(|l| info_of(l)).collect(), extras))
}

/// How a solve goes, for a method that can break down (BiCGStab: its recurrence divides by numbers that may come close to nothing,
/// and its residual may grow until the rounding of it is all that is left). It starts again then from the best solution it has had,
/// as long as that gains something, and ends with that solution: never with a worse one than it began with. It starts again too where
/// it has converged by a residual that is less than the rounding of the largest one: the true residual tells then.
#[derive(Default)]
struct Course {
    /// The starts in a row that did not halve the residual.
    idle: usize,
    /// It starts again in the next round, with a block of so many iterations.
    again: Option<usize>,
    /// That was only to end with the best solution and its true residual.
    over: bool,
}

impl Course {
    /// Whether the solve needs another round, after one that left the scalars `l`.
    fn goes_on(&mut self, j: &Job, l: &[f64]) -> bool {
        let [active, converged, r0, res, it] = [slot::ACTIVE, slot::CONV, slot::R0, slot::RES, slot::ITER].map(|s| l[s as usize]);
        let [best, from, peak] = [slot::BEST, slot::FROM, slot::PEAK].map(|s| l[s as usize]);
        // (a residual that is not a number is the worst)
        let last_is_best = res <= best;
        if self.over && last_is_best {
            return false;
        }
        if active != 0.0 {
            return true;
        }
        let exact = crate::solve::drifts_less(peak, from, j.prog.rounding, &j.c, r0);
        if j.prog.again.is_empty() || (converged != 0.0 && exact) || !r0.is_finite() {
            return false;
        }
        let least = if last_is_best { res } else { best };
        self.idle = if least < 0.5 * from { 0 } else { self.idle + 1 };
        let left = j.c.max_iter.saturating_sub(it as usize);
        self.over = self.idle > 1 || left == 0 || least == 0.0;
        if self.over && last_is_best && exact {
            return false;
        }
        self.again = Some(if self.over { 0 } else { left.min(FIRST_AGAIN) });
        true
    }
}

/// Iterations in the first block after a solve has started again.
const FIRST_AGAIN: usize = 12;

/// The Krylov method of [`Work::solve_device`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DeviceMethod {
    /// Conjugate gradients with the Jacobi preconditioner: symmetric positive definite matrices.
    Pcg,
    /// BiCGStab with the Jacobi preconditioner: any matrix.
    BiCgStab,
    /// Jacobi sweeps (`x += D⁻¹ (b − A x)`, the iteration count is the number of sweeps): any matrix whose
    /// Jacobi iteration converges (the M-matrices of the transport equations do), steadily, whatever the
    /// matrix's non-normality. Where BiCGStab's recurrence is unsafe (a nearly triangular matrix: upwind
    /// convection of a long duct) this is the method; it is slow on a matrix of diffusion (the symmetric
    /// pressure type), where the Krylov methods are the right ones.
    Jacobi,
    /// Conjugate gradients preconditioned with the aggregation multigrid cycle of [`crate::amg`]
    /// (these settings), for a symmetric positive definite matrix such as a pressure equation. The
    /// matrix is on the device: the structure of the hierarchy is built on the host from a copy
    /// of the first matrix (and again when the strong connections change, as the CPU's rule says),
    /// the values of the coarse levels are summed on the device each time. Needs
    /// [`FvDevice::solve`](super::FvDevice::solve) (which knows the mesh) or
    /// [`Work::solve_device_amg`].
    PcgAmg(AmgSettings),
    /// [`DeviceMethod::PcgAmg`] with the multigrid cycle in 32-bit numbers and everything else, the matrix, the
    /// solution, the residual and the CG's recurrences, in 64 bits, for a workspace of 64-bit numbers: the solve
    /// reaches the same 64-bit tolerance in about the same number of iterations, each of which moves about
    /// half the bytes of the cycle (see the `amgmixed` module). In a workspace of 32-bit numbers it is
    /// [`DeviceMethod::PcgAmg`].
    PcgAmgMixed(AmgSettings),
}

impl DeviceMethod {
    /// CG with the multigrid cycle of the GPU's settings ([`AmgSettings::gpu`]): the cycle in 64 bits, or with `mixed` in
    /// 32 bits ([`DeviceMethod::PcgAmgMixed`]).
    pub fn amg(mixed: bool) -> DeviceMethod {
        let s = AmgSettings::gpu();
        if mixed {
            DeviceMethod::PcgAmgMixed(s)
        } else {
            DeviceMethod::PcgAmg(s)
        }
    }

    /// Whether the method preconditions with the multigrid cycle (in either precision).
    pub fn is_amg(&self) -> bool {
        matches!(self, DeviceMethod::PcgAmg(_) | DeviceMethod::PcgAmgMixed(_))
    }
}
