//! Preconditioned conjugate gradients and BiCGStab on the device.
//!
//! The vectors, the scalars of the recurrences (`rho`, `alpha`, `beta`, `omega`, the residual, the
//! iteration count) and the stopping rule all live on the device. A block of `check_every`
//! iterations is the same list of dispatches encoded that many times into one submission; after
//! the block the host reads the scalars (a few hundred bytes) to see whether to go on. The kernels
//! of an iteration do nothing once the method has stopped (`sc[ACTIVE] == 0`, set by the scalar
//! kernel that applies the stopping rule), so the answer is the one a check after every single
//! iteration would give: the same iteration count and the same numbers, whatever `check_every` is.
//!
//! The rule and the normalisation are those of [`crate::solve`]: the residual is
//! `Σ|b − A x| / Σ(|A x − A x̄| + |b − A x̄|)` with `x̄` the mean of `x` on entry, a solve stops when
//! it is below [`Controls::tolerance`] or [`Controls::rel_tol`] times the initial residual, or after
//! [`Controls::max_iter`] iterations. The preconditioner is Jacobi (the inverse diagonal), which
//! runs in parallel; the iteration counts are those of that preconditioner, not of the CPU's DIC.

use super::context::Precision;
use super::kernels::{slot, N_SCALARS};
use super::field::{DeviceMatrix, GpuArray};
use super::work::{Op, Params, Work};
use crate::amg::AmgSettings;
use crate::matrix::LduMatrix;
use crate::solve::{Controls, SolveInfo};

/// A Krylov method's work vectors and its lists of dispatches.
pub struct Prog {
    _vectors: Vec<wgpu::Buffer>,
    /// Buffers cleared to zero before the first iteration.
    clear: Vec<wgpu::Buffer>,
    /// The initial residual and the normalisation, and the Jacobi preconditioner.
    pub(super) setup: Vec<Op>,
    /// What the first iteration needs besides the cleared vectors.
    init: Vec<Op>,
    /// One iteration.
    iter: Vec<Op>,
    /// `rho` of the iteration before the first: 0 for CG (its first `beta` is 0), 1 for BiCGStab.
    rho_old: f64,
    /// The iteration is long (an AMG cycle): read back after a first short block, then after
    /// about as many iterations as the convergence so far says are left, instead of after a fixed
    /// number. The answer does not change (the stop is exact on the device), only how many
    /// guarded, do-nothing iterations are queued behind the last real one.
    adaptive: bool,
}

impl Prog {
    /// Dispatches of one iteration.
    pub(super) fn dispatches_per_iteration(&self) -> usize {
        self.iter.len()
    }
}

/// Iterations in the first block of an adaptive program.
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

fn done(c: &Controls, r0: f64, r: f64) -> bool {
    r < c.tolerance || (c.rel_tol > 0.0 && r < c.rel_tol * r0)
}

impl Work {
    fn build_pcg(&self) -> Prog {
        let (z, p, q) = (self.vector("z"), self.vector("p"), self.vector("q"));
        let (x, b, r, dinv) = (&self.x, &self.b, &self.r, &self.dinv);
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&z), slot::MEAN, 0, 1, false)];
        setup.extend(self.spmv_ops(x, &q, None, false));
        setup.extend(self.spmv_ops(&z, &p, None, false));
        setup.extend(self.reduce_ops("k_norm", Some(&q), Some(&p), Some(b), slot::NRAW, false));
        setup.push(self.vec_op("k_waxpy", Some(b), Some(&q), Some(r), slot::ONE, 0, -1, false));
        setup.extend(self.reduce_ops("k_l1", Some(r), None, None, slot::RAW, false));
        setup.push(self.vec_op("k_recip", Some(&self.diag), None, Some(dinv), 0, 0, 1, false));

        let mut iter = vec![self.vec_op("k_vmul", Some(dinv), Some(r), Some(&z), 0, 0, 1, true)];
        iter.extend(self.reduce_ops("k_dot", Some(r), Some(&z), None, slot::RHO, true));
        iter.push(self.scalar_op("s_pcg_beta"));
        iter.push(self.vec_op("k_xpay", Some(&z), None, Some(&p), slot::BETA, 0, 1, true));
        iter.extend(self.spmv_ops(&p, &q, None, true));
        iter.extend(self.reduce_ops("k_dot", Some(&p), Some(&q), None, slot::PQ, true));
        iter.push(self.scalar_op("s_pcg_alpha"));
        iter.push(self.vec_op("k_axpy", Some(&p), None, Some(x), slot::ALPHA, 0, 1, true));
        iter.push(self.vec_op("k_axpy", Some(&q), None, Some(r), slot::ALPHA, 0, -1, true));
        iter.extend(self.reduce_ops("k_l1", Some(r), None, None, slot::RAW, true));
        iter.push(self.scalar_op("s_pcg_check"));
        Prog { clear: vec![p.clone()], _vectors: vec![z, p, q], setup, init: Vec::new(), iter, rho_old: 0.0, adaptive: false }
    }

    /// CG preconditioned with the AMG cycle of the hierarchy `g`. With unequal numbers of pre- and
    /// post-sweeps the cycle is not symmetric and the CG is the flexible (Polak–Ribière) one, as on
    /// the CPU.
    pub(super) fn build_pcg_amg(&self, g: &super::amg::AmgGpu, st: &crate::amg::AmgSettings, dense: bool) -> Prog {
        let flexible = st.pre_sweeps != st.post_sweeps;
        let (z, p, q) = (self.vector("z"), self.vector("p"), self.vector("q"));
        let zo = flexible.then(|| self.vector("zo"));
        let (x, b, r) = (&self.x, &self.b, &self.r);
        // In 32-bit numbers the matrix product is the hierarchy's form of the residual, which keeps
        // the constants of a singular pressure matrix exact; the 64-bit solver uses the CPU's (and
        // the Jacobi solver's) plain product.
        let spmv = |u: &wgpu::Buffer, y: &wgpu::Buffer, guard: bool| {
            if self.prec == Precision::F32 {
                self.diff_spmv_ops(g, u, y, guard)
            } else {
                self.spmv_ops(u, y, None, guard)
            }
        };
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&z), slot::MEAN, 0, 1, false)];
        setup.extend(spmv(x, &q, false));
        setup.extend(spmv(&z, &p, false));
        setup.extend(self.reduce_ops("k_norm", Some(&q), Some(&p), Some(b), slot::NRAW, false));
        setup.push(self.vec_op("k_waxpy", Some(b), Some(&q), Some(r), slot::ONE, 0, -1, false));
        setup.extend(self.reduce_ops("k_l1", Some(r), None, None, slot::RAW, false));

        let mut iter = Vec::new();
        if let Some(zo) = &zo {
            iter.push(self.vec_op("k_copy", Some(&z), None, Some(zo), 0, 0, 1, true));
        }
        iter.extend(self.amg_cycle_ops(g, &z, st, dense));
        iter.extend(self.reduce_ops("k_dot", Some(r), Some(&z), None, slot::RHO, true));
        if let Some(zo) = &zo {
            iter.extend(self.reduce_ops("k_dot", Some(r), Some(zo), None, slot::RZO, true));
            iter.push(self.scalar_op("s_pcg_beta_flex"));
        } else {
            iter.push(self.scalar_op("s_pcg_beta"));
        }
        iter.push(self.vec_op("k_xpay", Some(&z), None, Some(&p), slot::BETA, 0, 1, true));
        iter.extend(spmv(&p, &q, true));
        iter.extend(self.reduce_ops("k_dot", Some(&p), Some(&q), None, slot::PQ, true));
        iter.push(self.scalar_op("s_pcg_alpha"));
        iter.push(self.vec_op("k_axpy", Some(&p), None, Some(x), slot::ALPHA, 0, 1, true));
        iter.push(self.vec_op("k_axpy", Some(&q), None, Some(r), slot::ALPHA, 0, -1, true));
        iter.extend(self.reduce_ops("k_l1", Some(r), None, None, slot::RAW, true));
        iter.push(self.scalar_op("s_pcg_check"));
        let mut vectors = vec![z, p.clone(), q];
        vectors.extend(zo);
        Prog { clear: vec![p], _vectors: vectors, setup, init: Vec::new(), iter, rho_old: 0.0, adaptive: true }
    }

    fn build_bicgstab(&self) -> Prog {
        let [rhat, p, v, y, s, zz, t] = ["rhat", "p", "v", "y", "s", "zz", "t"].map(|l| self.vector(l));
        let (x, b, r, dinv) = (&self.x, &self.b, &self.r, &self.dinv);
        let mut setup = vec![self.vec_op("k_fill", None, None, Some(&y), slot::MEAN, 0, 1, false)];
        setup.extend(self.spmv_ops(x, &t, None, false));
        setup.extend(self.spmv_ops(&y, &zz, None, false));
        setup.extend(self.reduce_ops("k_norm", Some(&t), Some(&zz), Some(b), slot::NRAW, false));
        setup.push(self.vec_op("k_waxpy", Some(b), Some(&t), Some(r), slot::ONE, 0, -1, false));
        setup.extend(self.reduce_ops("k_l1", Some(r), None, None, slot::RAW, false));
        setup.push(self.vec_op("k_recip", Some(&self.diag), None, Some(dinv), 0, 0, 1, false));

        let init = vec![self.vec_op("k_copy", Some(r), None, Some(&rhat), 0, 0, 1, false)];
        let mut iter = Vec::new();
        iter.extend(self.reduce_ops("k_dot", Some(&rhat), Some(r), None, slot::RHO, true));
        iter.push(self.scalar_op("s_bi_beta"));
        iter.push(self.vec_op("k_bicg_p", Some(r), Some(&v), Some(&p), slot::BETA, slot::OMEGA, 1, true));
        iter.push(self.vec_op("k_vmul", Some(dinv), Some(&p), Some(&y), 0, 0, 1, true));
        iter.extend(self.spmv_ops(&y, &v, None, true));
        iter.extend(self.reduce_ops("k_dot", Some(&rhat), Some(&v), None, slot::RV, true));
        iter.push(self.scalar_op("s_bi_alpha"));
        iter.push(self.vec_op("k_waxpy", Some(r), Some(&v), Some(&s), slot::ALPHA, 0, -1, true));
        iter.extend(self.reduce_ops("k_l1", Some(&s), None, None, slot::RAW, true));
        iter.push(self.scalar_op("s_bi_half"));
        iter.push(self.vec_op("k_vmul", Some(dinv), Some(&s), Some(&zz), 0, 0, 1, true));
        iter.extend(self.spmv_ops(&zz, &t, None, true));
        iter.extend(self.reduce_ops("k_dot", Some(&t), Some(&t), None, slot::TT, true));
        iter.extend(self.reduce_ops("k_dot", Some(&t), Some(&s), None, slot::TS, true));
        iter.push(self.scalar_op("s_bi_omega"));
        iter.push(self.vec_op("k_xupd2", Some(&y), Some(&zz), Some(x), slot::ALPHA, slot::OMEGA, 1, true));
        iter.push(self.vec_op("k_waxpy", Some(&s), Some(&t), Some(r), slot::OMEGA, 0, -1, true));
        iter.extend(self.reduce_ops("k_l1", Some(r), None, None, slot::RAW, true));
        iter.push(self.scalar_op("s_bi_check"));
        Prog { clear: vec![p.clone(), v.clone()], _vectors: vec![rhat, p, v, y, s, zz, t], setup, init, iter, rho_old: 1.0, adaptive: false }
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
        let info = self.run_prog_core(prog, c, Some(mean))?;
        if info.iterations > 0 {
            let xb = self.x.clone();
            self.download(&xb, x)?;
        }
        Ok(info)
    }

    /// Solve `A x = b` for the matrix and vectors already on the device (`diag`, `upper`, `lower`,
    /// `b`, and `x` as the start vector), from the first read-back of the convergence scalars
    /// to the answer in `self.x`. `mean` is the mean of the start vector if the host has it, `None`
    /// to sum it on the device.
    pub(super) fn run_prog_core(&mut self, prog: &Prog, c: &Controls, mean: Option<f64>) -> Result<SolveInfo, String> {
        let n = self.n;
        let mut s = [0.0; N_SCALARS];
        s[slot::ONE as usize] = 1.0;
        s[slot::NCELL as usize] = n as f64;
        s[slot::MEAN as usize] = mean.unwrap_or(0.0);
        self.write_scalars(&s);
        if mean.is_none() {
            let mut ops = self.reduce_ops("k_sum", Some(&self.x), None, None, slot::S0, false).to_vec();
            ops.push(self.op("s_mean", None, None, None, Params::default(), (1, 1), None));
            self.run(&ops);
        }
        self.run(&prog.setup);
        let sc = self.read_scalars()?;
        self.iterate_prog(prog, c, sc)
    }

    /// The part of a solve after the set-up: `sc` are the scalars read back after the set-up ops
    /// (the residual and its normalisation); stops at once when the controls are met, otherwise
    /// runs the blocks of iterations.
    pub(super) fn iterate_prog(&mut self, prog: &Prog, c: &Controls, sc: Vec<f64>) -> Result<SolveInfo, String> {
        let n = self.n;
        let mut s = [0.0; N_SCALARS];
        s[slot::ONE as usize] = 1.0;
        s[slot::NCELL as usize] = n as f64;
        let norm = sc[slot::NRAW as usize] + 1e-300;
        let r0 = sc[slot::RAW as usize] / norm;
        let mut info = SolveInfo { iterations: 0, initial_residual: r0, final_residual: r0, converged: done(c, r0, r0) };
        if info.converged || c.max_iter == 0 {
            return Ok(info);
        }

        // the controls and the state of the recurrences, then the first iteration's vectors
        let set = |s: &mut [f64; N_SCALARS], k: u32, v: f64| s[k as usize] = v;
        set(&mut s, slot::ACTIVE, 1.0);
        set(&mut s, slot::NORM, norm.max(f32::MIN_POSITIVE as f64));
        set(&mut s, slot::R0, r0);
        set(&mut s, slot::TOL, c.tolerance);
        set(&mut s, slot::RELTOL, c.rel_tol);
        set(&mut s, slot::MAXIT, c.max_iter as f64);
        set(&mut s, slot::RES, r0);
        set(&mut s, slot::RHO_OLD, prog.rho_old);
        set(&mut s, slot::ALPHA, 1.0);
        set(&mut s, slot::OMEGA, 1.0);
        self.write_scalars(&s);
        {
            let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("init") });
            for b in &prog.clear {
                enc.clear_buffer(b, 0, None);
            }
            {
                let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor::default());
                self.encode(&mut pass, &prog.init);
            }
            self.ctx.queue.submit(Some(enc.finish()));
        }

        // blocks of iterations, one read-back each
        let max_block = self.check_every.max(1);
        let mut block = if prog.adaptive { max_block.min(FIRST_BLOCK) } else { max_block };
        let mut last = sc;
        for _ in 0..if prog.adaptive { c.max_iter + 2 } else { c.max_iter.div_ceil(block) + 2 } {
            let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("iterations") });
            {
                let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor::default());
                for _ in 0..block {
                    self.encode(&mut pass, &prog.iter);
                }
            }
            self.copy_scalars(&mut enc);
            self.ctx.queue.submit(Some(enc.finish()));
            last = self.take_scalars()?;
            if last[slot::ACTIVE as usize] == 0.0 {
                break;
            }
            if prog.adaptive {
                block = next_block(c, r0, last[slot::ITER as usize], last[slot::RES as usize], max_block);
            }
        }
        info.iterations = last[slot::ITER as usize] as usize;
        info.final_residual = last[slot::RES as usize];
        info.converged = last[slot::CONV as usize] != 0.0;
        Ok(info)
    }

    /// Solve `A x = source` for the matrix `a` that is on the device already (made there by the
    /// operators of [`FvDevice`](super::FvDevice), see [`DeviceMatrix`]), from the start vector in
    /// `x`, which holds the answer afterwards; nothing but the convergence scalars comes back to the host.
    /// The rule, the normalisation and the preconditioner (Jacobi) are those of [`Work::pcg`] and
    /// [`Work::bicgstab`] ([`DeviceMethod::Pcg`] needs a symmetric matrix). The matrix, source and
    /// start vector are copied into the workspace's buffers on the device (a few copies of the
    /// size of the matrix, against iterations that each read it several times).
    pub fn solve_device(&mut self, a: &DeviceMatrix, x: &GpuArray, method: DeviceMethod, c: &Controls) -> Result<SolveInfo, String> {
        if let DeviceMethod::PcgAmg(st) = method {
            // the structure of the hierarchy is made on the host: the mesh's lists are read back
            // once (FvDevice::solve passes the host's copy instead, which it keeps)
            let topo = self.read_topology()?;
            return self.solve_device_amg(a, x, c, &st, &topo);
        }
        let n = self.n;
        self.check_device_args(a, x)?;
        if n == 0 {
            return Ok(SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: true });
        }
        self.load_device(a, x);
        let prog = match method {
            DeviceMethod::Pcg => self.pcg.take().unwrap_or_else(|| self.build_pcg()),
            DeviceMethod::BiCgStab => self.bicg.take().unwrap_or_else(|| self.build_bicgstab()),
            DeviceMethod::PcgAmg(_) => unreachable!(),
        };
        let r = self.run_prog_core(&prog, c, None);
        match method {
            DeviceMethod::Pcg => self.pcg = Some(prog),
            DeviceMethod::BiCgStab => self.bicg = Some(prog),
            DeviceMethod::PcgAmg(_) => unreachable!(),
        }
        let info = r?;
        if info.iterations > 0 {
            self.store_device_solution(x);
        }
        Ok(info)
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

    /// Copy the device matrix, its source and the start vector into the workspace's buffers.
    pub(super) fn load_device(&self, a: &DeviceMatrix, x: &GpuArray) {
        let (n, ni, rs) = (self.n, self.mesh.n_internal, self.prec.bytes() as u64);
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("load-device-matrix") });
        enc.copy_buffer_to_buffer(&a.diag.buf, 0, &self.diag, 0, n as u64 * rs);
        if ni > 0 {
            enc.copy_buffer_to_buffer(&a.upper.buf, 0, &self.upper, 0, ni as u64 * rs);
            enc.copy_buffer_to_buffer(&a.lower.buf, 0, &self.lower, 0, ni as u64 * rs);
        }
        enc.copy_buffer_to_buffer(&a.source.buf, 0, &self.b, 0, n as u64 * rs);
        enc.copy_buffer_to_buffer(&x.buf, 0, &self.x, 0, n as u64 * rs);
        self.ctx.queue.submit(Some(enc.finish()));
    }

    /// Copy the workspace's solution into the device vector `x`.
    pub(super) fn store_device_solution(&self, x: &GpuArray) {
        let mut enc = self.ctx.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("store-solution") });
        enc.copy_buffer_to_buffer(&self.x, 0, &x.buf, 0, self.n as u64 * self.prec.bytes() as u64);
        self.ctx.queue.submit(Some(enc.finish()));
    }
}

/// The Krylov method of [`Work::solve_device`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DeviceMethod {
    /// Conjugate gradients with the Jacobi preconditioner: symmetric positive definite matrices.
    Pcg,
    /// BiCGStab with the Jacobi preconditioner: any matrix.
    BiCgStab,
    /// Conjugate gradients preconditioned with the aggregation multigrid cycle of [`crate::amg`]
    /// (these settings), for a symmetric positive definite matrix such as a pressure equation. The
    /// matrix is on the device: the structure of the hierarchy is built on the host from a copy
    /// of the first matrix (and again when the strong connections change, as the CPU's rule says),
    /// the values of the coarse levels are summed on the device each time. Needs
    /// [`FvDevice::solve`](super::FvDevice::solve) (which knows the mesh) or
    /// [`Work::solve_device_amg`].
    PcgAmg(AmgSettings),
}
