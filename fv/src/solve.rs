//! Iterative linear solvers for [`LduMatrix`] systems.
//!
//! * [`pcg`]: conjugate gradients for symmetric matrices such as the pressure equation, with a
//!   diagonal incomplete-Cholesky (DIC) preconditioner or, on big systems, an aggregation
//!   algebraic multigrid cycle (see [`SymSolver`] and the [`amg`](crate::amg) module).
//! * [`bicgstab`]: BiCGStab with a diagonal incomplete-LU (DILU) preconditioner, for
//!   non-symmetric matrices such as momentum and turbulence equations.
//! * [`gauss_seidel`]: simple sweeps, useful as a smoother.
//!
//! Residuals are normalised with [`LduMatrix::norm_factor`], so tolerances mean the same
//! thing whatever the size and units of the problem. The DIC and DILU preconditioners use the
//! face order (owner-sorted) for their sweeps and run in blocks of [`BLOCK`] cells.
//!
//! # Multigrid
//!
//! DIC-PCG needs more iterations the finer the mesh and the more stretched its cells or the
//! larger the jumps in the coefficients (a free surface, an overset hole), roughly with the
//! number of cells along the longest side. [`SymSolver::Amg`] makes [`pcg`] precondition with one
//! multigrid cycle instead: aggregation AMG, multicolour Gauss–Seidel smoothing in parallel and
//! independent of the number of threads, Galerkin coarse matrices by summation and a dense
//! Cholesky solve on the coarsest level. The cycle is a fixed symmetric positive-definite
//! operator, so plain CG applies. [`SymSolver::Auto`] (the default) takes AMG from
//! [`AmgSettings::auto_min_cells`] cells upwards and DIC below. The tolerances, the residual
//! normalisation, [`SolveInfo`] and the mixed-precision refinement mean the same with either.
//! The hierarchy's structure is kept per thread for the next solve on the same mesh.
//! [`bicgstab`] keeps DILU.
//!
//! # Mixed precision
//!
//! [`set_arith`] with [`Arith::Mixed`] makes [`pcg`] and [`bicgstab`] on this thread solve by
//! mixed-precision iterative refinement (FluidCraft's "single precision" for the finite-volume
//! solver, as in the mixed-precision builds of other CFD codes). The residual `r = b − A x` is
//! computed in 64-bit numbers; the correction `A d = r` is solved approximately by the same
//! preconditioned Krylov method in 32-bit numbers (a 32-bit copy of the matrix in compressed
//! rows with 32-bit indices, the preconditioner diagonal and the work vectors in 32 bits, sums
//! accumulated in 64); then `x += d` in 64 bits. That repeats until the 64-bit residual meets the
//! [`Controls`], so the converged answer is the double-precision one. The 32-bit Krylov
//! recurrence carries on from one refinement step to the next ("reliable updates"), so the
//! iterations add up to about those of a 64-bit solve; each costs less (half the bytes to move,
//! a shorter chain of dependent operations in the preconditioner sweeps). When refinement stops
//! gaining (the residual is at its 64-bit round-off floor, or the matrix is too ill-conditioned
//! for 32-bit numbers) the solve goes on in 64 bits, so it never converges worse than
//! [`Arith::Double`]. [`SolveInfo`] reports the 64-bit residuals and counts every iteration
//! (`max_iter` counts 32- and 64-bit iterations together). Mixed precision saves time, not
//! memory: the 32-bit copy comes on top of the 64-bit matrix, kept per thread for the next solve.

use crate::amg;
pub use crate::amg::{AmgSettings, Cycle, Smoother};
use crate::matrix::LduMatrix;
use crate::FvMesh;
use std::cell::{Cell, RefCell};

#[derive(Clone, Copy, Debug)]
pub struct Controls {
    /// Stop when the normalised residual falls below this.
    pub tolerance: f64,
    /// … or when it has dropped by this factor from its initial value (0 = off).
    pub rel_tol: f64,
    pub max_iter: usize,
}

impl Default for Controls {
    fn default() -> Self {
        Controls {
            tolerance: 1e-10,
            rel_tol: 0.0,
            max_iter: 2000,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SolveInfo {
    pub iterations: usize,
    pub initial_residual: f64,
    pub final_residual: f64,
    pub converged: bool,
}

/// The arithmetic of [`pcg`] and [`bicgstab`] (per thread, see [`set_arith`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Arith {
    /// 64-bit numbers throughout.
    #[default]
    Double,
    /// Iterative refinement: 32-bit inner solves, 64-bit residuals and solution.
    Mixed,
}

/// What the mixed-precision solves of this thread did since the last [`take_mixed_stats`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MixedStats {
    /// Solves that started in mixed precision.
    pub solves: usize,
    /// Reliable updates: the 32-bit correction folded into the 64-bit solution, and the true
    /// residual computed in 64 bits.
    pub updates: usize,
    /// Krylov iterations in 32-bit numbers.
    pub iterations_32: usize,
    /// Krylov iterations in 64-bit numbers, after refinement stopped gaining.
    pub iterations_64: usize,
    /// Solves that finished in 64-bit numbers.
    pub fallbacks: usize,
}

impl MixedStats {
    fn add(&mut self, o: &MixedStats) {
        self.solves += o.solves;
        self.updates += o.updates;
        self.iterations_32 += o.iterations_32;
        self.iterations_64 += o.iterations_64;
        self.fallbacks += o.fallbacks;
    }
}

/// The preconditioner of [`pcg`] (per thread, see [`set_sym_solver`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SymSolver {
    /// AMG from [`AmgSettings::auto_min_cells`] cells upwards, DIC below.
    #[default]
    Auto,
    /// Diagonal incomplete Cholesky (blocked, see [`BLOCK`]).
    Dic,
    /// Aggregation algebraic multigrid (falls back to DIC for a matrix it does not suit).
    Amg,
    /// CG on the GPU, in 64-bit numbers (see [`crate::gpu`]): with the AMG cycle on the device from
    /// [`AmgSettings::auto_min_cells`] unknowns upwards (the set-up of the hierarchy stays on the
    /// CPU and is kept like the CPU's), with the Jacobi preconditioner below. When the build has no
    /// GPU backend, no device exists, the device has no 64-bit floats, or the system does not fit
    /// the device (or AMG does not suit the matrix), [`pcg`] takes the CPU path that `Auto` would,
    /// without an error. `Auto` never chooses it.
    #[cfg(feature = "gpu")]
    Gpu,
}

thread_local! {
    static SYM: Cell<SymSolver> = const { Cell::new(SymSolver::Auto) };
    static AMG: Cell<AmgSettings> = Cell::new(AmgSettings::default());
    static AMG_SET: Cell<bool> = const { Cell::new(false) };
    static ARITH: Cell<Arith> = const { Cell::new(Arith::Double) };
    static STATS: Cell<MixedStats> = const {
        Cell::new(MixedStats { solves: 0, updates: 0, iterations_32: 0, iterations_64: 0, fallbacks: 0 })
    };
    static WORK: RefCell<Work32> = RefCell::new(Work32::default());
}

/// Set the arithmetic of the linear solvers on this thread ([`Arith::Double`] until set). A run
/// sets it once on its own thread; solves on other threads keep their own setting.
pub fn set_arith(a: Arith) {
    ARITH.with(|c| c.set(a));
}

/// The arithmetic of the linear solvers on this thread.
pub fn arith() -> Arith {
    ARITH.with(|c| c.get())
}

/// Run `f` with the linear solvers of this thread set to `a`, then restore the setting.
pub fn with_arith<R>(a: Arith, f: impl FnOnce() -> R) -> R {
    struct Restore(Arith);
    impl Drop for Restore {
        fn drop(&mut self) {
            set_arith(self.0);
        }
    }
    let _restore = Restore(arith());
    set_arith(a);
    f()
}

/// Set the preconditioner of [`pcg`] on this thread ([`SymSolver::Auto`] until set).
pub fn set_sym_solver(s: SymSolver) {
    SYM.with(|c| c.set(s));
}

/// The preconditioner of [`pcg`] on this thread.
pub fn sym_solver() -> SymSolver {
    SYM.with(|c| c.get())
}

/// Run `f` with [`pcg`] on this thread set to `s`, then restore the setting.
pub fn with_sym_solver<R>(s: SymSolver, f: impl FnOnce() -> R) -> R {
    struct Restore(SymSolver);
    impl Drop for Restore {
        fn drop(&mut self) {
            set_sym_solver(self.0);
        }
    }
    let _restore = Restore(sym_solver());
    set_sym_solver(s);
    f()
}

/// Set the multigrid settings of this thread (the defaults of [`AmgSettings`] until set).
pub fn set_amg_settings(s: AmgSettings) {
    AMG.with(|c| c.set(s));
    AMG_SET.with(|c| c.set(true));
}

/// The multigrid settings the GPU path takes: this thread's if they were set
/// ([`set_amg_settings`]), else [`AmgSettings::gpu`] (the V cycle, which suits a device).
#[cfg(feature = "gpu")]
pub(crate) fn gpu_amg_settings() -> AmgSettings {
    if AMG_SET.with(|c| c.get()) {
        amg_settings()
    } else {
        AmgSettings::gpu()
    }
}

/// The multigrid settings of this thread.
pub fn amg_settings() -> AmgSettings {
    AMG.with(|c| c.get())
}

/// The mixed-precision counts of this thread since the last call; counting starts again.
pub fn take_mixed_stats() -> MixedStats {
    STATS.with(|s| s.replace(MixedStats::default()))
}

fn record(o: &MixedStats) {
    STATS.with(|s| {
        let mut t = s.get();
        t.add(o);
        s.set(t);
    });
}

/// Vector work is split into chunks of this many entries, run in parallel; sums add the
/// chunks' partial sums in order, so results do not depend on the number of threads.
const CHUNK: usize = 4096;

fn l1(v: &[f64]) -> f64 {
    crate::team::sum_chunks(v.len(), CHUNK, |r| v[r].iter().map(|x| x.abs()).sum::<f64>())
}

fn dotv(a: &[f64], b: &[f64]) -> f64 {
    crate::team::sum_chunks(a.len(), CHUNK, |r| a[r.clone()].iter().zip(&b[r]).map(|(x, y)| x * y).sum::<f64>())
}

/// `f(i, y_i)` for every entry, chunks in parallel.
fn each(y: &mut [f64], f: impl Fn(usize, &mut f64) + Sync) {
    crate::team::chunks_mut(y, CHUNK, |k, ys| {
        for (j, v) in ys.iter_mut().enumerate() {
            f(k * CHUNK + j, v);
        }
    });
}

/// The preconditioners factorise blocks of this many consecutive cells on their own
/// (block Jacobi): couplings between blocks are left out of the factorisation, so the blocks'
/// sweeps run in parallel. The block size is fixed, not the thread count, so a solve gives the
/// same answer on any machine; meshes up to one block keep the plain sequential DIC/DILU.
pub const BLOCK: usize = 8192;

/// The internal faces inside each block, in face order (owner-sorted, as the sweeps need).
pub(crate) fn block_faces(m: &FvMesh) -> Vec<Vec<u32>> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut faces = vec![Vec::new(); m.n_cells().div_ceil(BLOCK).max(1)];
    for f in 0..m.n_internal() {
        let b = own[f] / BLOCK;
        if nb[f] / BLOCK == b {
            faces[b].push(f as u32);
        }
    }
    faces
}

fn done(c: &Controls, r0: f64, r: f64) -> bool {
    r < c.tolerance || (c.rel_tol > 0.0 && r < c.rel_tol * r0)
}

/// Whether the residual `a` is worse than `b`. One that is not a number is worse than any.
fn worse(a: f64, b: f64) -> bool {
    a > b || a.is_nan() || b.is_nan()
}

/// Whether the residual that BiCGStab's recurrence has can be off the true one by no more than the controls ask for. It drifts off it by the
/// `rounding` of the largest that it has been, `most`, since it began with the true one, `from`: no more than there is in that already as
/// long as it has not grown much.
pub(crate) fn drifts_less(most: f64, from: f64, rounding: f64, c: &Controls, r0: f64) -> bool {
    most <= 8.0 * from || most * rounding <= c.tolerance.max(c.rel_tol * r0)
}

/// Whether a solve should stop without converging: its residual is no longer a number (a matrix
/// or source with infinities or NaN, from a flow that has diverged), so no iteration brings it
/// back, and the rest of the iterations would only burn time.
fn hopeless(r: f64) -> bool {
    !r.is_finite()
}

/// Reciprocal of the incomplete-factorisation diagonal (DIC when symmetric, DILU otherwise),
/// block by block (see [`BLOCK`]).
fn ilu_diag(a: &LduMatrix, m: &FvMesh, blocks: &[Vec<u32>]) -> Vec<f64> {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut rd = a.diag.clone();
    crate::team::chunks_mut(&mut rd, BLOCK, |b, rd| {
        let (o, faces) = (b * BLOCK, &blocks[b]);
        for &f in faces {
            let f = f as usize;
            rd[nb[f] - o] -= a.upper[f] * a.lower[f] / rd[own[f] - o];
        }
        rd.iter_mut().for_each(|x| *x = 1.0 / *x);
    });
    rd
}

/// w = M⁻¹ r: the forward and backward sweeps of each block, blocks in parallel.
fn ilu_apply(a: &LduMatrix, m: &FvMesh, blocks: &[Vec<u32>], rd: &[f64], r: &[f64], w: &mut [f64]) {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    crate::team::chunks_mut(w, BLOCK, |b, w| {
        let (o, faces) = (b * BLOCK, &blocks[b]);
        for (j, v) in w.iter_mut().enumerate() {
            *v = rd[o + j] * r[o + j];
        }
        for &f in faces {
            let f = f as usize;
            w[nb[f] - o] -= rd[nb[f]] * a.lower[f] * w[own[f] - o];
        }
        for &f in faces.iter().rev() {
            let f = f as usize;
            w[own[f] - o] -= rd[own[f]] * a.upper[f] * w[nb[f] - o];
        }
    });
}

/// A system `(A + E) x = source`: the face-based matrix and its extra couplings, if any.
#[derive(Clone, Copy)]
struct System<'a> {
    a: &'a LduMatrix,
    m: &'a FvMesh,
    extra: Option<Extra<'a>>,
}

impl System<'_> {
    /// out = (A + E) v.
    fn mul(&self, v: &[f64], out: &mut [f64]) {
        self.a.mul(self.m, v, out);
        if let Some(e) = self.extra {
            e(v, out);
        }
    }
}

pub fn pcg(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls) -> SolveInfo {
    #[cfg(feature = "gpu")]
    if sym_solver() == SymSolver::Gpu {
        if let Some(info) = crate::gpu::pcg_hook(a, m, x, c) {
            return info;
        }
    }
    let norm = a.norm_factor(m, x);
    let mut r = a.residual(m, x);
    let r0 = l1(&r) / norm;
    let mut info = SolveInfo {
        iterations: 0,
        initial_residual: r0,
        final_residual: r0,
        converged: done(c, r0, r0),
    };
    if info.converged || hopeless(r0) {
        return info;
    }
    let s = amg_settings();
    let use_amg = match sym_solver() {
        SymSolver::Amg => true,
        SymSolver::Dic => false,
        SymSolver::Auto => x.len() >= s.auto_min_cells,
        // no usable device: the CPU path Auto takes
        #[cfg(feature = "gpu")]
        SymSolver::Gpu => x.len() >= s.auto_min_cells,
    };
    if use_amg && pcg_amg(a, m, x, &mut r, norm, c, &mut info, &s) {
        return info;
    }
    if arith() == Arith::Mixed {
        let sys = System { a, m, extra: None };
        if !refine(Krylov::Cg, sys, x, &mut r, norm, c, &mut info, None) {
            let before = info.iterations;
            pcg_f64(a, m, x, &mut r, norm, c, &mut info);
            record_fallback(info.iterations - before);
        }
        return info;
    }
    pcg_f64(a, m, x, &mut r, norm, c, &mut info);
    info
}

/// PCG in 64 bits from `x` with residual `r`, counting on from `info.iterations`.
fn pcg_f64(a: &LduMatrix, m: &FvMesh, x: &mut [f64], r: &mut [f64], norm: f64, c: &Controls, info: &mut SolveInfo) {
    let blocks = m.block_faces();
    let rd = ilu_diag(a, m, blocks);
    pcg_core(a, m, x, r, norm, c, info, &mut |r, z| ilu_apply(a, m, blocks, &rd, r, z), false);
}

/// PCG in 64 bits with the preconditioner `precond(r, z)` (z = M⁻¹ r); `flexible` takes the
/// Polak–Ribière beta, for a preconditioner that is not exactly one fixed symmetric operator.
#[allow(clippy::too_many_arguments)]
fn pcg_core(
    a: &LduMatrix,
    m: &FvMesh,
    x: &mut [f64],
    r: &mut [f64],
    norm: f64,
    c: &Controls,
    info: &mut SolveInfo,
    precond: &mut dyn FnMut(&[f64], &mut [f64]),
    flexible: bool,
) {
    let n = x.len();
    let r0 = info.initial_residual;
    let mut z = vec![0.0; n];
    let mut zo = if flexible { vec![0.0; n] } else { Vec::new() };
    let mut p = vec![0.0; n];
    let mut q = vec![0.0; n];
    let mut rho_old = 1.0;
    let first = info.iterations + 1;
    for it in first..=c.max_iter {
        if flexible && it != first {
            zo.copy_from_slice(&z);
        }
        precond(r, &mut z);
        let rho = dotv(r, &z);
        if it == first {
            p.copy_from_slice(&z);
        } else {
            let beta = if flexible { (rho - dotv(r, &zo)) / rho_old } else { rho / rho_old };
            each(&mut p, |i, v| *v = z[i] + beta * *v);
        }
        a.mul(m, &p, &mut q);
        let pq = dotv(&p, &q);
        // what is left is too small to square, as in BiCGStab
        if rho.abs() < 1e-300 || pq.abs() < 1e-300 {
            break;
        }
        let alpha = rho / pq;
        each(x, |i, v| *v += alpha * p[i]);
        each(r, |i, v| *v -= alpha * q[i]);
        rho_old = rho;
        info.iterations = it;
        info.final_residual = l1(r) / norm;
        if done(c, r0, info.final_residual) {
            info.converged = true;
            break;
        }
        if hopeless(info.final_residual) {
            break;
        }
    }
}

/// AMG-preconditioned CG, in 64 bits or by mixed-precision refinement. False (nothing done)
/// when AMG does not suit the matrix; the caller then runs DIC-PCG.
#[allow(clippy::too_many_arguments)]
fn pcg_amg(
    a: &LduMatrix,
    m: &FvMesh,
    x: &mut [f64],
    r: &mut [f64],
    norm: f64,
    c: &Controls,
    info: &mut SolveInfo,
    s: &AmgSettings,
) -> bool {
    let mut h = amg::take();
    if !h.update(a, m, s) {
        amg::give(h);
        amg::note(|t| t.fallbacks += 1);
        return false;
    }
    amg::note(|t| t.solves += 1);
    let flexible = h.flexible();
    let mut over = false;
    if arith() == Arith::Mixed && h.prepare32(a) {
        let mut ws = h.ws32();
        let h_ref = &*h;
        let mut pre = |r: &[f32], z: &mut [f32]| h_ref.apply32(&mut ws, r, z);
        let sys = System { a, m, extra: None };
        over = refine(Krylov::Cg, sys, x, r, norm, c, info, Some(Precond32 { apply: &mut pre, flexible }));
    }
    if !over {
        if h.prepare64(a) {
            let before = info.iterations;
            let mut ws = h.ws64();
            let h_ref = &*h;
            pcg_core(a, m, x, r, norm, c, info, &mut |r, z| h_ref.apply64(&mut ws, r, z), flexible);
            if arith() == Arith::Mixed {
                record_fallback(info.iterations - before);
            }
        } else {
            // a coarse level without a positive diagonal: DIC finishes from here
            amg::give(h);
            amg::note(|t| {
                t.solves -= 1;
                t.fallbacks += 1;
            });
            return false;
        }
    }
    amg::give(h);
    PIT.fetch_add(info.iterations, std::sync::atomic::Ordering::Relaxed);
    PSOLVES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    true
}
/// Counters for the benchmarks.
pub static PIT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub static PSOLVES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

pub fn bicgstab(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls) -> SolveInfo {
    bicgstab_with(a, m, x, c, None)
}

/// Couplings beyond the mesh faces: `extra(x, y)` adds `E x` to `y` (e.g. overset fringe rows
/// that reference donor cells on another mesh).
pub type Extra<'a> = &'a (dyn Fn(&[f64], &mut [f64]) + Sync);

/// BiCGStab for `(A + E) x = source`, where `A` is the face-based matrix and `E` holds extra
/// couplings. The DILU preconditioner is built from `A` alone, so rows that couple only through
/// `E` should keep a good diagonal in `A`. In mixed precision `E` is applied in 64 bits to the
/// 32-bit vectors of the inner solves.
pub fn bicgstab_with(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, extra: Option<Extra>) -> SolveInfo {
    let n = x.len();
    let sys = System { a, m, extra };
    let norm = a.norm_by(x, |x, ax| sys.mul(x, ax));
    let mut r = {
        let mut ax = vec![0.0; n];
        sys.mul(x, &mut ax);
        a.source.iter().zip(&ax).map(|(b, v)| b - v).collect::<Vec<f64>>()
    };
    let r0 = l1(&r) / norm;
    let mut info = SolveInfo {
        iterations: 0,
        initial_residual: r0,
        final_residual: r0,
        converged: done(c, r0, r0),
    };
    if info.converged || hopeless(r0) {
        return info;
    }
    if arith() == Arith::Mixed {
        let start = x.to_vec();
        if !refine(Krylov::BiCgStab, sys, x, &mut r, norm, c, &mut info, None) {
            let before = info.iterations;
            bicgstab_f64(sys, x, &mut r, norm, c, &mut info);
            record_fallback(info.iterations - before);
        }
        if !info.converged && worse(info.final_residual, r0) {
            x.copy_from_slice(&start);
            info.final_residual = r0;
        }
        return info;
    }
    bicgstab_f64(sys, x, &mut r, norm, c, &mut info);
    info
}

/// Solve a symmetric system `a x = source` in which the `held` cells have no equation of their own but follow the
/// others, as the interpolated cells of an overset case follow their donors: the meshes are solved as one. Held
/// at the values they had, the way [`pcg`] takes the frozen matrix, they let the meshes know of each other once a
/// solve, and it takes a dozen solves or more before a pressure that one mesh makes is felt in the other.
///
/// `follow` gives the held cells of a change of `x` what the rest of the change makes of them; it is linear. The
/// held cells of `x` fit the others on entry and still do at the end. `alone` is `a` with the held cells frozen:
/// BiCGStab has its preconditioner from it, the one [`pcg`] would take, and the residual is measured against it.
/// In 64 bits also with [`Arith::Mixed`].
pub fn joined(a: &LduMatrix, alone: &LduMatrix, m: &FvMesh, x: &mut [f64], held: &[bool], follow: &dyn Fn(&mut [f64]), c: &Controls) -> SolveInfo {
    let norm = alone.norm_factor(m, x);
    let clear = |v: &mut [f64]| v.iter_mut().zip(held).filter(|(_, h)| **h).for_each(|(v, _)| *v = 0.0);
    let residual = |x: &[f64]| {
        let mut r = a.residual(m, x);
        clear(&mut r);
        r
    };
    let mut r = residual(x);
    let r0 = l1(&r) / norm;
    let mut info = SolveInfo { iterations: 0, initial_residual: r0, final_residual: r0, converged: done(c, r0, r0) };
    if info.converged || hopeless(r0) {
        return info;
    }
    let mut go = |precond: &mut dyn FnMut(&[f64], &mut [f64])| {
        // from the start again where the recurrence breaks down or drifts off
        for start in 0..3 {
            let mut apply = |p: &[f64], y: &mut [f64], v: &mut [f64]| {
                precond(p, y);
                clear(y);
                follow(y);
                a.mul(m, y, v);
                clear(v);
            };
            bicgstab_core(x, &mut r, norm, c, &mut info, start > 0, &mut apply);
            r = residual(x);
            info.final_residual = l1(&r) / norm;
            info.converged = done(c, r0, info.final_residual);
            if info.converged || hopeless(info.final_residual) || info.iterations >= c.max_iter {
                break;
            }
        }
    };
    let s = amg_settings();
    let amg = match sym_solver() {
        SymSolver::Amg => true,
        SymSolver::Dic => false,
        _ => held.len() >= s.auto_min_cells,
    };
    if amg {
        let mut h = amg::take();
        let suits = h.update(alone, m, &s) && h.prepare64(alone);
        if suits {
            let mut ws = h.ws64();
            go(&mut |r, z| h.apply64(&mut ws, r, z));
        }
        amg::note(|t| if suits { t.solves += 1 } else { t.fallbacks += 1 });
        amg::give(h);
        if suits {
            return info;
        }
    }
    let blocks = m.block_faces();
    let rd = ilu_diag(alone, m, blocks);
    go(&mut |r, z| ilu_apply(alone, m, blocks, &rd, r, z));
    info
}

/// BiCGStab in 64 bits from `x` with residual `r`, counting on from `info.iterations`. Where the recurrence breaks down it starts again from
/// the best solution it has had, as long as that gains something.
fn bicgstab_f64(sys: System, x: &mut [f64], r: &mut [f64], norm: f64, c: &Controls, info: &mut SolveInfo) {
    let (a, m) = (sys.a, sys.m);
    let blocks = m.block_faces();
    let rd = ilu_diag(a, m, blocks);
    let mut apply = |p: &[f64], y: &mut [f64], v: &mut [f64]| {
        ilu_apply(a, m, blocks, &rd, p, y);
        sys.mul(y, v);
    };
    let true_residual = |x: &[f64], r: &mut [f64], info: &mut SolveInfo| {
        let mut ax = vec![0.0; x.len()];
        sys.mul(x, &mut ax);
        each(r, |i, ri| *ri = a.source[i] - ax[i]);
        info.final_residual = l1(r) / norm;
        info.converged = done(c, info.initial_residual, info.final_residual);
    };
    // the starts in a row that did not halve the residual
    let mut idle = 0;
    for start in 0.. {
        let from = info.final_residual;
        let way = bicgstab_core(x, r, norm, c, info, start > 0, &mut apply);
        let claimed = info.converged;
        if claimed && drifts_less(way.most, from, f64::EPSILON, c, info.initial_residual) {
            break;
        }
        true_residual(x, r, info);
        if claimed && worse(info.final_residual, way.best) {
            x.copy_from_slice(&way.at);
            true_residual(x, r, info);
        }
        idle = if info.final_residual < 0.5 * from { 0 } else { idle + 1 };
        if info.converged || idle > 1 || info.iterations >= c.max_iter || hopeless(info.final_residual) {
            break;
        }
    }
}

/// The way that BiCGStab's residual went.
struct Way {
    /// The largest residual.
    most: f64,
    /// The lowest one that an iteration went up from (infinite where none did), and the solution there.
    best: f64,
    at: Vec<f64>,
}

/// The iterations of BiCGStab: `apply(p, y, v)` gives `y` = M⁻¹ p and `v` = A y. The recurrence divides by numbers that may come close to
/// nothing, and its residual may grow without end: a solve that does not converge ends with the best solution it has had (and `r` is then not
/// the residual there). `again`: it starts once more after that, and holds its residuals against another vector than the first of them,
/// with which it would break down in the same way.
#[allow(clippy::type_complexity)]
fn bicgstab_core(x: &mut [f64], r: &mut [f64], norm: f64, c: &Controls, info: &mut SolveInfo, again: bool, apply: &mut dyn FnMut(&[f64], &mut [f64], &mut [f64])) -> Way {
    let n = x.len();
    let r0 = info.initial_residual;
    let mut rhat = r.to_vec();
    if again {
        each(&mut rhat, |i, v| *v *= if (i as u32).wrapping_mul(2654435769) >> 31 == 0 { 1.5 } else { 0.5 });
    }
    let mut way = Way { most: info.final_residual, best: f64::INFINITY, at: Vec::new() };
    let (mut rho, mut alpha, mut omega) = (1.0, 1.0, 1.0);
    let mut v = vec![0.0; n];
    let mut p = vec![0.0; n];
    let mut y = vec![0.0; n];
    let mut s = vec![0.0; n];
    let mut zz = vec![0.0; n];
    let mut t = vec![0.0; n];
    for it in info.iterations + 1..=c.max_iter {
        let rho_new = dotv(&rhat, r);
        if rho_new.abs() < 1e-300 {
            break;
        }
        let beta = (rho_new / rho) * (alpha / omega);
        rho = rho_new;
        {
            let (r, v) = (&*r, &v);
            each(&mut p, |i, pi| *pi = r[i] + beta * (*pi - omega * v[i]));
        }
        apply(&p, &mut y, &mut v);
        let rv = dotv(&rhat, &v);
        if rv.abs() < 1e-300 {
            break;
        }
        alpha = rho / rv;
        {
            let (r, v) = (&*r, &v);
            each(&mut s, |i, si| *si = r[i] - alpha * v[i]);
        }
        info.iterations = it;
        if l1(&s) / norm < c.tolerance {
            each(x, |i, xi| *xi += alpha * y[i]);
            r.copy_from_slice(&s);
            info.final_residual = l1(r) / norm;
            info.converged = true;
            break;
        }
        apply(&s, &mut zz, &mut t);
        // what is left in `s` may be too small to square: the step is its first half only then, and the last one
        let tt = dotv(&t, &t);
        let last = tt < 1e-300;
        omega = if last { 0.0 } else { dotv(&t, &s) / tt };
        each(r, |i, ri| *ri = s[i] - omega * t[i]);
        let next = l1(r) / norm;
        if worse(next, info.final_residual) && info.final_residual < way.best {
            way.best = info.final_residual;
            way.at.clear();
            way.at.extend_from_slice(x);
        }
        each(x, |i, xi| *xi += alpha * y[i] + omega * zz[i]);
        info.final_residual = next;
        way.most = way.most.max(next);
        if done(c, r0, next) {
            info.converged = true;
            break;
        }
        // (past the last of these the rounding of what the residual has grown to is more than the best one: no later iteration comes below it)
        if last || hopeless(next) || next * f64::EPSILON > way.best {
            break;
        }
    }
    if !info.converged && worse(info.final_residual, way.best) {
        x.copy_from_slice(&way.at);
        info.final_residual = way.best;
    }
    way
}

pub fn gauss_seidel(a: &LduMatrix, m: &FvMesh, x: &mut [f64], sweeps: usize) {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    for _ in 0..sweeps {
        for cell in 0..x.len() {
            let mut s = a.source[cell];
            for &f in m.mesh.cell_faces(cell) {
                if f < ni {
                    if own[f] == cell {
                        s -= a.upper[f] * x[nb[f]];
                    } else {
                        s -= a.lower[f] * x[own[f]];
                    }
                }
            }
            x[cell] = s / a.diag[cell];
        }
    }
}

/// Pick PCG for symmetric matrices and BiCGStab otherwise.
pub fn solve(a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls) -> SolveInfo {
    if a.is_symmetric() {
        pcg(a, m, x, c)
    } else {
        bicgstab(a, m, x, c)
    }
}

// ---------------------------------------------------------------------------------------------
// Mixed precision: iterative refinement with 32-bit inner solves.

/// A reliable update (the 32-bit correction folded into the 64-bit solution, and the true
/// residual put in place of the 32-bit one) is made once the 32-bit residual has dropped by
/// this factor since the previous one, ...
const DELTA: f64 = 1e-2;
/// ... or after this many iterations, whichever comes first.
const UPDATE_EVERY: usize = 50;

/// The Krylov method of the inner solves.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Krylov {
    Cg,
    BiCgStab,
}

/// The rows of a mesh's matrices in compressed form, with 32-bit indices: for each cell the
/// faces where it is the neighbour (entries left of the diagonal, from `lower`) and those where
/// it is the owner (right of the diagonal, from `upper`), each sorted by the other cell. They
/// depend on the mesh only, so they are kept from solve to solve.
#[derive(Default)]
struct Rows {
    /// The mesh they were made for: its addressing, sizes and a sample of it.
    key: [usize; 5],
    /// Row `i` has the entries `lstart[i]..lstart[i + 1]` left of the diagonal, in column
    /// `lcol` with the coefficient of face `lface`; likewise `u*` right of the diagonal.
    lstart: Vec<u32>,
    lcol: Vec<u32>,
    lface: Vec<u32>,
    ustart: Vec<u32>,
    ucol: Vec<u32>,
    uface: Vec<u32>,
}

impl Rows {
    fn key(m: &FvMesh) -> [usize; 5] {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let sample = (0..nb.len()).step_by(61).fold(0usize, |h, f| h.rotate_left(7) ^ own[f] ^ nb[f].rotate_left(29));
        [own.as_ptr() as usize, nb.as_ptr() as usize, m.n_cells(), nb.len(), sample]
    }

    /// Make the rows for `m`, unless they are made already.
    fn make(&mut self, m: &FvMesh) {
        let key = Rows::key(m);
        if key == self.key && self.lstart.len() == m.n_cells() + 1 {
            return;
        }
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (n, ni) = (m.n_cells(), nb.len());
        for (start, col, face, row, other) in [
            (&mut self.lstart, &mut self.lcol, &mut self.lface, nb, own),
            (&mut self.ustart, &mut self.ucol, &mut self.uface, own, nb),
        ] {
            start.clear();
            start.resize(n + 1, 0);
            for f in 0..ni {
                start[row[f] + 1] += 1;
            }
            for i in 0..n {
                start[i + 1] += start[i];
            }
            col.resize(ni, 0);
            face.resize(ni, 0);
            let mut next = start[..n].to_vec();
            for f in 0..ni {
                let k = next[row[f]] as usize;
                (col[k], face[k]) = (other[f] as u32, f as u32);
                next[row[f]] += 1;
            }
            for i in 0..n {
                let (a, b) = (start[i] as usize, start[i + 1] as usize);
                let (c, fc) = (&mut col[a..b], &mut face[a..b]);
                for k in 1..c.len() {
                    let mut j = k;
                    while j > 0 && c[j - 1] > c[j] {
                        c.swap(j - 1, j);
                        fc.swap(j - 1, j);
                        j -= 1;
                    }
                }
            }
        }
        self.key = key;
    }
}

/// A 32-bit copy of `scale · A` (`scale = 1 / max |diag|`, so its numbers are about 1) with
/// its DIC/DILU factorisation `M = (D + L) D⁻¹ (D + U)`, for the inner solves.
///
/// Off-diagonal entries are kept multiplied by their row's `1/D`, which takes a multiplication
/// off the chain of dependent operations in the (sequential) preconditioner sweeps. The diagonal
/// is kept as the row sum `e_i = a_ii + Σ_j a_ij`, summed in 64 bits, and products are formed
/// as `(A x)_i = e_i x_i + Σ_j a_ij (x_j − x_i)`: diffusion rows sum to nearly zero, so in the
/// usual form the 32-bit rounding of each coefficient would change how the matrix acts on
/// smooth and constant vectors (the slow modes of a pressure equation pinned in one cell) by
/// far more than their small eigenvalues; in this form constants stay exact.
#[derive(Default)]
struct Mat32 {
    rows: Rows,
    /// `a_ij / D_i` of the entries left and right of the diagonal, in the order of `rows`.
    lval: Vec<f32>,
    uval: Vec<f32>,
    /// Row sums `e_i` of `scale · A`.
    excess: Vec<f32>,
    /// `D_i` and `1 / D_i` of the factorisation of `scale · A`.
    piv: Vec<f32>,
    rd: Vec<f32>,
    /// `1 / D_i` of the factorisation of `A`, in 64 bits, while it is made.
    rd64: Vec<f64>,
    scale: f64,
}

impl Mat32 {
    /// Copy `a` (on mesh `m`). False when it does not fit 32-bit indices and numbers (or its
    /// factorisation breaks down); the solve then stays in 64 bits.
    fn load(&mut self, a: &LduMatrix, m: &FvMesh) -> bool {
        let n = a.diag.len();
        let ni = m.n_internal();
        if n >= u32::MAX as usize || ni >= u32::MAX as usize {
            return false;
        }
        self.rows.make(m);
        let big = a.diag.iter().fold(0.0f64, |s, d| s.max(d.abs()));
        let scale = if big > 0.0 && big.is_finite() { 1.0 / big } else { 1.0 };
        let unscale = 1.0 / scale;
        self.scale = scale;
        self.lval.resize(ni, 0.0);
        self.uval.resize(ni, 0.0);
        self.excess.resize(n, 0.0);
        self.piv.resize(n, 0.0);
        self.rd.resize(n, 0.0);
        self.rd64.resize(n, 0.0);
        let rows = &self.rows;
        let mut finite = true;
        // The factorisation in 64 bits, row by row: the pivot D_i = a_ii − Σ_j a_ij a_ji / D_j
        // over the cells j < i of the same block (see [`BLOCK`]) it couples to (the sum of
        // `ilu_diag`, in another order). The row sum takes every coupling.
        for i in 0..n {
            let (la, lb) = (rows.lstart[i] as usize, rows.lstart[i + 1] as usize);
            let (ua, ub) = (rows.ustart[i] as usize, rows.ustart[i + 1] as usize);
            let start = i / BLOCK * BLOCK;
            // the pivot, and the row sum
            let (mut d, mut e) = (a.diag[i], a.diag[i]);
            for k in la..lb {
                let f = rows.lface[k] as usize;
                e += a.lower[f];
                let j = rows.lcol[k] as usize;
                if j >= start {
                    d -= a.upper[f] * a.lower[f] * self.rd64[j];
                }
            }
            for k in ua..ub {
                e += a.upper[rows.uface[k] as usize];
            }
            let ri = 1.0 / d;
            self.rd64[i] = ri;
            for k in la..lb {
                self.lval[k] = (ri * a.lower[rows.lface[k] as usize]) as f32;
            }
            for k in ua..ub {
                self.uval[k] = (ri * a.upper[rows.uface[k] as usize]) as f32;
            }
            // the factorisation of scale · A has the pivots scale · D
            let (x, p, r) = ((scale * e) as f32, (scale * d) as f32, (ri * unscale) as f32);
            (self.excess[i], self.piv[i], self.rd[i]) = (x, p, r);
            finite &= x.is_finite() & p.is_finite() & r.is_finite();
        }
        finite && self.lval.iter().chain(&self.uval).all(|v| v.is_finite())
    }

    /// y = (scale · A) x, rows in parallel, in the difference form.
    fn mul(&self, x: &[f32], y: &mut [f32]) {
        const ROWS: usize = 4096;
        let r = &self.rows;
        crate::team::chunks_mut(y, ROWS, |chunk, ys| {
            let i0 = chunk * ROWS;
            for (j, yi) in ys.iter_mut().enumerate() {
                let i = i0 + j;
                let xi = x[i];
                let mut s = 0.0f32;
                let (a, b) = (r.lstart[i] as usize, r.lstart[i + 1] as usize);
                for (c, v) in r.lcol[a..b].iter().zip(&self.lval[a..b]) {
                    s += v * (x[*c as usize] - xi);
                }
                let (a, b) = (r.ustart[i] as usize, r.ustart[i + 1] as usize);
                for (c, v) in r.ucol[a..b].iter().zip(&self.uval[a..b]) {
                    s += v * (x[*c as usize] - xi);
                }
                *yi = self.excess[i] * xi + self.piv[i] * s;
            }
        });
    }

    /// w = M⁻¹ r: the forward and backward sweeps of [`ilu_apply`], row by row (the same
    /// for owner-sorted faces), each block on its own and the blocks in parallel.
    fn precond(&self, r: &[f32], w: &mut [f32]) {
        let rows = &self.rows;
        crate::team::chunks_mut(w, BLOCK, |blk, w| {
            let (s0, s1) = (blk * BLOCK, blk * BLOCK + w.len());
            for i in s0..s1 {
                let (a, b) = (rows.lstart[i] as usize, rows.lstart[i + 1] as usize);
                let mut s = self.rd[i] * r[i];
                for k in a..b {
                    let j = rows.lcol[k] as usize;
                    if j >= s0 {
                        s -= self.lval[k] * w[j - s0];
                    }
                }
                w[i - s0] = s;
            }
            for i in (s0..s1).rev() {
                let (a, b) = (rows.ustart[i] as usize, rows.ustart[i + 1] as usize);
                let mut s = w[i - s0];
                for k in a..b {
                    let j = rows.ucol[k] as usize;
                    if j < s1 {
                        s -= self.uval[k] * w[j - s0];
                    }
                }
                w[i - s0] = s;
            }
        });
    }
}

/// Σ a·b of 32-bit vectors, summed in 64 bits.
fn dot32(a: &[f32], b: &[f32]) -> f64 {
    let ((ca, ra), (cb, rb)) = (a.as_chunks::<8>(), b.as_chunks::<8>());
    let tail: f64 = ra.iter().zip(rb).map(|(x, y)| *x as f64 * *y as f64).sum();
    let mut acc = [0.0f64; 8];
    for (x, y) in ca.iter().zip(cb) {
        for k in 0..8 {
            acc[k] += x[k] as f64 * y[k] as f64;
        }
    }
    acc.iter().sum::<f64>() + tail
}

/// Σ |a| of a 32-bit vector, summed in 64 bits.
fn l1_32(a: &[f32]) -> f64 {
    let (ca, ra) = a.as_chunks::<8>();
    let tail: f64 = ra.iter().map(|x| x.abs() as f64).sum();
    let mut acc = [0.0f64; 8];
    for x in ca {
        for k in 0..8 {
            acc[k] += x[k].abs() as f64;
        }
    }
    acc.iter().sum::<f64>() + tail
}

/// The 32-bit operator of an inner solve: the matrix copy, plus the extra couplings applied in
/// 64 bits (through the scratch vectors `x64`, `y64`).
struct Op<'a> {
    mat: &'a Mat32,
    extra: Option<Extra<'a>>,
    x64: &'a mut Vec<f64>,
    y64: &'a mut Vec<f64>,
}

impl Op<'_> {
    /// y = scale · (A + E) x.
    fn mul(&mut self, x: &[f32], y: &mut [f32]) {
        self.mat.mul(x, y);
        if let Some(e) = self.extra {
            for (a, b) in self.x64.iter_mut().zip(x) {
                *a = *b as f64;
            }
            self.y64.fill(0.0);
            e(self.x64, self.y64);
            let s = self.mat.scale;
            for (a, b) in y.iter_mut().zip(self.y64.iter()) {
                *a += (s * b) as f32;
            }
        }
    }
}

/// The 64-bit side of a refinement: the solution, its true residual, and the book-keeping of the
/// reliable updates.
struct Outer<'a> {
    sys: System<'a>,
    x: &'a mut [f64],
    r: &'a mut [f64],
    ax: &'a mut [f64],
    norm: f64,
    c: &'a Controls,
    /// The normalised residual that ends the solve.
    goal: f64,
    /// The 32-bit residual is `r / rmax`: entries of at most 1, whatever the units.
    rmax: f64,
    /// The normalised true residual at the last update, and the least so far.
    res: f64,
    best: f64,
    /// Reliable updates in a row that did not halve the best residual so far.
    flat: usize,
    /// The 1-norm of the 32-bit residual just after the last update.
    last: f64,
}

/// What a reliable update found.
enum Next {
    /// Go on, with the 32-bit vectors rescaled by `g` (to the new `rmax`). The Krylov recurrence
    /// carries over when `keep`: the 32-bit residual had kept track of the true one.
    Go { g: f64, keep: bool },
    /// The solve is over: converged, or out of iterations.
    Over,
    /// Refinement stopped gaining: finish in 64 bits.
    Fallback,
}

impl Outer<'_> {
    /// Put the residual, scaled, into `r32`. False when it has no finite non-zero entries.
    fn scale_residual(&mut self, r32: &mut [f32]) -> bool {
        let rmax = self.r.iter().fold(0.0f64, |s, v| s.max(v.abs()));
        if !(rmax > 0.0 && rmax.is_finite()) {
            return false;
        }
        self.rmax = rmax;
        for (a, b) in r32.iter_mut().zip(self.r.iter()) {
            *a = (b / rmax) as f32;
        }
        self.last = l1_32(r32);
        true
    }

    /// The normalised residual that a 32-bit residual of 1-norm `l` stands for.
    fn estimate(&self, l: f64) -> f64 {
        l * self.rmax / self.norm
    }

    /// Is a reliable update due, with a 32-bit residual of 1-norm `l` after `since` iterations?
    fn due(&self, l: f64, since: usize, info: &SolveInfo) -> bool {
        l < DELTA * self.last
            || self.estimate(l) < self.goal
            || since >= UPDATE_EVERY
            || info.iterations >= self.c.max_iter
    }

    /// A reliable update: `x += d` (the correction of the scaled 32-bit system, in 64 bits),
    /// `r = b − A x` in 64 bits, `r32` = the new residual scaled, `d = 0`. `l` is the 1-norm of the
    /// 32-bit residual before the update.
    fn update(
        &mut self,
        scale: f64,
        d: &mut [f32],
        r32: &mut [f32],
        l: f64,
        info: &mut SolveInfo,
        stats: &mut MixedStats,
    ) -> Next {
        stats.updates += 1;
        if !d.iter().all(|v| v.is_finite()) {
            return Next::Fallback;
        }
        // (scale · A) d = r / rmax, so A (scale · rmax · d) = r.
        let f = scale * self.rmax;
        for (xi, di) in self.x.iter_mut().zip(d.iter()) {
            *xi += f * *di as f64;
        }
        d.fill(0.0);
        self.sys.mul(self.x, self.ax);
        for ((ri, b), v) in self.r.iter_mut().zip(&self.sys.a.source).zip(self.ax.iter()) {
            *ri = b - v;
        }
        let new = l1(self.r) / self.norm;
        info.final_residual = new;
        if done(self.c, info.initial_residual, new) {
            info.converged = true;
            return Next::Over;
        }
        // The true residual should have changed about as much as the 32-bit one says (both may
        // grow for a while: the residual of CG and BiCGStab is not monotone). Dropping much
        // less than it says, and little, is a stall: the 64-bit round-off floor, or a matrix
        // beyond what 32-bit numbers resolve. Losing four orders of magnitude from the best so
        // far is a breakdown. Either ends the refinement.
        let (got, claimed) = (new / self.res, l / self.last);
        if (got > 0.5 && got > 4.0 * claimed) || new > 1e4 * self.best {
            return Next::Fallback;
        }
        // Two updates in a row without halving the best residual: the residual sits at the
        // round-off floor, where CG only wanders. Finish in 64 bits.
        self.flat = if new < 0.5 * self.best { 0 } else { self.flat + 1 };
        if self.flat >= 2 {
            return Next::Fallback;
        }
        self.best = self.best.min(new);
        if info.iterations >= self.c.max_iter {
            return Next::Over;
        }
        let old = self.rmax;
        if !self.scale_residual(r32) {
            return Next::Fallback;
        }
        self.res = new;
        Next::Go { g: old / self.rmax, keep: got <= 2.0 * claimed }
    }
}

/// An AMG cycle as the preconditioner of the 32-bit CG: `apply(r, z)` sets `z = B r`.
struct Precond32<'a> {
    apply: &'a mut dyn FnMut(&[f32], &mut [f32]),
    /// Not exactly one fixed symmetric operator: Polak–Ribière beta.
    flexible: bool,
}

/// PCG in 32 bits on the scaled system, with reliable updates. True when the solve is over.
/// The preconditioner is the DIC factorisation in `mat`, or `amg` when given.
fn pcg_mixed(
    mat: &Mat32,
    out: &mut Outer,
    [r32, d, z, p, q, zo]: [&mut [f32]; 6],
    info: &mut SolveInfo,
    stats: &mut MixedStats,
    mut amg: Option<Precond32>,
) -> bool {
    let n = r32.len();
    let flexible = amg.as_ref().is_some_and(|a| a.flexible);
    d.fill(0.0);
    let (mut rho_old, mut fresh, mut since) = (1.0, true, 0);
    loop {
        if flexible && !fresh {
            zo.copy_from_slice(z);
        }
        match amg.as_mut() {
            Some(a) => (a.apply)(r32, z),
            None => mat.precond(r32, z),
        }
        let rho = dot32(r32, z);
        if fresh {
            p.copy_from_slice(z);
        } else {
            let beta = if flexible { ((rho - dot32(r32, zo)) / rho_old) as f32 } else { (rho / rho_old) as f32 };
            for i in 0..n {
                p[i] = z[i] + beta * p[i];
            }
        }
        mat.mul(p, q);
        let pq = dot32(p, q);
        // non-positive curvature: the 32-bit matrix is not positive definite enough
        let ok = pq > 0.0 && pq.is_finite() && rho.is_finite();
        let mut l = out.last;
        if ok {
            let alpha = (rho / pq) as f32;
            for i in 0..n {
                d[i] += alpha * p[i];
                r32[i] -= alpha * q[i];
            }
            l = l1_32(r32);
            (rho_old, fresh) = (rho, false);
            info.iterations += 1;
            stats.iterations_32 += 1;
            since += 1;
        }
        if !ok || out.due(l, since, info) {
            match out.update(mat.scale, d, r32, l, info, stats) {
                Next::Over => return true,
                Next::Fallback => return false,
                Next::Go { .. } if !ok => return false,
                Next::Go { g, keep } => {
                    since = 0;
                    let g32 = g as f32;
                    if keep && g32.is_finite() && g32 > 0.0 {
                        // the search direction carries over, in the new scale
                        p.iter_mut().for_each(|v| *v *= g32);
                        if flexible {
                            z.iter_mut().for_each(|v| *v *= g32);
                        }
                        rho_old *= g * g;
                    } else {
                        fresh = true;
                    }
                }
            }
        }
    }
}

/// BiCGStab in 32 bits on the scaled system `scale · (A + E)`, with reliable updates. True when
/// the solve is over.
fn bicgstab_mixed(
    op: &mut Op,
    out: &mut Outer,
    w: [&mut [f32]; 9],
    info: &mut SolveInfo,
    stats: &mut MixedStats,
) -> bool {
    let [r32, d, rhat, v, p, y, s, zz, t] = w;
    let n = r32.len();
    d.fill(0.0);
    let restart = |rhat: &mut [f32], v: &mut [f32], p: &mut [f32], r32: &[f32]| {
        rhat.copy_from_slice(r32);
        v.fill(0.0);
        p.fill(0.0);
        (1.0f64, 1.0f64, 1.0f64)
    };
    let (mut rho, mut alpha, mut omega) = restart(rhat, v, p, r32);
    let mut since = 0;
    loop {
        let mut l = out.last;
        // the 32-bit residual stands for one below the goal after the half step
        let mut half = false;
        let rho_new = dot32(rhat, r32);
        let mut ok = rho_new.abs() > 0.0 && rho_new.is_finite();
        if ok {
            let beta = ((rho_new / rho) * (alpha / omega)) as f32;
            rho = rho_new;
            let om = omega as f32;
            for i in 0..n {
                p[i] = r32[i] + beta * (p[i] - om * v[i]);
            }
            op.mat.precond(p, y);
            op.mul(y, v);
            let rv = dot32(rhat, v);
            ok = rv.abs() > 0.0 && rv.is_finite();
            if ok {
                alpha = rho / rv;
                let al = alpha as f32;
                for i in 0..n {
                    s[i] = r32[i] - al * v[i];
                }
                info.iterations += 1;
                stats.iterations_32 += 1;
                since += 1;
                let ls = l1_32(s);
                if out.estimate(ls) < out.goal {
                    for i in 0..n {
                        d[i] += al * y[i];
                    }
                    r32.copy_from_slice(s);
                    (l, half) = (ls, true);
                } else {
                    op.mat.precond(s, zz);
                    op.mul(zz, t);
                    let tt = dot32(t, t);
                    omega = if tt > 0.0 { dot32(t, s) / tt } else { 0.0 };
                    let om = omega as f32;
                    for i in 0..n {
                        d[i] += al * y[i] + om * zz[i];
                        r32[i] = s[i] - om * t[i];
                    }
                    l = l1_32(r32);
                    ok = omega != 0.0 && omega.is_finite();
                }
            }
        }
        if !ok || half || out.due(l, since, info) {
            match out.update(op.mat.scale, d, r32, l, info, stats) {
                Next::Over => return true,
                Next::Fallback => return false,
                // a breakdown before any iteration since the last update would come again
                Next::Go { .. } if !ok && since == 0 => return false,
                Next::Go { g, keep } => {
                    since = 0;
                    let g32 = g as f32;
                    if ok && !half && keep && g32.is_finite() && g32 > 0.0 {
                        // the recurrence carries over, in the new scale
                        p.iter_mut().for_each(|x| *x *= g32);
                        v.iter_mut().for_each(|x| *x *= g32);
                        rho *= g;
                    } else {
                        // a breakdown, or a half step: start the recurrence again from here
                        (rho, alpha, omega) = restart(rhat, v, p, r32);
                    }
                }
            }
        }
    }
}

/// The 32-bit copy of the matrix and the work vectors of the inner solves, kept per thread so
/// that a solve allocates only when the mesh grows.
#[derive(Default)]
struct Work32 {
    mat: Mat32,
    vecs: [Vec<f32>; 9],
    /// 64-bit scratch: A x for the residual, and the extra couplings' input and output.
    ax: Vec<f64>,
    x64: Vec<f64>,
    y64: Vec<f64>,
}

fn record_fallback(iterations_64: usize) {
    if iterations_64 > 0 {
        record(&MixedStats { iterations_64, fallbacks: 1, ..Default::default() });
    }
}

/// Mixed-precision iterative refinement of `x`, whose residual is `r` (normalised by `norm`).
/// True when the solve is over (converged, or out of iterations); false when it should go on in
/// 64 bits from the current `x` and `r`, which stay consistent either way.
#[allow(clippy::too_many_arguments)]
fn refine(
    kind: Krylov,
    sys: System,
    x: &mut [f64],
    r: &mut [f64],
    norm: f64,
    c: &Controls,
    info: &mut SolveInfo,
    amg: Option<Precond32>,
) -> bool {
    if info.iterations >= c.max_iter {
        return true;
    }
    let mut stats = MixedStats { solves: 1, ..Default::default() };
    // A solve inside a solve (from an extra coupling) gets a workspace of its own.
    let over = WORK.with(|cell| match cell.try_borrow_mut() {
        Ok(mut w) => refine_in(&mut w, kind, sys, x, r, norm, c, info, &mut stats, amg),
        Err(_) => refine_in(&mut Work32::default(), kind, sys, x, r, norm, c, info, &mut stats, amg),
    });
    record(&stats);
    over
}

#[allow(clippy::too_many_arguments)]
fn refine_in(
    w: &mut Work32,
    kind: Krylov,
    sys: System,
    x: &mut [f64],
    r: &mut [f64],
    norm: f64,
    c: &Controls,
    info: &mut SolveInfo,
    stats: &mut MixedStats,
    amg: Option<Precond32>,
) -> bool {
    let n = x.len();
    if !w.mat.load(sys.a, sys.m) {
        return false;
    }
    let Work32 { mat, vecs, ax, x64, y64 } = w;
    let used = match (kind, amg.as_ref().is_some_and(|a| a.flexible)) {
        (Krylov::Cg, false) => 5,
        (Krylov::Cg, true) => 6,
        _ => 9,
    };
    for v in vecs.iter_mut().take(used) {
        v.resize(n, 0.0);
    }
    ax.resize(n, 0.0);
    if sys.extra.is_some() {
        x64.resize(n, 0.0);
        y64.resize(n, 0.0);
    }
    let r0 = info.initial_residual;
    let goal = if c.rel_tol > 0.0 { c.tolerance.max(c.rel_tol * r0) } else { c.tolerance };
    let res = info.final_residual;
    let mut out = Outer { sys, x, r, ax, norm, c, goal, rmax: 1.0, res, best: res, flat: 0, last: 1.0 };
    let [r32, d, w0, w1, w2, w3, w4, w5, w6] = vecs;
    if !out.scale_residual(r32) {
        return false;
    }
    match kind {
        Krylov::Cg => pcg_mixed(mat, &mut out, [r32, d, w0, w1, w2, w3], info, stats, amg),
        Krylov::BiCgStab => {
            let mut op = Op { mat, extra: sys.extra, x64, y64 };
            bicgstab_mixed(&mut op, &mut out, [r32, d, w0, w1, w2, w3, w4, w5, w6], info, stats)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    /// Square cells that each hang on to nought a little and on to their neighbours, with no source: the answer is nought.
    fn squares(n: [usize; 2]) -> (FvMesh, LduMatrix, Vec<f64>) {
        let m = FvMesh::new(BlockMesh::new_2d(n[0], n[1], [0.0, 0.0], [1.0, 1.0], 0.1).build().unwrap());
        let mut a = LduMatrix::zeros(&m);
        a.diag.fill(4.1);
        a.upper.iter_mut().chain(a.lower.iter_mut()).for_each(|v| *v = -1.0);
        let x = (0..m.n_cells()).map(|i| 1.0 + (i as f64).sin()).collect();
        (m, a, x)
    }

    /// Something that a stream carries, by central differences and with next to nothing on the diagonal. BiCGStab's residual grows on it, to a
    /// hundred times what it began with and more, and it does not converge: it must end no worse than it began, and say how it ended.
    #[test]
    fn a_solve_that_does_not_converge_ends_no_worse_than_it_began() {
        let (m, mut a, _) = squares([16, 16]);
        a.diag.fill(1e-3);
        for f in 0..m.n_internal() {
            let s = m.mesh.face_areas()[f];
            let (p, n, half) = (m.mesh.owner()[f], m.mesh.neighbour()[f], 0.5 * (s[0] + 0.7 * s[1]) / 0.00625);
            a.diag[p] += half + 1e-3;
            a.diag[n] += 1e-3 - half;
            a.upper[f] = half - 1e-3;
            a.lower[f] = -half - 1e-3;
        }
        a.source.iter_mut().enumerate().for_each(|(i, b)| *b = (12.9898 * i as f64).sin());
        for (start, max_iter) in [(0.0, 20), (0.0, 300), (1.0, 300)] {
            for arith in [Arith::Double, Arith::Mixed] {
                let mut x: Vec<f64> = (0..m.n_cells()).map(|i| start * (1.7 * i as f64).cos()).collect();
                let norm = a.norm_factor(&m, &x);
                let info = with_arith(arith, || bicgstab(&a, &m, &mut x, &Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter }));
                let left = l1(&a.residual(&m, &x)) / norm;
                println!("{start}, {max_iter}, {arith:?}: {info:?}, left {left:.3e}");
                assert!(info.final_residual <= info.initial_residual && (left / info.final_residual - 1.0).abs() < 1e-3, "{start}, {max_iter}, {arith:?}: {info:?}, left {left}");
            }
        }
    }

    /// What is left of a system may be so small that its square is nought. It is solved then, whichever way it goes.
    #[test]
    fn a_system_too_small_to_square_is_solved() {
        let (m, a, start) = squares([8, 8]);
        for size in [1e-120, 1e-150, 1e-160, 1e-200, 1e-300] {
            for tolerance in [1e-12, 0.0] {
                let c = Controls { tolerance, rel_tol: 0.0, max_iter: 100 };
                for solver in [pcg, bicgstab] {
                    let mut x: Vec<f64> = start.iter().map(|v| size * v).collect();
                    let info = solver(&a, &m, &mut x, &c);
                    assert!(x.iter().all(|v| v.abs() <= 2.0 * size) && info.final_residual.is_finite(), "{size:e}, {tolerance:e}: {x:?}, {info:?}");
                    assert!(info.converged || tolerance == 0.0, "{size:e}: {info:?}");
                }
            }
        }
    }

    /// The pressure of an even flow is what rounding made of it, and every solve goes on from what the one before it left.
    #[test]
    fn what_a_solve_leaves_is_solved_again_and_again() {
        let (m, a, start) = squares([8, 8]);
        for solver in [pcg, bicgstab] {
            let mut x: Vec<f64> = start.iter().map(|v| 1e-16 * v).collect();
            for solve in 1..=60 {
                solver(&a, &m, &mut x, &Controls { tolerance: 1e-8, rel_tol: 0.0, max_iter: 100 });
                assert!(x.iter().all(|v| v.abs() < 1e-15), "solve {solve}: {x:?}");
            }
        }
    }
}
