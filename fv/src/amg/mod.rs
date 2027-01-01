//! Aggregation algebraic multigrid (AMG) as a conjugate-gradient preconditioner for the
//! symmetric pressure-type systems of [`LduMatrix`].
//!
//! # Method
//!
//! * **Coarsening** by plain aggregation on strong connections (Vaněk, Mandel and Brezina 1996,
//!   without the smoothing of the prolongation; Notay 2010 for the use as a preconditioner). A
//!   connection `i → j` is strong when `−a_ij ≥ θ · max_k (−a_ik)` (θ = 0.25 by default), so the
//!   aggregates follow the strong direction of anisotropic cells and stay on one side of a large
//!   jump in the coefficients. A cell with a strong neighbourhood still free starts an aggregate
//!   with those neighbours; cells left over join the neighbouring aggregate they couple to most.
//!   Rows without any off-diagonal entry (overset hole and fringe cells held by
//!   [`LduMatrix::freeze`]) are left out of the coarse levels: one smoothing sweep solves them
//!   exactly.
//! * **Coarse matrices** by Galerkin summation: `A_c = Pᵀ A P` with the piecewise-constant
//!   prolongation `P` is the sum of the fine entries over each pair of aggregates.
//! * **Smoother**: multicolour symmetric Gauss–Seidel. The cells of a level are coloured greedily
//!   once, so that no two coupled cells share a colour; the cells of one colour are updated
//!   together, in parallel. Rows are independent inside a colour, so the result does not depend on
//!   the number of threads: bit for bit. Going down the cycle the sweeps run through the colours
//!   in order, going up in reverse order, which is the transpose of the first.
//! * **Cycle**: V, W or F ([`Cycle`]), pre-smoothing with `pre_sweeps` forward sweeps and
//!   post-smoothing with `post_sweeps` backward sweeps, started from zero. The coarsest level
//!   (at most [`AmgSettings::max_coarse`] unknowns) is solved with a dense Cholesky factorisation;
//!   when that breaks down (a singular or indefinite coarse matrix) or the coarsening stalls
//!   with too large a coarsest level, a few symmetric Gauss–Seidel sweeps stand in for it.
//!
//! # A fixed symmetric positive-definite operator
//!
//! Plain CG needs the preconditioner to be one fixed symmetric positive-definite linear operator.
//! The cycle is that: no coefficient depends on the vector being smoothed (no energy-optimal
//! scaling of the coarse correction, no dot products inside the cycle), the Galerkin coarse
//! matrices are symmetric positive definite, the pre- and post-smoothers are transposes of each
//! other, and every coarse solve is symmetric: the W cycle's two coarse passes compose to
//! `2B − BAB`, the F cycle's coarse solve is the palindrome V, F, V (error propagation
//! `(I − VA)(I − FA)(I − VA)`). With `pre_sweeps != post_sweeps` the cycle is no longer symmetric;
//! the solver then uses flexible CG (Polak–Ribière), which tolerates that.
//!
//! # Reuse
//!
//! The aggregation, the coarse patterns, the colouring and the Galerkin sum lists depend on the
//! mesh and on which couplings are strong, not on the coefficients' values. They are kept per
//! thread, keyed by the mesh like the compressed rows of the mixed-precision solver. On the next
//! solve with the same mesh only the values are summed again; the aggregation is made again when
//! the set of rows without off-diagonal entries (the frozen pattern) changes, or when more than
//! 3 % of the strong/weak decisions at the fine level have flipped since it was made.
//!
//! # Precision
//!
//! The hierarchy is built in 64-bit numbers. With [`Arith::Mixed`](crate::solve::Arith) a 32-bit
//! copy serves the inner solves (matrix values, work vectors, the sweeps), while the coarsest
//! solve and the Galerkin sums stay in 64 bits. Residuals are kept as differences
//! `a_ij (x_j − x_i)` plus the row sum times `x_i`, so constants (the slow mode of a pressure
//! equation) stay exact in 32 bits.
//!
//! Everything here is called from [`crate::solve::pcg`]; see [`AmgSettings`] and
//! [`crate::solve::SymSolver`] for the switches.

mod cycle;
mod numeric;
mod setup;

use crate::matrix::LduMatrix;
use crate::FvMesh;
pub(crate) use numeric::Numeric;
pub(crate) use setup::Structure;
use std::cell::{Cell, RefCell};

pub use cycle::Ws;
// the hierarchy's pieces, for the copy of the cycle on the GPU (feature `gpu`)
#[cfg(feature = "gpu")]
pub(crate) use numeric::{factor_coarsest, factor_dense};
#[cfg(feature = "gpu")]
pub(crate) use setup::{suitable, LevelS, FLIP_LIMIT};

/// The shape of the multigrid cycle.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Cycle {
    /// One visit to the next coarser level.
    V,
    /// Two visits to the next coarser level (the coarse problem is solved twice).
    #[default]
    W,
    /// The F cycle: the coarse problem is solved by a V, an F and another V cycle (the symmetric
    /// form of "F then V", so that CG can use it).
    F,
}

/// The smoother of the multigrid cycle **on the device** (feature `gpu`). The CPU's cycle always smooths with multicolour
/// Gauss–Seidel and ignores this setting.
///
/// A device pays for every dispatch, and a Gauss–Seidel sweep is one dispatch per colour (4 to 8 on a level of an
/// unstructured mesh, twice per cycle and level); a polynomial smoother is one dispatch per degree. See the `gpu` module
/// for the numbers.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Smoother {
    /// Multicolour symmetric Gauss–Seidel: `pre_sweeps` forward and `post_sweeps` backward sweeps, as the CPU's.
    #[default]
    GaussSeidel,
    /// The Chebyshev polynomial of degree `degree` (1 to 4; the same before and after the coarse correction, so the cycle stays
    /// symmetric) in the Jacobi-preconditioned matrix `D⁻¹A`, on the interval `[λ/ratio, λ]` with `λ = 2` (the bound of
    /// Gershgorin's theorem for a matrix with a dominant diagonal: no estimate of the largest eigenvalue is made). Degree 1
    /// is damped Jacobi with `ω = 2 / (λ (1 + 1/ratio))`. The sweep counts of [`AmgSettings`] do not apply to it. A
    /// level's smoothing from a zero start costs `degree − 1` reads of its matrix, after the coarse correction `degree`.
    /// `fuse_prolong` (degree 1 only): the prolongation and the post-smoothing step are one dispatch, with the same numbers
    /// (bit for bit on the software device the tests ran on).
    Chebyshev { degree: usize, ratio: f64, fuse_prolong: bool },
}

impl Smoother {
    /// The interval ratio of [`Smoother::chebyshev`]: the iterations of the device's solves were within a few per cent of
    /// their least for ratios from 4 to 12 on the pressure matrices of the tests (a jump of 800, anisotropic and graded
    /// cells, a free surface); a larger ratio helps degree 3 and hurts degree 1 on anisotropic cells.
    pub const DEFAULT_RATIO: f64 = 6.0;

    /// Chebyshev smoothing of `degree` for the device's cycle with the interval ratio [`Smoother::DEFAULT_RATIO`], the
    /// prolongation fused into the first post-smoothing step where that is possible.
    pub fn chebyshev(degree: usize) -> Smoother {
        Smoother::Chebyshev { degree, ratio: Smoother::DEFAULT_RATIO, fuse_prolong: true }
    }

    /// Whether this is a polynomial smoother.
    pub fn is_polynomial(&self) -> bool {
        matches!(self, Smoother::Chebyshev { .. })
    }
}

/// Settings of the AMG preconditioner (per thread, see [`crate::solve::set_amg_settings`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmgSettings {
    pub cycle: Cycle,
    /// Forward Gauss–Seidel sweeps before the coarse correction (at least 1).
    pub pre_sweeps: usize,
    /// Backward Gauss–Seidel sweeps after it (at least 1). Unequal to `pre_sweeps` makes the
    /// preconditioner non-symmetric; CG then runs in its flexible form.
    pub post_sweeps: usize,
    /// With [`crate::solve::SymSolver::Auto`], AMG takes systems of at least this many cells.
    pub auto_min_cells: usize,
    /// Coarsen until a level has at most this many unknowns; that level is solved directly.
    pub max_coarse: usize,
    /// Strength-of-connection threshold θ of the aggregation.
    pub theta: f64,
    /// The smoother of the cycle on the device (the CPU's is Gauss–Seidel whatever this says).
    pub smoother: Smoother,
    /// Mixed-precision solves on the device (`DeviceMethod::PcgAmgMixed`): the conversion of the cycle's correction to 64-bit
    /// numbers, the copy of the old preconditioned residual and the two dot products of the flexible CG are one kernel (two
    /// dispatches and a vector copy fewer per iteration; the same numbers bit for bit). Ignored by the CPU and by the other
    /// device methods.
    pub fuse_convert: bool,
    /// K-cycle on the CPU (Notay): every coarse level is solved by two flexible-CG steps preconditioned by a cycle of the level
    /// below, instead of the W cycle's second pass. Fewer iterations on hard problems; CG becomes flexible. Ignored by the device.
    pub k_cycle: bool,
}

impl Default for AmgSettings {
    fn default() -> Self {
        AmgSettings {
            cycle: Cycle::W,
            pre_sweeps: 1,
            post_sweeps: 1,
            auto_min_cells: AmgSettings::AUTO_MIN_CELLS,
            max_coarse: 500,
            theta: 0.25,
            smoother: Smoother::GaussSeidel,
            fuse_convert: false,
            k_cycle: false,
        }
    }
}

impl AmgSettings {
    /// The default of [`AmgSettings::auto_min_cells`]. Measured per SIMPLEC iteration on one
    /// thread (lid-driven cavity at Re 1000, 2026-12-20): AMG takes 0.7 to 0.8 of DIC's time at
    /// 4,096 cells, 0.4 to 0.7 at 16,384 and 0.23 at 65,536 in 2D, and 0.89, 0.75 and 0.68 of it
    /// at 4,096, 32,768 and 125,000 cells in 3D (on 4 threads 0.97, 0.87 and 0.83); at 2,025
    /// cells it takes 1.5 times DIC's. DIC's iterations grow with the mesh, the cycle's hardly.
    pub const AUTO_MIN_CELLS: usize = 4_000;

    /// The settings the GPU path starts from: the defaults with the V cycle and a smaller coarsest
    /// level ([`AmgSettings::GPU_MAX_COARSE`] unknowns).
    ///
    /// * What an iteration costs on a device is its dispatches, not its arithmetic. A visit to the
    ///   next coarser level costs a handful of dispatches, and the W cycle makes two visits to every
    ///   level (a visit to level `l` per cycle is `2^l`: 268 dispatches per iteration on 5 levels
    ///   against 62 for V, before the coarse levels are fused). The V cycle needs about 1.3 to 1.6
    ///   times the iterations (24 against 18 on a 24^3 grid, 40 against 25 on 48^3), so a solve costs
    ///   2 to 3 times fewer dispatches in total, and the gap widens with every level.
    /// * The coarsest level is inverted on the host, between two submissions of the solve, every
    ///   time its values change (two pressure solves per SIMPLEC iteration): `n^3` operations, 1 to 5
    ///   ms for the default 500 unknowns on four cores, where the device's iterations take less. At
    ///   128 the inverse costs a sixtieth of that and the dense product is read by one workgroup in
    ///   a few microseconds; the extra level is free once the coarse levels run as one dispatch
    ///   (`gpu::Fuse`). It takes 15 % more iterations on a smooth 48^3 Poisson-type
    ///   problem and the same on a stiff one (jump 1000: 45 either way).
    ///
    /// `gpu::GpuSimpleOptions::default()` and the preconditioner of
    /// [`SymSolver::Gpu`](crate::solve::SymSolver) use them, unless the thread's settings
    /// were set ([`crate::solve::set_amg_settings`]); the CPU's default stays the W cycle with 500.
    pub fn gpu() -> AmgSettings {
        AmgSettings { cycle: Cycle::V, max_coarse: AmgSettings::GPU_MAX_COARSE, ..AmgSettings::default() }
    }

    /// The coarsest level of [`AmgSettings::gpu`]: at most this many unknowns.
    pub const GPU_MAX_COARSE: usize = 128;

    pub(crate) fn clamped(self) -> AmgSettings {
        AmgSettings {
            pre_sweeps: self.pre_sweeps.max(1),
            post_sweeps: self.post_sweeps.max(1),
            max_coarse: self.max_coarse.max(1),
            theta: if self.theta.is_finite() { self.theta.clamp(0.0, 1.0) } else { 0.25 },
            smoother: match self.smoother {
                Smoother::Chebyshev { degree, ratio, fuse_prolong } => {
                    Smoother::Chebyshev { degree: degree.clamp(1, 4), ratio: if ratio.is_finite() { ratio.clamp(1.5, 100.0) } else { 4.0 }, fuse_prolong }
                }
                s => s,
            },
            ..self
        }
    }
}

/// What the AMG of this thread did since the last [`take_stats`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AmgStats {
    /// Hierarchies built from scratch (aggregation, colouring).
    pub setups: usize,
    /// Hierarchies reused with new coefficients (only the Galerkin sums made again).
    pub refills: usize,
    /// Solves that ran AMG-PCG.
    pub solves: usize,
    /// Solves that asked for AMG but ran DIC-PCG, because the matrix did not suit (a row with a
    /// non-positive diagonal, a non-finite value, a mesh too big for 32-bit indices).
    pub fallbacks: usize,
    /// Levels of the latest hierarchy.
    pub levels: usize,
    /// Σ (nonzeros of all levels) / nonzeros of the fine level, of the latest hierarchy.
    pub complexity: f64,
    /// Unknowns on the coarsest level of the latest hierarchy, and whether it is solved directly.
    pub coarsest: usize,
    pub direct: bool,
}

thread_local! {
    static CACHE: RefCell<Option<Box<Amg>>> = const { RefCell::new(None) };
    static STATS: Cell<AmgStats> = const {
        Cell::new(AmgStats { setups: 0, refills: 0, solves: 0, fallbacks: 0, levels: 0, complexity: 0.0, coarsest: 0, direct: false })
    };
}

/// The AMG counts of this thread since the last call; counting starts again (the description of
/// the latest hierarchy stays).
pub fn take_stats() -> AmgStats {
    STATS.with(|s| {
        let t = s.get();
        s.set(AmgStats { setups: 0, refills: 0, solves: 0, fallbacks: 0, ..t });
        t
    })
}

pub(crate) fn note(f: impl FnOnce(&mut AmgStats)) {
    STATS.with(|s| {
        let mut t = s.get();
        f(&mut t);
        s.set(t);
    });
}

/// Forget the hierarchy kept on this thread (frees its memory).
pub fn clear_cache() {
    CACHE.with(|c| *c.borrow_mut() = None);
}

pub(crate) fn take() -> Box<Amg> {
    CACHE.with(|c| c.borrow_mut().take()).unwrap_or_default()
}

pub(crate) fn give(a: Box<Amg>) {
    CACHE.with(|c| *c.borrow_mut() = Some(a));
}

/// A hierarchy for one mesh: its structure, and the values for the matrix of the current solve
/// in 64 and 32 bits.
#[derive(Default)]
pub(crate) struct Amg {
    s: Option<Structure>,
    st: Option<AmgSettings>,
    n64: Numeric<f64>,
    n32: Numeric<f32>,
    v64: bool,
    v32: bool,
}

impl Amg {
    /// Make ready for matrix `a` on mesh `m`: keep the structure when it still fits, build it
    /// otherwise. False when AMG does not suit this matrix (the caller uses DIC).
    pub fn update(&mut self, a: &LduMatrix, m: &FvMesh, st: &AmgSettings) -> bool {
        let st = st.clamped();
        self.v64 = false;
        self.v32 = false;
        let (reuse, ok) = match &self.s {
            Some(s) => s.check(a, m, &st),
            None => (false, setup::suitable(a)),
        };
        if !ok {
            return false;
        }
        if reuse {
            self.st = Some(st);
            note(|t| t.refills += 1);
        } else {
            self.s = None;
            let Some(s) = Structure::build(a, m, &st) else {
                return false;
            };
            let (levels, complexity, coarsest) =
                (s.levels.len(), s.complexity(), s.levels.last().map_or(0, |l| l.pat.n));
            let direct = s.direct;
            note(|t| {
                t.setups += 1;
                t.levels = levels;
                t.complexity = complexity;
                t.coarsest = coarsest;
                t.direct = direct;
            });
            self.s = Some(s);
            self.st = Some(st);
        }
        true
    }

    /// The 64-bit values for `a`, the matrix `update` was called for.
    pub fn prepare64(&mut self, a: &LduMatrix) -> bool {
        if !self.v64 {
            let Some(s) = &self.s else { return false };
            self.v64 = numeric::fill(s, a, &mut self.n64);
        }
        self.v64
    }

    /// The 32-bit values for `a`.
    pub fn prepare32(&mut self, a: &LduMatrix) -> bool {
        if !self.v32 {
            let Some(s) = &self.s else { return false };
            self.v32 = numeric::fill(s, a, &mut self.n32);
        }
        self.v32
    }

    pub fn ws64(&self) -> Ws<f64> {
        Ws::new(self.s.as_ref().expect("structure"))
    }

    pub fn ws32(&self) -> Ws<f32> {
        Ws::new(self.s.as_ref().expect("structure"))
    }

    /// z = B r in 64 bits (after [`Amg::prepare64`]).
    pub fn apply64(&self, ws: &mut Ws<f64>, r: &[f64], z: &mut [f64]) {
        let (Some(s), Some(st)) = (&self.s, &self.st) else { return };
        cycle::Ctx { s, n: &self.n64, st }.apply(ws, r, z);
    }

    /// z = B r in 32 bits (after [`Amg::prepare32`]).
    pub fn apply32(&self, ws: &mut Ws<f32>, r: &[f32], z: &mut [f32]) {
        let (Some(s), Some(st)) = (&self.s, &self.st) else { return };
        cycle::Ctx { s, n: &self.n32, st }.apply(ws, r, z);
    }

    /// Whether the cycle is not symmetric (unequal sweeps), so CG must be flexible.
    pub fn flexible(&self) -> bool {
        self.st.is_some_and(|s| s.pre_sweeps != s.post_sweeps || s.k_cycle)
    }

    /// The structure made by [`Amg::update`], and the settings it was made for.
    #[cfg(feature = "gpu")]
    pub fn structure(&self) -> Option<(&Structure, AmgSettings)> {
        Some((self.s.as_ref()?, self.st?))
    }

    /// The 64-bit values (after [`Amg::prepare64`]).
    #[cfg(feature = "gpu")]
    pub fn values64(&self) -> &Numeric<f64> {
        &self.n64
    }

    /// The 32-bit values (after [`Amg::prepare32`]).
    #[cfg(feature = "gpu")]
    pub fn values32(&self) -> &Numeric<f32> {
        &self.n32
    }
}

/// The numbers the cycles work in: `f64`, or `f32` for the mixed-precision inner solves.
pub trait Real:
    Copy
    + Send
    + Sync
    + Default
    + 'static
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + std::ops::Mul<Output = Self>
    + std::ops::AddAssign
    + std::ops::SubAssign
{
    fn from_f64(x: f64) -> Self;
    fn to_f64(self) -> f64;
}

impl Real for f64 {
    fn from_f64(x: f64) -> f64 {
        x
    }
    fn to_f64(self) -> f64 {
        self
    }
}

impl Real for f32 {
    fn from_f64(x: f64) -> f32 {
        x as f32
    }
    fn to_f64(self) -> f64 {
        self as f64
    }
}

#[cfg(test)]
mod tests {
    use super::setup::NONE;
    use super::*;
    use crate::field::{Bc, ScalarField};
    use crate::ops;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    /// 4:1 flat cells, a 1000-fold jump in the coefficient, the level pinned in cell 0.
    fn problem(n: usize) -> (FvMesh, LduMatrix) {
        let m =
            FvMesh::new(BlockMesh::new([n, n, n], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap());
        let phi = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        let cf = m.mesh.face_centres();
        let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][2] > 0.5 { 1000.0 } else { 1.0 }).collect();
        let mut a = ops::laplacian(&m, &gamma, &phi, None);
        a.diag[0] *= 2.0;
        (m, a)
    }

    fn random(n: usize, seed: u64) -> Vec<f64> {
        let mut s = seed;
        (0..n)
            .map(|_| {
                s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((s >> 11) as f64 / (1u64 << 53) as f64) - 0.5
            })
            .collect()
    }

    fn dot(a: &[f64], b: &[f64]) -> f64 {
        a.iter().zip(b).map(|(x, y)| x * y).sum()
    }

    fn settings(cycle: Cycle) -> AmgSettings {
        AmgSettings { cycle, max_coarse: 40, ..AmgSettings::default() }
    }

    /// The preconditioner is one fixed symmetric positive-definite operator, for every cycle
    /// (the condition for plain CG): ⟨x, B y⟩ = ⟨y, B x⟩ and ⟨x, B x⟩ > 0.
    #[test]
    fn the_cycle_is_a_symmetric_positive_definite_operator() {
        let (m, a) = problem(12);
        let n = m.n_cells();
        for cycle in [Cycle::V, Cycle::W, Cycle::F] {
            let mut h = Amg::default();
            assert!(h.update(&a, &m, &settings(cycle)));
            assert!(h.prepare64(&a) && h.prepare32(&a));
            let mut ws = h.ws64();
            let apply = |v: &[f64], ws: &mut Ws<f64>| {
                let mut z = vec![0.0; n];
                h.apply64(ws, v, &mut z);
                z
            };
            for seed in 1..4 {
                let (x, y) = (random(n, seed), random(n, seed + 100));
                let (bx, by) = (apply(&x, &mut ws), apply(&y, &mut ws));
                let (p, q) = (dot(&x, &by), dot(&y, &bx));
                assert!((p - q).abs() <= 1e-12 * p.abs().max(q.abs()), "{cycle:?}: {p} vs {q}");
                assert!(dot(&x, &bx) > 0.0 && dot(&y, &by) > 0.0, "{cycle:?}");
                // linear: B (2x) = 2 B x
                let b2 = apply(&x.iter().map(|v| 2.0 * v).collect::<Vec<_>>(), &mut ws);
                assert!(b2.iter().zip(&bx).all(|(u, v)| (u - 2.0 * v).abs() <= 1e-14 * v.abs().max(1e-3)));
            }
            // the 32-bit copy is the same operator, to 32-bit accuracy
            let mut ws32 = h.ws32();
            let x = random(n, 7);
            let z64 = apply(&x, &mut ws);
            let x32: Vec<f32> = x.iter().map(|v| *v as f32).collect();
            let mut z32 = vec![0.0f32; n];
            h.apply32(&mut ws32, &x32, &mut z32);
            let scale = z64.iter().fold(0.0f64, |s, v| s.max(v.abs()));
            let err = z64.iter().zip(&z32).map(|(u, v)| (u - *v as f64).abs()).fold(0.0, f64::max);
            assert!(err < 1e-3 * scale, "{cycle:?}: 32-bit cycle differs by {err:e} of {scale:e}");
        }
    }

    /// The K-cycle is a (nonlinear) preconditioner for flexible CG: same answer as the W cycle, in fewer iterations,
    /// and bit for bit the same on any number of threads.
    #[test]
    fn k_cycle_solves_with_flexible_cg() {
        use crate::solve::{self, Controls, SymSolver};
        let (m, a) = problem(14);
        let n = m.n_cells();
        let run = |k: bool, threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| {
                solve::set_sym_solver(SymSolver::Amg);
                solve::set_amg_settings(AmgSettings { k_cycle: k, max_coarse: 40, ..AmgSettings::default() });
                let mut x = vec![0.0; n];
                let mut a = a.clone();
                a.source = random(n, 5);
                let sum = a.source.iter().sum::<f64>() / n as f64;
                a.source.iter_mut().for_each(|v| *v -= sum);
                let info = solve::pcg(&a, &m, &mut x, &Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 200 });
                assert!(info.converged, "k_cycle {k}: {info:?}");
                (info.iterations, x)
            })
        };
        let (iw, xw) = run(false, 1);
        let (ik, xk1) = run(true, 1);
        let (_, xk4) = run(true, 4);
        assert!(ik <= iw + 2, "K {ik} against W {iw}");
        assert_eq!(xk1, xk4);
        let d = xw.iter().zip(&xk1).map(|(u, v)| (u - v).abs()).fold(0.0, f64::max);
        let s = xw.iter().fold(0.0f64, |s, v| s.max(v.abs()));
        assert!(d < 1e-6 * s.max(1.0), "{d}");
    }

    /// Every cell is in one aggregate (but the rows left out), the Galerkin sums keep row sums
    /// (constants stay in the coarse space), and no two coupled cells share a colour.
    #[test]
    #[allow(clippy::needless_range_loop)]
    fn aggregates_galerkin_sums_and_colours() {
        let (m, mut a) = problem(10);
        // hold a block of cells: their rows have only a diagonal
        let cc = m.mesh.cell_centres();
        let frozen: Vec<bool> = (0..m.n_cells()).map(|c| cc[c][0] > 1.0 && cc[c][0] < 2.0 && cc[c][1] < 2.0).collect();
        let x0 = vec![1.0; m.n_cells()];
        a.freeze(&m, &frozen, &x0);
        let mut h = Amg::default();
        assert!(h.update(&a, &m, &settings(Cycle::V)));
        assert!(h.prepare64(&a));
        let s = h.s.as_ref().unwrap();
        assert!(s.levels.len() >= 3, "{} levels", s.levels.len());
        for (l, lv) in s.levels.iter().enumerate() {
            // proper colouring
            let mut colour = vec![0usize; lv.pat.n];
            for c in 0..lv.cstart.len() - 1 {
                for &i in &lv.order[lv.cstart[c]..lv.cstart[c + 1]] {
                    colour[i as usize] = c;
                }
            }
            for i in 0..lv.pat.n {
                for k in lv.pat.start[i]..lv.pat.start[i + 1] {
                    assert_ne!(
                        colour[i], colour[lv.pat.col[k] as usize],
                        "level {l}: rows {i} and {} coupled, same colour",
                        lv.pat.col[k]
                    );
                }
            }
            let Some(tr) = &lv.tr else { continue };
            let nc = s.levels[l + 1].pat.n;
            let fine = &h.n64.levels[l];
            let coarse = &h.n64.levels[l + 1];
            let mut sum = vec![0.0; nc];
            let mut size = vec![0usize; nc];
            for i in 0..lv.pat.n {
                let g = tr.agg[i];
                if g == NONE {
                    // left out: no off-diagonal entries at all (level 0 only has such rows)
                    assert_eq!(l, 0);
                    assert!(frozen[i], "row {i} left out but not frozen");
                    continue;
                }
                assert!((g as usize) < nc);
                sum[g as usize] += fine.excess[i];
                size[g as usize] += 1;
            }
            assert!(size.iter().all(|&k| k > 0), "empty aggregate on level {l}");
            let scale = fine.excess.iter().fold(0.0f64, |s, v| s.max(v.abs())).max(1e-300);
            for c in 0..nc {
                assert!(
                    (coarse.excess[c] - sum[c]).abs() <= 1e-9 * scale,
                    "level {l}, aggregate {c}: {} vs {}",
                    coarse.excess[c],
                    sum[c]
                );
            }
            if l == 0 {
                let left_out = tr.agg.iter().filter(|&&g| g == NONE).count();
                assert_eq!(left_out, frozen.iter().filter(|&&f| f).count());
            }
            // coarsening: the rows go down by a good factor
            assert!(
                nc * 2 < lv.pat.n - tr.agg.iter().filter(|&&g| g == NONE).count(),
                "level {l}: {} -> {nc}",
                lv.pat.n
            );
        }
        let last = s.levels.last().unwrap();
        assert!(last.pat.n <= 40 && s.direct && h.n64.chol.is_some());
    }

    #[test]
    fn a_matrix_with_a_negative_diagonal_is_refused() {
        let (m, mut a) = problem(8);
        a.diag[3] = -1.0;
        let mut h = Amg::default();
        assert!(!h.update(&a, &m, &settings(Cycle::V)));
        a.diag[3] = f64::NAN;
        assert!(!h.update(&a, &m, &settings(Cycle::V)));
    }
}
