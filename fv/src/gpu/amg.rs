//! The AMG cycle on the device.
//!
//! The set-up stays on the CPU ([`crate::amg`]: aggregation, coarse patterns, colouring, the
//! Galerkin sum lists, and the Galerkin sums themselves for each matrix). What the device gets:
//!
//! * once per hierarchy structure (per mesh, until the CPU hierarchy is built again): for every
//!   level the compressed rows (`start`, `col`), the rows sorted by colour, the aggregate of each
//!   row and the members of each aggregate, and the work vectors of the level;
//! * for every solve: the level's off-diagonal entries (`val`), its row sums and inverse diagonals,
//!   and the inverse of the coarsest matrix. These are the CPU hierarchy's numbers
//!   ([`crate::amg`]'s `Numeric`), written into buffers that stay in place, so the bind groups
//!   and the dispatch lists made for the structure stay valid from solve to solve.
//!
//! # The cycle
//!
//! The cycle is the CPU's, dispatch by dispatch ([`crate::amg`] describes it): a recursion over the
//! levels that emits one list of dispatches for the whole preconditioner `z = B r`, V, W or F,
//! with `pre_sweeps` forward and `post_sweeps` backward multicolour Gauss–Seidel sweeps. A sweep is
//! one dispatch per colour (rows of one colour are not coupled, so they update in place); the
//! restriction gives each aggregate its own thread, which adds up the residuals of its members in
//! increasing row order; the prolongation adds the coarse correction by the aggregate map. No
//! atomics anywhere: every output number is one thread's sum over a list in a fixed order. The
//! whole list is encoded into the same command encoder as the rest of a block of CG iterations;
//! nothing is read back between levels.
//!
//! # The coarsest level
//!
//! The CPU solves it with a dense Cholesky factorisation. The device does the same job as one
//! dispatch, a dense matrix-vector product with the *inverse* of the coarsest matrix, which the
//! host makes from the Cholesky factor each time the values change (a triangular inverse and a
//! product, `n³/3` multiply-adds for `n` unknowns, in a fixed order, in parallel over rows: a few
//! ms at the default 500 unknowns; 0.1 ms at the GPU's 128, `AmgSettings::GPU_MAX_COARSE`). The reason is the W cycle: it visits the coarsest level
//! `2^(L-2)` times per cycle (16 times for 6 levels), so a read-back to the host for each visit
//! would cost a device sync 16 times per CG iteration (a submit, copy, map and wait measured 56 µs on
//! the software device, which has no bus; expect 0.1 to 1 ms on a discrete GPU, to be measured), and a
//! single-workgroup forward and backward substitution needs `2n` barriers (about `n` steps of
//! some 0.1 µs each) where the product is one dispatch that reads `n²` numbers, a few µs. When the
//! factorisation breaks down (a singular pure-Neumann matrix), the CPU takes four forward and four
//! backward sweeps instead; so does the device, with the sweep kernels.
//!
//! # The coarse levels in one dispatch
//!
//! A level of a few hundred unknowns has no work for a GPU, and every dispatch of a sweep, a
//! residual or a restriction on it costs its launch and the barrier before the next. From some
//! level `L0` down, the levels of at most `Fuse::coarse_rows` unknowns (`DEFAULT_FUSE_ROWS`, 2048),
//! each in one chunk, with a dense coarsest matrix of at most 1024 unknowns, are run by *one
//! dispatch of one workgroup* (`amgfuse.wgsl`, kernel `c_fused`). The recursion that makes the
//! dispatch list (`Emit`) has a recording mode: from `L0` down it writes
//! the steps of the cycle (zero a vector, one colour of a sweep, residual, restriction,
//! prolongation, add, the dense product) as 8-word records instead of dispatches, and the kernel
//! interprets the list with all 256 threads, with a storage and a workgroup barrier after every
//! step. A thread owns a row or an aggregate and sums over its list in the stored order, as the
//! separate kernels do, so the arithmetic is the same operation for operation. The one exception is
//! the product with the coarsest inverse, which each thread sums over a whole row in order, where
//! `a_dense` adds 256 partial sums: the answers differ in the last digits (1e-16 on well-posed
//! matrices, 3e-11 relative at worst on a coefficient jump of 1000), and the tests allow 1e-10.
//!
//! The fused part is the whole of the cycle from `L0` down, so the repeated visits of a W or F
//! cycle to the small levels are steps of the same dispatch: the cost is one dispatch for every
//! visit of `L0` (one for a V cycle; a W cycle visits it as often as it visits that level), however deep the recursion below it. Its
//! structure (`ix`), values (`rv`), vectors (`fw`), the dense inverse (`dn`) and the step lists
//! (`ops`) are five buffers made with the hierarchy; the values are copied there from the levels'
//! buffers after they are filled (on the device by `encode_fused_values`; on the host path they
//! are written with the others). A hierarchy with
//! fewer than two small levels, a chunked small level, or a dense coarsest matrix over the limit
//! has no fused part and runs as before. `Fuse { coarse_rows: 0, .. }` switches it off. Where
//! the first sweep of a level starts from a zero vector (the pre-smoothing of every level below the
//! finest), the zeroing and the first colour are one kernel (`a_zero_smooth`).
//!
//! # The Chebyshev smoother (optional)
//!
//! A Gauss–Seidel sweep is one dispatch per colour, and a level of an unstructured mesh has 4 to 10 colours (2 on a
//! structured box, 6 to 8 on the coarse levels of one): a level of a V cycle is `2 c + 2` dispatches, each with its launch
//! and the barrier before the next. With [`AmgSettings::smoother`] set to [`Smoother::Chebyshev`] the levels above the fused
//! coarse part (the fused part and the coarsest level keep what they have) smooth with the Chebyshev polynomial of degree
//! `d` in `D⁻¹A` instead, on the interval `[2/ratio, 2]` (2 is Gershgorin's bound for the diagonally dominant matrices
//! the AMG accepts: no eigenvalue is estimated), the same polynomial before and after the coarse correction so that the
//! cycle stays symmetric. A step is one dispatch (`a_cheb`: the residual of a row, `D⁻¹` times it, the recurrence of the
//! direction); it reads its neighbours' values, so it writes another vector than it reads (`x` and the level's second
//! vector `x2`, swapped by the steps; the direction `d` is a third) where a sweep updates in place, and it needs neither a
//! colour list nor the colours' order. From the zero start the first step needs no matrix (`a_cheb_zero`), so the
//! pre-smoothing is `d - 1` reads of the matrix, the post-smoothing `d`. A level is `2 d + 2` dispatches, 3 for `d = 1`
//! where the prolongation is fused into the post step (`a_prolong_cheb`: the step works on `x + P xc`, made where it is
//! read, which is the same numbers as the two dispatches, bit for bit on the software device the tests ran on).
//! `d = 1` is damped Jacobi with `ω = 1/(1 + 1/ratio)`; the l1-Jacobi smoother of a matrix whose rows sum to zero is `ω = 1/2`,
//! a ratio of 1, which the setting does not allow (degree 1 at ratio 1.5, `ω = 0.6`, is the nearest). The coefficients of the steps
//! are f32 bit patterns in the dispatch's parameters ([`cheb_coefficients`] has the recurrence, and a test checks it
//! against the minimax polynomial); the vectors `x2` and `d` are made when a solve asks for the smoother and cost two
//! vectors a level (the Gauss–Seidel cycle's memory is what it was). What it costs and gains is in the `gpu` module's
//! documentation.
//!
//! # Chunks
//!
//! A level's entries (`col`, `val`) are bound in windows of at most [`Work::amg_budget`] bytes
//! (the device's binding limit, 128 MiB on some drivers), like the matrix product's entries of
//! [`GpuMesh`](super::GpuMesh): the rows are split into chunks of consecutive rows whose entries fit
//! a window, and a sweep is one dispatch per colour *and chunk* (the rows of a colour are sorted, so a
//! chunk's rows are a contiguous piece of the colour's list). A fused restriction needs all rows
//! at once, so a chunked level computes the residual per chunk into a vector and adds that up
//! over the aggregates. A dense coarsest matrix over the limit, or one row over the limit, is an
//! error (and a solve through the hook runs on the CPU instead).

use super::context::Precision;
use super::kernels::{slot, AMG_STORAGE_BUFFERS};
use super::krylov::Prog;
use super::mesh::mesh_key;
use super::work::{AmgTimes, Op, Params, Work};
use crate::amg::{self, Amg, AmgSettings, Cycle, LevelS, Numeric, Real, Smoother, Structure};
use crate::matrix::LduMatrix;
use crate::solve::{Controls, SolveInfo};
use crate::FvMesh;
use rayon::prelude::*;
use std::collections::HashMap;
use std::time::Instant;

/// Symmetric sweeps (this many forward, then as many backward) when the coarsest level has no
/// factorisation: the CPU's `COARSE_SWEEPS`.
const COARSE_SWEEPS: usize = 4;

/// Rows `c0..c1` of a level and the window `e_base .. e_base + e_len` of its entries.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RowChunk {
    pub c0: u32,
    pub c1: u32,
    pub e_base: u32,
    pub e_len: u32,
}

/// One level of the hierarchy on the device. (The buffers behind the bind groups are kept here so
/// that the level owns them; the bind groups would keep them alive anyway.)
#[allow(dead_code)]
pub(super) struct LevelG {
    pub n: usize,
    ncol: usize,
    pub(super) start: wgpu::Buffer,
    col: wgpu::Buffer,
    /// The level's values in the slot layout of the CPU hierarchy: the entries (in the order of the
    /// compressed rows), then the diagonal. The cycle's windows cover the entries only.
    pub(super) val: wgpu::Buffer,
    pub(super) ei: wgpu::Buffer,
    order: wgpu::Buffer,
    agg: Option<wgpu::Buffer>,
    mstart: Option<wgpu::Buffer>,
    members: Option<wgpu::Buffer>,
    pub chunks: Vec<RowChunk>,
    /// (first, count) in `order` of the rows of each colour in each chunk, `[chunk * ncol + colour]`.
    ranges: Vec<(u32, u32)>,
    /// Group 1 for the sweeps and the residual, one per chunk.
    pub(super) mat: Vec<wgpu::BindGroup>,
    /// Group 1 of the fused restriction (single chunk), and of the sum over aggregates.
    restrict: Option<wgpu::BindGroup>,
    gather: Option<wgpu::BindGroup>,
    /// Group 1 of the prolongation.
    prolong: Option<wgpu::BindGroup>,
    /// Work vectors: right-hand side, solution, residual and correction (levels below the finest;
    /// the finest level's are the CG's `r` and `z`), and the residual of a chunked level.
    b: Option<wgpu::Buffer>,
    x: Option<wgpu::Buffer>,
    r: Option<wgpu::Buffer>,
    e: Option<wgpu::Buffer>,
    t: Option<wgpu::Buffer>,
    /// The Chebyshev smoother's second solution vector and direction vector, and the group 1 of the fused
    /// prolongation and first step (single chunk): made by [`Work::ensure_poly`] for the levels above the fused
    /// part, when a solve asks for that smoother.
    x2: Option<wgpu::Buffer>,
    d: Option<wgpu::Buffer>,
    jprolong: Option<wgpu::BindGroup>,
}

/// What the dispatch list was made for: the cycle, the sweeps, whether the coarsest level has its dense inverse, the
/// smoother, and the fusion of the mixed-precision conversion.
pub(super) type ProgKey = (Cycle, usize, usize, bool, Smoother, bool);

/// The key of the program for the settings `set` and a coarsest level with (`dense`) or without a dense inverse.
pub(super) fn prog_key(set: &AmgSettings, dense: bool) -> ProgKey {
    (set.cycle, set.pre_sweeps, set.post_sweeps, dense, set.smoother, set.fuse_convert)
}

/// The hierarchy of one structure on the device.
pub(super) struct AmgGpu {
    /// The CPU structure it is a copy of.
    pub id: u64,
    pub levels: Vec<LevelG>,
    /// The inverse of the coarsest matrix, and the bind group that lets the dense kernel read it.
    pub(super) dense: Option<(wgpu::Buffer, wgpu::BindGroup)>,
    /// A group 1 with nothing in it, for kernels that use no level.
    plain: wgpu::BindGroup,
    pub(super) prog: Option<(ProgKey, Prog)>,
    /// The coarse levels that run as one dispatch ([`Fuse::coarse_rows`](super::Fuse)), if any.
    pub(super) fused: Option<FusedG>,
    /// Bytes of device memory the structure takes.
    pub bytes: u64,
}

impl LevelG {
    /// Whether the level has the bind group of the fused prolongation and first Chebyshev step.
    pub(super) fn has_fused_prolong(&self) -> bool {
        self.jprolong.is_some()
    }
}

impl AmgGpu {
    /// The colours of level `l`'s Gauss-Seidel sweeps.
    pub(super) fn colours(&self, l: usize) -> usize {
        self.levels[l].ncol
    }

    /// The first level of the fused coarse part, if the hierarchy has one.
    pub(super) fn fused_first(&self) -> Option<usize> {
        self.fused.as_ref().map(|f| f.first)
    }
}

/// The coarse levels of a hierarchy that the cycle runs in one dispatch of one workgroup
/// (amgfuse.wgsl): their structure, numbers and vectors in three buffers.
pub(super) struct FusedG {
    /// The first fused level (the right-hand side and solution of it are group 0's `u` and `w`).
    pub first: usize,
    ix: wgpu::Buffer,
    /// The levels' entries, excess and inverse diagonals, in elements: `[val, ei]` of each fused level.
    pub(super) rv: wgpu::Buffer,
    pub(super) offs: Vec<(u64, u64)>,
    /// Entries and rows of each fused level.
    pub(super) sizes: Vec<(u64, u64)>,
    fw: wgpu::Buffer,
    /// Where each fused level's vectors `[b, x, r, e]` are in `fw`.
    base: Vec<[u32; 4]>,
}

/// Words of a level's descriptor in amgfuse.wgsl.
const FUSE_DESC: usize = 10;
/// A vector that is group 0's `u` or `w` in amgfuse.wgsl.
const BASE_U: u32 = 0xffff_fffe;
const BASE_W: u32 = 0xffff_ffff;
/// The coarsest level is fused only up to this many unknowns: one workgroup reads its dense
/// inverse (`n^2` numbers) every time the cycle gets there.
const FUSE_DENSE_MAX: usize = 1024;

impl FusedG {
    fn bytes(&self) -> u64 {
        self.ix.size() + self.rv.size() + self.fw.size()
    }
}

fn align_down(v: usize, g: usize) -> usize {
    v / g * g
}

/// Split the rows of a level into chunks whose entries fit windows of `cap` entries; `ge` is the
/// alignment of window starts in entries.
fn row_chunks(start: &[u32], ge: usize, cap: usize) -> Result<Vec<RowChunk>, String> {
    let n = start.len() - 1;
    let nnz = start[n] as usize;
    if nnz + ge <= cap {
        return Ok(vec![RowChunk { c0: 0, c1: n as u32, e_base: 0, e_len: nnz as u32 }]);
    }
    let close = |c0: usize, c1: usize| {
        let e_base = align_down(start[c0] as usize, ge);
        RowChunk { c0: c0 as u32, c1: c1 as u32, e_base: e_base as u32, e_len: (start[c1] as usize - e_base) as u32 }
    };
    let mut chunks = Vec::new();
    let (mut c0, mut c) = (0usize, 0usize);
    while c < n {
        let base = align_down(start[c0] as usize, ge);
        let len = start[c + 1] as usize - base;
        if len + ge > cap {
            if c == c0 {
                return Err(format!("row {c} of an AMG level alone needs a window of {len} entries, over the {cap} the device binds"));
            }
            chunks.push(close(c0, c));
            c0 = c;
            continue;
        }
        c += 1;
    }
    chunks.push(close(c0, n));
    Ok(chunks)
}

/// A dot product in a fixed order (four partial sums), which the compiler can vectorise.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = [0.0f64; 4];
    let (ca, cb) = (a.chunks_exact(4), b.chunks_exact(4));
    let (ra, rb) = (ca.remainder(), cb.remainder());
    for (x, y) in ca.zip(cb) {
        for k in 0..4 {
            acc[k] += x[k] * y[k];
        }
    }
    let mut s = (acc[0] + acc[1]) + (acc[2] + acc[3]);
    for (x, y) in ra.iter().zip(rb) {
        s += x * y;
    }
    s
}

/// The inverse of the symmetric positive-definite matrix whose Cholesky factor `l` (row-major,
/// lower triangle, `n × n`) is given, as a full row-major `n × n` matrix that is exactly
/// symmetric. `L⁻¹` column by column by forward substitution, then `A⁻¹ = L⁻ᵀ L⁻¹`; every entry
/// is one dot product in a fixed order, so the number of threads changes nothing.
pub(super) fn dense_inverse(n: usize, l: &[f64]) -> Vec<f64> {
    // lt[j * n + i] = (L⁻¹)[i][j] for i >= j: row j of lt is column j of L⁻¹
    let mut lt = vec![0.0; n * n];
    lt.par_chunks_mut(n.max(1)).enumerate().for_each(|(j, colj)| {
        colj[j] = 1.0 / l[j * n + j];
        for i in j + 1..n {
            let s = dot(&l[i * n + j..i * n + i], &colj[j..i]);
            colj[i] = -s / l[i * n + i];
        }
    });
    // (A⁻¹)[i][j] = Σ_{k >= max(i, j)} (L⁻¹)[k][i] (L⁻¹)[k][j] = lt[i][k] · lt[j][k]
    let mut inv = vec![0.0; n * n];
    inv.par_chunks_mut(n.max(1)).enumerate().for_each(|(i, row)| {
        for j in i..n {
            row[j] = dot(&lt[i * n + j..i * n + n], &lt[j * n + j..j * n + n]);
        }
    });
    for i in 0..n {
        for j in 0..i {
            inv[i * n + j] = inv[j * n + i];
        }
    }
    inv
}

fn u32s(v: &[usize]) -> Vec<u32> {
    v.iter().map(|&x| x as u32).collect()
}

fn win(buf: &wgpu::Buffer, first: usize, len: usize, elem: u64) -> wgpu::BufferBinding<'_> {
    wgpu::BufferBinding { buffer: buf, offset: first as u64 * elem, size: std::num::NonZeroU64::new((len as u64 * elem).max(16)) }
}

impl Work {
    /// Solve the symmetric `a` by conjugate gradients preconditioned with the AMG cycle on the
    /// device: the CPU's `solve::pcg` with `SymSolver::Amg`, with the same hierarchy and stopping
    /// rule. The set-up (and its reuse across solves on one mesh) is the CPU's; the cycle and the
    /// CG iterations run on the device, the matrix and the vectors stay there, and the host reads
    /// a few scalars per block of iterations. `Err` when AMG does not suit the matrix (a negative
    /// diagonal, a non-finite value) or the device cannot hold the hierarchy.
    pub fn pcg_amg(&mut self, a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, st: &AmgSettings) -> Result<SolveInfo, String> {
        let mut h = amg::take();
        let r = self.pcg_amg_with(&mut h, a, m, x, c, st);
        amg::give(h);
        r
    }

    fn pcg_amg_with(&mut self, h: &mut Amg, a: &LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, st: &AmgSettings) -> Result<SolveInfo, String> {
        if mesh_key(m) != self.mesh.key {
            return Err("the mesh is not the one uploaded to this workspace".into());
        }
        if self.n == 0 && x.is_empty() {
            return Ok(SolveInfo { iterations: 0, initial_residual: 0.0, final_residual: 0.0, converged: true });
        }
        if self.ctx.limits.max_storage_buffers_per_shader_stage < AMG_STORAGE_BUFFERS {
            return Err(format!(
                "{} allows {} storage buffers per shader stage; the AMG kernels need {AMG_STORAGE_BUFFERS}",
                self.ctx.adapter_name, self.ctx.limits.max_storage_buffers_per_shader_stage
            ));
        }
        if x.len() != self.n || a.source.len() != self.n || a.diag.len() != self.n {
            return Err(format!("{} unknowns and {} source entries for a mesh of {} cells", x.len(), a.source.len(), self.n));
        }
        let st = st.clamped();
        let mut times = AmgTimes::default();
        let t = Instant::now();
        if !h.update(a, m, &st) {
            amg::note(|t| t.fallbacks += 1);
            return Err("AMG does not suit this matrix (a row with a negative diagonal, a non-finite value, or a mesh too big for 32-bit indices)".into());
        }
        times.setup = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let ok = match self.prec {
            Precision::F64 => h.prepare64(a),
            Precision::F32 => h.prepare32(a),
        };
        times.fill = t.elapsed().as_secs_f64();
        if !ok {
            amg::note(|t| t.fallbacks += 1);
            return Err("AMG does not suit this matrix (a coarse level without a positive diagonal)".into());
        }
        amg::note(|t| t.solves += 1);
        let (s, set) = h.structure().ok_or("no AMG structure")?;
        // the structure, once per hierarchy
        let t = Instant::now();
        let mut g = match self.amg.take() {
            Some(g) if g.id == s.id => g,
            _ => self.upload_amg(s)?,
        };
        self.ensure_poly(&mut g, &set);
        times.structure = t.elapsed().as_secs_f64();
        let have_chol = match self.prec {
            Precision::F64 => h.values64().chol.is_some(),
            Precision::F32 => h.values32().chol.is_some(),
        };
        let dense = s.direct && have_chol;
        // the values, every solve
        let t = Instant::now();
        times.inverse = match self.prec {
            Precision::F64 => self.write_amg_values(&mut g, s, h.values64())?,
            Precision::F32 => self.write_amg_values(&mut g, s, h.values32())?,
        };
        times.values = t.elapsed().as_secs_f64() - times.inverse;
        let key: ProgKey = prog_key(&set, dense);
        let prog = match g.prog.take() {
            Some((k, p)) if k == key => p,
            _ => self.build_pcg_amg(&g, &set, dense),
        };
        let t = Instant::now();
        let r = self.run_prog(&prog, a, x, c);
        times.solve = t.elapsed().as_secs_f64();
        self.amg_times = times;
        g.prog = Some((key, prog));
        self.amg = Some(g);
        r
    }

    /// The number of the CPU hierarchy structure the device's copy was made from (`None` before the
    /// first AMG solve). It stays while the CPU keeps its aggregation (new coefficients only
    /// change the values), and changes when the CPU builds the hierarchy again.
    pub fn amg_structure(&self) -> Option<u64> {
        self.amg.as_ref().map(|g| g.id)
    }

    /// Dispatches in one CG iteration of the last AMG solve (the cycle's and the CG's; 0 before the first).
    pub fn amg_dispatches(&self) -> usize {
        self.amg.as_ref().and_then(|g| g.prog.as_ref()).map_or(0, |(_, p)| p.dispatches_per_iteration())
    }

    /// Bytes of device memory the hierarchy of the last AMG solve takes (0 before the first).
    pub fn amg_bytes(&self) -> u64 {
        self.amg.as_ref().map_or(0, |g| g.bytes)
    }

    /// Chunks of each level of the hierarchy on the device (empty before the first AMG solve).
    pub fn amg_chunks(&self) -> Vec<usize> {
        self.amg.as_ref().map_or(Vec::new(), |g| g.levels.iter().map(|l| l.chunks.len()).collect())
    }

    /// Put the structure of `s` on the device.
    pub(super) fn upload_amg(&self, s: &Structure) -> Result<AmgGpu, String> {
        let ctx = &self.ctx;
        let rs = self.prec.bytes();
        let elem = rs.max(4);
        let align = ctx.limits.min_storage_buffer_offset_alignment.max(4) as usize;
        let ge = (align / 4).max(1);
        let cap = (self.amg_budget.min(ctx.max_binding_bytes()) / elem as u64) as usize;
        let layouts = self.kernels.amg_layouts();
        let dummy = &self.dummy_ro;
        let nl = s.levels.len();
        let fuse_from = self.fuse_start(s, ge, cap)?;
        let mut bytes = 0u64;
        let mut levels: Vec<LevelG> = Vec::with_capacity(nl);
        let bg = |entries: [&wgpu::Buffer; 6]| {
            ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("fv-amg-level"),
                layout: &layouts.bgl,
                entries: &std::array::from_fn::<_, 6, _>(|i| wgpu::BindGroupEntry { binding: i as u32, resource: entries[i].as_entire_binding() }),
            })
        };
        for (l, lv) in s.levels.iter().enumerate() {
            let LevelS { pat, order, cstart, tr } = lv;
            let n = pat.n;
            if n >= 1 << 31 || pat.nnz() >= 1 << 31 {
                return Err("an AMG level does not fit 32-bit indices on the GPU".into());
            }
            let start = u32s(&pat.start);
            let chunks = row_chunks(&start, ge, cap)?;
            let ncol = cstart.len() - 1;
            let mut ranges = vec![(0u32, 0u32); chunks.len() * ncol];
            for c in 0..ncol {
                let rows = &order[cstart[c]..cstart[c + 1]];
                for (k, ch) in chunks.iter().enumerate() {
                    let lo = rows.partition_point(|&r| r < ch.c0);
                    let hi = rows.partition_point(|&r| r < ch.c1);
                    ranges[k * ncol + c] = ((cstart[c] + lo) as u32, (hi - lo) as u32);
                }
            }
            let pad = ge + 4;
            let mut col = pat.col.clone();
            col.resize(col.len() + pad, 0);
            let start_b = ctx.storage_from("amg-start", bytemuck::cast_slice(&start));
            let col_b = ctx.storage_from("amg-col", bytemuck::cast_slice(&col));
            let val_b = ctx.storage("amg-val", ((pat.nnz() + n + pad) * rs) as u64);
            let ei_b = ctx.storage("amg-ei", (2 * n * rs) as u64);
            let order_b = ctx.storage_from("amg-order", bytemuck::cast_slice(order));
            bytes += (start.len() * 4 + col.len() * 4 + (pat.nnz() + n + pad) * rs + 2 * n * rs + n * 4) as u64;
            let (mut agg_b, mut mstart_b, mut members_b) = (None, None, None);
            if let Some(tr) = tr {
                let ms = u32s(&tr.mstart);
                agg_b = Some(ctx.storage_from("amg-agg", bytemuck::cast_slice(&tr.agg)));
                mstart_b = Some(ctx.storage_from("amg-mstart", bytemuck::cast_slice(&ms)));
                members_b = Some(ctx.storage_from("amg-members", bytemuck::cast_slice(&tr.members)));
                bytes += (tr.agg.len() * 4 + ms.len() * 4 + tr.members.len() * 4) as u64;
            }
            // group 1: windows of the entries
            let mut mat = Vec::new();
            for ch in &chunks {
                mat.push(ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("fv-amg-level"),
                    layout: &layouts.bgl,
                    entries: &[
                        wgpu::BindGroupEntry { binding: 0, resource: start_b.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::Buffer(win(&col_b, ch.e_base as usize, ch.e_len as usize, 4)) },
                        wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Buffer(win(&val_b, ch.e_base as usize, ch.e_len as usize, rs as u64)) },
                        wgpu::BindGroupEntry { binding: 3, resource: ei_b.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 4, resource: order_b.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 5, resource: dummy.as_entire_binding() },
                    ],
                }));
            }
            let (mut restrict, mut gather, mut prolong) = (None, None, None);
            if let (Some(ms), Some(mb), Some(ag)) = (&mstart_b, &members_b, &agg_b) {
                if chunks.len() == 1 {
                    let ch = chunks[0];
                    restrict = Some(ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
                        label: Some("fv-amg-restrict"),
                        layout: &layouts.bgl,
                        entries: &[
                            wgpu::BindGroupEntry { binding: 0, resource: start_b.as_entire_binding() },
                            wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::Buffer(win(&col_b, ch.e_base as usize, ch.e_len as usize, 4)) },
                            wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Buffer(win(&val_b, ch.e_base as usize, ch.e_len as usize, rs as u64)) },
                            wgpu::BindGroupEntry { binding: 3, resource: ei_b.as_entire_binding() },
                            wgpu::BindGroupEntry { binding: 4, resource: ms.as_entire_binding() },
                            wgpu::BindGroupEntry { binding: 5, resource: mb.as_entire_binding() },
                        ],
                    }));
                }
                gather = Some(bg([dummy, dummy, dummy, dummy, ms, mb]));
                prolong = Some(bg([dummy, dummy, dummy, dummy, ag, dummy]));
            }
            // vectors
            let vec = |label: &str| ctx.storage(label, (n + 1) as u64 * rs as u64);
            let (mut b, mut x, mut r, mut e) = (None, None, None, None);
            if l > 0 {
                match fuse_from {
                    // the fused levels keep their vectors in the fused pack; the first one's right-hand
                    // side and solution are written and read by the levels above it
                    Some(f) if l > f => {}
                    Some(f) if l == f => {
                        (b, x) = (Some(vec("amg-b")), Some(vec("amg-x")));
                        bytes += 2 * (n + 1) as u64 * rs as u64;
                    }
                    _ => {
                        (b, x, r, e) = (Some(vec("amg-b")), Some(vec("amg-x")), Some(vec("amg-r")), Some(vec("amg-e")));
                        bytes += 4 * (n + 1) as u64 * rs as u64;
                    }
                }
            }
            let t = (chunks.len() > 1).then(|| vec("amg-t"));
            levels.push(LevelG {
                n,
                ncol,
                start: start_b,
                col: col_b,
                val: val_b,
                ei: ei_b,
                order: order_b,
                agg: agg_b,
                mstart: mstart_b,
                members: members_b,
                chunks,
                ranges,
                mat,
                restrict,
                gather,
                prolong,
                b,
                x,
                r,
                e,
                t,
                x2: None,
                d: None,
                jprolong: None,
            });
        }
        let plain = bg([dummy, dummy, dummy, dummy, dummy, dummy]);
        let fused = match fuse_from {
            Some(f) => {
                let fg = self.upload_fused(s, f);
                bytes += fg.bytes();
                Some(fg)
            }
            None => None,
        };
        Ok(AmgGpu { id: s.id, levels, dense: None, plain, prog: None, fused, bytes })
    }

    /// The levels whose smoothing the cycle can do with a polynomial smoother: those above the fused coarse part (the
    /// coarsest level has its own solve).
    fn poly_levels(g: &AmgGpu) -> usize {
        g.fused_first().unwrap_or(g.levels.len().saturating_sub(1))
    }

    /// Make what a polynomial smoother ([`Smoother::Chebyshev`]) needs besides the Gauss–Seidel cycle's buffers, if the
    /// settings ask for one and the hierarchy does not have it yet: a second solution vector and a direction vector for
    /// each level above the fused part, and the bind group of the fused prolongation for those in one chunk. (Nothing
    /// of it is made for the Gauss–Seidel cycle: its memory is what it was.)
    pub(super) fn ensure_poly(&self, g: &mut AmgGpu, st: &AmgSettings) {
        if !st.smoother.is_polynomial() {
            return;
        }
        let ctx = &self.ctx;
        let rs = self.prec.bytes() as u64;
        let layouts = self.kernels.amg_layouts();
        let dummy = &self.dummy_ro;
        let top = Self::poly_levels(g);
        let mut added = 0u64;
        for lv in g.levels.iter_mut().take(top) {
            if lv.x2.is_some() {
                continue;
            }
            let vec = |label: &str| ctx.storage(label, (lv.n + 1) as u64 * rs);
            lv.x2 = Some(vec("amg-x2"));
            lv.d = Some(vec("amg-d"));
            added += 2 * (lv.n + 1) as u64 * rs;
            if let (1, Some(ag)) = (lv.chunks.len(), &lv.agg) {
                let ch = lv.chunks[0];
                lv.jprolong = Some(ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("fv-amg-prolong-cheb"),
                    layout: &layouts.bgl,
                    entries: &[
                        wgpu::BindGroupEntry { binding: 0, resource: lv.start.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::Buffer(win(&lv.col, ch.e_base as usize, ch.e_len as usize, 4)) },
                        wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::Buffer(win(&lv.val, ch.e_base as usize, ch.e_len as usize, rs)) },
                        wgpu::BindGroupEntry { binding: 3, resource: lv.ei.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 4, resource: ag.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 5, resource: dummy.as_entire_binding() },
                    ],
                }));
            }
        }
        g.bytes += added;
    }

    /// The first level of the fused part of the cycle: the first from which every level has at most
    /// [`Fuse::coarse_rows`](super::Fuse) rows and is one chunk, if that leaves two levels or more and
    /// the coarsest level is small enough for one workgroup to read its inverse.
    fn fuse_start(&self, s: &Structure, ge: usize, cap: usize) -> Result<Option<usize>, String> {
        let rows = self.fuse.coarse_rows;
        let nl = s.levels.len();
        if rows == 0 || nl < 2 || s.levels[nl - 1].pat.n > FUSE_DENSE_MAX {
            return Ok(None);
        }
        let mut first = nl;
        for l in (0..nl).rev() {
            let pat = &s.levels[l].pat;
            if pat.n > rows || row_chunks(&u32s(&pat.start), ge, cap)?.len() != 1 {
                break;
            }
            first = l;
        }
        Ok((nl - first >= 2).then_some(first))
    }

    /// The structure, numbers and vectors of the levels `first ..` in the buffers amgfuse.wgsl reads.
    fn upload_fused(&self, s: &Structure, first: usize) -> FusedG {
        let ctx = &self.ctx;
        let rs = self.prec.bytes() as u64;
        let nl = s.levels.len();
        let mut ix = vec![0u32; (nl - first) * FUSE_DESC];
        let (mut offs, mut sizes, mut base) = (Vec::new(), Vec::new(), Vec::new());
        let (mut rv_len, mut fw_len) = (0u64, 0u32);
        let push = |ix: &mut Vec<u32>, data: &[u32]| -> u32 {
            let o = ix.len() as u32;
            ix.extend_from_slice(data);
            o
        };
        for (r, l) in (first..nl).enumerate() {
            let LevelS { pat, order, tr, .. } = &s.levels[l];
            let (n, nnz) = (pat.n, pat.nnz());
            let st = push(&mut ix, &u32s(&pat.start));
            let cl = push(&mut ix, &pat.col);
            let od = push(&mut ix, order);
            let (ag, ms, mem) = match tr {
                Some(tr) => (push(&mut ix, &tr.agg), push(&mut ix, &u32s(&tr.mstart)), push(&mut ix, &tr.members)),
                None => (0, 0, 0),
            };
            let d = r * FUSE_DESC;
            ix[d..d + FUSE_DESC].copy_from_slice(&[n as u32, nnz as u32, st, cl, od, ag, ms, mem, rv_len as u32, (rv_len + nnz as u64) as u32]);
            offs.push((rv_len, rv_len + nnz as u64));
            sizes.push((nnz as u64, n as u64));
            rv_len += nnz as u64 + 2 * n as u64;
            let mut b = [0u32; 4];
            for (v, slot) in b.iter_mut().enumerate() {
                *slot = match (r, v) {
                    (0, 0) => BASE_U,
                    (0, 1) => BASE_W,
                    _ => {
                        let o = fw_len;
                        fw_len += n as u32;
                        o
                    }
                };
            }
            base.push(b);
        }
        FusedG {
            first,
            ix: ctx.storage_from("amg-fused-ix", bytemuck::cast_slice(&ix)),
            rv: ctx.storage("amg-fused-values", rv_len.max(1) * rs),
            offs,
            sizes,
            fw: ctx.storage("amg-fused-vectors", (fw_len as u64).max(1) * rs),
            base,
        }
    }

    /// Queue the copy of the values of the fused levels (made by the fill kernels in the levels' own
    /// buffers) into the fused pack.
    pub(super) fn encode_fused_values(&self, enc: &mut wgpu::CommandEncoder, g: &AmgGpu) {
        let Some(f) = &g.fused else { return };
        let rs = self.prec.bytes() as u64;
        for (k, lv) in g.levels[f.first..].iter().enumerate() {
            let ((vo, eo), (nnz, n)) = (f.offs[k], f.sizes[k]);
            if nnz > 0 {
                enc.copy_buffer_to_buffer(&lv.val, 0, &f.rv, vo * rs, nnz * rs);
            }
            enc.copy_buffer_to_buffer(&lv.ei, 0, &f.rv, eo * rs, 2 * n * rs);
        }
    }

    /// Make the buffer of the coarsest level's dense inverse (`nl` unknowns) and the bind group
    /// that lets the dense kernel read it, if the hierarchy does not have them yet.
    pub(super) fn ensure_dense(&self, g: &mut AmgGpu, nl: usize) -> Result<(), String> {
        if g.dense.is_some() {
            return Ok(());
        }
        let bytes = (nl * nl) as u64 * self.prec.bytes() as u64;
        let limit = self.ctx.max_binding_bytes();
        if bytes > limit {
            return Err(format!("the inverse of the {nl} coarsest unknowns takes {} MiB, over the {} MiB a binding holds", bytes >> 20, limit >> 20));
        }
        let buf = self.ctx.storage("amg-dense", bytes);
        let layouts = self.kernels.amg_layouts();
        let d = &self.dummy_ro;
        let bind = self.ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("fv-amg-dense"),
            layout: &layouts.bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: d.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: d.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: d.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: d.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 5, resource: d.as_entire_binding() },
            ],
        });
        g.bytes += bytes;
        g.dense = Some((buf, bind));
        Ok(())
    }

    /// Write the values of the CPU hierarchy `num` (and the coarsest inverse) to the device; the
    /// seconds the inverse took.
    fn write_amg_values<T: Real + bytemuck::Pod>(&self, g: &mut AmgGpu, s: &Structure, num: &Numeric<T>) -> Result<f64, String> {
        if num.levels.len() != g.levels.len() {
            return Err("the AMG values do not match the structure on the device".into());
        }
        let q = &self.ctx;
        let mut inverse_time = 0.0;
        for (l, (lv, ln)) in g.levels.iter().zip(&num.levels).enumerate() {
            q.write(&lv.val, 0, bytemuck::cast_slice(&ln.val));
            let mut ei = vec![T::default(); 2 * lv.n];
            ei.par_chunks_mut(2).zip(ln.excess.par_iter().zip(&ln.invd)).for_each(|(o, (e, d))| {
                o[0] = *e;
                o[1] = *d;
            });
            q.write(&lv.ei, 0, bytemuck::cast_slice(&ei));
            if let Some(f) = g.fused.as_ref().filter(|f| l >= f.first) {
                let ((vo, eo), nnz) = (f.offs[l - f.first], f.sizes[l - f.first].0 as usize);
                let rs = std::mem::size_of::<T>() as u64;
                q.write(&f.rv, vo * rs, bytemuck::cast_slice(&ln.val[..nnz]));
                q.write(&f.rv, eo * rs, bytemuck::cast_slice(&ei));
            }
        }
        if let (true, Some(chol)) = (s.direct, &num.chol) {
            let nl = g.levels.last().map_or(0, |l| l.n);
            self.ensure_dense(g, nl)?;
            let t = Instant::now();
            let inv = dense_inverse(nl, chol);
            let inv: Vec<T> = inv.par_iter().map(|&v| T::from_f64(v)).collect();
            inverse_time = t.elapsed().as_secs_f64();
            q.write(&g.dense.as_ref().unwrap().0, 0, bytemuck::cast_slice(&inv));
        }
        Ok(inverse_time)
    }
}

/// Which of a level's four work vectors.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum V {
    B,
    X,
    R,
    E,
    /// The Chebyshev smoother's second solution vector, and its direction.
    X2,
    D,
}

/// What the recursion emits: a dispatch, or one visit of the fused coarse part (the list of
/// steps, by its number).
enum Item {
    Op(Op),
    Fused(usize),
}

/// The Chebyshev iteration of the polynomial smoother on `D⁻¹A`, whose spectrum lies in `[λ/ratio, λ]` with `λ = 2`: the
/// coefficients `(cd, cr)` of its steps `0 .. degree`, so that step `k` is `d_k = cd d_(k-1) + cr D⁻¹ (b - A x_k)`,
/// `x_(k+1) = x_k + d_k`. (Step 0 has no earlier direction: `cd = 0`, `cr = 1/θ`, the centre of the interval, which with
/// `degree` 1 is damped Jacobi.) With `θ = (hi + lo)/2`, `δ = (hi - lo)/2`, `σ = θ/δ`: `ρ_0 = 1/σ`,
/// `ρ_k = 1 / (2σ - ρ_(k-1))`, `cd = ρ_k ρ_(k-1)`, `cr = 2 ρ_k / δ`.
pub(super) fn cheb_coefficients(degree: usize, ratio: f64) -> Vec<(f64, f64)> {
    let (hi, lo) = (2.0, 2.0 / ratio);
    let (theta, delta) = (0.5 * (hi + lo), 0.5 * (hi - lo));
    let sigma = theta / delta;
    let mut out = vec![(0.0, 1.0 / theta)];
    let mut rho = 1.0 / sigma;
    for _ in 1..degree.max(1) {
        let next = 1.0 / (2.0 * sigma - rho);
        out.push((next * rho, 2.0 * next / delta));
        rho = next;
    }
    out
}

/// The recursion that emits the dispatches of one application `z = B r` of the cycle.
///
/// The fused coarse part (levels from [`FusedG::first`] down) is made by the same recursion, run
/// once in recording mode: the steps it would dispatch go into a list of 8-word records for
/// amgfuse.wgsl instead, and a visit of the part is one dispatch that runs the list.
struct Emit<'a> {
    w: &'a Work,
    g: &'a AmgGpu,
    /// The CG's `z`, the solution vector of the finest level (its right-hand side is `w.r`).
    z: &'a wgpu::Buffer,
    st: AmgSettings,
    dense: bool,
    /// Dispatches made so far, by what they do: the same dispatch at the same level on the same
    /// vectors is made once and cloned where the cycle visits it again.
    made: HashMap<(u8, u32, u32, u8, u8, u8), Op>,
    out: Vec<Item>,
    /// The steps being recorded for the fused part, as words.
    rec: Option<Vec<u32>>,
    /// The recorded lists, and which list the visits of each kind of cycle run.
    lists: Vec<Vec<u32>>,
    list_of: HashMap<(bool, u8), usize>,
}

fn vi(v: V) -> u8 {
    v as u8
}

impl<'a> Emit<'a> {
    fn buf(&self, l: usize, v: V) -> &'a wgpu::Buffer {
        if l == 0 {
            return match v {
                V::B => &self.w.r,
                V::X => self.z,
                V::X2 => self.g.levels[0].x2.as_ref().expect("polynomial smoother vectors"),
                V::D => self.g.levels[0].d.as_ref().expect("polynomial smoother vectors"),
                _ => unreachable!("the finest level has no residual or correction vector"),
            };
        }
        let lv = &self.g.levels[l];
        match v {
            V::B => lv.b.as_ref(),
            V::X => lv.x.as_ref(),
            V::R => lv.r.as_ref(),
            V::E => lv.e.as_ref(),
            V::X2 => lv.x2.as_ref(),
            V::D => lv.d.as_ref(),
        }
        .expect("level vector")
    }

    fn emit(&mut self, key: (u8, u32, u32, u8, u8, u8), make: impl FnOnce(&Emit<'a>) -> Op) {
        if !self.made.contains_key(&key) {
            let mut op = make(self);
            op.level = key.1 as u16;
            self.made.insert(key, op);
        }
        self.out.push(Item::Op(self.made[&key].clone()));
    }

    // ---- recording the fused part

    /// A step of the fused part: `kind`, the level (relative to the first fused one), up to six words.
    fn record(&mut self, kind: u32, l: usize, args: [u32; 6]) {
        let first = self.g.fused.as_ref().expect("fused levels").first;
        let rec = self.rec.as_mut().expect("recording");
        rec.push(kind);
        rec.push((l - first) as u32);
        rec.extend_from_slice(&args);
    }

    /// Where vector `v` of level `l` is, for a step of the fused part.
    fn vb(&self, l: usize, v: V) -> u32 {
        let f = self.g.fused.as_ref().expect("fused levels");
        f.base[l - f.first][vi(v) as usize]
    }

    /// A visit of the fused part from the level `l` down, of the kind of cycle `kind`: `top` when
    /// the part is the whole cycle (the first level is the finest, and the visit is a cycle on it
    /// and not the coarse problem of the level above).
    fn visit_fused(&mut self, l: usize, kind: Cycle, top: bool) {
        let idx = match self.list_of.get(&(top, kind as u8)) {
            Some(&i) => i,
            None => {
                self.rec = Some(Vec::new());
                if top {
                    self.cycle(l, kind, V::B, V::X);
                } else {
                    self.coarse(l, kind);
                }
                self.lists.push(self.rec.take().unwrap());
                self.list_of.insert((top, kind as u8), self.lists.len() - 1);
                self.lists.len() - 1
            }
        };
        self.out.push(Item::Fused(idx));
    }

    // ---- the steps

    fn zero(&mut self, l: usize, x: V) {
        if self.rec.is_some() {
            let xb = self.vb(l, x);
            self.record(0, l, [xb, 0, 0, 0, 0, 0]);
            return;
        }
        let key = (0, l as u32, 0, vi(x), 0, 0);
        self.emit(key, |e| {
            let n = e.g.levels[l].n;
            e.w.amg_op("a_zero", None, None, Some(e.buf(l, x)), Params { n: n as u32, guard: 1, ..Default::default() }, n, &e.g.plain)
        });
    }

    /// One sweep of the level through its colours (in order, or in reverse order).
    fn sweep(&mut self, l: usize, b: V, x: V, forward: bool) {
        self.sweep_from(l, b, x, forward, 0);
    }

    /// The colours of a sweep from the `from`-th on.
    fn sweep_from(&mut self, l: usize, b: V, x: V, forward: bool, from: usize) {
        let ncol = self.g.levels[l].ncol;
        let colour = |step: usize| if forward { step } else { ncol - 1 - step };
        let group = self.w.dispatch_options.group_colours && self.rec.is_none() && self.g.levels[l].chunks.len() == 1;
        let mut step = from;
        while step < ncol {
            let c = colour(step);
            if group {
                // A single workgroup can order several small colours with storage
                // barriers. The six spare parameter words hold their widths in
                // traversal order. Leave larger colours parallel across the device.
                let ranges = &self.g.levels[l].ranges;
                let mut widths = [0u32; 6];
                let mut len = 0;
                while len < widths.len() && step + len < ncol {
                    let width = ranges[colour(step + len)].1;
                    if width == 0 || width > 256 {
                        break;
                    }
                    widths[len] = width;
                    len += 1;
                }
                if len >= 2 {
                    let (first, count) = ranges[c];
                    let key = (12, l as u32, c as u32, vi(b), vi(x), forward as u8);
                    self.emit(key, |e| {
                        let lv = &e.g.levels[l];
                        let [b0, b1, b2, b3, b4, b5] = widths;
                        let p = Params {
                            n: widths.iter().sum(),
                            i0: if forward { first } else { first + count },
                            i1: lv.chunks[0].e_base,
                            i2: len as u32,
                            sgn: if forward { 1 } else { -1 },
                            guard: 1,
                            b0, b1, b2, b3, b4, b5,
                        };
                        // Exactly one workgroup, even when the sum of widths exceeds 256.
                        e.w.amg_op("a_smooth_small", Some(e.buf(l, b)), None, Some(e.buf(l, x)), p, 1, &lv.mat[0])
                    });
                    step += len;
                    continue;
                }
            }
            step += 1;
            for k in 0..self.g.levels[l].chunks.len() {
                let (first, count) = self.g.levels[l].ranges[k * ncol + c];
                if count == 0 {
                    continue;
                }
                if self.rec.is_some() {
                    let (bb, xb) = (self.vb(l, b), self.vb(l, x));
                    self.record(1, l, [first, count, bb, xb, 0, 0]);
                    continue;
                }
                let key = (1, l as u32, (k * ncol + c) as u32, vi(b), vi(x), 0);
                self.emit(key, |e| {
                    let lv = &e.g.levels[l];
                    let p = Params { n: count, i0: first, i1: lv.chunks[k].e_base, guard: 1, ..Default::default() };
                    e.w.amg_op("a_smooth", Some(e.buf(l, b)), None, Some(e.buf(l, x)), p, count as usize, &lv.mat[k])
                });
            }
        }
    }

    /// `r = b - A x` on every row of the level.
    fn residual(&mut self, l: usize, b: V, x: V, r: &'a wgpu::Buffer, rid: u8) {
        for k in 0..self.g.levels[l].chunks.len() {
            let key = (2, l as u32, k as u32, vi(b), vi(x), rid);
            self.emit(key, |e| {
                let lv = &e.g.levels[l];
                let ch = lv.chunks[k];
                let p = Params { n: ch.c1 - ch.c0, i0: ch.c0, i1: ch.e_base, guard: 1, ..Default::default() };
                e.w.amg_op("a_resid", Some(e.buf(l, b)), Some(e.buf(l, x)), Some(r), p, (ch.c1 - ch.c0) as usize, &lv.mat[k])
            });
        }
    }

    /// `r = b - A x` into the level's residual vector.
    fn residual_vec(&mut self, l: usize, b: V, x: V) {
        if self.rec.is_some() {
            let (bb, xb, rb) = (self.vb(l, b), self.vb(l, x), self.vb(l, V::R));
            self.record(2, l, [bb, xb, rb, 0, 0, 0]);
            return;
        }
        let g: &'a AmgGpu = self.g;
        let rb = g.levels[l].r.as_ref().expect("residual vector");
        self.residual(l, b, x, rb, vi(V::R));
    }

    /// The right-hand side of the next coarser level: the sum over each aggregate of the residual.
    fn restrict(&mut self, l: usize, b: V, x: V) {
        if self.rec.is_some() {
            let (bb, xb, cb) = (self.vb(l, b), self.vb(l, x), self.vb(l + 1, V::B));
            self.record(3, l, [bb, xb, cb, 0, 0, 0]);
            return;
        }
        let (nc, fused) = (self.g.levels[l + 1].n, self.g.levels[l].restrict.is_some());
        if fused {
            let key = (3, l as u32, 0, vi(b), vi(x), 0);
            self.emit(key, |e| {
                let lv = &e.g.levels[l];
                let p = Params { n: nc as u32, i1: lv.chunks[0].e_base, guard: 1, ..Default::default() };
                e.w.amg_op("a_restrict", Some(e.buf(l, b)), Some(e.buf(l, x)), Some(e.buf(l + 1, V::B)), p, nc, lv.restrict.as_ref().unwrap())
            });
        } else {
            let g: &'a AmgGpu = self.g;
            let t = g.levels[l].t.as_ref().expect("chunked level has a residual vector");
            self.residual(l, b, x, t, 4);
            let key = (4, l as u32, 0, 0, 0, 0);
            self.emit(key, |e| {
                let lv = &e.g.levels[l];
                e.w.amg_op("a_gather", None, Some(t), Some(e.buf(l + 1, V::B)), Params { n: nc as u32, guard: 1, ..Default::default() }, nc, lv.gather.as_ref().unwrap())
            });
        }
    }

    /// `x += P xc`.
    fn prolong(&mut self, l: usize, x: V) {
        if self.rec.is_some() {
            let (xb, cx) = (self.vb(l, x), self.vb(l + 1, V::X));
            self.record(4, l, [xb, cx, 0, 0, 0, 0]);
            return;
        }
        let key = (5, l as u32, 0, vi(x), 0, 0);
        self.emit(key, |e| {
            let lv = &e.g.levels[l];
            let n = lv.n;
            e.w.amg_op("a_prolong", Some(e.buf(l + 1, V::X)), None, Some(e.buf(l, x)), Params { n: n as u32, guard: 1, ..Default::default() }, n, lv.prolong.as_ref().unwrap())
        });
    }

    /// `x += e` (the ones in `sc[ONE]` make it an add).
    fn add(&mut self, l: usize, x: V, ee: V) {
        if self.rec.is_some() {
            let (xb, eb) = (self.vb(l, x), self.vb(l, ee));
            self.record(5, l, [xb, eb, 0, 0, 0, 0]);
            return;
        }
        let key = (6, l as u32, 0, vi(x), vi(ee), 0);
        self.emit(key, |e| {
            let n = e.g.levels[l].n;
            let p = Params { n: n as u32, i0: slot::ONE, sgn: 1, guard: 1, ..Default::default() };
            e.w.op("k_axpy", Some(e.buf(l, ee)), None, Some(e.buf(l, x)), p, super::work::dispatch_dims(e.w.max_groups, n), None)
        });
    }

    /// The coarsest level: `x = A⁻¹ b` by the dense product, or by symmetric sweeps.
    fn direct(&mut self, l: usize, b: V, x: V) {
        if self.dense {
            if self.rec.is_some() {
                let (bb, xb) = (self.vb(l, b), self.vb(l, x));
                self.record(6, l, [bb, xb, 0, 0, 0, 0]);
                return;
            }
            let key = (7, l as u32, 0, vi(b), vi(x), 0);
            self.emit(key, |e| {
                let n = e.g.levels[l].n;
                let bind = &e.g.dense.as_ref().expect("dense inverse").1;
                // a workgroup (256 items) per row
                e.w.amg_op("a_dense", Some(e.buf(l, b)), None, Some(e.buf(l, x)), Params { n: n as u32, guard: 1, ..Default::default() }, n * 256, bind)
            });
        } else {
            self.zero(l, x);
            for _ in 0..COARSE_SWEEPS {
                self.sweep(l, b, x, true);
            }
            for _ in 0..COARSE_SWEEPS {
                self.sweep(l, b, x, false);
            }
        }
    }

    /// `x = 0` and the first colour of the first forward sweep (from a zero start the colour's
    /// rows do not depend on their neighbours): one dispatch for what [`Emit::zero`] and the
    /// sweep's first dispatch do. A level in chunks keeps the two.
    fn zero_and_first_colour(&mut self, l: usize, b: V, x: V) {
        let lv = &self.g.levels[l];
        if self.rec.is_some() || lv.chunks.len() != 1 || lv.ncol == 0 {
            self.zero(l, x);
            self.sweep(l, b, x, true);
            return;
        }
        let (n, count) = (lv.n, lv.ranges[0].1);
        let key = (8, l as u32, 0, vi(b), vi(x), 0);
        self.emit(key, |e| {
            let lv = &e.g.levels[l];
            let p = Params { n: n as u32, i0: count, guard: 1, ..Default::default() };
            e.w.amg_op("a_zero_smooth", Some(e.buf(l, b)), None, Some(e.buf(l, x)), p, n, &lv.mat[0])
        });
        self.sweep_from(l, b, x, true, 1);
    }

    /// Whether level `l` of the cycle smooths with the Chebyshev polynomial (the fused coarse part and the coarsest level
    /// never do).
    fn poly(&self, l: usize) -> bool {
        self.rec.is_none() && self.st.smoother.is_polynomial() && l < Work::poly_levels(self.g)
    }

    /// The coefficients `(cd, cr)` of step `k` of the Chebyshev iteration of the smoother, as f32 (see
    /// [`cheb_coefficients`]).
    fn coef(&self, k: usize) -> (f32, f32) {
        let Smoother::Chebyshev { degree, ratio, .. } = self.st.smoother else { unreachable!("not a polynomial smoother") };
        let c = cheb_coefficients(degree, ratio)[k];
        (c.0 as f32, c.1 as f32)
    }

    /// Step 0 of the Chebyshev iteration from a zero start, into `dst` (and the direction, if `store`).
    fn cheb_zero(&mut self, l: usize, b: V, dst: V, store: bool) {
        let (_, cr) = self.coef(0);
        let key = (9, l as u32, 0, vi(b), vi(dst), store as u8);
        self.emit(key, |e| {
            let lv = &e.g.levels[l];
            let p = Params { n: lv.n as u32, guard: 1, b1: cr.to_bits(), b2: store as u32, ..Default::default() };
            e.w.amg_op_part("a_cheb_zero", Some(e.buf(l, b)), None, Some(e.buf(l, dst)), e.buf(l, V::D), p, lv.n, &lv.mat[0])
        });
    }

    /// Step `step` of the Chebyshev iteration on the iterate `src`, into `dst`; `use_d` adds the previous direction,
    /// `store_d` keeps this one for the next step.
    #[allow(clippy::too_many_arguments)]
    fn cheb_step(&mut self, l: usize, b: V, src: V, dst: V, step: usize, use_d: bool, store_d: bool) {
        let (cd, cr) = self.coef(step);
        for k in 0..self.g.levels[l].chunks.len() {
            let flags = vi(dst) | (use_d as u8) << 4 | (store_d as u8) << 5;
            let key = (10, l as u32, (step * 4096 + k) as u32, vi(b), vi(src), flags);
            self.emit(key, |e| {
                let lv = &e.g.levels[l];
                let ch = lv.chunks[k];
                let p = Params { n: ch.c1 - ch.c0, i0: ch.c0, i1: ch.e_base, guard: 1, b0: cd.to_bits(), b1: cr.to_bits(), b2: store_d as u32, b3: use_d as u32, ..Default::default() };
                e.w.amg_op_part("a_cheb", Some(e.buf(l, b)), Some(e.buf(l, src)), Some(e.buf(l, dst)), e.buf(l, V::D), p, (ch.c1 - ch.c0) as usize, &lv.mat[k])
            });
        }
    }

    /// The prolongation of the coarse correction into `src` and step 0 on the sum, into `dst`, in one dispatch.
    fn prolong_cheb(&mut self, l: usize, b: V, src: V, dst: V) {
        let (_, cr) = self.coef(0);
        let key = (11, l as u32, 0, vi(b), vi(src), vi(dst));
        self.emit(key, |e| {
            let lv = &e.g.levels[l];
            let p = Params { n: lv.n as u32, i1: lv.chunks[0].e_base, guard: 1, b1: cr.to_bits(), ..Default::default() };
            e.w.amg_op_part("a_prolong_cheb", Some(e.buf(l, b)), Some(e.buf(l, src)), Some(e.buf(l, dst)), e.buf(l + 1, V::X), p, lv.n, lv.jprolong.as_ref().unwrap())
        });
    }

    /// A cycle on level `l` with the Chebyshev smoother of degree `d`: from a zero start the first step of the polynomial
    /// needs no matrix (`d - 1` products in all), and the `d` steps after the correction start again from step 0. Every
    /// step writes the vector it did not read, `x` and the level's second vector `x2` in turn; the first step writes `x2`,
    /// so that the vector the correction is added to is the one the last step ends in `x` from, whatever the parity of `d`.
    fn cycle_poly(&mut self, l: usize, kind: Cycle, b: V, x: V) {
        let Smoother::Chebyshev { degree: deg, fuse_prolong, .. } = self.st.smoother else { unreachable!("not a polynomial smoother") };
        let other = |c: V| if c == V::X2 { x } else { V::X2 };
        let mut cur = V::X2;
        self.cheb_zero(l, b, cur, deg > 1);
        for k in 1..deg {
            let nxt = other(cur);
            self.cheb_step(l, b, cur, nxt, k, true, k + 1 < deg);
            cur = nxt;
        }
        self.restrict(l, b, cur);
        self.coarse(l + 1, kind);
        if deg == 1 && fuse_prolong && self.g.levels[l].jprolong.is_some() {
            self.prolong_cheb(l, b, cur, x);
            cur = x;
        } else {
            self.prolong(l, cur);
            for k in 0..deg {
                let nxt = other(cur);
                self.cheb_step(l, b, cur, nxt, k, k > 0, k + 1 < deg);
                cur = nxt;
            }
        }
        debug_assert!(cur == x, "the smoother's last step does not end in the solution vector");
    }

    /// A cycle on level `l` (not the coarsest) from a zero start: `x ≈ A_l⁻¹ b`.
    fn cycle(&mut self, l: usize, kind: Cycle, b: V, x: V) {
        if self.poly(l) {
            return self.cycle_poly(l, kind, b, x);
        }
        self.zero_and_first_colour(l, b, x);
        for _ in 1..self.st.pre_sweeps {
            self.sweep(l, b, x, true);
        }
        self.restrict(l, b, x);
        self.coarse(l + 1, kind);
        self.prolong(l, x);
        for _ in 0..self.st.post_sweeps {
            self.sweep(l, b, x, false);
        }
    }

    /// The coarse problem of level `l`: `x` from `b` of that level, by one or more cycles.
    fn coarse(&mut self, l: usize, kind: Cycle) {
        if self.rec.is_none() && self.g.fused.as_ref().is_some_and(|f| f.first == l) {
            self.visit_fused(l, kind, false);
            return;
        }
        if l + 1 == self.g.levels.len() {
            self.direct(l, V::B, V::X);
            return;
        }
        match kind {
            Cycle::V => self.cycle(l, Cycle::V, V::B, V::X),
            Cycle::W => {
                // x = B b, then x += B (b - A x); the sum is 2B - BAB, symmetric
                self.cycle(l, Cycle::W, V::B, V::X);
                self.residual_vec(l, V::B, V::X);
                self.cycle(l, Cycle::W, V::R, V::E);
                self.add(l, V::X, V::E);
            }
            Cycle::F => {
                // V, F, V in correction form: (I - VA)(I - FA)(I - VA), symmetric
                self.cycle(l, Cycle::V, V::B, V::X);
                self.residual_vec(l, V::B, V::X);
                self.cycle(l, Cycle::F, V::R, V::E);
                self.add(l, V::X, V::E);
                self.residual_vec(l, V::B, V::X);
                self.cycle(l, Cycle::V, V::R, V::E);
                self.add(l, V::X, V::E);
            }
        }
    }
}

impl Work {
    /// The matrix product `y = A x` in the form of the residual (see `a_spmv` in amg.wgsl), from
    /// the finest level of the hierarchy `g`, one dispatch per chunk of rows.
    pub(super) fn diff_spmv_ops(&self, g: &AmgGpu, x: &wgpu::Buffer, y: &wgpu::Buffer, guard: bool) -> Vec<Op> {
        let lv = &g.levels[0];
        lv.chunks
            .iter()
            .enumerate()
            .map(|(k, ch)| {
                let p = Params { n: ch.c1 - ch.c0, i0: ch.c0, i1: ch.e_base, guard: guard as u32, ..Default::default() };
                let mut op = self.amg_op("a_spmv", Some(x), None, Some(y), p, (ch.c1 - ch.c0) as usize, &lv.mat[k]);
                op.level = 0;
                op
            })
            .collect()
    }

    /// The dispatches of `z = B r` for the hierarchy `g` (`r` is the workspace's residual vector).
    pub(super) fn amg_cycle_ops(&self, g: &AmgGpu, z: &wgpu::Buffer, st: &AmgSettings, dense: bool) -> Vec<Op> {
        let mut e = Emit { w: self, g, z, st: *st, dense, made: HashMap::new(), out: Vec::new(), rec: None, lists: Vec::new(), list_of: HashMap::new() };
        if g.levels.len() == 1 {
            e.direct(0, V::B, V::X);
        } else if g.fused.as_ref().is_some_and(|f| f.first == 0) {
            e.visit_fused(0, st.cycle, true);
        } else {
            e.cycle(0, st.cycle, V::B, V::X);
        }
        let Emit { out, lists, .. } = e;
        if lists.is_empty() {
            return out.into_iter().map(|i| if let Item::Op(o) = i { o } else { unreachable!() }).collect();
        }
        // the lists of steps of the fused part, in one buffer, and the group 1 that reads it
        let f = g.fused.as_ref().unwrap();
        let mut words = Vec::new();
        let spans: Vec<(u32, u32)> = lists
            .iter()
            .map(|l| {
                let s = (words.len() as u32, (l.len() / 8) as u32);
                words.extend_from_slice(l);
                s
            })
            .collect();
        let ops_buf = self.ctx.storage_from("amg-fused-ops", bytemuck::cast_slice(&words));
        let dense_buf = g.dense.as_ref().map_or(&self.dummy_ro, |d| &d.0);
        let layouts = self.kernels.fuse_layouts();
        let bind = self.ctx.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("fv-amg-fused"),
            layout: &layouts.bgl,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: f.ix.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: f.rv.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: f.fw.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: dense_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: ops_buf.as_entire_binding() },
            ],
        });
        let top = f.first == 0;
        let (ub, wb) = (if top { &self.r } else { g.levels[f.first].b.as_ref().unwrap() }, if top { z } else { g.levels[f.first].x.as_ref().unwrap() });
        out.into_iter()
            .map(|i| match i {
                Item::Op(o) => o,
                Item::Fused(k) => {
                    let (start, count) = spans[k];
                    let mut op = self.amg_op("c_fused", Some(ub), None, Some(wb), Params { n: count, i0: start, guard: 1, ..Default::default() }, 1, &bind);
                    op.level = f.first as u16;
                    op
                }
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1-D Laplacian with a spring at the end: SPD, with a Cholesky factor made here.
    fn spd(n: usize) -> (Vec<f64>, Vec<f64>) {
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            a[i * n + i] = 2.0 + 0.1 * i as f64;
            if i > 0 {
                a[i * n + i - 1] = -1.0 - 0.01 * i as f64;
                a[(i - 1) * n + i] = a[i * n + i - 1];
            }
        }
        a[0] += 1.0;
        let mut l = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let s: f64 = (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum();
                l[i * n + j] = if i == j { (a[i * n + i] - s).sqrt() } else { (a[i * n + j] - s) / l[j * n + j] };
            }
        }
        (a, l)
    }

    #[test]
    fn the_dense_inverse_inverts_and_is_symmetric() {
        for n in [1usize, 2, 7, 40, 129] {
            let (a, l) = spd(n);
            let inv = dense_inverse(n, &l);
            for i in 0..n {
                for j in 0..n {
                    assert_eq!(inv[i * n + j].to_bits(), inv[j * n + i].to_bits(), "n {n}: not symmetric at {i},{j}");
                    let e: f64 = (0..n).map(|k| a[i * n + k] * inv[k * n + j]).sum();
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!((e - want).abs() < 1e-11, "n {n}: (A A⁻¹)[{i}][{j}] = {e}");
                }
            }
        }
    }

    #[test]
    fn the_dense_inverse_does_not_depend_on_the_threads() {
        let (_, l) = spd(150);
        let one = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let four = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let (a, b) = (one.install(|| dense_inverse(150, &l)), four.install(|| dense_inverse(150, &l)));
        assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()));
    }

    /// The Chebyshev recurrence applied to a scalar `λ` (an eigenvalue of `D⁻¹A`), from a zero start and the right-hand side 1:
    /// the error `1 - λ x` after `degree` steps.
    fn cheb_error(degree: usize, ratio: f64, lambda: f64) -> f64 {
        let (mut x, mut d) = (0.0, 0.0);
        for (k, (cd, cr)) in cheb_coefficients(degree, ratio).into_iter().enumerate() {
            let res = 1.0 - lambda * x;
            d = if k == 0 { cr * res } else { cd * d + cr * res };
            x += d;
        }
        1.0 - lambda * x
    }

    #[test]
    fn the_chebyshev_coefficients_make_the_minimax_polynomial() {
        for ratio in [1.5, 4.0, 30.0] {
            let (lo, hi) = (2.0 / ratio, 2.0f64);
            let sigma = (hi + lo) / (hi - lo);
            for degree in 1..=4usize {
                // the best polynomial of degree d with value 1 at 0 on [lo, hi] has the size 1 / T_d((hi + lo) / (hi - lo))
                let want = 1.0 / (degree as f64 * sigma.acosh()).cosh();
                let worst = (0..=2000).map(|i| cheb_error(degree, ratio, lo + (hi - lo) * i as f64 / 2000.0).abs()).fold(0.0, f64::max);
                assert!((worst - want).abs() < 1e-9, "degree {degree} ratio {ratio}: {worst} against {want}");
                // and it is a polynomial of degree d in lambda with value 1 at 0
                assert!((cheb_error(degree, ratio, 0.0) - 1.0).abs() < 1e-14);
            }
        }
        // degree 1 is damped Jacobi with omega = 2 / (hi + lo)
        let c = cheb_coefficients(1, 4.0);
        assert_eq!(c.len(), 1);
        assert!((c[0].1 - 0.8).abs() < 1e-15 && c[0].0 == 0.0);
    }

    /// A chain of `n` rows with `k` entries each.
    fn rows(n: usize, k: u32) -> Vec<u32> {
        (0..=n as u32).map(|i| i * k).collect()
    }

    #[test]
    fn row_chunks_cover_the_rows_and_fit_the_windows() {
        let start = rows(1000, 5);
        let chunks = row_chunks(&start, 4, 200).unwrap();
        assert!(chunks.len() > 20);
        assert_eq!(chunks[0].c0, 0);
        assert_eq!(chunks.last().unwrap().c1, 1000);
        for w in chunks.windows(2) {
            assert_eq!(w[0].c1, w[1].c0);
        }
        for c in &chunks {
            assert!(c.e_len as usize + 4 <= 200, "{c:?}");
            assert_eq!(c.e_base % 4, 0);
            // every entry of the rows lies in the window
            assert!(start[c.c0 as usize] >= c.e_base && start[c.c1 as usize] <= c.e_base + c.e_len, "{c:?}");
        }
        assert_eq!(row_chunks(&start, 4, 100_000).unwrap().len(), 1);
        // a row that alone does not fit is an error
        assert!(row_chunks(&start, 4, 6).is_err());
    }
}
