//! The GPU linear solvers against the CPU's: every kernel and the two Krylov methods, on a uniform,
//! a graded and skewed hexahedral mesh and a tetrahedral one, for symmetric and non-symmetric
//! matrices, in 64- and 32-bit numbers. Skipped (with a message) where there is no adapter; on a
//! machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu`.
#![cfg(feature = "gpu")]

use fluidcraft_fv::amg;
use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, GpuContext, GpuMesh, Kernels, Precision, Preconditioner, Work};
use fluidcraft_fv::grad;
use fluidcraft_fv::ops::{self, Convection};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, Cycle, SolveInfo, SymSolver};
use fluidcraft_fv::{FvMesh, LduMatrix, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::sync::Arc;

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}

/// The device, or a message and `None`.
fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) => {
            println!("GPU: {} (f64 {})", c.adapter_name, c.f64);
            Some(c)
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

/// The precisions this device can run.
fn precisions(c: &GpuContext) -> Vec<Precision> {
    if c.f64 {
        vec![Precision::F64, Precision::F32]
    } else {
        println!("no SHADER_F64 on this device: only f32 is tested");
        vec![Precision::F32]
    }
}

fn mesh(n: [usize; 3], grading: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], [1.0, 1.0, 1.0]).grading(grading).shape(shape).distort(distort).build().unwrap())
}

/// The meshes of the tests: uniform, graded and skewed, tetrahedral.
fn meshes() -> Vec<(&'static str, FvMesh)> {
    vec![
        ("uniform hex", mesh([10, 9, 8], [1.0; 3], CellShape::Hex, 0.0)),
        ("graded skewed hex", mesh([11, 8, 7], [6.0, 1.0, 0.25], CellShape::Hex, 0.2)),
        ("tetrahedra", mesh([5, 5, 4], [1.0; 3], CellShape::Tet, 0.0)),
    ]
}

/// −∇²φ = S with φ = exact3 on the boundary (symmetric, positive definite).
fn poisson(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
}

/// A pressure-like equation: zero-gradient walls, a source of zero sum, the level pinned in cell 0.
fn pressure_like(m: &FvMesh) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    let vol = m.mesh.cell_volumes();
    let cc = m.mesh.cell_centres();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
    a.diag[0] *= 2.0;
    a
}

/// −∇·(Γ∇φ) + ∇·(uφ) = S, upwind with the linear-upwind correction in the source (non-symmetric).
fn convection_diffusion(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let g = grad::least_squares(m, &phi);
    let flux = ops::flux_of(m, |_| [1.0, 0.6, 0.3]);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 0.05), &phi, Some(&g));
    a.add(&ops::convection(m, &flux, &phi, Convection::LinearUpwind, Some(&g)));
    ops::add_source(m, &mut a, |x| exact3(x) + 1.0);
    assert!(!a.is_symmetric());
    a
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

/// The tolerance on kernel results: 1e-12 relative to the largest entry in 64 bits, 2e-6 in 32.
fn kernel_tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-12,
        Precision::F32 => 2e-6,
    }
}

/// A non-trivial vector: smooth and rough parts, mean not zero.
fn vector(n: usize, seed: f64) -> Vec<f64> {
    (0..n).map(|i| 1.5 + ((i as f64) * 0.37 + seed).sin() + 0.1 * (((i * 7919) % 101) as f64 / 101.0)).collect()
}

fn work_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision, budget: Option<u64>) -> Work {
    let kernels = Arc::new(Kernels::new(ctx, p).expect("kernels"));
    let gm = match budget {
        Some(b) => GpuMesh::upload_with_budget(ctx, m, b),
        None => GpuMesh::upload(ctx, m),
    };
    Work::new(ctx, &kernels, &Arc::new(gm.expect("mesh upload"))).expect("workspace")
}

fn check_kernels(w: &Work, m: &FvMesh, a: &LduMatrix, tag: &str, p: Precision) {
    let n = m.n_cells();
    let tol = kernel_tol(p);
    let (x, y) = (vector(n, 0.3), vector(n, 1.7));
    w.load_matrix(a).unwrap();

    // y = A x
    let mut cpu = vec![0.0; n];
    a.mul(m, &x, &mut cpu);
    let d = rel_diff(&w.spmv(&x).unwrap(), &cpu);
    assert!(d < tol, "{tag} {p:?}: SpMV differs by {d:e}");

    // r = b − A x
    let r_cpu = a.residual(m, &x);
    let d = rel_diff(&w.residual(&x, &a.source).unwrap(), &r_cpu);
    assert!(d < tol, "{tag} {p:?}: residual differs by {d:e}");

    // dot, l1 (the reduction is sums of ~n terms: relative to the sum of magnitudes)
    let dot_cpu: f64 = x.iter().zip(&y).map(|(a, b)| a * b).sum();
    let dot = w.dot(&x, &y).unwrap();
    assert!(((dot - dot_cpu) / dot_cpu).abs() < tol * 10.0, "{tag} {p:?}: dot {dot} vs {dot_cpu}");
    let l1_cpu: f64 = x.iter().map(|v| v.abs()).sum();
    let l1 = w.l1(&x).unwrap();
    assert!(((l1 - l1_cpu) / l1_cpu).abs() < tol * 10.0, "{tag} {p:?}: l1 {l1} vs {l1_cpu}");

    // axpy: y + a x, xpay: x + b y, scale: a x, copy
    let ax: Vec<f64> = x.iter().zip(&y).map(|(x, y)| y + 0.37 * x).collect();
    assert!(rel_diff(&w.axpy(0.37, &x, &y).unwrap(), &ax) < tol, "{tag} {p:?}: axpy");
    let xp: Vec<f64> = x.iter().zip(&y).map(|(x, y)| x - 1.25 * y).collect();
    assert!(rel_diff(&w.xpay(&x, -1.25, &y).unwrap(), &xp) < tol, "{tag} {p:?}: xpay");
    let sc: Vec<f64> = x.iter().map(|x| -2.5 * x).collect();
    assert!(rel_diff(&w.scale(-2.5, &x).unwrap(), &sc) < tol, "{tag} {p:?}: scale");
    assert!(rel_diff(&w.copy(&x).unwrap(), &x) < tol, "{tag} {p:?}: copy");
}

#[test]
fn kernels_match_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let w = work_for(&ctx, &m, p, None);
            check_kernels(&w, &m, &poisson(&m), &format!("{name} Poisson"), p);
            check_kernels(&w, &m, &convection_diffusion(&m), &format!("{name} convection"), p);
        }
    }
}

/// Dispatches that do not fit one row of workgroups (meshes of over 16 M cells) run as grids; here
/// the device's row is cut to 3 workgroups so that a small mesh needs a grid, for the kernels, the
/// reductions and the solvers.
#[test]
fn grids_of_workgroups() {
    let Some(ctx) = device() else { return };
    assert_eq!(gpu::dispatch_dims(65535, 1000), (4, 1));
    assert_eq!(gpu::dispatch_dims(3, 10 * 256), (3, 4));
    assert_eq!(gpu::dispatch_dims(3, 1), (1, 1));
    for p in precisions(&ctx) {
        let m = mesh([13, 12, 11], [1.0, 3.0, 1.0], CellShape::Hex, 0.1);
        let kernels = Arc::new(Kernels::new(&ctx, p).unwrap());
        let mesh_gpu = Arc::new(GpuMesh::upload_with_budget(&ctx, &m, 8192).unwrap());
        let mut w = Work::with_max_groups(&ctx, &kernels, &mesh_gpu, 3).unwrap();
        assert!(m.n_cells() > 3 * 256, "a grid of more than one row is needed: {} cells", m.n_cells());
        check_kernels(&w, &m, &convection_diffusion(&m), "grid", p);
        let a = poisson(&m);
        let mut xg = vec![0.0; m.n_cells()];
        let ig = w.pcg(&a, &mut xg, &tight(p)).unwrap();
        let mut xc = vec![0.0; m.n_cells()];
        solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut xc, &Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 }));
        assert!(ig.converged && rel_diff(&xg, &xc) < sol_tol(p), "{p:?}: {ig:?} {:e}", rel_diff(&xg, &xc));
    }
}

/// One cell, two cells (no internal face to speak of): nothing special happens.
#[test]
fn tiny_meshes() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    for n in [[1, 1, 1], [2, 1, 1], [1, 1, 3]] {
        let m = mesh(n, [1.0; 3], CellShape::Hex, 0.0);
        let mut phi = ScalarField::uniform(&m, "phi", 0.0, Bc::Fixed);
        phi.fix_all(&m, exact3);
        let mut a = ops::laplacian(&m, &ops::uniform_gamma(&m, 1.0), &phi, None);
        ops::add_source(&m, &mut a, |x| exact3(x) + 1.0);
        let mut xc = vec![0.0; m.n_cells()];
        solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut xc, &Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 100 }));
        for solver in 0..2 {
            let mut xg = vec![0.0; m.n_cells()];
            let c = tight(p);
            let info = if solver == 0 { gpu::pcg(&a, &m, &mut xg, &c, p) } else { gpu::bicgstab(&a, &m, &mut xg, &c, p) }.unwrap();
            assert!(info.converged && rel_diff(&xg, &xc) < sol_tol(p), "{n:?} solver {solver}: {info:?} {:e}", rel_diff(&xg, &xc));
        }
    }
}

/// A mesh whose entries and faces do not fit one binding is split into chunks of rows; the product
/// is the same, to the last bit in 64-bit numbers (each row's sum is in the same order).
#[test]
fn chunked_spmv_matches() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            let w = work_for(&ctx, &m, p, Some(4096));
            let chunks = w.mesh.chunks.len();
            println!("{name} {p:?}: {chunks} chunks");
            assert!(chunks > 2, "{name}: expected several chunks, got {chunks}");
            check_kernels(&w, &m, &convection_diffusion(&m), &format!("{name} chunked"), p);
            let whole = work_for(&ctx, &m, p, None);
            assert_eq!(whole.mesh.chunks.len(), 1);
            let a = convection_diffusion(&m);
            let x = vector(m.n_cells(), 0.9);
            w.load_matrix(&a).unwrap();
            whole.load_matrix(&a).unwrap();
            assert_eq!(w.spmv(&x).unwrap(), whole.spmv(&x).unwrap(), "{name} {p:?}: chunks change the product");
        }
    }
    // a window the device cannot bind is an error, not a crash
    let m = mesh([6, 6, 6], [1.0; 3], CellShape::Hex, 0.0);
    assert!(GpuMesh::upload_with_budget(&ctx, &m, 16).is_err());
}

fn tight(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 5000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 5000 },
    }
}

fn sol_tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-10,
        Precision::F32 => 1e-4,
    }
}

/// The true residual of the answer: the recurrence's residual drifts from it, most in 32 bits.
fn residual_tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-12,
        Precision::F32 => 1e-4,
    }
}

fn true_residual(a: &LduMatrix, m: &FvMesh, x: &[f64]) -> f64 {
    a.residual(m, x).iter().map(|v| v.abs()).sum::<f64>() / a.norm_factor(m, &vec![0.0; x.len()])
}

#[test]
fn pcg_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            for (kind, a) in [("Poisson", poisson(&m)), ("pinned Neumann", pressure_like(&m))] {
                let c = tight(p);
                let mut xc = vec![0.0; m.n_cells()];
                let ic = solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut xc, &Controls { tolerance: 1e-14, ..c }));
                let mut xg = vec![0.0; m.n_cells()];
                let ig = gpu::pcg(&a, &m, &mut xg, &c, p).unwrap();
                let d = rel_diff(&xg, &xc);
                println!("{name} {kind} {p:?}: CPU DIC {} iters, GPU Jacobi {} iters, solutions differ by {d:.2e}", ic.iterations, ig.iterations);
                assert!(ic.converged && ig.converged, "{name} {kind} {p:?}: {ic:?} {ig:?}");
                assert!(d < sol_tol(p), "{name} {kind} {p:?}: {d:e}");
                assert!(true_residual(&a, &m, &xg) < residual_tol(p), "{name} {kind} {p:?}: true residual {:e}", true_residual(&a, &m, &xg));
                assert!((ig.initial_residual - ic.initial_residual).abs() < 1e-5 * ic.initial_residual);
            }
        }
    }
}

#[test]
fn bicgstab_matches_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            // non-symmetric, and a symmetric matrix through BiCGStab as well
            for (kind, a) in [("convection-diffusion", convection_diffusion(&m)), ("Poisson", poisson(&m))] {
                let c = tight(p);
                let mut xc = vec![0.0; m.n_cells()];
                let ic = solve::bicgstab(&a, &m, &mut xc, &Controls { tolerance: 1e-14, ..c });
                let mut xg = vec![0.0; m.n_cells()];
                let ig = gpu::bicgstab(&a, &m, &mut xg, &c, p).unwrap();
                let d = rel_diff(&xg, &xc);
                println!("{name} {kind} {p:?}: CPU DILU {} iters, GPU Jacobi {} iters, solutions differ by {d:.2e}", ic.iterations, ig.iterations);
                assert!(ic.converged && ig.converged, "{name} {kind} {p:?}: {ic:?} {ig:?}");
                assert!(d < sol_tol(p), "{name} {kind} {p:?}: {d:e}");
                assert!(true_residual(&a, &m, &xg) < residual_tol(p), "{name} {kind} {p:?}: true residual {:e}", true_residual(&a, &m, &xg));
            }
        }
    }
}

/// A stream carries 0.02 from cell to cell and comes in with it, and the solve starts from that in every cell, but for the last digit of the
/// numbers: all that is left is rounding. That counts as solved on the card as it does on the processor, and where the start is off by a
/// millionth both say the same of it.
#[test]
fn a_field_that_is_the_same_everywhere_counts_as_solved() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        println!("needs f64: skipped");
        return;
    }
    let m = mesh([40, 1, 1], [1.0; 3], CellShape::Hex, 0.0);
    let mut a = LduMatrix::zeros(&m);
    a.diag.fill(1.4);
    a.upper.fill(-0.2);
    a.lower.fill(-1.2);
    (a.diag[0], a.diag[39]) = (1.6, 1.2);
    a.source[0] = 1.4 * 0.02;
    let c = Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 200 };
    for (off, done) in [(0.0, true), (1e-16, true), (1e-6, false)] {
        let start: Vec<f64> = (0..40).map(|c| 0.02 * (1.0 + off * ((c * 7 % 11) as f64 - 5.0))).collect();
        let (mut xc, mut xg) = (start.clone(), start);
        let (ic, ig) = (solve::bicgstab(&a, &m, &mut xc, &c), gpu::bicgstab(&a, &m, &mut xg, &c, Precision::F64).unwrap());
        println!("off by {off:e}: processor {ic:?}, card {ig:?}");
        assert!(ic.converged && ig.converged && (ic.iterations == 0) == done && (ig.iterations == 0) == done, "{off:e}: {ic:?} {ig:?}");
        assert!((ig.initial_residual - ic.initial_residual).abs() < 1e-5 * ic.initial_residual + 1e-5, "{off:e}: {ic:?} {ig:?}");
    }
}

/// Something that a stream carries along both axes, by central differences and with next to nothing on the diagonal.
fn carried(m: &FvMesh) -> LduMatrix {
    let mut a = LduMatrix::zeros(m);
    let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
    a.diag.fill(1e-3);
    for f in 0..m.n_internal() {
        let (s, area) = (sf[f], sf[f].iter().map(|v| v * v).sum::<f64>().sqrt());
        let half = 0.5 * (s[0] + 0.7 * s[1]) / area;
        a.diag[own[f]] += half + 1e-3;
        a.diag[nb[f]] += 1e-3 - half;
        a.upper[f] = half - 1e-3;
        a.lower[f] = -half - 1e-3;
    }
    a.source.iter_mut().enumerate().for_each(|(i, b)| *b = (12.9898 * i as f64).sin());
    a
}

/// BiCGStab's residual grows on these matrices, its recurrence breaks down, or it drifts so far off that it says the solve has converged when
/// it has not. Whatever happens the solve ends no worse than it began, and what it says of its end is true.
#[test]
fn a_solve_that_breaks_down_ends_no_worse_than_it_began() {
    let Some(ctx) = device() else { return };
    let box2 = FvMesh::new(BlockMesh::new_2d(16, 16, [0.0; 2], [1.0; 2], 0.1).build().unwrap());
    let line = mesh([120, 1, 1], [1.0; 3], CellShape::Hex, 0.0);
    for p in precisions(&ctx) {
        for (name, m, a) in [("carried", &box2, carried(&box2)), ("chain", &line, upwind_chain(&line))] {
            for max_iter in [20, 300] {
                let c = Controls { tolerance: if p == Precision::F64 { 1e-10 } else { 1e-5 }, rel_tol: 0.0, max_iter };
                let mut x = vec![0.0; m.n_cells()];
                let info = gpu::bicgstab(&a, m, &mut x, &c, p).unwrap();
                let left = true_residual(&a, m, &x);
                println!("{name}, {max_iter}, {p:?}: {info:?}, the true residual {left:.3e}");
                assert!(info.final_residual <= info.initial_residual && info.iterations <= max_iter, "{name}, {max_iter}, {p:?}: {info:?}");
                // (in 32-bit numbers the matrix itself is another one by the last digit, and the chain adds up what 120 cells are given)
                let (part, least) = if p == Precision::F64 { (1e-6, 1e-11) } else { (0.05, 3e-5) };
                assert!((left - info.final_residual).abs() < part * info.final_residual + least, "{name}, {max_iter}, {p:?}: {info:?}, but {left:e} is left");
            }
        }
    }
}

/// Jacobi sweeps solve the matrices of the transport equations to the CPU's answer, in the number of sweeps
/// the rule asks for, with a residual that is the true one (there is no recurrence to drift from it).
#[test]
fn jacobi_sweeps_match_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in meshes() {
            for (kind, a) in [("convection-diffusion", convection_diffusion(&m)), ("Poisson", poisson(&m))] {
                let c = match p {
                    Precision::F64 => Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 20_000 },
                    Precision::F32 => Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 20_000 },
                };
                let mut xc = vec![0.0; m.n_cells()];
                let ic = solve::bicgstab(&a, &m, &mut xc, &Controls { tolerance: 1e-14, ..tight(Precision::F64) });
                let mut xg = vec![0.0; m.n_cells()];
                let ig = gpu::jacobi(&a, &m, &mut xg, &c, p).unwrap();
                let d = rel_diff(&xg, &xc);
                let tr = true_residual(&a, &m, &xg);
                println!("{name} {kind} {p:?}: CPU DILU {} iters, GPU {} sweeps, residual {:.2e} (true {tr:.2e}), solutions differ by {d:.2e}", ic.iterations, ig.iterations, ig.final_residual);
                assert!(ic.converged && ig.converged, "{name} {kind} {p:?}: {ic:?} {ig:?}");
                assert!(tr < 3.0 * c.tolerance, "{name} {kind} {p:?}: true residual {tr:e} for a rule of {:e}", c.tolerance);
                // the residual the method reports is the true one (in 32-bit numbers it is that of the rounded residual, which floors at a few 1e-7)
                if p == Precision::F64 {
                    assert!((ig.final_residual - tr).abs() < 1e-3 * tr.max(c.tolerance) + 1e-4 * c.tolerance, "{name} {kind} {p:?}: {:e} against {tr:e}", ig.final_residual);
                }
                let sol = if p == Precision::F64 { 1e-8 } else { 5e-3 };
                assert!(d < sol, "{name} {kind} {p:?}: {d:e}");
            }
        }
    }
}

/// The matrix of a duct's temperature: upwind convection along a line of cells with no diffusion to speak of (a time term of 1 %
/// of the flux stands for the relaxation), so the matrix is lower bidiagonal with a diagonal one per cent above the flux. The
/// solution of a unit inlet is one in every cell.
fn upwind_chain(m: &FvMesh) -> LduMatrix {
    let mut a = LduMatrix::zeros(m);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    for c in 0..m.n_cells() {
        a.diag[c] = 1.01;
        a.source[c] = 0.01;
    }
    a.source[0] += 1.0;
    for f in 0..m.n_internal() {
        assert!(nb[f] == own[f] + 1, "the chain's faces run along the line");
        a.lower[f] = -1.0;
    }
    a
}

/// The matrix of a long duct's upwind convection is the one BiCGStab with the Jacobi preconditioner does not keep steady on (its
/// residual climbs by orders of magnitude between its falls), and the one Jacobi sweeps are for: they bring the residual down at every
/// sweep, in about as many sweeps as the duct has cells.
#[test]
fn jacobi_sweeps_solve_a_long_upwind_chain_steadily() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for cells in [30, 120] {
            let m = mesh([cells, 1, 1], [1.0; 3], CellShape::Hex, 0.0);
            let a = upwind_chain(&m);
            let c = match p {
                Precision::F64 => Controls { tolerance: 1e-10, rel_tol: 0.0, max_iter: 5000 },
                Precision::F32 => Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 5000 },
            };
            let mut xc = vec![0.0; cells];
            let ic = solve::bicgstab(&a, &m, &mut xc, &Controls { tolerance: 1e-14, ..tight(Precision::F64) });
            let mut xg = vec![0.0; cells];
            let ig = gpu::jacobi(&a, &m, &mut xg, &c, p).unwrap();
            let tr = true_residual(&a, &m, &xg);
            println!("{cells} cells {p:?}: CPU {} iters; GPU Jacobi sweeps {} (residual {:.2e}, true {tr:.2e}), the solution's largest error {:.2e}", ic.iterations, ig.iterations, ig.final_residual, xg.iter().map(|v| (v - 1.0).abs()).fold(0.0, f64::max));
            assert!(ig.converged, "{cells} cells {p:?}: {ig:?}");
            assert!(tr < 3.0 * c.tolerance, "{cells} cells {p:?}: true residual {tr:e}");
            assert!(xg.iter().all(|v| (v - 1.0).abs() < 1e-3), "{cells} cells {p:?}: not the exact solution");
            // the information moves a cell per sweep: a duct of n cells needs about n sweeps, and not many more
            assert!(ig.iterations >= cells / 2 && ig.iterations < 8 * cells, "{cells} cells {p:?}: {} sweeps", ig.iterations);
            // BiCGStab's own report, for the record: it may stop on a recurrence that has lost the residual
            let mut xb = vec![0.0; cells];
            let ib = gpu::bicgstab(&a, &m, &mut xb, &c, p).unwrap();
            println!("    GPU BiCGStab {} iterations, claims {:.2e} (converged {}), true residual {:.2e}", ib.iterations, ib.final_residual, ib.converged, true_residual(&a, &m, &xb));
        }
    }
}

/// The stopping rule: for any tolerance both methods stop with a residual below it, the residual they
/// report is the true one (BiCGStab may stop on its half step), and a tighter tolerance never takes
/// fewer iterations.
#[test]
fn stops_at_the_tolerance() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        println!("needs f64: skipped");
        return;
    }
    let m = mesh([9, 9, 9], [3.0, 1.0, 1.0], CellShape::Hex, 0.1);
    for (a, cg) in [(poisson(&m), true), (convection_diffusion(&m), false)] {
        let mut last = 0;
        for tol in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10, 1e-12] {
            let c = Controls { tolerance: tol, rel_tol: 0.0, max_iter: 2000 };
            let mut x = vec![0.0; m.n_cells()];
            let info = if cg { gpu::pcg(&a, &m, &mut x, &c, Precision::F64) } else { gpu::bicgstab(&a, &m, &mut x, &c, Precision::F64) }.unwrap();
            let t = true_residual(&a, &m, &x);
            println!("CG {cg} tol {tol:e}: {} iterations, residual {:e} (true {t:e})", info.iterations, info.final_residual);
            assert!(info.converged && info.final_residual < tol, "{info:?}");
            assert!((t - info.final_residual).abs() <= 1e-3 * info.final_residual + 1e-14, "reported {:e}, true {t:e}", info.final_residual);
            assert!(info.iterations >= last);
            last = info.iterations;
        }
    }
}

/// `gpu::solve` picks CG for a symmetric matrix and BiCGStab for the rest, and starts from `x`.
#[test]
fn solve_picks_the_method_and_honours_the_start() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([8, 8, 8], [1.0; 3], CellShape::Hex, 0.0);
    for a in [poisson(&m), convection_diffusion(&m)] {
        let c = tight(p);
        let mut x1 = vec![0.0; m.n_cells()];
        let i1 = gpu::solve(&a, &m, &mut x1, &c, p).unwrap();
        assert!(i1.converged, "{i1:?}");
        // starting from the answer: converged at once, x untouched
        let mut x2 = x1.clone();
        let loose = Controls { tolerance: residual_tol(p), ..c };
        let i2 = gpu::solve(&a, &m, &mut x2, &loose, p).unwrap();
        assert_eq!(i2.iterations, 0, "{i2:?}");
        assert_eq!(x2, x1);
        // a looser tolerance stops earlier
        let mut x3 = vec![0.0; m.n_cells()];
        let i3 = gpu::solve(&a, &m, &mut x3, &Controls { tolerance: 1e-3, ..c }, p).unwrap();
        assert!(i3.iterations < i1.iterations && i3.converged, "{i3:?} {i1:?}");
        // a relative tolerance: stops when the residual has dropped by that factor
        let mut x4 = vec![0.0; m.n_cells()];
        let i4 = gpu::solve(&a, &m, &mut x4, &Controls { tolerance: 0.0, rel_tol: 1e-2, max_iter: 1000 }, p).unwrap();
        assert!(i4.converged && i4.final_residual < 1e-2 * i4.initial_residual, "{i4:?}");
        // max_iter caps the work
        let mut x5 = vec![0.0; m.n_cells()];
        let i5 = gpu::solve(&a, &m, &mut x5, &Controls { tolerance: 1e-14, rel_tol: 0.0, max_iter: 3 }, p).unwrap();
        assert!(!i5.converged && i5.iterations == 3, "{i5:?}");
    }
}

/// The read-back interval changes nothing: the kernels of an iteration stop at the iteration the
/// stopping rule says, so the iteration count and the answer are those of a check after every one.
#[test]
fn read_back_interval_does_not_change_the_answer() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([11, 8, 7], [6.0, 1.0, 0.25], CellShape::Hex, 0.2);
    let c = Controls { tolerance: if p == Precision::F64 { 1e-12 } else { 1e-6 }, rel_tol: 0.0, max_iter: 2000 };
    for (a, cg) in [(poisson(&m), true), (convection_diffusion(&m), false)] {
        let mut results: Vec<(Vec<f64>, SolveInfo)> = Vec::new();
        for every in [1usize, 5, 16, 64] {
            let r = gpu::with_work(&m, p, |w| {
                w.check_every = every;
                let mut x = vec![0.0; m.n_cells()];
                let i = if cg { w.pcg(&a, &mut x, &c) } else { w.bicgstab(&a, &mut x, &c) }?;
                w.check_every = 12;
                Ok((x, i))
            })
            .unwrap();
            results.push(r);
        }
        for r in &results[1..] {
            assert_eq!(r.1.iterations, results[0].1.iterations);
            assert_eq!(r.0, results[0].0, "the answer depends on the read-back interval");
            assert_eq!(r.1.final_residual, results[0].1.final_residual);
        }
        println!("CG {cg}: {} iterations for every interval", results[0].1.iterations);
    }
}

/// The hook of `solve::pcg`: `SymSolver::Gpu` solves on the device, `Auto` never does.
#[test]
fn sym_solver_gpu_hook() {
    let Some(ctx) = device() else { return };
    let m = mesh([12, 12, 12], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_like(&m);
    let c = Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 3000 };

    let before = gpu::solves_run();
    let mut x_auto = vec![0.0; m.n_cells()];
    let i_auto = solve::pcg(&a, &m, &mut x_auto, &c);
    let mut x_dic = vec![0.0; m.n_cells()];
    solve::with_sym_solver(SymSolver::Dic, || solve::pcg(&a, &m, &mut x_dic, &c));
    let mut x_amg = vec![0.0; m.n_cells()];
    solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut x_amg, &c));
    assert_eq!(gpu::solves_run(), before, "Auto, DIC and AMG must not use the GPU");
    assert!(i_auto.converged);
    assert_eq!(solve::sym_solver(), SymSolver::Auto);

    let mut x_gpu = vec![0.0; m.n_cells()];
    let i_gpu = solve::with_sym_solver(SymSolver::Gpu, || solve::pcg(&a, &m, &mut x_gpu, &c));
    assert_eq!(solve::sym_solver(), SymSolver::Auto, "the setting is restored");
    if ctx.f64 {
        assert_eq!(gpu::solves_run(), before + 1, "SymSolver::Gpu solved on the device");
    } else {
        // no 64-bit floats: the CPU path, no error
        assert_eq!(gpu::solves_run(), before);
    }
    assert!(i_gpu.converged, "{i_gpu:?}");
    let d = rel_diff(&x_gpu, &x_dic);
    println!("hook: GPU {} iterations, CPU (Auto) {}, solutions differ by {d:.2e}", i_gpu.iterations, i_auto.iterations);
    assert!(d < 1e-9, "{d:e}");
    assert!(rel_diff(&x_gpu, &x_amg) < 1e-9);

    // the second solve on the same mesh reuses the upload and the work vectors
    let mut x2 = vec![0.0; m.n_cells()];
    solve::with_sym_solver(SymSolver::Gpu, || solve::pcg(&a, &m, &mut x2, &c));
    assert_eq!(x2, x_gpu);
}

/// F64 on a device without 64-bit floats is an error, not a wrong answer; here: whatever the
/// device is, a precision it supports works and one it does not says so.
#[test]
fn unsupported_precision_is_an_error() {
    let Some(ctx) = device() else { return };
    let m = mesh([4, 4, 4], [1.0; 3], CellShape::Hex, 0.0);
    let a = poisson(&m);
    let mut x = vec![0.0; m.n_cells()];
    let r = gpu::pcg(&a, &m, &mut x, &Controls::default(), Precision::F64);
    assert_eq!(r.is_ok(), ctx.f64, "{r:?}");
    if !ctx.f64 {
        assert!(r.unwrap_err().contains("SHADER_F64"));
    }
    // a matrix of another mesh is refused
    let m2 = mesh([5, 4, 4], [1.0; 3], CellShape::Hex, 0.0);
    let mut x2 = vec![0.0; m2.n_cells()];
    assert!(gpu::pcg(&a, &m2, &mut x2, &Controls::default(), Precision::F32).is_err());
}

/// Whether there is a device or not, `SymSolver::Gpu` gives a converged answer and no error, and the
/// default setting never uses the GPU. (Without an adapter this is the fallback to the CPU path.)
#[test]
fn hook_falls_back_without_a_device() {
    let m = mesh([9, 9, 9], [2.0, 1.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_like(&m);
    let c = Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 3000 };
    let before = gpu::solves_run();
    let mut x_cpu = vec![0.0; m.n_cells()];
    let i_cpu = solve::pcg(&a, &m, &mut x_cpu, &c);
    assert_eq!(gpu::solves_run(), before, "the default never uses the GPU");
    let mut x = vec![0.0; m.n_cells()];
    let info = solve::with_sym_solver(SymSolver::Gpu, || solve::pcg(&a, &m, &mut x, &c));
    assert!(i_cpu.converged && info.converged, "{i_cpu:?} {info:?}");
    assert!(rel_diff(&x, &x_cpu) < 1e-9, "{:e}", rel_diff(&x, &x_cpu));
    println!("hook without a device needed: {} GPU solves", gpu::solves_run() - before);
}

// ---- the AMG cycle on the device ----------------------------------------------------------------

/// A pressure-like equation on a box: zero-gradient walls, coefficient 1 below half the height and
/// `jump` above, a source of zero sum, the level pinned in cell 0 (when `pin`).
fn pressure_jump(m: &FvMesh, jump: f64, pin: bool) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let top = m.mesh.points().iter().fold(0.0f64, |s, p| s.max(p[2]));
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][2] > 0.5 * top { jump } else { 1.0 }).collect();
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    let vol = m.mesh.cell_volumes();
    let cc = m.mesh.cell_centres();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
    if pin {
        a.diag[0] *= 2.0;
    }
    a
}

/// A coarsest level of at most `max_coarse` unknowns: the small test meshes get several levels.
fn amg_with(cycle: Cycle, max_coarse: usize) -> AmgSettings {
    AmgSettings { cycle, max_coarse, ..AmgSettings::default() }
}

/// The CPU's AMG-PCG (64-bit) with the settings `s`.
fn cpu_amg(a: &LduMatrix, m: &FvMesh, c: &Controls, s: AmgSettings) -> (Vec<f64>, SolveInfo) {
    let old = solve::amg_settings();
    solve::set_amg_settings(s);
    let mut x = vec![0.0; m.n_cells()];
    let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(a, m, &mut x, c));
    solve::set_amg_settings(old);
    (x, info)
}

/// Controls of the AMG comparisons: tight in 64 bits; 32-bit numbers stop converging near 1e-6.
fn amg_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 500 },
        Precision::F32 => Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 500 },
    }
}

/// The meshes of the AMG tests with their matrices: those of the other tests (Poisson and a pinned
/// Neumann pressure equation), and 4:1 flat cells with a coefficient jump of 1000.
fn amg_cases() -> Vec<(String, FvMesh, LduMatrix)> {
    let mut v = Vec::new();
    for kind in 0..2 {
        for (name, m) in meshes() {
            let a = if kind == 0 { poisson(&m) } else { pressure_like(&m) };
            v.push((format!("{name} {}", if kind == 0 { "Poisson" } else { "pinned Neumann" }), m, a));
        }
    }
    let flat = FvMesh::new(BlockMesh::new([18; 3], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap());
    let a = pressure_jump(&flat, 1000.0, true);
    v.push(("4:1 flat cells 18³, jump 1000".into(), flat, a));
    v
}

#[test]
fn amg_pcg_matches_cpu_amg() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m, a) in amg_cases() {
            let c = amg_controls(p);
            let s = amg_with(Cycle::W, 40);
            let (xc, ic) = cpu_amg(&a, &m, &c, s);
            let mut xg = vec![0.0; m.n_cells()];
            let ig = gpu::pcg_amg(&a, &m, &mut xg, &c, p, &s).unwrap();
            let d = rel_diff(&xg, &xc);
            let (tg, tc) = (true_residual(&a, &m, &xg), true_residual(&a, &m, &xc));
            println!("{name} {p:?}: CPU AMG {} iters, GPU AMG {} iters, solutions differ by {d:.2e}, true residuals {tg:.1e} (GPU) {tc:.1e} (CPU)", ic.iterations, ig.iterations);
            assert!(ic.converged && ig.converged, "{name} {p:?}: {ic:?} {ig:?}");
            assert!(ig.iterations.abs_diff(ic.iterations) <= 2, "{name} {p:?}: {} vs {} iterations", ig.iterations, ic.iterations);
            assert!(d < sol_tol(p), "{name} {p:?}: {d:e}");
            // the recurrence's residual drifts from the true one alike on both; in 32 bits the matrix
            // itself is rounded (by 6e-8 of each coefficient, which a jump of 1000 and flat cells
            // magnify in the residual of the 64-bit matrix), so only a sanity bound holds there
            if p == Precision::F64 {
                assert!(tg < 3.0 * tc + residual_tol(p), "{name} {p:?}: true residual {tg:e} (CPU {tc:e})");
            } else {
                assert!(tg < 1e-2, "{name} {p:?}: true residual {tg:e} (CPU {tc:e})");
            }
            assert!((ig.initial_residual - ic.initial_residual).abs() < 1e-5 * ic.initial_residual);
        }
    }
}

/// V, W and F cycles, more sweeps, and unequal sweeps (a cycle that is not symmetric: flexible CG):
/// the same iterations and answer as the CPU's.
#[test]
fn amg_cycles_and_sweeps_match_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    if !ctx.f64 {
        println!("needs f64: skipped");
        return;
    }
    let m = FvMesh::new(BlockMesh::new([16, 16, 16], [0.0; 3], [4.0, 4.0, 1.0]).shape(CellShape::Hex).build().unwrap());
    let a = pressure_jump(&m, 1000.0, true);
    let c = amg_controls(p);
    for (cycle, pre, post) in [(Cycle::V, 1, 1), (Cycle::W, 1, 1), (Cycle::F, 1, 1), (Cycle::V, 2, 2), (Cycle::W, 2, 2), (Cycle::V, 1, 2), (Cycle::F, 2, 1), (Cycle::W, 3, 1)] {
        let s = AmgSettings { cycle, pre_sweeps: pre, post_sweeps: post, max_coarse: 40, ..AmgSettings::default() };
        let (xc, ic) = cpu_amg(&a, &m, &c, s);
        let mut xg = vec![0.0; m.n_cells()];
        let ig = gpu::pcg_amg(&a, &m, &mut xg, &c, p, &s).unwrap();
        let d = rel_diff(&xg, &xc);
        println!("{cycle:?} {pre}+{post}: CPU {} iters, GPU {} iters, differ by {d:.2e}", ic.iterations, ig.iterations);
        assert!(ic.converged && ig.converged, "{cycle:?} {pre}+{post}: {ic:?} {ig:?}");
        assert!(ig.iterations.abs_diff(ic.iterations) <= 2, "{cycle:?} {pre}+{post}: {} vs {}", ig.iterations, ic.iterations);
        assert!(d < 1e-10, "{cycle:?} {pre}+{post}: {d:e}");
    }
}

/// Without the pin the matrix is singular, the coarsest factorisation breaks down on the CPU and
/// four forward and four backward sweeps stand in for it; the device does the same.
#[test]
fn amg_singular_neumann_uses_coarsest_sweeps() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let m = mesh([16, 16, 16], [1.0; 3], CellShape::Hex, 0.0);
        let a = pressure_jump(&m, 1.0, false);
        let c = amg_controls(p);
        let s = amg_with(Cycle::W, 100);
        let (xc, ic) = cpu_amg(&a, &m, &c, s);
        let mut xg = vec![0.0; m.n_cells()];
        let ig = gpu::pcg_amg(&a, &m, &mut xg, &c, p, &s).unwrap();
        println!("pure Neumann {p:?}: CPU {} iters, GPU {} iters", ic.iterations, ig.iterations);
        assert!(ic.converged && ig.converged, "{p:?}: {ic:?} {ig:?}");
        assert!(ig.iterations.abs_diff(ic.iterations) <= 2, "{p:?}: {} vs {}", ig.iterations, ic.iterations);
        // the answer is the same up to a constant
        let level = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
        let (lg, lc) = (level(&xg), level(&xc));
        let xg: Vec<f64> = xg.iter().map(|v| v - lg).collect();
        let xc: Vec<f64> = xc.iter().map(|v| v - lc).collect();
        assert!(rel_diff(&xg, &xc) < sol_tol(p) * 10.0, "{p:?}: {:e}", rel_diff(&xg, &xc));
    }
}

/// Frozen cells (overset holes and fringe) are rows with only a diagonal. They keep their values and
/// the rest of the answer is the CPU's. The device keeps the copy of the structure while the CPU
/// keeps its aggregation (new coefficients, same frozen cells) and makes a new one when the CPU does.
#[test]
fn amg_frozen_rows() {
    let Some(ctx) = device() else { return };
    let m = mesh([20, 20, 20], [1.0; 3], CellShape::Hex, 0.0);
    let cc = m.mesh.cell_centres();
    let n = m.n_cells();
    let hole = |lo: f64, hi: f64| -> Vec<bool> { (0..n).map(|c| (lo..hi).contains(&cc[c][0]) && (0.3..0.7).contains(&cc[c][1]) && (0.3..0.7).contains(&cc[c][2])).collect() };
    let make = |frozen: &[bool], scale: f64| {
        let mut a = pressure_jump(&m, 1.0, true);
        for d in a.diag.iter_mut() {
            *d *= scale;
        }
        for u in a.upper.iter_mut().chain(a.lower.iter_mut()) {
            *u *= scale;
        }
        let x0: Vec<f64> = (0..n).map(|c| 1.0 + cc[c][0]).collect();
        a.freeze(&m, frozen, &x0);
        (a, x0)
    };
    let (fa, fb) = (hole(0.3, 0.6), hole(0.45, 0.75));
    let mut most = vec![true; n];
    most[0] = false;
    most[1] = false;
    assert!(fa.iter().filter(|&&f| f).count() > 100);
    let s = amg_with(Cycle::W, 100);
    for p in precisions(&ctx) {
        let c = amg_controls(p);
        amg::clear_cache();
        let mut w = work_for(&ctx, &m, p, None);
        let mut last_id = None;
        // (frozen cells, scale, structure expected to stay)
        for (k, (frozen, scale, same)) in [(&fa, 1.0, false), (&fa, 3.0, true), (&fb, 3.0, false), (&most, 1.0, false)].into_iter().enumerate() {
            let (a, x0) = make(frozen, scale);
            let mut xg = vec![0.0; n];
            amg::take_stats();
            let ig = w.pcg_amg(&a, &m, &mut xg, &c, &s).unwrap();
            let st = amg::take_stats();
            let id = w.amg_structure();
            assert_eq!(st.setups + st.refills, 1, "{st:?}");
            assert_eq!(st.setups == 0, same, "step {k}: {st:?}");
            assert_eq!(id == last_id, same, "step {k}: the device's structure {id:?} after {last_id:?}");
            last_id = id;
            let (xc, ic) = cpu_amg(&a, &m, &c, s);
            amg::take_stats();
            println!("frozen {} cells {p:?}: CPU {} iters, GPU {} iters", frozen.iter().filter(|&&f| f).count(), ic.iterations, ig.iterations);
            assert!(ic.converged && ig.converged, "{ic:?} {ig:?}");
            assert!(ig.iterations.abs_diff(ic.iterations) <= 2, "{} vs {}", ig.iterations, ic.iterations);
            assert!(rel_diff(&xg, &xc) < sol_tol(p), "{:e}", rel_diff(&xg, &xc));
            for c in 0..n {
                if frozen[c] {
                    // held cells keep their values (to the precision of the numbers; values are 1 to 2)
                    assert!((xg[c] - x0[c]).abs() < 2.0 * sol_tol(p), "cell {c}: {} vs {}", xg[c], x0[c]);
                }
            }
        }
    }
}

/// The hierarchy's entries in several windows (the budget of one binding made small), per level:
/// the same iterations and answer as with one window each.
#[test]
fn amg_chunked_levels_match_unchunked() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m, a) in amg_cases().into_iter().filter(|(n, _, _)| n.starts_with("tetra") || n.starts_with("4:1")) {
            let c = amg_controls(p);
            for cycle in [Cycle::W, Cycle::V] {
                let s = amg_with(cycle, 40);
                let mut whole = work_for(&ctx, &m, p, None);
                let mut cut = work_for(&ctx, &m, p, None);
                cut.amg_budget = 400 * p.bytes() as u64; // 400 entries a window
                let (mut x1, mut x2) = (vec![0.0; m.n_cells()], vec![0.0; m.n_cells()]);
                let i1 = whole.pcg_amg(&a, &m, &mut x1, &c, &s).unwrap();
                let i2 = cut.pcg_amg(&a, &m, &mut x2, &c, &s).unwrap();
                let (c1, c2) = (whole.amg_chunks(), cut.amg_chunks());
                println!("{name} {cycle:?} {p:?}: chunks per level {c2:?} (one window: {c1:?}); {} and {} iterations", i1.iterations, i2.iterations);
                assert!(c1.iter().all(|&k| k == 1), "{c1:?}");
                assert!(c2.iter().filter(|&&k| k > 1).count() >= 2 && c2[0] > 2, "expected chunked levels: {c2:?}");
                assert!(i1.converged && i2.converged);
                assert!(i1.iterations.abs_diff(i2.iterations) <= 1, "{} vs {}", i1.iterations, i2.iterations);
                // a level in windows restricts in two steps and so rounds otherwise, and the answers part as far as the matrix lets them:
                // the pressure of the flat cells is held in one cell only, and the CPU's own answer (solved to 1e-15) moves by 3e-11 when
                // the last digit of the source changes. They were 1.4e-11 apart on an RTX 4070 Ti, 7e-12 in software
                let tol = if p == Precision::F64 { sol_tol(p) } else { 1e-5 };
                assert!(rel_diff(&x1, &x2) < tol, "{name} {cycle:?} {p:?}: {:e}", rel_diff(&x1, &x2));
            }
        }
    }
}

/// Dispatches that need a grid of workgroups (the row cut to 3 workgroups) and chunked levels at once.
#[test]
fn amg_in_grids_of_workgroups() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let m = mesh([13, 12, 11], [1.0, 3.0, 1.0], CellShape::Hex, 0.1);
        let a = pressure_jump(&m, 100.0, true);
        let kernels = Arc::new(Kernels::new(&ctx, p).unwrap());
        let mesh_gpu = Arc::new(GpuMesh::upload_with_budget(&ctx, &m, 8192).unwrap());
        let mut w = Work::with_max_groups(&ctx, &kernels, &mesh_gpu, 3).unwrap();
        w.amg_budget = 8192;
        let c = amg_controls(p);
        let s = amg_with(Cycle::W, 30);
        let (xc, ic) = cpu_amg(&a, &m, &c, s);
        let mut xg = vec![0.0; m.n_cells()];
        let ig = w.pcg_amg(&a, &m, &mut xg, &c, &s).unwrap();
        println!("grid {p:?}: CPU {} iters, GPU {} iters, chunks {:?}", ic.iterations, ig.iterations, w.amg_chunks());
        assert!(m.n_cells() > 3 * 256);
        assert!(ig.converged && ig.iterations.abs_diff(ic.iterations) <= 2, "{ig:?} {ic:?}");
        assert!(rel_diff(&xg, &xc) < sol_tol(p), "{:e}", rel_diff(&xg, &xc));
    }
}

/// The read-back interval changes nothing (the stop is exact on the device), and neither does the
/// adaptive block the AMG solve starts with.
#[test]
fn amg_read_back_interval_does_not_change_the_answer() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([11, 8, 7], [6.0, 1.0, 0.25], CellShape::Hex, 0.2);
    let a = pressure_jump(&m, 10.0, true);
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 30);
    let mut results: Vec<(Vec<f64>, SolveInfo)> = Vec::new();
    for every in [1usize, 3, 12, 64] {
        let r = gpu::with_work(&m, p, |w| {
            w.check_every = every;
            let mut x = vec![0.0; m.n_cells()];
            let i = w.pcg_amg(&a, &m, &mut x, &c, &s)?;
            w.check_every = 12;
            Ok((x, i))
        })
        .unwrap();
        results.push(r);
    }
    for r in &results[1..] {
        assert_eq!(r.1.iterations, results[0].1.iterations);
        assert_eq!(r.0, results[0].0, "the answer depends on the read-back interval");
        assert_eq!(r.1.final_residual, results[0].1.final_residual);
    }
    println!("AMG: {} iterations for every interval", results[0].1.iterations);
}

/// Several solves on one workspace, with new coefficients and starting values each time, are the CPU's.
#[test]
fn amg_repeated_solves_reuse_the_device_copy() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([14, 14, 14], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 60);
    let mut w = work_for(&ctx, &m, p, None);
    let mut id = None;
    for (k, scale) in [1.0, 2.5, 0.3, 1.05].into_iter().enumerate() {
        let mut a = pressure_jump(&m, 50.0, true);
        for (u, l) in a.upper.iter_mut().zip(a.lower.iter_mut()) {
            *u *= scale;
            *l *= scale;
        }
        for d in a.diag.iter_mut() {
            *d *= scale;
        }
        // a start vector that is not zero
        let x0: Vec<f64> = (0..m.n_cells()).map(|i| ((i * 7 % 13) as f64) * 1e-3).collect();
        let (mut xg, mut xc) = (x0.clone(), x0.clone());
        let ig = w.pcg_amg(&a, &m, &mut xg, &c, &s).unwrap();
        let old = solve::amg_settings();
        solve::set_amg_settings(s);
        let ic = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(&a, &m, &mut xc, &c));
        solve::set_amg_settings(old);
        println!("solve {k}: CPU {} iters, GPU {} iters, differ by {:.1e}", ic.iterations, ig.iterations, rel_diff(&xg, &xc));
        assert!(ig.converged && ig.iterations.abs_diff(ic.iterations) <= 2);
        assert!(rel_diff(&xg, &xc) < sol_tol(p));
        let now = w.amg_structure();
        assert!(k == 0 || now == id, "the structure was uploaded again");
        id = now;
    }
    assert!(w.amg_bytes() > 0);
}

/// A mesh with fewer unknowns than the coarsest limit has one level: the dense solve of the whole matrix.
#[test]
fn amg_one_level_is_a_dense_solve() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let m = mesh([6, 6, 6], [1.0; 3], CellShape::Hex, 0.0);
        let a = pressure_jump(&m, 10.0, true);
        let c = amg_controls(p);
        let s = AmgSettings { max_coarse: 1000, ..AmgSettings::default() };
        let mut x = vec![0.0; m.n_cells()];
        let info = gpu::pcg_amg(&a, &m, &mut x, &c, p, &s).unwrap();
        let (xc, ic) = cpu_amg(&a, &m, &c, s);
        println!("one level {p:?}: GPU {} iters, CPU {}", info.iterations, ic.iterations);
        assert!(info.converged && info.iterations <= 2, "{info:?}");
        assert!(rel_diff(&x, &xc) < sol_tol(p));
    }
}

/// The default settings (a coarsest level of 500 unknowns) on a mesh of a few thousand cells.
#[test]
fn amg_with_the_default_settings() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([22, 22, 22], [1.0; 3], CellShape::Hex, 0.1);
    let a = pressure_jump(&m, 20.0, true);
    let c = amg_controls(p);
    let s = AmgSettings::default();
    let (xc, ic) = cpu_amg(&a, &m, &c, s);
    let mut x = vec![0.0; m.n_cells()];
    let info = gpu::pcg_amg(&a, &m, &mut x, &c, p, &s).unwrap();
    println!("default settings, {} cells: CPU {} iters, GPU {} iters", m.n_cells(), ic.iterations, info.iterations);
    assert!(info.converged && info.iterations.abs_diff(ic.iterations) <= 2);
    assert!(rel_diff(&x, &xc) < sol_tol(p));
}

/// `gpu::solve_with` and the preconditioner switch: Jacobi and AMG give the same answer, AMG in far
/// fewer iterations; a matrix that is not symmetric goes to BiCGStab whatever is asked.
#[test]
fn preconditioner_switch_and_solve_with() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([16, 16, 16], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 100.0, true);
    let c = amg_controls(p);
    let before = gpu::amg_solves_run();
    let mut xj = vec![0.0; m.n_cells()];
    let ij = gpu::solve_with(&a, &m, &mut xj, &c, p, Preconditioner::Jacobi).unwrap();
    assert_eq!(gpu::amg_solves_run(), before);
    let mut xa = vec![0.0; m.n_cells()];
    let ia = gpu::solve_with(&a, &m, &mut xa, &c, p, Preconditioner::Amg(amg_with(Cycle::W, 60))).unwrap();
    assert_eq!(gpu::amg_solves_run(), before + 1);
    println!("Jacobi {} iterations, AMG {} iterations", ij.iterations, ia.iterations);
    assert!(ij.converged && ia.converged);
    assert!(ia.iterations * 4 < ij.iterations, "AMG {} vs Jacobi {}", ia.iterations, ij.iterations);
    let tol = if p == Precision::F64 { 1e-9 } else { 1e-3 };
    assert!(rel_diff(&xa, &xj) < tol, "{:e}", rel_diff(&xa, &xj));
    // not symmetric: BiCGStab with Jacobi, not an error
    let cd = convection_diffusion(&m);
    let mut x = vec![0.0; m.n_cells()];
    let info = gpu::solve_with(&cd, &m, &mut x, &tight(p), p, Preconditioner::amg()).unwrap();
    assert!(info.converged);
    assert_eq!(gpu::amg_solves_run(), before + 1, "a non-symmetric matrix does not use AMG");
}

/// AMG on a matrix it does not suit (a negative diagonal) is an error from the GPU solve; the hook
/// leaves the solve to the CPU.
#[test]
fn amg_refuses_a_matrix_it_does_not_suit() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([8, 8, 8], [1.0; 3], CellShape::Hex, 0.0);
    let mut a = pressure_jump(&m, 1.0, true);
    a.diag[3] = -1.0;
    let mut x = vec![0.0; m.n_cells()];
    let r = gpu::pcg_amg(&a, &m, &mut x, &Controls::default(), p, &amg_with(Cycle::W, 40));
    println!("{r:?}");
    assert!(r.unwrap_err().contains("AMG does not suit"));
    // a good matrix right after: the failure leaves nothing behind
    let a = pressure_jump(&m, 1.0, true);
    let info = gpu::pcg_amg(&a, &m, &mut x, &amg_controls(p), p, &amg_with(Cycle::W, 40)).unwrap();
    assert!(info.converged);
}

/// The hook of `solve::pcg`: with `SymSolver::Gpu`, the AMG cycle on the device from
/// `auto_min_cells` cells, Jacobi below; the answer is the CPU AMG's.
#[test]
fn sym_solver_gpu_hook_uses_amg_from_auto_min_cells() {
    let Some(ctx) = device() else { return };
    let m = mesh([16, 16, 16], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 100.0, true);
    let c = Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 3000 };
    let n = m.n_cells();
    let old = solve::amg_settings();
    let small = AmgSettings { auto_min_cells: n, max_coarse: 60, ..AmgSettings::default() };
    let (x_cpu, i_cpu) = cpu_amg(&a, &m, &c, small);

    solve::set_amg_settings(small);
    let (s0, a0) = (gpu::solves_run(), gpu::amg_solves_run());
    let mut x_gpu = vec![0.0; n];
    let i_gpu = solve::with_sym_solver(SymSolver::Gpu, || solve::pcg(&a, &m, &mut x_gpu, &c));
    let (s1, a1) = (gpu::solves_run(), gpu::amg_solves_run());
    // one cell less than the limit: Jacobi
    solve::set_amg_settings(AmgSettings { auto_min_cells: n + 1, ..small });
    let mut x_jac = vec![0.0; n];
    let i_jac = solve::with_sym_solver(SymSolver::Gpu, || solve::pcg(&a, &m, &mut x_jac, &c));
    let (s2, a2) = (gpu::solves_run(), gpu::amg_solves_run());
    solve::set_amg_settings(old);
    println!("hook: GPU AMG {} iterations (CPU AMG {}), GPU Jacobi {}", i_gpu.iterations, i_cpu.iterations, i_jac.iterations);
    assert!(i_gpu.converged && i_jac.converged);
    if ctx.f64 {
        assert_eq!((s1 - s0, a1 - a0), (1, 1), "AMG on the device from auto_min_cells");
        assert_eq!((s2 - s1, a2 - a1), (1, 0), "Jacobi on the device below it");
        assert!(i_gpu.iterations.abs_diff(i_cpu.iterations) <= 2);
        assert!(i_gpu.iterations * 4 < i_jac.iterations);
    } else {
        assert_eq!((s2 - s0, a2 - a0), (0, 0));
    }
    assert!(rel_diff(&x_gpu, &x_cpu) < 1e-10, "{:e}", rel_diff(&x_gpu, &x_cpu));
    assert!(rel_diff(&x_jac, &x_cpu) < 1e-8, "{:e}", rel_diff(&x_jac, &x_cpu));
    assert_eq!(solve::amg_settings(), old);

    // a matrix AMG does not suit: the hook runs the CPU path (no GPU solve counted), without a panic
    let mut bad = a.clone();
    bad.diag[3] = -1.0;
    solve::set_amg_settings(small);
    let (s3, a3) = (gpu::solves_run(), gpu::amg_solves_run());
    let mut x = vec![0.0; n];
    solve::with_sym_solver(SymSolver::Gpu, || solve::pcg(&bad, &m, &mut x, &Controls { max_iter: 20, ..c }));
    solve::set_amg_settings(old);
    assert_eq!((gpu::solves_run(), gpu::amg_solves_run()), (s3, a3));
}
