//! The GPU linear solvers against the CPU's: every kernel and the two Krylov methods, on a uniform,
//! a graded and skewed hexahedral mesh and a tetrahedral one, for symmetric and non-symmetric
//! matrices, in 64- and 32-bit numbers. Skipped (with a message) where there is no adapter; on a
//! machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu`.
#![cfg(feature = "gpu")]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, GpuContext, GpuMesh, Kernels, Precision, Work};
use fluidcraft_fv::grad;
use fluidcraft_fv::ops::{self, Convection};
use fluidcraft_fv::solve::{self, Controls, SolveInfo, SymSolver};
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
