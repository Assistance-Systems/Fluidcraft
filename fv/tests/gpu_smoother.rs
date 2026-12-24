//! The Chebyshev smoother of the device's multigrid cycle (`AmgSettings::smoother`) against the Gauss–Seidel smoother it
//! is an option to: on the matrices of `gpu_mixed.rs` (Poisson, pinned Neumann, anisotropic and graded cells, jumps of 800
//! and 1000 in the coefficient, the p_rgh matrices of a free surface) both reach the same tolerance and the same answer,
//! the polynomial takes the iterations printed here and fewer dispatches per iteration, the fused prolongation changes
//! nothing, and the default is still Gauss–Seidel.
//!
//! The iteration counts and the dispatch counts of the printed tables are what the software device can say; its times mean
//! nothing. Skipped (with a message) where there is no adapter with 64-bit floats; on a machine without a GPU run them on a
//! software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_smoother -- --nocapture`.
#![cfg(feature = "gpu")]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, Fuse, GpuArray, GpuContext, GpuGeom, GpuMesh, Kernels, Precision, Work};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{AmgSettings, Controls, Cycle, SolveInfo, Smoother};
use fluidcraft_fv::{FvMesh, LduMatrix, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}

/// The device, when it has 64-bit floats (the mixed solve is a 64-bit workspace's).
fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) if c.f64 => {
            println!("GPU: {} (f64 {})", c.adapter_name, c.f64);
            Some(c)
        }
        Ok(c) => {
            println!("skipped: {} has no 64-bit floats in shaders", c.adapter_name);
            None
        }
        Err(e) => {
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let p = Precision::F64;
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(GpuMesh::upload(ctx, m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, m, p).unwrap());
    let mut d = FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap();
    d.attach_topology(m);
    d
}

fn mesh(n: [usize; 3], len: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], len).shape(shape).distort(distort).build().unwrap())
}

fn add_source(m: &FvMesh, a: &mut LduMatrix) {
    let vol = m.mesh.cell_volumes();
    let cc = m.mesh.cell_centres();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
}

/// A pressure-like equation on a box: zero-gradient walls, coefficient 1 below half the height and `jump` above, a source of
/// zero sum, the level pinned in cell 0 (when `pin`).
fn pressure_jump(m: &FvMesh, jump: f64, pin: bool) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let top = m.mesh.points().iter().fold(0.0f64, |s, p| s.max(p[2]));
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][2] > 0.5 * top { jump } else { 1.0 }).collect();
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    add_source(m, &mut a);
    if pin {
        a.diag[0] *= 2.0;
    }
    a
}

fn poisson(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
}

/// The p_rgh equation of a dam break: the face coefficient is `1 / rho_f` for the density of the two phases (water 1000 and
/// air 1.2: a jump of 833), the top an atmosphere (fixed value) and the other walls zero gradient.
fn dam_break_pressure(m: &FvMesh, water: impl Fn(V3) -> bool) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "p_rgh", 0.0, Bc::ZeroGradient);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let cc = m.mesh.cell_centres();
    let rho = |c: usize| if water(cc[c]) { 1000.0 } else { 1.2 };
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len())
        .map(|f| {
            let r = if f < nb.len() { 0.5 * (rho(own[f]) + rho(nb[f])) } else { rho(own[f]) };
            1.0 / r
        })
        .collect();
    phi.set_bc(m, "zmax", Bc::Fixed);
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    add_source(m, &mut a);
    for b in a.source.iter_mut() {
        *b *= 1e-3;
    }
    a
}

fn controls() -> Controls {
    Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 500 }
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

fn upload_cells(d: &FvDevice, v: &[f64]) -> GpuArray {
    let x = d.cell_scalar("x").unwrap();
    x.upload(v).unwrap();
    x
}

fn cases() -> Vec<(String, FvMesh, LduMatrix)> {
    let mut v = Vec::new();
    for (name, m) in [
        ("uniform hex", mesh([10, 9, 8], [1.0; 3], CellShape::Hex, 0.0)),
        ("skewed hex", mesh([11, 8, 7], [1.0; 3], CellShape::Hex, 0.2)),
        ("tetrahedra", mesh([5, 5, 4], [1.0; 3], CellShape::Tet, 0.0)),
        ("polyhedra", mesh([6, 5, 4], [1.0; 3], CellShape::Poly, 0.0)),
    ] {
        let a = poisson(&m);
        v.push((format!("{name} Poisson"), m, a));
    }
    for (name, m) in [("uniform hex", mesh([10, 9, 8], [1.0; 3], CellShape::Hex, 0.0)), ("polyhedra", mesh([5, 5, 4], [1.0; 3], CellShape::Poly, 0.0)), ("tetrahedra", mesh([5, 5, 4], [1.0; 3], CellShape::Tet, 0.0))] {
        let a = pressure_jump(&m, 1.0, true);
        v.push((format!("{name} pinned Neumann"), m, a));
    }
    // a box of 8000 cells with the jump of the free surface, and the anisotropic cells of a boundary layer
    let jump = mesh([20; 3], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_jump(&jump, 800.0, true);
    v.push(("hex 20^3, jump 800".into(), jump, a));
    let flat = mesh([18; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&flat, 1000.0, true);
    v.push(("4:1 flat cells 18^3, jump 1000".into(), flat, a));
    let thin = mesh([12, 12, 12], [4.0, 4.0, 0.1], CellShape::Hex, 0.0);
    let a = pressure_jump(&thin, 800.0, true);
    v.push(("40:1 flat cells, jump 800".into(), thin, a));
    let graded = FvMesh::new(BlockMesh::new([10, 10, 14], [0.0; 3], [1.0, 1.0, 1.0]).grading([1.0, 1.0, 50.0]).build().unwrap());
    let a = pressure_jump(&graded, 800.0, true);
    v.push(("graded 50:1 in z, jump 800".into(), graded, a));
    let tank = mesh([24, 8, 16], [1.5, 0.5, 1.0], CellShape::Hex, 0.0);
    let a = dam_break_pressure(&tank, |x| x[0] < 0.4 && x[2] < 0.6);
    v.push(("dam-break p_rgh, density 1000 : 1.2, 3D".into(), tank, a));
    let tank2 = mesh([30, 1, 16], [1.5, 0.05, 1.0], CellShape::Hex, 0.0);
    let a = dam_break_pressure(&tank2, |x| x[2] < 0.5 + 0.04 * (std::f64::consts::PI * x[0] / 1.5).cos());
    v.push(("standing-wave p_rgh, one cell thick".into(), tank2, a));
    v
}

/// One solve and what the device made of it.
struct Run {
    info: SolveInfo,
    x: Vec<f64>,
    /// Dispatches in one CG iteration and the model's bytes of one application of the cycle.
    dispatches: usize,
    bytes: u64,
}

fn settings(cycle: Cycle, smoother: Smoother) -> AmgSettings {
    AmgSettings { cycle, max_coarse: 40, smoother, ..AmgSettings::default() }
}

/// The solve of `a` from zero on a fresh device, with the 64-bit cycle or (`mixed`) the 32-bit one.
fn run(ctx: &Arc<GpuContext>, m: &FvMesh, a: &LduMatrix, s: AmgSettings, mixed: bool, fuse: Option<Fuse>) -> Run {
    let mut d = dev_for(ctx, m);
    if let Some(f) = fuse {
        d.set_fuse(f);
    }
    solve_on(&mut d, m, a, s, mixed)
}

fn solve_on(d: &mut FvDevice, m: &FvMesh, a: &LduMatrix, s: AmgSettings, mixed: bool) -> Run {
    let mat = d.matrix().unwrap();
    mat.upload(a).unwrap();
    let x = upload_cells(d, &vec![0.0; m.n_cells()]);
    let method = if mixed { DeviceMethod::PcgAmgMixed(s) } else { DeviceMethod::PcgAmg(s) };
    let info = d.solve(&mat, &x, method, &controls()).unwrap();
    let w: &Work = d.work.as_ref().unwrap();
    let (dispatches, bytes) = if mixed { (w.mixed_dispatches(), w.mixed_cycle_bytes()) } else { (w.damg_dispatches(), w.damg_cycle_bytes()) };
    Run { info, x: x.download().unwrap(), dispatches, bytes }
}

fn centred(v: &[f64]) -> Vec<f64> {
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    v.iter().map(|x| x - mean).collect()
}

/// The three degrees of the polynomial that the tables compare with Gauss–Seidel.
fn chebyshevs() -> [(&'static str, Smoother); 3] {
    [("cheb1", Smoother::chebyshev(1)), ("cheb2", Smoother::chebyshev(2)), ("cheb3", Smoother::chebyshev(3))]
}

/// The default smoother is Gauss–Seidel (the CPU's, and the device's before this setting existed), also in the GPU's settings.
#[test]
fn gauss_seidel_is_the_default() {
    assert_eq!(AmgSettings::default().smoother, Smoother::GaussSeidel);
    assert_eq!(AmgSettings::gpu().smoother, Smoother::GaussSeidel);
    assert!(!Smoother::GaussSeidel.is_polynomial() && Smoother::chebyshev(2).is_polynomial());
}

/// The polynomial and the Gauss–Seidel solve of every matrix reach the tolerance of the 64-bit residual, with the 64-bit cycle and
/// with the 32-bit one, and their answers agree to the tolerance of the solves. Prints the iterations and the dispatches per
/// iteration of each (the model's bytes of a cycle too), so that the cost of the fewer dispatches in iterations can be read off.
/// Twice: with the coarse levels fused as they are by default (the levels of 2048 rows or fewer smooth with Gauss–Seidel
/// whatever the setting: only the matrices of the larger boxes have levels above that), and with nothing fused, where every
/// level but the coarsest has the polynomial.
#[test]
fn chebyshev_solves_what_gauss_seidel_solves() {
    let Some(ctx) = device() else { return };
    let c = controls();
    for (title, fuse, only_large) in [("coarse levels fused (the default)", None, true), ("no fused coarse part", Some(Fuse { krylov: true, coarse_rows: 0 }), false)] {
        println!("--- {title}");
        println!("{:<44} {:>5} | {:>14} | {:>14} | {:>14} | {:>14}  (iterations / dispatches per iteration / MiB of the model per cycle)", "matrix, cycle", "mixed", "GS", "cheb1", "cheb2", "cheb3");
        let mut worst: f64 = 0.0;
        for (name, m, a) in cases() {
            if only_large && m.n_cells() <= 2048 {
                continue;
            }
            for mixed in [false, true] {
                let gs = run(&ctx, &m, &a, settings(Cycle::V, Smoother::GaussSeidel), mixed, fuse);
                assert!(gs.info.converged && gs.info.final_residual <= c.tolerance, "{name}: the Gauss-Seidel solve: {:?}", gs.info);
                let mut line = format!("{:<44} {:>5} | {:>4} {:>3} {:>5.1}", format!("{name}, V"), mixed, gs.info.iterations, gs.dispatches, gs.bytes as f64 / 1048576.0);
                for (k, (label, sm)) in chebyshevs().into_iter().enumerate() {
                    let ch = run(&ctx, &m, &a, settings(Cycle::V, sm), mixed, fuse);
                    line += &format!(" | {:>4} {:>3} {:>5.1}", ch.info.iterations, ch.dispatches, ch.bytes as f64 / 1048576.0);
                    assert!(ch.info.converged && ch.info.final_residual <= c.tolerance, "{name} {label} mixed {mixed}: {:?}", ch.info);
                    // the matrices are pinned: the answers are the same without taking a mean off, to the tolerance
                    let diff = rel_diff(&ch.x, &gs.x);
                    assert!(diff < 1e-10, "{name} {label} mixed {mixed}: the answers differ by {diff:e}");
                    assert!((ch.info.initial_residual - gs.info.initial_residual).abs() <= 1e-12 * gs.info.initial_residual.max(1e-300), "{name}: the initial residuals differ");
                    // a smoother that does not smooth would show here: not more than twice and a half the iterations of Gauss-Seidel
                    assert!(ch.info.iterations as f64 <= 2.5 * gs.info.iterations as f64 + 3.0, "{name} {label} mixed {mixed}: {} iterations against Gauss-Seidel's {}", ch.info.iterations, gs.info.iterations);
                    worst = worst.max(ch.info.iterations as f64 / gs.info.iterations as f64);
                    // a level of Gauss-Seidel is 2 c + 2 dispatches for c colours (c >= 2), of the polynomial of degree d 2 d + 2 (3 for d = 1
                    // with the fused prolongation): never more for d = 1 and 2
                    if k < 2 {
                        assert!(ch.dispatches <= gs.dispatches, "{name} {label}: {} dispatches against {}", ch.dispatches, gs.dispatches);
                    }
                }
                println!("{line}");
            }
        }
        println!("the most iterations of the polynomial relative to Gauss-Seidel's: {worst:.2}");
    }
}

/// The W and F cycles use the polynomial's vectors on the correction passes too.
#[test]
fn chebyshev_in_the_w_and_f_cycles() {
    let Some(ctx) = device() else { return };
    let c = controls();
    let m = mesh([18; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 1000.0, true);
    for cycle in [Cycle::V, Cycle::W, Cycle::F] {
        let gs = run(&ctx, &m, &a, settings(cycle, Smoother::GaussSeidel), false, None);
        for (label, sm) in chebyshevs() {
            let ch = run(&ctx, &m, &a, settings(cycle, sm), false, None);
            println!("4:1 flat cells 18^3, jump 1000, {cycle:?}: Gauss-Seidel {} iterations ({} dispatches), {label} {} ({})", gs.info.iterations, gs.dispatches, ch.info.iterations, ch.dispatches);
            assert!(ch.info.converged && ch.info.final_residual <= c.tolerance, "{cycle:?} {label}: {:?}", ch.info);
            assert!(rel_diff(&ch.x, &gs.x) < 1e-10);
            assert!(ch.info.iterations as f64 <= 2.5 * gs.info.iterations as f64 + 3.0);
        }
    }
}

/// The prolongation fused into the degree-1 step is the same arithmetic as the two dispatches: the same iterations and the same
/// answer (to the last digits: the compiler may contract a multiply-add in one kernel and not in the other), a dispatch fewer
/// for each level above the fused coarse part.
#[test]
fn the_fused_prolongation_changes_nothing() {
    let Some(ctx) = device() else { return };
    let (name, m, a) = cases().into_iter().find(|(n, _, _)| n.starts_with("4:1")).unwrap();
    let un = Smoother::Chebyshev { degree: 1, ratio: 4.0, fuse_prolong: false };
    let fu = Smoother::Chebyshev { degree: 1, ratio: 4.0, fuse_prolong: true };
    for mixed in [false, true] {
        // no fused coarse part: every level above the coarsest has the smoother
        let f = Some(Fuse { krylov: true, coarse_rows: 0 });
        let (r_un, r_fu) = (run(&ctx, &m, &a, settings(Cycle::V, un), mixed, f), run(&ctx, &m, &a, settings(Cycle::V, fu), mixed, f));
        let diff = rel_diff(&r_fu.x, &r_un.x);
        println!("{name}, mixed {mixed}: prolongation apart {} iterations, {} dispatches; fused {} iterations, {} dispatches; the answers differ by {diff:e}", r_un.info.iterations, r_un.dispatches, r_fu.info.iterations, r_fu.dispatches);
        assert!(r_un.info.converged && r_fu.info.converged);
        assert_eq!(r_un.info.iterations, r_fu.info.iterations);
        // with the cycle in 32-bit numbers a multiply-add contracted in one kernel only changes the correction by 1e-7, and the answers part
        // as far as the matrix lets them: its pressure is held in one cell only, and the CPU's own answer (solved to 1e-15) moves by 3e-11
        // when the last digit of the source changes. They were 1.4e-11 apart on an RTX 4070 Ti, and 3e-14 with the cycle in 64-bit numbers
        let bound = if mixed { 1e-10 } else { 1e-12 };
        assert!(diff < bound, "{diff:e}");
        assert!(r_fu.dispatches < r_un.dispatches, "{} against {}", r_fu.dispatches, r_un.dispatches);
        assert!(r_fu.bytes < r_un.bytes + r_un.bytes / 4, "the fused kernel's bytes: {} against {}", r_fu.bytes, r_un.bytes);
    }
}

/// The polynomial through the host path (`Work::pcg_amg`), with the levels in windows of a few hundred entries (the chunked
/// sweeps and the unfused prolongation), and with the coarse levels not fused: the same iterations and answer as the whole.
#[test]
fn chebyshev_with_chunked_levels_and_without_the_fused_coarse_part() {
    let Some(ctx) = device() else { return };
    let (name, m, a) = cases().into_iter().find(|(n, _, _)| n.starts_with("tetra") && n.contains("Poisson")).unwrap();
    let p = Precision::F64;
    let kernels = Arc::new(Kernels::new(&ctx, p).unwrap());
    let mesh_gpu = Arc::new(GpuMesh::upload(&ctx, &m).unwrap());
    let c = controls();
    for deg in 1..=3 {
        let s = settings(Cycle::V, Smoother::chebyshev(deg));
        let solve = |budget: Option<u64>, fuse: Fuse| {
            let mut w = Work::new(&ctx, &kernels, &mesh_gpu).unwrap();
            w.set_fuse(fuse);
            if let Some(b) = budget {
                w.amg_budget = b;
            }
            let mut x = vec![0.0; m.n_cells()];
            let info = w.pcg_amg(&a, &m, &mut x, &c, &s).unwrap();
            (x, info, w.amg_chunks(), w.amg_dispatches())
        };
        let whole = solve(None, Fuse { krylov: true, coarse_rows: 0 });
        let cut = solve(Some(400 * p.bytes() as u64), Fuse { krylov: true, coarse_rows: 0 });
        let fused = solve(None, Fuse { krylov: true, coarse_rows: gpu::DEFAULT_FUSE_ROWS });
        println!("{name} degree {deg}: whole {} iterations {} dispatches; windows of 400 entries {} iterations {} dispatches, chunks {:?}; coarse part fused {} iterations {} dispatches", whole.1.iterations, whole.3, cut.1.iterations, cut.3, cut.2, fused.1.iterations, fused.3);
        assert!(whole.1.converged && cut.1.converged && fused.1.converged);
        assert!(cut.2.iter().any(|&k| k > 1), "expected chunked levels: {:?}", cut.2);
        // the chunks are the same smoother on the same rows; the fused part smooths its levels with Gauss-Seidel, so its iterations
        // are its own, and its answer is the same to the tolerance
        assert!(whole.1.iterations.abs_diff(cut.1.iterations) <= 1);
        assert!(rel_diff(&cut.0, &whole.0) < 1e-10, "{:e}", rel_diff(&cut.0, &whole.0));
        assert!(rel_diff(&fused.0, &whole.0) < 1e-10, "{:e}", rel_diff(&fused.0, &whole.0));
    }
}

/// The smoother may change from solve to solve on one device: the hierarchy is kept, the dispatch list is made again, and
/// every solve is what a fresh device makes of it.
#[test]
fn the_smoother_can_change_between_solves() {
    let Some(ctx) = device() else { return };
    let (name, m, a) = cases().into_iter().find(|(n, _, _)| n.starts_with("hex 20^3")).unwrap();
    for mixed in [false, true] {
        let mut d = dev_for(&ctx, &m);
        let order = [Smoother::GaussSeidel, Smoother::chebyshev(2), Smoother::GaussSeidel, Smoother::chebyshev(1), Smoother::chebyshev(3)];
        let mut gs_dispatches = 0;
        for (k, sm) in order.into_iter().enumerate() {
            let s = settings(Cycle::V, sm);
            let kept = solve_on(&mut d, &m, &a, s, mixed);
            let fresh = run(&ctx, &m, &a, s, mixed, None);
            println!("{name}, mixed {mixed}, solve {k} with {sm:?}: {} iterations, {} dispatches (a fresh device: {}, {})", kept.info.iterations, kept.dispatches, fresh.info.iterations, fresh.dispatches);
            assert!(kept.info.converged);
            assert_eq!(kept.info.iterations, fresh.info.iterations);
            assert_eq!(kept.dispatches, fresh.dispatches);
            assert!(rel_diff(&kept.x, &fresh.x) < 1e-12);
            if sm == Smoother::GaussSeidel {
                if gs_dispatches != 0 {
                    assert_eq!(kept.dispatches, gs_dispatches, "Gauss-Seidel's program is what it was");
                }
                gs_dispatches = kept.dispatches;
            }
        }
    }
}

/// A singular matrix (a closed domain, no pinned level): the coarsest level is solved by sweeps, the smoother of the others is the
/// polynomial; the answers are the same up to the level.
#[test]
fn chebyshev_on_a_singular_matrix() {
    let Some(ctx) = device() else { return };
    let m = mesh([14, 13, 12], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 800.0, false);
    let gs = run(&ctx, &m, &a, settings(Cycle::V, Smoother::GaussSeidel), false, None);
    for (label, sm) in chebyshevs() {
        let ch = run(&ctx, &m, &a, settings(Cycle::V, sm), false, None);
        println!("singular, jump 800, {label}: {} iterations (Gauss-Seidel {})", ch.info.iterations, gs.info.iterations);
        assert!(ch.info.converged, "{:?}", ch.info);
        assert!(rel_diff(&centred(&ch.x), &centred(&gs.x)) < 1e-9);
    }
}

/// The conversion of the mixed-precision cycle's correction fused into the kernel of the flexible CG's dot products
/// (`AmgSettings::fuse_convert`): the same iterations and the very same answer, two dispatches fewer per iteration and the
/// vector copy of the old z gone; with either smoother, V and W cycles, and with the Krylov fusions off (where it does not apply).
#[test]
fn the_fused_conversion_changes_nothing() {
    let Some(ctx) = device() else { return };
    let (name, m, a) = cases().into_iter().find(|(n, _, _)| n.starts_with("4:1")).unwrap();
    for (label, sm) in [("Gauss-Seidel", Smoother::GaussSeidel), ("cheb2", Smoother::chebyshev(2))] {
        for cycle in [Cycle::V, Cycle::W] {
            let plain = settings(cycle, sm);
            let fused = AmgSettings { fuse_convert: true, ..plain };
            let (r0, r1) = (run(&ctx, &m, &a, plain, true, None), run(&ctx, &m, &a, fused, true, None));
            println!("{name}, {label}, {cycle:?}: {} iterations, {} dispatches; fused conversion {} iterations, {} dispatches; the answers differ by {:e}", r0.info.iterations, r0.dispatches, r1.info.iterations, r1.dispatches, rel_diff(&r1.x, &r0.x));
            assert!(r0.info.converged && r1.info.converged);
            assert_eq!(r0.info.iterations, r1.info.iterations);
            assert_eq!(r0.info.final_residual.to_bits(), r1.info.final_residual.to_bits());
            assert!(rel_diff(&r1.x, &r0.x) < 1e-14, "{:e}", rel_diff(&r1.x, &r0.x));
            assert_eq!(r0.dispatches, r1.dispatches + 2);
        }
    }
    // with the Krylov fusions off there is no fused reduction to put the conversion in: nothing changes
    let s = AmgSettings { fuse_convert: true, ..settings(Cycle::V, Smoother::GaussSeidel) };
    let off = Some(Fuse { krylov: false, coarse_rows: gpu::DEFAULT_FUSE_ROWS });
    let (r0, r1) = (run(&ctx, &m, &a, settings(Cycle::V, Smoother::GaussSeidel), true, off), run(&ctx, &m, &a, s, true, off));
    assert_eq!(r0.info.iterations, r1.info.iterations);
    assert_eq!(r0.dispatches, r1.dispatches);
    // the 64-bit cycle and a 64-bit solve do not have the conversion
    let (r0, r1) = (run(&ctx, &m, &a, settings(Cycle::V, Smoother::GaussSeidel), false, None), run(&ctx, &m, &a, s, false, None));
    assert_eq!((r0.info.iterations, r0.dispatches), (r1.info.iterations, r1.dispatches));
}

/// Not a check: the iterations of the polynomial smoother against the ratio of its interval (`cargo test ... -- --ignored
/// --nocapture`), the table the default ratio was taken from. Degree 1 is damped Jacobi with `1 / (1 + 1 / ratio)`; the
/// l1-Jacobi smoother of a matrix with zero row sums (the excess of a row `D - sum |a_ij|` is zero: Neumann pressure
/// matrices) is damped Jacobi with 1/2, which is a ratio of 1, below the 1.5 the setting allows.
#[test]
#[ignore]
fn ratio_sweep() {
    let Some(ctx) = device() else { return };
    let ratios = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0, 30.0];
    for (name, m, a) in cases().into_iter().filter(|(n, _, _)| n.starts_with("hex 20") || n.starts_with("4:1") || n.starts_with("40:1") || n.starts_with("dam")) {
        for fuse in [None, Some(Fuse { krylov: true, coarse_rows: 0 })] {
            let gs = run(&ctx, &m, &a, settings(Cycle::V, Smoother::GaussSeidel), false, fuse);
            println!("{name}, {}: Gauss-Seidel {} iterations", if fuse.is_none() { "coarse levels fused" } else { "nothing fused" }, gs.info.iterations);
            print!("  ratio  ");
            for r in ratios {
                print!("{r:>5}");
            }
            println!();
            for degree in 1..=3 {
                print!("  cheb{degree}   ");
                for r in ratios {
                    let sm = Smoother::Chebyshev { degree, ratio: r, fuse_prolong: true };
                    let ch = run(&ctx, &m, &a, settings(Cycle::V, sm), false, fuse);
                    print!("{:>5}", ch.info.iterations);
                }
                println!();
            }
        }
    }
}
