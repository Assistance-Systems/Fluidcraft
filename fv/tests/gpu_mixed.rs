//! The mixed-precision pressure solve (`DeviceMethod::PcgAmgMixed`): CG in 64-bit numbers with the
//! multigrid cycle in 32-bit numbers, against the 64-bit cycle (`DeviceMethod::PcgAmg`) on the same
//! matrices and, in the time-stepping tests, against the CPU. The 64-bit tolerances must hold
//! unchanged: the mixed solve stops on the 64-bit residual, so it reaches the tolerances of the
//! 64-bit solve (1e-13 here, 1e-12 in the solver tests) and its answer agrees with the 64-bit solve's to
//! the tolerance of the solves, not to 1e-7 of a 32-bit solve.
//! Skipped (with a message) where there is no adapter with 64-bit floats; on a machine without a GPU run them on a
//! software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_mixed`.
#![cfg(feature = "gpu")]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuArray, GpuContext, GpuGeom, Kernels, Precision};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{AmgSettings, Controls, Cycle, SolveInfo};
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

/// The 64-bit operators of `m` (with the host topology the AMG set-up needs), the compiled kernels shared between meshes.
fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let p = Precision::F64;
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(gpu::GpuMesh::upload(ctx, m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, m, p).unwrap());
    let mut d = FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap();
    d.attach_topology(m);
    d
}

fn mesh(n: [usize; 3], len: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], len).shape(shape).distort(distort).build().unwrap())
}

/// A source of zero sum added to a matrix, so that a closed domain is solvable.
fn add_source(m: &FvMesh, a: &mut LduMatrix) {
    let vol = m.mesh.cell_volumes();
    let cc = m.mesh.cell_centres();
    let s: Vec<f64> = (0..m.n_cells()).map(|c| exact3(cc[c]) * vol[c]).collect();
    let mean = s.iter().sum::<f64>() / s.len() as f64;
    for (b, v) in a.source.iter_mut().zip(&s) {
        *b += v - mean;
    }
}

/// A pressure-like equation on a box: zero-gradient walls, coefficient 1 below half the height and
/// `jump` above, a source of zero sum, the level pinned in cell 0 (when `pin`).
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

/// −∇²φ = S with φ = exact3 on the boundary.
fn poisson(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
}

/// The p_rgh equation of a dam break: the face coefficient is `1 / rho_f` for the density of the two phases (water 1000
/// and air 1.2: a jump of 833), the density of a face the mean of its cells' (a smeared interface), the top an atmosphere
/// (fixed value) and the other walls zero gradient; the source is the divergence of an interface-shaped flux.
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
    // the top is the atmosphere
    phi.set_bc(m, "zmax", Bc::Fixed);
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    add_source(m, &mut a);
    // a source scaled to the coefficients (about 1e-3 in water)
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

/// The solves of `a` from zero: with the 64-bit cycle and with the 32-bit one; both converged to `c`, their answers
/// and iteration counts.
fn both(ctx: &Arc<GpuContext>, m: &FvMesh, a: &LduMatrix, s: AmgSettings, c: &Controls) -> (SolveInfo, Vec<f64>, SolveInfo, Vec<f64>) {
    let zero = vec![0.0; m.n_cells()];
    let mut d = dev_for(ctx, m);
    let mat = d.matrix().unwrap();
    mat.upload(a).unwrap();
    let x = upload_cells(&d, &zero);
    let i64 = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), c).unwrap();
    let x64 = x.download().unwrap();
    let mut e = dev_for(ctx, m);
    let mat = e.matrix().unwrap();
    mat.upload(a).unwrap();
    let x = upload_cells(&e, &zero);
    let imx = e.solve(&mat, &x, DeviceMethod::PcgAmgMixed(s), c).unwrap();
    let xmx = x.download().unwrap();
    (i64, x64, imx, xmx)
}

fn amg_with(cycle: Cycle, max_coarse: usize) -> AmgSettings {
    AmgSettings { cycle, max_coarse, ..AmgSettings::default() }
}

/// The normalised residual `Σ|b − A x| / norm` the solves stop on, computed on the host in 64-bit numbers from the start vector `x0`
/// (the normalisation's) and the answer `x`.
fn true_residual(m: &FvMesh, a: &LduMatrix, x0: &[f64], x: &[f64]) -> f64 {
    let norm = a.norm_factor(m, x0);
    a.residual(m, x).iter().map(|r| r.abs()).sum::<f64>() / norm
}

/// What the two solves of one matrix did.
struct Pair {
    name: String,
    i64: SolveInfo,
    imx: SolveInfo,
    /// The answers' difference, relative to the largest value.
    diff: f64,
    /// The true residuals of the answers, recomputed on the host.
    res64: f64,
    resmx: f64,
}

fn compare_solves(ctx: &Arc<GpuContext>, name: &str, m: &FvMesh, a: &LduMatrix, s: AmgSettings, c: &Controls, level_free: bool) -> Pair {
    let zero = vec![0.0; m.n_cells()];
    let (i64, mut x64, imx, mut xmx) = both(ctx, m, a, s, c);
    let (res64, resmx) = (true_residual(m, a, &zero, &x64), true_residual(m, a, &zero, &xmx));
    if level_free {
        // a singular matrix: the level is arbitrary, compare the answers' differences from their means
        for v in [&mut x64, &mut xmx] {
            let mean = v.iter().sum::<f64>() / v.len() as f64;
            v.iter_mut().for_each(|x| *x -= mean);
        }
    }
    let diff = rel_diff(&xmx, &x64);
    println!(
        "{name}: 64-bit cycle {} iterations (residual {:.1e}, on the host {res64:.1e}), 32-bit cycle {} ({:.1e}, {resmx:.1e}); the answers differ by {diff:.1e}",
        i64.iterations, i64.final_residual, imx.iterations, imx.final_residual
    );
    Pair { name: name.into(), i64, imx, diff, res64, resmx }
}

/// The checks every pair of solves has to pass: both converged to the 64-bit tolerance (and the residual on the host agrees),
/// the answers agree, the iterations are within a third of the 64-bit cycle's.
fn check(p: &Pair, c: &Controls) {
    assert!(p.i64.converged && p.imx.converged, "{}: {:?} {:?}", p.name, p.i64, p.imx);
    assert!(p.imx.final_residual <= c.tolerance, "{}: the 32-bit cycle's solve stopped at {:e}", p.name, p.imx.final_residual);
    // the residual the solve stops on is the recurrence's; recomputed from the answer it differs by the round-off of the matrix
    // product (1e-11 on a matrix with a jump of 1000), for the 64-bit cycle as well
    assert!(p.resmx < 20.0 * c.tolerance + 3.0 * p.res64, "{}: the residual of the mixed answer on the host is {:e} (the 64-bit solve's: {:e})", p.name, p.resmx, p.res64);
    assert!(p.diff < 1e-10, "{}: the answers differ by {:e}", p.name, p.diff);
    let limit = (p.i64.iterations as f64 * 1.3).ceil() as usize + 1;
    assert!(p.imx.iterations <= limit, "{}: {} iterations against the 64-bit cycle's {}", p.name, p.imx.iterations, p.i64.iterations);
    assert!((p.imx.initial_residual - p.i64.initial_residual).abs() <= 1e-12 * p.i64.initial_residual.max(1e-300), "{}: the initial residuals differ", p.name);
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
    // anisotropic cells: 4:1 flat, and 40:1 (a boundary layer)
    let flat = mesh([18; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&flat, 1000.0, true);
    v.push(("4:1 flat cells 18^3, jump 1000".into(), flat, a));
    let thin = mesh([12, 12, 12], [4.0, 4.0, 0.1], CellShape::Hex, 0.0);
    let a = pressure_jump(&thin, 800.0, true);
    v.push(("40:1 flat cells, jump 800".into(), thin, a));
    let graded = FvMesh::new(BlockMesh::new([10, 10, 14], [0.0; 3], [1.0, 1.0, 1.0]).grading([1.0, 1.0, 50.0]).build().unwrap());
    let a = pressure_jump(&graded, 800.0, true);
    v.push(("graded 50:1 in z, jump 800".into(), graded, a));
    // the free surface: the p_rgh equation of a dam break, 1/rho on the faces, an atmosphere on top
    let tank = mesh([24, 8, 16], [1.5, 0.5, 1.0], CellShape::Hex, 0.0);
    let a = dam_break_pressure(&tank, |x| x[0] < 0.4 && x[2] < 0.6);
    v.push(("dam-break p_rgh, density 1000 : 1.2, 3D".into(), tank, a));
    let tank2 = mesh([30, 1, 16], [1.5, 0.05, 1.0], CellShape::Hex, 0.0);
    let a = dam_break_pressure(&tank2, |x| x[2] < 0.5 + 0.04 * (std::f64::consts::PI * x[0] / 1.5).cos());
    v.push(("standing-wave p_rgh, one cell thick".into(), tank2, a));
    // 2D with empty front and back
    let m2 = FvMesh::new(BlockMesh::new_2d(40, 30, [0.0, 0.0], [2.0, 1.0], 0.1).build().unwrap());
    let a = pressure_jump_2d(&m2);
    v.push(("2D with empty patches".into(), m2, a));
    v
}

fn pressure_jump_2d(m: &FvMesh) -> LduMatrix {
    let phi = ScalarField::uniform(m, "p", 0.0, Bc::ZeroGradient);
    let cf = m.mesh.face_centres();
    let gamma: Vec<f64> = (0..cf.len()).map(|f| if cf[f][1] > 0.5 { 30.0 } else { 1.0 }).collect();
    let mut a = ops::laplacian(m, &gamma, &phi, None);
    add_source(m, &mut a);
    a.diag[0] *= 2.0;
    a
}

/// The mixed solve reaches the 64-bit tolerance of the 64-bit cycle's solve in about its iterations and the answers agree:
/// Poisson on hexahedra, skewed hexahedra, tetrahedra and polyhedra, pinned Neumann problems, anisotropic and graded cells,
/// jumps of 800 and 1000 in the coefficient (the free surface), the p_rgh matrices of a dam break and a standing wave, 2D.
#[test]
fn the_mixed_solve_is_the_64_bit_solve_to_its_tolerance() {
    let Some(ctx) = device() else { return };
    let c = controls();
    let mut worst_ratio: f64 = 0.0;
    for (name, m, a) in cases() {
        for cycle in [Cycle::V, Cycle::W] {
            let p = compare_solves(&ctx, &format!("{name}, {cycle:?}"), &m, &a, amg_with(cycle, 40), &c, false);
            check(&p, &c);
            worst_ratio = worst_ratio.max(p.imx.iterations as f64 / p.i64.iterations as f64);
        }
    }
    println!("the most the 32-bit cycle took, relative to the 64-bit cycle: {worst_ratio:.2}");
}

/// Every cycle shape and number of sweeps (the unequal ones make the 64-bit cycle non-symmetric: its CG is the flexible one,
/// which the mixed CG always is), on the matrix with the jump of 1000.
#[test]
fn every_cycle_and_sweep_count() {
    let Some(ctx) = device() else { return };
    let c = controls();
    let m = mesh([16, 16, 16], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 1000.0, true);
    for (cycle, pre, post) in [(Cycle::V, 1, 1), (Cycle::W, 1, 1), (Cycle::F, 1, 1), (Cycle::V, 2, 2), (Cycle::V, 1, 2), (Cycle::F, 2, 1)] {
        let s = AmgSettings { cycle, pre_sweeps: pre, post_sweeps: post, max_coarse: 40, ..AmgSettings::default() };
        let p = compare_solves(&ctx, &format!("{cycle:?} {pre}+{post}"), &m, &a, s, &c, false);
        check(&p, &c);
    }
}

/// A closed domain without a pinned level: the matrix is singular (the constants are in its null space), the coarsest level has
/// no Cholesky factor and sweeps stand in for it; the answers are the same up to the level.
#[test]
fn a_singular_matrix() {
    let Some(ctx) = device() else { return };
    let c = controls();
    for (name, m) in [("hex", mesh([12, 12, 12], [1.0; 3], CellShape::Hex, 0.0)), ("polyhedra", mesh([6, 6, 5], [1.0; 3], CellShape::Poly, 0.0))] {
        let a = pressure_jump(&m, 1.0, false);
        let p = compare_solves(&ctx, &format!("singular Neumann {name}"), &m, &a, amg_with(Cycle::V, 40), &c, true);
        check(&p, &c);
        let a = pressure_jump(&m, 800.0, false);
        let p = compare_solves(&ctx, &format!("singular Neumann {name}, jump 800"), &m, &a, amg_with(Cycle::W, 40), &c, true);
        check(&p, &c);
    }
}

/// A problem in other units: the cycle is linear, so its 32-bit numbers are scaled by the residual's norm and the solve of a
/// right-hand side of 1e-30 or 1e30 (where the 32-bit numbers of an unscaled residual underflow, or overflow, as the solve
/// converges) takes the iterations of the one of order 1, to the same relative tolerance.
#[test]
fn the_cycle_does_not_depend_on_the_units() {
    let Some(ctx) = device() else { return };
    let c = controls();
    let m = mesh([12, 12, 12], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let base = pressure_jump(&m, 100.0, true);
    let s = amg_with(Cycle::V, 40);
    let reference = both(&ctx, &m, &base, s, &c);
    for scale in [1e-30, 1e-12, 1e12, 1e30] {
        let mut a = base.clone();
        a.source.iter_mut().for_each(|b| *b *= scale);
        let (i64, x64, imx, xmx) = both(&ctx, &m, &a, s, &c);
        let want: Vec<f64> = reference.1.iter().map(|v| v * scale).collect();
        println!("source x {scale:e}: 64-bit {} iterations, 32-bit {}, answers differ by {:.1e} and {:.1e} from the scaled reference", i64.iterations, imx.iterations, rel_diff(&x64, &want), rel_diff(&xmx, &want));
        assert!(imx.converged && i64.converged, "{imx:?} {i64:?}");
        assert!(imx.iterations <= reference.2.iterations + 1, "{} iterations for the source x {scale:e}, {} for the original", imx.iterations, reference.2.iterations);
        assert!(rel_diff(&xmx, &want) < 1e-10);
    }
}
