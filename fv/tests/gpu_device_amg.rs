//! The AMG preconditioner for matrices that live on the device (`DeviceMethod::PcgAmg`): the
//! structure of the hierarchy from a host copy of the first matrix, the values (Galerkin sums,
//! row sums, inverse diagonals) made by kernels, the CPU's rule for building the structure again,
//! against the same matrices solved through the host (`gpu::pcg_amg`) and by the CPU's AMG-PCG.
//! Skipped (with a message) where there is no adapter; on a machine without a GPU run them on a
//! software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_device_amg`.
#![cfg(feature = "gpu")]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuArray, GpuContext, GpuGeom, Kernels, Precision};
use fluidcraft_fv::ops;
use fluidcraft_fv::solve::{self, AmgSettings, Controls, Cycle, SolveInfo, SymSolver};
use fluidcraft_fv::{FvMesh, LduMatrix, V3};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

fn exact3(x: V3) -> f64 {
    (2.0 * x[0] + 0.5).sin() * (1.5 * x[1] + 0.3).cos() * (0.7 * x[2]).exp()
}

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

fn precisions(c: &GpuContext) -> Vec<Precision> {
    if c.f64 {
        vec![Precision::F64, Precision::F32]
    } else {
        println!("no SHADER_F64 on this device: only f32 is tested");
        vec![Precision::F32]
    }
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

/// The operators of `m` in precision `p` (with the host topology the AMG set-up needs), the
/// compiled kernels shared between meshes.
fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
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

/// −∇²φ = S with φ = exact3 on the boundary.
fn poisson(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
}

fn amg_with(cycle: Cycle, max_coarse: usize) -> AmgSettings {
    AmgSettings { cycle, max_coarse, ..AmgSettings::default() }
}

fn amg_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 500 },
        Precision::F32 => Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 500 },
    }
}

fn sol_tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-10,
        Precision::F32 => 2e-4,
    }
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

fn cpu_amg(a: &LduMatrix, m: &FvMesh, x0: &[f64], c: &Controls, s: AmgSettings) -> (Vec<f64>, SolveInfo) {
    let old = solve::amg_settings();
    solve::set_amg_settings(s);
    let mut x = x0.to_vec();
    let info = solve::with_sym_solver(SymSolver::Amg, || solve::pcg(a, m, &mut x, c));
    solve::set_amg_settings(old);
    (x, info)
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
    ] {
        let a = poisson(&m);
        v.push((format!("{name} Poisson"), m, a));
    }
    for (name, m) in [("uniform hex", mesh([10, 9, 8], [1.0; 3], CellShape::Hex, 0.0)), ("polyhedra", mesh([5, 5, 4], [1.0; 3], CellShape::Poly, 0.0))] {
        let a = pressure_jump(&m, 1.0, true);
        v.push((format!("{name} pinned Neumann"), m, a));
    }
    let flat = mesh([18; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&flat, 1000.0, true);
    v.push(("4:1 flat cells 18^3, jump 1000".into(), flat, a));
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

/// The device AMG-PCG on a matrix that was made on the device (uploaded here) is the host path's
/// and the CPU's: the same iterations, the same answer.
#[test]
fn device_amg_matches_host_path_and_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m, a) in cases() {
            let c = amg_controls(p);
            let s = amg_with(Cycle::W, 40);
            let zero = vec![0.0; m.n_cells()];
            let (xc, ic) = cpu_amg(&a, &m, &zero, &c, s);
            let mut xh = zero.clone();
            let ih = gpu::pcg_amg(&a, &m, &mut xh, &c, p, &s).unwrap();
            let mut d = dev_for(&ctx, &m, p);
            let mat = d.matrix().unwrap();
            mat.upload(&a).unwrap();
            let x = upload_cells(&d, &zero);
            let id = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
            let xd = x.download().unwrap();
            let (dc, dh) = (rel_diff(&xd, &xc), rel_diff(&xd, &xh));
            println!(
                "{name} {p:?}: CPU AMG {} iters, GPU host-matrix {}, GPU device-matrix {}; device vs CPU {dc:.1e}, vs host path {dh:.1e}",
                ic.iterations, ih.iterations, id.iterations
            );
            assert!(ic.converged && ih.converged && id.converged, "{name} {p:?}: {ic:?} {ih:?} {id:?}");
            assert!(id.iterations.abs_diff(ih.iterations) <= 1, "{name} {p:?}: {} vs {} iterations", id.iterations, ih.iterations);
            assert!(id.iterations.abs_diff(ic.iterations) <= 2, "{name} {p:?}: {} vs {} iterations", id.iterations, ic.iterations);
            assert!(dc < sol_tol(p) && dh < sol_tol(p), "{name} {p:?}: {dc:e} {dh:e}");
            assert!((id.initial_residual - ic.initial_residual).abs() < 1e-5 * ic.initial_residual);
        }
    }
}

/// In 64-bit numbers the values made on the device are the CPU's to rounding (the entries bit for
/// bit, the diagonals within 1e-15), so the device solve and the host-matrix solve count the same
/// iterations, for every cycle shape.
#[test]
fn device_amg_is_the_host_path_to_the_last_iteration_in_f64() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        println!("needs f64: skipped");
        return;
    }
    let p = Precision::F64;
    let m = mesh([16, 16, 16], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 1000.0, true);
    let c = amg_controls(p);
    let zero = vec![0.0; m.n_cells()];
    for (cycle, pre, post) in [(Cycle::V, 1, 1), (Cycle::W, 1, 1), (Cycle::F, 1, 1), (Cycle::V, 2, 2), (Cycle::V, 1, 2), (Cycle::F, 2, 1)] {
        let s = AmgSettings { cycle, pre_sweeps: pre, post_sweeps: post, max_coarse: 40, ..AmgSettings::default() };
        let mut xh = zero.clone();
        let ih = gpu::pcg_amg(&a, &m, &mut xh, &c, p, &s).unwrap();
        let mut d = dev_for(&ctx, &m, p);
        let mat = d.matrix().unwrap();
        mat.upload(&a).unwrap();
        let x = upload_cells(&d, &zero);
        let id = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
        let dd = rel_diff(&x.download().unwrap(), &xh);
        println!("{cycle:?} {pre}+{post}: host path {} iters, device {} iters, differ by {dd:.1e}", ih.iterations, id.iterations);
        assert_eq!(id.iterations, ih.iterations, "{cycle:?} {pre}+{post}");
        assert!(dd < 1e-11, "{cycle:?} {pre}+{post}: {dd:e}");
    }
}

/// New coefficients each time, the structure kept: the CPU's reuse, with the check on the device.
#[test]
fn the_structure_is_kept_while_the_coefficients_change_smoothly() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([14, 14, 14], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 60);
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    let x = d.cell_scalar("x").unwrap();
    let mut id = None;
    for (k, scale) in [1.0, 2.5, 0.3, 1.05].into_iter().enumerate() {
        let mut a = pressure_jump(&m, 50.0, true);
        for (u, l) in a.upper.iter_mut().zip(a.lower.iter_mut()) {
            *u *= scale;
            *l *= scale;
        }
        for dd in a.diag.iter_mut() {
            *dd *= scale;
        }
        let x0: Vec<f64> = (0..m.n_cells()).map(|i| ((i * 7 % 13) as f64) * 1e-3).collect();
        mat.upload(&a).unwrap();
        x.upload(&x0).unwrap();
        let ig = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
        let (xc, ic) = cpu_amg(&a, &m, &x0, &c, s);
        let xg = x.download().unwrap();
        println!("solve {k}: CPU {} iters, device {} iters, differ by {:.1e}", ic.iterations, ig.iterations, rel_diff(&xg, &xc));
        assert!(ig.converged && ig.iterations.abs_diff(ic.iterations) <= 2, "{ig:?} {ic:?}");
        assert!(rel_diff(&xg, &xc) < sol_tol(p));
        let now = d.work.as_ref().unwrap().damg_structure();
        assert!(now.is_some() && (k == 0 || now == id), "the structure was built again at solve {k}");
        id = now;
    }
    assert_eq!(d.work.as_ref().unwrap().damg_solves(), 4);
}

/// The CPU's rule on the device: when more than 3 % of the strong connections of the fine level
/// become weak (here: anisotropy turned from z to x), the structure is built again from the
/// matrix at hand; the answers are still the CPU's.
#[test]
fn the_structure_is_rebuilt_when_the_strong_connections_change() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([12, 12, 12], [1.0; 3], CellShape::Hex, 0.0);
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 40);
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    let x = d.cell_scalar("x").unwrap();
    let cf = m.mesh.face_centres();
    let sf = m.mesh.face_areas();
    // a face's coefficient is large across the direction `axis` (strong there, weak across)
    let aniso = |axis: usize| -> LduMatrix {
        let phi = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        let gamma: Vec<f64> = (0..cf.len()).map(|f| if sf[f][axis].abs() > 0.5 * (sf[f][0].abs() + sf[f][1].abs() + sf[f][2].abs()) { 100.0 } else { 1.0 }).collect();
        let mut a = ops::laplacian(&m, &gamma, &phi, None);
        let vol = m.mesh.cell_volumes();
        let cc = m.mesh.cell_centres();
        let sr: Vec<f64> = (0..m.n_cells()).map(|i| exact3(cc[i]) * vol[i]).collect();
        let mean = sr.iter().sum::<f64>() / sr.len() as f64;
        for (b, v) in a.source.iter_mut().zip(&sr) {
            *b += v - mean;
        }
        a.diag[0] *= 2.0;
        a
    };
    let mut ids = Vec::new();
    for axis in [2usize, 2, 0, 0, 2] {
        let a = aniso(axis);
        mat.upload(&a).unwrap();
        x.upload(&vec![0.0; m.n_cells()]).unwrap();
        let ig = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
        let (xc, ic) = cpu_amg(&a, &m, &vec![0.0; m.n_cells()], &c, s);
        let dd = rel_diff(&x.download().unwrap(), &xc);
        println!("axis {axis}: CPU {} iters, device {} iters, differ by {dd:.1e}", ic.iterations, ig.iterations);
        assert!(ig.converged && ig.iterations.abs_diff(ic.iterations) <= 2, "{ig:?} {ic:?}");
        assert!(dd < sol_tol(p), "{dd:e}");
        ids.push(d.work.as_ref().unwrap().damg_structure().unwrap());
    }
    // built at the first solve, kept at the second, built again when the anisotropy turned, kept,
    // built again when it turned back
    assert_eq!(ids[0], ids[1]);
    assert_ne!(ids[1], ids[2], "the structure was not rebuilt");
    assert_eq!(ids[2], ids[3]);
    assert_ne!(ids[3], ids[4], "the structure was not rebuilt");
}

/// A pure-Neumann matrix is singular: the coarsest level has no Cholesky factor, and four
/// forward and four backward sweeps stand in for it, on the device as on the CPU.
#[test]
fn a_singular_coarsest_matrix_uses_sweeps() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([12, 12, 12], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 1.0, false);
    let c = amg_controls(p);
    let s = amg_with(Cycle::V, 40);
    let zero = vec![0.0; m.n_cells()];
    let (xc, ic) = cpu_amg(&a, &m, &zero, &c, s);
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &zero);
    let ig = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    let mut xg = x.download().unwrap();
    // the level is arbitrary: compare the answers' difference from their means
    let mean = |v: &mut Vec<f64>| {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        v.iter_mut().for_each(|x| *x -= m);
    };
    let mut xc2 = xc.clone();
    mean(&mut xg);
    mean(&mut xc2);
    println!("singular: CPU {} iters, device {} iters, differ by {:.1e}", ic.iterations, ig.iterations, rel_diff(&xg, &xc2));
    assert!(ic.converged && ig.converged, "{ic:?} {ig:?}");
    assert!(ig.iterations.abs_diff(ic.iterations) <= 3);
    assert!(rel_diff(&xg, &xc2) < 10.0 * sol_tol(p));
}

/// Frozen rows (overset hole cells) have no off-diagonal entries: they are left out of the coarse
/// levels, and the check of the strong connections keeps them as they are.
#[test]
fn rows_without_entries_are_left_out() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([10, 10, 10], [1.0; 3], CellShape::Hex, 0.0);
    let mut a = pressure_jump(&m, 10.0, true);
    let cc = m.mesh.cell_centres();
    let frozen: Vec<bool> = (0..m.n_cells()).map(|i| cc[i][0] > 0.3 && cc[i][0] < 0.5 && cc[i][1] < 0.6).collect();
    let x0 = vec![0.5; m.n_cells()];
    a.freeze(&m, &frozen, &x0);
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 40);
    let (xc, ic) = cpu_amg(&a, &m, &x0, &c, s);
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &x0);
    for k in 0..2 {
        x.upload(&x0).unwrap();
        let ig = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
        let dd = rel_diff(&x.download().unwrap(), &xc);
        println!("frozen rows, solve {k}: CPU {} iters, device {} iters, differ by {dd:.1e}", ic.iterations, ig.iterations);
        assert!(ig.converged && ig.iterations.abs_diff(ic.iterations) <= 2, "{ig:?} {ic:?}");
        assert!(dd < sol_tol(p));
    }
    assert_eq!(d.work.as_ref().unwrap().damg_solves(), 2, "the second solve rebuilt the structure");
}

/// A start vector that already solves the equation: no iterations, x untouched, and the matrix of
/// the next solve is still filled correctly.
#[test]
fn an_exact_start_does_nothing() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([10, 10, 10], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 5.0, true);
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 40);
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
    let first = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    assert!(first.converged && first.iterations > 0);
    let before = x.download().unwrap();
    let again = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &Controls { tolerance: 1e-5, rel_tol: 0.0, max_iter: 100 }).unwrap();
    assert_eq!(again.iterations, 0, "{again:?}");
    assert_eq!(x.download().unwrap(), before);
    // and a solve after it is the full one again
    x.upload(&vec![0.0; m.n_cells()]).unwrap();
    let third = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    assert_eq!(third.iterations, first.iterations);
}

/// A matrix AMG does not suit (a negative diagonal) is an error, not a wrong answer.
#[test]
fn unsuitable_matrices_are_errors() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([8, 8, 8], [1.0; 3], CellShape::Hex, 0.0);
    let mut a = pressure_jump(&m, 5.0, true);
    a.diag[5] = -1.0;
    let c = amg_controls(p);
    let s = amg_with(Cycle::W, 40);
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
    let e = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap_err();
    assert!(e.contains("AMG does not suit"), "{e}");
    // the Jacobi solvers still work on it (no AMG state was left behind)
    let good = pressure_jump(&m, 5.0, true);
    mat.upload(&good).unwrap();
    let ok = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    assert!(ok.converged);
}

/// Without the host's copy of the mesh topology (`FvDevice::attach_topology`) the workspace reads the
/// mesh's lists back from the device; `Work::solve_device` takes the AMG method the same way.
#[test]
fn the_topology_is_read_back_when_the_host_has_no_copy() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([9, 8, 7], [1.0; 3], CellShape::Hex, 0.1);
    let a = pressure_jump(&m, 20.0, true);
    let c = amg_controls(p);
    let s = amg_with(Cycle::V, 40);
    let zero = vec![0.0; m.n_cells()];
    // the reference: the device with its copy
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &zero);
    let want = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    let xw = x.download().unwrap();
    // without it, through FvDevice::solve and through Work::solve_device
    let mut e = dev_for(&ctx, &m, p);
    e.detach_topology();
    let mat = e.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&e, &zero);
    let got = e.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    assert_eq!(got.iterations, want.iterations);
    assert_eq!(x.download().unwrap(), xw);
    let x2 = upload_cells(&e, &zero);
    let again = e.work.as_mut().unwrap().solve_device(&mat, &x2, DeviceMethod::PcgAmg(s), &c).unwrap();
    assert_eq!(again.iterations, want.iterations);
    assert_eq!(x2.download().unwrap(), xw);
}
