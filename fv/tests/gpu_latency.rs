//! What the GPU solvers cost in launches and waits, and that cutting them changes nothing else.
//!
//! * the fused Krylov kernels (`Fuse::krylov`) and the fused coarse part of the AMG cycle
//!   (`Fuse::coarse_rows`) against the unfused programs: the same iterations and answers, fewer
//!   dispatches per iteration, on several meshes, cycle shapes and precisions, through the host path
//!   and for matrices made on the device, with a pure-Neumann (singular) coarsest matrix and with
//!   frozen rows;
//! * the counters of [`gpu::stats`]: a solve whose first block is enough is one submission and one
//!   wait, the solves of a batch share them, an iteration of the SIMPLEC solver is a handful.
//!
//! Skipped (with a message) where there is no adapter; on a machine without a GPU run them on a
//! software Vulkan device with `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_latency`.
#![cfg(feature = "gpu")]

use fluidcraft_fv::field::{Bc, ScalarField};
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, Fuse, GpuArray, GpuContext, GpuGeom, GpuMesh, GpuSimpleOptions, Kernels, Plan, Precision, Preconditioner, SolveAround, SolveJob, Work};
use fluidcraft_fv::solve;
use fluidcraft_fv::grad;
use fluidcraft_fv::ops::{self, Convection};
use fluidcraft_fv::solve::{AmgSettings, Controls, Cycle};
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
            if std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_some() {
                let name = c.adapter_name.to_lowercase();
                assert!(c.f64 && !["cpu", "llvmpipe", "lavapipe", "swiftshader"].iter().any(|s| name.contains(*s)), "FP64 GPU required: {name}");
            }
            println!("GPU: {} (f64 {})", c.adapter_name, c.f64);
            Some(c)
        }
        Err(e) => {
            assert!(std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_none(), "GPU required: {e}");
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

fn precisions(c: &GpuContext) -> Vec<Precision> {
    if c.f64 {
        vec![Precision::F64, Precision::F32]
    } else {
        vec![Precision::F32]
    }
}

fn mesh(n: [usize; 3], len: [f64; 3], shape: CellShape, distort: f64) -> FvMesh {
    FvMesh::new(BlockMesh::new(n, [0.0; 3], len).shape(shape).distort(distort).build().unwrap())
}

fn poisson(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 1.0), &phi, None);
    ops::add_source(m, &mut a, |x| (4.0 + 2.25 - 0.49) * exact3(x));
    a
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

/// −∇·(Γ∇φ) + ∇·(uφ) = S, upwind with the linear-upwind correction (non-symmetric).
fn convection_diffusion(m: &FvMesh) -> LduMatrix {
    let mut phi = ScalarField::uniform(m, "phi", 0.0, Bc::Fixed);
    phi.fix_all(m, exact3);
    let g = grad::least_squares(m, &phi);
    let flux = ops::flux_of(m, |_| [1.0, 0.6, 0.3]);
    let mut a = ops::laplacian(m, &ops::uniform_gamma(m, 0.05), &phi, Some(&g));
    a.add(&ops::convection(m, &flux, &phi, Convection::LinearUpwind, Some(&g)));
    ops::add_source(m, &mut a, |x| exact3(x) + 1.0);
    a
}

fn controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 500 },
        Precision::F32 => Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 500 },
    }
}

/// How far the fused and the unfused answers may be apart: the same arithmetic but for the order of
/// the sum of the coarsest product (and the compiler's choice of fused multiply-adds).
fn tol(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-10,
        Precision::F32 => 5e-4,
    }
}

fn rel_diff(x: &[f64], y: &[f64]) -> f64 {
    let d = x.iter().zip(y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    d / y.iter().map(|v| v.abs()).fold(1e-300, f64::max)
}

/// The mean taken off (the answer of a singular equation is up to a constant).
fn centred(v: &[f64]) -> Vec<f64> {
    let m = v.iter().sum::<f64>() / v.len() as f64;
    v.iter().map(|x| x - m).collect()
}

fn work_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision, fuse: Fuse) -> Work {
    let kernels = Arc::new(Kernels::new(ctx, p).expect("kernels"));
    let mut w = Work::new(ctx, &kernels, &Arc::new(GpuMesh::upload(ctx, m).expect("mesh upload"))).expect("workspace");
    w.set_fuse(fuse);
    w
}

const UNFUSED: Fuse = Fuse { krylov: false, coarse_rows: 0 };

fn fused(coarse_rows: usize) -> Fuse {
    Fuse { krylov: true, coarse_rows }
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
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

fn upload_cells(d: &FvDevice, v: &[f64]) -> GpuArray {
    let x = d.cell_scalar("x").unwrap();
    x.upload(v).unwrap();
    x
}

/// The meshes and symmetric matrices of the AMG comparisons.
fn cases() -> Vec<(String, FvMesh, LduMatrix)> {
    let mut v = Vec::new();
    for (name, m) in [
        ("uniform hex", mesh([12, 11, 10], [1.0; 3], CellShape::Hex, 0.0)),
        ("skewed hex", mesh([11, 8, 7], [1.0; 3], CellShape::Hex, 0.2)),
        ("tetrahedra", mesh([5, 5, 4], [1.0; 3], CellShape::Tet, 0.0)),
    ] {
        let a = poisson(&m);
        v.push((format!("{name} Poisson"), m, a));
    }
    let m = mesh([5, 5, 4], [1.0; 3], CellShape::Poly, 0.0);
    let a = pressure_jump(&m, 1.0, true);
    v.push(("polyhedra pinned Neumann".into(), m, a));
    // more than one level above the fused part: 5832 rows, then about 2000 and 700
    let flat = mesh([18; 3], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
    let a = pressure_jump(&flat, 1000.0, true);
    v.push(("4:1 flat cells 18^3, jump 1000".into(), flat, a));
    v
}

/// A method's solve through a workspace of the host path, with the dispatches of its iteration.
fn host_amg(ctx: &Arc<GpuContext>, m: &FvMesh, a: &LduMatrix, p: Precision, fuse: Fuse, s: &AmgSettings) -> (Vec<f64>, fluidcraft_fv::solve::SolveInfo, usize) {
    let mut w = work_for(ctx, m, p, fuse);
    let mut x = vec![0.0; m.n_cells()];
    let info = w.pcg_amg(a, m, &mut x, &controls(p), s).unwrap();
    (x, info, w.amg_dispatches())
}

/// The same for a matrix made on the device.
fn device_amg(ctx: &Arc<GpuContext>, m: &FvMesh, a: &LduMatrix, p: Precision, fuse: Fuse, s: &AmgSettings) -> (Vec<f64>, fluidcraft_fv::solve::SolveInfo, usize) {
    let mut d = dev_for(ctx, m, p);
    d.set_fuse(fuse);
    let mat = d.matrix().unwrap();
    mat.upload(a).unwrap();
    let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
    let info = d.solve(&mat, &x, DeviceMethod::PcgAmg(*s), &controls(p)).unwrap();
    let dispatches = d.work.as_ref().unwrap().damg_dispatches();
    (x.download().unwrap(), info, dispatches)
}

/// The Krylov kernels' fusions change the dispatches of an iteration (CG 14 to 8, BiCGStab 27 to
/// 14) and nothing else: the partial sums are the same, so the answers are the same bit for bit.
#[test]
fn fused_krylov_kernels_give_the_unfused_answers_in_fewer_dispatches() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m) in [("uniform hex", mesh([12, 11, 10], [1.0; 3], CellShape::Hex, 0.0)), ("tetrahedra", mesh([6, 6, 5], [1.0; 3], CellShape::Tet, 0.0))] {
            for (method, a) in [(DeviceMethod::Pcg, poisson(&m)), (DeviceMethod::BiCgStab, convection_diffusion(&m))] {
                let mut res = Vec::new();
                for fuse in [UNFUSED, fused(0)] {
                    let mut w = work_for(&ctx, &m, p, fuse);
                    let mut x = vec![0.0; m.n_cells()];
                    let info = match method {
                        DeviceMethod::Pcg => w.pcg(&a, &mut x, &controls(p)),
                        _ => w.bicgstab(&a, &mut x, &controls(p)),
                    }
                    .unwrap();
                    assert!(info.converged, "{name} {method:?} {p:?}: {info:?}");
                    res.push((x, info, w.dispatches_per_iteration(method)));
                }
                let ((xu, iu, du), (xf, i_f, df)) = (&res[0], &res[1]);
                println!("{name} {method:?} {p:?}: {} iterations; {du} dispatches an iteration unfused, {df} fused; answers differ by {:.1e}", iu.iterations, rel_diff(xf, xu));
                assert_eq!(iu.iterations, i_f.iterations, "{name} {method:?} {p:?}");
                assert_eq!(iu.final_residual.to_bits(), i_f.final_residual.to_bits(), "{name} {method:?} {p:?}: residuals");
                assert!(xf.iter().zip(xu).all(|(a, b)| a.to_bits() == b.to_bits()), "{name} {method:?} {p:?}: {:e}", rel_diff(xf, xu));
                let (want_unfused, want_fused) = if method == DeviceMethod::Pcg { (14, 8) } else { (25, 14) };
                assert_eq!((*du, *df), (want_unfused, want_fused), "{name} {method:?} {p:?}: dispatches per iteration");
            }
        }
    }
}

/// The fused coarse part of the cycle (levels of at most `coarse_rows` rows in one dispatch, the
/// whole cycle of a small matrix in one) gives the answer of the separate dispatches, with the
/// same number of iterations, for every cycle shape; the host-path workspace and a matrix made on
/// the device.
#[test]
fn fused_coarse_levels_match_the_unfused_cycle() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, m, a) in cases() {
            for (cycle, pre, post) in [(Cycle::V, 1, 1), (Cycle::W, 1, 1), (Cycle::F, 1, 1), (Cycle::V, 1, 2)] {
                let s = AmgSettings { cycle, pre_sweeps: pre, post_sweeps: post, max_coarse: 40, ..AmgSettings::default() };
                let (xu, iu, du) = host_amg(&ctx, &m, &a, p, UNFUSED, &s);
                assert!(iu.converged, "{name} {cycle:?} {p:?}: {iu:?}");
                // every level fused (a small matrix), the default, and only the coarsest levels
                for rows in [100_000, 2048, 200] {
                    let (xf, i_f, df) = host_amg(&ctx, &m, &a, p, fused(rows), &s);
                    let (xd, id, dd) = device_amg(&ctx, &m, &a, p, fused(rows), &s);
                    let (xdu, idu, _) = device_amg(&ctx, &m, &a, p, UNFUSED, &s);
                    println!(
                        "{name} {cycle:?} {pre}+{pre} {p:?} rows <= {rows}: {} iterations; dispatches an iteration {du} unfused, {df} host, {dd} device; differ by {:.1e} (host) {:.1e} (device)",
                        iu.iterations,
                        rel_diff(&xf, &xu),
                        rel_diff(&xd, &xdu)
                    );
                    let slack = if p == Precision::F64 { 0 } else { 1 };
                    assert!(i_f.iterations.abs_diff(iu.iterations) <= slack, "{name} {cycle:?} {p:?} {rows}: {} vs {}", i_f.iterations, iu.iterations);
                    assert!(id.iterations.abs_diff(idu.iterations) <= slack, "{name} {cycle:?} {p:?} {rows}: {} vs {}", id.iterations, idu.iterations);
                    assert!(rel_diff(&xf, &xu) < tol(p) && rel_diff(&xd, &xdu) < tol(p), "{name} {cycle:?} {p:?} {rows}");
                    assert!(df < du && dd < du, "{name} {cycle:?} {p:?} {rows}: {df} and {dd} dispatches against {du}");
                }
            }
        }
    }
}

/// A pure-Neumann matrix has a singular coarsest level: the cycle solves it by symmetric sweeps,
/// recorded in the fused part as steps too. (A singular matrix made on the device in 32-bit numbers
/// does not converge on any program, fused or not, which is why that one is not compared.)
#[test]
fn the_fused_part_runs_the_sweeps_of_a_singular_coarsest_matrix() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let m = mesh([12, 12, 12], [1.0; 3], CellShape::Hex, 0.0);
        let a = pressure_jump(&m, 1.0, false);
        for cycle in [Cycle::V, Cycle::W] {
            let s = AmgSettings { cycle, max_coarse: 40, ..AmgSettings::default() };
            let (xu, iu, du) = host_amg(&ctx, &m, &a, p, UNFUSED, &s);
            let (xf, i_f, df) = host_amg(&ctx, &m, &a, p, fused(2048), &s);
            println!("singular {cycle:?} {p:?}: {} iterations; dispatches {du} unfused, {df} fused (host path)", iu.iterations);
            assert!(iu.converged && i_f.converged, "{iu:?} {i_f:?}");
            let slack = if p == Precision::F64 { 0 } else { 2 };
            assert!(i_f.iterations.abs_diff(iu.iterations) <= slack);
            assert!(rel_diff(&centred(&xf), &centred(&xu)) < 10.0 * tol(p), "{cycle:?} {p:?}");
            assert!(df < du);
            if p == Precision::F64 {
                let (xd, id, dd) = device_amg(&ctx, &m, &a, p, fused(2048), &s);
                let (xdu, idu, _) = device_amg(&ctx, &m, &a, p, UNFUSED, &s);
                println!("singular {cycle:?} {p:?}: device path {} and {} iterations, dispatches {dd}", id.iterations, idu.iterations);
                assert!(id.converged && idu.converged, "{id:?} {idu:?}");
                assert_eq!(id.iterations, idu.iterations);
                assert!(rel_diff(&centred(&xd), &centred(&xdu)) < 10.0 * tol(p), "{cycle:?} {p:?}");
                assert!(dd < du);
            }
        }
    }
}

/// Frozen rows (overset holes) have no off-diagonal entries and are left out of the coarse levels.
#[test]
fn the_fused_part_with_frozen_rows() {
    let Some(ctx) = device() else { return };
    let m = mesh([14, 14, 14], [1.0; 3], CellShape::Hex, 0.0);
    let cc = m.mesh.cell_centres();
    let n = m.n_cells();
    let frozen: Vec<bool> = (0..n).map(|c| (0.3..0.6).contains(&cc[c][0]) && (0.3..0.7).contains(&cc[c][1]) && (0.3..0.7).contains(&cc[c][2])).collect();
    assert!(frozen.iter().filter(|&&f| f).count() > 50);
    let x0: Vec<f64> = (0..n).map(|c| 1.0 + cc[c][0]).collect();
    let mut a = pressure_jump(&m, 1.0, true);
    a.freeze(&m, &frozen, &x0);
    for p in precisions(&ctx) {
        let s = AmgSettings { cycle: Cycle::W, max_coarse: 60, ..AmgSettings::default() };
        let (xu, iu, du) = host_amg(&ctx, &m, &a, p, UNFUSED, &s);
        let (xf, i_f, df) = host_amg(&ctx, &m, &a, p, fused(2048), &s);
        let (xd, id, dd) = device_amg(&ctx, &m, &a, p, fused(2048), &s);
        println!("frozen {p:?}: {} iterations; dispatches {du} unfused, {df} host, {dd} device", iu.iterations);
        assert!(iu.converged && i_f.converged && id.converged);
        let slack = if p == Precision::F64 { 0 } else { 1 };
        assert!(i_f.iterations.abs_diff(iu.iterations) <= slack && id.iterations.abs_diff(iu.iterations) <= slack + 1);
        assert!(rel_diff(&xf, &xu) < tol(p) && rel_diff(&xd, &xu) < 10.0 * tol(p));
        for c in 0..n {
            if frozen[c] {
                assert!((xd[c] - x0[c]).abs() < 2.0 * tol(p) * 2.0, "cell {c}: {} vs {}", xd[c], x0[c]);
            }
        }
        assert!(df < du && dd < du);
    }
}

/// The fused part is a separate dispatch of the pressure solve's hierarchy: its dispatches do not
/// depend on how many levels the CG iteration cycles through (one dispatch per visit), so the W
/// cycle of a deep hierarchy costs little more than a V cycle.
#[test]
fn the_w_cycle_of_the_fused_part_is_one_dispatch_a_visit() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    // 22^3 = 10648 cells: the finest levels above the limit, the rest fused
    let m = mesh([22; 3], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 1.0, true);
    let count = |cycle: Cycle, fuse: Fuse| {
        let s = AmgSettings { cycle, max_coarse: 40, ..AmgSettings::default() };
        host_amg(&ctx, &m, &a, p, fuse, &s).2
    };
    let (v_unfused, w_unfused) = (count(Cycle::V, UNFUSED), count(Cycle::W, UNFUSED));
    let (v_fused, w_fused) = (count(Cycle::V, fused(2048)), count(Cycle::W, fused(2048)));
    println!("dispatches an iteration: V {v_unfused} -> {v_fused}, W {w_unfused} -> {w_fused}");
    assert!(v_fused * 3 < v_unfused * 2 && w_fused * 2 < w_unfused, "V {v_unfused} -> {v_fused}, W {w_unfused} -> {w_fused}");
}

/// Force an unfused hierarchy to exercise both directions of the small-colour
/// sweep. Every colour on the fine mesh has fewer than 256 rows.
#[test]
fn dispatch_options_group_colours_in_both_directions() {
    let Some(ctx) = device() else { return };
    let m = mesh([6, 6, 6], [1.0; 3], CellShape::Hex, 0.0);
    let a = poisson(&m);
    for p in precisions(&ctx) {
        for cycle in [Cycle::V, Cycle::W, Cycle::F] {
            let st = AmgSettings { cycle, max_coarse: 16, pre_sweeps: 2, post_sweeps: 2, ..Default::default() };
            let run = |group| {
                let mut d = dev_for(&ctx, &m, p);
                d.set_dispatch_options(false, group).unwrap();
                d.set_fuse(fused(0));
                let mat = d.matrix().unwrap();
                mat.upload(&a).unwrap();
                let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
                let info = d.solve(&mat, &x, DeviceMethod::PcgAmg(st), &controls(p)).unwrap();
                assert!(info.converged, "{cycle:?} {p:?} {info:?}");
                assert!(d.set_dispatch_options(false, !group).is_err());
                (x.download().unwrap(), info, d.work.as_ref().unwrap().damg_dispatches())
            };
            let (a, ia, da) = run(false);
            let (b, ib, db) = run(true);
            println!("grouped {cycle:?} {p:?}: {da} -> {db} calls per iteration");
            assert!(db < da);
            assert_eq!(ia.iterations, ib.iterations);
            assert_eq!(ia.final_residual.to_bits(), ib.final_residual.to_bits());
            assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()));
        }
    }
}

#[test]
fn dispatch_options_trim_guarded_iterations() {
    let Some(ctx) = device() else { return };
    let m = mesh([12, 11, 10], [1.0; 3], CellShape::Hex, 0.0);
    let a = poisson(&m);
    for p in precisions(&ctx) {
        let run = |trim: bool, method: DeviceMethod, limit: usize, known_zero: bool| {
            let mut d = dev_for(&ctx, &m, p);
            d.set_dispatch_options(trim, false).unwrap();
            let mat = d.matrix().unwrap();
            mat.upload(&a).unwrap();
            let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
            let mut c = Controls { tolerance: if known_zero { 2.0 } else { 0.0 }, rel_tol: 0.0, max_iter: limit };
            if method.is_amg() {
                // The first block should drop from 19 to 17 without changing the stop.
                d.expect_iterations(&x, 16);
                c.tolerance = 0.5;
            }
            if known_zero {
                let init = d.solve(&mat, &x, method, &c).unwrap();
                assert_eq!(init.iterations, 0);
            }
            let before = gpu::stats();
            let info = d.solve(&mat, &x, method, &c).unwrap();
            let cost = gpu::stats().since(before);
            (x.download().unwrap(), info, cost.dispatches)
        };
        for (method, limit, known_zero) in [
            (DeviceMethod::PcgAmg(AmgSettings { cycle: Cycle::V, max_coarse: 40, ..Default::default() }), 100, false),
            (DeviceMethod::BiCgStab, 100, true),
            (DeviceMethod::Pcg, 13, false),
            (DeviceMethod::Pcg, 0, false),
        ] {
            let (a, ia, da) = run(false, method, limit, known_zero);
            let (b, ib, db) = run(true, method, limit, known_zero);
            println!("short blocks {method:?} {p:?} limit={limit}: {da} -> {db} calls");
            assert!(db < da);
            if method.is_amg() {
                assert!(ia.converged && ia.iterations > 0 && ia.iterations < 17);
            } else {
                assert_eq!(ia.iterations, if known_zero { 0 } else { limit });
            }
            assert_eq!(ia.iterations, ib.iterations);
            assert_eq!(ia.final_residual.to_bits(), ib.final_residual.to_bits());
            assert_eq!(a, b);
        }
    }
}

// ---- the counters ---------------------------------------------------------------------------------

/// A solve whose first block of iterations is enough is one submission and one wait, with nothing
/// written from the host (the prediction of the first block comes from the solve before).
#[test]
fn a_solve_is_one_submission_and_one_wait_when_the_first_block_is_enough() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([12, 11, 10], [1.0; 3], CellShape::Hex, 0.0);
    let a = poisson(&m);
    let c = Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 300 };
    for method in [DeviceMethod::Pcg, DeviceMethod::BiCgStab] {
        let mut d = dev_for(&ctx, &m, p);
        let mat = d.matrix().unwrap();
        mat.upload(&a).unwrap();
        let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
        // the first solve has no history: it may need more than one block
        let i1 = d.solve(&mat, &x, method, &c).unwrap();
        // start again from zero: the same solve, predicted
        x.upload(&vec![0.0; m.n_cells()]).unwrap();
        let before = gpu::stats();
        let i2 = d.solve(&mat, &x, method, &c).unwrap();
        let used = gpu::stats().since(before);
        println!("{method:?}: {} iterations the first time, {} the second; {used}", i1.iterations, i2.iterations);
        assert_eq!(i1.iterations, i2.iterations);
        assert_eq!((used.submits, used.readbacks), (1, 1), "{method:?}: {used}");
        assert_eq!(used.writes, 0, "{method:?}: {used}");
    }
}

/// The set-up of an AMG solve on the device needs the host once (the coarsest matrix is inverted
/// there): two submissions and two waits when the first block is enough, one write (the inverse).
#[test]
fn an_amg_solve_on_the_device_is_two_submissions_and_two_waits() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([14, 14, 14], [1.0; 3], CellShape::Hex, 0.0);
    let a = pressure_jump(&m, 10.0, true);
    let c = controls(p);
    let s = AmgSettings { cycle: Cycle::V, max_coarse: 40, ..AmgSettings::default() };
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
    let i1 = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    // a second solve of the same matrix from zero: the structure is there, the first block predicted
    x.upload(&vec![0.0; m.n_cells()]).unwrap();
    let before = gpu::stats();
    let i2 = d.solve(&mat, &x, DeviceMethod::PcgAmg(s), &c).unwrap();
    let used = gpu::stats().since(before);
    println!("AMG: {} and {} iterations; {used}", i1.iterations, i2.iterations);
    assert_eq!(i1.iterations, i2.iterations);
    assert_eq!((used.submits, used.readbacks), (2, 2), "{used}");
    assert_eq!(used.writes, 0, "the same coarse inverse should still be on the device: {used}");
}

/// A new right-hand side needs no inverse upload. A change to a diagonal
/// changes the inverse even when the aggregation and sparsity do not change.
#[test]
fn device_amg_reuses_only_the_matching_inverse() {
    let Some(ctx) = device() else { return };
    let m = mesh([10, 9, 8], [1.0; 3], CellShape::Hex, 0.0);
    let zero = vec![0.0; m.n_cells()];
    let s = AmgSettings { cycle: Cycle::V, max_coarse: 40, ..AmgSettings::default() };
    for p in precisions(&ctx) {
        let c = controls(p);
        let mut methods = vec![DeviceMethod::PcgAmg(s)];
        if p == Precision::F64 {
            methods.push(DeviceMethod::PcgAmgMixed(s));
        }
        for method in methods {
            let mut d = dev_for(&ctx, &m, p);
            let mat = d.matrix().unwrap();
            let x = upload_cells(&d, &zero);
            let mut a = poisson(&m);
            mat.upload(&a).unwrap();
            assert!(d.solve(&mat, &x, method, &c).unwrap().converged);
            for (change_diagonal, writes) in [(false, 0), (true, 1), (false, 0)] {
                a.source[1] += 0.25;
                if change_diagonal {
                    a.diag[0] *= 2.0;
                }
                mat.upload(&a).unwrap();
                x.upload(&zero).unwrap();
                let before = gpu::stats();
                let info = d.solve(&mat, &x, method, &c).unwrap();
                let used = gpu::stats().since(before);
                assert_eq!(used.writes, writes, "{method:?} {p:?}: {used}");
                let mut fresh = dev_for(&ctx, &m, p);
                let y = upload_cells(&fresh, &zero);
                let reference = fresh.solve(&mat, &y, method, &c).unwrap();
                assert!(info.converged && reference.converged);
                assert_eq!(info.iterations, reference.iterations);
                assert_eq!(x.download().unwrap(), y.download().unwrap());
            }
        }
    }
}

/// Solves that do not depend on each other, with the assembly before and the work after them:
/// one submission and one wait for all of them, and the same answers as one at a time.
#[test]
fn a_batch_of_solves_with_plans_around_it_is_one_submission_and_one_wait() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([10, 9, 8], [1.0; 3], CellShape::Hex, 0.0);
    let n = m.n_cells();
    let c = Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 300 };
    let a = convection_diffusion(&m);
    let mut d = dev_for(&ctx, &m, p);
    let mats: Vec<_> = (0..3).map(|_| d.matrix().unwrap()).collect();
    for (k, mat) in mats.iter().enumerate() {
        let mut ak = a.clone();
        for s in ak.source.iter_mut() {
            *s *= 1.0 + k as f64;
        }
        mat.upload(&ak).unwrap();
    }
    let xs: Vec<GpuArray> = (0..3).map(|_| upload_cells(&d, &vec![0.0; n])).collect();
    // one at a time
    let singles: Vec<_> = (0..3).map(|k| d.solve(&mats[k], &xs[k], DeviceMethod::BiCgStab, &c).unwrap()).collect();
    let alone: Vec<Vec<f64>> = xs.iter().map(|x| x.download().unwrap()).collect();
    // as a batch, with a plan after them that copies the first solution into `copy`
    let copy = d.cell_scalar("copy").unwrap();
    let mut after = Plan::new();
    d.copy(&mut after, &xs[0], &copy).unwrap();
    let stage = copy.staging();
    for x in &xs {
        x.upload(&vec![0.0; n]).unwrap();
    }
    let jobs: Vec<SolveJob> = (0..3).map(|k| SolveJob { a: &mats[k], x: &xs[k], method: DeviceMethod::BiCgStab, c }).collect();
    let around = SolveAround { before: None, after: Some(&after), read: &[(&copy, &stage)] };
    let before = gpu::stats();
    let (infos, read) = d.solve_with(&jobs, &around).unwrap();
    let used = gpu::stats().since(before);
    println!("batch of 3: iterations {:?} (alone {:?}); {used}", infos.iter().map(|i| i.iterations).collect::<Vec<_>>(), singles.iter().map(|i| i.iterations).collect::<Vec<_>>());
    for k in 0..3 {
        assert_eq!(infos[k].iterations, singles[k].iterations, "solve {k}");
        let xk = xs[k].download().unwrap();
        assert!(xk.iter().zip(&alone[k]).all(|(a, b)| a.to_bits() == b.to_bits()), "solve {k}: {:e}", rel_diff(&xk, &alone[k]));
    }
    // what the plan after them copied is the first solution, as read with the scalars
    assert!(read[0].iter().zip(&alone[0]).all(|(a, b)| a.to_bits() == b.to_bits()));
    // each solve had a prediction from the one before (the same iterations), so all of them fit the
    // first blocks: a single submission and wait
    assert_eq!((used.submits, used.readbacks), (1, 1), "{used}");
}

/// The first block of a solve can be too short: the host then sends another block and waits again,
/// and the answer is the same as with a block that was long enough.
#[test]
fn a_prediction_that_is_too_short_costs_a_wait_not_a_different_answer() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let m = mesh([12, 11, 10], [1.0; 3], CellShape::Hex, 0.0);
    let a = poisson(&m);
    let c = Controls { tolerance: 1e-6, rel_tol: 0.0, max_iter: 300 };
    let mut d = dev_for(&ctx, &m, p);
    let mat = d.matrix().unwrap();
    mat.upload(&a).unwrap();
    let x = upload_cells(&d, &vec![0.0; m.n_cells()]);
    let full = d.solve(&mat, &x, DeviceMethod::Pcg, &c).unwrap();
    let want = x.download().unwrap();
    // a loose solve in between teaches the prediction a short count, a few iterations for a first
    // block that is shorter than the solve to the tolerance needs
    let easy = Controls { tolerance: 1e-1, rel_tol: 0.0, max_iter: 300 };
    x.upload(&vec![0.0; m.n_cells()]).unwrap();
    let short = d.solve(&mat, &x, DeviceMethod::Pcg, &easy).unwrap();
    assert!(short.iterations > 0 && short.iterations + 3 < full.iterations, "{short:?} {full:?}");
    x.upload(&vec![0.0; m.n_cells()]).unwrap();
    let before = gpu::stats();
    let again = d.solve(&mat, &x, DeviceMethod::Pcg, &c).unwrap();
    let used = gpu::stats().since(before);
    println!("{} iterations, {used}", again.iterations);
    assert_eq!(again.iterations, full.iterations);
    assert!(x.download().unwrap().iter().zip(&want).all(|(a, b)| a.to_bits() == b.to_bits()));
    assert!(used.submits >= 2 && used.submits == used.readbacks, "{used}");
}

// ---- the default cycle -------------------------------------------------------------------------

/// The GPU path starts from the V cycle and a coarsest level of 128 unknowns, the CPU's default is
/// untouched, and settings the program sets are the ones that count.
#[test]
fn the_gpu_default_is_the_v_cycle_and_the_cpus_is_not_changed() {
    let g = AmgSettings::gpu();
    assert_eq!((g.cycle, g.max_coarse), (Cycle::V, 128));
    assert_eq!((AmgSettings::default().cycle, AmgSettings::default().max_coarse), (Cycle::W, 500));
    assert_eq!(GpuSimpleOptions::default().pressure, DeviceMethod::PcgAmg(g));
    // (a test runs on a thread of its own: the settings of this thread are not set until here)
    assert_eq!(Preconditioner::amg(), Preconditioner::Amg(g));
    assert_eq!(Preconditioner::auto(1_000_000), Preconditioner::Amg(g));
    assert_eq!(Preconditioner::auto(1000), Preconditioner::Jacobi);
    let w = AmgSettings { cycle: Cycle::W, ..AmgSettings::default() };
    solve::set_amg_settings(w);
    assert_eq!(Preconditioner::amg(), Preconditioner::Amg(w));
    assert_eq!(Preconditioner::auto(1_000_000), Preconditioner::Amg(w));
}

/// The V cycle needs more iterations than the W cycle and fewer dispatches in all (an iteration's
/// dispatches times the iterations is what a device pays for) as soon as the hierarchy has levels
/// above the fused part to visit twice; on a matrix of a few thousand rows the whole of the W cycle
/// below the finest level is one fused dispatch and W costs the same per iteration as V (and wins on
/// iterations, which is no reason to pick it for a mesh that a device has no use for). Matrices built
/// on the host, solved through the host path; W and F stay selectable.
#[test]
fn the_v_cycle_costs_fewer_dispatches_than_w_and_does_not_hurt_convergence() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let cases: Vec<(String, FvMesh, LduMatrix)> = vec![
        {
            let m = mesh([30, 30, 24], [1.0; 3], CellShape::Hex, 0.0);
            let a = pressure_jump(&m, 1.0, true);
            ("30x30x24 hex".into(), m, a)
        },
        {
            let m = mesh([28, 28, 28], [4.0, 4.0, 1.0], CellShape::Hex, 0.0);
            let a = pressure_jump(&m, 1000.0, true);
            ("flat cells 28^3, jump 1000".into(), m, a)
        },
        {
            let m = mesh([14, 13, 12], [1.0; 3], CellShape::Hex, 0.2);
            let a = pressure_jump(&m, 10.0, true);
            ("skewed hex 14x13x12, jump 10".into(), m, a)
        },
    ];
    let mut deep = 0;
    for (name, m, a) in cases {
        let run = |s: AmgSettings| {
            let (x, info, per_iteration) = host_amg(&ctx, &m, &a, p, Fuse::default(), &s);
            assert!(info.converged, "{name} {s:?}: {info:?}");
            (x, info.iterations, per_iteration)
        };
        let (xw, iw, dw) = run(AmgSettings { max_coarse: 500, ..AmgSettings::default() });
        let (xv, iv, dv) = run(AmgSettings::gpu());
        let (xf, i_f, df) = run(AmgSettings { cycle: Cycle::F, ..AmgSettings::default() });
        println!(
            "{name}: W {iw} iterations of {dw} dispatches = {}; V (gpu default) {iv} of {dv} = {}; F {i_f} of {df} = {}",
            iw * dw,
            iv * dv,
            i_f * df
        );
        // the answers agree to the solves' tolerance
        assert!(rel_diff(&xv, &xw) < 10.0 * tol(p) && rel_diff(&xf, &xw) < 10.0 * tol(p), "{name}");
        // V takes more iterations, but not many more
        assert!(iv <= 3 * iw, "{name}: V {iv} iterations against W {iw}");
        if dw > dv {
            deep += 1;
            assert!(iv * dv < iw * dw, "{name}: V {} dispatches against W {}", iv * dv, iw * dw);
        } else {
            assert!(iv * dv <= 2 * iw * dw, "{name}: V {} dispatches against W {}", iv * dv, iw * dw);
        }
    }
    assert!(deep >= 2, "the premise: hierarchies with levels above the fused part");
}
