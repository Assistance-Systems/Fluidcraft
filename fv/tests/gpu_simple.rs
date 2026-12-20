//! The SIMPLEC iteration on the device (`GpuSimple`) against the CPU's (`Simple::iterate`): the
//! same start, the same linear-solver tolerances, the residual histories and fields compared
//! iteration by iteration (64-bit numbers: 1e-8; 32-bit: 1e-3), converged to the same steady
//! state, and the cases the device refuses. Skipped (with a message) where there is no adapter; on a
//! machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_simple`.
//!
//! The linear solvers differ (the CPU's DILU-BiCGStab and AMG-PCG, the device's Jacobi-BiCGStab and
//! AMG-PCG), so the comparison asks both to take every solve to the same tight tolerance: the
//! answers of a solve then agree to a few times that tolerance, and so do the iterations that follow.
#![cfg(feature = "gpu")]

use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, SymSolver};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{hex_faces, BlockMesh, CellShape};
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

fn device() -> Option<Arc<GpuContext>> {
    match gpu::context() {
        Ok(c) => {
            if std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_some() {
                let adapter = c.adapter_name.to_lowercase();
                assert!(!["cpu", "lavapipe", "llvmpipe", "swiftshader"].iter().any(|x| adapter.contains(*x)), "hardware required: {adapter}");
            }
            println!("GPU: {} (f64 {})", c.adapter_name, c.f64);
            Some(c)
        }
        Err(e) => {
            assert!(std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_none(), "requested GPU checks need a wgpu adapter ({e})");
            println!("skipped: no GPU adapter ({e}); try WGPU_BACKEND=vulkan with a software device such as lavapipe");
            None
        }
    }
}

fn precisions(c: &GpuContext) -> Vec<Precision> {
    if c.f64 && MIXED.with(|m| m.get()) {
        // the mixed-precision pressure solve is a 64-bit workspace's (a 32-bit one has a 32-bit cycle already)
        vec![Precision::F64]
    } else if c.f64 {
        vec![Precision::F64, Precision::F32]
    } else {
        println!("no SHADER_F64 on this device: only f32 is tested");
        vec![Precision::F32]
    }
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

thread_local! {
    /// Whether the pressure solves of this test are the mixed-precision ones ([`mixed`]): the 64-bit tolerances unchanged.
    static MIXED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run a test of this file with the mixed-precision pressure solve (`DeviceMethod::PcgAmgMixed`: the 32-bit multigrid cycle in the
/// 64-bit CG) in 64-bit numbers: the comparisons with the CPU, with the same tolerances.
fn mixed(test: fn()) {
    MIXED.with(|m| m.set(true));
    test();
}

/// The device solver for `s`, the compiled kernels shared between cases.
fn gpu_for(ctx: &Arc<GpuContext>, s: &Simple, p: Precision, amg: AmgSettings) -> GpuSimple {
    gpu_for_grid(ctx, s, p, amg, None)
}

/// [`gpu_for`] with at most `max_groups` workgroups along one dimension of a dispatch (grids of
/// workgroups, as a mesh of millions of cells needs on a device with a small limit).
fn gpu_for_grid(ctx: &Arc<GpuContext>, s: &Simple, p: Precision, amg: AmgSettings, max_groups: Option<u32>) -> GpuSimple {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, p).unwrap());
    let mut dev = FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap();
    if let Some(m) = max_groups {
        dev.max_groups = m;
    }
    let mut g = GpuSimple::from_device(dev, s).unwrap();
    let pressure = if MIXED.with(|m| m.get()) { gpu::DeviceMethod::PcgAmgMixed(amg) } else { gpu::DeviceMethod::PcgAmg(amg) };
    g.options = GpuSimpleOptions { pressure, ..GpuSimpleOptions::default() };
    g
}

fn amg() -> AmgSettings {
    AmgSettings { max_coarse: 40, ..AmgSettings::default() }
}

/// The linear solves of both solvers taken to the same tolerance.
fn tight(s: &mut Simple, p: Precision) {
    let c = match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 3000 },
        Precision::F32 => Controls { tolerance: 2e-6, rel_tol: 0.0, max_iter: 3000 },
    };
    s.linear.momentum = c;
    s.linear.pressure = c;
}

fn cpu_iterate(s: &mut Simple) -> Residuals {
    let old = solve::amg_settings();
    solve::set_amg_settings(amg());
    let r = solve::with_sym_solver(SymSolver::Amg, || s.iterate());
    solve::set_amg_settings(old);
    r
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

/// The state of the device against the CPU's: velocity (all components against the largest of any
/// component: the cross-flow of a symmetric duct is round-off), pressure, flux (largest difference
/// over the largest value of the CPU's).
fn field_diff(s: &Simple, g: &GpuSimple) -> (f64, f64, f64) {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    (du, maxdiff(&g.pressure().unwrap(), &s.p.cells), maxdiff(&g.face_flux().unwrap(), &s.flux))
}

struct Tol {
    /// Residuals: relative to the CPU's, plus an absolute floor.
    res: f64,
    floor: f64,
    fields: f64,
}

fn tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { res: 1e-8, floor: 1e-11, fields: 1e-8 },
        Precision::F32 => Tol { res: 1e-3, floor: 5e-5, fields: 1e-3 },
    }
}

/// Run `n` iterations on the CPU and on the device from the same state; compare after each.
fn compare(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize) {
    compare_with(name, ctx, make, p, n, |_, _| {});
}

/// [`compare`] with `tweak` applied to both solvers before the first iteration.
fn compare_with(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize, tweak: impl Fn(&mut Simple, &mut GpuSimple)) {
    let mut s = make();
    tight(&mut s, p);
    let mut g = gpu_for(ctx, &s, p, amg());
    tweak(&mut s, &mut g);
    let t = tol(p);
    let (mut worst_res, mut worst_u, mut worst_p, mut worst_f) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut first, mut last) = (None, None);
    for it in 0..n {
        let rc = cpu_iterate(&mut s);
        let rg = g.iterate();
        first.get_or_insert(rc);
        last = Some(rc);
        let mut pairs = vec![(rc.u[0], rg.u[0]), (rc.u[1], rg.u[1]), (rc.p, rg.p), (rc.continuity, rg.continuity)];
        // (a flow with symmetric sides has no cross flow in 32-bit numbers but round-off, and its
        // residual is that round-off's: not compared)
        if s.dims == 3 && p == Precision::F64 {
            pairs.push((rc.u[2], rg.u[2]));
        }
        for (k, (c, d)) in pairs.iter().enumerate() {
            worst_res = worst_res.max((c - d).abs() / (c.abs() + t.floor / t.res));
            assert!(
                (c - d).abs() <= t.res * c.abs() + t.floor,
                "{name} {p:?} iteration {it}: residual {k} (u, v, p, continuity, w): CPU {c:e}, device {d:e} (all: {rc:?} / {rg:?})"
            );
        }
        let (du, dp, df) = field_diff(&s, &g);
        if std::env::var("GPU_SIMPLE_VERBOSE").is_ok() {
            println!("  {name} {p:?} iteration {it}: residuals CPU {:?} {:?} {:?}, device {:?} {:?} {:?}; fields u {du:.1e} p {dp:.1e} flux {df:.1e}", rc.u, rc.p, rc.continuity, rg.u, rg.p, rg.continuity);
        }
        worst_u = worst_u.max(du);
        worst_p = worst_p.max(dp);
        worst_f = worst_f.max(df);
        assert!(du < t.fields && dp < t.fields && df < t.fields, "{name} {p:?} iteration {it}: fields differ: u {du:e}, p {dp:e}, flux {df:e}");
    }
    let (first, last) = (first.unwrap(), last.unwrap());
    let info = g.last_iteration();
    println!(
        "{name} {p:?}: {n} iterations on {} cells, momentum residual {:.1e} -> {:.1e}, pressure {:.1e} -> {:.1e}; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {worst_u:.1e} p {worst_p:.1e} flux {worst_f:.1e}; last iteration: momentum {:?}, pressure {:?}",
        s.m.n_cells(),
        first.u[0],
        last.u[0],
        first.p,
        last.p,
        &info.momentum_iterations[..s.dims],
        &info.pressure_iterations[..info.pressure_solves]
    );
}

// ---- cases -----------------------------------------------------------------------------------------

fn cavity_2d(n: usize, nu: f64) -> Simple {
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.7, ..Default::default() }).unwrap()
}

fn cavity_3d(n: usize, nu: f64) -> Simple {
    let mesh = BlockMesh::new([n, n, n], [0.0; 3], [1.0; 3])
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .side(4, "walls", PatchKind::Wall)
        .side(5, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.7, ..Default::default() }).unwrap()
}

/// Plane channel with a parabolic inlet, walls and a pressure outlet, on cells of the given shape.
fn channel_2d(n: usize, shape: CellShape, distort: f64) -> Simple {
    let (l, h, um) = (2.0, 1.0, 1.0);
    let mesh = BlockMesh::new_2d(2 * n, n, [0.0, 0.0], [l, h], 0.1)
        .shape(shape)
        .distort(distort)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
    ];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.05, ..Default::default() }).unwrap()
}

#[test]
fn pressure_options_reuse_only_within_a_corrector_loop() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        assert!(std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_none(), "FP64 required");
        return;
    }
    for mixed in [false, true] {
        for pinned in [false, true] {
            let mut s = if pinned { cavity_2d(14, 0.01) } else { channel_2d(10, CellShape::Hex, 0.2) };
            tight(&mut s, Precision::F64);
            let mut refilled = gpu_for(&ctx, &s, Precision::F64, amg());
            let mut reused = gpu_for(&ctx, &s, Precision::F64, amg());
            let mut settings = AmgSettings::gpu();
            settings.fuse_convert = mixed;
            for g in [&mut refilled, &mut reused] {
                g.options.pressure = if mixed { gpu::DeviceMethod::PcgAmgMixed(settings) } else { gpu::DeviceMethod::PcgAmg(settings) };
            }
            reused.reuse_pressure_amg = true;
            let mut hits = 0;
            // The single-solve iteration between longer loops must start cold.
            for last in [2, 0, 1, 2] {
                for g in [&mut refilled, &mut reused] {
                    g.non_orth_correctors = last;
                    g.try_iterate().unwrap();
                    assert!(g.pressure_fallback.is_none(), "{:?}", g.pressure_fallback);
                    assert_eq!(g.last_iteration().pressure_solves, last + 1);
                }
                assert_eq!(refilled.pressure_reuses, 0);
                assert!(reused.pressure_reuses <= last);
                hits += reused.pressure_reuses;
                assert_eq!(refilled.last_iteration().pressure_iterations, reused.last_iteration().pressure_iterations);
                refilled.to_host(&mut s).unwrap();
                let (du, dp, df) = field_diff(&s, &reused);
                assert!(du < 1e-11 && dp < 1e-11 && df < 1e-11, "reuse changed U/p/flux: {du:e} {dp:e} {df:e}");
            }
            assert!(hits > 0, "no reuse: pinned={pinned} mixed={mixed}");
            // An already converged initial guess must not prime a reuse.
            reused.linear.pressure = Controls { tolerance: 1e10, rel_tol: 0.0, max_iter: 100 };
            reused.try_iterate().unwrap();
            assert_eq!(reused.last_iteration().pressure_iterations[0], 0);
            assert_eq!(reused.pressure_reuses, 0);
        }
    }
}

#[test]
fn pressure_options_smoothers_match_cpu() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        assert!(std::env::var_os("FC_CQR_REQUIRE_DEVICE").is_none(), "FP64 required");
        return;
    }
    // More than 2048 cells so the test exercises the unfused fine level.
    for mixed in [false, true] {
        let mut s = channel_2d(36, CellShape::Hex, 0.15);
        tight(&mut s, Precision::F64);
        let mut settings = AmgSettings::gpu();
        settings.smoother = solve::Smoother::chebyshev(1);
        settings.fuse_convert = mixed;
        let mut g = gpu_for(&ctx, &s, Precision::F64, settings);
        g.options.pressure = if mixed { gpu::DeviceMethod::PcgAmgMixed(settings) } else { gpu::DeviceMethod::PcgAmg(settings) };
        g.reuse_pressure_amg = true;
        for _ in 0..3 {
            cpu_iterate(&mut s);
            g.try_iterate().unwrap();
            assert!(g.pressure_fallback.is_none(), "{:?}", g.pressure_fallback);
            let (du, dp, df) = field_diff(&s, &g);
            let limit = tol(Precision::F64).fields;
            assert!(du < limit && dp < limit && df < limit, "mixed={mixed} CPU error U/p/flux: {du:e} {dp:e} {df:e}");
        }
    }
}

#[test]
fn cell_quality_remediation_matches_cpu() {
    let Some(ctx) = device() else { return };
    // A selected interior cell, its two rings and ordinary cells on one mesh.
    let make = || {
        let mut s = channel_2d(8, CellShape::Hex, 0.15);
        s.m.rough[4 * 16 + 8] = true;
        s.m.poor = true;
        s.cell_quality_remediation = true;
        let q = s.prepare_cell_quality().unwrap().unwrap();
        assert!(q.counts.iter().all(|&n| n != 0));
        s
    };
    for p in precisions(&ctx) {
        for force in [false, true] {
            compare_with("local momentum", &ctx, &make, p, 8, |s, g| {
                s.limit_convection = force;
                g.limit_convection = force;
            });
        }
        let mut s = make();
        let mut g = gpu_for(&ctx, &s, p, amg());
        // Compare one packed transfer with independent downloads, including the
        // unused 2D component, all boundary values and removal of stale history.
        g.try_iterate().unwrap();
        s.u[2].old = Some(vec![123.0; s.m.n_cells()]);
        s.p.old_old = Some(vec![456.0; s.m.n_cells()]);
        let before = gpu::stats();
        g.to_host(&mut s).unwrap();
        let cost = gpu::stats().since(before);
        assert_eq!((cost.submits, cost.readbacks), (1, 1), "{p:?}: {cost}");
        for (src, dst) in g.u.iter().zip(&s.u).chain([(&g.p, &s.p)]) {
            assert_eq!(dst.cells, src.cells.download().unwrap());
            assert_eq!(dst.boundary, src.boundary.download().unwrap());
            assert_eq!(dst.bcs, src.bcs);
            assert!(dst.old.is_none() && dst.old_old.is_none());
        }
        assert_eq!(s.flux, g.face_flux().unwrap());
        println!("channel {p:?} field transfer: {cost}");
        s.cell_quality_remediation = false;
        assert!(g.load(&s).is_err());
    }
}

/// A duct: a uniform inlet, a pressure outlet, walls above and below, symmetry planes at the
/// sides (3D).
fn duct_3d(n: usize) -> Simple {
    let mesh = BlockMesh::new([2 * n, n, n / 2], [0.0; 3], [2.0, 1.0, 0.5])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "sym", PatchKind::Symmetry)
        .side(5, "sym", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.05, ..Default::default() }).unwrap()
}

/// A laminar backward-facing step (Re 150 on the step height): a channel of height 1 ahead of the
/// step (x from -2 to 0), 2 behind it (to x = 8), a parabolic inlet, a pressure outlet; 6 cells per unit
/// length.
fn backstep() -> Simple {
    let h = 6usize; // cells per unit length
    let (x0, x1, nx0, nx1) = (-2.0, 8.0, 2 * h, 8 * h);
    let (ny_lo, ny_hi) = (h, h); // below y = 1 (behind the step only) and above it
    let nx = nx0 + nx1;
    let ny = ny_lo + ny_hi;
    let dx = 1.0 / h as f64;
    let xs: Vec<f64> = (0..=nx).map(|i| x0 + dx * i as f64).collect();
    let ys: Vec<f64> = (0..=ny).map(|j| dx * j as f64).collect();
    let exists = |i: usize, j: usize| i >= nx0 || j >= ny_lo;
    let mut id = vec![usize::MAX; (nx + 1) * (ny + 1)];
    let mut plane = vec![];
    for j in 0..=ny {
        for i in 0..=nx {
            if exists(i, j) {
                id[i + (nx + 1) * j] = plane.len();
                plane.push([xs[i], ys[j]]);
            }
        }
    }
    let np = plane.len();
    let span = 0.1;
    let mut pts = Vec::new();
    for z in [0.0, span] {
        pts.extend(plane.iter().map(|p| [p[0], p[1], z]));
    }
    let pid = |i: usize, j: usize, k: usize| id[i + (nx + 1) * j] + k * np;
    let mut cells = vec![];
    for j in 0..ny {
        for i in 0..nx {
            if i < nx0 && j < ny_lo {
                continue;
            }
            let c = [pid(i, j, 0), pid(i + 1, j, 0), pid(i + 1, j + 1, 0), pid(i, j + 1, 0), pid(i, j, 1), pid(i + 1, j, 1), pid(i + 1, j + 1, 1), pid(i, j + 1, 1)];
            cells.push(hex_faces(&c));
        }
    }
    let specs = [
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("walls", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    let tol = 1e-9;
    let mesh = build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        if all(&|q| q[2].abs() < tol) || all(&|q| (q[2] - span).abs() < tol) {
            3
        } else if all(&|q| (q[0] - x0).abs() < tol) {
            0
        } else if all(&|q| (q[0] - x1).abs() < tol) {
            1
        } else {
            2
        }
    })
    .unwrap();
    // inflow channel 1 < y < 2: a parabola of mean speed 1
    let bcs = [
        ("inlet", FlowBc::inlet(|x| [6.0 * (x[1] - 1.0) * (2.0 - x[1]), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
    ];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1.0 / 150.0, alpha_u: 0.7, ..Default::default() }).unwrap()
}

// ---- tests -----------------------------------------------------------------------------------------

#[test]
fn cavity_2d_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("cavity 2D 20x20", &ctx, &|| cavity_2d(20, 0.01), p, 25);
    }
}

#[test]
fn cavity_3d_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("cavity 3D 8^3", &ctx, &|| cavity_3d(8, 0.02), p, 20);
    }
}

#[test]
fn channels_with_inlet_profile_and_pressure_outlet_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (name, shape, dist) in [("channel hex", CellShape::Hex, 0.0), ("channel distorted hex", CellShape::Hex, 0.3), ("channel polyhedra", CellShape::Poly, 0.0), ("channel prisms", CellShape::Prism, 0.0)] {
            compare(name, &ctx, &|| channel_2d(8, shape, dist), p, 30);
        }
    }
}

#[test]
fn duct_with_symmetry_planes_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("duct 3D with symmetry", &ctx, &|| duct_3d(8), p, 20);
    }
}

#[test]
fn backward_facing_step_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("backward-facing step", &ctx, &backstep, p, 40);
    }
}

/// Both solvers iterated to a steady state with the CPU's default linear controls (their solves end
/// at a tenth of the residual, not at a tolerance): the steady states agree, which is all the
/// controls leave to compare.
fn steady(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, tol_res: f64, max_iter: usize, agree: f64) {
    let mut s = make();
    let mut g = gpu_for(ctx, &s, p, amg());
    let (ic, rc) = {
        let old = solve::amg_settings();
        solve::set_amg_settings(amg());
        let r = solve::with_sym_solver(SymSolver::Amg, || s.solve(tol_res, max_iter, |_, _| {}));
        solve::set_amg_settings(old);
        r
    };
    let (ig, rg) = g.solve(tol_res, max_iter, |_, _| {}).unwrap();
    assert!(ic < max_iter && ig < max_iter, "{name} {p:?}: no steady state in {max_iter} iterations (CPU {ic}: {rc:?}, device {ig}: {rg:?})");
    let (du, dp, df) = field_diff(&s, &g);
    println!("{name} {p:?}: steady to {tol_res:e} in {ic} iterations on the CPU, {ig} on the device; the states differ by u {du:.1e}, p {dp:.1e}, flux {df:.1e}");
    assert!(du < agree && dp < agree && df < agree, "{name} {p:?}: u {du:e}, p {dp:e}, flux {df:e}");
}

#[test]
fn the_steady_states_are_the_cpus() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        // (32-bit residuals of a component that tends to zero, the channel's cross flow, stay at
        // round-off of 1e-5: the 32-bit channel is taken to 1e-4)
        let (tol_res, agree) = if p == Precision::F64 { (1e-9, 1e-6) } else { (1e-5, 2e-3) };
        steady("cavity 2D 16x16", &ctx, &|| cavity_2d(16, 0.01), p, tol_res, 800, agree);
        let tol_res = if p == Precision::F64 { tol_res } else { 1e-4 };
        steady("channel 16", &ctx, &|| channel_2d(8, CellShape::Hex, 0.0), p, tol_res, 1500, agree);
    }
}

#[test]
fn the_backward_facing_step_reaches_the_cpus_steady_state() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    steady("backward-facing step", &ctx, &backstep, p, 1e-6, 3000, 1e-4);
}

#[test]
fn convection_schemes_limiter_and_correctors_are_the_cpus() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    use fluidcraft_fv::ops::Convection::*;
    for scheme in [Upwind, Central, LinearUpwind, BoundedCentral, LimitedLinear] {
        compare(&format!("distorted channel, {scheme:?}"), &ctx, &|| {
            let mut s = channel_2d(8, CellShape::Hex, 0.3);
            s.settings.convection = scheme;
            s
        }, p, 12);
    }
    // the Barth-Jespersen limiter on a good mesh, more correctors, pressure under-relaxation
    compare_with("limited convection, 2 correctors, alpha_p 0.8", &ctx, &|| cavity_2d(12, 0.01), p, 12, |s, g| {
        s.limit_convection = true;
        g.limit_convection = true;
        s.settings.non_orth_correctors = 2;
        g.non_orth_correctors = 2;
        s.settings.alpha_p = 0.8;
        g.set_relaxation(0.7, 0.8);
    });
    compare_with("no corrector", &ctx, &|| channel_2d(6, CellShape::Poly, 0.0), p, 12, |s, g| {
        s.settings.non_orth_correctors = 0;
        g.non_orth_correctors = 0;
    });
}

#[test]
fn the_pressure_can_be_solved_with_jacobi_cg() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    compare_with("cavity with Jacobi-CG pressure", &ctx, &|| cavity_2d(10, 0.01), p, 8, |_, g| {
        g.options.pressure = gpu::DeviceMethod::Pcg;
    });
}

#[test]
fn the_host_state_goes_to_the_device_and_back() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let mut s = channel_2d(6, CellShape::Hex, 0.2);
    tight(&mut s, p);
    // some iterations on the CPU, then the device takes over from the host's state
    for _ in 0..5 {
        cpu_iterate(&mut s);
    }
    let mut g = gpu_for(&ctx, &s, p, amg());
    g.load(&s).unwrap();
    for it in 0..4 {
        let (rc, rg) = (cpu_iterate(&mut s), g.iterate());
        assert!((rc.u[0] - rg.u[0]).abs() < 1e-8 * rc.u[0] + 1e-11 && (rc.p - rg.p).abs() < 1e-8 * rc.p + 1e-11, "iteration {it}: {rc:?} / {rg:?}");
    }
    let (du, dp, df) = field_diff(&s, &g);
    assert!(du < 1e-8 && dp < 1e-8 && df < 1e-8, "{du:e} {dp:e} {df:e}");
    // and back: the host continues from the device's state
    let mut s2 = channel_2d(6, CellShape::Hex, 0.2);
    tight(&mut s2, p);
    g.to_host(&mut s2).unwrap();
    let (rc, rg) = (cpu_iterate(&mut s2), g.iterate());
    assert!((rc.u[0] - rg.u[0]).abs() < 1e-8 * rc.u[0] + 1e-11 && (rc.p - rg.p).abs() < 1e-8 * rc.p + 1e-11, "{rc:?} / {rg:?}");
    let (du, dp, df) = field_diff(&s2, &g);
    assert!(du < 1e-8 && dp < 1e-8 && df < 1e-8, "after the round trip: {du:e} {dp:e} {df:e}");
}

#[test]
fn a_grid_of_workgroups_changes_nothing() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let mut s = cavity_3d(7, 0.02);
    let mut t = cavity_3d(7, 0.02);
    tight(&mut s, p);
    tight(&mut t, p);
    // 343 cells and 1000 faces: three workgroups of 256 for the faces, in a grid of one by four
    let mut flat = gpu_for(&ctx, &s, p, amg());
    let mut grid = gpu_for_grid(&ctx, &t, p, amg(), Some(1));
    for it in 0..6 {
        let (a, b) = (flat.iterate(), grid.iterate());
        assert!((a.continuity - b.continuity).abs() <= 1e-9 * a.continuity + 1e-15 && (a.p - b.p).abs() <= 1e-9 * a.p + 1e-13 && a.u == b.u, "iteration {it}: {a:?} / {b:?}");
    }
    let (u, v) = (flat.velocity().unwrap(), grid.velocity().unwrap());
    assert_eq!(u, v);
    assert_eq!(flat.pressure().unwrap(), grid.pressure().unwrap());
}

#[test]
fn the_phases_of_an_iteration_are_timed_on_request() {
    let Some(ctx) = device() else { return };
    let s = cavity_2d(10, 0.01);
    let mut g = gpu_for(&ctx, &s, Precision::F32, amg());
    g.profile = true;
    g.iterate();
    let t = g.phase_times();
    let sum = t.momentum_assembly + t.momentum_solve + t.coefficients + t.pressure_assembly + t.pressure_solve + t.correction;
    println!("phases of one iteration: {t:?}");
    assert!(sum > 0.0 && t.momentum_solve > 0.0 && t.pressure_solve > 0.0);
    assert_eq!(g.iterations(), 1);
}

// ---- what the device does not have ------------------------------------------------------------------

fn channel_with(outlet: FlowBc, walls: FlowBc, inlet: Option<FlowBc>) -> Simple {
    let mesh = BlockMesh::new_2d(12, 6, [0.0, 0.0], [2.0, 1.0], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("inlet", inlet.unwrap_or(FlowBc::inlet(|_| [1.0, 0.0, 0.0]))), ("outlet", outlet), ("walls", walls)];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.05, ..Default::default() }).unwrap()
}

#[test]
fn flow_conditions_the_device_does_not_have_are_refused_by_name() {
    // the conditions it has
    let ok = channel_with(FlowBc::Outlet(0.0), FlowBc::Wall([0.0, 0.0, 0.0]), None);
    assert!(ok.gpu_blockers().is_empty(), "{:?}", ok.gpu_blockers());
    let moving_lid = channel_with(FlowBc::Outlet(0.0), FlowBc::Wall([0.5, 0.0, 0.0]), None);
    assert!(moving_lid.gpu_blockers().is_empty());
    let overset = channel_with(FlowBc::Overset, FlowBc::Wall([0.0; 3]), None);
    assert!(overset.gpu_blockers().is_empty());
    let mut transient = channel_with(FlowBc::Outlet(0.0), FlowBc::Wall([0.0; 3]), None);
    transient.start_transient(0.1, fluidcraft_fv::ops::TimeScheme::Bdf2);
    assert!(transient.gpu_blockers().is_empty(), "{:?}", transient.gpu_blockers());

    let ctx = device();
    let cases: Vec<(&str, Simple)> = vec![
        ("MovingWall", channel_with(FlowBc::Outlet(0.0), FlowBc::MovingWall, None)),
        ("TotalPressure", channel_with(FlowBc::Outlet(0.0), FlowBc::Wall([0.0; 3]), Some(FlowBc::TotalPressure(1.0)))),
        ("Outflow", channel_with(FlowBc::Outflow(1.0), FlowBc::Wall([0.0; 3]), None)),
        // (transient runs are on the device, see tests/gpu_transient.rs; boundary values that follow time are not)
        ("follow time", {
            let mut s = channel_with(FlowBc::Outlet(0.0), FlowBc::Wall([0.0; 3]), None);
            s.start_transient(0.1, fluidcraft_fv::ops::TimeScheme::Euler);
            s.follow_time("inlet", |t, _| [1.0 + t, 0.0, 0.0]).unwrap();
            s
        }),
        // k-ω SST, Spalart–Allmaras and the realizable k-ε model are on the device (tests/gpu_sst.rs, gpu_sa.rs, gpu_ke.rs); the other models are not
        ("turbulence", {
            let mut s = channel_with(FlowBc::Outlet(0.0), FlowBc::Wall([0.0; 3]), None);
            s.enable_turbulence(fluidcraft_fv::turbulence::Model::KOmega, fluidcraft_fv::turbulence::WallTreatment::AllYPlus, fluidcraft_fv::turbulence::Inflow { k: 1e-3, omega: 10.0 }, &[]).unwrap();
            s
        }),
    ];
    for (what, s) in cases {
        let b = s.gpu_blockers();
        assert!(!b.is_empty() && b.iter().any(|m| m.to_lowercase().contains(&what.to_lowercase())), "{what}: {b:?}");
        if let Some(ctx) = &ctx {
            let e = GpuSimple::new(ctx, &s, Precision::F32).err().unwrap_or_else(|| panic!("{what}: the device took the case"));
            println!("{what}: {e}");
            assert!(e.to_lowercase().contains(&what.to_lowercase()) && e.contains("CPU"), "{what}: {e}");
        }
    }
}

// ---- the mixed-precision pressure solve (the 32-bit multigrid cycle in the 64-bit CG) ------------------
//
// The comparisons above again in 64-bit numbers, the same tolerances (residual histories 1e-8, fields 1e-8,
// linear solves taken to 1e-13): the pressure solve of every iteration is `DeviceMethod::PcgAmgMixed`.

#[test]
fn mixed_cavity_2d_iterates_like_the_cpu() {
    mixed(cavity_2d_iterates_like_the_cpu);
}

#[test]
fn mixed_cavity_3d_iterates_like_the_cpu() {
    mixed(cavity_3d_iterates_like_the_cpu);
}

#[test]
fn mixed_channels_with_inlet_profile_and_pressure_outlet_iterate_like_the_cpu() {
    mixed(channels_with_inlet_profile_and_pressure_outlet_iterate_like_the_cpu);
}

#[test]
fn mixed_duct_with_symmetry_planes_iterates_like_the_cpu() {
    mixed(duct_with_symmetry_planes_iterates_like_the_cpu);
}

#[test]
fn mixed_backward_facing_step_iterates_like_the_cpu() {
    mixed(backward_facing_step_iterates_like_the_cpu);
}

#[test]
fn mixed_the_steady_states_are_the_cpus() {
    mixed(the_steady_states_are_the_cpus);
}

#[test]
fn mixed_the_backward_facing_step_reaches_the_cpus_steady_state() {
    mixed(the_backward_facing_step_reaches_the_cpus_steady_state);
}

#[test]
fn mixed_convection_schemes_limiter_and_correctors_are_the_cpus() {
    mixed(convection_schemes_limiter_and_correctors_are_the_cpus);
}

#[test]
fn mixed_the_host_state_goes_to_the_device_and_back() {
    mixed(the_host_state_goes_to_the_device_and_back);
}

/// The host's cost of an iteration does not grow with the 32-bit cycle: the same submissions and read-backs per iteration as the
/// 64-bit cycle's (within the few the extra pressure-solve iterations may need), the same pressure iterations within a few.
#[test]
fn mixed_host_cost_of_an_iteration() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        println!("needs 64-bit floats: skipped");
        return;
    }
    let p = Precision::F64;
    let n = 10u64;
    let mut rows = Vec::new();
    for mixed in [false, true] {
        MIXED.with(|m| m.set(mixed));
        let mut s = cavity_2d(20, 0.01);
        // the production controls: a solve ends at a tenth of its start residual
        s.linear.pressure = Controls { tolerance: 1e-9, rel_tol: 0.05, max_iter: 3000 };
        let mut g = gpu_for(&ctx, &s, p, amg());
        for _ in 0..5 {
            g.iterate();
        }
        let (mut submits, mut reads, mut dispatches) = (0u64, 0u64, 0u64);
        for _ in 0..n {
            let before = gpu::stats();
            g.iterate();
            let d = gpu::stats().since(before);
            submits += d.submits;
            reads += d.readbacks;
            dispatches += d.dispatches;
        }
        println!("cavity 20x20, {} cycle: {:.2} submissions, {:.2} read-backs and {:.0} dispatches per iteration", if mixed { "32-bit" } else { "64-bit" }, submits as f64 / n as f64, reads as f64 / n as f64, dispatches as f64 / n as f64);
        assert_eq!(submits, reads, "every submission is waited for once, and none else");
        rows.push((submits, reads));
    }
    MIXED.with(|m| m.set(false));
    assert!(rows[1].0 <= rows[0].0 + n, "{} submissions in {n} iterations against the 64-bit cycle's {}", rows[1].0, rows[0].0);
}
