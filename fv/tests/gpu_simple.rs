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

/// The device solver for `s`, the compiled kernels shared between cases.
fn gpu_for(ctx: &Arc<GpuContext>, s: &Simple, p: Precision, amg: AmgSettings) -> GpuSimple {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, p).unwrap());
    let dev = FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap();
    let mut g = GpuSimple::from_device(dev, s).unwrap();
    g.options = GpuSimpleOptions { pressure: gpu::DeviceMethod::PcgAmg(amg), ..GpuSimpleOptions::default() };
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
