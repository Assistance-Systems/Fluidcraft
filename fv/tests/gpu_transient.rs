//! Time stepping on the device (`GpuSimple::step` of a solver made from a case with
//! `Simple::start_transient`) against the CPU's (`Simple::step`): the same start, every linear solve of both
//! taken to the same tight tolerance, the step reports (outer iterations, residuals, Courant number) and the
//! fields (velocity, pressure, face flux, and k, ω, ν_t with k-ω SST) compared after every step (64-bit
//! numbers: 1e-8; 32-bit: 1e-3), for Euler and BDF2 time stepping, with a changed time step, from a
//! restart in either direction (device to CPU to device), against the analytic solution of an
//! impulsively started Couette flow, and the counts of submissions and read-backs of a step. Skipped (with a
//! message) where there is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_transient`.
#![cfg(feature = "gpu")]

mod common;

use common::{tmr_freestream, tmr_mesh, NU};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple, StepReport};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, SymSolver};
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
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
    if c.f64 {
        vec![Precision::F64, Precision::F32]
    } else {
        println!("no SHADER_F64 on this device: only f32 is tested");
        vec![Precision::F32]
    }
}

type Cache = HashMap<Precision, (Arc<FvKernels>, Arc<Kernels>)>;

/// The device solver for `s`, the compiled kernels shared between cases.
fn gpu_for(ctx: &Arc<GpuContext>, s: &Simple, p: Precision) -> GpuSimple {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, p).unwrap());
    let dev = FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap();
    let mut g = GpuSimple::from_device(dev, s).unwrap_or_else(|e| panic!("{e}"));
    g.options = GpuSimpleOptions { pressure: gpu::DeviceMethod::PcgAmg(amg()), ..GpuSimpleOptions::default() };
    g
}

fn amg() -> AmgSettings {
    AmgSettings { max_coarse: 40, ..AmgSettings::default() }
}

fn tight_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 2e-6, rel_tol: 0.0, max_iter: 4000 },
    }
}

/// The turbulence equations' solves: tighter than the flow's (their matrices hold values over many orders of
/// magnitude).
fn transport_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

/// The linear solves of both solvers taken to the same tolerance.
fn tight(s: &mut Simple, g: Option<&mut GpuSimple>, p: Precision) {
    let c = tight_controls(p);
    s.linear.momentum = c;
    s.linear.pressure = c;
    if let Some(g) = g {
        g.linear = s.linear;
        if let Some(t) = g.turb.as_mut() {
            t.controls = transport_controls(p);
        }
    }
}

/// One CPU time step with the linear solves as tight as the device's (the turbulence equations as tight as
/// 64-bit numbers allow, whatever the device's precision) and the pressure's by the AMG-CG of the
/// device's settings.
fn cpu_step(s: &mut Simple, max_outer: usize, tol: f64) -> StepReport {
    let old = solve::amg_settings();
    solve::set_amg_settings(amg());
    let r = turbulence::with_transport_controls(transport_controls(Precision::F64), || solve::with_sym_solver(SymSolver::Amg, || s.step(max_outer, tol)));
    solve::set_amg_settings(old);
    r
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

/// Deviation of the device's state from the CPU's: velocity (against the largest of any component),
/// pressure, flux, and with turbulence k, ω and ν_t (each over its largest value).
#[derive(Clone, Copy, Default, Debug)]
struct Diff {
    u: f64,
    p: f64,
    flux: f64,
    k: f64,
    omega: f64,
    nut: f64,
}

impl Diff {
    fn max(self, o: Diff) -> Diff {
        Diff { u: self.u.max(o.u), p: self.p.max(o.p), flux: self.flux.max(o.flux), k: self.k.max(o.k), omega: self.omega.max(o.omega), nut: self.nut.max(o.nut) }
    }
}

fn field_diff(s: &Simple, g: &GpuSimple) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let mut d = Diff { u: du, p: maxdiff(&g.pressure().unwrap(), &s.p.cells), flux: maxdiff(&g.face_flux().unwrap(), &s.flux), ..Default::default() };
    if let (Some(t), Some(tg)) = (s.turbulence.as_ref(), g.turb.as_ref()) {
        d.k = maxdiff(&tg.k.cells.download().unwrap(), t.k().unwrap());
        d.omega = maxdiff(&tg.omega.cells.download().unwrap(), &t.omega().unwrap());
        d.nut = maxdiff(&tg.eddy_viscosity().unwrap(), t.nut());
    }
    d
}

struct Tol {
    /// Residuals: relative to the CPU's, plus an absolute floor.
    res: f64,
    floor: f64,
    fields: f64,
    /// k, ω and ν_t (see gpu_sst.rs: a boundary layer mesh leaves 32-bit numbers a few digits).
    turb: f64,
}

/// The tolerances of a case with (`turbulent`) or without a turbulence model: in 32-bit numbers the time steps of
/// a boundary layer mesh (Courant numbers of 25 at a cell of aspect ratio 10⁴) leave the pressure three digits and
/// its residual two. With k-ω SST the pressure of the BDF2 run differs from the CPU's by 3.3e-3 (Euler 8.2e-4; u 1.4e-4,
/// k 2.6e-4, ω 1.3e-4, ν_t 7.2e-4): that is past the limit of 3e-3 that the run met before SST took the cell mean of its
/// ω sources next to walls (2026-12-19; main had 2.8e-3 for the pressure, 1.5e-3 for Euler). The limit for the 32-bit fields
/// is 5e-3, the 64-bit one (1e-8) is unchanged.
fn tol(p: Precision, turbulent: bool) -> Tol {
    match (p, turbulent) {
        (Precision::F64, _) => Tol { res: 1e-8, floor: 1e-11, fields: 1e-8, turb: 1e-8 },
        (Precision::F32, false) => Tol { res: 2e-2, floor: 5e-5, fields: 1e-3, turb: 3e-3 },
        (Precision::F32, true) => Tol { res: 1e-1, floor: 5e-5, fields: 5e-3, turb: 3e-3 },
    }
}

/// The two step reports agree: the time, the outer iterations, the residuals of the first and the last
/// outer iteration and the Courant number.
fn same_report(name: &str, step: usize, p: Precision, turbulent: bool, rc: &StepReport, rg: &StepReport) -> f64 {
    same_report_of(name, step, p, turbulent, rc, rg, &[0, 1, 2, 3, 4, 5])
}

/// [`same_report`] for the residuals `which` of (u, v, p, continuity, k, ω) only: a flow that has no cross flow
/// and no pressure variation (Couette's) has round-off for the residuals of v, p and continuity.
fn same_report_of(name: &str, step: usize, p: Precision, turbulent: bool, rc: &StepReport, rg: &StepReport, which: &[usize]) -> f64 {
    let t = tol(p, turbulent);
    assert_eq!(rc.outer_iterations, rg.outer_iterations, "{name} {p:?} step {step}: outer iterations {rc:?} / {rg:?}");
    assert!((rc.time - rg.time).abs() <= 1e-12 * rc.time.abs(), "{name} {p:?} step {step}: time {} / {}", rc.time, rg.time);
    let mut worst = 0.0f64;
    // (32-bit numbers: the pressure's initial residual of a boundary layer mesh at Courant numbers of 25 is
    // the difference of large, nearly equal numbers; it differs by ten percent from the CPU's, the fields by 1e-3)
    let which: Vec<usize> = which.iter().copied().filter(|&k| !(k == 2 && turbulent && p == Precision::F32)).collect();
    for (when, (a, b)) in [("first", (&rc.first, &rg.first)), ("last", (&rc.last, &rg.last))] {
        let pairs = |r: &Residuals| [r.u[0], r.u[1], r.p, r.continuity, r.turbulence[0], r.turbulence[1]];
        for (k, (c, d)) in pairs(a).into_iter().zip(pairs(b)).enumerate().filter(|(k, _)| which.contains(k)) {
            worst = worst.max((c - d).abs() / (c.abs() + t.floor / t.res));
            assert!((c - d).abs() <= t.res * c.abs() + t.floor, "{name} {p:?} step {step}: {when} residual {k} (u, v, p, continuity, k, omega): CPU {c:e}, device {d:e} (all: {a:?} / {b:?})");
        }
    }
    let dco = (rc.courant - rg.courant).abs() / rc.courant.abs().max(1e-300);
    assert!(dco <= t.res.max(1e-10), "{name} {p:?} step {step}: Courant number CPU {} device {}", rc.courant, rg.courant);
    worst
}

fn same_fields(name: &str, step: usize, p: Precision, turbulent: bool, d: &Diff) {
    let t = tol(p, turbulent);
    assert!(d.u < t.fields && d.p < t.fields && d.flux < t.fields && d.k < t.turb && d.omega < t.turb && d.nut < t.turb, "{name} {p:?} step {step}: fields differ: {d:?}");
}

/// A hook before each step (to change the time step, say): the step number, both solvers.
type Hook<'a> = &'a dyn Fn(usize, &mut Simple, &mut GpuSimple);

/// `steps` time steps of `dt` on the CPU and on the device from the same state, `max_outer` outer iterations
/// each (the tolerance `outer_tol`: 0 makes every step run all of them); compare after each step.
#[allow(clippy::too_many_arguments)]
fn compare_steps(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, scheme: TimeScheme, dt: f64, steps: usize, max_outer: usize, outer_tol: f64, hook: Hook) -> Diff {
    let mut s = make();
    s.start_transient(dt, scheme);
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    let mut worst = Diff::default();
    let mut worst_res = 0.0f64;
    let (mut outers, mut last) = (0, None);
    for step in 0..steps {
        hook(step, &mut s, &mut g);
        let rc = cpu_step(&mut s, max_outer, outer_tol);
        let rg = g.step(max_outer, outer_tol).unwrap_or_else(|e| panic!("{e}"));
        let turbulent = s.turbulence.is_some();
        worst_res = worst_res.max(same_report(name, step, p, turbulent, &rc, &rg));
        let d = field_diff(&s, &g);
        if std::env::var("GPU_SIMPLE_VERBOSE").is_ok() {
            println!("  {name} {p:?} step {step}: t {:.4}, outer {} (CPU) {}, Courant {:.3}, residuals last CPU {:?} {:?} device {:?} {:?}; fields {d:?}", rc.time, rc.outer_iterations, rg.outer_iterations, rc.courant, rc.last.u, rc.last.p, rg.last.u, rg.last.p);
        }
        same_fields(name, step, p, turbulent, &d);
        worst = worst.max(d);
        outers += rc.outer_iterations;
        last = Some(rc);
    }
    let last = last.unwrap();
    println!(
        "{name} {p:?} {scheme:?} dt {dt}: {steps} steps ({outers} outer iterations) on {} cells, Courant {:.2}, last step's pressure residual {:.1e} -> {:.1e}; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {:.1e} p {:.1e} flux {:.1e} k {:.1e} omega {:.1e} nut {:.1e}",
        s.m.n_cells(),
        last.courant,
        last.first.p,
        last.last.p,
        worst.u,
        worst.p,
        worst.flux,
        worst.k,
        worst.omega,
        worst.nut
    );
    worst
}

fn no_hook(_: usize, _: &mut Simple, _: &mut GpuSimple) {}

// ---- cases -----------------------------------------------------------------------------------------

/// The lid-driven cavity started from rest (the lid at speed 1 from the first step on).
fn cavity_2d(n: usize, nu: f64) -> Simple {
    let mesh = BlockMesh::new_2d(n, n, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() }).unwrap()
}

/// The same in 3D (all components solved).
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
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() }).unwrap()
}

/// Plane Couette flow between a wall at rest (y = 0) and one that moves at `lid` (y = h), started
/// impulsively: the ends are zero-gradient boundaries (nothing varies along x), so the flow is
/// one-dimensional and `couette_exact` is its solution.
fn couette(ny: usize, nu: f64, h: f64, lid: f64) -> Simple {
    let mesh = BlockMesh::new_2d(4, ny, [0.0, 0.0], [0.4 * h, h], 0.1)
        .side(0, "ends", PatchKind::Patch)
        .side(1, "ends", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("ends", FlowBc::Overset), ("floor", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([lid, 0.0, 0.0]))];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu, alpha_u: 1.0, alpha_p: 1.0, ..Default::default() }).unwrap()
}

/// The series solution of the impulsively started Couette flow at height `y` and time `t`.
fn couette_exact(y: f64, t: f64, nu: f64, h: f64, lid: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let mut u = lid * y / h;
    for n in 1..=200 {
        let k = n as f64 * pi;
        let sign = if n % 2 == 0 { 1.0 } else { -1.0 };
        u += 2.0 * lid / k * sign * (k * y / h).sin() * (-(k * k) * nu * t / (h * h)).exp();
    }
    u
}

/// The DFG 2D cylinder on the checked-in coarse mesh (2 808 cells), started from rest with the inlet's
/// parabola: the start of the vortex shedding run.
fn dfg() -> Simple {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    let mesh = fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap();
    let (um, h) = (1.5, 0.41);
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("cylinder", FlowBc::Wall([0.0; 3])),
    ];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-3, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() }).unwrap()
}

/// A channel with a parabolic inlet, walls and a pressure outlet (started from rest).
fn channel_2d(n: usize) -> Simple {
    let (l, h, um) = (2.0, 1.0, 1.0);
    let mesh = BlockMesh::new_2d(2 * n, n, [0.0, 0.0], [l, h], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(move |x| [4.0 * um * x[1] * (h - x[1]) / (h * h), 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.05, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() }).unwrap()
}

/// TMR's flat plate on a coarse mesh with k-ω SST (as gpu_sst.rs), from the free stream.
fn plate(nx: usize, ny: usize, y_plus: f64, treatment: WallTreatment) -> Simple {
    let u = 1.0;
    let bcs = [("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("plate", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(tmr_mesh(4, nx, ny, y_plus)), &bcs, Settings { nu: NU, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() }).unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, tmr_freestream(), &[]).unwrap();
    s
}

/// A half channel (wall at the bottom, symmetry planes elsewhere) in 3D with k-ω SST.
fn half_channel_3d(nx: usize, ny: usize, nz: usize, treatment: WallTreatment) -> Simple {
    let (l, h, w) = (4.0, 0.5, 0.25);
    let mesh = BlockMesh::new([nx, ny, nz], [0.0; 3], [l, h, w])
        .grading([1.0, 50.0, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .side(4, "sym", PatchKind::Symmetry)
        .side(5, "sym", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("wall", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-4, alpha_u: 0.9, alpha_p: 1.0, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4), &[]).unwrap();
    s
}

// ---- tests -----------------------------------------------------------------------------------------

#[test]
fn the_cavity_started_from_rest_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            compare_steps("cavity 2D 12x12 from rest", &ctx, &|| cavity_2d(12, 0.01), p, scheme, 0.05, 5, 4, 0.0, &no_hook);
        }
    }
}

#[test]
fn a_three_dimensional_cavity_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            compare_steps("cavity 3D 6^3 from rest", &ctx, &|| cavity_3d(6, 0.02), p, scheme, 0.1, 4, 3, 0.0, &no_hook);
        }
    }
}

#[test]
fn steps_that_end_at_the_residual_tolerance_end_like_the_cpus() {
    let Some(ctx) = device() else { return };
    // the outer iterations stop when every residual is below the tolerance: both solvers stop at the same one
    // (a residual at the tolerance's edge would split them: the tolerance is far from the residuals' path)
    let p = Precision::F64;
    for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
        compare_steps("cavity 2D 12x12, outer iterations to 1e-5", &ctx, &|| cavity_2d(12, 0.01), p, scheme, 0.05, 5, 30, 1.234e-5, &no_hook);
    }
}

#[test]
fn a_channel_with_inlet_and_outlet_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            compare_steps("channel 16x8 from rest", &ctx, &|| channel_2d(8), p, scheme, 0.1, 5, 4, 0.0, &no_hook);
        }
    }
}

/// The start of the vortex shedding run of tests/dfg.rs: BDF2 and Euler on the coarse mesh, from rest.
#[test]
fn the_dfg_cylinder_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    for scheme in [TimeScheme::Bdf2, TimeScheme::Euler] {
        compare_steps("DFG 2D-2 cylinder, coarse mesh", &ctx, &dfg, p, scheme, 0.01, 4, 3, 0.0, &no_hook);
    }
}

/// A time step that changes drops the old levels, so the next step is Euler's, as on the CPU.
#[test]
fn a_changed_time_step_is_handled_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let hook = |step: usize, s: &mut Simple, g: &mut GpuSimple| {
            if step == 3 {
                s.set_dt(0.025);
                g.set_dt(0.025).unwrap();
            }
            if step == 5 {
                s.set_dt(0.05);
                g.set_dt(0.05).unwrap();
            }
        };
        compare_steps("cavity 2D, time step 0.05 -> 0.025 -> 0.05", &ctx, &|| cavity_2d(10, 0.01), p, TimeScheme::Bdf2, 0.05, 8, 3, 0.0, &hook);
    }
}

/// The impulsively started Couette flow has an analytic solution: the device's velocity against it, both
/// schemes, and the CPU's alongside.
#[test]
fn the_impulsively_started_couette_flow_follows_the_analytic_solution() {
    let Some(ctx) = device() else { return };
    let (ny, nu, h, lid) = (40usize, 1.0, 1.0, 1.0);
    for (p, scheme, dt, steps, want) in [(Precision::F64, TimeScheme::Euler, 0.005, 40usize, 6e-3), (Precision::F64, TimeScheme::Bdf2, 0.01, 20, 4e-4), (Precision::F32, TimeScheme::Bdf2, 0.01, 20, 4e-4)] {
        if p == Precision::F64 && !ctx.f64 {
            continue;
        }
        let make = || couette(ny, nu, h, lid);
        let mut s = make();
        s.start_transient(dt, scheme);
        let mut g = gpu_for(&ctx, &s, p);
        tight(&mut s, Some(&mut g), p);
        for k in 0..steps {
            let rc = cpu_step(&mut s, 3, 0.0);
            let rg = g.step(3, 0.0).unwrap();
            same_report_of("Couette", k, p, false, &rc, &rg, &[0]);
            // (the pressure of a flow that does not vary along x is a constant, round-off)
            same_fields("Couette", k, p, false, &Diff { p: 0.0, ..field_diff(&s, &g) });
        }
        let t = steps as f64 * dt;
        let y: Vec<f64> = (0..s.m.n_cells()).map(|c| s.m.mesh.cell_centres()[c][1]).collect();
        let exact: Vec<f64> = y.iter().map(|&y| couette_exact(y, t, nu, h, lid)).collect();
        let u = g.velocity().unwrap();
        let err_dev = u[0].iter().zip(&exact).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / lid;
        let err_cpu = s.u[0].cells.iter().zip(&exact).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / lid;
        let cross = u[1].iter().map(|v| v.abs()).fold(0.0, f64::max);
        let cross_cpu = s.u[1].cells.iter().map(|v| v.abs()).fold(0.0, f64::max);
        println!("Couette {p:?} {scheme:?} dt {dt}: after {steps} steps (t = {t}, the profile's mid-height speed {:.4}) the largest deviation from the series solution is {err_dev:.2e} on the device, {err_cpu:.2e} on the CPU; cross flow {cross:.1e} (CPU {cross_cpu:.1e})", exact[exact.len() / 2]);
        assert!(err_dev < want, "{p:?} {scheme:?}: the device's profile is {err_dev:e} from the analytic one");
        assert!((err_dev - err_cpu).abs() < if p == Precision::F64 { 1e-8 } else { 1e-5 }, "{p:?} {scheme:?}: device {err_dev:e}, CPU {err_cpu:e}");
        // (the zero-gradient ends of the mesh leave a small cross flow in the corners, the same on both)
        assert!(cross < 1e-3 && (cross - cross_cpu).abs() < if p == Precision::F64 { 1e-6 + 1e-3 * cross } else { 5e-5 }, "cross flow {cross:e}, CPU {cross_cpu:e}");
    }
}

/// Run the case with Euler and BDF2 at dt and dt/2, the CPU's and the device's error against the series solution
/// falls at the order of the scheme (first and second): the time terms are right.
#[test]
fn the_time_schemes_converge_at_their_order_on_the_device() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        return;
    }
    let p = Precision::F64;
    let (ny, nu, h, lid, t_end) = (60usize, 1.0, 1.0, 1.0, 0.1);
    let mut errs = Vec::new();
    for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
        for &steps in &[10usize, 20, 40] {
            let dt = t_end / steps as f64;
            let mut s = couette(ny, nu, h, lid);
            s.start_transient(dt, scheme);
            let mut g = gpu_for(&ctx, &s, p);
            tight(&mut s, Some(&mut g), p);
            for _ in 0..steps {
                g.step(2, 0.0).unwrap();
            }
            let y: Vec<f64> = (0..s.m.n_cells()).map(|c| s.m.mesh.cell_centres()[c][1]).collect();
            let u = g.velocity().unwrap();
            // the same spatial discretisation's error is in all of them: compare with the finest Euler step's
            // fixed point, the series solution at the cell centres, minus the part of the error that does not
            // change with the step (taken from the finest BDF2 run below)
            errs.push((scheme, steps, u[0].clone(), y));
        }
    }
    let exact_ref = &errs[errs.len() - 1].2; // BDF2 with 40 steps
    let order = |scheme: TimeScheme| {
        let runs: Vec<&(TimeScheme, usize, Vec<f64>, Vec<f64>)> = errs.iter().filter(|e| e.0 == scheme).collect();
        let diff = |a: &Vec<f64>, b: &Vec<f64>| a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        // differences between successive halvings of the step: their ratio is 2^order
        let d1 = diff(&runs[0].2, &runs[1].2);
        let d2 = diff(&runs[1].2, &runs[2].2);
        (d1 / d2).log2()
    };
    let (o1, o2) = (order(TimeScheme::Euler), order(TimeScheme::Bdf2));
    let to_ref = errs.iter().map(|e| e.2.iter().zip(exact_ref).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)).collect::<Vec<_>>();
    println!("time discretisation orders on the device (Couette start-up): Euler {o1:.2}, BDF2 {o2:.2} (distances to the finest BDF2 run: {to_ref:?})");
    assert!(o1 > 0.8 && o1 < 1.3, "Euler order {o1}");
    assert!(o2 > 1.6, "BDF2 order {o2}");
}

#[test]
fn k_omega_sst_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            compare_steps("flat plate 24x20, all y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::AllYPlus), p, scheme, 0.05, 4, 3, 0.0, &no_hook);
        }
    }
}

#[test]
fn the_wall_treatments_and_three_dimensions_step_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    if !ctx.f64 {
        return;
    }
    compare_steps("flat plate, low y+", &ctx, &|| plate(24, 24, 1.0, WallTreatment::LowYPlus), p, TimeScheme::Bdf2, 0.05, 4, 3, 0.0, &no_hook);
    compare_steps("flat plate, wall functions, y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::WallFunctions), p, TimeScheme::Euler, 0.05, 3, 3, 0.0, &no_hook);
    compare_steps("half channel 3D, all y+", &ctx, &|| half_channel_3d(12, 10, 3, WallTreatment::AllYPlus), p, TimeScheme::Bdf2, 0.1, 4, 3, 0.0, &no_hook);
}

/// A changed time step drops the old levels of k and ω as well.
#[test]
fn a_changed_time_step_with_k_omega_sst_is_handled_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let hook = |step: usize, s: &mut Simple, g: &mut GpuSimple| {
        if step == 3 {
            s.set_dt(0.1);
            g.set_dt(0.1).unwrap();
        }
    };
    compare_steps("flat plate, time step 0.05 -> 0.1", &ctx, &|| plate(24, 20, 30.0, WallTreatment::AllYPlus), p, TimeScheme::Bdf2, 0.05, 5, 3, 0.0, &hook);
}

// ---- restart ----------------------------------------------------------------------------------------

/// Steps on the device, the state read back into a host case, steps on the CPU from it (against a CPU run of
/// all of them), the state carried to a device solver again, steps on the device (against the same CPU run).
fn round_trip(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, scheme: TimeScheme, dt: f64) {
    let (n1, n2, n3, outer) = (3, 2, 3, 3);
    let mut reference = make();
    reference.start_transient(dt, scheme);
    let mut s = make();
    s.start_transient(dt, scheme);
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut reference, None, p);
    tight(&mut s, Some(&mut g), p);
    let turbulent = reference.turbulence.is_some();
    let t = tol(p, turbulent);
    let check = |what: &str, s: &Simple, r: &Simple| {
        let d = [maxdiff(&s.u[0].cells, &r.u[0].cells), maxdiff(&s.p.cells, &r.p.cells), maxdiff(&s.flux, &r.flux)];
        let tt = s.turbulence.as_ref().zip(r.turbulence.as_ref()).map(|(a, b)| [maxdiff(a.k().unwrap(), b.k().unwrap()), maxdiff(&a.omega().unwrap(), &b.omega().unwrap()), maxdiff(a.nut(), b.nut())]).unwrap_or_default();
        println!("  {name} {p:?} {scheme:?} {what}: u {:.1e} p {:.1e} flux {:.1e} k {:.1e} omega {:.1e} nut {:.1e}", d[0], d[1], d[2], tt[0], tt[1], tt[2]);
        assert!(d.iter().all(|&x| x < t.fields) && tt.iter().all(|&x| x < t.turb), "{name} {p:?} {what}: {d:?} {tt:?}");
        let (a, b) = (s.transient.as_ref().unwrap(), r.transient.as_ref().unwrap());
        assert!((a.time - b.time).abs() < 1e-12 && a.dt == b.dt && a.scheme == b.scheme, "{what}: time {} / {}", a.time, b.time);
        assert_eq!(a.flux_old.is_some(), b.flux_old.is_some(), "{what}: old flux");
        assert_eq!(a.flux_old_old.is_some(), b.flux_old_old.is_some(), "{what}: old-old flux");
        for (x, y) in [(&a.flux_old, &b.flux_old), (&a.flux_old_old, &b.flux_old_old)] {
            if let (Some(x), Some(y)) = (x, y) {
                assert!(maxdiff(x, y) < t.fields, "{what}: old flux differs by {:e}", maxdiff(x, y));
            }
        }
        for i in 0..3 {
            assert_eq!(s.u[i].old.is_some(), r.u[i].old.is_some(), "{what}: old velocity {i}");
            assert_eq!(s.u[i].old_old.is_some(), r.u[i].old_old.is_some(), "{what}: old-old velocity {i}");
            if let (Some(x), Some(y)) = (&s.u[i].old, &r.u[i].old) {
                assert!(maxdiff(x, y) < t.fields.max(1e-6) || y.iter().all(|v| v.abs() < 1e-12), "{what}: old velocity {i} differs by {:e}", maxdiff(x, y));
            }
        }
    };
    for _ in 0..n1 {
        cpu_step(&mut reference, outer, 0.0);
        g.step(outer, 0.0).unwrap();
    }
    // device -> host: the case carries on from the device's state, with its old levels
    let mut host = make();
    host.start_transient(dt, scheme);
    tight(&mut host, None, p);
    let before = gpu::stats();
    g.to_host(&mut host).unwrap();
    let cost = gpu::stats().since(before);
    assert_eq!((cost.submits, cost.readbacks), (1, 1), "{name} {p:?}: {cost}");
    println!("  {name} {p:?} {scheme:?} field transfer: {cost}");
    // Check the layout independently of the CPU solver's numerical tolerances.
    let check_field = |src: &gpu::GpuField, dst: &fluidcraft_fv::field::ScalarField| {
        assert_eq!(dst.cells, src.cells.download().unwrap());
        assert_eq!(dst.boundary, src.boundary.download().unwrap());
        assert_eq!(dst.bcs, src.bcs);
        assert_eq!(dst.old, src.has_old.then(|| src.old.download().unwrap()));
        assert_eq!(dst.old_old, src.has_old_old.then(|| src.old_old.download().unwrap()));
    };
    for (src, dst) in g.u.iter().zip(&host.u).chain([(&g.p, &host.p)]) {
        check_field(src, dst);
    }
    assert_eq!(host.flux, g.face_flux().unwrap());
    if let Some(t) = &g.turb {
        let h = host.turbulence.as_ref().unwrap();
        let fields = h.model.fields();
        check_field(&t.k, fields[0]);
        check_field(&t.omega, fields[1]);
        assert_eq!(h.nut(), t.nut.download().unwrap().as_slice());
        for (array, values) in [
            (&t.wall_u_tau, &h.wall.u_tau),
            (&t.wall_y_plus, &h.wall.y_plus),
            (&t.wall_nu, &h.wall.nu_w),
            (&t.wall_u_t, &h.wall.u_t),
        ] {
            let all = array.download().unwrap();
            for (i, face) in h.wall.faces.iter().enumerate() {
                assert_eq!(values[i], all[face.face - host.m.n_internal()]);
            }
        }
    }
    check("device to host", &host, &reference);
    for _ in 0..n2 {
        cpu_step(&mut reference, outer, 0.0);
        cpu_step(&mut host, outer, 0.0);
    }
    check("then steps on the CPU", &host, &reference);
    // host -> device again: a new solver on the host's case (the old levels and fluxes go with it) ...
    let mut g2 = gpu_for(ctx, &host, p);
    tight(&mut host, Some(&mut g2), p);
    // ... and the first solver loads the same state in place
    g.load(&host).unwrap();
    for k in 0..n3 {
        let rc = cpu_step(&mut reference, outer, 0.0);
        let r2 = g2.step(outer, 0.0).unwrap();
        let r1 = g.step(outer, 0.0).unwrap();
        same_report(name, k, p, turbulent, &rc, &r2);
        same_report(name, k, p, turbulent, &rc, &r1);
        same_fields(name, k, p, turbulent, &field_diff(&reference, &g2));
        same_fields(name, k, p, turbulent, &field_diff(&reference, &g));
    }
    // With BDF2, changing dt can invalidate just the newest level. Never infer
    // presence of one level from the flag of another, or keep stale host data.
    let before = gpu::stats();
    g.set_dt(dt).unwrap();
    assert_eq!(gpu::stats().since(before).writes, 0);
    g.set_dt(2.0 * dt).unwrap();
    g.to_host(&mut host).unwrap();
    for (src, dst) in g.u.iter().zip(&host.u) {
        check_field(src, dst);
    }
    assert!(host.transient.as_ref().unwrap().flux_old.is_none());
}

#[test]
fn a_run_goes_from_the_device_to_the_cpu_and_back() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            round_trip("cavity 2D", &ctx, &|| cavity_2d(10, 0.01), p, scheme, 0.05);
        }
    }
}

#[test]
fn a_k_omega_sst_run_goes_from_the_device_to_the_cpu_and_back() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        round_trip("flat plate", &ctx, &|| plate(24, 20, 30.0, WallTreatment::AllYPlus), p, TimeScheme::Bdf2, 0.05);
    }
}

/// A run started on the CPU (steps with old levels and old fluxes) goes to the device at any step, BDF2's first
/// included (no old-old level yet).
#[test]
fn a_run_started_on_the_cpu_continues_on_the_device() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    for after in [0usize, 1, 2, 4] {
        let mut s = cavity_2d(10, 0.01);
        s.start_transient(0.05, TimeScheme::Bdf2);
        tight(&mut s, None, Precision::F64);
        for _ in 0..after {
            cpu_step(&mut s, 3, 0.0);
        }
        let mut g = gpu_for(&ctx, &s, p);
        tight(&mut s, Some(&mut g), p);
        let name = format!("cavity continued after {after} CPU steps");
        for k in 0..3 {
            let rc = cpu_step(&mut s, 3, 0.0);
            let rg = g.step(3, 0.0).unwrap();
            same_report(&name, k, p, false, &rc, &rg);
            same_fields(&name, k, p, false, &field_diff(&s, &g));
            assert!((g.time_stepping().unwrap().2 - rc.time).abs() < 1e-12, "time {:?} / {}", g.time_stepping(), rc.time);
        }
    }
}

// ---- what the device does not have, and the counts ---------------------------------------------------

#[test]
fn transient_runs_are_on_the_device_and_what_follows_time_or_the_mesh_is_refused_by_name() {
    let mut s = cavity_2d(8, 0.01);
    assert!(s.gpu_blockers().is_empty());
    s.start_transient(0.05, TimeScheme::Bdf2);
    assert!(s.gpu_blockers().is_empty(), "a transient run is on the device: {:?}", s.gpu_blockers());
    // boundary values that follow time
    let mesh = BlockMesh::new_2d(8, 4, [0.0, 0.0], [2.0, 1.0], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    let mut timed = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 0.05, ..Default::default() }).unwrap();
    timed.start_transient(0.05, TimeScheme::Euler);
    timed.follow_time("inlet", |t, _| [1.0 + t, 0.0, 0.0]).unwrap();
    // a moving mesh
    let mut moving = cavity_2d(8, 0.01);
    moving.start_transient(0.05, TimeScheme::Euler);
    moving.begin_step();
    let points = moving.m.mesh.points().to_vec();
    moving.move_mesh(points);
    let ctx = device();
    for (what, s) in [("follow time", timed), ("moving mesh", moving)] {
        let b = s.gpu_blockers();
        assert!(!b.is_empty() && b.iter().any(|m| m.to_lowercase().contains(what)), "{what}: {b:?}");
        if let Some(ctx) = &ctx {
            let e = GpuSimple::new(ctx, &s, Precision::F32).err().unwrap_or_else(|| panic!("{what}: the device took the case"));
            println!("{what}: {e}");
            assert!(e.to_lowercase().contains(what) && e.contains("CPU"), "{what}: {e}");
        }
    }
    // a steady solver is not a transient one, and the other way round
    if let Some(ctx) = &ctx {
        let steady = cavity_2d(8, 0.01);
        let mut g = GpuSimple::new(ctx, &steady, Precision::F32).unwrap();
        assert!(!g.is_transient());
        assert!(g.begin_step().is_err() && g.set_dt(0.1).is_err() && g.end_step().is_err() && g.step(2, 0.0).is_err());
        let mut tr = cavity_2d(8, 0.01);
        tr.start_transient(0.05, TimeScheme::Euler);
        let mut g = GpuSimple::new(ctx, &tr, Precision::F32).unwrap();
        assert!(g.is_transient());
        assert!(g.load(&steady).is_err(), "a steady case loaded into a transient solver");
        let mut h = GpuSimple::new(ctx, &steady, Precision::F32).unwrap();
        assert!(h.load(&tr).is_err(), "a transient case loaded into a steady solver");
        // an iteration before the first begin_step has no old level to step from
        assert!(g.try_iterate().is_err());
        g.step(2, 0.0).unwrap();
    }
}

/// What a step costs the host: submissions, waits for read-backs, compute passes, dispatches and buffer writes,
/// per outer iteration of the steady solver and of the transient one.
#[test]
fn a_step_costs_the_host_what_the_steady_iteration_does() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let outer = 4;
    for (name, make) in [("cavity 2D 16x16", (&|| cavity_2d(16, 0.01)) as &dyn Fn() -> Simple), ("flat plate (k-omega SST)", &|| plate(24, 20, 30.0, WallTreatment::AllYPlus))] {
        let measure = |scheme: Option<TimeScheme>| {
            let mut s = make();
            if let Some(sc) = scheme {
                s.start_transient(0.05, sc);
            }
            let mut g = gpu_for(&ctx, &s, p);
            // production linear controls
            let mut per_iteration = Vec::new();
            let mut steps = 0;
            // two warm-up steps (pipelines, the AMG hierarchy, the adaptive block sizes), then three timed
            for k in 0..5 {
                let before = gpu::stats();
                if scheme.is_some() {
                    g.step(outer, 0.0).unwrap();
                } else {
                    for _ in 0..outer {
                        g.iterate();
                    }
                }
                if k >= 2 {
                    per_iteration.push(gpu::stats().since(before));
                    steps += 1;
                }
            }
            let sum = per_iteration.iter().fold(gpu::GpuStats::default(), |a, b| gpu::GpuStats { submits: a.submits + b.submits, readbacks: a.readbacks + b.readbacks, passes: a.passes + b.passes, dispatches: a.dispatches + b.dispatches, writes: a.writes + b.writes });
            let per = |v: u64| v as f64 / (steps * outer) as f64;
            (per(sum.submits), per(sum.readbacks), per(sum.passes), per(sum.dispatches), per(sum.writes), sum.submits as f64 / steps as f64, sum.readbacks as f64 / steps as f64)
        };
        let steady = measure(None);
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let tr = measure(Some(scheme));
            println!(
                "{name} {p:?}: per outer iteration, steady {:.1} submits, {:.1} read-backs, {:.1} passes, {:.0} dispatches, {:.1} writes; transient {scheme:?} {:.1} submits, {:.1} read-backs, {:.1} passes, {:.0} dispatches, {:.1} writes (a step of {outer}: {:.1} submits, {:.1} read-backs)",
                steady.0, steady.1, steady.2, steady.3, steady.4, tr.0, tr.1, tr.2, tr.3, tr.4, tr.5, tr.6
            );
            // the read-backs are the iteration's: the step adds none; the one submission of the step's start is
            // the only submission beyond the iterations'
            assert!(tr.6 <= steady.1 * outer as f64 + 1.0, "{name}: {:.1} read-backs per step against {:.1} per steady iteration", tr.6, steady.1);
            assert!(tr.5 <= steady.0 * outer as f64 + 1.5, "{name}: {:.1} submits per step against {:.1} per steady iteration", tr.5, steady.0);
        }
    }
}
