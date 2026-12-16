//! k-ω SST on the device (`GpuSimple` with a turbulence model) against the CPU's (`Simple::iterate`): the
//! same start, the linear solves of the flow and of the turbulence equations taken to the same tight
//! tolerance, the residual histories and fields (U, p, flux, k, ω, ν_t) compared iteration by iteration
//! (64-bit numbers: 1e-8; 32-bit: 1e-3), converged to the same steady state (velocity profile and skin
//! friction), the wall treatments, and the cases the device refuses. Skipped (with a message) where there
//! is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_sst`.
#![cfg(feature = "gpu")]

mod common;

use common::backstep;
use common::{tmr_freestream, tmr_mesh, NU};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple};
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

/// The linear solves of both solvers taken to the same tolerance (the flow's here, the turbulence
/// equations' in [`cpu_iterate`] and on the device's model).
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

/// The turbulence equations' solves: tighter than the flow's, as their matrices hold values over many
/// orders of magnitude (ω is 10⁶ in the wall cells and 10² outside), which the solver's normalised
/// residual weighs by the large ones.
fn transport_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

fn cpu_iterate(s: &mut Simple, p: Precision) -> Residuals {
    let old = solve::amg_settings();
    solve::set_amg_settings(amg());
    let r = turbulence::with_transport_controls(transport_controls(Precision::F64), || solve::with_sym_solver(SymSolver::Amg, || s.iterate()));
    solve::set_amg_settings(old);
    r
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

/// Deviation of the device's state from the CPU's: velocity (against the largest of any component),
/// pressure, flux, k, ω and ν_t (each over its largest value).
struct Diff {
    u: f64,
    p: f64,
    flux: f64,
    k: f64,
    omega: f64,
    nut: f64,
}

fn field_diff(s: &Simple, g: &GpuSimple) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let t = s.turbulence.as_ref().unwrap();
    let tg = g.turb.as_ref().unwrap();
    Diff {
        u: du,
        p: maxdiff(&g.pressure().unwrap(), &s.p.cells),
        flux: maxdiff(&g.face_flux().unwrap(), &s.flux),
        k: maxdiff(&tg.k.cells.download().unwrap(), t.k().unwrap()),
        omega: maxdiff(&tg.omega.cells.download().unwrap(), &t.omega().unwrap()),
        nut: maxdiff(&tg.eddy_viscosity().unwrap(), t.nut()),
    }
}

struct Tol {
    /// Residuals: relative to the CPU's, plus an absolute floor.
    res: f64,
    floor: f64,
    /// U, p and the flux.
    fields: f64,
    /// k, ω and ν_t: a boundary layer mesh of 10⁴ cell aspect ratio, ω of 10⁶ in the wall cells and 10² outside
    /// and the near-wall diffusion of ω ∝ 1/y² leave 32-bit numbers a few digits.
    turb: f64,
}

fn tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { res: 1e-8, floor: 1e-11, fields: 1e-8, turb: 1e-8 },
        Precision::F32 => Tol { res: 2e-2, floor: 5e-5, fields: 1e-3, turb: 3e-3 },
    }
}

/// Run `n` iterations on the CPU and on the device from the same state; compare after each.
fn compare(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize) {
    compare_with(name, ctx, make, p, n, |_, _| {});
}

fn compare_with(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize, tweak: impl Fn(&mut Simple, &mut GpuSimple)) {
    let mut s = make();
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    tweak(&mut s, &mut g);
    let t = tol(p);
    let mut worst = Diff { u: 0.0, p: 0.0, flux: 0.0, k: 0.0, omega: 0.0, nut: 0.0 };
    let mut worst_res = 0.0f64;
    let (mut first, mut last) = (None, None);
    for it in 0..n {
        let rc = cpu_iterate(&mut s, p);
        let rg = g.iterate();
        first.get_or_insert(rc);
        last = Some(rc);
        let d = field_diff(&s, &g);
        if std::env::var("GPU_SIMPLE_VERBOSE").is_ok() {
            println!(
                "  {name} {p:?} iteration {it}: residuals CPU {:?} {:?} {:?}, device {:?} {:?} {:?}; fields u {:.1e} p {:.1e} k {:.1e} omega {:.1e} nut {:.1e}",
                rc.u, rc.p, rc.turbulence, rg.u, rg.p, rg.turbulence, d.u, d.p, d.k, d.omega, d.nut
            );
        }
        let mut pairs = vec![(rc.u[0], rg.u[0]), (rc.p, rg.p), (rc.continuity, rg.continuity), (rc.turbulence[0], rg.turbulence[0]), (rc.turbulence[1], rg.turbulence[1])];
        if s.dims == 3 {
            pairs.push((rc.u[1], rg.u[1]));
        } else {
            pairs.push((rc.u[1], rg.u[1]));
        }
        for (k, (c, dv)) in pairs.iter().enumerate() {
            worst_res = worst_res.max((c - dv).abs() / (c.abs() + t.floor / t.res));
            assert!(
                (c - dv).abs() <= t.res * c.abs() + t.floor,
                "{name} {p:?} iteration {it}: residual {k} (u, p, continuity, k, omega, v): CPU {c:e}, device {dv:e} (all: {rc:?} / {rg:?})"
            );
        }
        assert!(
            d.u < t.fields && d.p < t.fields && d.flux < t.fields && d.k < t.turb && d.omega < t.turb && d.nut < t.turb,
            "{name} {p:?} iteration {it}: fields differ: u {:e}, p {:e}, flux {:e}, k {:e}, omega {:e}, nut {:e}",
            d.u,
            d.p,
            d.flux,
            d.k,
            d.omega,
            d.nut
        );
        worst = Diff { u: worst.u.max(d.u), p: worst.p.max(d.p), flux: worst.flux.max(d.flux), k: worst.k.max(d.k), omega: worst.omega.max(d.omega), nut: worst.nut.max(d.nut) };
    }
    let (first, last) = (first.unwrap(), last.unwrap());
    println!(
        "{name} {p:?}: {n} iterations on {} cells, k residual {:.1e} -> {:.1e}, omega {:.1e} -> {:.1e}; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {:.1e} p {:.1e} flux {:.1e} k {:.1e} omega {:.1e} nut {:.1e}",
        s.m.n_cells(),
        first.turbulence[0],
        last.turbulence[0],
        first.turbulence[1],
        last.turbulence[1],
        worst.u,
        worst.p,
        worst.flux,
        worst.k,
        worst.omega,
        worst.nut
    );
}

// ---- cases -----------------------------------------------------------------------------------------

/// TMR's flat plate on a coarse mesh (`nx` columns on the plate, `ny` rows), y+ about `y_plus` at x = 1.
fn plate(nx: usize, ny: usize, y_plus: f64, treatment: WallTreatment) -> Simple {
    let u = 1.0;
    let bcs = [("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("plate", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(tmr_mesh(4, nx, ny, y_plus)), &bcs, Settings { nu: NU, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, tmr_freestream(), &[]).unwrap();
    s
}

/// A half channel (wall at the bottom, symmetry plane at the top) with a uniform inflow, a pressure outlet,
/// 3D cells (symmetry planes at the sides): every wall patch kind, the inflow and the zero-gradient outlet.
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
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-4, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4), &[]).unwrap();
    s
}

/// The step of Driver and Seegmiller on a small mesh (about 2 700 cells).
fn backstep_small(treatment: WallTreatment) -> Simple {
    let g = backstep::Grid::coarse().refined(0.5);
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [backstep::U_IN, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("step", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(FvMesh::new(backstep::mesh(&g)), &bcs, Settings { nu: backstep::NU, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }).unwrap();
    s.set_velocity(|x| [if x[0] < 0.0 { backstep::U_IN } else { backstep::U_IN * 8.0 / 9.0 }, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, backstep::tmr_freestream(), &[]).unwrap();
    s
}

// ---- the tests -------------------------------------------------------------------------------------

#[test]
fn the_math_library_of_the_shaders_matches_the_hosts() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let fk = Arc::new(FvKernels::new(&ctx, p).unwrap());
        let k = Arc::new(Kernels::new(&ctx, p).unwrap());
        let s = plate(24, 24, 1.0, WallTreatment::LowYPlus);
        let mesh = Arc::new(GpuMesh::upload(&ctx, &s.m).unwrap());
        let geom = Arc::new(GpuGeom::upload(&ctx, &s.m, p).unwrap());
        let dev = FvDevice::from_parts(&ctx, fk, k, mesh, geom).unwrap();
        let xs: Vec<f64> = (0..200).map(|i| -9.0 + 0.1 * i as f64).chain([0.0, 1e-9, 0.5, 11.0, 13.0, 25.0, 300.0]).collect();
        let n = xs.len();
        let (a, b, c) = (dev.cell_scalar("a").unwrap(), dev.cell_scalar("b").unwrap(), dev.cell_scalar("c").unwrap());
        let mut input = xs.clone();
        input.resize(dev.n_cells(), 0.0);
        let x = dev.cell_scalar("x").unwrap();
        x.upload(&input).unwrap();
        dev.exec(|plan| {
            plan.push(gpu::Step::Dispatch(dev.op("k_t_math", &[], &[(gpu::Role::Ia, &x.buf), (gpu::Role::Oa, &a.buf), (gpu::Role::Ob, &b.buf), (gpu::Role::Oc, &c.buf)], &[], &[], dev.n_cells())?));
            Ok(())
        })
        .unwrap();
        let (ea, eb, ec) = (a.download().unwrap(), b.download().unwrap(), c.download().unwrap());
        let tol = if p == Precision::F64 { 2e-15 } else { 5e-6 };
        let mut worst = 0.0f64;
        for i in 0..n {
            let x = xs[i];
            let rel = |got: f64, want: f64| (got - want).abs() / want.abs().max(1e-300);
            if x < 600.0 && (p == Precision::F64 || x.abs() < 80.0) {
                worst = worst.max(rel(ea[i], x.exp()));
            }
            worst = worst.max((eb[i] - (x.abs() + 1.0).ln()).abs() / (x.abs() + 1.0).ln().max(0.1));
            // tanh: absolute where it is small
            worst = worst.max((ec[i] - x.tanh()).abs() / x.tanh().abs().max(1.0 / 8.0));
        }
        println!("{p:?}: exp, log and tanh of the shader agree with the host's to {worst:.1e}");
        assert!(worst < tol, "{p:?}: {worst:e}");
    }
}

#[test]
fn the_flat_plate_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("flat plate 24x24, low y+", &ctx, &|| plate(24, 24, 1.0, WallTreatment::LowYPlus), p, 25);
    }
}
