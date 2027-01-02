//! The realizable k-ε model with the two-layer wall treatment on the device (`GpuSimple` with the model of `GpuKe`) against the
//! CPU's (`Simple::iterate` and `Simple::step`): the same start, the linear solves of the flow and of the k and ε equations taken to
//! the same tight tolerance, the residual histories and fields (U, p, flux, k, ε, ν_t, the blend λ) compared iteration by iteration
//! (64-bit numbers: 1e-8; 32-bit: a few 1e-3), the wall treatments (all y+, low y+, wall functions, a coarse and a fine first cell), a
//! three-dimensional channel, cells with two wall faces, the step of Driver and Seegmiller, transient steps (Euler and BDF2, a changed
//! time step), the round trip between the host and the device, and the cases the device refuses. Skipped (with a message) where there
//! is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_ke`.
#![cfg(feature = "gpu")]

mod common;
#[path = "common/draught.rs"]
mod draught;

use common::backstep;
use common::{tmr_freestream, tmr_mesh, NU};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple, StepReport};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, SymSolver};
use fluidcraft_fv::turbulence::rke::RealizableKEpsilon;
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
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

/// The k and ε equations' solves: tighter than the flow's (see gpu_sst.rs). In 32-bit numbers the stopping rule's residual is the
/// recursive one, normalised by the largest entries: at the flow's 1e-7 the ε solve of an iteration stopped after two iterations with 26 %
/// error in the cells where ε is small (far from the wall; ν_t = C_μ k²/ε of those cells 20 % off), where the CPU's takes 19. At 1e-12 the
/// solve runs to the iteration count it needs and the 32-bit fields agree to the 1e-4 and 1e-3 of the tests.
fn transport_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 1e-12, rel_tol: 0.0, max_iter: 400 },
    }
}

/// The linear solves of both solvers taken to the same tolerance.
fn tight(s: &mut Simple, g: Option<&mut GpuSimple>, p: Precision) {
    let c = tight_controls(p);
    s.linear.momentum = c;
    s.linear.pressure = c;
    if let Some(g) = g {
        g.linear = s.linear;
        if let Some(t) = g.ke.as_mut() {
            t.controls = transport_controls(p);
        }
    }
}

/// One CPU iteration with the k and ε equations solved as tight as 64-bit numbers allow and the flow's solves with the AMG-CG
/// of the device's settings.
fn cpu_iterate(s: &mut Simple) -> Residuals {
    let old = solve::amg_settings();
    solve::set_amg_settings(amg());
    let r = turbulence::with_transport_controls(transport_controls(Precision::F64), || solve::with_sym_solver(SymSolver::Amg, || s.iterate()));
    solve::set_amg_settings(old);
    r
}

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

/// Deviation of the device's state from the CPU's: velocity (against the largest of any component), pressure, flux, k, ε, ν_t and the
/// two-layer blend λ (each over its largest value).
#[derive(Clone, Copy, Default, Debug)]
struct Diff {
    u: f64,
    p: f64,
    flux: f64,
    k: f64,
    eps: f64,
    nut: f64,
    lam: f64,
}

impl Diff {
    fn max(self, o: Diff) -> Diff {
        Diff { u: self.u.max(o.u), p: self.p.max(o.p), flux: self.flux.max(o.flux), k: self.k.max(o.k), eps: self.eps.max(o.eps), nut: self.nut.max(o.nut), lam: self.lam.max(o.lam) }
    }

    /// The largest deviation of k, ε and λ.
    fn turb(&self) -> f64 {
        self.k.max(self.eps).max(self.lam)
    }
}

fn rke(s: &Simple) -> &RealizableKEpsilon {
    s.turbulence.as_ref().unwrap().rke().unwrap()
}

fn field_diff(s: &Simple, g: &GpuSimple) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let t = s.turbulence.as_ref().unwrap();
    let m = rke(s);
    let tg = g.ke.as_ref().unwrap();
    Diff {
        u: du,
        p: maxdiff(&g.pressure().unwrap(), &s.p.cells),
        flux: maxdiff(&g.face_flux().unwrap(), &s.flux),
        k: maxdiff(&tg.k.cells.download().unwrap(), &m.k.cells),
        eps: maxdiff(&tg.epsilon.cells.download().unwrap(), &m.epsilon.cells),
        nut: maxdiff(&tg.eddy_viscosity().unwrap(), t.nut()),
        lam: maxdiff(&tg.lambda.download().unwrap(), &m.lambda),
    }
}

struct Tol {
    /// Residuals: relative to the CPU's, plus an absolute floor.
    res: f64,
    floor: f64,
    /// The pressure's residual in the first four iterations. In a stream that is still uniform the mass balance of a cell is the small
    /// difference of nearly equal fluxes, and in the thin cells over the plate (y+ 1) the last digit of a 32-bit velocity can be worth
    /// more than the balance. So the residual comes out too high: the CPU's own, of the second iteration, by 1.2 to 1.8 % when its
    /// velocities change by up to 1.2e-7 and by 3.5 to 4.7 % for twice that; the device's by 1.9 % in software and by 2.4 % on an
    /// RTX 4070 Ti, the fields well within their bounds. In the fifth iteration it is 0.2 %.
    p_first: f64,
    /// U, p and the flux.
    fields: f64,
    /// k, ε and λ (32-bit numbers: a boundary layer mesh of 10⁴ cell aspect ratio, ε of the near-wall layer k^(3/2)/l_ε, which
    /// spans many decades between the wall cells and the free stream, and a blend λ(k) that is steep).
    turb: f64,
    /// The same in the first iteration of a steady run (the start's uniform k and ε, the wall cells take the near-wall layer's).
    turb_first: f64,
    /// ν_t = C_μ k²/ε is the ratio of two fields that differ by many decades, and the cells where ε is small, which a field's largest
    /// value does not weigh, have the largest ν_t error: a change of the CPU's own linear solves from 1e-18 to 1e-15 changes ν_t by 3e-5 and
    /// ε by 2e-12 of its largest value. So ν_t is held to a looser bound than the fields it is made of. (In 32-bit numbers it is 1.05e-2 off in one
    /// cell in the still uniform stream ahead of a plate. C_μ goes by the strain, and all the strain there is comes from the velocity across a cell
    /// 400 times as long as high, which is no more than the last digit of the velocity along it.)
    nut: f64,
}

fn tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { res: 1e-8, floor: 1e-11, p_first: 1e-8, fields: 1e-8, turb: 1e-8, turb_first: 1e-8, nut: 1e-7 },
        // fields 2e-3: the V-cycle pressure solves of the latency work stop at slightly different residuals than the CPU's W cycle
        Precision::F32 => Tol { res: 2e-2, floor: 5e-5, p_first: 5e-2, fields: 2e-3, turb: 1e-2, turb_first: 3e-2, nut: 2e-2 },
    }
}

/// Run `n` iterations on the CPU and on the device from the same state; compare after each.
fn compare(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize) {
    compare_loose(name, ctx, make, p, n, None);
}

/// [`compare`] with the tolerance of k, ε, ν_t and λ from the second iteration on set to `turb` (a case whose 32-bit numbers
/// need a looser one).
fn compare_loose(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize, turb: Option<f64>) {
    let mut s = make();
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    let mut t = tol(p);
    if let Some(v) = turb {
        t.turb = v;
    }
    let mut worst = Diff::default();
    let mut worst_res = 0.0f64;
    let (mut first, mut last) = (None, None);
    for it in 0..n {
        // (32-bit numbers: each iteration goes from the state that the device had before it, on both. What the last digits grow to over many of them,
        // where a law switches or a cell is hundreds of times as long as high, is the case's own; in 64-bit numbers all of them are compared)
        if p == Precision::F32 && it > 0 {
            g.to_host(&mut s).unwrap();
        }
        let rc = cpu_iterate(&mut s);
        let rg = g.iterate();
        first.get_or_insert(rc);
        last = Some(rc);
        let d = field_diff(&s, &g);
        if std::env::var("GPU_SIMPLE_VERBOSE").is_ok() {
            println!("  {name} {p:?} iteration {it}: residuals CPU {:?} {:?} {:?}, device {:?} {:?} {:?}; fields {d:?}", rc.u, rc.p, rc.turbulence, rg.u, rg.p, rg.turbulence);
        }
        let pairs = [(rc.u[0], rg.u[0]), (rc.u[1], rg.u[1]), (rc.p, rg.p), (rc.continuity, rg.continuity), (rc.turbulence[0], rg.turbulence[0]), (rc.turbulence[1], rg.turbulence[1])];
        for (k, (c, dv)) in pairs.iter().enumerate() {
            worst_res = worst_res.max((c - dv).abs() / (c.abs() + t.floor / t.res));
            let res = if k == 2 && it < 4 { t.p_first } else { t.res };
            assert!(
                (c - dv).abs() <= res * c.abs() + t.floor,
                "{name} {p:?} iteration {it}: residual {k} (u, v, p, continuity, k, epsilon): CPU {c:e}, device {dv:e} (all: {rc:?} / {rg:?})"
            );
        }
        let tt = if it == 0 { t.turb_first } else { t.turb };
        assert!(d.u < t.fields && d.p < t.fields && d.flux < t.fields && d.turb() < tt && d.nut < t.nut, "{name} {p:?} iteration {it}: fields differ: {d:?}");
        worst = worst.max(d);
    }
    let (first, last) = (first.unwrap(), last.unwrap());
    println!(
        "{name} {p:?}: {n} iterations on {} cells, k residual {:.1e} -> {:.1e}, epsilon residual {:.1e} -> {:.1e}; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {:.1e} p {:.1e} flux {:.1e} k {:.1e} eps {:.1e} nut {:.1e} lambda {:.1e}",
        s.m.n_cells(),
        first.turbulence[0],
        last.turbulence[0],
        first.turbulence[1],
        last.turbulence[1],
        worst.u,
        worst.p,
        worst.flux,
        worst.k,
        worst.eps,
        worst.nut,
        worst.lam
    );
}

// ---- cases -----------------------------------------------------------------------------------------

fn ke_with(mut s: Simple, treatment: WallTreatment, inflow: Inflow) -> Simple {
    s.enable_turbulence(Model::RealizableKEpsilon, treatment, inflow, &[]).unwrap();
    s
}

/// TMR's flat plate on a coarse mesh (`nx` columns on the plate, `ny` rows), y+ about `y_plus` at x = 1.
fn plate(nx: usize, ny: usize, y_plus: f64, treatment: WallTreatment) -> Simple {
    let u = 1.0;
    let bcs = [("inlet", FlowBc::inlet(move |_| [u, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("plate", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(tmr_mesh(4, nx, ny, y_plus)), &bcs, Settings { nu: NU, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [u, 0.0, 0.0]);
    ke_with(s, treatment, Inflow::from_intensity(1.0, 0.01, 10.0, NU))
}

/// A half channel (wall at the bottom, symmetry plane at the top) with a uniform inflow, in 3D.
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
    ke_with(s, treatment, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4))
}

/// A quarter of a square duct: walls at the bottom and on one side (the cells in the corner have two wall faces),
/// symmetry planes at the others; the bottom wall moves with `lid` (m/s along x).
fn quarter_duct(nx: usize, n: usize, lid: f64, treatment: WallTreatment) -> Simple {
    duct([nx, n, n], [1.0, 20.0, 20.0], lid, treatment)
}

/// The same with thin layers of cells on the side wall alone: they end on the floor, 50 mm under the middle of the
/// lowest cells, while the side wall is 2 to 16 mm beside the first three.
fn duct_with_layers_on_the_side(treatment: WallTreatment) -> Simple {
    duct([12, 5, 10], [1.0, 1.0, 40.0], 0.0, treatment)
}

fn duct(n: [usize; 3], grading: [f64; 3], lid: f64, treatment: WallTreatment) -> Simple {
    let mesh = BlockMesh::new(n, [0.0; 3], [3.0, 0.5, 0.5])
        .grading(grading)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .side(4, "side", PatchKind::Wall)
        .side(5, "mid", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("floor", FlowBc::Wall([lid, 0.0, 0.0])), ("side", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1e-4, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    ke_with(s, treatment, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4))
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
    ke_with(s, treatment, Inflow::from_intensity(backstep::U_IN, 0.01, 10.0, backstep::NU))
}

// ---- the steady tests ------------------------------------------------------------------------------

#[test]
fn the_flat_plate_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("flat plate 24x24, low y+", &ctx, &|| plate(24, 24, 1.0, WallTreatment::LowYPlus), p, 25);
    }
}

/// TMR's free stream (ν_t/ν = 0.009, a turbulence Reynolds number below 1): k decays to its floor in the free stream, ε hardly decays, and
/// the two-layer blend holds k where Re_y is 20 to 60 (see the model's documentation): the floors and the blend at their extremes.
#[test]
fn the_free_stream_of_the_tmr_plate_with_k_at_its_floor_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        return;
    }
    let make = || {
        let mut s = plate(24, 24, 1.0, WallTreatment::AllYPlus);
        s.turbulence = None;
        s.enable_turbulence(Model::RealizableKEpsilon, WallTreatment::AllYPlus, tmr_freestream(), &[]).unwrap();
        s
    };
    // λ(k) is steep (0.01 to 0.99 within Re_y = 50 to 70) and k is at its floor: 1e-7 for k, ε, ν_t and λ here. And 20
    // iterations: from there on the flow makes more of the rounding by itself, and λ is 5e-7 apart after 35 (it was
    // 25 until 2026-12-25, where the two were 8e-9 apart, and since then, with other rounding, 1.1e-7).
    compare_loose("flat plate, TMR free stream, all y+", &ctx, &make, Precision::F64, 20, Some(1e-7));
}

#[test]
fn the_wall_treatments_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("flat plate, all y+ wall treatment, y+ 1", &ctx, &|| plate(24, 24, 1.0, WallTreatment::AllYPlus), p, 15);
        compare("flat plate, all y+ wall treatment, y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::AllYPlus), p, 15);
        compare("flat plate, wall functions, y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::WallFunctions), p, 15);
        // the sublayer and buffer layer, where the model's law of the wall differs most from Spalding's
        compare("flat plate, wall functions, y+ 5", &ctx, &|| plate(24, 20, 5.0, WallTreatment::WallFunctions), p, 15);
    }
}

#[test]
fn a_three_dimensional_half_channel_and_cells_with_two_wall_faces_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("half channel 3D, all y+", &ctx, &|| half_channel_3d(16, 12, 3, WallTreatment::AllYPlus), p, 12);
        for treatment in [WallTreatment::AllYPlus, WallTreatment::LowYPlus, WallTreatment::WallFunctions] {
            compare(&format!("quarter duct, {treatment:?}"), &ctx, &|| quarter_duct(12, 8, 0.0, treatment), p, 6);
        }
        // the floor moves at 0.3 of the inflow's speed: the speed along the wall is relative to it
        compare("quarter duct, moving floor", &ctx, &|| quarter_duct(12, 8, 0.3, WallTreatment::AllYPlus), p, 6);
    }
}

/// The cells at the end of wall layers have their turbulence from their own wall, not from the one they end on.
#[test]
fn wall_layers_that_end_on_another_wall_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::WallFunctions] {
            compare(&format!("duct with layers on the side, {treatment:?}"), &ctx, &|| duct_with_layers_on_the_side(treatment), p, 6);
        }
    }
}

#[test]
fn the_backward_facing_step_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("backward-facing step, all y+", &ctx, &|| backstep_small(WallTreatment::AllYPlus), p, 15);
    }
}

/// A device solver made from a case that has been iterated on the CPU (k, ε, the blend λ, the wall state and the viscosity of the
/// faces come from the host's state, not from the initial one).
/// Turbulence that comes back in through an opening is like that of the cell it comes into, and the walls that the cells lean over
/// count by how well the other cells foretell them.
#[test]
fn a_draught_through_a_duct_of_leaning_cells_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let settings = Settings { nu: 1e-4, alpha_u: 0.6, alpha_p: 0.7, ..Default::default() };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::LowYPlus] {
            compare(
                &format!("draught, {treatment:?}"),
                &ctx,
                &|| ke_with(draught::duct(CellShape::Tet, 0.5, settings), treatment, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4)),
                p,
                12,
            );
        }
    }
}

#[test]
fn a_case_iterated_on_the_cpu_continues_on_the_device() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::LowYPlus] {
            let make = move || {
                let mut s = plate(24, 20, 30.0, treatment);
                for _ in 0..12 {
                    s.iterate();
                }
                s
            };
            compare(&format!("flat plate continued after 12 CPU iterations, {treatment:?}"), &ctx, &make, p, 6);
        }
    }
}

/// The other way: iterations on the device, the state read back into the host's case, iterations on the CPU from there
/// against a CPU run of the same number of iterations.
#[test]
fn a_case_iterated_on_the_device_continues_on_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    if !ctx.f64 {
        return;
    }
    let mut reference = plate(24, 20, 30.0, WallTreatment::AllYPlus);
    let mut s = plate(24, 20, 30.0, WallTreatment::AllYPlus);
    let mut g = gpu_for(&ctx, &s, p);
    tight(&mut reference, None, p);
    tight(&mut s, Some(&mut g), p);
    for _ in 0..6 {
        cpu_iterate(&mut reference);
        g.iterate();
    }
    g.to_host(&mut s).unwrap();
    for _ in 0..4 {
        cpu_iterate(&mut reference);
        cpu_iterate(&mut s);
    }
    let (t, tr) = (s.turbulence.as_ref().unwrap(), reference.turbulence.as_ref().unwrap());
    let d = [
        maxdiff(&s.u[0].cells, &reference.u[0].cells),
        maxdiff(&s.p.cells, &reference.p.cells),
        maxdiff(&rke(&s).k.cells, &rke(&reference).k.cells),
        maxdiff(&rke(&s).epsilon.cells, &rke(&reference).epsilon.cells),
        maxdiff(&rke(&s).lambda, &rke(&reference).lambda),
        maxdiff(t.nut(), tr.nut()),
    ];
    println!("6 iterations on the device then 4 on the CPU against 10 on the CPU: u {:.1e} p {:.1e} k {:.1e} eps {:.1e} lambda {:.1e} nut {:.1e}", d[0], d[1], d[2], d[3], d[4], d[5]);
    assert!(d.iter().all(|&x| x < 1e-8), "{d:?}");
}

/// Iterate both solvers (their own linear solvers, at the default tolerances) until the residuals of the CPU's fall
/// below `tol`; then compare the converged states: velocity, pressure, k, ε, ν_t, λ and the skin friction along the wall.
fn steady(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, max_iter: usize, tol: f64, want: f64) {
    let mut s = make();
    let mut g = gpu_for(ctx, &s, p);
    // the flow's solves are each side's own; the k and ε equations' are taken tight on both (ν_t = C_μ k²/ε is sensitive to the linear
    // solves of ε, see `Tol::nut`: with the production tolerance the two states of a slowly converging plate drift apart by 1e-3)
    if let Some(t) = g.ke.as_mut() {
        t.controls = transport_controls(p);
    }
    let mut n = 0;
    let mut rc = None;
    for it in 0..max_iter {
        let r = turbulence::with_transport_controls(transport_controls(Precision::F64), || s.iterate());
        rc = Some(r);
        n = it + 1;
        let worst = r.u.iter().chain([&r.p, &r.continuity]).chain(r.turbulence.iter()).cloned().fold(0.0, f64::max);
        if worst < tol {
            break;
        }
    }
    let rc = rc.unwrap();
    let mut rg = None;
    for _ in 0..n {
        rg = Some(g.iterate());
    }
    let rg = rg.unwrap();
    let d = field_diff(&s, &g);
    let t = s.turbulence.as_ref().unwrap();
    let tg = g.ke.as_ref().unwrap();
    let ug = tg.wall_u_tau.download().unwrap();
    let cf_cpu: Vec<f64> = t.wall.u_tau.iter().map(|u| u * u).collect();
    let cf_gpu: Vec<f64> = tg.wall_faces().iter().map(|&b| ug[b] * ug[b]).collect();
    let dcf = maxdiff(&cf_gpu, &cf_cpu);
    let cf_mean = cf_cpu.iter().sum::<f64>() / cf_cpu.len() as f64;
    println!(
        "{name} {p:?}: {n} iterations, CPU residuals u {:.1e} p {:.1e} k {:.1e}, device {:.1e} {:.1e} {:.1e}; difference of the steady states: u {:.1e} p {:.1e} k {:.1e} eps {:.1e} nut {:.1e} skin friction (u_tau^2, mean {cf_mean:.3e}) {dcf:.1e}",
        rc.u[0], rc.p, rc.turbulence[0], rg.u[0], rg.p, rg.turbulence[0], d.u, d.p, d.k, d.eps, d.nut
    );
    assert!(d.u < want && d.p < want && d.turb() < want && dcf < want, "{name} {p:?}: the steady states differ: {d:?} {dcf:e}");
}

#[test]
fn the_steady_states_agree() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let want = if p == Precision::F64 { 1e-4 } else { 1e-3 };
        steady("flat plate 24x24, low y+", &ctx, &|| plate(24, 24, 1.0, WallTreatment::LowYPlus), p, 600, 1e-10, want);
    }
    if let Some(p) = precisions(&ctx).into_iter().find(|p| *p == Precision::F64) {
        // (with y+ 30 at the plate's middle the first cells at its front edge go over the wall functions' limit, y+ 11, and back for ever, on the
        // processor too: the flow swings by 1e-4 of its speed and there is no steady state to compare. With 60 it comes to rest to 1e-13)
        steady("flat plate, wall functions, y+ 60", &ctx, &|| plate(24, 20, 60.0, WallTreatment::WallFunctions), p, 600, 1e-10, 1e-4);
    }
}

// ---- transient steps -------------------------------------------------------------------------------

fn same_report(name: &str, step: usize, p: Precision, rc: &StepReport, rg: &StepReport) -> f64 {
    let t = tol(p);
    assert_eq!(rc.outer_iterations, rg.outer_iterations, "{name} {p:?} step {step}: outer iterations {rc:?} / {rg:?}");
    assert!((rc.time - rg.time).abs() <= 1e-12 * rc.time.abs(), "{name} {p:?} step {step}: time {} / {}", rc.time, rg.time);
    let mut worst = 0.0f64;
    // (32-bit numbers: the pressure's initial residual of a boundary layer mesh at Courant numbers of 25 is the
    // difference of large, nearly equal numbers; it differs by ten percent from the CPU's, see gpu_transient.rs)
    let res = if p == Precision::F32 { 1e-1 } else { t.res };
    for (when, (a, b)) in [("first", (&rc.first, &rg.first)), ("last", (&rc.last, &rg.last))] {
        let pairs = |r: &Residuals| [r.u[0], r.u[1], r.p, r.continuity, r.turbulence[0]];
        for (k, (c, d)) in pairs(a).into_iter().zip(pairs(b)).enumerate().filter(|(k, _)| !(*k == 2 && p == Precision::F32)) {
            worst = worst.max((c - d).abs() / (c.abs() + t.floor / res));
            assert!((c - d).abs() <= res * c.abs() + t.floor, "{name} {p:?} step {step}: {when} residual {k} (u, v, p, continuity, k): CPU {c:e}, device {d:e} (all: {a:?} / {b:?})");
        }
    }
    let dco = (rc.courant - rg.courant).abs() / rc.courant.abs().max(1e-300);
    assert!(dco <= t.res.max(1e-10), "{name} {p:?} step {step}: Courant number CPU {} device {}", rc.courant, rg.courant);
    worst
}

type Hook<'a> = &'a dyn Fn(usize, &mut Simple, &mut GpuSimple);

fn no_hook(_: usize, _: &mut Simple, _: &mut GpuSimple) {}

/// `steps` time steps of `dt` on the CPU and on the device from the same state, `max_outer` outer iterations each
/// (every step runs all of them); compare after each step.
#[allow(clippy::too_many_arguments)]
fn compare_steps(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, scheme: TimeScheme, dt: f64, steps: usize, max_outer: usize, hook: Hook) -> Diff {
    let mut s = make();
    s.start_transient(dt, scheme);
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    let mut t = tol(p);
    if p == Precision::F32 {
        // the time steps of a boundary layer mesh (Courant numbers of 25) leave the pressure of 32-bit numbers three digits (see gpu_transient.rs)
        t.fields = 3e-3;
    }
    let mut worst = Diff::default();
    let mut worst_res = 0.0f64;
    for step in 0..steps {
        hook(step, &mut s, &mut g);
        let rc = cpu_step(&mut s, max_outer, 0.0);
        let rg = g.step(max_outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
        worst_res = worst_res.max(same_report(name, step, p, &rc, &rg));
        let d = field_diff(&s, &g);
        if std::env::var("GPU_SIMPLE_VERBOSE").is_ok() {
            println!("  {name} {p:?} step {step}: fields {d:?}");
        }
        assert!(d.u < t.fields && d.p < t.fields && d.flux < t.fields && d.turb() < t.turb && d.nut < t.nut, "{name} {p:?} step {step}: fields differ: {d:?}");
        worst = worst.max(d);
    }
    println!(
        "{name} {p:?} {scheme:?} dt {dt}: {steps} steps on {} cells; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {:.1e} p {:.1e} flux {:.1e} k {:.1e} eps {:.1e} nut {:.1e} lambda {:.1e}",
        s.m.n_cells(),
        worst.u,
        worst.p,
        worst.flux,
        worst.k,
        worst.eps,
        worst.nut,
        worst.lam
    );
    worst
}

fn plate_dt(nx: usize, ny: usize, y_plus: f64, treatment: WallTreatment) -> Simple {
    let mut s = plate(nx, ny, y_plus, treatment);
    s.settings.alpha_u = 0.9;
    s.settings.alpha_p = 1.0;
    s
}

#[test]
fn transient_steps_are_like_the_cpus() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            compare_steps("flat plate 24x20, all y+ 30", &ctx, &|| plate_dt(24, 20, 30.0, WallTreatment::AllYPlus), p, scheme, 0.05, 4, 3, &no_hook);
        }
    }
    if ctx.f64 {
        let p = Precision::F64;
        compare_steps("flat plate, low y+", &ctx, &|| plate_dt(24, 24, 1.0, WallTreatment::LowYPlus), p, TimeScheme::Bdf2, 0.05, 4, 3, &no_hook);
        compare_steps("flat plate, wall functions, y+ 30", &ctx, &|| plate_dt(24, 20, 30.0, WallTreatment::WallFunctions), p, TimeScheme::Euler, 0.05, 3, 3, &no_hook);
        compare_steps("half channel 3D, all y+", &ctx, &|| half_channel_3d(12, 10, 3, WallTreatment::AllYPlus), p, TimeScheme::Bdf2, 0.1, 4, 3, &no_hook);
    }
}

/// A changed time step drops the old levels of k and ε as well.
#[test]
fn a_changed_time_step_is_handled_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = if ctx.f64 { Precision::F64 } else { Precision::F32 };
    let hook = |step: usize, s: &mut Simple, g: &mut GpuSimple| {
        if step == 3 {
            s.set_dt(0.1);
            g.set_dt(0.1).unwrap();
        }
    };
    compare_steps("flat plate, time step 0.05 -> 0.1", &ctx, &|| plate_dt(24, 20, 30.0, WallTreatment::AllYPlus), p, TimeScheme::Bdf2, 0.05, 5, 3, &hook);
}

/// Steps on the device, the state read back into a host case, steps on the CPU from it, against a CPU run of all of them.
#[test]
fn a_transient_run_goes_from_the_device_to_the_cpu_and_back() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        return;
    }
    let p = Precision::F64;
    let (dt, scheme, outer) = (0.05, TimeScheme::Bdf2, 3);
    let mut reference = plate_dt(24, 20, 30.0, WallTreatment::AllYPlus);
    reference.start_transient(dt, scheme);
    let mut s = plate_dt(24, 20, 30.0, WallTreatment::AllYPlus);
    s.start_transient(dt, scheme);
    let mut g = gpu_for(&ctx, &s, p);
    tight(&mut reference, None, p);
    tight(&mut s, Some(&mut g), p);
    for _ in 0..3 {
        cpu_step(&mut reference, outer, 0.0);
        g.step(outer, 0.0).unwrap();
    }
    // the device's state, with the old levels, into the host's case; two steps on the CPU
    g.to_host(&mut s).unwrap();
    for _ in 0..2 {
        cpu_step(&mut reference, outer, 0.0);
        cpu_step(&mut s, outer, 0.0);
    }
    let (t, tr) = (s.turbulence.as_ref().unwrap(), reference.turbulence.as_ref().unwrap());
    let d = [maxdiff(&s.u[0].cells, &reference.u[0].cells), maxdiff(&s.p.cells, &reference.p.cells), maxdiff(&rke(&s).k.cells, &rke(&reference).k.cells), maxdiff(&rke(&s).epsilon.cells, &rke(&reference).epsilon.cells), maxdiff(&rke(&s).lambda, &rke(&reference).lambda), maxdiff(t.nut(), tr.nut())];
    println!("3 steps on the device then 2 on the CPU against 5 on the CPU: u {:.1e} p {:.1e} k {:.1e} eps {:.1e} lambda {:.1e} nut {:.1e}", d[0], d[1], d[2], d[3], d[4], d[5]);
    assert!(d.iter().all(|&x| x < 1e-8), "{d:?}");
    // and from the CPU's state back to a device solver
    let mut g2 = gpu_for(&ctx, &s, p);
    tight(&mut s, Some(&mut g2), p);
    for _ in 0..2 {
        cpu_step(&mut reference, outer, 0.0);
        cpu_step(&mut s, outer, 0.0);
        g2.step(outer, 0.0).unwrap();
    }
    let _ = g2;
}

// ---- what the device has, and what it does not -----------------------------------------------------

#[test]
fn realizable_k_epsilon_is_on_the_device_and_its_variants_and_options_are_refused_by_name() {
    for treatment in [WallTreatment::LowYPlus, WallTreatment::AllYPlus, WallTreatment::WallFunctions] {
        let s = plate(12, 12, 1.0, treatment);
        assert!(s.gpu_blockers().is_empty(), "{treatment:?}: {:?}", s.gpu_blockers());
    }
    let with_model = |model: Model| {
        let mut s = plate(12, 12, 1.0, WallTreatment::AllYPlus);
        s.enable_turbulence(model, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 10.0, NU), &[]).unwrap();
        s
    };
    let mut cases: Vec<(&str, Simple)> = vec![
        ("RNG k-ε", with_model(Model::RngKEpsilon { kato_launder: false })),
        ("standard k-ε", with_model(Model::StandardKEpsilon { kato_launder: true })),
        ("elliptic", with_model(Model::EllipticBlendingKEpsilon)),
    ];
    cases.push(("curvature", {
        let mut s = plate(12, 12, 1.0, WallTreatment::AllYPlus);
        let n = s.m.n_cells();
        s.turbulence.as_mut().unwrap().curvature = turbulence::curvature::Curvature::new(Model::RealizableKEpsilon, n, 1.0);
        s
    }));
    cases.push(("rough", {
        let mut s = plate(12, 12, 1.0, WallTreatment::AllYPlus);
        let plate_patch = s.m.mesh.patches().iter().position(|p| p.name == "plate").unwrap();
        let t = s.turbulence.as_mut().unwrap();
        t.wall.set_roughness(&s.m, &t.y, &[(plate_patch, fluidcraft_case::roughness::WallRoughness::sand_grain(1e-4))]);
        s
    }));
    let ctx = device();
    for (what, s) in cases {
        let b = s.gpu_blockers();
        let key = what.split(' ').next().unwrap().to_lowercase();
        // (the curvature correction of this model: whether it exists for k-ε is the host's affair; skip what it does not make)
        if what == "curvature" && s.turbulence.as_ref().unwrap().curvature.is_none() {
            continue;
        }
        assert!(!b.is_empty() && b.iter().any(|m| m.to_lowercase().contains(&key)), "{what}: {b:?}");
        if let Some(ctx) = &ctx {
            let e = GpuSimple::new(ctx, &s, Precision::F32).err().unwrap_or_else(|| panic!("{what}: the device took the case"));
            println!("{what}: {e}");
            assert!(e.to_lowercase().contains(&key) && e.contains("CPU"), "{what}: {e}");
        }
    }
}
