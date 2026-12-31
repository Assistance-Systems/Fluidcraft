//! The two-phase VOF time step on the device ([`GpuTwoPhase`]) against the CPU's ([`TwoPhase::step`]), step by step from
//! the same state with the same time steps and the linear solves taken to the same tight tolerance: still water, the
//! hydrostatic column with an atmosphere and with a hydrostatic outlet, the dam break, standing and sloshing waves with
//! backward Euler and with BDF2 (with the first step and a changing step), the momentum predictor, the non-orthogonal
//! correctors, outer iterations with relaxation, three dimensions, the k-ω SST model on a wall, the round trip
//! CPU → device → CPU, the refusals by name and the host's cost of a step (submissions and read-backs), in 64-bit numbers
//! (about 1e-8: the solves agree to their tolerance, see `tight`) and 32-bit numbers (about 1e-3). Skipped (with a
//! message) where there is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test -p fluidcraft-fv --features gpu --test gpu_twophase --release`.
#![cfg(feature = "gpu")]
#![allow(clippy::needless_range_loop)]

mod common;

#[path = "common/crushed.rs"]
mod crushed;
#[path = "common/folded.rs"]
mod folded;
#[path = "common/given_outflow.rs"]
mod given_outflow;
#[path = "common/head_on.rs"]
mod head_on;
#[path = "common/jet.rs"]
mod jet;
#[path = "common/plate.rs"]
mod plate;
#[path = "common/slanted.rs"]
mod slanted;
#[path = "common/stern.rs"]
mod stern;
#[path = "common/thick.rs"]
mod thick;
#[path = "common/thin_layers.rs"]
mod thin_layers;

use fluidcraft_fv::amg::AmgSettings;
use fluidcraft_fv::field::Bc;
use fluidcraft_fv::gpu::{self, DeviceMethod, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuTwoPhase, GpuTwoPhaseOptions, Kernels, Precision};
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{with_transport_controls, Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{Phases, Settings, StepReport};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

// ---- the device, the cases ----------------------------------------------------------------------------------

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

fn amg() -> AmgSettings {
    AmgSettings { max_coarse: 40, ..AmgSettings::default() }
}

fn dev_for(ctx: &Arc<GpuContext>, m: &FvMesh, p: Precision) -> FvDevice {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let (fk, k) = {
        let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
        let c = g.get_or_insert_with(HashMap::new);
        c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
    };
    let mesh = Arc::new(GpuMesh::upload(ctx, m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, m, p).unwrap());
    FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap()
}

/// The device solver for `s`, the compiled kernels shared between cases.
fn gpu_for(ctx: &Arc<GpuContext>, s: &TwoPhase, p: Precision) -> GpuTwoPhase {
    let dev = dev_for(ctx, &s.m, p);
    let pressure = if MIXED.with(|m| m.get()) { DeviceMethod::PcgAmgMixed(amg()) } else { DeviceMethod::PcgAmg(amg()) };
    let options = GpuTwoPhaseOptions { pressure, ..GpuTwoPhaseOptions::default() };
    GpuTwoPhase::from_device(dev, s, options).unwrap_or_else(|e| panic!("the device did not take the case: {e}"))
}

thread_local! {
    /// Whether the comparisons of this test run with `Settings::level_gravity` on ([`level`]).
    static LEVEL: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Whether the pressure solves of this test are the mixed-precision ones ([`mixed`]): the 64-bit tolerances unchanged.
    static MIXED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run a test of this file with the mixed-precision pressure solve (`DeviceMethod::PcgAmgMixed`: the 32-bit multigrid cycle in the
/// 64-bit CG) in 64-bit numbers: the comparisons with the CPU, with the same tolerances.
fn mixed(test: fn()) {
    MIXED.with(|m| m.set(true));
    test();
}

/// Run a test of this file with the level gravity on, on both solvers (`GpuLevelGravity` on the device).
fn level(test: fn()) {
    LEVEL.with(|l| l.set(true));
    test();
}

/// The settings of a comparison: the plain gravity flux (unless the test runs under [`level`]), every linear solve of both
/// solvers taken to the same tolerance (the answers of a solve then agree to a few times it, and so do the steps that
/// follow), the rest of `base`.
fn tight(base: Settings, p: Precision) -> Settings {
    Settings {
        level_gravity: LEVEL.with(|l| l.get()),
        pressure_tolerance: match p {
            Precision::F64 => 1e-13,
            Precision::F32 => 2e-6,
        },
        pressure_final_rel_tol: 0.0,
        corrector_rel_tol: 0.0,
        predictor_rel_tol: 0.0,
        ..base
    }
}

/// The default settings as [`tight`] has them, with the solves of 32-bit numbers taken ten times as far, for cells that slant or are thin: with 2e-6 of
/// what is there the pressure of still water came out 1 Pa off, with 2e-7 it is 0.04 Pa, and light air goes where that sends it.
fn tighter(p: Precision) -> Settings {
    let s = tight(Settings::default(), p);
    Settings { pressure_tolerance: s.pressure_tolerance.min(2e-7), ..s }
}

/// The turbulence equations' solves: tighter than the flow's, as their matrices hold values over many orders of
/// magnitude (ω is 10⁶ in the wall cells and 10² outside), which the solver's normalised residual weighs by the
/// large ones. The CPU's are always taken as tight as 64-bit numbers allow (the reference, whatever the device's precision).
fn transport_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

/// A 2D tank of `nx × ny` cells, `lx × ly` metres: walls on the sides and the floor, the top a wall or open (an
/// atmosphere at p = 0).
#[allow(clippy::too_many_arguments)]
fn tank2(nx: usize, ny: usize, lx: f64, ly: f64, shape: CellShape, distort: f64, open_top: bool, settings: Settings) -> TwoPhase {
    let top = if open_top { "atmosphere" } else { "walls" };
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [lx, ly], lx / nx as f64)
        .shape(shape)
        .distort(distort)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, top, if open_top { PatchKind::Patch } else { PatchKind::Wall })
        .build()
        .unwrap();
    let mut bcs = vec![("walls", FreeSurfaceBc::Wall([0.0; 3]))];
    if open_top {
        bcs.push(("atmosphere", FreeSurfaceBc::Atmosphere(0.0)));
    }
    TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap()
}

fn tank3(n: [usize; 3], len: [f64; 3], open_top: bool, settings: Settings) -> TwoPhase {
    let mut b = BlockMesh::new(n, [0.0; 3], len);
    // the faces of a 3D block: x-, x+, y-, y+, z-, z+ are sides 0..6 (gravity is along -y)
    for k in 0..6 {
        let top = k == 3 && open_top;
        b = b.side(k, if top { "atmosphere" } else { "walls" }, if top { PatchKind::Patch } else { PatchKind::Wall });
    }
    let mut bcs = vec![("walls", FreeSurfaceBc::Wall([0.0; 3]))];
    if open_top {
        bcs.push(("atmosphere", FreeSurfaceBc::Atmosphere(0.0)));
    }
    TwoPhase::new(FvMesh::new(b.build().unwrap()), &bcs, settings).unwrap()
}

// ---- the comparison -----------------------------------------------------------------------------------------

/// Largest difference over the largest value of `b` (at least `floor`).
fn maxdiff(a: &[f64], b: &[f64], floor: f64) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(floor, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

/// The limits of a comparison.
#[derive(Clone, Copy)]
struct Tol {
    /// u, p_rgh and the flux relative to their largest values (with floors, see [`field_diff`]); α absolute.
    fields: f64,
    /// The report's numbers (Courant numbers, volume, mass error, continuity, residual).
    report: f64,
    /// k, ω and ν_t: ω spans six orders of magnitude between the wall cells and the outside, which 32-bit numbers feel.
    turb: f64,
}

fn tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { fields: 1e-8, report: 1e-8, turb: 1e-8 },
        Precision::F32 => Tol { fields: 2e-3, report: 2e-3, turb: 3e-2 },
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Diff {
    u: f64,
    p: f64,
    alpha: f64,
    flux: f64,
    rho: f64,
    /// k, ω and ν_t of the turbulence model, each against its largest value.
    turb: f64,
}

impl Diff {
    /// The largest difference of the flow's fields (not the model's).
    fn worst(&self) -> f64 {
        self.u.max(self.p).max(self.alpha).max(self.flux).max(self.rho)
    }
    fn max(self, o: Diff) -> Diff {
        Diff { u: self.u.max(o.u), p: self.p.max(o.p), alpha: self.alpha.max(o.alpha), flux: self.flux.max(o.flux), rho: self.rho.max(o.rho), turb: self.turb.max(o.turb) }
    }
}

/// The state of the device against the CPU's: the velocity (all components against the largest one, at least 0.1 m/s: where
/// nothing moves the velocities are the solver's round-off and are compared absolutely), p_rgh (against its largest value,
/// at least 1), α (absolute), the flux (against the largest, at least 0.1 m/s through the largest face) and ρ.
fn field_diff(s: &TwoPhase, g: &GpuTwoPhase) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(0.1, f64::max);
    let fscale = 0.1 * s.m.mesh.face_areas().iter().map(|a| fluidcraft_mesh::geom::norm(*a)).fold(0.0, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let alpha = g.alpha_cells().unwrap().iter().zip(&s.alpha.cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    // where no side gives the pressure, p_rgh is fixed by one cell's value only (the matrix is singular otherwise): a solve to a tolerance
    // that is a norm over all cells leaves that level where it was within the tolerance times the pressure scale, which differs
    // between solvers by a constant at 32-bit tolerances: compare such cases up to the constant
    let closed = s.p_rgh.bcs.iter().all(|b| *b != Bc::Fixed);
    let gp = g.pressure().unwrap();
    let shift = if closed { gp.iter().zip(&s.p_rgh.cells).map(|(a, b)| a - b).sum::<f64>() / gp.len() as f64 } else { 0.0 };
    let gp: Vec<f64> = gp.iter().map(|x| x - shift).collect();
    Diff {
        u: du,
        p: maxdiff(&gp, &s.p_rgh.cells, 1.0),
        alpha,
        flux: maxdiff(&g.face_flux().unwrap(), &s.flux, fscale),
        rho: maxdiff(&g.density().unwrap(), &s.rho, 1.0),
        turb: turbulence_diff(s, g),
    }
}

/// k, ω and ν_t of the device's model against the CPU's, each against its largest value (0 without a model).
fn turbulence_diff(s: &TwoPhase, g: &GpuTwoPhase) -> f64 {
    let (Some(t), Some(d)) = (s.turbulence.as_ref(), g.turb.as_ref()) else { return 0.0 };
    let k = maxdiff(&d.k.cells.download().unwrap(), t.k().unwrap(), 1e-300);
    let w = maxdiff(&d.omega.cells.download().unwrap(), &t.omega().unwrap(), 1e-300);
    let nut = maxdiff(&d.nut.download().unwrap(), t.nut(), 1e-300);
    k.max(w).max(nut)
}

/// The reports of one step against each other: every number the step report holds, but the iteration counts.
fn report_diff(name: &str, step: usize, c: &StepReport, g: &StepReport, t: f64) {
    let near = |what: &str, a: f64, b: f64, floor: f64| {
        let d = (a - b).abs() / b.abs().max(floor);
        assert!(d < t, "{name} step {step}: {what} {a} against the CPU's {b} ({d:.2e})");
    };
    near("courant", g.courant, c.courant, 0.1);
    near("interface courant", g.interface_courant, c.interface_courant, 0.1);
    near("alpha min", g.alpha.min, c.alpha.min, 1.0);
    near("alpha max", g.alpha.max, c.alpha.max, 1.0);
    near("water volume", g.alpha.volume, c.alpha.volume, 1e-12);
    near("boundary outflow", g.alpha.boundary_outflow, c.alpha.boundary_outflow, 1e-4);
    // the count is the Courant number over its limit rounded up: a number on the edge rounds the other way in 32-bit numbers
    let (gs, cs) = (g.alpha.sub_cycles, c.alpha.sub_cycles);
    assert!(if t > 1e-6 { gs.abs_diff(cs) <= 1 } else { gs == cs }, "{name} step {step}: α sub-cycles {gs} against the CPU's {cs}");
    near("max speed", g.max_speed, c.max_speed, 0.1);
    near("mass error", g.mass_error, c.mass_error, 1.0);
    // the continuity error and the first residual are round-off where nothing moves (their normalisations vanish): for
    // a flow (above 1 cm/s) they must agree, the error to an absolute limit (both are far below it)
    if c.max_speed > 1e-2 {
        assert!((g.continuity - c.continuity).abs() < t, "{name} step {step}: continuity {} against the CPU's {}", g.continuity, c.continuity);
        // the residual of the first solve is a diagnostic of the state the step started from: in 32-bit numbers it is only
        // asked to be the same number to a quarter (a wrong matrix or right-hand side gives another order of magnitude). It is
        // what is left of terms of order one that nearly balance, and the predictor's solves stop at 1e-10: 64-bit numbers
        // differ by 3e-10 in a residual of 9e-4, so a small one is held to its place among those terms (32-bit numbers by 4e-6 in one of
        // 1.2e-5)
        let (tr, least) = if t > 1e-6 { (0.25, 1e-4) } else { (t, 0.1) };
        let d = (g.pressure_residual - c.pressure_residual).abs() / c.pressure_residual.abs().max(least);
        assert!(d < tr, "{name} step {step}: pressure residual {} against the CPU's {} ({d:.2e})", g.pressure_residual, c.pressure_residual);
    }
    assert!(!g.pressure_hit_max_iter, "{name} step {step}: the pressure solve ran out of iterations");
}

/// Run the steps `dts` on the CPU and on the device from the same state, in the precision `p`, and compare the fields after
/// every one. `tweak` changes both solvers before the first step.
fn compare_with(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn(Precision) -> TwoPhase, p: Precision, dts: &[f64], tweak: impl Fn(&mut TwoPhase, &mut GpuTwoPhase)) {
    compare_scaled(name, ctx, make, p, dts, 1.0, tweak)
}

/// [`compare_with`] with the limits of 32-bit comparisons multiplied by `loose` (a case whose flow is the amplified round-off
/// of its set-up: see the standing wave).
fn compare_scaled(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn(Precision) -> TwoPhase, p: Precision, dts: &[f64], loose: f64, tweak: impl Fn(&mut TwoPhase, &mut GpuTwoPhase)) {
    let mut s = make(p);
    let mut g = gpu_for(ctx, &s, p);
    if let Some(t) = g.turb.as_mut() {
        t.controls = transport_controls(p);
    }
    tweak(&mut s, &mut g);
    let mut t = tol(p);
    if p == Precision::F32 {
        t.fields *= loose;
        t.report *= loose;
        t.turb *= loose;
    }
    let mut worst = Diff::default();
    let (mut ci, mut gi) = (0, 0);
    for (k, &dt) in dts.iter().enumerate() {
        let rc = with_transport_controls(transport_controls(Precision::F64), || s.step(dt));
        let rg = g.step(dt);
        ci += rc.pressure_iterations;
        gi += rg.pressure_iterations;
        report_diff(name, k, &rc, &rg, t.report);
        let d = field_diff(&s, &g);
        assert!(d.worst() < t.fields && d.turb < t.turb, "{name} ({p:?}) step {k}: the device differs from the CPU by {d:?} (limits {} and {} for the model)", t.fields, t.turb);
        worst = worst.max(d);
    }
    println!(
        "{name} ({p:?}): {} steps, worst difference u {:.1e} p {:.1e} α {:.1e} flux {:.1e} ρ {:.1e} k-ω-ν_t {:.1e}; pressure iterations CPU {ci}, device {gi}",
        dts.len(),
        worst.u,
        worst.p,
        worst.alpha,
        worst.flux,
        worst.rho,
        worst.turb
    );
}

fn compare(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn(Precision) -> TwoPhase, p: Precision, dts: &[f64]) {
    compare_with(name, ctx, make, p, dts, |_, _| {})
}

// ---- still water and the hydrostatic column -------------------------------------------------------------------

#[test]
fn still_water_stays_still() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        // the surface on a cell face and inside a cell row, closed and open top, hexahedra and polygons
        for (shape, distort, open_top, level) in [(CellShape::Hex, 0.0, false, 0.5), (CellShape::Hex, 0.0, false, 0.52), (CellShape::Hex, 0.0, true, 0.52), (CellShape::Poly, 0.0, true, 0.52), (CellShape::Hex, 0.05, true, 0.52)] {
            let make = |p: Precision| {
                let mut s = tank2(12, 12, 1.0, 1.0, shape, distort, open_top, tight(Settings::default(), p));
                s.set_water(|x| x[1] < level);
                s
            };
            let name = format!("still water {shape:?} distort {distort} open {open_top} level {level}");
            let mut g = gpu_for(&ctx, &make(p), p);
            let v0 = g.alpha_cells().unwrap().len();
            assert!(v0 > 0);
            let mut umax: f64 = 0.0;
            for _ in 0..10 {
                let r = g.step(0.01);
                umax = umax.max(r.max_speed);
                assert!(r.mass_error.abs() < if p == Precision::F64 { 1e-12 } else { 1e-5 }, "{name}: mass error {}", r.mass_error);
            }
            // the CPU's spurious currents are the reference: round-off on a regular mesh
            let mut s = make(p);
            let mut cmax: f64 = 0.0;
            for _ in 0..10 {
                cmax = cmax.max(s.step(0.01).max_speed);
            }
            println!("{name} ({p:?}): max |u| device {umax:.2e}, CPU {cmax:.2e}");
            if distort == 0.0 && p == Precision::F64 {
                assert!(umax < 1e-9, "{name}: spurious currents {umax}");
            }
            if distort == 0.0 && p == Precision::F32 {
                // 3e-4 to 5e-4 m/s on a software device, 1.3e-3 m/s measured with the level gravity on an RTX 4070 Ti
                // (32-bit round-off of the hydrostatic balance; the CPU's 64-bit currents are 1e-10)
                assert!(umax < 5e-3, "{name}: spurious currents {umax}");
            }
            if p == Precision::F64 {
                compare(&name, &ctx, &make, p, &[0.01; 6]);
            } else {
                // in 32-bit numbers the weights' round-off drives currents of a few 1e-4 m/s in the air (the CPU's solves
                // give others): compare the pressure, α and ρ, which the currents do not touch. Solves that end at 2e-6
                // leave up to 2e-4 of the pressure, in 64-bit numbers too: go on to 2e-7 here
                let make = |p| {
                    let mut s = make(p);
                    s.settings.pressure_tolerance = 2e-7;
                    s
                };
                let (mut s, mut g) = (make(p), gpu_for(&ctx, &make(p), p));
                for _ in 0..6 {
                    s.step(0.01);
                    g.step(0.01);
                }
                let d = field_diff(&s, &g);
                println!("{name} ({p:?}): p {:.1e} α {:.1e} ρ {:.1e}", d.p, d.alpha, d.rho);
                assert!(d.p < 1e-4 && d.alpha < 1e-4 && d.rho < 1e-4, "{name}: {d:?}");
            }
        }
    }
}

#[test]
fn hydrostatic_column_with_an_atmosphere() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let level = 0.52;
        let make = |p: Precision| {
            let mut s = tank2(16, 16, 1.0, 1.0, CellShape::Hex, 0.0, true, tight(Settings::default(), p));
            s.set_water(|x| x[1] < level);
            s
        };
        // (nothing moves: in 32-bit numbers the round-off of the water's pressure blows the air at its surface about by 2e-4 m/s)
        compare_scaled("hydrostatic column, atmosphere", &ctx, &make, p, &[0.01; 8], 5.0, |_, _| {});
        // the pressure of the device against the hydrostatic column away from the cut cells (as the CPU's test)
        let s = make(p);
        let mut g = gpu_for(&ctx, &s, p);
        for _ in 0..8 {
            g.step(0.01);
        }
        let pr = g.pressure().unwrap();
        let alpha = g.alpha_cells().unwrap();
        let cc = s.m.mesh.cell_centres();
        let mut worst: f64 = 0.0;
        for c in 0..s.m.n_cells() {
            let y = cc[c][1];
            let exact = if y < level { 998.2 * 9.81 * (level - y) + 1.204 * 9.81 * (1.0 - level) } else { 1.204 * 9.81 * (1.0 - y) };
            // total pressure of the cell: p_rgh + ρ g·x (g·x = −g y)
            let rho = if alpha[c] > 0.999 { 998.2 } else { 1.204 };
            if alpha[c] > 0.999 || alpha[c] < 0.001 {
                let total = pr[c] + rho * (-9.81 * y);
                worst = worst.max((total - exact).abs() / (998.2 * 9.81 * level));
            }
        }
        println!("hydrostatic column ({p:?}): pressure error {worst:.2e} of ρ g depth");
        assert!(worst < 0.03, "pressure error {worst}");
    }
}

#[test]
fn hydrostatic_outlet_and_slip_walls() {
    let Some(ctx) = device() else { return };
    // a basin whose right side is open to calm water at the still level, the left side a slip wall: the water stays
    // still, and both solvers agree with it and with each other
    for p in precisions(&ctx) {
        let make = |p: Precision| {
            let (nx, ny) = (14usize, 12usize);
            let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [1.4, 1.2], 0.1)
                .side(0, "slip", PatchKind::Wall)
                .side(1, "outlet", PatchKind::Patch)
                .side(2, "walls", PatchKind::Wall)
                .side(3, "atmosphere", PatchKind::Patch)
                .build()
                .unwrap();
            let bcs = [
                ("slip", FreeSurfaceBc::Slip),
                ("outlet", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: 0.55 }),
                ("walls", FreeSurfaceBc::Wall([0.0; 3])),
                ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
            ];
            let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, tight(Settings::default(), p)).unwrap();
            s.set_calm_water(0.55);
            s
        };
        // (nothing moves: in 32-bit numbers the air's currents are round-off of a few 1e-4 m/s, the CPU's are 1e-11)
        compare_scaled("hydrostatic outlet + slip", &ctx, &make, p, &[0.01; 6], 5.0, |_, _| {});
        // a perturbed start so there is flow through the outlet and the Atmosphere
        let make2 = |p: Precision| {
            let mut s = make(p);
            s.set_velocity(|x| [0.2 * (3.0 * x[1]).sin(), 0.0, 0.0]);
            s.set_water(|x| x[1] < 0.55 + 0.05 * (2.0 * x[0]).cos());
            s
        };
        compare_scaled("hydrostatic outlet + slip with flow", &ctx, &make2, p, &[0.01; 6], 5.0, |_, _| {});
    }
}

/// A towing-tank channel: water enters under a still level at the left (`InletLevel`), leaves through a hydrostatic outlet
/// at the right, the floor slips and the top is the atmosphere; the water starts with a bump on the surface so the flow
/// is not uniform.
fn channel(p: Precision, settings: Settings) -> TwoPhase {
    let mesh = BlockMesh::new_2d(30, 14, [0.0, 0.0], [3.0, 1.0], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "floor", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FreeSurfaceBc::InletLevel { velocity: [0.4, 0.0, 0.0], level: 0.5 }),
        ("outlet", FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: 0.5 }),
        ("floor", FreeSurfaceBc::Slip),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, tight(settings, p)).unwrap();
    s.set_water(|x| x[1] < 0.5 + 0.06 * (-((x[0] - 1.2) / 0.3).powi(2)).exp());
    s.set_velocity(|x| [if x[1] < 0.5 { 0.4 } else { 0.0 }, 0.0, 0.0]);
    s
}

#[test]
fn channel_with_an_inlet_level_and_a_hydrostatic_outlet() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let make = |p: Precision| channel(p, Settings { time_scheme: scheme, ..Settings::default() });
            // in 32-bit numbers the air in the cells the surface just reached (α of a few 1e-3: ρ four times the air's, in a
            // pressure field of 5e3 Pa) carries the round-off of the water's pressure: the worst cells' velocity is off by
            // a percent or two, fifty times the limit (the 64-bit rows are the exact check)
            compare_scaled(&format!("channel, inlet level + hydrostatic outlet, {scheme:?}"), &ctx, &make, p, &[0.01; 10], 50.0, |_, _| {});
        }
        // with a Courant number above the α step's limit: sub-cycling by the Courant number
        let make = |p: Precision| channel(p, Settings::default());
        let mut s = make(p);
        let mut cycles = 0;
        for _ in 0..8 {
            cycles = cycles.max(s.step(0.05).alpha.sub_cycles);
        }
        println!("channel at dt 0.05: {cycles} α sub-cycles on the CPU");
        compare_scaled("channel at a large step (α sub-cycles)", &ctx, &make, p, &[0.05; 8], 50.0, |_, _| {});
    }
}

/// Water over a ridge with thin wall layers, whose cells beside the bends take a limited gradient.
#[test]
fn water_over_a_ridge_with_thin_layers() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let make = |p: Precision| thin_layers::stream(tighter(p));
        // the round-off of the water's pressure in 32-bit numbers moves the air beside the layers by more the longer the
        // step: α was 0.2 off after steps of 5 ms, 2e-3 after steps of 2 ms
        let dt = if p == Precision::F64 { 5e-3 } else { 2e-3 };
        compare_scaled("water over a ridge with thin layers", &ctx, &make, p, &[dt; 8], 5.0, |_, _| {});
    }
}

/// What leaves through a side with a given speed takes its own speed along the side with it, with the predictor and without.
#[test]
fn a_stream_through_a_side_with_a_given_speed_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for momentum_predictor in [false, true] {
            let make = |p: Precision| {
                let mut s = given_outflow::box_with_a_stream(tight(Settings { momentum_predictor, ..Settings::default() }, p));
                // (a stream that is the same everywhere leaves the pressure nothing to do)
                let [along, _, up] = given_outflow::STREAM;
                s.set_velocity(|x| [along * (1.0 + 0.1 * (9.0 * x[0]).sin() * (12.0 * x[1]).cos()), 0.0, up * (1.0 + 0.2 * (7.0 * x[0] + 9.0 * x[2]).sin())]);
                s
            };
            compare_with(&format!("a stream out through a side with a given speed, predictor {momentum_predictor}"), &ctx, &make, p, &[0.02; 20], |_, _| {});
        }
    }
}

/// A jet of oil beside layers of cells 10 µm thin that end on a wall: what friction holds a cell to counts by the shares of the way
/// beside the much larger ones, and against the wall's push where the cells lean.
#[test]
fn a_jet_of_oil_beside_very_thin_cells_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        // (what a solve in 32-bit numbers leaves over fills or empties cells of 10 µm by 0.3 %)
        let thin = if p == Precision::F64 { 1e-5 } else { 4e-5 };
        for lean in [0.0, 0.6] {
            let make = |p: Precision| jet::beside_thin_cells(thin, lean, tight(Settings::default(), p));
            assert!(!make(p).m.lopsided.is_empty());
            compare_with(&format!("a jet of oil beside cells {thin} m thin that lean by {lean}"), &ctx, &make, p, &[2e-3; 8], |_, _| {});
        }
    }
}

/// A stream that leaves the square stern of a hull, with layers of thin cells that fan out round the edge: with the predictor and without.
#[test]
fn a_stream_past_a_square_stern_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for momentum_predictor in [false, true] {
            let make = |p: Precision| stern::in_a_stream(4e-3, tight(Settings { momentum_predictor, ..Settings::default() }, p));
            // (what the round-off of the water's pressure does to the air in 32-bit numbers: see the channel)
            compare_scaled(&format!("a stream past a square stern, predictor {momentum_predictor}"), &ctx, &make, p, &[2e-3; 10], 50.0, |_, _| {});
        }
    }
}

/// A stream that comes over the edges of a plate and goes on as it came, with the predictor and without.
#[test]
fn a_plate_across_a_stream_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for momentum_predictor in [false, true] {
            let make = |p: Precision| plate::across_a_stream(1, tight(Settings { momentum_predictor, gravity: [0.0; 3], ..Settings::default() }, p));
            compare_with(&format!("a plate across a stream, predictor {momentum_predictor}"), &ctx, &make, p, &[0.08; 12], |_, _| {});
        }
    }
}

/// Water that goes round in a box with walls that hold it, under a lid that slides: what convection carries takes the slopes with the walls
/// held against what the cells around foretell for them, with the limiter that spares hexahedra and without any.
#[test]
fn water_that_meets_sticky_walls_head_on_steps_like_the_cpu() {
    use fluidcraft_fv::vof::inter::GradientLimiter;
    let Some(ctx) = device() else { return };
    let (still, slides) = (FreeSurfaceBc::Wall([0.0; 3]), FreeSurfaceBc::Wall([0.5, 0.0, 0.0]));
    for p in precisions(&ctx) {
        for shape in [CellShape::Hex, CellShape::Prism] {
            for (what, st) in [
                ("3 correctors", Settings::default()),
                ("predictor, gradient unlimited", Settings { momentum_predictor: true, gradient_limiter: GradientLimiter::Off, ..Settings::default() }),
            ] {
                let make = |p: Precision| head_on::going_round(16, shape, &still, &slides, tight(st, p));
                compare_with(&format!("water that meets sticky walls head on, {shape:?}, {what}"), &ctx, &make, p, &[0.0125; 10], |_, _| {});
            }
        }
    }
}

/// Water where the cells slant, with the net force of the cells in the pressure's flux and in the predictor's.
#[test]
fn slanted_cells_step_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (what, st) in [
            ("3 correctors", Settings::default()),
            ("backward Euler, 2 correctors with a second solve", Settings { time_scheme: TimeScheme::Euler, correctors: 2, non_orth_correctors: 1, ..Settings::default() }),
            ("predictor, 2 outer iterations", Settings { momentum_predictor: true, outer_iterations: 2, correctors: 2, relax_u: 0.8, ..Settings::default() }),
        ] {
            let make = |p: Precision| slanted::vortex(16, slanted::WAVY, tight(st, p));
            compare_scaled(&format!("vortex, {what}"), &ctx, &make, p, &[0.01; 6], 5.0, |_, _| {});
            let make = |p: Precision| slanted::basin(16, slanted::WAVY, 0.05, tight(st, p));
            compare_scaled(&format!("standing wave on slanted cells, {what}"), &ctx, &make, p, &[2e-3; 6], 50.0, |_, _| {});
        }
    }
}

/// Water over steep ridges with thin layers: a poor mesh, whose rough cells lean on the net force along the lines between the
/// centres, with faces between a crushed cell and a much larger one.
#[test]
fn water_over_a_steep_ridge_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        // (32-bit numbers hold the pressure under 0.7 m of water too coarsely for the thinner layers)
        let shapes: [(f64, f64, f64); 3] = [(0.5, 5e-3, 0.0), (0.5, 1e-3, -0.5), (0.4, 1e-4, 0.5)];
        for &(height, layer, lean) in if p == Precision::F64 { &shapes[..] } else { &shapes[..1] } {
            for (what, st) in [
                ("3 correctors", Settings::default()),
                ("predictor, 2 correctors with a second solve", Settings { momentum_predictor: true, correctors: 2, non_orth_correctors: 1, ..Settings::default() }),
            ] {
                // the predictor's solves stop at 1e-10, which layers of a millimetre make 1e-8 of and thinner ones 3e-8
                let layer = if st.momentum_predictor { layer.max(2e-3) } else { layer };
                let make = |p: Precision| slanted::ridge(height, layer, lean, tight(st, p));
                let s = make(p);
                assert!(s.m.poor == (lean != 0.0) && !s.m.lopsided.is_empty());
                compare_scaled(
                    &format!("ridge {height} m high, layers {layer} m, lean {lean}, {what}"),
                    &ctx,
                    &make,
                    p,
                    &[2e-4, 2.4e-4, 2.8e-4, 3.2e-4, 3.2e-4, 2e-4],
                    20.0,
                    |_, _| {},
                );
            }
        }
    }
}

/// Blocks of honey and of liquids up to a hundred times as thick that slump: with the steps a run takes most of their friction is
/// left to the end of the step. On a slippery floor and between two planes without friction each component of the velocity
/// has a diagonal of its own.
#[test]
fn thick_liquids_step_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let honey = thick::Block { cells: 24, ..thick::Block::of(10.0) };
    for p in precisions(&ctx) {
        for (what, block, st) in [
            ("honey", honey, Settings::default()),
            ("a hundred times as thick, on a slippery floor", thick::Block { mu: 1000.0, slippery: true, ..honey }, Settings::default()),
            (
                "in thin cells, between two planes, backward Euler",
                thick::Block { mu: 100.0, grade: 30.0, deep: 0.02, ..honey },
                Settings { time_scheme: TimeScheme::Euler, ..Settings::default() },
            ),
            ("two outer iterations, a second solve", honey, Settings { outer_iterations: 2, correctors: 2, non_orth_correctors: 1, ..Settings::default() }),
        ] {
            let make = |p: Precision| {
                let mut s = block.start();
                s.settings = tight(Settings { phases: s.settings.phases, gravity: s.settings.gravity, ..st }, p);
                s
            };
            // weight, pressure and friction nearly balance in liquids that move this slowly, which costs 32-bit numbers a digit
            compare_scaled(&format!("thick liquid, {what}"), &ctx, &make, p, &[2e-3, 2.4e-3, 4e-3, 6e-3, 8e-3, 1e-2, 1e-2], 15.0, |_, _| {});
        }
    }
}

/// Water and a thick liquid over thin layers: over a steep ridge, where the mesh is poor, and as a dam that breaks on a slippery
/// floor, where the components of the velocity have diagonals of their own also between a crushed cell and a much larger one.
#[test]
fn thick_liquids_over_thin_layers_step_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    if !precisions(&ctx).contains(&p) {
        return;
    }
    let dam = |settings: Settings| {
        let mesh = crushed::Stack { layer: Some(1e-3), lean: 0.0, bump: 0.0, pushed: 0.0 }.mesh();
        let bcs = [("inlet", FreeSurfaceBc::Slip), ("outlet", FreeSurfaceBc::Slip), ("floor", FreeSurfaceBc::Slip), ("roof", FreeSurfaceBc::Atmosphere(0.0))];
        let mut s = TwoPhase::new(mesh, &bcs, Settings { gravity: [0.0, -9.81, 0.0], ..settings }).unwrap();
        s.set_water(|x| x[0] < 1.0 && x[1] < 0.6);
        s
    };
    for (mu_water, dt) in [(1e-3, 1e-3), (100.0, 5e-3)] {
        // what two solves leave of an error grows fifteenfold in the thick dam before it dies out: solve further there
        let settings = Settings { pressure_tolerance: 1e-14, ..tight(Settings { phases: Phases { mu_water, ..Phases::water_air() }, ..Settings::default() }, p) };
        let ridge = |_: Precision| slanted::ridge(0.5, 1e-3, -0.5, settings);
        assert!(ridge(p).m.poor);
        compare(&format!("ridge, {mu_water} Pa·s"), &ctx, &ridge, p, &[0.4, 0.5, 0.6, 0.7, 0.7, 0.4].map(|x| x * dt));
        let dam = |_: Precision| dam(settings);
        assert!(!dam(p).m.lopsided.is_empty());
        compare(&format!("dam on a slippery floor, {mu_water} Pa·s"), &ctx, &dam, p, &[1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.0, 1.0].map(|x| x * dt));
    }
}

/// A block of water that falls over a folded cell.
#[test]
fn water_falls_over_a_folded_cell() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let make = |p: Precision| {
            let mut s = folded::open_box(folded::FOLDS[1], tighter(p));
            s.set_water(|x| x[0] < 0.05 && x[1] < 0.12);
            s
        };
        compare("water over a folded cell", &ctx, &make, p, &[1e-3; 8]);
    }
}

// ---- the dam break --------------------------------------------------------------------------------------------

fn dam_break(p: Precision, settings: Settings) -> TwoPhase {
    let a = 0.05715;
    let (nx, ny) = (36, 15);
    let (lx, ly) = (6.0 * a, 2.5 * a);
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [lx, ly], lx / nx as f64)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, tight(settings, p)).unwrap();
    s.set_water(|x| x[0] < a && x[1] < 2.0 * a);
    s
}

#[test]
fn dam_break_euler_and_bdf2() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let make = |p: Precision| dam_break(p, Settings { time_scheme: scheme, ..Settings::default() });
            // a few steps from the column at rest: the first step of BDF2 is Euler's
            compare(&format!("dam break {scheme:?}"), &ctx, &make, p, &[1e-3; 8]);
        }
    }
}

#[test]
fn dam_break_with_a_changing_step() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let make = |p: Precision| dam_break(p, Settings { time_scheme: TimeScheme::Bdf2, ..Settings::default() });
        compare("dam break BDF2, changing step", &ctx, &make, p, &[5e-4, 5e-4, 8e-4, 1.2e-3, 1.2e-3, 7e-4, 1e-3, 1e-3]);
    }
}

#[test]
fn dam_break_predictor_correctors_and_outer_iterations() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let cases: [(&str, Settings); 4] = [
            ("predictor", Settings { momentum_predictor: true, ..Settings::default() }),
            ("2 correctors", Settings { correctors: 2, ..Settings::default() }),
            ("outer iterations 2, relax 0.7, predictor", Settings { outer_iterations: 2, relax_u: 0.7, momentum_predictor: true, ..Settings::default() }),
            ("outer iterations 3 without predictor", Settings { outer_iterations: 3, ..Settings::default() }),
        ];
        for (what, st) in cases {
            let make = |p: Precision| dam_break(p, st);
            compare(&format!("dam break, {what}"), &ctx, &make, p, &[1e-3; 6]);
        }
    }
}

#[test]
fn dam_break_with_alpha_substeps_and_the_other_gradient_limiters() {
    let Some(ctx) = device() else { return };
    use fluidcraft_fv::vof::inter::GradientLimiter;
    for p in precisions(&ctx) {
        for (what, st) in [
            ("4 α sub-steps at a large step", Settings { alpha_substeps: 4, ..Settings::default() }),
            ("limited gradient always", Settings { gradient_limiter: GradientLimiter::Always, ..Settings::default() }),
            ("gradient unlimited", Settings { gradient_limiter: GradientLimiter::Off, ..Settings::default() }),
        ] {
            let make = |p: Precision| dam_break(p, st);
            compare(&format!("dam break, {what}"), &ctx, &make, p, &[2e-3; 5]);
        }
    }
}

#[test]
fn non_orthogonal_correctors_on_a_distorted_mesh() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (shape, distort) in [(CellShape::Hex, 0.15), (CellShape::Poly, 0.1)] {
            let make = |p: Precision| {
                let mut s = tank2(14, 14, 1.0, 1.0, shape, distort, true, tight(Settings { non_orth_correctors: 2, ..Settings::default() }, p));
                s.set_water(|x| x[0] < 0.4 && x[1] < 0.6);
                s
            };
            compare(&format!("non-orthogonal correctors on {shape:?} distort {distort}"), &ctx, &make, p, &[2e-3; 6]);
        }
    }
}

// ---- waves -----------------------------------------------------------------------------------------------------

fn sloshing(p: Precision, settings: Settings) -> TwoPhase {
    let mut s = tank2(24, 16, 2.0, 1.0, CellShape::Hex, 0.0, false, tight(settings, p));
    // a standing wave of the first mode, 4 cm high, in a tank 2 m long
    s.set_water(|x| x[1] < 0.5 + 0.04 * (std::f64::consts::PI * x[0] / 2.0).cos());
    s
}

#[test]
fn standing_wave_euler_and_bdf2() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let make = |p: Precision| sloshing(p, Settings { time_scheme: scheme, ..Settings::default() });
            // with the plain gravity flux a surface that is not level drives air currents of 0.4 m/s from the set-up alone
            // (the level gravity is for that), the first steps are far from balanced, and a pressure solve to a normalised
            // residual of 2e-6 of a matrix whose coefficients differ by 800 leaves the water's pressure off by a
            // smooth ~1 % that differs between solvers (the CPU's α is 1.001 where the device's solve left less
            // divergence): fifty times the usual limit in 32-bit numbers (a smoke test of the 32-bit program: the 64-bit rows are the exact check)
            compare_scaled(&format!("standing wave {scheme:?}"), &ctx, &make, p, &[0.01; 15], 50.0, |_, _| {});
        }
    }
}

// ---- three dimensions --------------------------------------------------------------------------------------------

#[test]
fn three_dimensional_dam_break() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let make = |p: Precision| {
            let mut s = tank3([10, 8, 6], [1.0, 0.8, 0.6], true, tight(Settings::default(), p));
            s.set_water(|x| x[0] < 0.35 && x[1] < 0.45);
            s
        };
        compare("3D dam break", &ctx, &make, p, &[4e-3; 6]);
    }
}

// ---- the state goes to the device and back; what the device refuses; the host's cost -----------------------------

#[test]
fn state_round_trip_between_cpu_and_device() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
        let settings = Settings { time_scheme: scheme, ..Settings::default() };
        // a reference that runs 10 steps on the CPU; another that runs 3 on the CPU, 4 on the device, 3 on the CPU again
        let mut r = dam_break(p, settings);
        let dts = [1e-3, 1e-3, 1.5e-3, 1e-3, 1.2e-3, 1e-3, 8e-4, 1e-3, 1e-3, 1e-3];
        for &dt in &dts {
            r.step(dt);
        }
        let mut s = dam_break(p, settings);
        for &dt in &dts[..3] {
            s.step(dt);
        }
        let mut g = gpu_for(&ctx, &s, p);
        for &dt in &dts[3..7] {
            g.step(dt);
        }
        assert!((g.time() - s.time - dts[3..7].iter().sum::<f64>()).abs() < 1e-15);
        assert_eq!(g.has_previous_level(), scheme == TimeScheme::Bdf2);
        g.to_host(&mut s).unwrap();
        assert!((s.time - dts[..7].iter().sum::<f64>()).abs() < 1e-15, "time {}", s.time);
        assert_eq!(s.previous_level().is_some(), scheme == TimeScheme::Bdf2);
        // loading the host's state back changes nothing the next steps could see
        g.load(&s).unwrap();
        assert!((g.time() - s.time).abs() < 1e-15);
        for &dt in &dts[7..] {
            s.step(dt);
        }
        let mut worst: f64 = 0.0;
        for (a, b) in [(&s.alpha.cells, &r.alpha.cells), (&s.u[0].cells, &r.u[0].cells), (&s.u[1].cells, &r.u[1].cells), (&s.p_rgh.cells, &r.p_rgh.cells), (&s.flux, &r.flux)] {
            worst = worst.max(maxdiff(a, b, 1.0));
        }
        println!("round trip CPU → device → CPU, {scheme:?}: the state after 10 steps differs from the CPU's by {worst:.1e}; mass error {:.1e}", s.mass_error());
        assert!(worst < 1e-8, "{scheme:?}: {worst}");
        assert!((s.mass_error() - r.mass_error()).abs() < 1e-12);
        assert!(s.pressure_iterations_total > 0);
    }
}

#[test]
fn what_the_device_does_not_have_is_refused_by_name() {
    let Some(ctx) = device() else { return };
    let case = |settings: Settings| {
        let mut s = dam_break(Precision::F32, settings);
        s.set_water(|x| x[0] < 0.05);
        s
    };
    let refused = |s: &TwoPhase, what: &str| {
        let e = GpuTwoPhase::new(&ctx, s, Precision::F32).err().unwrap_or_else(|| panic!("{what}: the device took the case"));
        println!("{what}: {e}");
        assert!(e.to_lowercase().contains(&what.to_lowercase()), "{what}: the refusal does not name it: {e}");
    };
    // the level gravity needs its device module: without one in the options the case is refused by name, with the
    // default options (GpuLevelGravity) it is taken
    let mut s = dam_break(Precision::F32, Settings::default());
    s.settings.level_gravity = true;
    let e = GpuTwoPhase::with_options(&ctx, &s, Precision::F32, GpuTwoPhaseOptions { level_gravity: None, ..GpuTwoPhaseOptions::default() })
        .err()
        .expect("level gravity without its module");
    assert!(e.to_lowercase().contains("level gravity"), "{e}");
    assert!(GpuTwoPhase::new(&ctx, &s, Precision::F32).is_ok());
    // the plain gravity flux case is taken
    assert!(GpuTwoPhase::new(&ctx, &case(Settings { level_gravity: false, ..Settings::default() }), Precision::F32).is_ok());
    let base = Settings { level_gravity: false, ..Settings::default() };
    // the damping zones and the frame's acceleration are on the device (gpu_twophase_kcs.rs checks them)
    let mut s = case(base);
    s.add_damping_zone(fluidcraft_fv::vof::inter::DampingZone { start: [0.2, 0.0, 0.0], direction: [1.0, 0.0, 0.0], length: 0.1, strength: 1.0 });
    s.set_frame_acceleration([0.0, 0.0, 1.0]);
    assert!(GpuTwoPhase::new(&ctx, &s, Precision::F32).is_ok());
    let mut s = case(base);
    s.mesh_flux[0] = 1e-3;
    refused(&s, "moving mesh");
    let mut s = case(base);
    s.liquid_outside = true;
    refused(&s, "liquid outside");
    // the model of the turbulence: only k-ω SST
    let mut s = case(base);
    let r = s.enable_turbulence(fluidcraft_fv::turbulence::Model::SpalartAllmaras, fluidcraft_fv::turbulence::WallTreatment::AllYPlus, fluidcraft_fv::turbulence::Inflow { k: 1e-4, omega: 10.0 }, &[]);
    if r.is_ok() {
        refused(&s, "turbulence");
    }
}

#[test]
fn host_cost_of_a_step() {
    let Some(ctx) = device() else { return };
    let p = Precision::F32;
    // The host's work per step: one submission and one wait for the phase fraction (with everything before it: the old levels,
    // the boundary values, the Courant numbers), one for the momentum predictor's three solves when it is on, and for each
    // pressure solve one (CG: the assembly of the corrector before the first block of iterations and the correction and the
    // report after the last, in the same submissions) or two (the multigrid cycle reads the coarsest matrix back first). A
    // read-back is a submission's wait: the convergence scalars of the solves and the control block of the phase
    // fraction, nothing else is read inside the corrector loop.
    for (what, method, per_solve) in [("Jacobi CG", DeviceMethod::Pcg, 1u64), ("CG with the multigrid cycle", DeviceMethod::PcgAmg(amg()), 2)] {
        for (cfg, settings, solves, predictor) in [
            ("3 correctors", Settings::default(), 3u64, 0u64),
            ("1 corrector", Settings { correctors: 1, ..Settings::default() }, 1, 0),
            ("2 correctors, predictor", Settings { correctors: 2, momentum_predictor: true, ..Settings::default() }, 2, 1),
            ("2 correctors, 1 non-orthogonal corrector", Settings { correctors: 2, non_orth_correctors: 1, ..Settings::default() }, 4, 0),
        ] {
            // the production tolerances: the solves stop on the relative drop
            let mut s = dam_break(p, Settings { level_gravity: false, ..settings });
            s.settings.pressure_tolerance = 1e-7;
            s.settings.corrector_rel_tol = 0.01;
            s.settings.predictor_rel_tol = 0.01;
            s.settings.pressure_final_rel_tol = 0.01;
            let dev = dev_for(&ctx, &s.m, p);
            let mut g = GpuTwoPhase::from_device(dev, &s, GpuTwoPhaseOptions { pressure: method, ..GpuTwoPhaseOptions::default() }).unwrap();
            // the first steps learn how many iterations each solve needs (and plan the α sub-steps)
            for _ in 0..8 {
                g.step(1e-3);
            }
            let (mut submits, mut reads, mut steps) = (0u64, 0u64, vec![]);
            let n = 8;
            for _ in 0..n {
                let before = gpu::stats();
                let iterations = g.step(1e-3).pressure_iterations;
                let d = gpu::stats().since(before);
                submits += d.submits;
                reads += d.readbacks;
                steps.push((iterations, d.submits));
            }
            // a solve whose iterations came out more than a block longer than the step before's costs one more
            let ideal = 1 + predictor + per_solve * solves;
            println!("{what}, {cfg}: {:.2} submissions and {:.2} read-backs per step on average ({ideal} when every solve's first block is enough); iterations and submissions {steps:?}", submits as f64 / n as f64, reads as f64 / n as f64);
            if solves > 1 {
                assert!(submits <= (ideal + 1) * n, "{what}, {cfg}: {submits} submissions in {n} steps");
            } else {
                // The only solve of a step, taken no further than a hundredth, is long in one step and short in the next (29 and 17 iterations).
                // Its first block holds what the step before took and an eighth more: where that is enough it costs one submission.
                for w in steps.windows(2) {
                    let enough = w[1].0 <= w[0].0 + 1 + w[0].0 / 8;
                    assert!(w[1].1 <= if enough { ideal } else { ideal + 5 }, "{what}, {cfg}: {steps:?}");
                }
            }
            assert_eq!(submits, reads, "{what}, {cfg}: every submission is waited for once, and none else");
        }
    }
}

/// What the plans of a step do per kernel (`gpu::kernel_stats`, the counts of the dispatches the solver encodes, not the solves' own): the
/// least-squares matrices are the mesh's, kept; the pressure matrix's coefficients are assembled once for the
/// correctors of an outer iteration, not once for each; the other settings of the step give the same answer.
#[test]
fn the_step_assembles_what_does_not_change_once() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let counts = |correctors: usize, kept: bool, slanted: bool| -> (HashMap<&'static str, u64>, Vec<f64>) {
        let settings = Settings { correctors, non_orth_correctors: 1, level_gravity: false, ..Settings::default() };
        let s = if slanted { slanted::basin(12, slanted::WAVY, 0.05, tight(settings, p)) } else { dam_break(p, settings) };
        let mut dev = dev_for(&ctx, &s.m, p);
        dev.lsq_kept = kept;
        let mut g = GpuTwoPhase::from_device(dev, &s, GpuTwoPhaseOptions { pressure: DeviceMethod::PcgAmg(amg()), ..GpuTwoPhaseOptions::default() }).unwrap();
        for _ in 0..2 {
            g.step(1e-3);
        }
        // the geometry made again in place changes nothing
        g.refresh_geometry().unwrap();
        gpu::reset_kernel_stats();
        g.step(1e-3);
        let stats = gpu::kernel_stats().into_iter().map(|(n, k)| (n, k.dispatches)).collect();
        (stats, g.velocity().unwrap().concat())
    };
    let n = |c: &HashMap<&'static str, u64>, k: &str| c.get(k).copied().unwrap_or(0);
    let (c1, v1) = counts(1, true, false);
    let (c3, v3) = counts(3, true, false);
    let (c3_made, v3_made) = counts(3, false, false);
    println!("1 corrector: {c1:?}\n3 correctors: {c3:?}");
    // the coefficients of the Laplacian of the pressure: once for the step's outer iteration, whatever the correctors
    assert_eq!(n(&c1, "k_lap_int"), n(&c3, "k_lap_int"), "the pressure matrix's coefficients are assembled once");
    assert!(n(&c3, "k_lap_int") >= 1);
    // what the correctors repeat: the correction, and not the gradients of the momentum matrices
    assert_eq!(n(&c3, "k_grad_lsi"), n(&c1, "k_grad_lsi"));
    assert!(n(&c3, "k_tp_recon_i") > n(&c1, "k_tp_recon_i"));
    // what the lines between the centres miss only where cells slant: at the start and before every solve but the first, two solves
    // a corrector; the push of the walls in it before every solve
    let askew = ["k_tp_straight", "k_tp_net", "k_tp_push", "k_tp_askew", "k_tp_ahead"];
    for k in askew {
        assert_eq!(n(&c3, k), 0, "{k} has nothing to do on straight cells");
    }
    let (slanted, _) = counts(3, true, true);
    assert_eq!(askew.map(|k| n(&slanted, k)), [6, 6, 6, 6, 1]);
    // the kept matrices and areas are used, and the old kernels are not
    for k in ["k_grad_ls", "k_tp_recon"] {
        assert_eq!(n(&c3, k), 0, "{k} makes in every call what the mesh keeps");
        assert_eq!(n(&c1, k), 0, "{k} makes in every call what the mesh keeps");
    }
    // switched off: the old kernels, the same number of gradients, and the same answer
    assert_eq!(n(&c3_made, "k_grad_lsi") + n(&c3_made, "k_grad_lsl"), 0);
    assert_eq!(n(&c3_made, "k_grad_ls"), n(&c3, "k_grad_lsi") + n(&c3, "k_grad_lsl"));
    assert_eq!((n(&c3_made, "k_tp_recon_i"), n(&c3_made, "k_tp_recon")), (0, n(&c3, "k_tp_recon_i")));
    let d = maxdiff(&v3, &v3_made, 0.1);
    println!("kept against made matrices: {d:.1e}; 1 against 3 correctors differ by {:.1e}", maxdiff(&v1, &v3, 0.1));
    assert!(d < 1e-9, "{d}");
}

#[test]
fn a_profiled_step_gives_the_answer_of_a_merged_one() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    // `profile` splits the step into waited phases (for the timings of the bench); the numbers must not change
    let water = dam_break(p, Settings { time_scheme: TimeScheme::Bdf2, correctors: 2, momentum_predictor: true, ..Settings::default() });
    let honey = thick::Block { cells: 24, ..thick::Block::of(10.0) }.start();
    for (what, s, dt, thick) in [("water", water, 1e-3, false), ("honey", honey, 5e-3, true)] {
        let mut merged = gpu_for(&ctx, &s, p);
        let mut split = gpu_for(&ctx, &s, p);
        split.profile = true;
        for _ in 0..4 {
            let a = merged.step(dt);
            let b = split.step(dt);
            assert_eq!(a.pressure_iterations, b.pressure_iterations);
            assert_eq!((a.max_speed, a.continuity), (b.max_speed, b.continuity));
        }
        let (a, b) = (merged.velocity().unwrap(), split.velocity().unwrap());
        let mut off = vec![maxdiff(&a[0], &b[0], 0.1), maxdiff(&a[1], &b[1], 0.1)];
        off.push(maxdiff(&merged.alpha_cells().unwrap(), &split.alpha_cells().unwrap(), 1.0));
        off.push(maxdiff(&merged.pressure().unwrap(), &split.pressure().unwrap(), 1.0));
        let worst = off.into_iter().fold(0.0, f64::max);
        println!("{what}, profiled against merged steps: {worst:.1e}");
        assert!(worst < 1e-10, "{worst}");
        let t = split.phase_times();
        assert!(t.alpha > 0.0 && t.alpha.is_finite());
        assert_eq!(t.friction > 0.0, thick);
        assert_eq!(merged.phase_times().alpha, 0.0);
    }
}

// ---- the k-ω SST model ---------------------------------------------------------------------------------------------

/// The dam break with the model on its walls.
fn dam_break_sst(p: Precision, treatment: WallTreatment) -> TwoPhase {
    let mut s = dam_break(p, Settings::default());
    s.enable_turbulence(Model::KOmegaSst, treatment, Inflow { k: 1e-4, omega: 40.0 }, &[]).unwrap();
    s
}

/// One fluid flowing along a flat plate (the TMR case of `vof_turbulence`, coarse): the model, the wall treatment's viscosity
/// of the faces and the transport of k and ω against the flux, from the freestream.
fn plate(p: Precision, mesh: fluidcraft_mesh::PolyMesh, treatment: WallTreatment) -> TwoPhase {
    let phases = Phases { rho_water: 1.0, rho_air: 1.0, mu_water: common::NU, mu_air: common::NU };
    let settings = tight(Settings { phases, gravity: [0.0; 3], ..Settings::default() }, p);
    let bcs = [
        ("inlet", FreeSurfaceBc::Inlet { velocity: [1.0, 0.0, 0.0], alpha: 1.0 }),
        ("outlet", FreeSurfaceBc::Atmosphere(0.0)),
        ("plate", FreeSurfaceBc::Wall([0.0; 3])),
        ("top", FreeSurfaceBc::Slip),
        ("ahead", FreeSurfaceBc::Slip),
    ];
    let names: Vec<String> = mesh.patches().iter().map(|p| p.name.clone()).collect();
    let bcs: Vec<_> = bcs.into_iter().filter(|(n, _)| names.iter().any(|m| m == n)).collect();
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_water(|_| true);
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, common::tmr_freestream(), &[]).unwrap();
    s
}

#[test]
fn sst_on_a_flat_plate() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let cases: [(&str, fluidcraft_mesh::PolyMesh, WallTreatment); 2] = [
            ("low y+", common::block_plate(24, 32), WallTreatment::LowYPlus),
            ("wall law, y+ 40", common::tmr_mesh(6, 24, 14, 40.0), WallTreatment::AllYPlus),
        ];
        for (what, mesh, treatment) in cases {
            let make = |p: Precision| plate(p, mesh.clone(), treatment);
            compare(&format!("SST flat plate, {what}"), &ctx, &make, p, &[0.02; 6]);
        }
    }
}

#[test]
fn sst_under_a_free_surface() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for (what, treatment) in [("wall law", WallTreatment::AllYPlus), ("low y+", WallTreatment::LowYPlus)] {
            let make = |p: Precision| dam_break_sst(p, treatment);
            compare(&format!("dam break with SST, {what}"), &ctx, &make, p, &[1e-3; 6]);
        }
        // BDF2 for the flow, Euler for the model (as the CPU), and the predictor with outer iterations
        let make = |p: Precision| {
            let mut s = dam_break(p, Settings { momentum_predictor: true, outer_iterations: 2, relax_u: 0.8, ..Settings::default() });
            s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow { k: 1e-4, omega: 40.0 }, &[]).unwrap();
            s
        };
        compare("dam break with SST, predictor, 2 outer iterations", &ctx, &make, p, &[1e-3; 5]);
    }
}

#[test]
fn sst_state_goes_to_the_device_and_back() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let make = |p: Precision| dam_break_sst(p, WallTreatment::AllYPlus);
    let tc = transport_controls(p);
    let step = |s: &mut TwoPhase| with_transport_controls(tc, || s.step(1e-3));
    let mut r = make(p);
    for _ in 0..8 {
        step(&mut r);
    }
    let mut s = make(p);
    for _ in 0..3 {
        step(&mut s);
    }
    let mut g = gpu_for(&ctx, &s, p);
    g.turb.as_mut().unwrap().controls = tc;
    for _ in 0..3 {
        g.step(1e-3);
    }
    g.to_host(&mut s).unwrap();
    for _ in 0..2 {
        step(&mut s);
    }
    let (a, b) = (s.turbulence.as_ref().unwrap(), r.turbulence.as_ref().unwrap());
    let d = maxdiff(a.k().unwrap(), b.k().unwrap(), 1e-300).max(maxdiff(&a.omega().unwrap(), &b.omega().unwrap(), 1e-300)).max(maxdiff(a.nut(), b.nut(), 1e-300));
    let du = maxdiff(&s.u[0].cells, &r.u[0].cells, 1.0);
    println!("SST round trip CPU → device → CPU: k, ω, ν_t differ by {d:.1e}, u by {du:.1e}");
    assert!(d < 1e-8 && du < 1e-8, "{d} {du}");
    // a case with a model does not load into a device without one and the other way round
    let plain = dam_break(p, Settings::default());
    assert!(g.load(&plain).is_err());
}

// ---- the same comparisons with the level gravity on (GpuLevelGravity, the CPU's `level_gravity_flux`) ----------------
#[test]
fn level_gravity_still_water_stays_still() {
    level(still_water_stays_still);
}

#[test]
fn level_gravity_hydrostatic_column_with_an_atmosphere() {
    level(hydrostatic_column_with_an_atmosphere);
}

#[test]
fn level_gravity_hydrostatic_outlet_and_slip_walls() {
    level(hydrostatic_outlet_and_slip_walls);
}

#[test]
fn level_gravity_channel_with_an_inlet_level_and_a_hydrostatic_outlet() {
    level(channel_with_an_inlet_level_and_a_hydrostatic_outlet);
}

#[test]
fn level_gravity_dam_break_euler_and_bdf2() {
    level(dam_break_euler_and_bdf2);
}

#[test]
fn level_gravity_dam_break_with_a_changing_step() {
    level(dam_break_with_a_changing_step);
}

#[test]
fn level_gravity_standing_wave_euler_and_bdf2() {
    level(standing_wave_euler_and_bdf2);
}

#[test]
fn level_gravity_three_dimensional_dam_break() {
    level(three_dimensional_dam_break);
}

#[test]
fn level_gravity_sst_under_a_free_surface() {
    level(sst_under_a_free_surface);
}

// ---- the same comparisons with the mixed-precision pressure solve (64-bit CG, 32-bit multigrid cycle) -----------------------
// The linear tolerances are the 64-bit ones (`tight`: 1e-13), the limits on the fields the 64-bit comparisons': the mixed solve
// reaches the tolerance, so the steps agree with the CPU's as the 64-bit cycle's do.

#[test]
fn mixed_still_water_stays_still() {
    mixed(still_water_stays_still);
}

#[test]
fn mixed_hydrostatic_column_with_an_atmosphere() {
    mixed(hydrostatic_column_with_an_atmosphere);
}

#[test]
fn mixed_hydrostatic_outlet_and_slip_walls() {
    mixed(hydrostatic_outlet_and_slip_walls);
}

#[test]
fn mixed_channel_with_an_inlet_level_and_a_hydrostatic_outlet() {
    mixed(channel_with_an_inlet_level_and_a_hydrostatic_outlet);
}

#[test]
fn mixed_dam_break_euler_and_bdf2() {
    mixed(dam_break_euler_and_bdf2);
}

#[test]
fn mixed_dam_break_with_a_changing_step() {
    mixed(dam_break_with_a_changing_step);
}

#[test]
fn mixed_dam_break_predictor_correctors_and_outer_iterations() {
    mixed(dam_break_predictor_correctors_and_outer_iterations);
}

#[test]
fn mixed_non_orthogonal_correctors_on_a_distorted_mesh() {
    mixed(non_orthogonal_correctors_on_a_distorted_mesh);
}

#[test]
fn mixed_standing_wave_euler_and_bdf2() {
    mixed(standing_wave_euler_and_bdf2);
}

#[test]
fn mixed_three_dimensional_dam_break() {
    mixed(three_dimensional_dam_break);
}

#[test]
fn mixed_sst_under_a_free_surface() {
    mixed(sst_under_a_free_surface);
}

#[test]
fn mixed_level_gravity_dam_break_euler_and_bdf2() {
    level(|| mixed(dam_break_euler_and_bdf2));
}

#[test]
fn mixed_level_gravity_standing_wave_euler_and_bdf2() {
    level(|| mixed(standing_wave_euler_and_bdf2));
}

/// The host's cost of a step with the mixed solve is the 64-bit multigrid solve's: the same submissions and read-backs (two per
/// pressure solve whose first block of iterations is enough, one for the phase fraction, one for the predictor's), and the same
/// iterations of the solves, with the production tolerances (relative drops of 0.01).
#[test]
fn mixed_host_cost_of_a_step() {
    let Some(ctx) = device() else { return };
    if !ctx.f64 {
        println!("needs 64-bit floats: skipped");
        return;
    }
    let p = Precision::F64;
    for (cfg, settings, solves, predictor) in [
        ("3 correctors", Settings::default(), 3u64, 0u64),
        ("2 correctors, predictor", Settings { correctors: 2, momentum_predictor: true, ..Settings::default() }, 2, 1),
        ("2 correctors, 1 non-orthogonal corrector", Settings { correctors: 2, non_orth_correctors: 1, ..Settings::default() }, 4, 0),
    ] {
        let mut rows = Vec::new();
        for method in [DeviceMethod::PcgAmg(amg()), DeviceMethod::PcgAmgMixed(amg())] {
            let mut s = dam_break(p, Settings { level_gravity: false, ..settings });
            s.settings.pressure_tolerance = 1e-9;
            s.settings.corrector_rel_tol = 0.01;
            s.settings.predictor_rel_tol = 0.01;
            s.settings.pressure_final_rel_tol = 0.01;
            let dev = dev_for(&ctx, &s.m, p);
            let mut g = GpuTwoPhase::from_device(dev, &s, GpuTwoPhaseOptions { pressure: method, ..GpuTwoPhaseOptions::default() }).unwrap();
            for _ in 0..8 {
                g.step(1e-3);
            }
            let (mut submits, mut reads, mut iterations) = (0u64, 0u64, 0usize);
            let n = 8;
            for _ in 0..n {
                let before = gpu::stats();
                iterations += g.step(1e-3).pressure_iterations;
                let d = gpu::stats().since(before);
                submits += d.submits;
                reads += d.readbacks;
            }
            let ideal = 1 + predictor + 2 * solves;
            println!("{cfg}, {}: {:.2} submissions and {:.2} read-backs per step ({ideal} when every solve's first block is enough), {:.1} pressure iterations per step", if matches!(method, DeviceMethod::PcgAmg(_)) { "64-bit cycle" } else { "32-bit cycle" }, submits as f64 / n as f64, reads as f64 / n as f64, iterations as f64 / n as f64);
            assert!(submits <= (ideal + 1) * n, "{cfg}: {submits} submissions in {n} steps");
            assert_eq!(submits, reads, "{cfg}: every submission is waited for once, and none else");
            rows.push((submits, reads, iterations));
        }
        // the iterations of the solves are the 64-bit cycle's within a few, and so the host's cost
        assert!(rows[1].0 <= rows[0].0 + 2, "{cfg}: {} submissions in 8 steps against the 64-bit cycle's {}", rows[1].0, rows[0].0);
        assert!(rows[1].2 as f64 <= rows[0].2 as f64 * 1.3 + 8.0, "{cfg}: {} pressure iterations against {}", rows[1].2, rows[0].2);
    }
}
