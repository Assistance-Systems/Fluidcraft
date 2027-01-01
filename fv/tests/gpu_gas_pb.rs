// SPDX-License-Identifier: AGPL-3.0-or-later
//! The pressure-based gas on the device (`GpuSimple` of a solver with `Simple::enable_compressible`) against the CPU's
//! (`Simple::iterate`, `Simple::step`): the same start, every linear solve of both taken to the same tight tolerance, the
//! residuals and the fields (velocity, pressure, temperature, density, face flux and mass flux) compared after every outer
//! iteration or time step (64-bit numbers: 1e-8; 32-bit: 1e-3), for steady and for transient runs (Euler, BDF2, a changed
//! time step), for a heated duct, a converging nozzle with Sutherland's viscosity, Couette flow with friction heating and the
//! sound wave of a closed tube, from a restart in either direction, and the cases the device refuses (named). Skipped (with a
//! message) where there is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_gas_pb -- --test-threads=1`.
//!
//! The two solvers' linear solvers differ (the CPU's DILU-BiCGStab, the device's Jacobi-BiCGStab for the pressure equation of a
//! gas, which is not symmetric), so both solve every system to the same tight tolerance: the answers agree to a few times it.
#![cfg(feature = "gpu")]

use fluidcraft_case::gas::Viscosity;
use fluidcraft_case::species::{ideal_gas_density, library_gas, GasProperties};
use fluidcraft_fv::density::{Compressible, Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple, StepReport};
use fluidcraft_fv::solve::Controls;
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::{grad, FvMesh};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

#[path = "common/crushed.rs"]
mod crushed;
#[path = "common/draught.rs"]
mod draught;

const P0: f64 = 101_325.0;
const T0: f64 = 300.0;
const MU_AIR: f64 = 1.8e-5;
const PRANDTL: f64 = 0.71;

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

/// The device solver for `s` (the compiled kernels shared between cases), its linear solves as the CPU's.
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
    g.options = GpuSimpleOptions::default();
    g.linear = s.linear;
    // (the turbulence equations' solves as tight as the 64-bit CPU's, whatever the device's numbers are)
    if let Some(t) = g.turb.as_mut() {
        t.controls = transport_controls(p);
    }
    g
}

/// The turbulence equations' solves: tighter than the flow's (their matrices hold values over many orders of magnitude).
fn transport_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-18, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 1e-7, rel_tol: 0.0, max_iter: 400 },
    }
}

/// A CPU run (always in 64-bit numbers) with the turbulence equations' solves as tight as the device's.
fn cpu<R>(f: impl FnOnce() -> R) -> R {
    turbulence::with_transport_controls(transport_controls(Precision::F64), f)
}

/// The linear solves of the solver (momentum, pressure, temperature) taken to the same tolerance, whatever the device.
fn tight(s: &mut Simple, p: Precision) {
    let c = match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 6000 },
        Precision::F32 => Controls { tolerance: 2e-6, rel_tol: 0.0, max_iter: 6000 },
    };
    s.linear.momentum = c;
    s.linear.pressure = c;
    s.linear.scalar = c;
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    maxdiff_floor(a, b, 1e-300)
}

/// The largest difference over the largest value of `b`, which counts as at least `floor` (a pressure of round-off size, in a
/// flow that has not started to change it, is compared with a pressure scale instead of itself).
fn maxdiff_floor(a: &[f64], b: &[f64], floor: f64) -> f64 {
    assert_eq!(a.len(), b.len(), "the lengths differ");
    let scale = b.iter().map(|v| v.abs()).fold(floor, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

/// The device's state against the CPU's: velocity (all components against the largest of any component), pressure,
/// volume flux, temperature, density and mass flux (each over the largest value of the CPU's).
#[derive(Clone, Copy, Default, Debug)]
struct Diff {
    u: f64,
    p: f64,
    flux: f64,
    t: f64,
    r: f64,
    mass: f64,
    /// The turbulence model's k, ω and ν_t: the largest of their differences (zero without a model).
    turb: f64,
}

impl Diff {
    fn max(self, o: Diff) -> Diff {
        Diff {
            u: self.u.max(o.u),
            p: self.p.max(o.p),
            flux: self.flux.max(o.flux),
            t: self.t.max(o.t),
            r: self.r.max(o.r),
            mass: self.mass.max(o.mass),
            turb: self.turb.max(o.turb),
        }
    }
}

fn field_diff(s: &Simple, g: &GpuSimple, p: Precision) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let d = s.density.as_ref().unwrap();
    Diff {
        u: du,
        // (a pressure of round-off size, in a flow that has not started to change it, is compared with a pressure scale)
        p: maxdiff_floor(&g.pressure().unwrap(), &s.p.cells, if p == Precision::F64 { 1e-6 } else { 1e-3 } * scale * scale),
        flux: maxdiff(&g.face_flux().unwrap(), &s.flux),
        t: maxdiff(&g.temperature().unwrap(), &s.scalars[0].field.cells),
        r: maxdiff(&g.density_ratio().unwrap(), &d.cells),
        mass: maxdiff(&g.mass_flux().unwrap(), &d.mass_flux),
        turb: match (s.turbulence.as_ref(), g.turb.as_ref()) {
            (Some(t), Some(tg)) => maxdiff(&tg.k.cells.download().unwrap(), t.k().unwrap())
                .max(maxdiff(&tg.omega.cells.download().unwrap(), &t.omega().unwrap()))
                .max(maxdiff(&tg.eddy_viscosity().unwrap(), t.nut())),
            _ => 0.0,
        },
    }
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
        Precision::F32 => Tol { res: 2e-2, floor: 5e-5, fields: 1e-3 },
    }
}

fn verbose() -> bool {
    std::env::var("GPU_PB_VERBOSE").is_ok()
}

/// Which residuals of (u, v, p, continuity, temperature) a case compares: a flow with no cross flow has round-off for the
/// residual of v (and so a residual that is a ratio of round-off, with no meaning to compare).
type Which = [bool; 5];
const ALL: Which = [true; 5];
const NO_CROSS_FLOW: Which = [true, false, true, true, true];
/// (a flow from a uniform state: the first residuals of u and p are round-off, and v is none either)
const FROM_UNIFORM: Which = [false, false, false, true, true];
const NONE: Which = [false; 5];

/// The residuals of the two solvers agree (u, v, p, continuity and the temperature's).
fn same_residuals(name: &str, when: &str, p: Precision, which: Which, rc: &Residuals, rg: &Residuals) -> f64 {
    same_residuals_but(name, when, p, which, rc, rg, 0.0)
}

/// [`same_residuals`] with the mass balance (the continuity) off by up to `balance` more.
#[allow(clippy::too_many_arguments)]
fn same_residuals_but(name: &str, when: &str, p: Precision, which: Which, rc: &Residuals, rg: &Residuals, balance: f64) -> f64 {
    let t = tol(p);
    let pairs = |r: &Residuals| [r.u[0], r.u[1], r.p, r.continuity, r.scalars];
    let mut worst = 0.0f64;
    // (where the fluxes fit together to the last digit before the pressure is solved, its residual is a ratio of round-off: 1 on the processor, 0 on a Mac)
    let compared = |k: usize| which[k] && (k != 2 || rc.continuity > 1e-12);
    for (k, (c, d)) in pairs(rc).into_iter().zip(pairs(rg)).enumerate().filter(|(k, _)| compared(*k)) {
        let floor = t.floor + if k == 3 { balance } else { 0.0 };
        worst = worst.max((c - d).abs() / (c.abs() + floor / t.res));
        let ok = (c - d).abs() <= t.res * c.abs() + floor;
        if std::env::var("GPU_PB_NOASSERT").is_ok() {
            if !ok {
                println!("  MISMATCH {name} {p:?} {when}: residual {k} (u, v, p, continuity, temperature): CPU {c:e}, device {d:e}");
            }
            continue;
        }
        assert!(ok, "{name} {p:?} {when}: residual {k} (u, v, p, continuity, temperature): CPU {c:e}, device {d:e} (all: {rc:?} / {rg:?})");
    }
    // the turbulence model's residuals (k, ω), where there is a model. They have more room, since their matrices hold values of many sizes: in 64-bit numbers
    // ω's residual is off by up to 5·10⁻⁸ of itself where the fields agree to 2·10⁻¹²
    let res = if p == Precision::F64 { 10.0 } else { 5.0 } * t.res;
    for (k, (c, d)) in rc.turbulence.into_iter().zip(rg.turbulence).enumerate().filter(|(_, (c, _))| *c != 0.0) {
        worst = worst.max((c - d).abs() / (c.abs() + t.floor / res));
        let ok = (c - d).abs() <= res * c.abs() + t.floor;
        if std::env::var("GPU_PB_NOASSERT").is_ok() {
            if !ok {
                println!("  MISMATCH {name} {p:?} {when}: turbulence residual {k} (k, omega): CPU {c:e}, device {d:e}");
            }
            continue;
        }
        assert!(ok, "{name} {p:?} {when}: turbulence residual {k} (k, omega): CPU {c:e}, device {d:e} (all: {rc:?} / {rg:?})");
    }
    worst
}

fn same_fields(name: &str, when: &str, p: Precision, slack: f64, d: &Diff) {
    let f = slack * tol(p).fields;
    // (in 32-bit numbers the eddy viscosity of a few cells in the second row on a wall, where k is a twentieth of its largest value, follows what the
    // solve of k leaves of that: 4·10⁻³ of the largest in one iteration with a card made of software, 5·10⁻³ on a Mac. It does not grow over the iterations)
    let turb = if p == Precision::F64 { 3.0 * f } else { 8.0 * f };
    let ok = d.u < f && d.p < f && d.flux < f && d.t < f && d.r < f && d.mass < f && d.turb < turb;
    if std::env::var("GPU_PB_NOASSERT").is_ok() {
        if !ok {
            println!("  MISMATCH {name} {p:?} {when}: fields differ: {d:?}");
        }
        return;
    }
    assert!(ok, "{name} {p:?} {when}: fields differ: {d:?}");
}

/// `n` outer iterations of a steady run on the CPU and on the device from the same state (after `warm` iterations of the CPU
/// alone, whose state the device then loads), compared after each.
fn compare_iterations(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, which: Which, warm: usize, n: usize) -> Diff {
    compare_iterations_slack(name, ctx, make, p, which, warm, n, (1.0, 0.0))
}

/// [`compare_iterations`] with the tolerance of the fields scaled by `slack` and the mass balance off by up to `balance` more (a mesh whose
/// cells are a thousand times longer than they are high asks more of 32-bit numbers than the others).
#[allow(clippy::too_many_arguments)]
fn compare_iterations_slack(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, which: Which, warm: usize, n: usize, (slack, balance): (f64, f64)) -> Diff {
    let mut s = make();
    tight(&mut s, p);
    for _ in 0..warm {
        cpu(|| s.iterate());
    }
    let mut g = gpu_for(ctx, &s, p);
    if warm > 0 {
        g.load(&s).unwrap_or_else(|e| panic!("{e}"));
    }
    let (mut worst, mut worst_res) = (Diff::default(), 0.0f64);
    let (mut first, mut last) = (None, None);
    for it in 0..n {
        // (32-bit numbers: each iteration goes from the state that the device had before it, on both. What the last digits grow to over many of them,
        // where a law switches or a cell is hundreds of times as long as high, is the case's own; in 64-bit numbers all of them are compared)
        if p == Precision::F32 && it > 0 {
            g.to_host(&mut s).unwrap();
        }
        let rc = cpu(|| s.iterate());
        let rg = g.iterate();
        first.get_or_insert(rc);
        last = Some(rc);
        worst_res = worst_res.max(same_residuals_but(name, &format!("iteration {it}"), p, which, &rc, &rg, balance));
        let d = field_diff(&s, &g, p);
        if verbose() {
            println!(
                "  {name} {p:?} iteration {it}: residuals CPU {:?} {:?} {:?} {:?}, device {:?} {:?} {:?} {:?}; fields {d:?}",
                rc.u[0], rc.p, rc.continuity, rc.scalars, rg.u[0], rg.p, rg.continuity, rg.scalars
            );
        }
        same_fields(name, &format!("iteration {it}"), p, slack, &d);
        worst = worst.max(d);
    }
    let (first, last) = (first.unwrap(), last.unwrap());
    println!(
        "{name} {p:?}: {n} iterations after {warm} on the CPU, {} cells, momentum residual {:.1e} -> {:.1e}, pressure {:.1e} -> {:.1e}, temperature {:.1e} -> {:.1e}; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {:.1e} p {:.1e} flux {:.1e} T {:.1e} r {:.1e} mass flux {:.1e}",
        s.m.n_cells(),
        first.u[0],
        last.u[0],
        first.p,
        last.p,
        first.scalars,
        last.scalars,
        worst.u,
        worst.p,
        worst.flux,
        worst.t,
        worst.r,
        worst.mass
    );
    worst
}

/// The two step reports agree: the time, the outer iterations, the residuals of the first and the last outer iteration and the
/// Courant number.
fn same_report(name: &str, step: usize, p: Precision, which: Which, rc: &StepReport, rg: &StepReport) -> f64 {
    assert_eq!(rc.outer_iterations, rg.outer_iterations, "{name} {p:?} step {step}: outer iterations {rc:?} / {rg:?}");
    assert!((rc.time - rg.time).abs() <= 1e-12 * rc.time.abs(), "{name} {p:?} step {step}: time {} / {}", rc.time, rg.time);
    let worst =
        same_residuals(name, &format!("step {step} first"), p, which, &rc.first, &rg.first).max(same_residuals(name, &format!("step {step} last"), p, which, &rc.last, &rg.last));
    let dco = (rc.courant - rg.courant).abs() / rc.courant.abs().max(1e-300);
    assert!(dco <= tol(p).res.max(1e-10), "{name} {p:?} step {step}: Courant number CPU {} device {}", rc.courant, rg.courant);
    worst
}

/// A hook before each step (to change the time step, say): the step number, both solvers.
type Hook<'a> = &'a dyn Fn(usize, &mut Simple, &mut GpuSimple);

fn no_hook(_: usize, _: &mut Simple, _: &mut GpuSimple) {}

/// `steps` time steps of `dt` on the CPU and on the device from the same state, `max_outer` outer iterations each (the tolerance
/// 0 makes every step run all of them); compare after each step.
#[allow(clippy::too_many_arguments)]
fn compare_steps(
    name: &str,
    ctx: &Arc<GpuContext>,
    make: &dyn Fn() -> Simple,
    p: Precision,
    which: Which,
    slack: f64,
    scheme: TimeScheme,
    dt: f64,
    steps: usize,
    max_outer: usize,
    hook: Hook,
) -> Diff {
    let mut s = make();
    s.start_transient(dt, scheme);
    tight(&mut s, p);
    let mut g = gpu_for(ctx, &s, p);
    let (mut worst, mut worst_res) = (Diff::default(), 0.0f64);
    let mut last = None;
    for step in 0..steps {
        hook(step, &mut s, &mut g);
        let rc = cpu(|| s.step(max_outer, 0.0));
        let rg = g.step(max_outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
        worst_res = worst_res.max(same_report(name, step, p, which, &rc, &rg));
        let d = field_diff(&s, &g, p);
        if verbose() {
            println!(
                "  {name} {p:?} step {step}: t {:.4e}, residuals last CPU {:?} {:?} {:?}, device {:?} {:?} {:?}; fields {d:?}",
                rc.time, rc.last.u[0], rc.last.p, rc.last.scalars, rg.last.u[0], rg.last.p, rg.last.scalars
            );
        }
        same_fields(name, &format!("step {step}"), p, slack, &d);
        worst = worst.max(d);
        last = Some(rc);
    }
    let last = last.unwrap();
    println!(
        "{name} {p:?} {scheme:?} dt {dt:.3e}: {steps} steps of {max_outer} outer iterations on {} cells, Courant {:.2}, pressure residual {:.1e} -> {:.1e}; worst deviation from the CPU: residuals {worst_res:.1e}, fields u {:.1e} p {:.1e} flux {:.1e} T {:.1e} r {:.1e} mass flux {:.1e}",
        s.m.n_cells(),
        last.courant,
        last.first.p,
        last.last.p,
        worst.u,
        worst.p,
        worst.flux,
        worst.t,
        worst.r,
        worst.mass
    );
    worst
}

// ---- the gas and the cases ----------------------------------------------------------------------------

fn air() -> GasProperties {
    library_gas("air").unwrap().properties
}

/// The gas's constants: specific gas constant R, specific heat c_p, ratio γ and the reference density ρ_ref = P0/(R T0).
fn constants() -> (f64, f64, f64, f64) {
    let a = air();
    let r = a.gas_constant();
    let cp = a.specific_heat;
    (r, cp, cp / (cp - r), ideal_gas_density(P0, a.molar_mass, T0))
}

/// Switch the solver's gas on: ideal gas of air at P0 whose temperature is scalar `t`, with the viscosity law `viscosity`.
fn make_gas(s: &mut Simple, t: usize, viscosity: ViscosityLaw) {
    let (_, cp, _, rho_ref) = constants();
    let law = Law::IdealGas { pressure: P0, temperature: Temperature::Scalar(t), gases: vec![Gas { scalar: None, props: air() }] };
    let d = VariableDensity::new(&s.m, law, viscosity, rho_ref, None);
    s.enable_variable_density(d).unwrap();
    s.enable_compressible(Compressible::new(cp, PRANDTL)).unwrap();
}

fn settings() -> Settings {
    let (_, _, _, rho_ref) = constants();
    Settings { nu: MU_AIR / rho_ref, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }
}

/// A one-dimensional duct of `n` cells, `length` long (one cell high, slip above and below), with an inlet of speed `u_in` and
/// temperature T0, an outlet at the pressure P0, heated uniformly at `heat` K/s.
fn duct(n: usize, length: f64, u_in: f64, heat: f64) -> Simple {
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [length, 0.01], 0.01)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(move |_| [u_in, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.set_velocity(|_| [u_in, 0.0, 0.0]);
    let (_, _, _, rho_ref) = constants();
    let mut spec = ScalarSpec::temperature(MU_AIR / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0));
    if heat != 0.0 {
        spec.source = Some(Arc::new(move |_| heat));
    }
    let t = s.add_scalar(spec).unwrap();
    make_gas(&mut s, t, ViscosityLaw::Constant(MU_AIR));
    s
}

/// A converging nozzle (inlet Mach number `m_in`, the flow area falling to 1 − `eps` of the inlet's over `length`), with the
/// viscosity law `viscosity` and a wall boundary layer; the outlet pressure is the isentropic one of the area ratio.
fn nozzle(nx: usize, ny: usize, grading: f64, m_in: f64, eps: f64, length: f64, viscosity: ViscosityLaw) -> Simple {
    nozzle_with(nx, ny, grading, m_in, eps, length, viscosity, None, None)
}

/// [`nozzle`] with k-ω SST (`turbulence`: its wall treatment, an inflow of 5 % turbulence and a turbulent viscosity 50 times the
/// molecular one) and/or an isothermal wall at `wall_t` K.
#[allow(clippy::too_many_arguments)]
fn nozzle_with(nx: usize, ny: usize, grading: f64, m_in: f64, eps: f64, length: f64, viscosity: ViscosityLaw, turbulence: Option<WallTreatment>, wall_t: Option<f64>) -> Simple {
    nozzle_with_wall(nx, ny, grading, m_in, eps, length, viscosity, turbulence, wall_t.map(ScalarBc::Value))
}

/// [`nozzle_with`] with any condition of the temperature on the wall.
#[allow(clippy::too_many_arguments)]
fn nozzle_with_wall(
    nx: usize,
    ny: usize,
    grading: f64,
    m_in: f64,
    eps: f64,
    length: f64,
    viscosity: ViscosityLaw,
    turbulence: Option<WallTreatment>,
    wall: Option<ScalarBc>,
) -> Simple {
    let (r, _, gamma, rho_ref) = constants();
    let h_in = 0.2;
    let bump = move |x: f64| h_in * eps * (std::f64::consts::PI * x / (2.0 * length)).sin().powi(2);
    let mut mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [length, h_in], 0.05)
        .grading([1.0, grading, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "axis", PatchKind::Symmetry)
        .build()
        .unwrap();
    let pts = mesh.points().iter().map(|p| [p[0], bump(p[0]) + p[1] * (h_in - bump(p[0])) / h_in, p[2]]).collect::<Vec<_>>();
    mesh.set_points(pts);
    let u_in = m_in * (gamma * r * T0).sqrt();
    // the exit: the isentropic pressure ratio of the area ratio (by bisection for the subsonic Mach number)
    let area_ratio = |m: f64| ((2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * m * m)).powf((gamma + 1.0) / (2.0 * (gamma - 1.0))) / m;
    let a_star = 1.0 / area_ratio(m_in);
    let target = (1.0 - eps) / a_star;
    let (mut lo, mut hi) = (1e-6, 1.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if area_ratio(mid) > target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let m_out = 0.5 * (lo + hi);
    let ratio = ((1.0 + 0.5 * (gamma - 1.0) * m_in * m_in) / (1.0 + 0.5 * (gamma - 1.0) * m_out * m_out)).powf(gamma / (gamma - 1.0));
    let p_out = (P0 * ratio - P0) / rho_ref;
    let bcs = [("inlet", FlowBc::inlet(move |_| [u_in, 0.0, 0.0])), ("outlet", FlowBc::Outlet(p_out)), ("wall", FlowBc::Wall([0.0; 3])), ("axis", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.settings.convection = fluidcraft_fv::ops::Convection::Upwind;
    s.set_velocity(|_| [u_in, 0.0, 0.0]);
    if let Some(treatment) = turbulence {
        let k = 1.5 * (0.05 * u_in).powi(2);
        s.enable_turbulence(Model::KOmegaSst, treatment, Inflow { k, omega: k / (50.0 * MU_AIR / rho_ref) }, &[]).unwrap();
    }
    let mut spec = ScalarSpec::temperature(MU_AIR / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0));
    if let Some(bc) = wall {
        spec = spec.bc("wall", bc);
    }
    let t = s.add_scalar(spec).unwrap();
    make_gas(&mut s, t, viscosity);
    s
}

/// Couette flow of the gas between plates at the temperature T0, the upper one moving at `u_wall` (friction heating, the
/// temperature of the inlet follows the exact parabola).
fn couette(nx: usize, ny: usize, u_wall: f64) -> Simple {
    let (_, cp, _, rho_ref) = constants();
    let h = 0.002;
    let rise = PRANDTL * u_wall * u_wall / (8.0 * cp);
    let t_exact = move |y: f64| T0 + 4.0 * rise * (y / h) * (1.0 - y / h);
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [0.004, h], 0.001)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [u_wall * x[1] / h, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("bottom", FlowBc::Wall([0.0; 3])),
        ("top", FlowBc::Wall([u_wall, 0.0, 0.0])),
    ];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings()).unwrap();
    s.set_velocity(|x| [u_wall * x[1] / h, 0.0, 0.0]);
    let spec = ScalarSpec::temperature(MU_AIR / rho_ref, PRANDTL, T0)
        .bc("inlet", ScalarBc::Profile(Arc::new(move |x| t_exact(x[1]))))
        .bc("bottom", ScalarBc::Value(T0))
        .bc("top", ScalarBc::Value(T0));
    let t = s.add_scalar(spec).unwrap();
    make_gas(&mut s, t, ViscosityLaw::Constant(MU_AIR));
    s
}

/// The first sound mode of a closed tube of `n` cells and the viscosity `mu`, 0.1 % of the pressure in amplitude, with the
/// isentropic temperature; returns the solver and the period of the mode.
fn tube(n: usize, length: f64, mu: f64) -> (Simple, f64) {
    let (r, _, gamma, rho_ref) = constants();
    let c = (gamma * r * T0).sqrt();
    let mesh = BlockMesh::new_2d(n, 1, [0.0, 0.0], [length, 0.01 * length], 0.01 * length)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Symmetry)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap();
    let bcs = [("left", FlowBc::Wall([0.0; 3])), ("right", FlowBc::Wall([0.0; 3])), ("bottom", FlowBc::Symmetry), ("top", FlowBc::Symmetry)];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: mu / rho_ref, alpha_u: 0.8, alpha_p: 1.0, ..Default::default() }).unwrap();
    let amp = 1e-3 * P0 / rho_ref;
    let t = s.add_scalar(ScalarSpec::temperature(mu / rho_ref, PRANDTL, T0)).unwrap();
    let k = std::f64::consts::PI / length;
    s.set_scalar(t, |x| T0 * (1.0 + (gamma - 1.0) / gamma * rho_ref * amp * (k * x[0]).cos() / P0));
    for (cell, x) in s.m.mesh.cell_centres().iter().enumerate() {
        s.p.cells[cell] = amp * (k * x[0]).cos();
    }
    let gp = grad::least_squares(&s.m, &s.p);
    s.p.update_boundary(&s.m, Some(&gp));
    make_gas(&mut s, t, ViscosityLaw::Constant(mu));
    (s, 2.0 * length / c)
}

/// Air at Mach 0.3 through a channel with a stack of crushed layers on its floor (`common/crushed.rs`), viscous enough to stay laminar (a
/// Reynolds number of 100).
fn crushed_channel() -> Simple {
    let (mu, u_in) = (1.2, 100.0);
    let (_, _, _, rho_ref) = constants();
    let stack = crushed::Stack { layer: Some(1e-3), lean: 0.5, bump: 0.2, pushed: 0.2 };
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [6.0 * u_in * x[1] * (1.0 - x[1]), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("floor", FlowBc::Wall([0.0; 3])),
        ("roof", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(stack.mesh(), &bcs, Settings { nu: mu / rho_ref, alpha_u: 0.6, fresh_boundary: true, ..settings() }).unwrap();
    assert!(!s.m.lopsided.is_empty());
    s.set_velocity(|_| [u_in, 0.0, 0.0]);
    s.potential_start();
    let t = s.add_scalar(ScalarSpec::temperature(mu / rho_ref, PRANDTL, T0).bc("inlet", ScalarBc::Value(T0))).unwrap();
    make_gas(&mut s, t, ViscosityLaw::Constant(mu));
    s
}

// ---- steady runs ---------------------------------------------------------------------------------------

#[test]
fn the_heated_duct_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare_iterations("heated duct (Mach 0.29, Rayleigh) from the start", &ctx, &|| duct(20, 1.0, 100.0, 7_400.0), p, [false, false, true, true, true], 0, 12);
        // (the start is a uniform flow, whose first residuals are round-off: the same duct from the CPU's state after three iterations)
        compare_iterations("heated duct (Mach 0.29, Rayleigh) warm", &ctx, &|| duct(20, 1.0, 100.0, 7_400.0), p, NO_CROSS_FLOW, 3, 12);
    }
}

/// The solves as the run engine makes them (a tenth of the residual for the momentum and the temperature): the temperature's solve of
/// a duct 120 cells long (a nearly triangular matrix: BiCGStab with the Jacobi preconditioner takes about as many iterations as the
/// duct has cells) converges in every iteration, in 32-bit numbers too, and the temperatures are the CPU's to the accuracy of two loose
/// solves.
#[test]
fn a_loose_temperature_solve_converges_and_follows_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let mut s = duct(120, 1.0, 100.0, 7_400.0);
        let mut g = gpu_for(&ctx, &s, p);
        let mut most = 0;
        for it in 0..15 {
            cpu(|| s.iterate());
            let r = g.try_iterate().unwrap_or_else(|e| panic!("{p:?} iteration {it}: {e}"));
            assert!(r.scalars.is_finite() && r.p.is_finite(), "{p:?} iteration {it}: residuals {r:?}");
            let info = g.temperature_solve().unwrap();
            assert!(info.converged, "{p:?} iteration {it}: the temperature's solve did not converge: {info:?}");
            most = most.max(info.iterations);
        }
        let (device_t, host_t) = (g.temperature().unwrap(), s.scalars[0].field.cells.clone());
        let rise = host_t.iter().fold(0.0f64, |m, &t| m.max(t - T0));
        let worst = device_t.iter().zip(&host_t).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        println!("loose temperature solves {p:?}: at most {most} iterations, the temperature {worst:.2e} K from the CPU's of a rise of {rise:.1} K");
        assert!(rise > 10.0 && worst < 0.1 * rise, "{p:?}: the temperature differs by {worst} K from the CPU's, of a rise of {rise} K");
    }
}

/// A temperature that is not a number stops the device with a reason (in either precision), instead of spreading to every field.
#[test]
fn a_temperature_that_is_not_a_number_stops_the_device_with_a_reason() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let mut s = duct(20, 1.0, 100.0, 7_400.0);
        s.scalars[0].field.cells[3] = f64::NAN;
        let mut g = gpu_for(&ctx, &s, p);
        let e = (0..3).find_map(|_| g.try_iterate().err()).unwrap_or_else(|| panic!("{p:?}: the device went on with a temperature that is not a number"));
        println!("{p:?}: {e}");
        assert!(e.contains("not a number"), "{p:?}: {e}");
    }
}

#[test]
fn the_nozzle_with_a_boundary_layer_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare_iterations("nozzle (Mach 0.3 to 0.8, constant viscosity)", &ctx, &|| nozzle(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR)), p, ALL, 2, 10);
    }
}

/// In 32-bit numbers the device's temperature ends 0.01 to 0.03 K from the CPU's, whatever tolerance its solve is given (2e-6, 2e-5 and
/// 2e-4 end alike): the conductances of layers a thousandth of the channel's height leave no more digits. The fields still agree to 1e-3,
/// but over such layers those hundredths of a degree are up to 5 % of the temperature's residual. The residuals are therefore held against
/// one iteration of the CPU from the device's own state, where the two agree to 0.2 %, and the fields against the CPU's own run.
#[test]
fn a_gas_over_crushed_layers_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let name = "channel with crushed layers (Mach 0.3, Reynolds number 100)";
    if ctx.f64 {
        compare_iterations(name, &ctx, &crushed_channel, Precision::F64, ALL, 0, 12);
    }
    let p = Precision::F32;
    let start = || {
        let mut s = crushed_channel();
        tight(&mut s, p);
        s
    };
    let mut s = start();
    let mut g = gpu_for(&ctx, &s, p);
    let (mut worst, mut worst_res) = (Diff::default(), 0.0f64);
    for it in 0..12 {
        let when = format!("iteration {it}");
        let mut there = start();
        if it > 0 {
            g.to_host(&mut there).unwrap_or_else(|e| panic!("{e}"));
        }
        let from_there = cpu(|| there.iterate());
        cpu(|| s.iterate());
        worst_res = worst_res.max(same_residuals(name, &when, p, ALL, &from_there, &g.iterate()));
        let d = field_diff(&s, &g, p);
        same_fields(name, &when, p, 1.0, &d);
        worst = worst.max(d);
    }
    println!("{name} {p:?}: residuals within {worst_res:.1e} of the CPU's from the same state, fields within {worst:?} of the CPU's run");
}

#[test]
fn sutherlands_law_and_the_power_law_of_the_viscosity_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let sutherland = ViscosityLaw::Gas(Viscosity::Sutherland { mu_ref: 1.716e-5, t_ref: 273.15, s: 110.4 });
    let power = ViscosityLaw::Gas(Viscosity::PowerLaw { mu_ref: 1.716e-5, t_ref: 273.15, n: 0.7 });
    for p in precisions(&ctx) {
        compare_iterations("nozzle with Sutherland's law", &ctx, &|| nozzle(16, 8, 10.0, 0.3, 0.49, 2.0, sutherland), p, ALL, 2, 8);
        compare_iterations("nozzle with the power law", &ctx, &|| nozzle(16, 8, 10.0, 0.3, 0.49, 2.0, power), p, ALL, 2, 8);
    }
}

#[test]
fn friction_heating_in_couette_flow_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare_iterations("Couette flow with friction heating (wall speed 300 m/s)", &ctx, &|| couette(4, 20, 300.0), p, NO_CROSS_FLOW, 0, 12);
    }
}

#[test]
fn the_density_relaxation_is_the_cpus() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    // the steady nozzle with another relaxation of the density (a few more iterations
    // and the round-off difference that the temperature's slowest mode of the iteration (the odd-even pattern of the limited scheme)
    // amplifies, a factor 1.7 an iteration, has grown past what 1e-8 allows: the iteration itself, not the device, is the limit)
    compare_iterations(
        "nozzle, density relaxation 0.7",
        &ctx,
        &|| {
            let mut s = nozzle(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR));
            s.density.as_mut().unwrap().relax = 0.7;
            s
        },
        p,
        ALL,
        2,
        14,
    );
}

// ---- transient runs -------------------------------------------------------------------------------------

#[test]
fn the_sound_wave_of_a_closed_tube_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    // a viscous tube (900 times air's viscosity: the absorption test's), 40 cells
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let make = || tube(40, 0.01, 0.0164).0;
            let dt = tube(40, 0.01, 0.0164).1 / 100.0;
            // (in 32-bit numbers the density of a sound wave, 1 + 6e-5 per step, is held to a thousandth of its change: the velocity
            // that follows it, to a few thousandths, and the residuals are not compared)
            let (which, slack) = if p == Precision::F64 { (NO_CROSS_FLOW, 1.0) } else { (NONE, 10.0) };
            compare_steps("closed tube", &ctx, &make, p, which, slack, scheme, dt, 12, 4, &no_hook);
        }
    }
}

#[test]
fn a_changed_time_step_and_the_old_density_levels_follow_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let dt = tube(40, 0.01, 0.0164).1 / 100.0;
    // the time step halves at step 4 and doubles back at step 8 (the levels of the density, the pressure and the temperature
    // are dropped and rebuilt by both solvers)
    let hook = |step: usize, s: &mut Simple, g: &mut GpuSimple| {
        if step == 4 || step == 8 {
            let new = if step == 4 { 0.5 * dt } else { dt };
            s.set_dt(new);
            g.set_dt(new).unwrap();
        }
    };
    compare_steps("closed tube, changed time step", &ctx, &|| tube(40, 0.01, 0.0164).0, p, NO_CROSS_FLOW, 1.0, TimeScheme::Bdf2, dt, 12, 4, &hook);
}

#[test]
fn a_heated_duct_started_from_rest_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    // the duct's flow field is started from the inlet speed everywhere; the transient step takes it towards the steady heated flow
    let make = || duct(20, 1.0, 100.0, 7_400.0);
    for p in precisions(&ctx) {
        compare_steps("heated duct (transient)", &ctx, &make, p, FROM_UNIFORM, 1.0, TimeScheme::Bdf2, 2e-4, 8, 3, &no_hook);
    }
}

// ---- host and device -------------------------------------------------------------------------------------

#[test]
fn the_gas_state_goes_to_the_device_and_back() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    // some iterations on the CPU, then the device takes over from the host's state
    let mut s = nozzle(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR));
    tight(&mut s, p);
    for _ in 0..6 {
        s.iterate();
    }
    let mut g = gpu_for(&ctx, &s, p);
    g.load(&s).unwrap();
    let d = field_diff(&s, &g, p);
    assert!(d.u < 1e-12 && d.p < 1e-12 && d.t < 1e-12 && d.r < 1e-12 && d.mass < 1e-12, "after the load: {d:?}");
    for it in 0..4 {
        let (rc, rg) = (s.iterate(), g.iterate());
        same_residuals("restart (host to device)", &format!("iteration {it}"), p, ALL, &rc, &rg);
    }
    same_fields("restart (host to device)", "after four iterations", p, 1.0, &field_diff(&s, &g, p));
    // and back: the host continues from the device's state
    let mut s2 = nozzle(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR));
    tight(&mut s2, p);
    g.to_host(&mut s2).unwrap();
    let (rc, rg) = (s2.iterate(), g.iterate());
    same_residuals("restart (device to host)", "the first iteration", p, ALL, &rc, &rg);
    same_fields("restart (device to host)", "after the round trip", p, 1.0, &field_diff(&s2, &g, p));
}

/// The turbulence model of two CPU solvers agrees: k and ω with their old levels, the eddy viscosity and the molecular viscosity the model
/// was last given (the gas's μ/ρ of its last update).
fn same_turbulence_state(what: &str, f: f64, a: &Simple, b: &Simple) {
    let (Some(ta), Some(tb)) = (a.turbulence.as_ref(), b.turbulence.as_ref()) else {
        assert!(a.turbulence.is_none() && b.turbulence.is_none(), "{what}: a turbulence model on one side only");
        return;
    };
    let (dk, dw, dn) = (maxdiff(ta.k().unwrap(), tb.k().unwrap()), maxdiff(&ta.omega().unwrap(), &tb.omega().unwrap()), maxdiff(ta.nut(), tb.nut()));
    let (la, lb) = (ta.local_nu.as_ref().expect("the model has the gas's viscosity"), tb.local_nu.as_ref().expect("the model has the gas's viscosity"));
    let dl = maxdiff(&la.cells, &lb.cells).max(maxdiff(&la.boundary, &lb.boundary));
    println!("  {what}: k {dk:.1e} omega {dw:.1e} nu_t {dn:.1e} molecular viscosity {dl:.1e}");
    assert!([dk, dw, dn, dl].iter().all(|&x| x < 3.0 * f), "{what}: turbulence k {dk:e} omega {dw:e} nu_t {dn:e} molecular viscosity {dl:e}");
    for (fa, fb) in ta.model.fields().into_iter().zip(tb.model.fields()) {
        for (level, x, y) in [("old", &fa.old, &fb.old), ("old-old", &fa.old_old, &fb.old_old)] {
            assert_eq!(x.is_some(), y.is_some(), "{what}: the {level} level of {} exists on one side only", fa.name);
            if let (Some(x), Some(y)) = (x, y) {
                assert!(maxdiff(x, y) < 3.0 * f.max(1e-9), "{what}: the {level} level of {} differs by {:e}", fa.name, maxdiff(x, y));
            }
        }
    }
}

/// The host state of two CPU solvers (the reference's and the one the device's state went to) agrees: the fields, the old levels
/// of the velocity, the temperature, the density and the pressure that a second-order step needs, the fluxes and the clock.
fn same_host_state(what: &str, p: Precision, slack: f64, a: &Simple, b: &Simple) {
    let f = slack * tol(p).fields;
    let (da, db) = (a.density.as_ref().unwrap(), b.density.as_ref().unwrap());
    let d = [
        maxdiff(&a.u[0].cells, &b.u[0].cells),
        maxdiff_floor(&a.p.cells, &b.p.cells, 1e-3),
        maxdiff(&a.flux, &b.flux),
        maxdiff(&a.scalars[0].field.cells, &b.scalars[0].field.cells),
        maxdiff(&da.cells, &db.cells),
        maxdiff(&da.mass_flux, &db.mass_flux),
    ];
    println!("  {what}: u {:.1e} p {:.1e} flux {:.1e} T {:.1e} r {:.1e} mass flux {:.1e}", d[0], d[1], d[2], d[3], d[4], d[5]);
    assert!(d.iter().all(|&x| x < f), "{what}: {d:?}");
    same_turbulence_state(what, f, a, b);
    let (ta, tb) = (a.transient.as_ref().unwrap(), b.transient.as_ref().unwrap());
    assert!((ta.time - tb.time).abs() < 1e-12 * ta.time.abs().max(1e-300) && ta.dt == tb.dt && ta.scheme == tb.scheme, "{what}: the clock {} / {}", ta.time, tb.time);
    // the levels before: the same ones exist and agree
    let levels = [
        ("velocity", &a.u[0].old, &b.u[0].old),
        ("old-old velocity", &a.u[0].old_old, &b.u[0].old_old),
        ("temperature", &a.scalars[0].field.old, &b.scalars[0].field.old),
        ("old-old temperature", &a.scalars[0].field.old_old, &b.scalars[0].field.old_old),
        ("density", &da.old, &db.old),
        ("old-old density", &da.old_old, &db.old_old),
        ("pressure", &a.p.old, &b.p.old),
        ("old-old pressure", &a.p.old_old, &b.p.old_old),
        ("flux", &ta.flux_old, &tb.flux_old),
        ("old-old flux", &ta.flux_old_old, &tb.flux_old_old),
    ];
    for (level, x, y) in levels {
        assert_eq!(x.is_some(), y.is_some(), "{what}: the {level} level exists on one side only");
        if let (Some(x), Some(y)) = (x, y) {
            assert!(maxdiff_floor(x, y, 1e-3) < f.max(1e-6), "{what}: the {level} level differs by {:e}", maxdiff_floor(x, y, 1e-3));
        }
    }
}

/// A run goes from the device to the host (`to_host`) and carries on there, with the old levels it needs for a step of the second
/// order, as a reference run that never left the host does, and from the host to a new device solver and into the first one
/// (`load`), which carry on as the reference does.
#[allow(clippy::too_many_arguments)]
fn round_trip(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, scheme: TimeScheme, dt: f64, which: Which, slack: f64) {
    let (n1, n2, n3, outer) = (4, 3, 3, 4);
    let mut reference = make();
    reference.start_transient(dt, scheme);
    let mut s = make();
    s.start_transient(dt, scheme);
    tight(&mut reference, p);
    tight(&mut s, p);
    let mut g = gpu_for(ctx, &s, p);
    for _ in 0..n1 {
        cpu(|| reference.step(outer, 0.0));
        g.step(outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
    }
    // device -> host: the case carries on from the device's state, with its old levels
    let mut host = make();
    host.start_transient(dt, scheme);
    tight(&mut host, p);
    g.to_host(&mut host).unwrap_or_else(|e| panic!("{e}"));
    same_host_state(&format!("{name} {p:?} {scheme:?}: device to host"), p, slack, &host, &reference);
    for _ in 0..n2 {
        cpu(|| reference.step(outer, 0.0));
        cpu(|| host.step(outer, 0.0));
    }
    same_host_state(&format!("{name} {p:?} {scheme:?}: then steps on the CPU"), p, slack, &host, &reference);
    // host -> device again: a new solver on the host's case, and the first solver loads the same state in place
    let mut g2 = gpu_for(ctx, &host, p);
    g.load(&host).unwrap_or_else(|e| panic!("{e}"));
    for k in 0..n3 {
        let rc = cpu(|| reference.step(outer, 0.0));
        let r2 = g2.step(outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
        let r1 = g.step(outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
        same_report(name, k, p, which, &rc, &r2);
        same_report(name, k, p, which, &rc, &r1);
        same_fields(name, &format!("step {k} of the new solver"), p, slack, &field_diff(&reference, &g2, p));
        same_fields(name, &format!("step {k} of the first solver"), p, slack, &field_diff(&reference, &g, p));
    }
}

#[test]
fn a_gas_run_goes_from_the_device_to_the_cpu_and_back() {
    let Some(ctx) = device() else { return };
    let dt = tube(40, 0.01, 0.0164).1 / 100.0;
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let (which, slack) = if p == Precision::F64 { (NO_CROSS_FLOW, 1.0) } else { (NONE, 10.0) };
            round_trip("closed tube", &ctx, &|| tube(40, 0.01, 0.0164).0, p, scheme, dt, which, slack);
        }
        // (the heated duct's flow: the gas expands as it heats, and the mass flux and the pressure carry the history)
        round_trip("heated duct", &ctx, &|| duct(20, 1.0, 100.0, 7_400.0), p, TimeScheme::Bdf2, 2e-4, FROM_UNIFORM, 1.0);
    }
}

/// A transient run started on the CPU (steps with their old levels) goes to the device at any step, BDF2's first included.
#[test]
fn a_gas_run_started_on_the_cpu_continues_on_the_device() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let dt = tube(40, 0.01, 0.0164).1 / 100.0;
    for after in [0usize, 1, 2, 4] {
        let mut s = tube(40, 0.01, 0.0164).0;
        s.start_transient(dt, TimeScheme::Bdf2);
        tight(&mut s, p);
        for _ in 0..after {
            s.step(4, 0.0);
        }
        let mut g = gpu_for(&ctx, &s, p);
        let name = format!("tube continued after {after} CPU steps");
        for k in 0..3 {
            let rc = s.step(4, 0.0);
            let rg = g.step(4, 0.0).unwrap_or_else(|e| panic!("{e}"));
            same_report(&name, k, p, NO_CROSS_FLOW, &rc, &rg);
            same_fields(&name, &format!("step {k}"), p, 1.0, &field_diff(&s, &g, p));
        }
    }
}

// ---- k-ω SST with the gas ------------------------------------------------------------------------------------------------

/// The turbulent nozzle (k-ω SST with the resolved sublayer, an inflow of 5 % turbulence), from the CPU's state after two iterations: the
/// model's equations on the new state, the eddy viscosity in the momentum and temperature equations, the heating by the eddy viscosity and the
/// molecular viscosity μ/ρ the model is given follow the CPU's.
#[test]
fn the_turbulent_gas_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let sutherland = ViscosityLaw::Gas(Viscosity::Sutherland { mu_ref: 1.716e-5, t_ref: 273.15, s: 110.4 });
    for p in precisions(&ctx) {
        let d = compare_iterations(
            "turbulent nozzle (SST, Mach 0.3 to 0.8)",
            &ctx,
            &|| nozzle_with(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR), Some(WallTreatment::LowYPlus), None),
            p,
            ALL,
            2,
            8,
        );
        println!("  k, omega and nu_t differ by {:.1e}", d.turb);
        // (an isothermal wall hotter than the stream: the wall's heat flows through the molecular conduction alone, μ_w/Pr)
        let d = compare_iterations(
            "turbulent nozzle with a hot wall (SST, Sutherland)",
            &ctx,
            &|| nozzle_with(16, 8, 10.0, 0.3, 0.49, 2.0, sutherland, Some(WallTreatment::LowYPlus), Some(360.0)),
            p,
            ALL,
            2,
            8,
        );
        println!("  k, omega and nu_t differ by {:.1e}", d.turb);
    }
}

/// A gas that is drawn in through an opening has the density there that its speed leaves it, and the temperature of the cell it
/// comes into, warmer from cell to cell; the walls lean over it. Laminar and with k-ω SST.
#[test]
fn a_gas_drawn_through_a_duct_of_leaning_cells_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let (_, _, _, rho_ref) = constants();
    let draught = |turbulence: Option<WallTreatment>| {
        let mut s = draught::duct(CellShape::Tet, 2000.0, Settings { alpha_u: 0.6, alpha_p: 0.7, ..settings() });
        let t = s.add_scalar(ScalarSpec::temperature(MU_AIR / rho_ref, PRANDTL, T0)).unwrap();
        for (c, x) in s.m.mesh.cell_centres().iter().enumerate() {
            s.scalars[t].field.cells[c] = T0 + 20.0 * x[0] - 10.0 * x[1];
        }
        make_gas(&mut s, t, ViscosityLaw::Constant(MU_AIR));
        if let Some(w) = turbulence {
            s.enable_turbulence(Model::KOmegaSst, w, Inflow::from_intensity(60.0, 0.05, 10.0, MU_AIR / rho_ref), &[]).unwrap();
        }
        s
    };
    for p in precisions(&ctx) {
        for turbulence in [None, Some(WallTreatment::AllYPlus)] {
            compare_iterations(&format!("gas drawn through a duct, {turbulence:?}"), &ctx, &|| draught(turbulence), p, ALL, 0, 12);
        }
    }
}

/// The wall layer of the model with the all-y+ and wall-function treatments (the case layer's default among them): the temperature's wall
/// conduction is Kader's law of the wall (u_τ d / T⁺(y⁺, Pr), at least the molecular one) in place of the molecular conduction of a resolved
/// sublayer. Two meshes: a coarse one whose first cell is in the log layer (y⁺ of several hundred) and a fine one whose first cell is in the buffer layer
/// (y⁺ of ten or so, where Kader's law blends the sublayer into the log layer), a heated wall each, with Sutherland's viscosity.
#[test]
fn the_wall_law_of_the_temperature_follows_the_cpu() {
    let Some(ctx) = device() else { return };
    let sutherland = ViscosityLaw::Gas(Viscosity::Sutherland { mu_ref: 1.716e-5, t_ref: 273.15, s: 110.4 });
    for p in precisions(&ctx) {
        for (treatment, label) in [(WallTreatment::AllYPlus, "all y+"), (WallTreatment::WallFunctions, "wall functions")] {
            for (ny, grading, mesh) in [(8usize, 10.0, "coarse"), (24, 1000.0, "fine")] {
                let make = move || nozzle_with(16, ny, grading, 0.3, 0.49, 2.0, sutherland, Some(treatment), Some(360.0));
                // (the first cell's y+ on the CPU after the warm-up iterations says which part of the law the case is in)
                let mut probe = make();
                tight(&mut probe, Precision::F64);
                for _ in 0..10 {
                    probe.iterate();
                }
                let yp = &probe.turbulence.as_ref().unwrap().wall.y_plus;
                println!("  {label}, {mesh} mesh: first-cell y+ from {:.1} to {:.1}", yp.iter().cloned().fold(f64::INFINITY, f64::min), yp.iter().cloned().fold(0.0, f64::max));
                // (cells 1800 times longer than high, and a wall law that changes form at y+ 11 beside a first cell at 8: 32-bit numbers are good to 3e-3 there.
                // The fluxes through such long faces go by the last digits of the pressure: they leave up to 1e-3 in the mass balance with a card made of
                // software and 2e-3 on a Mac, and with a solve ten times as tight as much)
                let slack = if p == Precision::F32 && mesh == "fine" { (3.0, 3e-3) } else { (1.0, 0.0) };
                let d = compare_iterations_slack(&format!("turbulent nozzle, {label}, {mesh} mesh (SST, hot wall)"), &ctx, &make, p, ALL, 2, 8, slack);
                println!("  k, omega and nu_t differ by {:.1e}", d.turb);
            }
        }
    }
}

/// The turbulent nozzle in time (Euler and BDF2), from a uniform start: the old levels of k and ω in the time terms. (The time step keeps
/// the Courant number near 2: with 8 the second-order step lets k and ω reach the model's floors on the CPU after three steps, and a
/// state at a floor amplifies round-off, so the two solvers would part for a reason that has nothing to do with the device.)
#[test]
fn the_turbulent_gas_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for scheme in [TimeScheme::Euler, TimeScheme::Bdf2] {
            let make = || nozzle_with(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR), Some(WallTreatment::LowYPlus), Some(330.0));
            let d = compare_steps("turbulent nozzle (transient)", &ctx, &make, p, FROM_UNIFORM, 1.0, scheme, 5e-4, 6, 3, &no_hook);
            println!("  k, omega and nu_t differ by {:.1e}", d.turb);
        }
    }
}

/// A turbulent run goes from the device to the host (with the model's old levels and the viscosity it was last given) and back.
#[test]
fn a_turbulent_gas_run_goes_from_the_device_to_the_cpu_and_back() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let slack = if p == Precision::F64 { 1.0 } else { 5.0 };
        round_trip(
            "turbulent nozzle",
            &ctx,
            &|| nozzle_with(16, 8, 10.0, 0.3, 0.49, 2.0, ViscosityLaw::Constant(MU_AIR), Some(WallTreatment::LowYPlus), Some(330.0)),
            p,
            TimeScheme::Bdf2,
            5e-4,
            FROM_UNIFORM,
            slack,
        );
    }
}

// ---- what the device refuses ---------------------------------------------------------------------------------

#[test]
fn gas_cases_the_device_does_not_have_are_refused_by_name() {
    // what it has
    for (what, s) in [
        ("duct", duct(10, 1.0, 100.0, 0.0)),
        ("nozzle", nozzle(8, 4, 5.0, 0.3, 0.3, 1.0, ViscosityLaw::Gas(Viscosity::AIR))),
        ("couette", couette(4, 10, 100.0)),
        ("turbulent nozzle", nozzle_with(8, 4, 5.0, 0.3, 0.3, 1.0, ViscosityLaw::Gas(Viscosity::AIR), Some(WallTreatment::LowYPlus), Some(330.0))),
        ("turbulent nozzle, all y+", nozzle_with(8, 4, 5.0, 0.3, 0.3, 1.0, ViscosityLaw::Gas(Viscosity::AIR), Some(WallTreatment::AllYPlus), Some(330.0))),
        ("turbulent nozzle, wall functions", nozzle_with(8, 4, 5.0, 0.3, 0.3, 1.0, ViscosityLaw::Gas(Viscosity::AIR), Some(WallTreatment::WallFunctions), Some(330.0))),
    ] {
        assert!(s.gpu_blockers().is_empty(), "{what}: {:?}", s.gpu_blockers());
    }
    let mut transient = duct(10, 1.0, 100.0, 0.0);
    transient.start_transient(1e-4, TimeScheme::Bdf2);
    assert!(transient.gpu_blockers().is_empty(), "{:?}", transient.gpu_blockers());

    let ctx = device();
    let cases: Vec<(&str, Simple)> = vec![
        ("heat flux", nozzle_with_wall(8, 4, 5.0, 0.3, 0.3, 1.0, ViscosityLaw::Gas(Viscosity::AIR), None, Some(ScalarBc::Flux(1.0)))),
        ("turbulence", {
            let mut s = duct(10, 1.0, 100.0, 0.0);
            s.enable_turbulence(Model::KOmega, WallTreatment::LowYPlus, Inflow { k: 1.0, omega: 1e3 }, &[]).unwrap();
            s
        }),
        ("gravity", {
            let mut s = duct(10, 1.0, 100.0, 0.0);
            s.density.as_mut().unwrap().gravity = Some([0.0, -9.81, 0.0]);
            s
        }),
        ("viscosity", {
            let mut s = duct(10, 1.0, 100.0, 0.0);
            s.density.as_mut().unwrap().viscosity = ViscosityLaw::Gas(Viscosity::KineticTheory { molar_mass: 0.029, sigma: 3.711, epsilon: 78.6 });
            s
        }),
        ("scalars", {
            let mut s = duct(10, 1.0, 100.0, 0.0);
            s.add_scalar(ScalarSpec::passive("dye", 1e-5, 0.0)).unwrap();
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

// ---- the gas of a case on the device ---------------------------------------------------------------------------

/// A setup of air as an ideal gas in the region "Duct" (a no-slip wall along one side with the thermal condition `wall`, a symmetry plane
/// along the other), steady, started at `speed` m/s, with the turbulence model `turbulence`. The run starts at 1 Pa and not at the
/// outlet's pressure, as it would without a pressure of its own: the outlet then draws the gas out, and it cools as it expands.
fn case_setup(speed: f64, p_out: f64, turbulence: &str, wall: serde_json::Value) -> fluidcraft_case::setup::Setup {
    use serde_json::json;
    let mut s: fluidcraft_case::setup::Setup = serde_json::from_value(json!({
        "physics": [{
            "name": "Gas", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": turbulence, "gravity": null,
            "initial": {"type": "uniform", "velocity": [speed, 0.0, 0.0]}, "initial_pressure": 1.0, "equation_of_state": {"type": "ideal_gas"},
            "energy": {"initial_temperature": T0}
        }],
        "regions": [{
            "name": "Duct", "physics": "Gas", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                {"name": "In", "surfaces": ["inlet"], "type": "inlet", "speed": speed, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": T0}},
                {"name": "Out", "surfaces": ["outlet"], "type": "outlet", "pressure": p_out},
                {"name": "Wall", "surfaces": ["wall"], "type": "wall", "thermal": wall},
                {"name": "Axis", "surfaces": ["axis"], "type": "symmetry"}
            ]
        }]
    }))
    .unwrap();
    s.resolve();
    s
}

fn hot_wall() -> serde_json::Value {
    serde_json::json!({"type": "temperature", "value": 330.0})
}

fn case_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(24, 10, [0.0, 0.0], [2.0, 0.2], 0.05)
        .grading([1.0, 8.0, 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "wall", PatchKind::Wall)
        .side(3, "axis", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// `n` pseudo-time steps of a case's solver, as the run engine drives them (`begin_step`, `outer_iter`, `end_step`), and the fields
/// the run shows.
fn run_case(s: &mut fluidcraft_fv::solver::FvSolver, n: usize) {
    use fluidcraft_case::solver::Solver;
    for _ in 0..n {
        s.begin_step(1.0).unwrap();
        s.outer_iter(&[]).unwrap();
        s.end_step().unwrap();
    }
    s.sync_fields();
}

/// A gas case from the setup (`turbulence`) goes to the device through the run engine's contract (`FvSolver::use_gpu`: the solver is made on
/// the device at the first step, every step is iterated there and the host's fields are read back at its end) and gives what the CPU gives
/// to `bound`: the velocity, pressure, temperature, density and Mach number the run shows.
fn case_agrees(turbulence: &str, bound: f64) {
    use fluidcraft_case::field::FieldSource;
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::solver::FvSolver;
    let Some(_ctx) = device() else { return };
    let (speed, p_out) = (90.0, -1500.0);
    let mut cpu = FvSolver::new(&case_setup(speed, p_out, turbulence, hot_wall()), "Duct", case_mesh()).unwrap();
    let mut dev = FvSolver::new(&case_setup(speed, p_out, turbulence, hot_wall()), "Duct", case_mesh()).unwrap();
    tight(&mut cpu.flow, Precision::F64);
    tight(&mut dev.flow, Precision::F64);
    let adapter = dev.use_gpu(false, true).unwrap_or_else(|e| panic!("the gas case was not taken by the device: {e}"));
    let label = dev.device_label().unwrap();
    assert!(dev.gpu_active() && label.starts_with("GPU, ") && label.contains(&adapter), "{label}");
    // (the turbulence model's own linear solves are the run's: a tenth of the residual on both sides, with the host's and the device's
    // preconditioners, so a turbulent case agrees to the inner solves' tolerance and not to round-off, as the tests above do)
    let n = 12;
    run_case(&mut cpu, n);
    run_case(&mut dev, n);
    assert!(dev.gpu_active(), "the run went back to the CPU: {:?}", dev.take_device_note());
    let field = |s: &FvSolver, name: &str| s.cell_values(0, name).unwrap_or_else(|| panic!("no field {name}")).to_vec();
    for name in ["Velocity", "Pressure", "Temperature", "Density", "Mach number", "Absolute pressure"] {
        let (a, b) = (field(&dev, name), field(&cpu, name));
        let d = maxdiff_floor(&a, &b, if name == "Pressure" { 1e-3 } else { 1e-300 });
        println!("case gas ({turbulence}), {n} iterations: {name}: device against CPU {d:.1e}");
        assert!(d < bound, "{name}: the device differs from the CPU by {d:e}");
    }
    // the gas is not the start's: the case ran (what it had, 1 Pa, has gone over to the outlet's pressure, and the wall warms what is beside it)
    let range = |name: &str| field(&dev, name).iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| (v.min(lo), v.max(hi)));
    let (p, t) = (range("Pressure"), range("Temperature"));
    println!("pressure {:.1} .. {:.1} Pa, temperature {:.3} .. {:.3} K", p.0, p.1, t.0, t.1);
    assert!(p.1 < 0.5 * p_out && t.1 - t.0 > 0.5, "nothing happened to the gas");
    assert!(dev.take_device_note().is_none());
}

#[test]
fn a_gas_case_runs_on_the_device_through_the_run_engines_contract() {
    case_agrees("laminar", 1e-8);
}

/// The turbulent gas of a case has the case layer's own wall treatment (all y+), whose wall law of the temperature is on the device too.
#[test]
fn a_turbulent_gas_case_runs_on_the_device_with_the_case_layers_wall_treatment() {
    case_agrees("k_omega_sst", 1e-2);
}

/// A heat flux given on a wall is the CPU's: the run says what the device does not have and goes on the CPU.
#[test]
fn a_gas_case_with_a_given_heat_flux_stays_on_the_cpu_and_says_why() {
    use fluidcraft_case::solver::Solver;
    use fluidcraft_fv::solver::FvSolver;
    let Some(_ctx) = device() else { return };
    let wall = serde_json::json!({"type": "heat_flux", "value": 500.0});
    let mut s = FvSolver::new(&case_setup(90.0, -1500.0, "laminar", wall), "Duct", case_mesh()).unwrap();
    let e = s.use_gpu(false, true).err().unwrap_or_else(|| panic!("the device took a case it does not have"));
    println!("{e}");
    assert!(e.contains("heat flux") && e.contains("temperature"), "{e}");
    assert!(!s.gpu_active());
    assert!(s.device_label().unwrap().starts_with("CPU (GPU not used: "), "{:?}", s.device_label());
    run_case(&mut s, 2);
}
