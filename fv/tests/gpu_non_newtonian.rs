//! The shear-rate-dependent viscosity of non-Newtonian fluids on the device (`GpuSimple` with a case that has
//! `Simple::set_non_newtonian`) against the CPU's (`Simple::iterate`): the seven laws of `fluidcraft_case::rheology`
//! evaluated by the device kernels against the host's, the same start with the linear solves taken to the same
//! tight tolerance and the fields (U, p, flux, the viscosity of the cells and of every face, the shear rate, the
//! force `(∇u)ᵀ·∇ν`) compared iteration by iteration (64-bit numbers: near round-off; 32-bit: 1e-3), the plane channels
//! of the validation cases `fv-power-law-channel` and `fv-bingham-channel` converged on the device against their exact
//! solutions to the tolerances of the CPU's tests, the turbulence models on the device with a non-Newtonian fluid
//! (k-ω SST with its wall treatments, detached-eddy simulation, WALE and Smagorinsky), and the cases the device refuses.
//! Skipped (with a message) where there is no adapter; on a machine without a GPU run them on a software Vulkan device
//! with `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_non_newtonian`.
#![cfg(feature = "gpu")]

use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
use fluidcraft_case::rheology::{NonNewtonian, ViscosityLaw};
use fluidcraft_case::scale_resolving::{DesBase, DesVariant, ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_fv::gpu::{self, evaluate_law, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple, StepReport};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, SymSolver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

const H: f64 = 0.5;
const L: f64 = 2.0;
const RHO: f64 = 1.0;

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

/// The compiled kernels of a precision, shared between the cases of this file.
fn kernels(ctx: &Arc<GpuContext>, p: Precision) -> (Arc<FvKernels>, Arc<Kernels>) {
    static KERNELS: Mutex<Option<Cache>> = Mutex::new(None);
    let mut g = KERNELS.lock().unwrap_or_else(|e| e.into_inner());
    let c = g.get_or_insert_with(HashMap::new);
    c.entry(p).or_insert_with(|| (Arc::new(FvKernels::new(ctx, p).unwrap()), Arc::new(Kernels::new(ctx, p).unwrap()))).clone()
}

fn device_ops(ctx: &Arc<GpuContext>, s: &Simple, p: Precision) -> FvDevice {
    let (fk, k) = kernels(ctx, p);
    let mesh = Arc::new(GpuMesh::upload(ctx, &s.m).unwrap());
    let geom = Arc::new(GpuGeom::upload(ctx, &s.m, p).unwrap());
    FvDevice::from_parts(ctx, fk, k, mesh, geom).unwrap()
}

/// The device solver for `s`, the compiled kernels shared between cases.
fn gpu_for(ctx: &Arc<GpuContext>, s: &Simple, p: Precision) -> GpuSimple {
    let mut g = GpuSimple::from_device(device_ops(ctx, s, p), s).unwrap_or_else(|e| panic!("{e}"));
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

/// The turbulence equations' solves: tighter than the flow's (see gpu_sst.rs).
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

/// One CPU iteration with the flow's pressure solves by the AMG-CG of the device's settings and the turbulence equations
/// (if any) solved as tight as 64-bit numbers allow.
fn cpu_iterate(s: &mut Simple) -> Residuals {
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

/// Deviation of the device's state from the CPU's, each over the largest value of the CPU's.
#[derive(Clone, Copy, Debug, Default)]
struct Diff {
    u: f64,
    p: f64,
    flux: f64,
    /// The viscosity of the cells, of the faces, the shear rate and the force of a varying viscosity.
    nu: f64,
    nu_face: f64,
    shear: f64,
    transpose: f64,
    /// k, ω and ν_t, with k-ω SST (ν_t alone with a large-eddy model).
    k: f64,
    omega: f64,
    nut: f64,
}

impl Diff {
    fn max(self, o: Diff) -> Diff {
        Diff {
            u: self.u.max(o.u),
            p: self.p.max(o.p),
            flux: self.flux.max(o.flux),
            nu: self.nu.max(o.nu),
            nu_face: self.nu_face.max(o.nu_face),
            shear: self.shear.max(o.shear),
            transpose: self.transpose.max(o.transpose),
            k: self.k.max(o.k),
            omega: self.omega.max(o.omega),
            nut: self.nut.max(o.nut),
        }
    }
    /// The flow's deviations.
    fn flow(self) -> f64 {
        [self.u, self.p, self.flux].into_iter().fold(0.0, f64::max)
    }
    /// The viscosity's: of the cells and faces, the shear rate and the force of a varying viscosity.
    fn visc(self) -> f64 {
        [self.nu, self.nu_face, self.shear, self.transpose].into_iter().fold(0.0, f64::max)
    }
    /// The turbulence model's.
    fn model(self) -> f64 {
        [self.k, self.omega, self.nut].into_iter().fold(0.0, f64::max)
    }
}

fn field_diff(s: &Simple, g: &GpuSimple) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..s.dims).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..s.dims).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let v = s.laminar_viscosity.as_ref().unwrap();
    let gv = g.visc.as_ref().unwrap();
    // the force of a varying viscosity is zero in a parallel shear, and round-off noise there: it is compared to its
    // largest value plus a floor of 1e-7 of the scale of the viscous force, ν U / d², of the smallest cell
    let tmax = v.transpose.iter().flatten().map(|t| t.abs()).fold(0.0, f64::max);
    let numax = v.nu.iter().cloned().fold(0.0, f64::max);
    let d2 = s.m.mesh.cell_volumes().iter().cloned().fold(f64::MAX, f64::min).powf(2.0 / 3.0);
    let tfloor = 1e-7 * numax * scale / d2;
    let transpose =
        (0..s.dims).map(|i| gv.transpose[i].download().unwrap().iter().zip(&v.transpose[i]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / (tmax + tfloor);
    Diff {
        u: du,
        p: maxdiff(&g.pressure().unwrap(), &s.p.cells),
        flux: maxdiff(&g.face_flux().unwrap(), &s.flux),
        nu: maxdiff(&gv.cell_viscosity().unwrap(), &v.nu),
        nu_face: maxdiff(&gv.face.download().unwrap(), &v.nu_face),
        shear: maxdiff(&gv.shear.download().unwrap(), &v.shear_rate),
        transpose,
        k: match (&s.turbulence, &g.turb) {
            (Some(t), Some(tg)) => maxdiff(&tg.k.cells.download().unwrap(), t.k().unwrap()),
            _ => 0.0,
        },
        omega: match (&s.turbulence, &g.turb) {
            (Some(t), Some(tg)) => maxdiff(&tg.omega.cells.download().unwrap(), &t.omega().unwrap()),
            _ => 0.0,
        },
        nut: match (&s.turbulence, &g.turb, &g.les) {
            (Some(t), Some(tg), _) => maxdiff(&tg.eddy_viscosity().unwrap(), t.nut()),
            (Some(t), None, Some(lg)) => maxdiff(&lg.eddy_viscosity().unwrap(), t.nut()),
            _ => 0.0,
        },
    }
}

struct Tol {
    /// Residuals: relative to the CPU's, plus an absolute floor.
    res: f64,
    floor: f64,
    /// U, p and the flux.
    fields: f64,
    /// The viscosities, the shear rate and the force `(∇u)ᵀ·∇ν`: a viscosity that falls with the shear rate (`ν ~ γ^(n-1)`) is
    /// largest where the shear rate is smallest, and there the round-off of the velocity (1e-12 after a few iterations) is a
    /// large part of the shear rate: the same state gives the viscosity of such a cell to 1e-8 only, and of a turbulent
    /// channel (a core that is nearly uniform) to a few 1e-6 after a few iterations.
    visc: f64,
    /// k, ω and ν_t: a boundary layer's ω spans many orders of magnitude, which leaves 32-bit numbers a few digits; and in the
    /// first iteration, which starts from a uniform ω, fewer.
    turb: f64,
    turb_first: f64,
}

fn tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { res: 1e-8, floor: 1e-11, fields: 1e-8, visc: 1e-8, turb: 1e-8, turb_first: 1e-8 },
        Precision::F32 => Tol { res: 2e-2, floor: 5e-5, fields: 3e-3, visc: 3e-3, turb: 3e-3, turb_first: 3e-2 },
    }
}

/// Run `n` iterations on the CPU and on the device from the same state; compare after each. Returns the worst deviation.
fn compare(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize) -> Diff {
    compare_with(name, ctx, make, p, n, tol(p))
}

/// `compare` with the tolerances `t`.
fn compare_with(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize, t: Tol) -> Diff {
    let mut s = make();
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    let mut worst = Diff::default();
    let mut worst_res = 0.0f64;
    for it in 0..n {
        let rc = cpu_iterate(&mut s);
        let rg = g.iterate();
        let d = field_diff(&s, &g);
        if std::env::var("GPU_SIMPLE_VERBOSE").is_ok() {
            println!("  {name} {p:?} iteration {it}: residuals CPU {:?} {:?}, device {:?} {:?}; fields {d:?}", rc.u, rc.p, rg.u, rg.p);
        }
        let pairs =
            [(rc.u[0], rg.u[0]), (rc.u[1], rg.u[1]), (rc.p, rg.p), (rc.continuity, rg.continuity), (rc.turbulence[0], rg.turbulence[0]), (rc.turbulence[1], rg.turbulence[1])];
        for (k, (c, dv)) in pairs.iter().enumerate() {
            worst_res = worst_res.max((c - dv).abs() / (c.abs() + t.floor / t.res));
            assert!(
                (c - dv).abs() <= t.res * c.abs() + t.floor,
                "{name} {p:?} iteration {it}: residual {k} (u, v, p, continuity, k, omega): CPU {c:e}, device {dv:e} (all: {rc:?} / {rg:?})"
            );
        }
        let tt = if it == 0 { t.turb_first } else { t.turb };
        assert!(d.flow() < t.fields && d.visc() < t.visc && d.model() < tt, "{name} {p:?} iteration {it}: fields differ: {d:?}");
        worst = worst.max(d);
    }
    println!("{name} {p:?}: {n} iterations on {} cells; worst deviation from the CPU: residuals {worst_res:.1e}, fields {worst:?}", s.m.n_cells());
    worst
}

// ---- the validation channels ---------------------------------------------------------------------------

/// The plane channel of the validation cases (0 <= y <= 2H, walls at both sides) with the exact inlet profile `exact` and the
/// law `law`, at the start (not iterated).
fn channel(nx: usize, ny: usize, law: NonNewtonian, exact: impl Fn(f64) -> f64 + Send + Sync + 'static, alpha_u: f64) -> Simple {
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [L, 2.0 * H], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let ex = Arc::new(exact);
    let e2 = ex.clone();
    let bcs = [("inlet", FlowBc::inlet(move |x| [e2(x[1]), 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    let nu0 = law.viscosity(1.0) / RHO;
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: nu0, alpha_u, ..Default::default() }).unwrap();
    s.set_velocity(move |x| [ex(x[1]), 0.0, 0.0]);
    s.set_non_newtonian(law, RHO);
    s
}

/// Power law: u(y) = U [1 − (|y − H|/H)^((n+1)/n)], with the wall-to-wall exact pressure gradient.
fn power_law_case(index: f64, ny: usize) -> (impl Fn() -> Simple, impl Fn(f64) -> f64 + Copy, f64) {
    let (k, u_max) = (0.5, 1.0);
    let e = (index + 1.0) / index;
    let exact = move |y: f64| u_max * (1.0 - ((y - H).abs() / H).powf(e));
    let g_exact = k * (u_max * e).powf(index) / H.powf(index + 1.0);
    let make = move || {
        let law = NonNewtonian { relaxation: Some(0.7), ..NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: k, index }) };
        channel(8, ny, law, exact, 0.7)
    };
    (make, exact, g_exact)
}

/// Bingham plastic with a plug half as wide as the channel (see the CPU test).
fn bingham_case() -> (impl Fn() -> Simple, impl Fn(f64) -> f64 + Copy, f64, f64) {
    let (mu_p, tau_y) = (0.5, 1.0);
    let y0 = 0.5 * H;
    let g = tau_y / y0;
    let exact = move |y: f64| {
        let r = (y - H).abs();
        if r < y0 {
            g * (H - y0).powi(2) / (2.0 * mu_p)
        } else {
            (g * (H * H - r * r) - 2.0 * tau_y * (H - r)) / (2.0 * mu_p)
        }
    };
    let make = move || {
        let law = NonNewtonian { relaxation: Some(0.5), ..NonNewtonian::new(ViscosityLaw::Bingham { yield_stress: tau_y, plastic_viscosity: mu_p }) };
        channel(16, 32, law, exact, 0.5)
    };
    (make, exact, g, y0)
}

/// −dp/dx from a least-squares line through the cells of the middle half (Pa/m).
fn pressure_gradient(s: &Simple) -> f64 {
    let cc = s.m.mesh.cell_centres();
    let mid: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.25 * L && cc[c][0] < 0.75 * L).collect();
    let n = mid.len() as f64;
    let xm = mid.iter().map(|&c| cc[c][0]).sum::<f64>() / n;
    let pm = mid.iter().map(|&c| s.p.cells[c]).sum::<f64>() / n;
    let (mut sxx, mut sxp) = (0.0, 0.0);
    for &c in &mid {
        sxx += (cc[c][0] - xm).powi(2);
        sxp += (cc[c][0] - xm) * (s.p.cells[c] - pm);
    }
    -RHO * sxp / sxx
}

/// Largest velocity error over the cells of the middle half, relative to `scale`.
fn worst_error(s: &Simple, exact: impl Fn(f64) -> f64, scale: f64) -> f64 {
    let cc = s.m.mesh.cell_centres();
    (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.25 * L && cc[c][0] < 0.75 * L).map(|c| (s.u[0].cells[c] - exact(cc[c][1])).abs() / scale).fold(0.0, f64::max)
}

/// The lid-driven cavity of a power-law fluid at the generalised Reynolds number 100 (the CPU's `power_law_cavity_runs`):
/// closed on all sides (the pressure level is pinned), the force of the varying viscosity is large.
fn cavity(index: f64) -> Simple {
    let k = 0.01;
    cavity_of(NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: k, index }), k)
}

/// The same cavity with the law `law` (density 1) and the reference viscosity `nu0`.
fn cavity_of(law: NonNewtonian, nu0: f64) -> Simple {
    let mesh = BlockMesh::new_2d(16, 16, [0.0, 0.0], [1.0, 1.0], 0.1)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "lid", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("walls", FlowBc::Wall([0.0; 3])), ("lid", FlowBc::Wall([1.0, 0.0, 0.0]))];
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: nu0, alpha_u: 0.7, ..Default::default() }).unwrap();
    s.set_non_newtonian(law, 1.0);
    s
}

/// The turbulent channel of `local_viscosity.rs`: a power-law fluid (index `n`, consistency `k`, density 1) in a 2D channel of
/// height 0.02 m and length 1 m at 1 m/s, k-ω SST with the wall treatment `treatment`, the turbulence taking the viscosity of the
/// cells (`reference`: the reference viscosity, the diagnostic switch the device refuses).
fn sst_channel(n: f64, k: f64, treatment: WallTreatment, reference: bool) -> Simple {
    let mesh = BlockMesh::new_2d(40, 20, [0.0, 0.0], [1.0, 0.02], 0.1)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = [("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])), ("outlet", FlowBc::Outlet(0.0)), ("walls", FlowBc::Wall([0.0; 3]))];
    let law = NonNewtonian { relaxation: Some(0.7), ..NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: k, index: n }) };
    let nu0 = law.viscosity(1.0);
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: nu0, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.set_non_newtonian(law, 1.0);
    s.enable_turbulence(Model::KOmegaSst, treatment, Inflow::from_intensity(1.0, 0.05, 10.0, nu0), &[]).unwrap();
    s.turbulence_reference_viscosity = reference;
    s
}

/// The mean wall shear over ρ beyond x = 0.5 m of a channel's wall faces.
fn mean_wall_shear(s: &Simple) -> f64 {
    let fc = s.m.mesh.face_centres();
    let v: Vec<f64> = s.wall_shear().into_iter().filter(|(f, _)| fc[*f][0] > 0.5).map(|(_, t)| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()).collect();
    v.iter().sum::<f64>() / v.len() as f64
}

// ---- the tests -------------------------------------------------------------------------------------

/// Every law's viscosity on the device against the host's, at shear rates from zero to far above the plateaus, and the
/// relaxation in the logarithm.
#[test]
fn the_laws_on_the_device_match_the_hosts() {
    let Some(ctx) = device() else { return };
    let laws = [
        ViscosityLaw::PowerLaw { consistency: 0.5, index: 0.5 },
        ViscosityLaw::PowerLaw { consistency: 0.5, index: 1.5 },
        ViscosityLaw::PowerLaw { consistency: 0.5, index: 1.0 },
        ViscosityLaw::Carreau { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568 },
        ViscosityLaw::CarreauYasuda { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568, a: 1.25 },
        ViscosityLaw::Cross { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, exponent: 0.64 },
        ViscosityLaw::HerschelBulkley { yield_stress: 3.0, consistency: 0.4, index: 0.6 },
        ViscosityLaw::HerschelBulkley { yield_stress: 3.0, consistency: 0.4, index: 1.3 },
        ViscosityLaw::Bingham { yield_stress: 1.0, plastic_viscosity: 0.5 },
        ViscosityLaw::Casson { yield_stress: 0.8, plastic_viscosity: 0.0035 },
    ];
    let mut rates = vec![0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 0.01, 0.03, 0.1, 0.3, 1.0, 2.5, 10.0, 31.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e8];
    rates.extend((0..40).map(|i| 10f64.powf(-3.0 + 0.2 * i as f64)));
    let rho = 1050.0;
    for p in precisions(&ctx) {
        let (rel, rel_old) = match p {
            Precision::F64 => (1e-12, 1e-12),
            Precision::F32 => (2e-4, 2e-4),
        };
        let s = channel(4, 4, NonNewtonian::new(laws[0]), |_| 0.0, 0.7);
        let dev = device_ops(&ctx, &s, p);
        let mut worst = 0.0f64;
        for law in laws {
            for relaxation in [None, Some(0.3), Some(1.0)] {
                let model = NonNewtonian { relaxation, ..NonNewtonian::new(law) };
                let got = evaluate_law(&dev, &model, rho, &rates, None).unwrap();
                for (g, v) in rates.iter().zip(&got) {
                    let want = model.viscosity(*g) / rho;
                    let e = (v - want).abs() / want;
                    worst = worst.max(e);
                    assert!(e <= rel, "{} at {g:e} 1/s {p:?}: device {v:e}, host {want:e}", law.label());
                }
                // the relaxation: from a value ten times the law's, from one a hundred times below, and from none (0)
                let want: Vec<f64> = rates.iter().map(|g| model.viscosity(*g) / rho).collect();
                let olds: Vec<f64> = want.iter().enumerate().map(|(i, w)| w * [10.0, 0.01, 1.0][i % 3]).collect();
                let relaxed = evaluate_law(&dev, &model, rho, &rates, Some(&olds)).unwrap();
                let alpha = model.relaxation();
                for i in 0..rates.len() {
                    let exact = if alpha >= 1.0 { want[i] } else { (olds[i].ln() + alpha * (want[i].ln() - olds[i].ln())).exp() };
                    let e = (relaxed[i] - exact).abs() / exact;
                    worst = worst.max(e);
                    assert!(e <= rel_old, "{} relaxed from {:e} towards {:e} at {:e} 1/s {p:?}: device {:e}, host {exact:e}", law.label(), olds[i], want[i], rates[i], relaxed[i]);
                }
            }
        }
        println!("laws {p:?}: {} laws at {} shear rates, worst relative deviation from the host {worst:.1e}", laws.len(), rates.len());
    }
}

/// The power-law channel of the validation case: the device's iterations equal the CPU's, and converge to the exact
/// profile and pressure gradient within the CPU test's tolerances.
#[test]
fn the_power_law_channel_on_the_device() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for index in [0.5, 1.5] {
            let (make, exact, g_exact) = power_law_case(index, 16);
            compare(&format!("power law n = {index}"), &ctx, &make, p, 6);
            if p == Precision::F32 {
                continue;
            }
            // converged on the device against the exact solution
            let mut s = make();
            let mut g = gpu_for(&ctx, &s, p);
            let (it, r) = g.solve(1e-8, 3000, |_, _| {}).unwrap_or_else(|e| panic!("{e}"));
            g.to_host(&mut s).unwrap();
            let err = worst_error(&s, exact, 1.0);
            let gp = pressure_gradient(&s);
            let (lo, hi) = s.laminar_viscosity.as_ref().unwrap().at_bounds();
            println!("device power law n = {index}: {it} iterations, {r:?}; worst velocity error {:.3} % of U, G {gp:.5} against {g_exact:.5} ({:+.2} %), cells at bounds {lo:.3} {hi:.3}", 100.0 * err, 100.0 * (gp / g_exact - 1.0));
            assert!(r.u[0] < 1e-5 && r.p < 1e-5, "did not converge: {r:?}");
            assert!(err < 0.015, "n = {index}: velocity off by {:.2} % of U", 100.0 * err);
            assert!((gp / g_exact - 1.0).abs() < 0.02, "n = {index}: pressure gradient {gp} against {g_exact}");
            assert!(lo == 0.0 && hi == 0.0, "the bounds are not hit");
        }
    }
}

/// The Bingham channel of the validation case: iterations equal the CPU's, the plug and the profile are the exact ones.
#[test]
fn the_bingham_channel_on_the_device() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let (make, exact, g_exact, y0) = bingham_case();
        compare("Bingham", &ctx, &make, p, 6);
        if p == Precision::F32 {
            continue;
        }
        let mut s = make();
        let mut g = gpu_for(&ctx, &s, p);
        let (it, r) = g.solve(1e-8, 1500, |_, _| {}).unwrap_or_else(|e| panic!("{e}"));
        g.to_host(&mut s).unwrap();
        let u_plug = exact(H);
        let err = worst_error(&s, exact, u_plug);
        let gc = pressure_gradient(&s);
        let v = s.laminar_viscosity.as_ref().unwrap();
        let cc = s.m.mesh.cell_centres();
        let (nx, ny) = (16usize, 32usize);
        let dx = L / nx as f64;
        let dy = 2.0 * H / ny as f64;
        let column: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] > 0.5 * L - dx && cc[c][0] < 0.5 * L).collect();
        let plug = column.iter().filter(|&&c| v.nu[c] * RHO * v.shear_rate[c] < 1.0).count() as f64 * dy;
        println!(
            "device Bingham: {it} iterations, {r:?}; worst velocity error {:.3} % of the plug speed, G {gc:.4} against {g_exact:.4}, plug {plug:.4} against {:.4}",
            100.0 * err,
            2.0 * y0
        );
        assert!(r.u[0] < 1e-5 && r.p < 1e-5, "did not converge: {r:?}");
        assert!(err < 0.01, "velocity off by {:.2} % of the plug speed", 100.0 * err);
        assert!((gc / g_exact - 1.0).abs() < 0.02, "pressure gradient {gc} against {g_exact}");
        assert!((plug - 2.0 * y0).abs() <= 1.01 * dy, "plug width {plug} against {}", 2.0 * y0);
    }
}

/// The lid-driven cavity of a shear-thinning and a shear-thickening fluid: every iteration equals the CPU's (the force
/// `(∇u)ᵀ·∇ν` is large here, and the corner cells have two wall faces), and the run converges on the device to the primary
/// vortex of the CPU's test.
#[test]
fn the_power_law_cavity_on_the_device() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for index in [0.5, 1.5] {
            let d = compare(&format!("cavity n = {index}"), &ctx, &|| cavity(index), p, 8);
            assert!(d.transpose > 0.0, "the force of the varying viscosity is compared");
            if p == Precision::F32 {
                continue;
            }
            let mut s = cavity(index);
            let mut g = gpu_for(&ctx, &s, p);
            let (it, r) = g.solve(1e-7, 2000, |_, _| {}).unwrap_or_else(|e| panic!("{e}"));
            g.to_host(&mut s).unwrap();
            let cc = s.m.mesh.cell_centres();
            let u_min = (0..s.m.n_cells()).filter(|&c| (cc[c][0] - 0.5).abs() < 0.05).map(|c| s.u[0].cells[c]).fold(f64::INFINITY, f64::min);
            let (lo, hi) = s.laminar_viscosity.as_ref().unwrap().at_bounds();
            println!("device cavity n = {index}: {it} iterations, {r:?}, u_min {u_min:.4}, cells at bounds {lo:.3} {hi:.3}");
            assert!(r.u[0] < 1e-5 && r.p < 1e-5, "n = {index}: did not converge: {r:?}");
            assert!(u_min < -0.05 && u_min > -0.6, "n = {index}: primary vortex {u_min}");
        }
    }
}

/// Every law of the library in the cavity, as a whole case: the iterations equal the CPU's (the regularisation of the laws with a
/// yield stress, the plateaus and the relaxation in the logarithm are all in these).
#[test]
fn every_law_steps_like_the_cpu_in_a_cavity() {
    let Some(ctx) = device() else { return };
    let laws = [
        ViscosityLaw::PowerLaw { consistency: 0.05, index: 0.7 },
        ViscosityLaw::Carreau { zero_shear: 0.2, infinite_shear: 0.02, time_constant: 1.0, index: 0.4 },
        ViscosityLaw::CarreauYasuda { zero_shear: 0.2, infinite_shear: 0.02, time_constant: 1.0, index: 0.4, a: 1.5 },
        ViscosityLaw::Cross { zero_shear: 0.2, infinite_shear: 0.02, time_constant: 1.0, exponent: 0.7 },
        ViscosityLaw::HerschelBulkley { yield_stress: 0.02, consistency: 0.05, index: 0.7 },
        ViscosityLaw::Bingham { yield_stress: 0.02, plastic_viscosity: 0.05 },
        ViscosityLaw::Casson { yield_stress: 0.01, plastic_viscosity: 0.04 },
    ];
    for p in precisions(&ctx) {
        for law in laws {
            let name = format!("cavity of {}", law.label());
            let make = || cavity_of(NonNewtonian::new(law), 0.05);
            let d = compare(&name, &ctx, &make, p, 5);
            assert!(d.shear > 0.0 || p == Precision::F32 || d.nu == 0.0, "the shear rate is compared");
        }
    }
}

/// k-ω SST with a shear-thinning fluid (the turbulence model takes the viscosity of each cell and wall face, as the host's does
/// with `Turbulence::local_nu`) with each wall treatment: the iterations of the device equal the CPU's, field by field.
#[test]
fn sst_with_a_power_law_fluid_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::LowYPlus, WallTreatment::WallFunctions] {
            if p == Precision::F32 && treatment != WallTreatment::AllYPlus {
                continue;
            }
            let make = || sst_channel(0.6, 1.5e-5, treatment, false);
            // the viscosity of the nearly uniform core of the channel, where the shear rate is a millionth of the wall's, is
            // sensitive to the round-off of the velocity, and 32-bit numbers (1e-7) amplify it from one iteration to the next:
            // after 3 iterations the flow agrees to 3e-4 and the viscosity of the worst cell to a quarter
            let (t, n) = if p == Precision::F64 { (Tol { visc: 1e-6, ..tol(p) }, 8) } else { (Tol { visc: 0.3, ..tol(p) }, 3) };
            let d = compare_with(&format!("SST {treatment:?} with n = 0.6"), &ctx, &make, p, n, t);
            assert!(d.k > 0.0 || p == Precision::F32 || d.omega > 0.0, "k and omega are compared");
        }
    }
}

/// The same channel run on to a steady state on the device (the iterations of the CPU's own test, 300) gives the CPU's wall
/// shear, which is not the one the reference viscosity gives (so the test sees the fluid's own viscosity in the turbulence model).
#[test]
fn the_wall_shear_of_the_sst_channel_on_the_device_is_the_cpus() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let make = |reference: bool| sst_channel(0.6, 1.5e-5, WallTreatment::AllYPlus, reference);
    let mut cpu = make(false);
    for _ in 0..300 {
        cpu.iterate();
    }
    let mut reference = make(true);
    for _ in 0..300 {
        reference.iterate();
    }
    let mut s = make(false);
    let mut g = gpu_for(&ctx, &s, p);
    for _ in 0..300 {
        g.iterate();
    }
    g.to_host(&mut s).unwrap();
    let (tc, tr, tg) = (mean_wall_shear(&cpu), mean_wall_shear(&reference), mean_wall_shear(&s));
    println!(
        "mean wall shear beyond x = 0.5: CPU {tc:.5e}, device {tg:.5e} ({:+.2e}), CPU with the reference viscosity {tr:.5e} ({:+.1} %)",
        tg / tc - 1.0,
        100.0 * (tr / tc - 1.0)
    );
    assert!((tg / tc - 1.0).abs() < 1e-3, "device {tg}, CPU {tc}");
    assert!((tr / tc - 1.0).abs() > 0.02, "the test does not see the viscosity the turbulence model takes: {tr} against {tc}");
    // the state the device hands back is the CPU's to continue from: the next CPU iteration is the device's next one
    let nu_dev = s.laminar_viscosity.as_ref().unwrap().nu.clone();
    let nu_cpu = cpu.laminar_viscosity.as_ref().unwrap().nu.clone();
    assert!(maxdiff(&nu_dev, &nu_cpu) < 1e-3, "viscosity of the cells");
    assert!(s.turbulence.as_ref().unwrap().local_nu.is_some(), "the turbulence model has the viscosity it was last given");
}

// ---- the scale-resolving models: transient steps -----------------------------------------------------------

/// One CPU step with the linear solves as tight as the device's and the turbulence equations as tight as 64-bit numbers allow.
fn cpu_step(s: &mut Simple, max_outer: usize) -> StepReport {
    let old = solve::amg_settings();
    solve::set_amg_settings(amg());
    let r = turbulence::with_transport_controls(transport_controls(Precision::F64), || solve::with_sym_solver(SymSolver::Amg, || s.step(max_outer, 0.0)));
    solve::set_amg_settings(old);
    r
}

/// `steps` transient steps of `dt` (3 outer iterations each) on the CPU and on the device from the same state. With `limit`, every
/// step's fields are compared to it; without, the CPU's turbulence model is held at the reference viscosity (the switch the device
/// refuses) and the worst deviation of the device from it is returned, which shows how far the model's own viscosity matters.
fn run_steps(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn(f64) -> Simple, p: Precision, dt: f64, steps: usize, limit: Option<&Tol>) -> Diff {
    let mut s = make(dt);
    let mut g = gpu_for(ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    s.turbulence_reference_viscosity = limit.is_none();
    let mut worst = Diff::default();
    for step in 0..steps {
        let rc = cpu_step(&mut s, 3);
        let rg = g.step(3, 0.0).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(rc.outer_iterations, rg.outer_iterations, "{name} {p:?} step {step}");
        assert!((rc.time - rg.time).abs() <= 1e-12 * rc.time.abs());
        let d = field_diff(&s, &g);
        if let Some(t) = limit {
            assert!(d.flow() < t.fields && d.visc() < t.visc && d.model() < t.turb, "{name} {p:?} step {step}: fields differ: {d:?}");
        }
        worst = worst.max(d);
    }
    println!(
        "{name} {p:?}{}: {steps} steps of {dt:.4} on {} cells, worst deviation from the CPU: {worst:?}",
        if limit.is_some() { "" } else { " (the CPU's model at the reference viscosity)" },
        s.m.n_cells()
    );
    worst
}

/// The cells of the LES region of a detached-eddy model (1 where it resolves the eddies).
fn des_region(s: &Simple) -> Vec<f64> {
    s.turbulence.as_ref().expect("a turbulence model").model.output_fields().into_iter().find(|f| f.0 == "DES LES region").expect("the DES state").2.to_vec()
}

/// The steps' tolerances of the transient cases: the viscosity of the cells where the shear rate nearly vanishes is the one that
/// takes the round-off of the velocity (see [`Tol::visc`]).
fn transient_tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { visc: 1e-6, ..tol(p) },
        Precision::F32 => Tol { visc: 0.3, ..tol(p) },
    }
}

/// The 10 x 6 x 4 box of `gpu_des.rs`: inflow at x = 0, walls at y = 0 and 0.5, symmetry planes at z = 0 and 0.5.
fn des_mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([10, 6, 4], [0.0; 3], [2.0, 0.5, 0.5])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "sides", PatchKind::Symmetry)
        .side(5, "sides", PatchKind::Symmetry)
        .build()
        .unwrap()
}

/// A Carreau fluid with a zero-shear viscosity 17 times the infinite-shear one (that of air): at the shear rates of the box the
/// viscosity is a few 1e-5 to 1e-4 m²/s, where the detached-eddy model has both its regions.
fn des_setup(sr: ScaleResolving) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Gel", "density": 1.2, "viscosity": 1.8e-5,
                       "non_newtonian": {"law": "carreau", "zero_shear": 3.0e-4, "infinite_shear": 1.8e-5, "time_constant": 0.5, "index": 0.4}}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Gel"}, "time": "transient",
                     "turbulence": "des", "gravity": null,
                     "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}]}]
    }))
    .unwrap();
    s.physics.0[0].scale_resolving = Some(sr);
    s
}

/// The box with a repeatable disturbance of the velocity (so that the model sees resolved eddies) as a `Simple`, ready for the
/// transient steps `dt`.
fn des_box(variant: DesVariant, dt: f64) -> Simple {
    let mut sr = ScaleResolving { des_base: DesBase::KOmegaSst, des: variant, ..ScaleResolving::default() };
    sr.statistics_start.set(0.0);
    let mut s = FvSolver::new(&des_setup(sr), "Channel", des_mesh()).unwrap();
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    for (c, x) in cc.iter().enumerate() {
        let (a, b) = (std::f64::consts::TAU * x[0], std::f64::consts::TAU * 2.0 * x[2]);
        s.flow.u[1].cells[c] += 0.2 * a.sin() * b.cos();
        s.flow.u[2].cells[c] += 0.2 * a.cos() * b.sin();
    }
    let mut flow = s.flow;
    flow.start_transient(dt, TimeScheme::Bdf2);
    flow
}

/// Detached-eddy simulation (SST-DES, DDES and IDDES) of a shear-thinning fluid: the model's own viscosity of each cell and wall
/// face in the length scale, the shielding function and the hybrid convection (the cells in the LES region have their own
/// viscosity there), step by step like the CPU's.
#[test]
fn detached_eddy_simulation_of_a_carreau_fluid_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let dt = 0.1;
    for (variant, name) in [(DesVariant::Des, "SST-DES"), (DesVariant::Ddes, "SST-DDES"), (DesVariant::Iddes, "SST-IDDES")] {
        let probe = des_box(variant, dt);
        assert!(probe.laminar_viscosity.is_some() && probe.turbulence.is_some(), "{name}: the case has a fluid with a law and a model");
        assert!(probe.gpu_blockers().is_empty(), "{name}: {:?}", probe.gpu_blockers());
        for p in precisions(&ctx) {
            if p == Precision::F32 && variant != DesVariant::Ddes {
                continue;
            }
            let make = |dt: f64| des_box(variant, dt);
            let t = transient_tol(p);
            let d = run_steps(&format!("{name} Carreau box 10x6x4"), &ctx, &make, p, dt, 5, Some(&t));
            assert!(d.nu >= 0.0 && d.transpose >= 0.0);
            if p == Precision::F32 {
                continue;
            }
            // the detached-eddy model is doing something: cells of both regions
            let mut s = make(dt);
            for _ in 0..5 {
                cpu_step(&mut s, 3);
            }
            let region = des_region(&s);
            let les = region.iter().filter(|r| **r > 0.5).count();
            let nu = &s.laminar_viscosity.as_ref().unwrap().nu;
            let (lo, hi) = (nu.iter().cloned().fold(f64::MAX, f64::min), nu.iter().cloned().fold(0.0, f64::max));
            println!("  {name}: {les} of {} cells in the LES region, the viscosity of the cells from {lo:.2e} to {hi:.2e} m2/s", region.len());
            assert!(les > 0 && les < region.len(), "{name}: both regions");
            assert!(hi / lo > 2.0, "{name}: the viscosity varies from cell to cell: {lo:e} to {hi:e}");
            // the model sees that viscosity: held at the reference viscosity the CPU's model does not agree with the device
            let r = run_steps(&format!("{name} Carreau box 10x6x4"), &ctx, &make, p, dt, 5, None);
            assert!(r.model() > 1e-5 || r.flow() > 1e-5, "{name}: the test does not see the viscosity of the model: {r:?}");
        }
    }
}

// ---- large-eddy simulation of a periodic channel -------------------------------------------------------------

const RE_TAU: f64 = 395.0;
const LX: f64 = std::f64::consts::TAU;
const LZ: f64 = std::f64::consts::PI;

/// Wall-clustered cell faces y(eta) = 1 + tanh(s (2 eta - 1))/tanh(s) of `ny` cells, with s such that the first cell is `dy1` tall.
fn wall_clustered_y(ny: usize, dy1: f64) -> Vec<f64> {
    let face = |s: f64, j: usize| 1.0 + (s * (2.0 * j as f64 / ny as f64 - 1.0)).tanh() / s.tanh();
    let (mut lo, mut hi) = (1e-6, 12.0);
    for _ in 0..200 {
        let s = 0.5 * (lo + hi);
        if face(s, 1) > dy1 {
            lo = s;
        } else {
            hi = s;
        }
    }
    let s = 0.5 * (lo + hi);
    (0..=ny).map(|j| face(s, j)).collect()
}

/// The periodic channel's mesh (walls at y = 0 and 2, the faces in x and z paired).
fn les_mesh(n: [usize; 3], dy1: f64) -> fluidcraft_mesh::PolyMesh {
    let mut m = BlockMesh::new(n, [0.0; 3], [LX, 2.0, LZ])
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "zmin", PatchKind::Patch)
        .side(5, "zmax", PatchKind::Patch)
        .build()
        .unwrap();
    let ys = wall_clustered_y(n[1], dy1);
    let pts = m.points().iter().map(|p| [p[0], ys[(p[1] / 2.0 * n[1] as f64).round() as usize], p[2]]).collect();
    m.set_points(pts);
    m
}

/// A shear-thinning fluid with the viscosity of the Newtonian channel (1/395) as its reference: from twice that at rest to a tenth
/// of it far above the shear rates of the wall (a few hundred 1/s), where the near-wall cells take the lower values.
fn les_setup(subgrid: SubgridModel) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Gel", "density": 1.0, "viscosity": 1.0 / RE_TAU,
                       "non_newtonian": {"law": "carreau", "zero_shear": 5.0e-3, "infinite_shear": 2.5e-4, "time_constant": 0.02, "index": 0.4}}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Gel"}, "time": "transient", "turbulence": "les", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut sr = ScaleResolving { subgrid, statistics: Statistics::On, ..ScaleResolving::default() };
    sr.statistics_start.set(0.0);
    sr.refresh();
    s.physics.0[0].scale_resolving = Some(sr);
    let mut streamwise = PeriodicPair::translation("Streamwise", &["xmin"], &["xmax"]);
    streamwise.drive = Some(FlowDrive::PressureDrop { per_metre: 1.0 });
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: streamwise }).unwrap();
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: PeriodicPair::translation("Spanwise", &["zmin"], &["zmax"]) }).unwrap();
    s
}

/// Reichardt's (1951) law of the wall in wall units.
fn reichardt(yp: f64) -> f64 {
    (1.0 + 0.41 * yp).ln() / 0.41 + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-yp / 3.0).exp())
}

/// The channel as a `Simple` (the flow of the solver the case makes), started from a turbulent-looking field (Reichardt's mean
/// profile with a repeatable disturbance) and ready for the transient steps `dt`.
fn les_channel(n: [usize; 3], dy1: f64, subgrid: SubgridModel, dt: f64) -> Simple {
    let mut s = FvSolver::new(&les_setup(subgrid), "Channel", les_mesh(n, dy1)).unwrap();
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    for (c, x) in cc.iter().enumerate() {
        let d = x[1].min(2.0 - x[1]);
        s.flow.u[0].cells[c] = reichardt(d * RE_TAU);
        let (a, b) = (2.0 * x[0], 4.0 * x[2]);
        let w = (d * RE_TAU / 30.0).min(1.0) * (1.0 - d).max(0.0);
        s.flow.u[1].cells[c] = 0.5 * w * (a.sin() * b.cos());
        s.flow.u[2].cells[c] = 0.5 * w * (a.cos() * b.sin());
        s.flow.u[0].cells[c] += 1.5 * w * (a.cos() * b.cos());
    }
    let mut flow = s.flow;
    flow.start_transient(dt, TimeScheme::Bdf2);
    flow
}

/// WALE and Smagorinsky (van Driest damped with the viscosity of the nearest wall face) in a periodic channel of a shear-thinning
/// fluid: step by step like the CPU's, and the model's eddy viscosity depends on the fluid's viscosity (held at the reference
/// viscosity, the CPU's model differs from the device's).
#[test]
fn large_eddy_simulation_of_a_carreau_fluid_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let n = [8, 10, 8];
    let dt = 0.5 * (LX / n[0] as f64) / 20.5;
    for (subgrid, name) in [(SubgridModel::Wale, "WALE"), (SubgridModel::Smagorinsky, "Smagorinsky")] {
        let probe = les_channel(n, 0.05, subgrid, dt);
        assert!(probe.laminar_viscosity.is_some() && probe.turbulence.is_some(), "{name}: the case has a fluid with a law and a model");
        assert!(probe.gpu_blockers().is_empty(), "{name}: {:?}", probe.gpu_blockers());
        for p in precisions(&ctx) {
            if p == Precision::F32 && subgrid != SubgridModel::Wale {
                continue;
            }
            let make = |dt: f64| les_channel(n, 0.05, subgrid, dt);
            let t = transient_tol(p);
            run_steps(&format!("LES {name} Carreau channel 8x10x8"), &ctx, &make, p, dt, 4, Some(&t));
            if p == Precision::F32 {
                continue;
            }
            let mut s = make(dt);
            for _ in 0..4 {
                cpu_step(&mut s, 3);
            }
            let nu = &s.laminar_viscosity.as_ref().unwrap().nu;
            let (lo, hi) = (nu.iter().cloned().fold(f64::MAX, f64::min), nu.iter().cloned().fold(0.0, f64::max));
            println!("  LES {name}: the viscosity of the cells from {lo:.2e} to {hi:.2e}");
            assert!(hi / lo > 2.0, "{name}: the viscosity varies from cell to cell: {lo:e} to {hi:e}");
            let r = run_steps(&format!("LES {name} Carreau channel 8x10x8"), &ctx, &make, p, dt, 4, None);
            assert!(r.model() > 1e-5 || r.flow() > 1e-5, "{name}: the test does not see the viscosity of the model: {r:?}");
        }
    }
}

// ---- the host's state on the device and back; what the device refuses -------------------------------------------

/// The state of the host (the cells' and faces' viscosity of the fluid, and the turbulence model's copy of it) goes to the device
/// in the middle of a run and comes back: 3 iterations on the CPU, 3 on the device, 3 on the CPU again are the 9 iterations of the CPU.
#[test]
fn the_state_goes_to_the_device_and_back() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let make = || sst_channel(0.6, 1.5e-5, WallTreatment::AllYPlus, false);
    let mut cpu = make();
    tight(&mut cpu, None, p);
    for _ in 0..9 {
        cpu_iterate(&mut cpu);
    }
    let mut s = make();
    tight(&mut s, None, p);
    for _ in 0..3 {
        cpu_iterate(&mut s);
    }
    let mut g = gpu_for(&ctx, &s, p);
    tight(&mut s, Some(&mut g), p);
    for _ in 0..3 {
        g.iterate();
    }
    // the device's own copy is the state the CPU is left with
    let on_device = g.visc.as_ref().unwrap().cell_viscosity().unwrap();
    g.to_host(&mut s).unwrap();
    let v = s.laminar_viscosity.as_ref().unwrap();
    assert!(maxdiff(&on_device, &v.nu) < 1e-14, "the viscosity of the cells comes back as it is on the device");
    let local = s.turbulence.as_ref().unwrap().local_nu.as_ref().expect("the model has the viscosity of the fluid");
    assert!(maxdiff(&local.cells, &v.nu) < 1e-14, "the model's copy of the cells' viscosity is the fluid's");
    for _ in 0..3 {
        cpu_iterate(&mut s);
    }
    let (vs, vc) = (s.laminar_viscosity.as_ref().unwrap(), cpu.laminar_viscosity.as_ref().unwrap());
    let du = (0..2).map(|i| maxdiff(&s.u[i].cells, &cpu.u[i].cells)).fold(0.0, f64::max);
    let (dp, dnu, dface) = (maxdiff(&s.p.cells, &cpu.p.cells), maxdiff(&vs.nu, &vc.nu), maxdiff(&vs.nu_face, &vc.nu_face));
    let (dk, dw) = (
        maxdiff(s.turbulence.as_ref().unwrap().k().unwrap(), cpu.turbulence.as_ref().unwrap().k().unwrap()),
        maxdiff(&s.turbulence.as_ref().unwrap().omega().unwrap(), &cpu.turbulence.as_ref().unwrap().omega().unwrap()),
    );
    println!("3 iterations on the CPU, 3 on the device, 3 on the CPU against 9 on the CPU: u {du:.1e}, p {dp:.1e}, nu {dnu:.1e}, nu_face {dface:.1e}, k {dk:.1e}, omega {dw:.1e}");
    assert!(du < 1e-8 && dp < 1e-8 && dk < 1e-8 && dw < 1e-8 && dnu < 1e-6 && dface < 1e-5, "the state is not the CPU's after the round trip");
}

/// What the device does not have is refused by name, in plain words (the diagnostic switch of the turbulence model, a viscosity that
/// follows the temperature), and the plain non-Newtonian cases are not refused.
#[test]
fn what_stays_on_the_cpu_is_refused_by_name() {
    // not refused: a laminar fluid, with every wall treatment of the SST model, and the scale-resolving models
    for s in [
        cavity(0.5),
        sst_channel(0.6, 1.5e-5, WallTreatment::AllYPlus, false),
        sst_channel(0.6, 1.5e-5, WallTreatment::LowYPlus, false),
        sst_channel(0.6, 1.5e-5, WallTreatment::WallFunctions, false),
    ] {
        assert!(s.gpu_blockers().is_empty(), "{:?}", s.gpu_blockers());
    }
    // the diagnostic switch that gives the turbulence model the reference viscosity: the device gives it the fluid's own
    let s = sst_channel(0.6, 1.5e-5, WallTreatment::AllYPlus, true);
    let b = s.gpu_blockers();
    assert!(b.iter().any(|m| m.contains("non-Newtonian") && m.contains("reference viscosity")), "{b:?}");
    if let Some(ctx) = device() {
        let e = GpuSimple::new(&ctx, &s, Precision::F32).err().expect("the switch must be refused");
        assert!(e.contains("non-Newtonian") && e.contains("reference viscosity"), "{e}");
    }
    // a viscosity that follows the temperature: the energy equation is not on the device
    let mut water = fluidcraft_case::setup::material("Water").unwrap();
    water.laws.viscosity = Some(fluidcraft_case::property_law::PropertyLaw::Reference { fluid: fluidcraft_case::properties::Fluid::Water });
    let mut setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Fluid", "phases": {"type": "single", "material": "Water"}, "time": "steady", "turbulence": "k_omega_sst",
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}, "energy": {"initial_temperature": 293.15}}],
        "regions": [{"name": "Box", "physics": "Fluid", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "In", "surfaces": ["xmin"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0], "thermal": {"type": "temperature", "value": 293.15}},
                        {"name": "Out", "surfaces": ["xmax"], "type": "outlet", "pressure": 0.0},
                        {"name": "Bottom", "surfaces": ["bottom"], "type": "wall", "thermal": {"type": "heat_flux", "value": 0.0}},
                        {"name": "Top", "surfaces": ["top"], "type": "wall", "thermal": {"type": "heat_flux", "value": 0.0}}]}]
    }))
    .unwrap();
    setup.apply(SetupEdit::AddMaterial { material: water }).unwrap();
    setup.resolve();
    let mesh = BlockMesh::new_2d(8, 4, [0.0, 0.0], [1.0, 0.02], 0.1)
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let solver = FvSolver::new(&setup, "Box", mesh).unwrap();
    let b = solver.gpu_blockers();
    assert!(b.iter().any(|m| m.contains("follows the temperature") && m.contains("energy equation")), "{b:?}");
}
