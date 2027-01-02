//! k-ω SST on the device (`GpuSimple` with a turbulence model) against the CPU's (`Simple::iterate`): the
//! same start, the linear solves of the flow and of the turbulence equations taken to the same tight
//! tolerance, the residual histories and fields (U, p, flux, k, ω, ν_t) compared iteration by iteration
//! (64-bit numbers: 1e-8; 32-bit: 1e-3), converged to the same steady state (velocity profile and skin
//! friction), the wall treatments, and the cases the device refuses. Skipped (with a message) where there
//! is no adapter; on a machine without a GPU run them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan cargo test --release -p fluidcraft-fv --features gpu --test gpu_sst`.
#![cfg(feature = "gpu")]

mod common;
#[path = "common/crushed.rs"]
mod crushed;
#[path = "common/draught.rs"]
mod draught;

use common::backstep;
use common::{tmr_freestream, tmr_mesh, NU};
use fluidcraft_fv::gpu::{self, FvDevice, FvKernels, GpuContext, GpuGeom, GpuMesh, GpuSimple, GpuSimpleOptions, Kernels, Precision};
use fluidcraft_fv::simple::{FlowBc, Residuals, Settings, Simple};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, SymSolver};
use fluidcraft_fv::turbulence::{self, Inflow, Model, WallTreatment};
use fluidcraft_fv::{FvMesh, LduMatrix};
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
    gpu_for_grid(ctx, s, p, None)
}

/// [`gpu_for`] with at most `max_groups` workgroups along one dimension of a dispatch (grids of workgroups,
/// as a mesh of millions of cells needs on a device with a small limit).
fn gpu_for_grid(ctx: &Arc<GpuContext>, s: &Simple, p: Precision, max_groups: Option<u32>) -> GpuSimple {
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

/// One CPU iteration with the turbulence equations solved as tight as 64-bit numbers allow (the reference,
/// whatever the device's precision) and the flow's solves with the AMG-CG of the device's settings.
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
    /// The pressure's residual in the first four iterations. (In a stream that is still uniform the mass balance of a thin cell is less than the last
    /// digit of a 32-bit velocity: see gpu_ke.rs. The processor from the device's own state has it 2.2 % lower in the second.)
    p_first: f64,
    /// U, p and the flux.
    fields: f64,
    /// k, ω and ν_t: a boundary layer mesh of 10⁴ cell aspect ratio, ω of 10⁶ in the wall cells and 10² outside
    /// and the near-wall diffusion of ω ∝ 1/y² leave 32-bit numbers a few digits.
    turb: f64,
    /// The same in the first iteration: ω starts from its uniform free-stream value, the wall cells take 10³ to
    /// 10⁶ and the first solve is the worst scaled (32-bit: two digits).
    turb_first: f64,
    /// ν_t is the ratio of two fields that differ by many decades, and where ω is small, which its largest value does not weigh, it is less
    /// exact than they are: 1.8e-8 in a box with crushed layers, k and ω 2e-12.
    nut: f64,
}

fn tol(p: Precision) -> Tol {
    match p {
        Precision::F64 => Tol { res: 1e-8, floor: 1e-11, p_first: 1e-8, fields: 1e-8, turb: 1e-8, turb_first: 1e-8, nut: 1e-7 },
        // fields 2e-3: the V-cycle pressure solves of the latency work stop at slightly different residuals than the CPU's W cycle in 32-bit numbers (the f64 rows above are the exact check)
        Precision::F32 => Tol { res: 2e-2, floor: 5e-5, p_first: 5e-2, fields: 2e-3, turb: 3e-3, turb_first: 3e-2, nut: 3e-3 },
    }
}

/// Run `n` iterations on the CPU and on the device from the same state; compare after each.
fn compare(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize) {
    compare_with(name, ctx, make, p, n, |_, _| {});
}

fn compare_with(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize, tweak: impl Fn(&mut Simple, &mut GpuSimple)) {
    compare_grid(name, ctx, make, p, n, None, tweak);
}

fn compare_grid(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, n: usize, max_groups: Option<u32>, tweak: impl Fn(&mut Simple, &mut GpuSimple)) {
    let mut s = make();
    let mut g = gpu_for_grid(ctx, &s, p, max_groups);
    tight(&mut s, Some(&mut g), p);
    tweak(&mut s, &mut g);
    let t = tol(p);
    let mut worst = Diff { u: 0.0, p: 0.0, flux: 0.0, k: 0.0, omega: 0.0, nut: 0.0 };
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
            println!(
                "  {name} {p:?} iteration {it}: residuals CPU {:?} {:?} {:?}, device {:?} {:?} {:?}; fields u {:.1e} p {:.1e} k {:.1e} omega {:.1e} nut {:.1e}",
                rc.u, rc.p, rc.turbulence, rg.u, rg.p, rg.turbulence, d.u, d.p, d.k, d.omega, d.nut
            );
        }
        let pairs = [(rc.u[0], rg.u[0]), (rc.p, rg.p), (rc.continuity, rg.continuity), (rc.turbulence[0], rg.turbulence[0]), (rc.turbulence[1], rg.turbulence[1]), (rc.u[1], rg.u[1])];
        for (k, (c, dv)) in pairs.iter().enumerate() {
            worst_res = worst_res.max((c - dv).abs() / (c.abs() + t.floor / t.res));
            let res = if k == 1 && it < 4 { t.p_first } else { t.res };
            assert!(
                (c - dv).abs() <= res * c.abs() + t.floor,
                "{name} {p:?} iteration {it}: residual {k} (u, p, continuity, k, omega, v): CPU {c:e}, device {dv:e} (all: {rc:?} / {rg:?})"
            );
        }
        let tt = if it == 0 { t.turb_first } else { t.turb };
        assert!(
            d.u < t.fields && d.p < t.fields && d.flux < t.fields && d.k < tt && d.omega < tt && d.nut < tt.max(t.nut),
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

/// A quarter of a square duct: walls at the bottom and on one side (the cells in the corner have two wall
/// faces), symmetry planes at the others, a uniform inflow; the bottom wall moves with `lid` (m/s along x).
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
    s.enable_turbulence(Model::KOmegaSst, treatment, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4), &[]).unwrap();
    s
}

/// A box with a sliding roof and a stack of layers of `layer` m on its rising floor, crushed under a rough core. Where the
/// stack ends, the velocity's gradient across its layers would carry the speed along the side walls far off.
fn box_with_a_crushed_stack(layer: f64) -> Simple {
    let m = crushed::Stack { layer: Some(layer), lean: 0.0, bump: 0.0, pushed: 0.55 }.on_a_slope(0.2);
    assert!(m.poor && !m.lopsided.is_empty());
    let bcs = [("inlet", [0.0; 3]), ("outlet", [0.0; 3]), ("floor", [0.0; 3]), ("roof", [1.0, 0.0, 0.0])].map(|(p, u)| (p, FlowBc::Wall(u)));
    let mut s = Simple::new(m, &bcs, Settings { nu: 1e-4, alpha_u: 0.7, alpha_p: 0.3, ..Default::default() }).unwrap();
    s.set_velocity(|_| [0.5, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.05, 10.0, 1e-4), &[]).unwrap();
    s
}

fn draught_with(treatment: WallTreatment, settings: Settings) -> Simple {
    let mut s = draught::duct(CellShape::Tet, 0.5, settings);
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
        let tol = if p == Precision::F64 { 3e-14 } else { 5e-6 }; // 1.0e-14 measured on an RTX 4070 Ti (lavapipe: below 2e-15)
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

/// A loss that is made implicit goes to the coefficient over the cell's value, and in a cell with next to nothing left as at most
/// 1000 times the cell's own coefficient (`implicit_losses` of the CPU): one such cell must not swamp the others.
#[test]
fn a_loss_adds_at_most_the_limit_to_the_coefficient_on_the_device() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let s = plate(24, 24, 1.0, WallTreatment::LowYPlus);
        let dev = FvDevice::new(&ctx, &s.m, p).unwrap();
        // the cell's value, the loss, and what the coefficient 0.5 and the source 0.25 become
        let cells = [(2.0, 3.0, 2.0, 3.25), (1e-16, 3.0, 500.5, 3.25), (1e-30, 1.0, 500.5, 1.25), (2.0, -3.0, 0.5, 0.25), (0.0, 3.0, 0.5, 0.25), (-1.0, 3.0, 0.5, 0.25)];
        let array = |name: &str, value: &dyn Fn(usize) -> f64| {
            let a = dev.cell_scalar(name).unwrap();
            a.upload(&(0..dev.n_cells()).map(|c| value(c % cells.len())).collect::<Vec<f64>>()).unwrap();
            a
        };
        let (plain, phi) = (array("plain", &|c| 0.25 + cells[c].1), array("phi", &|c| cells[c].0));
        let (source, diag) = (array("source", &|_| 0.25), array("diag", &|_| 0.5));
        let own = array("own", &|_| 0.0);
        dev.exec(|plan| {
            plan.push(gpu::Step::Dispatch(dev.op(
                "k_t_loss",
                &[],
                &[(gpu::Role::Ia, &plain.buf), (gpu::Role::Ib, &phi.buf), (gpu::Role::Oa, &source.buf), (gpu::Role::Ob, &diag.buf), (gpu::Role::Oc, &own.buf)],
                &[],
                &[],
                dev.n_cells(),
            )?));
            Ok(())
        })
        .unwrap();
        let (source, diag, own) = (source.download().unwrap(), diag.download().unwrap(), own.download().unwrap());
        for c in 0..dev.n_cells() {
            let (value, loss, d, b) = cells[c % cells.len()];
            assert_eq!((diag[c], source[c], own[c]), (d, b, 0.5), "{p:?}, cell {c} of value {value:e} and loss {loss}");
        }
    }
}

/// The rows whose sinks have run away count less in the solve, by as much as on the CPU (`LduMatrix::tame_rows`), and by no more
/// than 32-bit numbers can hold.
#[test]
fn a_runaway_sink_counts_as_little_on_the_device_as_on_the_cpu() {
    let Some(ctx) = device() else { return };
    let s = plate(24, 24, 1.0, WallTreatment::LowYPlus);
    let (n, ni) = (s.m.n_cells(), s.m.n_internal());
    // the diagonal over the one without the sinks, 2 (NaN: none was there)
    let over = [1.0, 9e4, 1.1e5, 3e7, 1e16, f64::NAN];
    let own: Vec<f64> = (0..n).map(|c| if over[c % 6].is_nan() { 0.0 } else { 2.0 }).collect();
    let mut host = LduMatrix::zeros(&s.m);
    (0..n).for_each(|c| (host.diag[c], host.source[c]) = (if own[c] > 0.0 { 2.0 * over[c % 6] } else { 3.0 }, 1.0 + c as f64));
    (0..ni).for_each(|f| (host.upper[f], host.lower[f]) = (-1.0 - f as f64 / ni as f64, -0.5));
    for p in precisions(&ctx) {
        let dev = FvDevice::new(&ctx, &s.m, p).unwrap();
        let a = dev.matrix().unwrap();
        for (d, h) in [(&a.diag, &host.diag), (&a.upper, &host.upper), (&a.lower, &host.lower), (&a.source, &host.source)] {
            d.upload(h).unwrap();
        }
        let (device_own, share) = (dev.cell_scalar("own").unwrap(), dev.cell_scalar("share").unwrap());
        device_own.upload(&own).unwrap();
        dev.exec(|plan| dev.tame_rows(plan, &a, &device_own, &share, 1e5)).unwrap();
        let mut want = host.clone();
        want.tame_rows(&s.m, &own, 1e5);
        let tol = if p == Precision::F64 { 1e-14 } else { 1e-6 };
        for (what, d, h) in [("diagonal", &a.diag, &want.diag), ("upper", &a.upper, &want.upper), ("lower", &a.lower, &want.lower), ("source", &a.source, &want.source)] {
            for (i, (d, h)) in d.download().unwrap().iter().zip(h).enumerate() {
                assert!((d - h).abs() <= tol * h.abs(), "{p:?}, {what} {i}: {d:e} on the device, {h:e} on the CPU");
            }
        }
        // 10³⁰ times over: next to nothing, but still a row that can be divided by its diagonal
        a.diag.upload(&vec![1e35; n]).unwrap();
        a.source.upload(&vec![1e35; n]).unwrap();
        dev.exec(|plan| dev.tame_rows(plan, &a, &device_own, &share, 1e5)).unwrap();
        for (d, b) in a.diag.download().unwrap().iter().zip(a.source.download().unwrap()) {
            assert!(*d > 0.0 && (d / b - 1.0).abs() < 1e-5, "{p:?}: {d:e}, {b:e}");
        }
    }
}

#[test]
fn the_flat_plate_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("flat plate 24x24, low y+", &ctx, &|| plate(24, 24, 1.0, WallTreatment::LowYPlus), p, 25);
    }
}

#[test]
fn the_wall_treatments_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("flat plate, all y+ wall treatment, y+ 1", &ctx, &|| plate(24, 24, 1.0, WallTreatment::AllYPlus), p, 20);
        compare("flat plate, all y+ wall treatment, y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::AllYPlus), p, 20);
        compare("flat plate, wall functions, y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::WallFunctions), p, 20);
        // the sublayer branch of the wall functions (y+ below 11.06)
        compare("flat plate, wall functions, y+ 5", &ctx, &|| plate(24, 20, 5.0, WallTreatment::WallFunctions), p, 20);
    }
}

#[test]
fn a_three_dimensional_half_channel_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("half channel 3D, all y+", &ctx, &|| half_channel_3d(16, 12, 3, WallTreatment::AllYPlus), p, 15);
        compare("half channel 3D, low y+", &ctx, &|| half_channel_3d(16, 12, 3, WallTreatment::LowYPlus), p, 10);
    }
}

#[test]
fn cells_with_two_wall_faces_and_moving_walls_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::LowYPlus, WallTreatment::WallFunctions] {
            compare(&format!("quarter duct, {treatment:?}"), &ctx, &|| quarter_duct(12, 8, 0.0, treatment), p, 8);
        }
        // the floor moves at 0.3 of the inflow's speed: the speed along the wall is relative to it
        compare("quarter duct, moving floor", &ctx, &|| quarter_duct(12, 8, 0.3, WallTreatment::AllYPlus), p, 8);
    }
}

/// The cells at the end of wall layers have their turbulence from their own wall, not from the one they end on.
#[test]
fn wall_layers_that_end_on_another_wall_iterate_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::WallFunctions] {
            compare(&format!("duct with layers on the side, {treatment:?}"), &ctx, &|| duct_with_layers_on_the_side(treatment), p, 8);
        }
    }
}

/// Where crushed layers end at a wall, the speed along it is that of the cells beside it, as on the CPU (`FvMesh::delta`).
/// In 64-bit numbers: 32 bits do not hold an ω of 5 in the core beside 2·10⁷ in the stack.
#[test]
fn the_speed_along_a_wall_where_crushed_layers_end_is_the_cpus() {
    let Some(ctx) = device().filter(|c| c.supports(Precision::F64)) else { return };
    compare("box with crushed layers", &ctx, &|| box_with_a_crushed_stack(1e-4), Precision::F64, 4);
}

/// A wind over a ridge with crushed layers: the flow past the thin cells at the folds, whose gradients are made of the values
/// on their faces, is the CPU's (`FvMesh::crushed`).
#[test]
fn a_wind_over_a_ridge_with_crushed_layers_is_the_cpus() {
    let Some(ctx) = device().filter(|c| c.supports(Precision::F64)) else { return };
    let stack = crushed::Stack { layer: Some(1e-4), lean: 0.5, bump: 0.0, pushed: 0.0 };
    compare("wind over a ridge", &ctx, &|| stack.in_the_wind(Model::KOmegaSst), Precision::F64, 12);
}

/// A device solver made from a case that has been iterated on the CPU (the turbulence fields, the wall state
/// and the viscosity of the faces come from the host's state, not from the initial one).
/// Turbulence that comes back in through an opening is like that of the cell it comes into, and the walls that the cells lean over
/// count by how well the other cells foretell them.
#[test]
fn a_draught_through_a_duct_of_leaning_cells_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let settings = Settings { nu: 1e-4, alpha_u: 0.6, alpha_p: 0.7, ..Default::default() };
    for p in precisions(&ctx) {
        for treatment in [WallTreatment::AllYPlus, WallTreatment::LowYPlus] {
            compare(&format!("draught, {treatment:?}"), &ctx, &|| draught_with(treatment, settings), p, 12);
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

/// The other way: iterations on the device, the state read back into the host's case, iterations on the CPU
/// from there against a CPU run of the same number of iterations.
#[test]
fn a_case_iterated_on_the_device_continues_on_the_cpu() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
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
        maxdiff(t.k().unwrap(), tr.k().unwrap()),
        maxdiff(&t.omega().unwrap(), &tr.omega().unwrap()),
        maxdiff(t.nut(), tr.nut()),
    ];
    println!("6 iterations on the device then 4 on the CPU against 10 on the CPU: u {:.1e} p {:.1e} k {:.1e} omega {:.1e} nut {:.1e}", d[0], d[1], d[2], d[3], d[4]);
    assert!(d.iter().all(|&x| x < 1e-8), "{d:?}");
}

#[test]
fn grids_of_workgroups_give_the_same_answers() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare_grid("flat plate with at most 2 workgroups per dispatch dimension", &ctx, &|| plate(24, 20, 30.0, WallTreatment::AllYPlus), p, 6, Some(2), |_, _| {});
    }
}

#[test]
fn the_backward_facing_step_iterates_like_the_cpu() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        compare("backward-facing step, all y+", &ctx, &|| backstep_small(WallTreatment::AllYPlus), p, 15);
    }
}

/// Iterate both solvers (their own linear solvers, at the default tolerances) until the residuals of the
/// CPU's fall below `tol` (at most `max_iter` iterations), the device for as many iterations; then compare
/// the converged states: velocity profile, pressure, k, ω, ν_t, and the skin friction along the wall.
fn steady(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn() -> Simple, p: Precision, max_iter: usize, tol: f64, want: f64) {
    let mut s = make();
    let mut g = gpu_for(ctx, &s, p);
    let mut n = 0;
    let mut rc = None;
    for it in 0..max_iter {
        let r = s.iterate();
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
    // skin friction: u_τ² along the wall faces
    let t = s.turbulence.as_ref().unwrap();
    let tg = g.turb.as_ref().unwrap();
    let ug = tg.wall_u_tau.download().unwrap();
    let cf_cpu: Vec<f64> = t.wall.u_tau.iter().map(|u| u * u).collect();
    let cf_gpu: Vec<f64> = tg.wall_faces().iter().map(|&b| ug[b] * ug[b]).collect();
    let dcf = maxdiff(&cf_gpu, &cf_cpu);
    let cf_mean = cf_cpu.iter().sum::<f64>() / cf_cpu.len() as f64;
    println!(
        "{name} {p:?}: {n} iterations, CPU residuals u {:.1e} p {:.1e} k {:.1e} omega {:.1e}, device {:.1e} {:.1e} {:.1e} {:.1e}; difference of the steady states: u {:.1e} p {:.1e} k {:.1e} omega {:.1e} nut {:.1e} skin friction (u_tau^2, mean {cf_mean:.3e}) {dcf:.1e}",
        rc.u[0], rc.p, rc.turbulence[0], rc.turbulence[1], rg.u[0], rg.p, rg.turbulence[0], rg.turbulence[1], d.u, d.p, d.k, d.omega, d.nut
    );
    assert!(d.u < want && d.p < want && d.k < want && d.omega < want && d.nut < want && dcf < want, "{name} {p:?}: the steady states differ: {:e} {:e} {:e} {:e} {:e} {:e}", d.u, d.p, d.k, d.omega, d.nut, dcf);
}

#[test]
fn the_steady_states_agree() {
    let Some(ctx) = device() else { return };
    for p in precisions(&ctx) {
        let want = if p == Precision::F64 { 1e-4 } else { 3e-3 };
        steady("flat plate 24x24, low y+", &ctx, &|| plate(24, 24, 1.0, WallTreatment::LowYPlus), p, 700, 1e-10, want);
    }
    if let Some(p) = precisions(&ctx).into_iter().find(|p| *p == Precision::F64) {
        steady("flat plate, wall functions, y+ 30", &ctx, &|| plate(24, 20, 30.0, WallTreatment::WallFunctions), p, 700, 1e-10, 1e-4);
    }
}

#[test]
fn the_models_and_options_the_device_does_not_have_are_refused_by_name() {
    // what it has: k-ω SST with each of the wall treatments (Spalart–Allmaras is in gpu_sa.rs, the realizable k-ε model in gpu_ke.rs)
    for treatment in [WallTreatment::LowYPlus, WallTreatment::AllYPlus, WallTreatment::WallFunctions] {
        let s = plate(12, 12, 1.0, treatment);
        assert!(s.gpu_blockers().is_empty(), "{treatment:?}: {:?}", s.gpu_blockers());
    }
    // what it has not
    let with_model = |model: Model| {
        let mut s = plate(12, 12, 1.0, WallTreatment::AllYPlus);
        s.enable_turbulence(model, WallTreatment::AllYPlus, tmr_freestream(), &[]).unwrap();
        s
    };
    let mut cases: Vec<(&str, Simple)> = vec![
        ("k-ε", with_model(Model::StandardKEpsilon { kato_launder: false })),
        ("k-ω", with_model(Model::KOmega)),
        ("γ", with_model(Model::KOmegaSstGamma)),
    ];
    cases.push(("curvature", {
        let mut s = plate(12, 12, 1.0, WallTreatment::AllYPlus);
        let n = s.m.n_cells();
        s.turbulence.as_mut().unwrap().curvature = turbulence::curvature::Curvature::new(Model::KOmegaSst, n, 1.0);
        s
    }));
    cases.push(("QCR", {
        let mut s = plate(12, 12, 1.0, WallTreatment::AllYPlus);
        s.turbulence.as_mut().unwrap().qcr = Some(turbulence::qcr::Qcr::new(Default::default()));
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
        assert!(!b.is_empty() && b.iter().any(|m| m.to_lowercase().contains(&what.to_lowercase())), "{what}: {b:?}");
        if let Some(ctx) = &ctx {
            let e = GpuSimple::new(ctx, &s, Precision::F32).err().unwrap_or_else(|| panic!("{what}: the device took the case"));
            println!("{what}: {e}");
            assert!(e.to_lowercase().contains(&what.to_lowercase()) && e.contains("CPU"), "{what}: {e}");
        }
    }
}
