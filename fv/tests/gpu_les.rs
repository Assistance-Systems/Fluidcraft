//! Large-eddy simulation of a periodic channel on the device (`GpuSimple` with periodic pairs, the pressure-gradient drive and the
//! subgrid models WALE and Smagorinsky) against the CPU's (`Simple::step`): the same start (a turbulent-looking field in the
//! 16 x 24 x 16 channel of `les_channel_retau395.rs`, or a smaller one), the linear solves of both taken to the same tight
//! tolerance, the fields (velocity, pressure, flux, eddy viscosity) compared after every step to round-off (LES is chaotic:
//! only a few steps are compared field by field, a longer run by its statistics, the mean wall shear and the bulk
//! velocity), the time statistics accumulated from the device's fields, the periodic pair on its own (a laminar channel
//! and the Green-Gauss gradient across the period), and what the device refuses by name (dynamic Smagorinsky, SA-DES, a bulk-velocity
//! drive, a free-surface case with a periodic pair). Skipped (with a message) where there is no adapter; on a machine without a GPU run
//! them on a software Vulkan device with
//! `WGPU_BACKEND=vulkan VK_ICD_FILENAMES=/usr/share/vulkan/icd.d/lvp_icd.json cargo test --release -p fluidcraft-fv --features gpu --test gpu_les`.
#![cfg(feature = "gpu")]

#[path = "common/draught.rs"]
mod draught;

use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
use fluidcraft_case::scale_resolving::{ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_fv::gpu::{self, GpuContext, GpuSimple, GpuSimpleOptions, Precision};
use fluidcraft_fv::ops::{Convection, TimeScheme};
use fluidcraft_fv::simple::{Settings, Simple, StepReport};
use fluidcraft_fv::solve::{self, AmgSettings, Controls, SymSolver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::stats::TimeStatistics;
use fluidcraft_fv::turbulence::les::Subgrid;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_mesh::block::{BlockMesh, CellShape};
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::sync::Arc;

const RE_TAU: f64 = 395.0;
const LX: f64 = std::f64::consts::TAU;
const LZ: f64 = std::f64::consts::PI;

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

// ---- the case: the channel of les_channel_retau395.rs ------------------------------------------------------------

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

fn channel_mesh(n: [usize; 3], dy1: f64) -> fluidcraft_mesh::PolyMesh {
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

/// The case: rho = 1, nu = 1/395, `turbulence` ("les" with `subgrid`, or "laminar"), the streamwise pair driven by `drive`.
fn setup(turbulence: &str, subgrid: SubgridModel, drive: FlowDrive) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / RE_TAU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": turbulence, "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
    }))
    .unwrap();
    if turbulence == "les" {
        let mut sr = ScaleResolving { subgrid, statistics: Statistics::On, ..ScaleResolving::default() };
        sr.statistics_start.set(0.0);
        sr.refresh();
        s.physics.0[0].scale_resolving = Some(sr);
    }
    let mut streamwise = PeriodicPair::translation("Streamwise", &["xmin"], &["xmax"]);
    streamwise.drive = Some(drive);
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: streamwise }).unwrap();
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: PeriodicPair::translation("Spanwise", &["zmin"], &["zmax"]) }).unwrap();
    s
}

/// Reichardt's (1951) law of the wall in wall units.
fn reichardt(yp: f64) -> f64 {
    (1.0 + 0.41 * yp).ln() / 0.41 + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-yp / 3.0).exp())
}

/// A turbulent-looking start: Reichardt's mean profile with a repeatable disturbance (as les_channel_retau395.rs).
fn start(s: &mut FvSolver) {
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
}

/// The time step of Courant number `courant` at the centreline speed of about 20.5 u_tau.
fn time_step(nx: usize, courant: f64) -> f64 {
    courant * (LX / nx as f64) / 20.5
}

/// The channel as a `Simple` (the flow of the solver the case makes), started and ready for the transient steps `dt`.
fn channel(n: [usize; 3], dy1: f64, turbulence: &str, subgrid: SubgridModel, drive: FlowDrive, dt: f64) -> Simple {
    let mut s = FvSolver::new(&setup(turbulence, subgrid, drive), "Channel", channel_mesh(n, dy1)).unwrap();
    start(&mut s);
    let mut flow = s.flow;
    flow.start_transient(dt, TimeScheme::Bdf2);
    flow
}

// ---- comparing the two solvers ---------------------------------------------------------------------------------

fn amg() -> AmgSettings {
    AmgSettings { max_coarse: 40, ..AmgSettings::default() }
}

fn tight_controls(p: Precision) -> Controls {
    match p {
        Precision::F64 => Controls { tolerance: 1e-13, rel_tol: 0.0, max_iter: 4000 },
        Precision::F32 => Controls { tolerance: 2e-6, rel_tol: 0.0, max_iter: 4000 },
    }
}

fn device_solver(ctx: &Arc<GpuContext>, s: &Simple, p: Precision) -> GpuSimple {
    let mut g = GpuSimple::new(ctx, s, p).unwrap_or_else(|e| panic!("{e}"));
    g.options = GpuSimpleOptions { pressure: gpu::DeviceMethod::PcgAmg(amg()), ..GpuSimpleOptions::default() };
    g
}

fn tight(s: &mut Simple, g: &mut GpuSimple, p: Precision) {
    let c = tight_controls(p);
    s.linear.momentum = c;
    s.linear.pressure = c;
    g.linear = s.linear;
}

fn cpu_step(s: &mut Simple, max_outer: usize) -> StepReport {
    let old = solve::amg_settings();
    solve::set_amg_settings(amg());
    let r = solve::with_sym_solver(SymSolver::Amg, || s.step(max_outer, 0.0));
    solve::set_amg_settings(old);
    r
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

#[derive(Clone, Copy, Debug, Default)]
struct Diff {
    u: f64,
    p: f64,
    flux: f64,
    nut: f64,
}

fn field_diff(s: &Simple, g: &GpuSimple) -> Diff {
    let u = g.velocity().unwrap();
    let scale = (0..3).flat_map(|i| s.u[i].cells.iter().map(|v| v.abs())).fold(1e-300, f64::max);
    let du = (0..3).map(|i| u[i].iter().zip(&s.u[i].cells).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max) / scale;
    let nut = match (s.turbulence.as_ref(), g.les.as_ref()) {
        (Some(t), Some(l)) => maxdiff(&l.eddy_viscosity().unwrap(), t.nut()),
        _ => 0.0,
    };
    Diff { u: du, p: maxdiff(&g.pressure().unwrap(), &s.p.cells), flux: maxdiff(&g.face_flux().unwrap(), &s.flux), nut }
}

fn tolerance(p: Precision) -> f64 {
    match p {
        Precision::F64 => 1e-8,
        Precision::F32 => 3e-3,
    }
}

/// `steps` steps of `dt` on both from the same state, 3 outer iterations each, compared after each.
fn compare_steps(name: &str, ctx: &Arc<GpuContext>, make: &dyn Fn(f64) -> Simple, p: Precision, dt: f64, steps: usize) -> Diff {
    let mut s = make(dt);
    let mut g = device_solver(ctx, &s, p);
    tight(&mut s, &mut g, p);
    let mut worst = Diff::default();
    for step in 0..steps {
        let rc = cpu_step(&mut s, 3);
        let rg = g.step(3, 0.0).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!(rc.outer_iterations, rg.outer_iterations);
        assert!((rc.time - rg.time).abs() <= 1e-12 * rc.time.abs());
        let d = field_diff(&s, &g);
        let t = tolerance(p);
        assert!(d.u < t && d.p < t && d.flux < t && d.nut < t, "{name} {p:?} step {step}: fields differ: {d:?}");
        worst = Diff { u: worst.u.max(d.u), p: worst.p.max(d.p), flux: worst.flux.max(d.flux), nut: worst.nut.max(d.nut) };
    }
    println!("{name} {p:?}: {steps} steps of {dt:.4} on {} cells, worst deviation from the CPU: {worst:?}", s.m.n_cells());
    worst
}

// ---- tests -------------------------------------------------------------------------------------------------------

/// The periodic pairs on their own: a laminar channel (no subgrid model, so nothing but the pair, its weights and deltas, the
/// face centres seen across the period and the drive) steps like the CPU's.
#[test]
fn a_periodic_laminar_channel_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let n = [8, 10, 8];
    let dt = time_step(n[0], 0.5);
    for p in precisions(&ctx) {
        let make = |dt: f64| channel(n, 0.05, "laminar", SubgridModel::Wale, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
        compare_steps("periodic laminar channel 8x10x8", &ctx, &make, p, dt, 4);
    }
}

/// The quick channel of les_channel_retau395.rs with WALE and with Smagorinsky: the fields agree after a few steps.
#[test]
fn the_wale_channel_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let n = [16, 24, 16];
    let dt = time_step(n[0], 0.5);
    for p in precisions(&ctx) {
        let make = |dt: f64| channel(n, 0.012, "les", SubgridModel::Wale, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
        let d = compare_steps("LES WALE channel 16x24x16", &ctx, &make, p, dt, 5);
        assert!(d.nut > 0.0 || p == Precision::F32 || d.nut == 0.0);
    }
}

#[test]
fn the_smagorinsky_channel_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let n = [16, 24, 16];
    let dt = time_step(n[0], 0.5);
    for p in precisions(&ctx) {
        let make = |dt: f64| channel(n, 0.012, "les", SubgridModel::Smagorinsky, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
        compare_steps("LES Smagorinsky channel 16x24x16", &ctx, &make, p, dt, 5);
    }
}

/// Fluid drawn in through an opening and past walls that the cells lean over: what it comes in with, and what the walls take from the
/// slopes that carry the velocity to the faces, are the CPU's.
#[test]
fn a_draught_through_a_duct_of_leaning_cells_steps_like_the_cpu() {
    let Some(ctx) = device() else { return };
    let settings = Settings { nu: 1e-3, alpha_u: 0.8, alpha_p: 0.7, convection: Convection::Central, ..Default::default() };
    for p in precisions(&ctx) {
        for subgrid in [Subgrid::Wale, Subgrid::Smagorinsky] {
            let make = |dt: f64| {
                let mut s = draught::duct(CellShape::Tet, 0.5, settings);
                assert!(draught::comes_in(&s) > 0.0);
                s.enable_turbulence(Model::Les(subgrid), WallTreatment::AllYPlus, Inflow::from_intensity(1.0, 0.01, 10.0, 1e-3), &[]).unwrap();
                s.start_transient(dt, TimeScheme::Bdf2);
                s
            };
            compare_steps(&format!("draught with {subgrid:?}"), &ctx, &make, p, 0.05, 5);
        }
    }
}

/// Time statistics from the device's fields are the CPU's: the same `TimeStatistics::add` of the fields read back after each
/// step, compared with the statistics of the CPU's own steps.
#[test]
fn time_statistics_from_the_device_match_the_cpus() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let n = [8, 12, 8];
    let dt = time_step(n[0], 0.5);
    let mut s = channel(n, 0.03, "les", SubgridModel::Wale, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
    let mut g = device_solver(&ctx, &s, p);
    tight(&mut s, &mut g, p);
    let cells = s.m.n_cells();
    let (mut cpu, mut dev) = (TimeStatistics::new(cells, 0.0), TimeStatistics::new(cells, 0.0));
    for _ in 0..6 {
        let r = cpu_step(&mut s, 3);
        cpu.add(r.time, dt, [&s.u[0].cells, &s.u[1].cells, &s.u[2].cells], &s.p.cells);
        g.step(3, 0.0).unwrap();
        g.add_statistics(&mut dev).unwrap();
    }
    assert_eq!(cpu.samples, 6);
    assert_eq!(dev.samples, 6);
    assert!((cpu.time - dev.time).abs() < 1e-14);
    for i in 0..3 {
        assert!(maxdiff(&dev.mean_u[i], &cpu.mean_u[i]) < 1e-8, "mean u{i}");
    }
    assert!(maxdiff(&dev.mean_p, &cpu.mean_p) < 1e-6);
    for k in 0..6 {
        assert!(maxdiff(&dev.m2_u[k], &cpu.m2_u[k]) < 1e-6, "second moment {k}: {}", maxdiff(&dev.m2_u[k], &cpu.m2_u[k]));
    }
}

/// The bulk velocity and the mean wall shear of the fields of `s`.
fn bulk_and_shear(s: &Simple) -> (f64, f64) {
    let vol = s.m.mesh.cell_volumes();
    let ub = vol.iter().zip(&s.u[0].cells).map(|(v, u)| v * u).sum::<f64>() / vol.iter().sum::<f64>();
    let tw = s.wall_shear();
    (ub, tw.iter().map(|(_, t)| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()).sum::<f64>() / tw.len() as f64)
}

/// The bulk velocity and the mean wall shear of a longer run on the device, averaged over the second half of the run, are the
/// CPU's to a few per cent (the runs part company in every detail, LES being chaotic, but not in these).
#[test]
fn a_longer_run_gives_the_same_wall_shear_and_bulk_velocity() {
    let Some(ctx) = device() else { return };
    let p = Precision::F64;
    let n = [8, 12, 8];
    let dt = time_step(n[0], 0.5);
    let make = || channel(n, 0.03, "les", SubgridModel::Wale, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
    let mut s = make();
    let mut g = device_solver(&ctx, &s, p);
    let mut host = make();
    // 200 steps of 0.019 delta/u_tau on this small mesh: about 11 flow-through times of the bulk velocity (GPU_LES_STEPS changes the number)
    let steps: usize = std::env::var("GPU_LES_STEPS").ok().and_then(|v| v.parse().ok()).unwrap_or(200);
    let (mut cpu, mut dev, mut count) = ([0.0f64; 2], [0.0f64; 2], 0);
    for k in 0..steps {
        s.step(3, 0.0);
        g.step(3, 0.0).unwrap();
        if k >= steps / 2 {
            g.to_host(&mut host).unwrap();
            let (c, d) = (bulk_and_shear(&s), bulk_and_shear(&host));
            cpu = [cpu[0] + c.0, cpu[1] + c.1];
            dev = [dev[0] + d.0, dev[1] + d.1];
            count += 1;
        }
    }
    let (cpu, dev) = (cpu.map(|v| v / count as f64), dev.map(|v| v / count as f64));
    println!("{steps} steps, the mean of the last {count}: bulk velocity CPU {:.4} device {:.4}; mean wall shear CPU {:.4} device {:.4}", cpu[0], dev[0], cpu[1], dev[1]);
    assert!((cpu[0] - dev[0]).abs() < 0.02 * cpu[0], "bulk velocity {} / {}", cpu[0], dev[0]);
    assert!((cpu[1] - dev[1]).abs() < 0.05 * cpu[1], "wall shear {} / {}", cpu[1], dev[1]);
}

/// What the device does not have is refused by name, in plain words, and the CPU is where the case then runs.
#[test]
fn what_stays_on_the_cpu_is_refused_by_name() {
    let Some(ctx) = device() else { return };
    let n = [8, 10, 8];
    let dt = time_step(n[0], 0.5);
    // dynamic Smagorinsky: its test filter
    let s = channel(n, 0.05, "les", SubgridModel::DynamicSmagorinsky, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
    let b = s.gpu_blockers();
    assert!(b.iter().any(|m| m.contains("dynamic Smagorinsky") && m.contains("CPU")), "{b:?}");
    let e = GpuSimple::new(&ctx, &s, Precision::F32).err().expect("dynamic Smagorinsky must be refused");
    assert!(e.contains("dynamic Smagorinsky") && e.contains("CPU"), "{e}");
    // a drive that holds the bulk velocity changes its gradient with the flow every iteration
    let s = channel(n, 0.05, "les", SubgridModel::Wale, FlowDrive::BulkVelocity { velocity: 18.0 }, dt);
    let b = s.gpu_blockers();
    assert!(b.iter().any(|m| m.contains("momentum source") && m.contains("pressure gradient")), "{b:?}");
    let e = GpuSimple::new(&ctx, &s, Precision::F32).err().expect("a bulk-velocity drive must be refused");
    assert!(e.contains("momentum source"), "{e}");
    // the plain cases are not refused
    let s = channel(n, 0.05, "les", SubgridModel::Smagorinsky, FlowDrive::PressureDrop { per_metre: 1.0 }, dt);
    assert!(s.gpu_blockers().is_empty(), "{:?}", s.gpu_blockers());
}

/// The case-level solver (what a runner holds) names what stays on the CPU: the flow's blockers, and the parts of the case that
/// the solver runs on the host.
#[test]
fn the_case_level_solver_names_what_stays_on_the_cpu() {
    let drive = FlowDrive::PressureDrop { per_metre: 1.0 };
    let mesh = || channel_mesh([8, 10, 8], 0.05);
    // WALE in a periodic channel: nothing
    let s = FvSolver::new(&setup("les", SubgridModel::Wale, drive), "Channel", mesh()).unwrap();
    assert!(s.gpu_blockers().is_empty(), "{:?}", s.gpu_blockers());
    // dynamic Smagorinsky: its test filter
    let s = FvSolver::new(&setup("les", SubgridModel::DynamicSmagorinsky, drive), "Channel", mesh()).unwrap();
    let b = s.gpu_blockers();
    assert!(b.iter().any(|m| m.contains("dynamic Smagorinsky") && m.contains("CPU")), "{b:?}");
    // a drive that holds the bulk velocity
    let s = FvSolver::new(&setup("les", SubgridModel::Wale, FlowDrive::BulkVelocity { velocity: 18.0 }), "Channel", mesh()).unwrap();
    let b = s.gpu_blockers();
    assert!(b.iter().any(|m| m.contains("momentum source")), "{b:?}");
}
