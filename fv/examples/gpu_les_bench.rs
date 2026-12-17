//! Benchmark: time steps of the wall-resolved large-eddy simulation of a periodic channel at Re_tau = 395 (the case of
//! `tests/les_channel_retau395.rs`: 2 pi x 2 x pi in x, y, z, periodic in x and z, walls at y = 0 and 2, driven by the mean
//! pressure gradient, the WALE or Smagorinsky subgrid model, BDF2 in time and the low-dissipation bounded central convection of
//! momentum) on the GPU and, for a few steps, on the CPU.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench
//! ```
//!
//! The default is the coarse grid of the validation case, 48 x 64 x 48 cells (147 456), whose first cell centre is at y+ = 0.8, at a
//! Courant number of 0.5 (the time step is the full run's). Options: `--n NX NY NZ` (the cells; the first cell of the wall-clustered
//! y spacing is 1.6/395 tall as in the validation case, whatever the mesh), `--subgrid wale|smagorinsky` (WALE), `--steps N`
//! (the device steps timed, 10; the first step is made before them to make the pipelines and the AMG hierarchy and is timed
//! on its own), `--outer M` (outer iterations per step, 3: the full run's), `--courant C` (0.5), `--cpu-steps K` (the steps
//! the CPU makes for its row and the comparison with the device after the same K steps, 2; 0: no CPU row), `--no-f32`,
//! `--no-f64`, `--stats N` (the cost of N samples of the time statistics: the device's velocity and pressure are read back
//! and added on the host, `GpuSimple::add_statistics`; 3), `--run T [--report R]` (after the timed steps go on with the 64-bit
//! device (the 32-bit one without) to the time T in delta/u_tau and print the bulk velocity and the mean wall shear every R
//! steps (200): the quick tier of the validation case on the device, or with T = 50 its full run with the statistics of
//! `--stats-every K` steps, 0: none; the profiles themselves come from `les_channel_retau395.rs --ignored` on the CPU).
//!
//! Output: the device, then one row for the CPU (milliseconds per step), and one for each precision of the GPU: the set-up, the
//! first step's time, the mean (minimum, maximum) of the timed steps, per outer iteration and in cell-steps per second, the
//! difference of the fields (U, p, nu_t) from the CPU's after the same K steps, the phases of one profiled step (each phase
//! waited for) and the host's cost of a step (submissions, read-backs, compute passes, dispatches, buffer writes). The runs
//! part company in detail after a few steps (LES is chaotic), so the difference is only meant for the first steps. On a software
//! device (lavapipe) the times mean nothing: the point there is that the answers agree.

use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
use fluidcraft_case::scale_resolving::{ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_fv::gpu::{self, GpuSimple, Precision};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::Simple;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::stats::TimeStatistics;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::time::Instant;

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

fn setup(subgrid: SubgridModel) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / RE_TAU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "les", "gravity": null,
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

/// The channel as a `Simple`: Reichardt's mean profile with a repeatable disturbance (as the validation case's start), ready for
/// the transient steps `dt` (BDF2).
fn make(n: [usize; 3], subgrid: SubgridModel, dt: f64) -> Simple {
    let mut s = FvSolver::new(&setup(subgrid), "Channel", channel_mesh(n, 1.6 / RE_TAU)).unwrap_or_else(|e| panic!("{e}"));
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

/// The bulk velocity and the mean wall shear (in u_tau^2) of the fields of `s`.
fn bulk_and_shear(s: &Simple) -> (f64, f64) {
    let vol = s.m.mesh.cell_volumes();
    let ub = vol.iter().zip(&s.u[0].cells).map(|(v, u)| v * u).sum::<f64>() / vol.iter().sum::<f64>();
    let tw = s.wall_shear();
    (ub, tw.iter().map(|(_, t)| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()).sum::<f64>() / tw.len().max(1) as f64)
}

fn maxdiff(a: &[f64], b: &[f64]) -> f64 {
    let scale = b.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / scale
}

struct Options {
    n: [usize; 3],
    subgrid: SubgridModel,
    steps: usize,
    outer: usize,
    courant: f64,
    cpu_steps: usize,
    f32: bool,
    f64: bool,
    stats: usize,
    run: Option<f64>,
    report: usize,
    stats_every: usize,
}

fn parse() -> Options {
    let mut o = Options {
        n: [48, 64, 48],
        subgrid: SubgridModel::Wale,
        steps: 10,
        outer: 3,
        courant: 0.5,
        cpu_steps: 2,
        f32: true,
        f64: true,
        stats: 3,
        run: None,
        report: 200,
        stats_every: 0,
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    let num = |i: usize| -> f64 { args.get(i).and_then(|v| v.parse().ok()).unwrap_or_else(|| panic!("{} wants a number", args[i - 1])) };
    while i < args.len() {
        match args[i].as_str() {
            "--n" => {
                o.n = [num(i + 1) as usize, num(i + 2) as usize, num(i + 3) as usize];
                i += 3;
            }
            "--subgrid" => {
                o.subgrid = match args.get(i + 1).map(|s| s.as_str()) {
                    Some("wale") => SubgridModel::Wale,
                    Some("smagorinsky") => SubgridModel::Smagorinsky,
                    other => panic!("--subgrid wants wale or smagorinsky (the dynamic Smagorinsky model stays on the CPU), not {other:?}"),
                };
                i += 1;
            }
            "--steps" => {
                o.steps = num(i + 1) as usize;
                i += 1;
            }
            "--outer" => {
                o.outer = num(i + 1) as usize;
                i += 1;
            }
            "--courant" => {
                o.courant = num(i + 1);
                i += 1;
            }
            "--cpu-steps" => {
                o.cpu_steps = num(i + 1) as usize;
                i += 1;
            }
            "--stats" => {
                o.stats = num(i + 1) as usize;
                i += 1;
            }
            "--run" => {
                o.run = Some(num(i + 1));
                i += 1;
            }
            "--report" => {
                o.report = (num(i + 1) as usize).max(1);
                i += 1;
            }
            "--stats-every" => {
                o.stats_every = num(i + 1) as usize;
                i += 1;
            }
            "--no-f32" => o.f32 = false,
            "--no-f64" => o.f64 = false,
            other => panic!("unknown option {other} (see the head of examples/gpu_les_bench.rs)"),
        }
        i += 1;
    }
    o
}

fn main() {
    let o = parse();
    let ctx = match gpu::context() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("no GPU adapter: {e}");
            return;
        }
    };
    let dt = o.courant * (LX / o.n[0] as f64) / 20.5;
    let cells = o.n[0] * o.n[1] * o.n[2];
    println!("device: {} (f64 {}); CPU threads {}", ctx.adapter_name, ctx.f64, rayon::current_num_threads());
    println!(
        "LES channel at Re_tau 395, {:?}, {}x{}x{} = {cells} cells, dt {dt:.5} (Courant {}), {} outer iterations per step, BDF2",
        o.subgrid, o.n[0], o.n[1], o.n[2], o.courant, o.outer
    );

    // the CPU: a few steps, and the state to compare the device's with
    let mut reference = None;
    if o.cpu_steps > 0 {
        let mut s = make(o.n, o.subgrid, dt);
        let mut times = Vec::new();
        for _ in 0..o.cpu_steps {
            let t = Instant::now();
            s.step(o.outer, 0.0);
            times.push(t.elapsed().as_secs_f64());
        }
        let mean = times.iter().sum::<f64>() / times.len() as f64;
        println!(
            "{:<10} step {:>10.1} ms ({:.1} ms per outer iteration, {:.2e} cell-steps per second); first step {:.1} ms",
            "CPU",
            mean * 1e3,
            mean * 1e3 / o.outer as f64,
            cells as f64 / mean,
            times[0] * 1e3
        );
        let nut = s.turbulence.as_ref().map(|t| t.nut().to_vec()).unwrap_or_default();
        reference = Some((s.u.clone().map(|f| f.cells), s.p.cells.clone(), nut));
    }

    let mut precisions = Vec::new();
    if o.f64 && ctx.f64 {
        precisions.push(Precision::F64);
    } else if o.f64 {
        println!("no SHADER_F64 on this device: no 64-bit row");
    }
    if o.f32 {
        precisions.push(Precision::F32);
    }
    let mut last_device: Option<(Precision, GpuSimple)> = None;
    for p in precisions {
        let name = format!("GPU {p:?}");
        let flow = make(o.n, o.subgrid, dt);
        let t = Instant::now();
        let mut g = match GpuSimple::new(&ctx, &flow, p) {
            Ok(g) => g,
            Err(e) => {
                println!("{name}: the device does not take the case: {e}");
                continue;
            }
        };
        let setup = t.elapsed().as_secs_f64();
        let mut times = Vec::new();
        // the first steps (the CPU's number of them): the pipelines and the hierarchy are made in the first
        let first_steps = o.cpu_steps.max(1);
        for _ in 0..first_steps {
            let t = Instant::now();
            g.step(o.outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
            times.push(t.elapsed().as_secs_f64());
        }
        let diff = reference.as_ref().filter(|_| o.cpu_steps > 0).map(|(u, pr, nut)| {
            let uu = g.velocity().unwrap();
            let du = (0..3).map(|i| maxdiff(&uu[i], &u[i])).fold(0.0, f64::max);
            let dn = g.les.as_ref().map(|l| maxdiff(&l.eddy_viscosity().unwrap(), nut)).unwrap_or(0.0);
            format!("after {first_steps} steps the fields differ from the CPU's by u {du:.1e}, p {:.1e}, nu_t {dn:.1e}", maxdiff(&g.pressure().unwrap(), pr))
        });
        let first = times[0];
        let mut timed = Vec::new();
        let mut host = gpu::GpuStats::default();
        for _ in 0..o.steps {
            let before = gpu::stats();
            let t = Instant::now();
            g.step(o.outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
            timed.push(t.elapsed().as_secs_f64());
            let d = gpu::stats().since(before);
            host = gpu::GpuStats {
                submits: host.submits + d.submits,
                readbacks: host.readbacks + d.readbacks,
                passes: host.passes + d.passes,
                dispatches: host.dispatches + d.dispatches,
                writes: host.writes + d.writes,
            };
        }
        if !timed.is_empty() {
            let mean = timed.iter().sum::<f64>() / timed.len() as f64;
            let (lo, hi) = (timed.iter().cloned().fold(f64::INFINITY, f64::min), timed.iter().cloned().fold(0.0, f64::max));
            println!(
                "{name:<10} step {:>10.1} ms (min {:.1}, max {:.1}; {:.1} ms per outer iteration, {:.2e} cell-steps per second); set-up {setup:.2} s, first step {:.1} ms",
                mean * 1e3,
                lo * 1e3,
                hi * 1e3,
                mean * 1e3 / o.outer as f64,
                cells as f64 / mean,
                first * 1e3
            );
            let per = |v: u64| v as f64 / o.steps.max(1) as f64;
            println!(
                "           host per step: {:.1} submits, {:.1} read-backs, {:.1} compute passes, {:.0} dispatches, {:.1} buffer writes",
                per(host.submits),
                per(host.readbacks),
                per(host.passes),
                per(host.dispatches),
                per(host.writes)
            );
        }
        if let Some(d) = diff {
            println!("           {d}");
        }
        // the phases of one profiled step (the last outer iteration's)
        g.profile = true;
        g.step(o.outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
        let ph = g.phase_times();
        g.profile = false;
        let info = g.last_iteration();
        println!(
            "           last outer iteration, phases in ms: momentum matrices {:.2}, momentum solves {:.2}, HbyA {:.2}, pressure matrices {:.2}, pressure solves {:.2}, correction {:.2}, subgrid model {:.2}; linear iterations momentum {:?}, pressure {:?}",
            ph.momentum_assembly * 1e3,
            ph.momentum_solve * 1e3,
            ph.coefficients * 1e3,
            ph.pressure_assembly * 1e3,
            ph.pressure_solve * 1e3,
            ph.correction * 1e3,
            ph.turbulence * 1e3,
            info.momentum_iterations,
            &info.pressure_iterations[..info.pressure_solves]
        );
        // the time statistics: the fields are read back and added on the host
        if o.stats > 0 {
            let mut st = TimeStatistics::new(cells, 0.0);
            let t = Instant::now();
            for _ in 0..o.stats {
                g.add_statistics(&mut st).unwrap_or_else(|e| panic!("{e}"));
            }
            let per = t.elapsed().as_secs_f64() / o.stats as f64;
            let step = if timed.is_empty() { first } else { timed.iter().sum::<f64>() / timed.len() as f64 };
            println!("           one sample of the time statistics (read back, add on the host): {:.1} ms, {:.0} % of a step", per * 1e3, 100.0 * per / step);
        }
        // the run below goes on with the first device that took the case: the 64-bit one when there is one
        if last_device.is_none() {
            last_device = Some((p, g));
        }
    }

    // go on with the device to a time, as the quick tier of the validation case does on the CPU
    if let (Some(t_end), Some((p, mut g))) = (o.run, last_device) {
        let mut host = make(o.n, o.subgrid, dt);
        let mut st = TimeStatistics::new(cells, 0.0);
        let started = Instant::now();
        let mut steps = 0usize;
        println!("running the {p:?} device to t = {t_end} delta/u_tau (statistics every {} steps)", o.stats_every);
        loop {
            let r = g.step(o.outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
            steps += 1;
            if o.stats_every > 0 && steps.is_multiple_of(o.stats_every) {
                g.add_statistics(&mut st).unwrap_or_else(|e| panic!("{e}"));
            }
            if steps.is_multiple_of(o.report) || r.time >= t_end {
                g.to_host(&mut host).unwrap_or_else(|e| panic!("{e}"));
                let (ub, tau) = bulk_and_shear(&host);
                println!(
                    "t = {:.2}, {steps} steps, {:.0} s: bulk velocity {ub:.3}, mean wall shear {tau:.3} (u_tau^2 = 1 when the flow has settled)",
                    r.time,
                    started.elapsed().as_secs_f64()
                );
            }
            if r.time >= t_end {
                break;
            }
        }
        if o.stats_every > 0 {
            println!("{} samples of the statistics over {:.2} delta/u_tau", st.samples, st.time * o.stats_every as f64);
        }
    }
}
