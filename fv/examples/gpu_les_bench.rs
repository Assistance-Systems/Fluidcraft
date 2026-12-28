//! Benchmark: time steps of the wall-resolved large-eddy simulation of a periodic channel at Re_tau = 395 (the case of
//! `tests/les_channel_retau395.rs`: 2 pi x 2 x pi in x, y, z, periodic in x and z, walls at y = 0 and 2, driven by the mean
//! pressure gradient, the WALE or Smagorinsky subgrid model, BDF2 in time and the central convection of
//! momentum) on the GPU and, for a few steps, on the CPU.
//!
//! ```text
//! WGPU_BACKEND=vulkan cargo run --release -p fluidcraft-fv --features gpu --example gpu_les_bench
//! ```
//!
//! The default is the coarse grid of the validation case, 48 x 64 x 48 cells (147 456), whose first cell centre is at y+ = 0.8, at a
//! Courant number of 0.5 (the time step is the full run's). Options: `--n NX NY NZ` (the cells; the first cell of the wall-clustered
//! y spacing is 1.6/395 tall as in the validation case, whatever the mesh), `--subgrid wale|smagorinsky` (WALE), `--des sst-des|sst-ddes|sst-iddes|sa-des|sa-ddes|sa-iddes`
//! (the same channel with a DES in place of the LES: its RANS model and variant, and the hybrid convection scheme a DES selects; the
//! Spalart-Allmaras ones are not on the device, run them with `--cpu-run`), `--steps N`
//! (the device steps timed, 10; the first step is made before them to make the pipelines and the AMG hierarchy and is timed
//! on its own), `--outer M` (outer iterations per step, 3: the full run's), `--courant C` (0.5), `--cpu-steps K` (the steps
//! the CPU makes for its row and the comparison with the device after the same K steps, 2; 0: no CPU row), `--no-f32`,
//! `--no-f64`, `--scheme bounded|central|linear-upwind|limited-linear` (the momentum convection; the LES model selects
//! central), `--constant C` (the subgrid constant, above 0, instead of the model's own: 1e-6 leaves the scheme alone, since the model cannot be switched off), `--intensity I` and `--ratio R` (the turbulence the RANS model of a DES starts from, 0.05 and 10: with a low ratio the model starts in its LES mode where the grid allows), `--amp A` and `--u0 S` (scale the start's disturbance
//! and mean profile; 1 and 1 are the validation case's), `--stats-from T` (the statistics of `--stats-every` start at T) and
//! `--profile` (print the profiles of the statistics and their error against the DNS rows of `reference.csv` at the end of `--run`; a detached-eddy
//! run on the device prints too, layer by layer, where the model is in its LES mode in the state at the end),
//! `--cpu-run T` (the same run, `--report` and statistics, with the CPU solver instead of a device: for a machine without a real card; add
//! `--no-f64 --no-f32 --cpu-steps 0` to skip the device rows), `--stats N` (the cost of N samples of the time statistics: the device's velocity and pressure are read back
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
use fluidcraft_case::scale_resolving::{DesBase, DesVariant, ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_fv::gpu::{self, GpuSimple, Precision};
use fluidcraft_fv::ops::{Convection, TimeScheme};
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

fn setup(o: &Options) -> Setup {
    let turbulence = if o.des.is_some() { "des" } else { "les" };
    let mut case = json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / RE_TAU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": turbulence, "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
    });
    if o.des.is_some() {
        // the RANS model of a DES starts from a turbulence of its own (by default 5 % of the speed of the start, a viscosity ratio of 10: an eddy
        // viscosity of 0.025 = 10 nu, the order of a RANS channel's), else it starts from none and grows it from the shear (`--intensity`, `--ratio`)
        case["physics"][0]["initial_turbulence"] = json!({"intensity": o.intensity, "viscosity_ratio": o.ratio});
    }
    let mut s: Setup = serde_json::from_value(case).unwrap();
    let mut sr = ScaleResolving { subgrid: o.subgrid, statistics: Statistics::On, ..ScaleResolving::default() };
    if let Some((base, variant)) = o.des {
        sr.des_base = base;
        sr.des = variant;
    }
    sr.statistics_start.set(0.0);
    if let Some(c) = o.constant {
        sr.constant.set(c);
    }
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

/// The channel as a `Simple`: Reichardt's mean profile (scaled by `--u0`) with a repeatable disturbance (scaled by `--amp`; as the
/// validation case's start with both 1), ready for the transient steps `dt` (BDF2).
fn make(o: &Options, dt: f64) -> Simple {
    let mut s = FvSolver::new(&setup(o), "Channel", channel_mesh(o.n, 1.6 / RE_TAU)).unwrap_or_else(|e| panic!("{e}"));
    let cc = s.flow.m.mesh.cell_centres().to_vec();
    for (c, x) in cc.iter().enumerate() {
        let d = x[1].min(2.0 - x[1]);
        s.flow.u[0].cells[c] = o.u0 * reichardt(d * RE_TAU);
        let (a, b) = (2.0 * x[0], 4.0 * x[2]);
        let w = o.amp * (d * RE_TAU / 30.0).min(1.0) * (1.0 - d).max(0.0);
        s.flow.u[1].cells[c] = 0.5 * w * (a.sin() * b.cos());
        s.flow.u[2].cells[c] = 0.5 * w * (a.cos() * b.sin());
        s.flow.u[0].cells[c] += 1.5 * w * (a.cos() * b.cos());
    }
    let mut flow = s.flow;
    if let Some(scheme) = o.scheme {
        flow.settings.convection = scheme;
    }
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
    /// a DES (its RANS model and variant) instead of an LES: the same channel, the model's hybrid convection scheme
    des: Option<(DesBase, DesVariant)>,
    steps: usize,
    outer: usize,
    courant: f64,
    cpu_steps: usize,
    f32: bool,
    f64: bool,
    stats: usize,
    run: Option<f64>,
    /// go on with the CPU solver (not a device) to this time in delta/u_tau, with the same reports and statistics as `--run`
    cpu_run: Option<f64>,
    report: usize,
    stats_every: usize,
    /// the momentum convection scheme instead of the one the LES model selects (central)
    scheme: Option<Convection>,
    /// the subgrid model's constant instead of the model's published value (above 0; 0 would keep the model's own constant, it does not switch the model off)
    constant: Option<f64>,
    /// scale of the disturbance of the start (1: the validation case's)
    amp: f64,
    /// scale of the mean profile of the start (1: Reichardt's law)
    u0: f64,
    /// the turbulence the RANS model of a DES starts from: intensity (of the speed of the case's start, 1 m/s) and viscosity ratio
    intensity: f64,
    ratio: f64,
    /// the statistics of `--stats-every` start at this time in delta/u_tau
    stats_from: f64,
    /// print the profiles of the statistics at the end of `--run`
    profile: bool,
}

fn parse() -> Options {
    let mut o = Options {
        n: [48, 64, 48],
        subgrid: SubgridModel::Wale,
        des: None,
        steps: 10,
        outer: 3,
        courant: 0.5,
        cpu_steps: 2,
        f32: true,
        f64: true,
        stats: 3,
        run: None,
        cpu_run: None,
        report: 200,
        stats_every: 0,
        scheme: None,
        constant: None,
        amp: 1.0,
        u0: 1.0,
        intensity: 0.05,
        ratio: 10.0,
        stats_from: 0.0,
        profile: false,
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
            "--des" => {
                o.des = Some(match args.get(i + 1).map(|s| s.as_str()) {
                    Some("sst-des") => (DesBase::KOmegaSst, DesVariant::Des),
                    Some("sst-ddes") => (DesBase::KOmegaSst, DesVariant::Ddes),
                    Some("sst-iddes") => (DesBase::KOmegaSst, DesVariant::Iddes),
                    Some("sa-des") => (DesBase::SpalartAllmaras, DesVariant::Des),
                    Some("sa-ddes") => (DesBase::SpalartAllmaras, DesVariant::Ddes),
                    Some("sa-iddes") => (DesBase::SpalartAllmaras, DesVariant::Iddes),
                    other => panic!(
                        "--des wants sst-des, sst-ddes, sst-iddes, sa-des, sa-ddes or sa-iddes (the Spalart-Allmaras ones stay on the CPU: use --cpu-run T --no-f64 --no-f32 --cpu-steps 0), not {other:?}"
                    ),
                });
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
            "--cpu-run" => {
                o.cpu_run = Some(num(i + 1));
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
            "--scheme" => {
                o.scheme = Some(match args.get(i + 1).map(|s| s.as_str()) {
                    Some("bounded") => Convection::BoundedCentral,
                    Some("central") => Convection::Central,
                    Some("linear-upwind") => Convection::LinearUpwind,
                    Some("limited-linear") => Convection::LimitedLinear,
                    other => panic!("--scheme wants bounded, central, linear-upwind or limited-linear, not {other:?}"),
                });
                i += 1;
            }
            "--constant" => {
                let c = num(i + 1);
                assert!(c > 0.0, "--constant wants a number above 0 (1e-6 leaves the convection scheme alone; 0 would keep the model's own constant)");
                o.constant = Some(c);
                i += 1;
            }
            "--amp" => {
                o.amp = num(i + 1);
                i += 1;
            }
            "--u0" => {
                o.u0 = num(i + 1);
                i += 1;
            }
            "--intensity" => {
                o.intensity = num(i + 1);
                i += 1;
            }
            "--ratio" => {
                o.ratio = num(i + 1);
                i += 1;
            }
            "--stats-from" => {
                o.stats_from = num(i + 1);
                i += 1;
            }
            "--profile" => o.profile = true,
            "--no-f32" => o.f32 = false,
            "--no-f64" => o.f64 = false,
            other => panic!("unknown option {other} (see the head of examples/gpu_les_bench.rs)"),
        }
        i += 1;
    }
    assert!(o.des.is_none() || o.constant.is_none(), "--constant is the constant of an LES subgrid model; a DES has none");
    o
}

/// A number of the validation case's `reference.csv` (the DNS rows of Moser, Kim & Mansour), if it has them.
fn reference(metric: &str) -> Option<f64> {
    let path = format!("{}/../validation/fv-les-channel-retau395/reference.csv", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).ok()?;
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).skip(1) {
        let mut f = line.splitn(4, ',');
        let (_, m, v) = (f.next()?, f.next()?, f.next()?);
        if m == metric {
            return v.parse().ok();
        }
    }
    None
}

/// The profiles of the time statistics averaged over x, z and the two halves of the channel (the test's `profile`): per layer of a
/// half the distance from the wall in wall units, the mean velocity, the three RMS values and the Reynolds shear stress -u'v'.
/// Printed whole, then compared with the DNS rows of `reference.csv` where it has them.
fn print_profile(host: &Simple, st: &TimeStatistics, ny: usize) {
    let cc = host.m.mesh.cell_centres();
    let vol = host.m.mesh.cell_volumes();
    let mut ys: Vec<f64> = cc.iter().map(|p| p[1]).collect();
    ys.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ys.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    assert_eq!(ys.len(), ny, "{} layers", ys.len());
    let mut sum = vec![[0.0f64; 5]; ny];
    let mut w = vec![0.0f64; ny];
    for c in 0..cc.len() {
        let j = ys.partition_point(|y| *y < cc[c][1] - 1e-9);
        sum[j][0] += vol[c] * st.mean_u[0][c];
        for k in 0..4 {
            sum[j][k + 1] += vol[c] * st.covariance(k, c);
        }
        w[j] += vol[c];
    }
    let mut rows: Vec<[f64; 6]> = Vec::new();
    for j in 0..ny / 2 {
        let (a, b) = (j, ny - 1 - j);
        let f = |k: usize| 0.5 * (sum[a][k] / w[a] + sum[b][k] / w[b]);
        rows.push([ys[a] * RE_TAU, f(0), f(1).max(0.0).sqrt(), f(2).max(0.0).sqrt(), f(3).max(0.0).sqrt(), 0.5 * (-sum[a][4] / w[a] + sum[b][4] / w[b])]);
    }
    println!("profile of the statistics (half channel): y+, U+, urms+, vrms+, wrms+, -u'v'+");
    for r in &rows {
        println!("  {:8.2} {:8.4} {:8.4} {:8.4} {:8.4} {:8.4}", r[0], r[1], r[2], r[3], r[4], r[5]);
    }
    let at = |col: usize, yp: f64| {
        let i = rows.partition_point(|r| r[0] < yp).clamp(1, rows.len() - 1);
        let (y0, y1) = (rows[i - 1][0], rows[i][0]);
        rows[i - 1][col] + (rows[i][col] - rows[i - 1][col]) * ((yp - y0) / (y1 - y0)).clamp(0.0, 1.0)
    };
    let mut worst: f64 = 0.0;
    for (name, col) in [("u_plus", 1), ("urms_plus", 2), ("vrms_plus", 3), ("wrms_plus", 4), ("uv_plus", 5)] {
        for yp in [5.0, 10.0, 15.0, 30.0, 50.0, 100.0, 200.0, 300.0] {
            let Some(want) = reference(&format!("{name}_yp{yp}")) else { continue };
            let got = at(col, yp);
            println!("{name} at y+ = {yp}: {got:.4} against {want:.4} ({:+.1} %)", 100.0 * (got / want - 1.0));
            worst = worst.max((got / want - 1.0).abs());
        }
    }
    if worst > 0.0 {
        println!("worst error against the DNS rows {:.1} %", 100.0 * worst);
    }
}

/// A detached-eddy run on the device: where the model is in its LES mode, per layer of a half (the two halves, x and z averaged), in the state at the end of the run (a
/// snapshot, not a time average): the distance from the wall in wall units, the share of the volume in the LES region, the mean weight of the upwind part of the hybrid
/// scheme, the mean shielding function (the original DES has none, shown as 1: the blend of the length scales then rests on the grid alone) and the eddy viscosity over the molecular one.
fn print_des_layers(g: &GpuSimple, host: &Simple, ny: usize) {
    let Some(t) = g.turb.as_ref() else { return };
    let Some(d) = t.des.as_ref() else { return };
    let download = |a: &gpu::GpuArray| a.download().unwrap_or_else(|e| panic!("{e}"));
    let (region, sigma, shielding) = (download(&d.les_region), download(&d.sigma), download(&d.shielding));
    let nut = t.eddy_viscosity().unwrap_or_else(|e| panic!("{e}"));
    let cc = host.m.mesh.cell_centres();
    let vol = host.m.mesh.cell_volumes();
    let mut ys: Vec<f64> = cc.iter().map(|p| p[1]).collect();
    ys.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ys.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    assert_eq!(ys.len(), ny, "{} layers", ys.len());
    let mut sum = vec![[0.0f64; 4]; ny];
    let mut w = vec![0.0f64; ny];
    let at = |v: &[f64], c: usize| v.get(c).copied().unwrap_or(0.0);
    for c in 0..cc.len() {
        let j = ys.partition_point(|y| *y < cc[c][1] - 1e-9);
        for (k, v) in [at(&region, c), at(&sigma, c), at(&shielding, c), at(&nut, c) * RE_TAU].into_iter().enumerate() {
            sum[j][k] += vol[c] * v;
        }
        w[j] += vol[c];
    }
    println!("the state at the end, where the model is in its LES mode (half channel): y+, share of the volume in the LES region, upwind weight, shielding function, eddy viscosity over the molecular");
    for j in 0..ny / 2 {
        let (a, b) = (j, ny - 1 - j);
        let f = |k: usize| 0.5 * (sum[a][k] / w[a] + sum[b][k] / w[b]);
        println!("  {:8.2} {:8.4} {:8.4} {:8.4} {:10.3}", ys[a] * RE_TAU, f(0), f(1), f(2), f(3));
    }
    println!("{:.1} % of the volume is in the LES region", 100.0 * (0..ny).map(|j| sum[j][0]).sum::<f64>() / w.iter().sum::<f64>());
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
    let model = match o.des {
        Some((base, variant)) => format!("DES ({}, {})", base.label(), variant.id()),
        None => format!("LES, {:?}", o.subgrid),
    };
    println!("channel at Re_tau 395, {model}, {}x{}x{} = {cells} cells, dt {dt:.5} (Courant {}), {} outer iterations per step, BDF2", o.n[0], o.n[1], o.n[2], o.courant, o.outer);
    // the scheme each model selects: an LES takes central differencing, a DES its hybrid blend of central and linear upwind
    let selected = if o.des.is_some() { Convection::Hybrid } else { Convection::Central };
    let constant = if o.des.is_some() { "none (a DES)".to_string() } else { o.constant.map(|c| c.to_string()).unwrap_or_else(|| "the model's".into()) };
    let start_turbulence =
        if o.des.is_some() { format!(", turbulence of the RANS model {} of the start's speed, viscosity ratio {}", o.intensity, o.ratio) } else { String::new() };
    println!("momentum convection {:?}, subgrid constant {constant}, start: profile x {}, disturbance x {}{start_turbulence}", o.scheme.unwrap_or(selected), o.u0, o.amp);

    // the CPU: a few steps, and the state to compare the device's with
    let mut reference = None;
    if o.cpu_steps > 0 {
        let mut s = make(&o, dt);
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

    // the CPU solver to a time: the diagnosis of the case where a device is not at hand (the software device of a build machine is slower than the CPU)
    if let Some(t_end) = o.cpu_run {
        let mut s = make(&o, dt);
        let mut st = TimeStatistics::new(cells, 0.0);
        let started = Instant::now();
        let mut steps = 0usize;
        println!("running the CPU to t = {t_end} delta/u_tau (statistics every {} steps)", o.stats_every);
        loop {
            let r = s.step(o.outer, 0.0);
            steps += 1;
            if o.stats_every > 0 && steps.is_multiple_of(o.stats_every) && r.time >= o.stats_from {
                st.add(r.time, dt, [&s.u[0].cells, &s.u[1].cells, &s.u[2].cells], &s.p.cells);
            }
            if steps.is_multiple_of(o.report) || r.time >= t_end {
                let (ub, tau) = bulk_and_shear(&s);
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
            if o.profile && st.samples > 0 {
                print_profile(&s, &st, o.n[1]);
            }
        }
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
        let flow = make(&o, dt);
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
            // a DES keeps its eddy viscosity in the turbulence model (and has an LES block too, whose own is zero); an LES only in the LES block
            let device_nut = match (&g.turb, &g.les) {
                (Some(t), _) => Some(t.eddy_viscosity().unwrap()),
                (None, Some(l)) => Some(l.eddy_viscosity().unwrap()),
                (None, None) => None,
            };
            let dn = device_nut.as_ref().map(|v| maxdiff(v, nut)).unwrap_or(0.0);
            let top = |v: &[f64]| v.iter().cloned().fold(0.0, f64::max);
            let tops = device_nut.as_ref().map(|v| format!(" (largest {:.3e} against the CPU's {:.3e})", top(v), top(nut))).unwrap_or_default();
            format!("after {first_steps} steps the fields differ from the CPU's by u {du:.1e}, p {:.1e}, nu_t {dn:.1e}{tops}", maxdiff(&g.pressure().unwrap(), pr))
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
                packets: host.packets + d.packets,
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
        let mut host = make(&o, dt);
        let mut st = TimeStatistics::new(cells, 0.0);
        let started = Instant::now();
        let mut steps = 0usize;
        println!("running the {p:?} device to t = {t_end} delta/u_tau (statistics every {} steps)", o.stats_every);
        loop {
            let r = g.step(o.outer, 0.0).unwrap_or_else(|e| panic!("{e}"));
            steps += 1;
            if o.stats_every > 0 && steps.is_multiple_of(o.stats_every) && r.time >= o.stats_from {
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
            if o.profile && st.samples > 0 {
                print_profile(&host, &st, o.n[1]);
            }
        }
        if o.profile && o.des.is_some() {
            print_des_layers(&g, &host, o.n[1]);
        }
    }
}
