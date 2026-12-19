// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall-resolved LES of the plane turbulent channel at Re_τ = 395 (validation case
//! `fv-les-channel-retau395`): periodic in x and z, no-slip walls at y = 0 and 2δ, driven by a
//! constant mean pressure gradient −dp/dx = u_τ²/δ (δ = u_τ = ρ = 1, ν = 1/395), WALE subgrid
//! model, time statistics averaged over x, z and the two halves of the channel.
//!
//! * The quick run is a smoke test on a small mesh over a few flow-through times: the case builds
//!   from the contract, the drive is the one asked, the fields stay finite, the statistics and
//!   the averaging over the homogeneous directions and both halves work, and the mean-flow
//!   momentum balance (bulk acceleration = drive − mean wall shear) holds to 1 %.
//! * The full run (`--ignored`, hours: see `/validation/fv-les-channel-retau395/README.md`) runs
//!   the coarse 48 × 64 × 48 grid long enough for the statistics to settle and compares the mean
//!   velocity and the RMS of the three velocity components, the Reynolds shear stress and the
//!   friction with the DNS of Moser, Kim & Mansour (1999) at the stations of `reference.csv`
//!   (written from the authors' data files by the conversion in the case's README).

use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
use fluidcraft_case::scale_resolving::{ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

const RE_TAU: f64 = 395.0;
const LX: f64 = std::f64::consts::TAU;
const LZ: f64 = std::f64::consts::PI;

/// Wall-clustered cell faces y(η) = 1 + tanh(s (2η − 1))/tanh(s) of `ny` cells, with s such that
/// the first cell is `dy1` tall (δ = 1).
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

/// The channel 2π × 2 × π of `n` cells, the first cell `dy1` tall; periodic sides `xmin`/`xmax`
/// and `zmin`/`zmax`, walls on `walls`.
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

/// The case: ρ = 1, ν = 1/395, LES with WALE, time statistics from `t_stats`, the streamwise
/// periodic pair driven by the pressure drop `drive` (Pa/m; 1 gives Re_τ = 395 in the mean).
fn setup(drive: f64, t_stats: f64) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / RE_TAU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "les", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut sr = ScaleResolving { subgrid: SubgridModel::Wale, statistics: Statistics::On, ..ScaleResolving::default() };
    sr.statistics_start.set(t_stats);
    sr.refresh();
    s.physics.0[0].scale_resolving = Some(sr);
    let mut streamwise = PeriodicPair::translation("Streamwise", &["xmin"], &["xmax"]);
    streamwise.drive = Some(FlowDrive::PressureDrop { per_metre: drive });
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: streamwise }).unwrap();
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: PeriodicPair::translation("Spanwise", &["zmin"], &["zmax"]) }).unwrap();
    s
}

/// The time step of Courant number `courant` along the flow at the centreline speed of about
/// 20.5 u_τ in cells of the streamwise size 2π/nx. (The solver's automatic LES step takes the case's
/// initial speed as its reference speed, the wrong one here: it would run at a Courant number above 2.)
fn time_step(nx: usize, courant: f64) -> f64 {
    courant * (LX / nx as f64) / 20.5
}

/// Reichardt's (1951) law of the wall U⁺(y⁺) = ln(1 + κ y⁺)/κ + 7.8 (1 − e^(−y⁺/11) − (y⁺/11) e^(−y⁺/3)), κ = 0.41.
fn reichardt(yp: f64) -> f64 {
    (1.0 + 0.41 * yp).ln() / 0.41 + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-yp / 3.0).exp())
}

/// A turbulent-looking start: Reichardt's mean profile (wall units: u_τ = 1) with a repeatable
/// disturbance of the cross-stream velocity that the subgrid model and the pressure can grow on.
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

/// The profile of the time statistics averaged over x and z in every layer of cells and over the
/// two halves of the channel (layer j and ny − 1 − j): per half layer the distance from the wall in
/// wall units for the pressure-gradient drive (u_τ = 1), the mean velocity, the RMS of the three
/// components and the Reynolds shear stress −u'v' (all in u_τ units).
struct Profile {
    yp: Vec<f64>,
    u: Vec<f64>,
    urms: Vec<f64>,
    vrms: Vec<f64>,
    wrms: Vec<f64>,
    uv: Vec<f64>,
}

fn profile(s: &FvSolver, ny: usize) -> Profile {
    let stats = s.stats.as_ref().expect("time statistics");
    assert!(stats.samples > 0, "no samples");
    let cc = s.flow.m.mesh.cell_centres();
    let vol = s.flow.m.mesh.cell_volumes();
    let mut ys: Vec<f64> = cc.iter().map(|p| p[1]).collect();
    ys.sort_by(|a, b| a.partial_cmp(b).unwrap());
    ys.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    assert_eq!(ys.len(), ny, "{} layers", ys.len());
    // volume-weighted sums per layer: mean u, u'u', v'v', w'w', u'v'
    let mut sum = vec![[0.0f64; 5]; ny];
    let mut w = vec![0.0f64; ny];
    for c in 0..cc.len() {
        let j = ys.partition_point(|y| *y < cc[c][1] - 1e-9);
        sum[j][0] += vol[c] * stats.mean_u[0][c];
        for (k, i) in [0usize, 1, 2, 3].into_iter().enumerate() {
            sum[j][k + 1] += vol[c] * stats.covariance(i, c);
        }
        w[j] += vol[c];
    }
    let mut p = Profile { yp: vec![], u: vec![], urms: vec![], vrms: vec![], wrms: vec![], uv: vec![] };
    for j in 0..ny / 2 {
        let (a, b) = (j, ny - 1 - j);
        let f = |k: usize| 0.5 * (sum[a][k] / w[a] + sum[b][k] / w[b]);
        p.yp.push(ys[a] * RE_TAU);
        p.u.push(f(0));
        p.urms.push(f(1).max(0.0).sqrt());
        p.vrms.push(f(2).max(0.0).sqrt());
        p.wrms.push(f(3).max(0.0).sqrt());
        // u'v' is positive in the upper half: the two halves enter with opposite signs
        p.uv.push(0.5 * (-sum[a][4] / w[a] + sum[b][4] / w[b]));
    }
    p
}

/// The mean wall shear stress over density of both walls, and the volume-averaged streamwise velocity.
fn wall_shear_and_bulk(s: &FvSolver) -> (f64, f64) {
    let tw = s.flow.wall_shear();
    let mean_tau = tw.iter().map(|(_, t)| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt()).sum::<f64>() / tw.len() as f64;
    let vol = s.flow.m.mesh.cell_volumes();
    let ub = vol.iter().zip(&s.flow.u[0].cells).map(|(v, u)| v * u).sum::<f64>() / vol.iter().sum::<f64>();
    (mean_tau, ub)
}

fn report(s: &FvSolver, label: &str) -> f64 {
    s.flow.source_report().iter().find(|r| r.1.starts_with(label)).map(|r| r.2).unwrap_or_else(|| panic!("no report line {label}"))
}

/// The quick run: a 16 × 24 × 16 channel with its first cell 0.012 δ tall (y⁺ about 5 at the first
/// centre, a smoke mesh, not a wall-resolved one) over one time unit δ/u_τ, about three
/// flow-through times at the bulk velocity of 18 u_τ.
#[test]
fn quick_a_small_periodic_channel_runs_and_its_momentum_balances() {
    let n = [16, 24, 16];
    let mut s = FvSolver::new(&setup(1.0, 0.0), "Channel", channel_mesh(n, 0.012)).unwrap();
    assert!(s.name().contains("LES"), "{}", s.name());
    start(&mut s);
    let dt = time_step(n[0], 0.5);
    let (tau0, ub0) = wall_shear_and_bulk(&s);
    let (mut t, mut steps, mut tau_int, mut tau_prev) = (0.0, 0usize, 0.0, tau0);
    let started = std::time::Instant::now();
    while t < 1.0 {
        step_coupled(&mut s, &mut [], dt, 3, 0.0).unwrap();
        t += dt;
        steps += 1;
        let tau = wall_shear_and_bulk(&s).0;
        tau_int += 0.5 * dt * (tau_prev + tau);
        tau_prev = tau;
    }
    let secs = started.elapsed().as_secs_f64();
    let cells = s.flow.m.mesh.n_cells();
    println!("{steps} steps of {dt:.4} to t = {t:.3} delta/u_tau in {secs:.1} s: {:.2e} s per cell-step", secs / (steps * cells) as f64);
    for u in &s.flow.u {
        assert!(u.cells.iter().all(|v| v.is_finite()));
    }
    assert!(s.flow.p.cells.iter().all(|v| v.is_finite()));
    assert!(s.flow.turbulence.as_ref().unwrap().nut().iter().all(|v| v.is_finite() && *v >= 0.0));
    // the drive is the one asked: −dp/dx = u_τ²/δ = 1
    assert!((report(&s, "pressure gradient") + 1.0).abs() < 1e-9, "{}", report(&s, "pressure gradient"));
    // the mean-flow momentum balance of a periodic channel: d⟨u⟩/dt = −dp/dx − ⟨τ_w⟩/δ, with the
    // wall shear averaged over the run (the discrete balance holds to the time scheme's accuracy)
    let (tau1, ub1) = wall_shear_and_bulk(&s);
    let (growth, balance) = ((ub1 - ub0) / t, 1.0 - tau_int / t);
    println!("bulk velocity {ub0:.3} -> {ub1:.3}; d<u>/dt {growth:.4}, drive - mean wall shear {balance:.4}; wall shear {tau0:.3} -> {tau1:.3}");
    // (measured 0.3 % over 105 steps: the quadrature of the wall shear and the time scheme's weights)
    assert!((growth - balance).abs() < 0.01 * balance.abs().max(0.2), "d<u>/dt {growth} against drive - wall shear {balance}");
    // the statistics averaged over x, z and both halves: one row per layer of a half
    let p = profile(&s, n[1]);
    assert_eq!(p.yp.len(), n[1] / 2);
    assert!(p.yp.windows(2).all(|w| w[1] > w[0]) && p.yp[0] > 0.0 && p.yp.last().unwrap() < &RE_TAU);
    assert!(p.u.windows(2).all(|w| w[1] > w[0] - 1e-9), "the mean velocity rises from the wall to the centre: {:?}", p.u);
    for v in p.urms.iter().chain(&p.vrms).chain(&p.wrms).chain(&p.uv) {
        assert!(v.is_finite());
    }
    println!("first station y+ {:.1}: U+ {:.2}; centre station y+ {:.0}: U+ {:.2}", p.yp[0], p.u[0], p.yp.last().unwrap(), p.u.last().unwrap());
}

/// A number of the case's `reference.csv`, if the conversion of the DNS files has written it.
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

/// Linear interpolation of the profile column `col` at the wall distance `yp`.
fn at(p: &Profile, col: &[f64], yp: f64) -> f64 {
    let i = p.yp.partition_point(|y| *y < yp).clamp(1, p.yp.len() - 1);
    let (y0, y1) = (p.yp[i - 1], p.yp[i]);
    col[i - 1] + (col[i] - col[i - 1]) * ((yp - y0) / (y1 - y0)).clamp(0.0, 1.0)
}

/// The full run: the coarse grid of the README, 48 × 64 × 48 cells with the first cell centre at
/// y⁺ = 0.8, 25 time units δ/u_τ to wash out the start and 25 more of statistics, against the
/// Moser, Kim & Mansour (1999) DNS at Re_τ = 395. Hours on a 4-core machine (see the case's
/// README and validation/fv-les-channel-retau395/pc-run.md); run with `--ignored`. Without the DNS rows in
/// `reference.csv` the run ends in a clear message instead of comparing.
#[test]
#[ignore = "hours: the coarse grid, 50 time units; needs the DNS rows of reference.csv"]
fn full_coarse_grid_against_the_moser_kim_mansour_profiles() {
    let Some(u_bulk_dns) = reference("u_bulk_plus") else {
        panic!("reference.csv has no DNS rows: write them with the conversion of the case's README (the Moser, Kim & Mansour profile files)");
    };
    let n = [48, 64, 48];
    // LES_T_SPIN and LES_T_STATS (time units δ/u_τ, default 25 and 25) shorten or lengthen the run
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let (t_spin, t_stat) = (env("LES_T_SPIN", 25.0), env("LES_T_STATS", 25.0));
    let mut s = FvSolver::new(&setup(1.0, t_spin), "Channel", channel_mesh(n, 1.6 / RE_TAU)).unwrap();
    start(&mut s);
    let dt = time_step(n[0], 0.5);
    let (mut t, mut steps) = (0.0, 0usize);
    let started = std::time::Instant::now();
    while t < t_spin + t_stat {
        step_coupled(&mut s, &mut [], dt, 3, 0.0).unwrap();
        t += dt;
        steps += 1;
        if steps % 500 == 0 {
            let (tau, ub) = wall_shear_and_bulk(&s);
            println!("t = {t:.2}, {steps} steps, {:.0} s: bulk {ub:.3}, wall shear {tau:.3}", started.elapsed().as_secs_f64());
        }
    }
    let p = profile(&s, n[1]);
    let ub = wall_shear_and_bulk(&s).1;
    println!("bulk velocity {ub:.3} (DNS {u_bulk_dns:.3}), {:+.1} %", 100.0 * (ub / u_bulk_dns - 1.0));
    assert!((ub / u_bulk_dns - 1.0).abs() < 0.05, "bulk velocity {ub} against {u_bulk_dns}");
    // The bounds were set from the first full-size run, on the 4070 Ti on 2026-12-18 (validation/fv-les-channel-retau395/tolerances.toml), each above the
    // error measured there (U+ 4.1 %, -u'v' from y+ 15 3.5 %, u' 19.8 %, v' 28.0 %, w' 16.1 %) by a margin. They hold the grid's present quality, not the
    // accuracy asked of a good wall-resolved LES. This CPU run (about 15 hours) has not been made.
    let bound = |name: &str, yp: f64| match name {
        "u_plus" => 0.06,
        "uv_plus" if yp >= 15.0 => 0.06,
        "urms_plus" => 0.25,
        "vrms_plus" => 0.35,
        "wrms_plus" => 0.22,
        _ => f64::INFINITY,
    };
    let mut worst: f64 = 0.0;
    let mut outside = Vec::new();
    for (name, col) in [("u_plus", &p.u), ("urms_plus", &p.urms), ("vrms_plus", &p.vrms), ("wrms_plus", &p.wrms), ("uv_plus", &p.uv)] {
        for yp in [5.0, 10.0, 15.0, 30.0, 50.0, 100.0, 200.0, 300.0] {
            let Some(want) = reference(&format!("{name}_yp{yp}")) else { continue };
            let got = at(&p, col, yp);
            let e = got / want - 1.0;
            println!("{name} at y+ = {yp}: {got:.4} against {want:.4} ({:+.1} %)", 100.0 * e);
            worst = worst.max(e.abs());
            if e.abs() >= bound(name, yp) {
                outside.push(format!("{name} at y+ = {yp}: {:+.1} %", 100.0 * e));
            }
        }
    }
    println!("worst error {:.1} %", 100.0 * worst);
    assert!(outside.is_empty(), "outside the bounds of tolerances.toml: {outside:?}");
}
