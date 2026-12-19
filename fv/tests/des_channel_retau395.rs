// SPDX-License-Identifier: AGPL-3.0-or-later
//! The plane turbulent channel at Re_τ = 395 with the detached-eddy models (validation case
//! `fv-des-channel-retau395`): the channel of `les_channel_retau395.rs` (periodic in x and z, no-slip walls at
//! y = 0 and 2δ, driven by a constant mean pressure gradient −dp/dx = u_τ²/δ with δ = u_τ = ρ = 1 and ν = 1/395)
//! with the k-ω SST detached-eddy models in place of the subgrid model, and time statistics averaged over x, z and
//! the two halves of the channel.
//!
//! * The quick run is a smoke test on a small mesh over about three flow-through times, for the three variants
//!   (DES, DDES, IDDES): the case builds from the contract, the drive is the one asked, the fields stay finite, the
//!   upwind weight and the shielding function stay in 0 to 1, the cells of the wall layer stay in the RANS part of
//!   the model, the statistics and their averaging over the homogeneous directions and both halves work, and the
//!   mean-flow momentum balance (bulk acceleration = drive − mean wall shear) holds to 1 %.
//! * The full run is not a test: it is the coarse 48 × 64 × 48 grid against the DNS of Moser, Kim & Mansour (1999)
//!   at the stations of `reference.csv`, made on a graphics card with `gpu_les_bench --des` (hours; the recipe and
//!   the numbers are in `/validation/fv-des-channel-retau395/README.md`; on the CPU it would take more than a day).

use fluidcraft_case::periodic::{FlowDrive, PeriodicPair};
use fluidcraft_case::scale_resolving::{DesBase, DesVariant, ScaleResolving, Statistics};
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

/// The case: ρ = 1, ν = 1/395, a k-ω SST detached-eddy model of the `variant` that starts from a turbulence of its own
/// (5 % of the speed of the start, a viscosity ratio of 10: an eddy viscosity of 0.025 = 10 ν, the order of a RANS channel's;
/// without it the model starts from none), time statistics from `t_stats`, the streamwise periodic pair driven by the
/// pressure drop `drive` (Pa/m; 1 gives Re_τ = 395 in the mean).
fn setup(variant: DesVariant, drive: f64, t_stats: f64) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": 1.0 / RE_TAU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "des", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]},
                     "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 10.0}}],
        "regions": [{"name": "Channel", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["walls"], "type": "wall"}]}]
    }))
    .unwrap();
    let mut sr = ScaleResolving { des_base: DesBase::KOmegaSst, des: variant, statistics: Statistics::On, ..ScaleResolving::default() };
    sr.statistics_start.set(t_stats);
    sr.refresh();
    s.physics.0[0].scale_resolving = Some(sr);
    let mut streamwise = PeriodicPair::translation("Streamwise", &["xmin"], &["xmax"]);
    streamwise.drive = Some(FlowDrive::PressureDrop { per_metre: drive });
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: streamwise }).unwrap();
    s.apply(SetupEdit::AddPeriodic { region: "Channel".into(), pair: PeriodicPair::translation("Spanwise", &["zmin"], &["zmax"]) }).unwrap();
    s
}

/// The time step of Courant number `courant` along the flow at the centreline speed of about 20.5 u_τ in cells of
/// the streamwise size 2π/nx (the solver's automatic step takes the case's initial speed as its reference, the wrong one here).
fn time_step(nx: usize, courant: f64) -> f64 {
    courant * (LX / nx as f64) / 20.5
}

/// Reichardt's (1951) law of the wall U⁺(y⁺) = ln(1 + κ y⁺)/κ + 7.8 (1 − e^(−y⁺/11) − (y⁺/11) e^(−y⁺/3)), κ = 0.41.
fn reichardt(yp: f64) -> f64 {
    (1.0 + 0.41 * yp).ln() / 0.41 + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-yp / 3.0).exp())
}

/// A turbulent-looking start: Reichardt's mean profile (wall units: u_τ = 1) with a repeatable disturbance of the
/// cross-stream velocity that the pressure and the model can grow on (the start of `les_channel_retau395.rs`).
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

/// The profile of the time statistics averaged over x and z in every layer of cells and over the two halves of the
/// channel (layer j and ny − 1 − j): per half layer the distance from the wall in wall units for the pressure-gradient
/// drive (u_τ = 1), the mean velocity, the RMS of the three components and the Reynolds shear stress −u'v' (u_τ units).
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

/// A field of the DES state of the model (the shielding function, the LES region), by the name scenes know it by.
fn des_field(s: &FvSolver, name: &str) -> Option<Vec<f64>> {
    s.flow.turbulence.as_ref().expect("a turbulence model").model.output_fields().into_iter().find(|f| f.0 == name).map(|f| f.2.to_vec())
}

/// The quick run: a 16 × 24 × 16 channel with its first cell 0.012 δ tall (y⁺ about 5 at the first centre, a smoke mesh,
/// not a wall-resolved one) over one time unit δ/u_τ, about three flow-through times at the bulk velocity of 18 u_τ, for the
/// three variants of the detached-eddy model on k-ω SST.
#[test]
fn quick_a_small_periodic_channel_runs_with_each_detached_eddy_model_and_its_momentum_balances() {
    let n = [16, 24, 16];
    for (variant, label) in [(DesVariant::Des, "SST-DES"), (DesVariant::Ddes, "SST-DDES"), (DesVariant::Iddes, "SST-IDDES")] {
        let mut s = FvSolver::new(&setup(variant, 1.0, 0.0), "Channel", channel_mesh(n, 0.012)).unwrap();
        assert!(s.name().contains(label), "{label}: {}", s.name());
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
        println!("{label}: {steps} steps of {dt:.4} to t = {t:.3} delta/u_tau in {secs:.1} s: {:.2e} s per cell-step", secs / (steps * cells) as f64);
        for u in &s.flow.u {
            assert!(u.cells.iter().all(|v| v.is_finite()), "{label}: velocity");
        }
        assert!(s.flow.p.cells.iter().all(|v| v.is_finite()), "{label}: pressure");
        assert!(s.flow.turbulence.as_ref().unwrap().nut().iter().all(|v| v.is_finite() && *v >= 0.0), "{label}: eddy viscosity");
        // the drive is the one asked: −dp/dx = u_τ²/δ = 1
        assert!((report(&s, "pressure gradient") + 1.0).abs() < 1e-9, "{label}: {}", report(&s, "pressure gradient"));
        // the mean-flow momentum balance of a periodic channel: d⟨u⟩/dt = −dp/dx − ⟨τ_w⟩/δ, with the wall shear averaged over the
        // run (the discrete balance holds to the time scheme's accuracy)
        let (tau1, ub1) = wall_shear_and_bulk(&s);
        let (growth, balance) = ((ub1 - ub0) / t, 1.0 - tau_int / t);
        println!("{label}: bulk velocity {ub0:.3} -> {ub1:.3}; d<u>/dt {growth:.4}, drive - mean wall shear {balance:.4}; wall shear {tau0:.3} -> {tau1:.3}");
        assert!((growth - balance).abs() < 0.01 * balance.abs().max(0.2), "{label}: d<u>/dt {growth} against drive - wall shear {balance}");
        // the model's own state: the upwind weight of the hybrid scheme and the shielding function in 0 to 1, the LES region a flag, and the
        // layer of cells next to a wall in the RANS part (all three variants keep a wall layer of y+ 2.4 out of the LES mode)
        let sigma = s.flow.turbulence.as_ref().unwrap().model.convection_blend().expect("the hybrid scheme's upwind weight").to_vec();
        assert!(sigma.iter().all(|v| v.is_finite() && (-1e-12..=1.0 + 1e-12).contains(v)), "{label}: upwind weight outside 0 to 1");
        if variant != DesVariant::Des {
            let shield = des_field(&s, "DES shielding function").expect("the shielding function of a DDES or an IDDES");
            assert!(shield.iter().all(|v| v.is_finite() && (-1e-12..=1.0 + 1e-12).contains(v)), "{label}: shielding function outside 0 to 1");
        }
        let region = des_field(&s, "DES LES region").expect("the LES region");
        let les_cells = region.iter().filter(|v| **v > 0.5).count();
        let cc = s.flow.m.mesh.cell_centres();
        let first_layer_centre = 0.5 * 0.012;
        let wall_layer_in_les = region.iter().zip(cc).filter(|(r, x)| **r > 0.5 && x[1].min(2.0 - x[1]) < first_layer_centre * 1.01).count();
        println!("{label}: {les_cells} of {} cells in LES mode, {wall_layer_in_les} of them in the layer next to a wall", region.len());
        assert_eq!(wall_layer_in_les, 0, "{label}: cells next to a wall in LES mode");
        // the statistics averaged over x, z and both halves: one row per layer of a half
        let p = profile(&s, n[1]);
        assert_eq!(p.yp.len(), n[1] / 2);
        assert!(p.yp.windows(2).all(|w| w[1] > w[0]) && p.yp[0] > 0.0 && p.yp.last().unwrap() < &RE_TAU);
        assert!(p.u.windows(2).all(|w| w[1] > w[0] - 1e-9), "{label}: the mean velocity rises from the wall to the centre: {:?}", p.u);
        for v in p.urms.iter().chain(&p.vrms).chain(&p.wrms).chain(&p.uv) {
            assert!(v.is_finite(), "{label}: statistics");
        }
        println!("{label}: first station y+ {:.1}: U+ {:.2}; centre station y+ {:.0}: U+ {:.2}", p.yp[0], p.u[0], p.yp.last().unwrap(), p.u.last().unwrap());
    }
}
