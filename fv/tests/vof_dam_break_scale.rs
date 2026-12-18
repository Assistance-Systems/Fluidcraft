// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scale-resolving turbulence models in a free-surface flow, against a published measurement: the dam break of Martin & Moyce
//! (1952, the column of the first series, n² = 2, a = 2¼ in.) with SST-DES, SST-DDES, SST-IDDES, LES (WALE and Smagorinsky),
//! SST-SAS and the damping at the interface. This is the benchmark with numbers for the row "Free-surface DES, DDES, IDDES, LES,
//! SAS and interface damping" of the wave-10 table in VALIDATION.md: the position of the surge front `Z = x_front / a` at the
//! times `T = t √(2g/a)` of the record (`validation/vof-dam-break/reference.csv`), compared as the laminar run of `vof_flow.rs`
//! compares it (the computed time shifted so the front passes Z = 1.44 at T = 1.19, then the largest relative error of Z over
//! the record from T = 1.19 on).
//!
//! The mesh is one cell thick (2D), so the models run here without a third direction: this is a check of the coupling with the
//! free surface and of the numbers a model changes in a flow the record measured, not a study of three-dimensional turbulence
//! (that is the channel and the isotropic decay, which have no free surface). The question is whether the model keeps the front
//! where the water was measured, and whether it is on: the eddy viscosity must be there and bounded.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_dam_break_scale -- --nocapture` prints the numbers.

use fluidcraft_fv::turbulence::{des, les, Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::scale::ScaleSettings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// Column width of the record (2¼ in.), in metres.
const A: f64 = 0.05715;
/// The kinematic viscosity of the water the models are told (the inflow's molecular value), m²/s.
const NU: f64 = 1e-6;

/// What a run of the dam break gives back.
struct Run {
    /// (T, Z): the time `t √(2g/a)` and the front `x_front / a`.
    front: Vec<(f64, f64)>,
    /// (τ, H): the time `t √(g/a)` and the water depth in the cell column at the left wall over the initial column height 2a.
    height: Vec<(f64, f64)>,
    /// The relative change of the water volume.
    dv: f64,
    /// The largest eddy viscosity over the cells that hold water (α > 0.5) over the run, m²/s.
    nut_max: f64,
    /// The steps made.
    steps: usize,
}

fn reference() -> Vec<(f64, f64)> {
    include_str!("../../validation/vof-dam-break/reference.csv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('T'))
        .map(|l| {
            let mut it = l.split(',').map(|x| x.trim().parse::<f64>().unwrap());
            (it.next().unwrap(), it.next().unwrap())
        })
        .collect()
}

/// T at which the computed front first reaches Z.
fn time_at(front: &[(f64, f64)], z: f64) -> f64 {
    for w in front.windows(2) {
        let ((t0, z0), (t1, z1)) = (w[0], w[1]);
        if z0 < z && z1 >= z {
            return t0 + (t1 - t0) * (z - z0) / (z1 - z0);
        }
    }
    f64::NAN
}

/// The comparison of `vof_flow.rs`: shift the computed T so the front passes Z = 1.44 at T = 1.19, then the largest relative error of
/// Z at the measured T for 1.19 <= T <= `t_max`. Returns (shift, largest relative error).
fn compare(front: &[(f64, f64)], t_max: f64) -> (f64, f64) {
    let shift = 1.19 - time_at(front, 1.44);
    let mut worst: f64 = 0.0;
    for (t, z) in reference().into_iter().filter(|&(t, _)| t >= 1.19 && t <= t_max) {
        let tc = t - shift;
        let zc = front.windows(2).find(|w| w[0].0 <= tc && w[1].0 > tc).map(|w| w[0].1 + (w[1].1 - w[0].1) * (tc - w[0].0) / (w[1].0 - w[0].0)).unwrap_or(f64::NAN);
        worst = worst.max(((zc - z) / z).abs());
    }
    (shift, worst)
}

/// Martin & Moyce Table 6 (n² = 2, a = 2¼ in., mean of two records): residual column height H = l / (n² a) against τ = t √(g/a),
/// as `(τ, H)`.
fn reference_height() -> Vec<(f64, f64)> {
    include_str!("../../validation/vof-dam-break/reference_height.csv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('H'))
        .map(|l| {
            let mut it = l.split(',').map(|x| x.trim().parse::<f64>().unwrap());
            let (h, tau) = (it.next().unwrap(), it.next().unwrap());
            (tau, h)
        })
        .collect()
}

/// Largest |H computed − H measured| over the records with H >= 0.2 (below that the column is a thin film read off the meniscus), after
/// shifting the computed τ so H = 0.67 falls at the record's τ (the comparison of `vof_flow.rs`).
fn compare_height(height: &[(f64, f64)]) -> f64 {
    let at = |h: f64| height.windows(2).find(|w| w[0].1 >= h && w[1].1 < h).map(|w| w[0].0 + (w[1].0 - w[0].0) * (w[0].1 - h) / (w[0].1 - w[1].1)).unwrap_or(f64::NAN);
    let reference = reference_height();
    let tau_ref = reference.iter().find(|r| (r.1 - 0.67).abs() < 1e-9).unwrap().0;
    let shift = tau_ref - at(0.67);
    let mut worst: f64 = 0.0;
    for (tau, h) in reference.into_iter().filter(|r| r.1 >= 0.2 && r.0 > 0.0) {
        let tc = tau - shift;
        let hc = height.windows(2).find(|w| w[0].0 <= tc && w[1].0 > tc).map(|w| w[0].1 + (w[1].1 - w[0].1) * (tc - w[0].0) / (w[1].0 - w[0].0)).unwrap_or(f64::NAN);
        worst = worst.max((hc - h).abs());
    }
    worst
}

/// The column of the record in a tank `length_a` columns long on a dry floor, `cells_per_a` cells per column width, the model (if any)
/// switched on, the front followed to `T = t_end`. The set-up is that of `dam_break_with_height` in `vof_flow.rs`.
fn dam_break(cells_per_a: usize, length_a: f64, t_end: f64, model: Option<(Model, ScaleSettings)>) -> Run {
    let (lx, ly) = (length_a * A, 2.5 * A);
    let (nx, ny) = ((length_a * cells_per_a as f64).round() as usize, (2.5 * cells_per_a as f64).round() as usize);
    let mesh = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [lx, ly], lx / nx as f64)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
    s.set_water(|x| x[0] < A && x[1] < 2.0 * A);
    if let Some((m, settings)) = model {
        // The water at rest holds no turbulence: a weak start (a few per cent of the speed the column falls with, ν_t ten times ν)
        // for the models that carry transport equations, which the flow then feeds. The LES has no inflow to speak of.
        let speed = (2.0 * 9.81 * A).sqrt();
        s.enable_turbulence_with(m, WallTreatment::AllYPlus, Inflow::from_intensity(speed, 0.02, 10.0, NU), &[], &settings).unwrap();
    }
    let v0 = s.water_volume();
    let tscale = (2.0 * 9.81 / A).sqrt();
    let h = lx / nx as f64;
    let cc = s.m.mesh.cell_centres().to_vec();
    let bottom: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][1] < h).collect();
    let wall: Vec<usize> = (0..s.m.n_cells()).filter(|&c| cc[c][0] < h).collect();
    let dy = ly / ny as f64;
    let mut front = vec![(0.0, 1.0)];
    let mut height = vec![(0.0, 1.0)];
    let (mut dt, mut steps, mut nut_max) = (1e-4f64, 0usize, 0.0f64);
    while s.time * tscale < t_end {
        steps += 1;
        dt = s.stable_dt(0.5, 0.25, (dt * 1.2).min(1e-3));
        let r = s.step(dt);
        assert!(r.max_speed.is_finite() && r.max_speed < 30.0, "blew up at t = {}: {r:?}", s.time);
        if let Some(t) = s.turbulence.as_ref() {
            for (c, nut) in t.nut().iter().enumerate() {
                assert!(nut.is_finite() && *nut >= 0.0, "eddy viscosity {nut} in cell {c} at t = {}", s.time);
                if s.alpha.cells[c] > 0.5 {
                    nut_max = nut_max.max(*nut);
                }
            }
        }
        // The furthest bottom cell with α >= 0.5, moved by the water fractions of that cell and the next one (the sub-cell tip).
        let mut x = 0.0;
        for &c in &bottom {
            if s.alpha.cells[c] >= 0.5 {
                x = f64::max(x, cc[c][0]);
            }
        }
        let alpha_at = |xc: f64| bottom.iter().find(|&&c| (cc[c][0] - xc).abs() < 0.5 * h).map(|&c| s.alpha.cells[c]);
        let here = alpha_at(x).unwrap_or(1.0).min(1.0);
        let next = alpha_at(x + h).unwrap_or(0.0);
        front.push((s.time * tscale, (x + h * (here - 0.5) + 0.5 * h * (2.0 * next).min(1.0)) / A));
        let depth: f64 = wall.iter().map(|&c| s.alpha.cells[c].clamp(0.0, 1.0) * dy).sum();
        height.push((s.time * (9.81 / A).sqrt(), depth / (2.0 * A)));
    }
    let lost = (v0 - s.water_volume()) / v0;
    if lost.abs() > 1e-9 {
        println!("  {:.2e} of the water left through the open top", lost);
    }
    Run { front, height, dv: s.mass_error().abs(), nut_max, steps }
}

fn settings() -> ScaleSettings {
    // The time scale of the flow: the column's height over the speed it falls with, about 0.1 s, for the blend of a DES's convection.
    ScaleSettings { time_scale: Some(2.0 * A / (2.0 * 9.81 * A).sqrt()), ..Default::default() }
}

/// The models of the row: (name, model, settings).
fn models() -> Vec<(&'static str, Model, ScaleSettings)> {
    vec![
        ("SST-DES", Model::SstDes(des::Variant::Des), settings()),
        ("SST-DDES", Model::SstDes(des::Variant::Ddes), settings()),
        ("SST-IDDES", Model::SstDes(des::Variant::Iddes), settings()),
        ("LES WALE", Model::Les(les::Subgrid::Wale), settings()),
        ("LES Smagorinsky", Model::Les(les::Subgrid::Smagorinsky), settings()),
        ("SST-SAS", Model::SstSas, settings()),
        ("SST-IDDES with interface damping B = 10", Model::SstDes(des::Variant::Iddes), ScaleSettings { damping_factor: Some(10.0), ..settings() }),
        ("SST-IDDES with interface damping B = 10000", Model::SstDes(des::Variant::Iddes), ScaleSettings { damping_factor: Some(10000.0), ..settings() }),
    ]
}

/// One row: the largest error of the front against the record to T = `t_max` (and its time shift) and of the column height, the
/// eddy viscosity (in the water's ν) and the steps. Returns (shift, front error, height error).
fn row(name: &str, run: &Run, t_max: f64) -> (f64, f64, f64) {
    let (shift, worst) = compare(&run.front, t_max);
    let h_worst = compare_height(&run.height);
    println!(
        "dam break, {name}: largest Z error {:.2} % (T 1.19 to {t_max}), time shift {shift:.3}, column height deviates by {h_worst:.3} of the initial height, largest eddy viscosity {:.1} nu, volume change {:.1e}, {} steps",
        100.0 * worst,
        run.nut_max / NU,
        run.dv,
        run.steps
    );
    (shift, worst, h_worst)
}

/// The grid and the record of the quick check: 16 cells per column width, the tank 6 columns long, to T = 3.4 (the gated run of `vof_flow.rs`).
const N: usize = 16;
const LENGTH: f64 = 6.0;
const T_MAX: f64 = 3.4;

/// What every model must do: keep the water's volume, keep the front and the column height where the record has them (within the
/// 5 % and 0.08 of the laminar run's gates, `validation/vof-dam-break/tolerances.toml`), and be on (an eddy viscosity of a few ν
/// somewhere in the water) without running away.
fn check(name: &str, run: &Run, base: (f64, f64)) {
    let (shift, worst, h_worst) = row(name, run, T_MAX);
    assert!(run.dv < 1e-9, "{name}: water volume changed by {}", run.dv);
    assert!(shift.abs() < 0.5, "{name}: time shift {shift}");
    assert!(run.nut_max > 2.0 * NU, "{name}: the model is off (largest eddy viscosity {:.2e} m2/s)", run.nut_max);
    assert!(run.nut_max < 1e-2, "{name}: the eddy viscosity is out of range ({:.2e} m2/s)", run.nut_max);
    assert!(worst < 0.055, "{name}: the front deviates {:.1} % from Martin & Moyce", 100.0 * worst);
    assert!(worst < base.0 + 0.015, "{name}: the front error {:.2} % is more than 1.5 points above the laminar run's {:.2} %", 100.0 * worst, 100.0 * base.0);
    assert!(h_worst < 0.08, "{name}: the column height deviates by {h_worst:.3} of the initial height");
}

/// The laminar run (the gate of `vof_flow.rs`) and its numbers, the baseline the models are held to.
fn laminar() -> (f64, f64) {
    let run = dam_break(N, LENGTH, T_MAX, None);
    let (_, worst, h_worst) = row("no model", &run, T_MAX);
    assert!(run.dv < 1e-9, "water volume changed by {}", run.dv);
    assert!(worst < 0.05, "the laminar front deviates {:.1} %", 100.0 * worst);
    assert!(h_worst < 0.08, "the laminar column height deviates by {h_worst:.3}");
    (worst, h_worst)
}

/// The quick check: SST-IDDES, LES (WALE) and SST-IDDES with the interface damping, 16 cells per a (about 45 s).
#[test]
fn the_dam_break_with_iddes_les_and_the_interface_damping() {
    let base = laminar();
    for (name, model, settings) in models().into_iter().filter(|m| matches!(m.0, "SST-IDDES" | "LES WALE" | "SST-IDDES with interface damping B = 10")) {
        let run = dam_break(N, LENGTH, T_MAX, Some((model, settings)));
        check(name, &run, base);
    }
}

/// Every model of the row: SST-DES, SST-DDES, SST-IDDES, LES (WALE and Smagorinsky), SST-SAS and SST-IDDES with the interface damping
/// (B = 10, the usual value, and 10000) (about 2 minutes).
#[test]
#[ignore = "about 2 minutes; the quick check runs three of the eight models"]
fn the_dam_break_with_every_scale_resolving_model() {
    let base = laminar();
    for (name, model, settings) in models() {
        let run = dam_break(N, LENGTH, T_MAX, Some((model, settings)));
        check(name, &run, base);
    }
}
