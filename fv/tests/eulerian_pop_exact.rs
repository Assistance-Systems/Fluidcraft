// SPDX-License-Identifier: AGPL-3.0-or-later
//! The population balance of the Eulerian model against exact solutions (validation cases
//! `eulerian-pb-smoluchowski-constant` and `eulerian-pb-breakage-constant`):
//!
//! * coalescence at a constant rate β for every pair (Smoluchowski 1917) from monodisperse bubbles:
//!   N = N₀/(1 + τ), τ = β N₀ t/2, the volume stays, the mean volume (weighted by volume) is
//!   x₀ (1 + 2τ), and Scott's (1968) number distribution n_k = N₀ τ^(k−1)/(1 + τ)^(k+1) gives the
//!   Sauter mean diameter by a sum;
//! * break-up at a constant frequency γ into two daughters with uniformly distributed volume
//!   fractions (Ziff & McGrady 1985; McCoy & Madras 2003): N = N₀ exp(γt), the volume stays, the
//!   second moment of the volumes falls as exp(−γt/3), the Sauter mean diameter as exp(−γt/5) and
//!   the bubbles that have not broken yet as exp(−γt).
//!
//! The reference numbers are read from the cases' `reference.csv`, so a number cannot drift in the
//! test without its source changing. The kernels need no turbulence, so the box is laminar and at
//! rest. The scheme is the fixed pivot technique of Kumar & Ramkrishna (1996): it keeps the
//! number and the volume of the bubbles in each coalescence event, so N and the volume have no
//! discretisation error except the explicit time step; the higher moments have the error of the
//! piecewise linear sharing of a new bubble between two classes.

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::eulerian::case::{eulerian_run, EulerianRun};
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::{json, Value};
use std::f64::consts::PI;

/// A 2-D box `w` × `h` m of `nx` × `ny` cells, walls all round.
fn closed_box(nx: usize, ny: usize, w: f64, h: f64) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap()
}

/// Still water without gravity, the Eulerian model `eulerian`, laminar, closed.
fn setup(eulerian: Value) -> Setup {
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "transient", "turbulence": "laminar",
                     "gravity": [0.0, 0.0, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}, "eulerian": eulerian}],
        "regions": [{"name": "Column", "physics": "Water", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap()
}

/// A number of a case's `reference.csv` (the third column of the row with this metric).
fn reference(case: &str, metric: &str) -> f64 {
    let path = format!("{}/../validation/{case}/reference.csv", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).skip(1) {
        let mut f = line.splitn(4, ',');
        let (_, m, v) = (f.next().unwrap(), f.next().unwrap(), f.next().unwrap());
        if m == metric {
            return v.parse().unwrap_or_else(|_| panic!("{path}: {metric}: {v}"));
        }
    }
    panic!("{path}: no row for {metric}");
}

/// Moments of the bubble volumes in the whole box (per m³ of box volume is not needed: only
/// ratios to the start are used): the number of bubbles, the dispersed volume, the second moment
/// Σ n x² and the area-like moment Σ n x^(2/3), with the number in the largest class.
#[derive(Clone, Copy, Debug)]
struct Moments {
    number: f64,
    volume: f64,
    second: f64,
    area: f64,
    top: f64,
}

fn moments(run: &EulerianRun) -> Moments {
    let pop = run.solver.pop.as_ref().unwrap();
    let vol = run.solver.m.mesh.cell_volumes();
    let nc = pop.n_classes();
    let mut m = Moments { number: 0.0, volume: 0.0, second: 0.0, area: 0.0, top: 0.0 };
    for (c, v) in vol.iter().enumerate() {
        for i in 0..nc {
            let (a, x) = (pop.frac[i][c] * v, pop.x[i]);
            m.number += a / x;
            m.volume += a;
            m.second += a * x;
            m.area += a * x.powf(-1.0 / 3.0);
            if i == nc - 1 {
                m.top += a / x;
            }
        }
    }
    m
}

impl Moments {
    /// Sauter mean diameter of the box: 6 V / (π Σ n d²) with d² = (6x/π)^(2/3).
    fn d32(&self) -> f64 {
        6.0 * self.volume / (PI * self.area * (6.0 / PI).powf(2.0 / 3.0))
    }
}

fn advance(run: &mut EulerianRun, steps: usize, dt: f64) {
    for _ in 0..steps {
        assert!(run.max_dt().unwrap() >= dt, "the run's own limit on the step is below {dt} s");
        step_coupled(run, &mut [], dt, 1, 0.0).unwrap();
    }
}

// ---------- constant coalescence kernel: Smoluchowski ----------

const D0: f64 = 2.0e-3;
const ALPHA0: f64 = 0.01;

/// A box of monodisperse bubbles of 2 mm (class 0) at a gas fraction of 0.01 that coalesce at the
/// constant rate β with β N₀ = 1/s, on `classes` classes whose volumes grow by `ratio` each.
fn smoluchowski_box(classes: usize, ratio: f64) -> EulerianRun {
    let n0 = ALPHA0 / (PI / 6.0 * D0.powi(3));
    let beta = 1.0 / n0;
    let largest = D0 * ratio.powf((classes - 1) as f64 / 3.0);
    let s = setup(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": D0, "initial": ALPHA0}],
                         "population": {"classes": classes, "smallest": D0, "largest": largest, "breakup": {"type": "none"},
                                        "coalescence": {"type": "constant", "rate": beta}}}));
    assert!(s.issues().iter().all(|i| !i.rule.starts_with("eulerian") || i.rule == "eulerian.gravity_off"), "{:?}", s.issues().iter().map(|i| i.rule.clone()).collect::<Vec<_>>());
    let (run, notes) = eulerian_run(&s, "Column", closed_box(4, 4, 0.04, 0.04)).unwrap();
    assert!(notes.iter().any(|n| n.contains("Smoluchowski")), "{notes:?}");
    run
}

/// Run to τ = `tau` (t = 2τ s) in steps of `dt` and return the moments at the end.
fn smoluchowski_to(run: &mut EulerianRun, tau: f64, dt: f64) -> Moments {
    let steps = (2.0 * tau / dt).round() as usize;
    advance(run, steps, dt);
    moments(run)
}

/// The explicit Euler recursion of dN/dt = −½ β N² with the scheme's step: what the discrete
/// system must give for the number whatever the classes are (every event loses two bubbles and
/// gains weights that add up to one).
fn euler_number(tau: f64, dt: f64) -> f64 {
    let mut n = 1.0; // N/N0, time in units of 1/(β N0)
    for _ in 0..((2.0 * tau / dt).round() as usize) {
        n -= 0.5 * n * n * dt;
    }
    n
}

#[test]
fn constant_kernel_coalescence_follows_smoluchowski() {
    let dt = 0.01;
    let mut run = smoluchowski_box(21, 2.0);
    let m0 = moments(&run);
    let x0 = PI / 6.0 * D0.powi(3);
    let (mut worst_n, mut worst_second, mut worst_d32) = (0.0f64, 0.0f64, 0.0f64);
    let mut t_done = 0.0;
    for tau in [1.0, 3.0, 10.0] {
        let m = smoluchowski_to(&mut run, tau - t_done, dt);
        t_done = tau;
        let key = |name: &str| format!("{name}_tau{tau}");
        let n_exact = reference("eulerian-pb-smoluchowski-constant", &key("number_ratio"));
        let second_exact = reference("eulerian-pb-smoluchowski-constant", &key("mean_volume_over_x0"));
        let d32_exact = reference("eulerian-pb-smoluchowski-constant", &key("sauter_over_d0"));
        let n = m.number / m0.number;
        let mean_volume = m.second / m.volume / x0;
        let d32 = m.d32() / D0;
        let e_n = n / n_exact - 1.0;
        let e_vol = m.volume / m0.volume - 1.0;
        let e_second = mean_volume / second_exact - 1.0;
        let e_d32 = d32 / d32_exact - 1.0;
        println!("tau {tau}: N/N0 {n:.6} (exact {n_exact:.6}, {:+.3} %), volume {e_vol:+.1e}, mean volume/x0 {mean_volume:.4} ({second_exact}, {:+.2} %), d32/d0 {d32:.5} ({d32_exact:.5}, {:+.2} %)", 100.0 * e_n, 100.0 * e_second, 100.0 * e_d32);
        // the number is the time integrator's alone: the same as the Euler recursion, whatever the classes
        let euler = euler_number(tau, dt);
        assert!((n / euler - 1.0).abs() < 1e-9, "tau {tau}: {n} against the Euler recursion {euler}");
        assert!(e_vol.abs() < 1e-12, "tau {tau}: the volume changed by {e_vol}");
        worst_n = worst_n.max(e_n.abs());
        worst_second = worst_second.max(e_second.abs());
        worst_d32 = worst_d32.max(e_d32.abs());
    }
    println!("worst |error|: number {:.3} %, mean volume {:.2} %, Sauter diameter {:.2} %", 100.0 * worst_n, 100.0 * worst_second, 100.0 * worst_d32);
    // dt = 0.01/(β N₀): the number within the first-order time error (measured 0.17 %), the volume-weighted mean volume
    // within what the fixed pivots with a volume ratio of 2 give (a known overshoot of the second moment, measured
    // +11 to +24 %), the Sauter diameter, which the forces use, within 2 %
    assert!(worst_n < 0.003, "{worst_n}");
    assert!(worst_second < 0.27, "{worst_second}");
    assert!(worst_d32 < 0.03, "{worst_d32}");
}

/// The number's error is that of the explicit step: it halves with the step. The classes do not
/// change it.
#[test]
fn the_number_error_of_the_coalescence_falls_with_the_step_not_with_the_classes() {
    let n_exact = reference("eulerian-pb-smoluchowski-constant", "number_ratio_tau3");
    let err = |classes: usize, ratio: f64, dt: f64| {
        let mut run = smoluchowski_box(classes, ratio);
        let m0 = moments(&run);
        let m = smoluchowski_to(&mut run, 3.0, dt);
        (m.number / m0.number / n_exact - 1.0).abs()
    };
    let (e1, e2, e3) = (err(21, 2.0, 0.02), err(21, 2.0, 0.01), err(21, 2.0, 0.005));
    let e_fine = err(40, 2.0f64.sqrt(), 0.01);
    println!("number error at tau = 3: dt 0.02 {e1:.3e}, 0.01 {e2:.3e}, 0.005 {e3:.3e}; 40 classes at dt 0.01 {e_fine:.3e}");
    assert!((e1 / e2 - 2.0).abs() < 0.15 && (e2 / e3 - 2.0).abs() < 0.15, "not first order: {e1} {e2} {e3}");
    assert!((e_fine / e2 - 1.0).abs() < 1e-6, "the classes changed the number: {e_fine} against {e2}");
}

/// Finer classes bring the higher moments closer to the exact ones.
#[test]
fn finer_classes_bring_the_second_moment_and_the_sauter_diameter_closer() {
    let x0 = PI / 6.0 * D0.powi(3);
    let second_exact = reference("eulerian-pb-smoluchowski-constant", "mean_volume_over_x0_tau3");
    let d32_exact = reference("eulerian-pb-smoluchowski-constant", "sauter_over_d0_tau3");
    let errs = |classes: usize, ratio: f64| {
        let mut run = smoluchowski_box(classes, ratio);
        let m = smoluchowski_to(&mut run, 3.0, 0.01);
        ((m.second / m.volume / x0 / second_exact - 1.0).abs(), (m.d32() / D0 / d32_exact - 1.0).abs())
    };
    let (coarse, fine) = (errs(21, 2.0), errs(40, 2.0f64.sqrt()));
    println!(
        "tau = 3: mean volume error {:.2} % (ratio 2), {:.2} % (ratio sqrt 2); Sauter diameter error {:.2} %, {:.2} %",
        100.0 * coarse.0,
        100.0 * fine.0,
        100.0 * coarse.1,
        100.0 * fine.1
    );
    assert!(fine.0 < 0.6 * coarse.0 && fine.1 < 0.6 * coarse.1, "{coarse:?} {fine:?}");
}

// ---------- constant break-up frequency, uniform daughters: McCoy & Madras ----------

const D_TOP: f64 = 6.0e-3;

/// Modified Bessel function I₁ by its series.
fn bessel_i1(z: f64) -> f64 {
    let (mut sum, mut term, mut k): (f64, f64, f64) = (0.0, 0.5 * z, 0.0);
    while term.abs() > 1e-17 * sum.abs().max(1e-300) || k < 5.0 {
        sum += term;
        k += 1.0;
        term *= 0.25 * z * z / (k * (k + 1.0));
    }
    sum
}

/// The number of bubbles in the largest class at γt = `t`, over the starting number, from the closed-form distribution
/// c(x, t) = e^(−t) [δ(x − 1) + √(2t/(−ln x)) I₁(2 √(−2 t ln x))] (x the volume over the starting volume): the
/// unbroken bubbles plus the bubbles of the continuous part, weighted by the fixed pivot's share of the largest
/// class (the hat that rises linearly from 0 at `x_low`, the volume of the next smaller class, to 1 at x = 1).
fn top_class_closed_form(t: f64, x_low: f64) -> f64 {
    let n = 4000;
    let h = (1.0 - x_low) / n as f64;
    let f = |x: f64| {
        let w = (x - x_low) / (1.0 - x_low);
        let c = if x >= 1.0 { 2.0 * t } else { (2.0 * t / -x.ln()).sqrt() * bessel_i1(2.0 * (-2.0 * t * x.ln()).sqrt()) };
        w * c
    };
    let mut sum = f(x_low) + f(1.0);
    for i in 1..n {
        sum += f(x_low + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    (-t).exp() * (1.0 + sum * h / 3.0)
}

/// Bubbles of 6 mm (the largest class) at a gas fraction of 0.02 that break at the constant
/// frequency 1/s into uniformly distributed daughters, on 40 classes over a volume range of 1e5.
fn breakage_box() -> EulerianRun {
    let smallest = D_TOP / 1.0e5f64.powf(1.0 / 3.0);
    let s = setup(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": D_TOP, "initial": 0.02}],
                         "population": {"classes": 40, "smallest": smallest, "largest": D_TOP, "breakup": {"type": "constant", "frequency": 1.0},
                                        "coalescence": {"type": "none"}}}));
    assert!(s.issues().iter().all(|i| !i.rule.starts_with("eulerian") || i.rule == "eulerian.gravity_off"), "{:?}", s.issues().iter().map(|i| i.rule.clone()).collect::<Vec<_>>());
    let (run, notes) = eulerian_run(&s, "Column", closed_box(4, 4, 0.04, 0.04)).unwrap();
    assert!(notes.iter().any(|n| n.contains("uniformly distributed daughters")), "{notes:?}");
    run
}

#[test]
fn constant_frequency_breakage_follows_mccoy_and_madras() {
    let dt = 0.005;
    let mut run = breakage_box();
    let m0 = moments(&run);
    advance(&mut run, (2.0 / dt) as usize, dt);
    let m = moments(&run);
    let case = "eulerian-pb-breakage-constant";
    let (n_exact, second_exact, d32_exact, top_exact) =
        (reference(case, "number_ratio_gt2"), reference(case, "second_moment_ratio_gt2"), reference(case, "sauter_ratio_gt2"), reference(case, "top_class_ratio_gt2"));
    // the same number from the closed-form distribution, computed here from the Bessel function (a check of the reference)
    let ratio = 1.0e5f64.powf(1.0 / 39.0);
    let top_closed_form = top_class_closed_form(2.0, 1.0 / ratio);
    assert!((top_closed_form / top_exact - 1.0).abs() < 1e-4, "reference.csv {top_exact} against the closed form {top_closed_form}");
    let (n, second, d32, top) = (m.number / m0.number, m.second / m0.second, m.d32() / m0.d32(), m.top / m0.top);
    let e_vol = m.volume / m0.volume - 1.0;
    println!(
        "gamma t = 2: N/N0 {n:.4} (exact {n_exact:.4}, {:+.2} %), M2 ratio {second:.5} ({second_exact:.5}, {:+.2} %), d32 ratio {d32:.5} ({d32_exact:.5}, {:+.2} %), top class {top:.5} ({top_exact:.5}, {:+.2} %), volume {e_vol:+.1e}",
        100.0 * (n / n_exact - 1.0),
        100.0 * (second / second_exact - 1.0),
        100.0 * (d32 / d32_exact - 1.0),
        100.0 * (top / top_exact - 1.0)
    );
    assert!(e_vol.abs() < 1e-12, "the volume changed by {e_vol}");
    // explicit Euler, 400 steps: (1 + γ dt)^400 against exp(2) is the first-order time error (−1.5 % in the number);
    // the uniform daughters are sampled at the 20 points of a 10-point Gauss rule on (0, ½) (+3.4 % in the top class)
    assert!((top / top_exact - 1.0).abs() < 0.05, "top class {top} against {top_exact}");
    assert!((n / n_exact - 1.0).abs() < 0.025, "number {n} against {n_exact}");
    assert!((second / second_exact - 1.0).abs() < 0.03, "second moment {second} against {second_exact}");
    assert!((d32 / d32_exact - 1.0).abs() < 0.01, "Sauter diameter {d32} against {d32_exact}");
}

// ---------- the new kernels leave the set-up checks and the other kernels alone ----------

#[test]
fn constant_kernels_need_no_dissipation_rate_and_the_turbulent_ones_still_do() {
    use fluidcraft_case::eulerian_pop::{Breakup, Coalescence, PopulationBalance};
    let constant = PopulationBalance { breakup: Breakup::Constant { frequency: 1.0 }, coalescence: Coalescence::Constant { rate: 1e-6 }, ..Default::default() };
    assert!(!constant.needs_dissipation());
    assert!(constant.problem(0.003).is_none());
    assert!(PopulationBalance::default().needs_dissipation());
    let bad = PopulationBalance { breakup: Breakup::Constant { frequency: -1.0 }, ..Default::default() };
    assert!(bad.problem(0.003).is_some());
    // a laminar run with only the constant kernels is not told to hold a dissipation rate
    let s = setup(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02}],
                         "population": {"breakup": {"type": "none"}, "coalescence": {"type": "constant", "rate": 1e-6}}}));
    assert!(s.issues().iter().all(|i| i.rule != "eulerian.population_laminar"));
    let s = setup(json!({"phases": [{"name": "Air", "material": {"type": "bubbles", "gas": "air"}, "diameter": 0.003, "initial": 0.02}], "population": {}}));
    assert!(s.issues().iter().any(|i| i.rule == "eulerian.population_laminar"));
}
