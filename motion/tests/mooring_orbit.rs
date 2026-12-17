// SPDX-License-Identifier: AGPL-3.0-or-later
//! A dynamic (lumped-mass) chain whose upper end moves on a circle, against the measured maximum
//! tension of a model chain in a basin: Lindahl's (1985, Chalmers) experiment as published and
//! digitised in *Dynamically scaled model experiment of a mooring cable* (Bergdahl, Palm, Eskilsson
//! & Lindahl, J. Mar. Sci. Eng. 4(1), 5, 2016; open access, doi:10.3390/jmse4010005): table 3
//! (the chain and its static tension), table 7 (the measured mean of the maximum upper-end
//! tension for five orbit radii and six periods) and table 8 (the simulation's inputs).
//!
//! `cargo test --release -p fluidcraft-motion --test mooring_orbit -- --nocapture`

use fluidcraft_motion::mooring::dynamic::{DynamicLine, Env, Path};
use fluidcraft_motion::{v3, Vec3};
use std::f64::consts::PI;

/// Table 7: measured mean of the maximum upper-end tension, N. Rows: the periods; columns: the radii.
const PERIODS: [f64; 6] = [1.25, 1.50, 2.00, 2.50, 3.00, 3.50];
const RADII: [f64; 5] = [0.075, 0.100, 0.125, 0.150, 0.200];
const TABLE7: [[f64; 5]; 6] = [
    [42.5, 46.8, 54.1, 60.4, 70.3],
    [41.0, 45.3, 51.5, 59.0, 68.0],
    [36.0, 39.5, 47.5, 54.1, 62.3],
    [31.1, 35.4, 42.5, 49.0, 57.3],
    [29.5, 33.1, 39.3, 45.8, 54.0],
    [27.8, 31.5, 37.5, 42.5, 50.1],
];
/// Table 3: the static tension of the chain with its upper end at the centre of the orbit, N.
const STATIC_TENSION: f64 = 22.68;

/// The model chain (tables 3 and 8): 33 m, 0.0818 kg/m (0.699 N/m in water), K = EA = 10 kN, link
/// diameter 2.2 mm with the drag coefficients 2.5 (normal) and 0.5 (tangential) on it, the added-mass
/// coefficient 3.8 on the steel's cross-section (0.0818 / 7800 m²), bottom friction 0.3.
fn chain(segments: usize, zeta: f64) -> DynamicLine {
    let mut d = DynamicLine::new(33.0, segments, 0.0818, 0.699, 1.0e4);
    d.water_density = 1000.0;
    d.diameter = 0.0022;
    d.cdn = 2.5;
    d.cdt = 0.5;
    // FluidCraft puts the added mass on the hydrodynamic diameter's circle: the coefficient that gives
    // the paper's 3.8 on the steel's own cross-section
    let steel_area = 0.0818 / 7800.0;
    d.can = 3.8 * steel_area / (PI * d.diameter * d.diameter / 4.0);
    d.cat = 0.0;
    d.seabed_friction = 0.3;
    d.ba = d.ba_from_ratio(zeta);
    d
}

const ENV: Env<'static> = Env { up: Vec3::Z, anchor: Vec3 { x: 0.0, y: 0.0, z: 0.0 }, water: None };
/// The centre of the orbit: 32.554 m out from the anchor, 3.3 m above the floor (table 8).
const CENTRE: Vec3 = Vec3 { x: 32.554, y: 0.0, z: 3.3 };

/// The orbit's plane: its two unit vectors (the circle is centre + r (cos p e1 + sin p e2)), with the
/// plane turned by `tilt` radians about the chain's axis away from the vertical plane through the chain.
fn plane(tilt: f64) -> (Vec3, Vec3) {
    (v3(1.0, 0.0, 0.0), v3(0.0, tilt.sin(), tilt.cos()))
}

/// The tension at the upper end, N: the top segment's.
fn top_tension(d: &DynamicLine) -> f64 {
    *d.segment_tensions().last().unwrap()
}

/// Run the chain with its upper end circling, and give the mean over the last cycles of the maximum
/// of each cycle, N.
fn mean_max_tension(d: &mut DynamicLine, r: f64, period: f64, tilt: f64, cycles: usize, kept: usize) -> f64 {
    let (e1, e2) = plane(tilt);
    let w = 2.0 * PI / period;
    let pos = |t: f64| CENTRE + e1 * (-r * (w * t).cos()) + e2 * (r * (w * t).sin());
    let vel = |t: f64| e1 * (r * w * (w * t).sin()) + e2 * (r * w * (w * t).cos());
    let per = 100usize;
    let dt = period / per as f64;
    d.settle = true;
    d.start(&ENV, pos(0.0));
    let mut maxima = vec![];
    let mut cycle_max: f64 = 0.0;
    for s in 0..cycles * per {
        let t = s as f64 * dt;
        let path = Path { p0: pos(t), v0: vel(t), p1: pos(t + dt), v1: vel(t + dt), dt };
        d.advance(&ENV, t, &path);
        d.accept();
        assert!(!d.failed, "the line failed at t = {t}");
        cycle_max = cycle_max.max(top_tension(d));
        if (s + 1) % per == 0 {
            maxima.push(cycle_max);
            cycle_max = 0.0;
        }
    }
    let tail = &maxima[maxima.len() - kept..];
    tail.iter().sum::<f64>() / kept as f64
}

/// The chain at rest with its upper end at the centre of the orbit against the static tension
/// published with it.
#[test]
fn the_static_tension_of_the_model_chain_is_the_published_one() {
    let mut d = chain(40, 0.05);
    d.start(&ENV, CENTRE);
    let t = top_tension(&d);
    println!("static tension at the upper end {t:.2} N against {STATIC_TENSION} N (table 3), {:.2} m of the chain on the floor", d.laid(&ENV));
    assert!((t / STATIC_TENSION - 1.0).abs() < 0.03, "{t}");
}

/// One orbit of the table: period, radius, measured and computed mean maximum tension.
type Row = (f64, f64, f64, f64);

/// The 30 orbits against the table, with the mean and largest relative error and the coefficient of determination.
struct Comparison {
    rows: Vec<Row>,
    mean_abs: f64,
    max_abs: f64,
    r2: f64,
}

fn table(segments: usize, zeta: f64, tilt: f64, cycles: usize, kept: usize) -> Comparison {
    let mut rows = vec![];
    for (i, &period) in PERIODS.iter().enumerate() {
        for (j, &r) in RADII.iter().enumerate() {
            let mut d = chain(segments, zeta);
            let sim = mean_max_tension(&mut d, r, period, tilt, cycles, kept);
            rows.push((period, r, TABLE7[i][j], sim));
        }
    }
    let n = rows.len() as f64;
    let rel: Vec<f64> = rows.iter().map(|&(_, _, m, s)| s / m - 1.0).collect();
    let mean_abs = rel.iter().map(|e| e.abs()).sum::<f64>() / n;
    let max_abs = rel.iter().map(|e| e.abs()).fold(0.0, f64::max);
    let mean_m = rows.iter().map(|r| r.2).sum::<f64>() / n;
    let ss_res: f64 = rows.iter().map(|r| (r.3 - r.2).powi(2)).sum();
    let ss_tot: f64 = rows.iter().map(|r| (r.2 - mean_m).powi(2)).sum();
    Comparison { rows, mean_abs, max_abs, r2: 1.0 - ss_res / ss_tot }
}

fn print_table(c: &Comparison) {
    println!("  T (s)  r (m)  measured (N)  FluidCraft (N)  error");
    for &(t, r, m, s) in &c.rows {
        println!("  {t:5.2}  {r:5.3}  {m:11.1}  {s:13.1}  {:+6.1} %", 100.0 * (s / m - 1.0));
    }
    println!("  mean |error| {:.1} %, largest {:.1} %, R^2 {:.3}", 100.0 * c.mean_abs, 100.0 * c.max_abs, c.r2);
}

/// The 30 measured maxima of table 7 against the dynamic chain with the paper's inputs.
#[test]
fn a_circling_upper_end_gives_the_measured_maximum_tension() {
    let c = table(40, 0.05, 0.0, 16, 8);
    print_table(&c);
    // the digitised table has about 5 % of reading error (the paper): the tolerance leaves room for it
    assert!(c.mean_abs < 0.05 && c.max_abs < 0.10 && c.r2 > 0.95, "mean {}, largest {}, R^2 {}", c.mean_abs, c.max_abs, c.r2);
}

/// How the answer depends on what the experiment's report does not fix: the plane of the orbit, the
/// line's internal damping and the number of segments. Prints the sensitivity (run with --ignored).
#[test]
#[ignore]
fn sensitivity_of_the_comparison() {
    for (label, segments, zeta, tilt) in [
        ("40 seg, zeta 0.05, vertical plane", 40, 0.05, 0.0),
        ("40 seg, zeta 0.05, plane tilted 0.455 rad", 40, 0.05, 0.455),
        ("40 seg, zeta 0.05, horizontal plane", 40, 0.05, PI / 2.0),
        ("40 seg, zeta 0.0", 40, 0.0, 0.0),
        ("40 seg, zeta 0.2", 40, 0.2, 0.0),
        ("20 seg, zeta 0.05", 20, 0.05, 0.0),
        ("80 seg, zeta 0.05", 80, 0.05, 0.0),
    ] {
        let c = table(segments, zeta, tilt, 16, 8);
        println!("{label}: mean |error| {:.1} %, largest {:.1} %, R^2 {:.3}", 100.0 * c.mean_abs, 100.0 * c.max_abs, c.r2);
    }
}
