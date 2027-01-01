// SPDX-License-Identifier: AGPL-3.0-or-later
//! The ship propeller DTMB P4119 in open water (validation case `fv-propeller-p4119`): thrust and torque against the measurements
//! at the David Taylor Model Basin.
//!
//! Three blades without skew or rake, D = 0.3048 m, NACA 66 (DTMB modified) thickness on an a = 0.8 mean line, designed for the advance
//! ratio J = V / (n D) = 0.833. The section: D. T. Valentine, "The effect of nose radius on the cavitation-inception characteristics
//! of two-dimensional hydrofoils", Naval Ship Research and Development Center, 1974, AD 785834, table 1. Chord, pitch, thickness and
//! camber along the radius: https://arxiv.org/abs/2104.13363, table 2. Measured thrust and torque coefficients K_T = T / (ρ n² D⁴) and
//! K_Q = Q / (ρ n² D⁵): the same paper and https://alichamkha.net/wp-content/uploads/2023/03/817.pdf (see the case's reference.csv).
//!
//! One blade's sector in water at 10 revolutions a second, in a frame that turns with it. The blade is cut off at 99 % of the radius,
//! where its chord closes.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test propeller_open_water -- --ignored --nocapture`.

#[path = "common/blade.rs"]
#[allow(dead_code)]
mod blade;
#[path = "common/closure.rs"]
mod closure;
#[path = "common/open_rotor.rs"]
mod open_rotor;
#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use blade::{laid_off, Blade, Curve, Fineness, P2};
use closure::Closure;
use open_rotor::Rotor;
use std::f64::consts::PI;

const D: f64 = 0.3048;
const RPS: f64 = 10.0;
const DENSITY: f64 = 998.2;

/// r/R, chord over D, pitch over D, thickness and camber over the chord.
const GEOMETRY: [[f64; 5]; 10] = [
    [0.20, 0.3200, 1.105, 0.20550, 0.01429],
    [0.30, 0.3625, 1.102, 0.15530, 0.02318],
    [0.40, 0.4048, 1.098, 0.11800, 0.02303],
    [0.50, 0.4392, 1.093, 0.09016, 0.02182],
    [0.60, 0.4610, 1.088, 0.06960, 0.02072],
    [0.70, 0.4622, 1.084, 0.05418, 0.02003],
    [0.80, 0.4347, 1.081, 0.04206, 0.01967],
    [0.90, 0.3613, 1.079, 0.03321, 0.01817],
    [0.95, 0.2775, 1.077, 0.03228, 0.01631],
    [1.00, 0.0000, 1.075, 0.03160, 0.01175],
];

/// x/c, half the thickness over the largest thickness, camber over the largest camber.
const SECTION: [[f64; 3]; 26] = [
    [0.0000, 0.0000, 0.0000],
    [0.0050, 0.0665, 0.0423],
    [0.0075, 0.0812, 0.0595],
    [0.0125, 0.1044, 0.0907],
    [0.0250, 0.1466, 0.1586],
    [0.0500, 0.2066, 0.2712],
    [0.0750, 0.2525, 0.3657],
    [0.1000, 0.2907, 0.4482],
    [0.1500, 0.3521, 0.5869],
    [0.2000, 0.4000, 0.6993],
    [0.2500, 0.4363, 0.7905],
    [0.3000, 0.4637, 0.8635],
    [0.3500, 0.4832, 0.9202],
    [0.4000, 0.4952, 0.9615],
    [0.4500, 0.5000, 0.9881],
    [0.5000, 0.4962, 1.0000],
    [0.5500, 0.4846, 0.9971],
    [0.6000, 0.4653, 0.9786],
    [0.6500, 0.4383, 0.9434],
    [0.7000, 0.4035, 0.8892],
    [0.7500, 0.3612, 0.8121],
    [0.8000, 0.3110, 0.7027],
    [0.8500, 0.2532, 0.5425],
    [0.9000, 0.1877, 0.3586],
    [0.9500, 0.1143, 0.1713],
    [1.0000, 0.0333, 0.0000],
];

/// The advance ratio the propeller was designed for, and J, K_T and 10 K_Q measured in open water.
const DESIGN: f64 = 0.833;
const MEASURED: [[f64; 3]; 4] = [[0.5, 0.285, 0.479], [DESIGN, 0.146, 0.280], [0.889, 0.130, 0.266], [1.1, 0.0314, 0.105]];

/// Runs the propeller at the advance ratio `j` on a grid with `fine` times the base grid's cells each way; gives K_T and 10 K_Q.
pub fn run(j: f64, fine: f64, most: usize, closure: Closure) -> [f64; 2] {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let half = Curve::new(&SECTION.map(|[x, t, _]| [x, t]), true);
    let mean = Curve::new(&SECTION.map(|[x, _, c]| [x, c]), false);
    let section = |x: f64, upper: bool, thick: f64, camber: f64| -> P2 {
        let (a, b) = ((x - 1e-4).max(0.0), (x + 1e-4).min(1.0));
        laid_off(x, upper, half.at(x) * thick, mean.at(x) * camber, (mean.at(b) - mean.at(a)) / (b - a) * camber)
    };
    // the chord closes like the square root of the way to the tip: a smooth curve through what it is over that
    let mut over: Vec<P2> = GEOMETRY[..9].iter().map(|g| [g[0], g[1] / (1.0 - g[0]).sqrt()]).collect();
    over.push([1.0, over[8][1] + 0.6 * (over[8][1] - over[7][1])]);
    let over = Curve::new(&over, false);
    let [pitch, thick, camber] = [2, 3, 4].map(|c| Curve::new(&GEOMETRY.map(|g| [g[0], g[c]]), false));
    let end = 0.99;
    let mut at: Vec<f64> = (0..28).map(|i| 0.2 + 0.7 * i as f64 / 28.0).collect();
    at.extend((0..=24).map(|i| 0.9 + (end - 0.9) * i as f64 / 24.0));
    let stations = at.iter().map(|&x| [0.5 * D * x, D * over.at(x) * (1.0 - x).sqrt(), (pitch.at(x) / (PI * x)).atan().to_degrees(), thick.at(x), camber.at(x)]).collect();
    let rotor = Rotor {
        blade: Blade { count: 3, stations, section: &section, hung: 0.5, at: 0.0 },
        block: Fineness { side: 2 * n(24.0), edge: 2 * n(3.0), out: n(32.0), first: 8e-6 / fine, shift: 2 * n(5.0) },
        span: n(30.0),
        beyond: n(18.0),
        above: n(10.0),
        below: n(20.0),
        hub: 0.2 / end,
        height: 0.4,
        domain: [4.0, 4.0, 7.0],
        tunnel: false,
        density: DENSITY,
        viscosity: 1.0e-6,
        rps: RPS,
        speed: j * RPS * D,
        intensity: 0.005,
        viscosity_ratio: 2.0,
        closure,
    };
    let loads = rotor.run(most, 5e-4);
    let scale = DENSITY * RPS * RPS * D.powi(4);
    let k = [loads.thrust / scale, -10.0 * loads.torque / (scale * D)];
    let want = MEASURED.iter().find(|m| m[0] == j).expect("a measured point");
    println!(
        "J {j:<5} {:7} cells {:4} iterations: K_T {:.4}, measured {:.4}; 10 K_Q {:.4}, measured {:.4}{}",
        loads.cells,
        loads.iterations,
        k[0],
        want[1],
        k[1],
        want[2],
        closure.told()
    );
    k
}

/// A grid small enough to run with the other tests: the thrust is 4 % low, the torque 5 % high.
#[test]
fn a_coarse_propeller_gives_about_the_measured_thrust_and_torque() {
    let [thrust, torque] = run(DESIGN, 0.4, 200, Closure::Sst);
    assert!((thrust / 0.146 - 1.0).abs() < 0.08, "K_T is {thrust:.3}, measured 0.146");
    assert!((torque / 0.280 - 1.0).abs() < 0.15, "10 K_Q is {torque:.3}, measured 0.280");
}

/// Runs every advance ratio measured; no coefficient may be further off than `limit`.
fn curve(fine: f64, closure: Closure, limit: f64) {
    for [j, thrust, torque] in MEASURED {
        let k = run(j, fine, 600, closure);
        assert!((k[0] - thrust).abs() < limit && (k[1] - torque).abs() < limit, "J {j}: K_T {:.3} and 10 K_Q {:.3}, measured {thrust} and {torque}", k[0], k[1]);
    }
}

#[test]
#[ignore = "minutes: 74 000 cells, four advance ratios (standard tier)"]
fn the_open_water_curve_on_74_000_cells() {
    curve(0.7, Closure::Sst, 0.03);
}

#[test]
#[ignore = "an hour: 217 000 cells, four advance ratios (full tier)"]
fn the_open_water_curve_on_217_000_cells() {
    curve(1.0, Closure::Sst, 0.03);
}

/// The curvature correction that the advisor suggests for all that turns leaves this propeller as it is.
#[test]
#[ignore = "minutes: 74 000 cells, without and with the curvature correction (standard tier)"]
fn the_curvature_correction_leaves_the_propeller_as_it_is() {
    let [plain, corrected] = [Closure::Sst, Closure::Corrected].map(|closure| run(DESIGN, 0.7, 600, closure));
    assert!((0..2).all(|i| (corrected[i] / plain[i] - 1.0).abs() < 0.01), "K_T and 10 K_Q are {plain:.4?} without the correction and {corrected:.4?} with it");
}

#[test]
#[ignore = "half an hour: 74 000 cells, four advance ratios, the curvature correction on (full tier)"]
fn the_open_water_curve_with_the_curvature_correction() {
    curve(0.7, Closure::Corrected, 0.03);
}

/// The laminar start of the blades' boundary layers lifts the thrust and lowers the torque.
#[test]
#[ignore = "minutes: 74 000 cells, without and with the transition equation (full tier)"]
fn the_transition_equation_lifts_the_thrust_and_lowers_the_torque() {
    let [plain, laminar] = [Closure::Sst, Closure::Transition].map(|closure| run(DESIGN, 0.7, 800, closure));
    assert!(laminar[0] > 1.02 * plain[0] && laminar[1] < 0.98 * plain[1], "K_T and 10 K_Q are {plain:.4?} without the equation and {laminar:.4?} with it");
}

/// The design point on three grids: what the two finest have in common is not the grid's.
#[test]
#[ignore = "half an hour: 16 000 to 217 000 cells (full tier)"]
fn the_design_point_does_not_hang_on_the_grid() {
    let [_, medium, fine] = [0.4, 0.7, 1.0].map(|fine| run(DESIGN, fine, 800, Closure::Sst));
    assert!((0..2).all(|i| (fine[i] / medium[i] - 1.0).abs() < 0.025), "K_T and 10 K_Q are {medium:.4?} on 74 000 cells and {fine:.4?} on 217 000");
}
