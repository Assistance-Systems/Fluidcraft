// SPDX-License-Identifier: AGPL-3.0-or-later
//! A model wind turbine with its blades in the grid (validation case `fv-turbine-ntnu-t1`): power and thrust against the measurements
//! in the wind tunnel of NTNU in Trondheim.
//!
//! The rotor is the one of the "Blind test" workshops on a larger hub: three blades of the NREL S826 section, D = 0.944 m. J. Bartl and
//! L. Sætran (2017), Wind Energ. Sci. 2, 55-76, https://doi.org/10.5194/wes-2-55-2017, measured the power coefficient 0.462 (± 3 %) and
//! the thrust coefficient 0.811 (± 2 %) at the tip speed ratio 6 in a stream of 11.5 m/s with 0.23 % turbulence. Chord and twist: P.-Å.
//! Krogstad, P. E. Eriksen and J. A. Melheim (2011), as in [`fluidcraft_case::blades::NTNU_BT1`]. The section: D. M. Somers (2005), The
//! S825 and S826 Airfoils, NREL/SR-500-36344, table III.
//!
//! One blade's sector in a frame that turns with it, between a hub that runs through the whole tunnel and a cylinder of the tunnel's
//! cross-section (2.71 m by 1.81 m), so the tunnel's blockage is in the result. Without nacelle and tower.
//!
//! Tests that take minutes are `#[ignore]`d: `cargo test --release -p fluidcraft-fv --test wind_turbine_blades -- --ignored --nocapture`.

#[path = "common/blade.rs"]
#[allow(dead_code)]
mod blade;
#[path = "common/closure.rs"]
#[allow(dead_code)]
mod closure;
#[path = "common/open_rotor.rs"]
#[allow(dead_code)]
mod open_rotor;
#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use blade::{numbers, table, Blade, Curve, Fineness, P2};
use closure::Closure;
use open_rotor::Rotor;
use std::f64::consts::PI;

/// The S826's sides, x and y over the chord.
const UPPER: [P2; 34] = [
    [0.0, 0.0],
    [0.00018, 0.00159],
    [0.00255, 0.00748],
    [0.00954, 0.01638],
    [0.02088, 0.02596],
    [0.03651, 0.03580],
    [0.05636, 0.04562],
    [0.08026, 0.05519],
    [0.10801, 0.06434],
    [0.13934, 0.07288],
    [0.17395, 0.08068],
    [0.21146, 0.08758],
    [0.25149, 0.09343],
    [0.29361, 0.09807],
    [0.33736, 0.10133],
    [0.38228, 0.10294],
    [0.42820, 0.10249],
    [0.47526, 0.10005],
    [0.52324, 0.09607],
    [0.57161, 0.09094],
    [0.61980, 0.08489],
    [0.66724, 0.07816],
    [0.71333, 0.07095],
    [0.75749, 0.06341],
    [0.79915, 0.05572],
    [0.83778, 0.04798],
    [0.87287, 0.04029],
    [0.90391, 0.03262],
    [0.93072, 0.02479],
    [0.95355, 0.01695],
    [0.97251, 0.00982],
    [0.98719, 0.00431],
    [0.99668, 0.00103],
    [1.0, 0.0],
];
const LOWER: [P2; 32] = [
    [0.0, 0.0],
    [0.00021, -0.00146],
    [0.00093, -0.00274],
    [0.00216, -0.00403],
    [0.00367, -0.00525],
    [0.01367, -0.01035],
    [0.02920, -0.01518],
    [0.04998, -0.01960],
    [0.07580, -0.02362],
    [0.10637, -0.02729],
    [0.14133, -0.03091],
    [0.17965, -0.03486],
    [0.21987, -0.03855],
    [0.26153, -0.04064],
    [0.30497, -0.04051],
    [0.35027, -0.03794],
    [0.39779, -0.03280],
    [0.44785, -0.02563],
    [0.50032, -0.01720],
    [0.55484, -0.00841],
    [0.61055, -0.00015],
    [0.66644, 0.00699],
    [0.72142, 0.01254],
    [0.77434, 0.01621],
    [0.82409, 0.01784],
    [0.86953, 0.01741],
    [0.90945, 0.01498],
    [0.94257, 0.01113],
    [0.96813, 0.00689],
    [0.98604, 0.00324],
    [0.99655, 0.00084],
    [1.0, 0.0],
];

/// The power and thrust coefficients measured at the tip speed ratio `tsr`, with straight lines between the points.
fn measured(tsr: f64) -> [f64; 2] {
    let curve = numbers::<3>(include_str!("../../validation/fv-turbine-ntnu-t1/power-curve.csv"));
    [1, 2].map(|i| table(&curve, tsr, i))
}

/// The rotor's radius, how much further out its hub holds the blades than on the workshops' rotor, and the hub's radius (m).
const R: f64 = 0.472;
const OUT: f64 = 0.025;
const HUB: f64 = 0.07;
const SPEED: f64 = 11.5;
const DENSITY: f64 = 1.2;

/// Runs the turbine at the tip speed ratio `tsr` on a grid with `fine` times the base grid's cells each way; gives C_P and C_T.
pub fn run(tsr: f64, fine: f64, most: usize, closure: Closure) -> [f64; 2] {
    let n = |x: f64| (x * fine).round().max(2.0) as usize;
    let (upper, lower) = (Curve::new(&UPPER, true), Curve::new(&LOWER, true));
    // a turbine's suction side faces away from the stream; the trailing edge is made 0.3 % of the chord thick
    let section = |x: f64, up: bool, _: f64, _: f64| -> P2 {
        let half = 0.0015 * x;
        [x, if up { -(lower.at(x) - half) } else { -(upper.at(x) + half) }]
    };
    let preset = (fluidcraft_case::blades::NTNU_BT1.blades)();
    let small = fluidcraft_case::blades::NTNU_BT1.radius;
    // from the first station with the section on; the round pin inside it is left out, and the first section goes on to the hub
    let mut stations: Vec<[f64; 5]> = preset.sections.iter().filter(|s| s.aerofoil == "S826").map(|s| [s.r * small + OUT, s.chord * small, s.twist, 1.0, 1.0]).collect();
    let (first, last) = (stations[0], [stations[stations.len() - 2], stations[stations.len() - 1]]);
    stations.insert(0, [HUB, first[1], first[2], 1.0, 1.0]);
    let on = |c: usize| last[1][c] + (last[1][c] - last[0][c]) * (R - last[1][0]) / (last[1][0] - last[0][0]);
    stations.push([R, on(1), on(2), 1.0, 1.0]);
    let rotor = Rotor {
        blade: Blade { count: 3, stations, section: &section, hung: 0.3, at: 0.0 },
        block: Fineness { side: 2 * n(28.0), edge: 2 * n(3.0), out: n(36.0), first: 1.0e-5 / fine, shift: 2 * n(2.0) },
        span: n(36.0),
        beyond: n(16.0),
        above: n(12.0),
        below: n(24.0),
        hub: HUB / R,
        height: 0.35,
        domain: [(2.71 * 1.81 / PI).sqrt() / R, 4.0, 10.0],
        tunnel: true,
        density: DENSITY,
        viscosity: 1.5e-5,
        rps: tsr * SPEED / (2.0 * PI * R),
        speed: SPEED,
        intensity: 0.0023,
        viscosity_ratio: 2.0,
        closure,
    };
    let loads = rotor.run(most, 5e-4);
    let push = 0.5 * DENSITY * SPEED * SPEED * PI * R * R;
    let c = [loads.torque * tsr * SPEED / R / (push * SPEED), -loads.thrust / push];
    let want = measured(tsr);
    println!(
        "tip speed ratio {tsr:<4} {:7} cells {:4} iterations: C_P {:.3}, measured {:.3}; C_T {:.3}, measured {:.3}{}",
        loads.cells,
        loads.iterations,
        c[0],
        want[0],
        c[1],
        want[1],
        closure.told()
    );
    c
}

/// No coefficient may be further off than its limit.
fn compared(tsr: f64, fine: f64, most: usize, closure: Closure, limits: [f64; 2]) -> [f64; 2] {
    let c = run(tsr, fine, most, closure);
    for (i, name) in ["C_P", "C_T"].into_iter().enumerate() {
        let want = measured(tsr)[i];
        assert!((c[i] - want).abs() < limits[i], "tip speed ratio {tsr}: {name} is {:.3}, measured {want:.3}", c[i]);
    }
    c
}

/// A grid small enough to run with the other tests. The sector gives 0.338 and 0.706 on it here, and 0.332 and 0.700 at rest. The limits were
/// 0.10 up to 0.14.0, which gave 0.372 and 0.734 at rest (0.371 and 0.734 with all three blades on the same cells, without periodic sides). The slopes, the
/// pressure's force and the weights of small and large cells have changed since. That costs power where the cells beside a blade grow as fast as here, and none
/// on 70 000 of them: 0.441 there, where 0.14.0 gave 0.433.
#[test]
fn a_coarse_turbine_gives_about_the_measured_power_and_thrust() {
    compared(6.0, 0.4, 200, Closure::Sst, [0.15, 0.15]);
}

/// With 70 000 cells the power is still 4.5 % low at the design point. (In 0.14.0 it was 7 % low there, 14 % at the ratio 8 and 37 % at 10.)
#[test]
#[ignore = "half an hour: 156 000 cells, four tip speed ratios (standard tier)"]
fn the_power_curve() {
    for tsr in [4.5, 6.0, 8.0, 10.0] {
        compared(tsr, 0.8, 2000, Closure::Sst, [0.06, 0.08]);
    }
}

/// The design point on four grids. From the third to the finest the power still rises by 1.7 % (0.465 and 0.473), and the thrust by 0.3 %.
#[test]
#[ignore = "half an hour: 19 000 to 305 000 cells (full tier)"]
fn the_design_point_does_not_hang_on_the_grid() {
    let grids = [(0.4, 800, [0.15, 0.15]), (0.6, 700, [0.05, 0.08]), (0.8, 900, [0.03, 0.05]), (1.0, 900, [0.03, 0.05])];
    let [.., medium, fine] = grids.map(|(fine, most, limits)| compared(6.0, fine, most, Closure::Sst, limits));
    assert!((0..2).all(|i| (fine[i] / medium[i] - 1.0).abs() < 0.025), "C_P and C_T are {medium:.3?} on 156 000 cells and {fine:.3?} on 305 000");
}

/// The curvature correction that the advisor suggests for all that turns leaves the design point as it is.
#[test]
#[ignore = "minutes: 70 000 cells, without and with the curvature correction (standard tier)"]
fn the_curvature_correction_leaves_the_design_point_as_it_is() {
    let [plain, corrected] = [Closure::Sst, Closure::Corrected].map(|closure| run(6.0, 0.6, 700, closure));
    assert!((0..2).all(|i| (corrected[i] / plain[i] - 1.0).abs() < 0.01), "C_P and C_T are {plain:.3?} without the correction and {corrected:.3?} with it");
}

#[test]
#[ignore = "nine minutes: 156 000 cells, the curvature correction on, where the blades begin to stall too (full tier)"]
fn the_finer_grid_with_the_curvature_correction() {
    for tsr in [4.5, 6.0] {
        compared(tsr, 0.8, 2000, Closure::Corrected, [0.06, 0.08]);
    }
}
