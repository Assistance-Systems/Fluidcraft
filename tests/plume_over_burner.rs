// SPDX-License-Identifier: AGPL-3.0-or-later
//! The plume over a gas burner in still air, in a lattice Boltzmann run of the case file beside its page, against what McCaffrey
//! measured (validation case `lbm-fire-mccaffrey-plume`).

use fluidcraft::case::{field_probes, Case};
use fluidcraft::reports::Window;
use fluidcraft::tunnel::{read_for_run, TunnelCase};
use fluidcraft_case::fire::{characteristic_diameter, mccaffrey_centreline};
use std::path::Path;

/// The heat of the burner, W, and how warm the air round it is, K.
const HEAT: f64 = 57.5e3;
const AIR: f64 = 293.15;
/// How far over the middle of the burner's box, where the case has its origin, its top is, m.
const TOP: f64 = 0.075;

fn burner() -> Case {
    Case::load(&Path::new(env!("CARGO_MANIFEST_DIR")).join("validation/lbm-fire-mccaffrey-plume/burner.fluidcraft.toml")).unwrap()
}

/// The heights over the burner, m, and there how much warmer than the air the middle of the plume is, K, and how fast it rises, m/s.
fn measured() -> Vec<[f64; 3]> {
    let rows = include_str!("../validation/lbm-fire-mccaffrey-plume/reference.csv").lines().filter(|l| !l.starts_with('#')).skip(1);
    rows.map(|l| l.split(',').map(|v| v.parse().unwrap()).collect::<Vec<f64>>().try_into().unwrap()).collect()
}

/// The numbers that the runs are held against are those of McCaffrey's lines through what was measured, over the flames, and the case
/// has a burner like that with a probe at each of the heights.
#[test]
fn the_case_is_the_burner_that_was_measured() {
    let (c, was) = (burner(), measured());
    assert_eq!(was.len(), 5);
    for [z, warmer, rises] in was {
        let (speed, warm, _) = mccaffrey_centreline(HEAT, z, AIR);
        assert!((warmer / warm - 1.0).abs() < 5e-3 && (rises / speed - 1.0).abs() < 5e-3, "{z}: {warm} and {speed}");
        assert!(z / (1e-3 * HEAT).powf(0.4) > 0.197, "{z} m is among the flames");
        let probes = field_probes(&c.reports);
        let over = |p: &[f64; 3]| p[..2] == [0.0, 0.0] && (p[2] - TOP - z).abs() < 1e-9;
        assert_eq!(probes.iter().filter(|p| over(&p.at)).count(), 2, "{z}");
    }
    // (they tell the mean over as long as the runs below do)
    assert!(c.reports.iter().all(|r| r.average_over == Some(Window::LastTime(OVER))));
    let physics = &c.setup.physics.0[0];
    assert_eq!((physics.fires[0].hrr.peak(), physics.energy.as_ref().unwrap().initial_temperature), (HEAT, AIR));
    // (nearly eight cells to the length that a plume is measured by)
    let (o, star) = (c.in_lab().tunnel_opts(), characteristic_diameter(HEAT, 1.204, 1005.0, AIR, 9.81));
    assert!((8.0..8.6).contains(&(star / (0.3 / o.cells as f64))), "{star}");
}

/// How long the mean is taken over, at the end of the run, s: what the probes of the case say.
const OVER: f64 = 15.0;

/// The middle of the plume on `cells` cells across the burner, as a mean over the last fifteen of twenty seconds: the height, how much
/// warmer than the air it is, K, and how fast it rises, m/s, each over what was measured.
fn plume_on(cells: usize) -> Vec<[f64; 3]> {
    let c = burner();
    let mut o = c.in_lab().tunnel_opts();
    o.cells = cells;
    let part = read_for_run(&o, false, None).unwrap();
    let mut t = TunnelCase::new(part.mesh(), &o, false).unwrap();
    let probes = field_probes(&c.reports);
    let of: Vec<(u64, f64, bool)> = probes.iter().map(|p| (p.key, p.at[2] - TOP, p.field.name == "Temperature")).collect();
    t.set_field_probes(probes);
    // the sums over each half of that time, and how many looks there are in them: how far apart they are shows how sure the mean is
    let from = t.total_steps as f64 * t.dt - OVER;
    let mut halves = [(vec![0.0; of.len()], 0.0), (vec![0.0; of.len()], 0.0)];
    while !t.done() {
        let s = t.advance(10);
        if s.time > from {
            let (sums, looks) = &mut halves[usize::from(s.time > from + 0.5 * OVER)];
            *looks += 1.0;
            for (sum, (key, ..)) in sums.iter_mut().zip(&of) {
                *sum += s.probe(*key);
            }
        }
    }
    let at = |z: f64, warm: bool| -> [f64; 3] {
        let k = of.iter().position(|(_, at, is)| *is == warm && (at - z).abs() < 1e-9).unwrap();
        let [(first, n), (last, m)] = &halves;
        [(first[k] + last[k]) / (n + m), first[k] / n, last[k] / m]
    };
    let each = |[z, warmer, rises]: [f64; 3]| {
        let ([warm, w1, w2], [speed, u1, u2]) = (at(z, true).map(|v| v - AIR), at(z, false));
        println!(
            "lbm-fire-mccaffrey-plume, {cells} cells across the burner: {z} m over it the plume is {warm:.0} K warmer than the air ({w1:.0} and {w2:.0} in the two halves of the time; measured {warmer}) and rises at {speed:.2} m/s ({u1:.2} and {u2:.2}; measured {rises})"
        );
        [z, warm / warmer, speed / rises]
    };
    measured().into_iter().map(each).collect()
}

/// The middle of the plume on cells of 3.75 cm, 1.0 to 2.6 m over the burner.
#[test]
#[ignore = "0.25 million cells for 30 300 steps: about half an hour; `cargo xtask validate lbm-fire-mccaffrey-plume --tier full` runs it"]
fn plume_over_a_burner_as_it_was_measured() {
    for [z, warm, speed] in plume_on(8) {
        assert!((0.7..1.9).contains(&warm) && (0.8..1.5).contains(&speed), "{z} m over the burner: {warm} and {speed} times the measured");
    }
}

/// The same on cells of 2.5 cm.
#[test]
#[ignore = "0.85 million cells for 45 400 steps: two or three hours; `cargo xtask validate lbm-fire-mccaffrey-plume --tier full` runs it"]
fn the_same_on_finer_cells() {
    for [z, warm, speed] in plume_on(12) {
        assert!((0.7..1.9).contains(&warm) && (0.8..1.5).contains(&speed), "{z} m over the burner: {warm} and {speed} times the measured");
    }
}
