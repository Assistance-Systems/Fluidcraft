// SPDX-License-Identifier: AGPL-3.0-or-later
//! A disk that turns in a closed casing (validation case `fv-rotating-disk-enclosed`): the torque against the measurements of
//! J. W. Daily and R. E. Nece (1960), "Chamber dimension effects on induced flow and frictional resistance of enclosed
//! rotating disks", J. Basic Eng. 82, 217-230.
//!
//! Their moment coefficient `C_M = 2 T / (ρ ω² a⁵)` of both faces, with the gap `G = s/a` between disk and casing over the
//! disk's radius `a` and `Re = ω a²/ν`, falls into four regimes, each with a law of its own:
//!
//! | Regime | Flow | C_M |
//! |---|---|---|
//! | I | laminar, the layers on disk and casing merged | 2π / (G Re) |
//! | II | laminar, layers apart | 3.70 G^(1/10) Re^(−1/2) |
//! | III | turbulent, layers merged | 0.080 G^(−1/6) Re^(−1/4) |
//! | IV | turbulent, layers apart | 0.102 G^(1/10) Re^(−1/5) |
//!
//! The torque is that of the regime with the largest value. (Per face, as half of it, in S. Poncet, M. P. Chauve and R. Schiestel,
//! Phys. Fluids 17, 075110 (2005), arXiv:1305.2882, and in the report https://core.ac.uk/download/159151628.pdf.)
//!
//! One side of the disk and half its rim are run as a thin wedge, the rest is its mirror image: disk, rim and shaft turn
//! (or a rotating zone turns with them), the casing stands still.
//!
//! Tests that take more than a few seconds are `#[ignore]`d:
//! `cargo test --release -p fluidcraft-fv --test rotating_disk_enclosed -- --ignored --nocapture`.

#[path = "common/turned.rs"]
#[allow(dead_code)]
mod turned;

use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::PatchKind;
use serde_json::json;
use std::f64::consts::PI;
use turned::{pieces, wedge};

/// The disk's radius (m), its speed (rad/s) and the liquid's density (kg/m³); the viscosity follows from the Reynolds number.
const A: f64 = 0.25;
const OMEGA: f64 = 100.0;
const RHO: f64 = 1000.0;
/// The gap at the rim, half the disk's thickness and the shaft's radius, over the disk's radius.
const CLEARANCE: f64 = 0.0255;
const HALF: f64 = 0.025;
const SHAFT: f64 = 0.1;

/// The measured moment coefficient of both faces, and its regime.
fn daily_nece(re: f64, g: f64) -> (f64, &'static str) {
    [(2.0 * PI / (g * re), "I"), (3.70 * g.powf(0.1) * re.powf(-0.5), "II"), (0.080 * g.powf(-1.0 / 6.0) * re.powf(-0.25), "III"), (0.102 * g.powf(0.1) * re.powf(-0.2), "IV")]
        .into_iter()
        .fold((0.0, ""), |most, law| if law.0 > most.0 { law } else { most })
}

struct Case {
    re: f64,
    g: f64,
    /// k-ω SST with the first cells at y+ 1, or laminar; and with the curvature correction (SST-CC).
    turbulent: bool,
    corrected: bool,
    /// Cells along the radius, across the gap, across the gap at the rim, and along half the rim.
    cells: [usize; 4],
    /// The disk turns with a rotating zone (frozen rotor) that holds all of the liquid, and not as a turning wall.
    zone: bool,
    iterations: usize,
}

/// The moment coefficients of both faces of the disk, of the rim, and of the casing (all twice what the run's half has).
struct Moments {
    faces: f64,
    rim: f64,
    casing: f64,
    cells: usize,
    iterations: usize,
    /// How far the torque on the disk swings to each side of the mean that is given for a run that does not come to rest, as a share
    /// of it.
    swing: f64,
}

fn run(case: &Case) -> Moments {
    let &Case { re, g, turbulent, cells: [nr, nz, nc, nh], zone, .. } = case;
    let (s, nu) = (g * A, OMEGA * A * A / re);
    let (clearance, half, shaft) = (CLEARANCE * A, HALF * A, SHAFT * A);
    // the first cells: 2 % of the gap, or two wall units at the rim (their centres at y+ 1)
    let first = if turbulent { 2.0 * nu / (0.05 * OMEGA * A * (re / 1e6).powf(-0.1)) } else { 0.02 * s };
    let (along, across, rim) = (first.min(clearance / nc as f64), first.min(s / nz as f64), half / nh as f64);
    let r = pieces(shaft, &[(A, nr, 1.5 * (A - shaft) / nr as f64, along), (A + clearance, nc, along, along)]);
    let z = pieces(0.0, &[(s, nz, across, across), (s + half, nh, across.min(rim), 1.5 * rim)]);
    let names = [("disk", PatchKind::Wall), ("rim", PatchKind::Wall), ("shaft", PatchKind::Wall), ("casing", PatchKind::Wall), ("middle", PatchKind::Symmetry)];
    let (nt, angle) = (2, 4.0_f64);
    let mesh = wedge(
        &r,
        &z,
        nt,
        angle.to_radians(),
        |i, k| i < nr && k >= nz,
        &names,
        |radius, height, along_r| match along_r {
            true if radius < 1.5 * shaft => 2,
            true if radius > A + 0.5 * clearance => 3,
            true => 1,
            false if height < 0.5 * s => 3,
            false if height > s + 0.5 * half => 4,
            false => 0,
        },
    );
    let cells = mesh.n_cells();

    let rpm = OMEGA * 30.0 / PI;
    let axis = [0.0, 0.0, 1.0];
    let turning = if zone { json!({"type": "with_zone", "zone": "Rotor"}) } else { json!({"type": "rotating", "rpm": rpm, "origin": [0.0, 0.0, 0.0], "axis": axis}) };
    let zones = if zone {
        json!([{"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": axis, "radius": 2.0 * A, "length": 4.0 * A},
            "model": {"type": "rotating", "rpm": rpm}}])
    } else {
        json!([])
    };
    let wall = |name: &str, turns: bool| {
        let mut b = json!({"name": name, "surfaces": [name], "type": "wall"});
        if turns {
            b["motion"] = turning.clone();
        }
        b
    };
    // the liquid starts with 0.4 of the disk's speed, about what the core of the gap ends with
    let start = 0.4 * OMEGA;
    let setup: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Oil", "density": RHO, "viscosity": RHO * nu}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Oil"}, "time": "steady", "gravity": null,
            "turbulence": if turbulent { "k_omega_sst" } else { "laminar" },
            "curvature_correction": case.corrected.then(|| json!({})),
            "initial": {"type": "field", "velocity": [format!("{} * y / 1 s", -start), format!("{start} * x / 1 s"), "0".to_string()]},
            "initial_turbulence": {"intensity": 0.05, "viscosity_ratio": 20.0}}],
        "regions": [{"name": "Casing", "physics": "Flow",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [wall("disk", true), wall("rim", true), wall("shaft", true), wall("casing", false),
                {"name": "middle", "surfaces": ["middle"], "type": "symmetry"}],
            "periodic": [{"name": "Wedge", "side_a": ["side_a"], "side_b": ["side_b"],
                "transform": {"type": "rotation", "axis": axis, "angle": angle}}],
            "zones": zones}]
    }))
    .expect("the case");
    let mut solver = FvSolver::new(&setup, "Casing", mesh).unwrap_or_else(|e| panic!("{}", e.message));
    // The solver's own relaxation (0.6) takes four times as many iterations in the narrow gaps. With 0.95 the liquid in the widest one
    // never comes to rest, and the casing takes up 6 % less torque than the disk gives.
    solver.set_numerics(&serde_json::from_value(json!({"momentum_relaxation": 0.85, "turbulence_relaxation": 0.8})).unwrap());

    let moment = |b: &str| ReportSpec { id: b.into(), quantity: ReportQuantity::Moment { body: Some(b.into()), axis, origin: [0.0; 3] } };
    let reports = ["disk", "rim", "shaft", "casing"].map(moment);
    let scale = 2.0 * (360.0 / angle) / (0.5 * RHO * OMEGA * OMEGA * A.powi(5));
    let every = 200;
    let mut past: Vec<[f64; 4]> = vec![];
    // the disk's torque stands still from one sample to the next
    let still = |past: &[[f64; 4]]| matches!(past, [_, .., before, now] if (now[0] / before[0] - 1.0).abs() < 3e-4);
    for it in 1..=case.iterations {
        step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
        if it % every == 0 {
            let v = solver.sample(&reports);
            let now = [0, 1, 2, 3].map(|i| scale * v[i].value);
            past.push(now);
            // at rest: the casing takes the torque up as well
            if still(&past) && (now.iter().sum::<f64>() / now[0]).abs() < 0.03 {
                break;
            }
        }
    }
    // the last values, or the means over the second half of a run that swings to its end
    let last = if still(&past) { &past[past.len() - 1..] } else { &past[past.len() / 2..] };
    let [faces, rim, _, casing] = [0, 1, 2, 3].map(|i| last.iter().map(|m| m[i]).sum::<f64>() / last.len() as f64);
    let swing = last.iter().map(|m| (m[0] / faces - 1.0).abs()).fold(0.0, f64::max);
    Moments { faces: -faces, rim: -rim, casing, cells, iterations: every * past.len(), swing }
}

/// Runs the case, prints its line of the table and returns how far the torque lies from the measured one, in per cent.
fn compared(case: &Case) -> (Moments, f64) {
    let m = run(case);
    let (measured, regime) = daily_nece(case.re, case.g);
    let off = 100.0 * (m.faces / measured - 1.0);
    println!(
        "Re {:.0e} G {:<6} {:7} {:5} cells {:5} iterations: C_M {:.6}, Daily and Nece {measured:.6} ({regime}), {off:+.1} %; on the casing {:.3} of the disk's{}{}",
        case.re,
        case.g,
        if case.turbulent { "SST" } else { "laminar" },
        m.cells,
        m.iterations,
        m.faces,
        m.casing / (m.faces + m.rim),
        if case.corrected { " (with the curvature correction)" } else { "" },
        if m.swing > 0.0 {
            format!("; never at rest: means over the second half of the run, in which the disk's torque swings by ±{:.1} %", 100.0 * m.swing)
        } else {
            String::new()
        }
    );
    (m, off)
}

const COARSE: [usize; 4] = [24, 24, 8, 6];
const LAMINAR: [usize; 4] = [40, 40, 12, 10];
const TURBULENT: [usize; 4] = [48, 50, 16, 12];

#[test]
fn a_laminar_disk_takes_the_measured_torque() {
    let (m, off) = compared(&Case { re: 1e4, g: 0.115, turbulent: false, corrected: false, cells: COARSE, zone: false, iterations: 1000 });
    assert!(off.abs() < 3.0, "the torque is {off:+.1} % off");
    assert!((m.casing / (m.faces + m.rim) - 1.0).abs() < 0.02, "the casing does not take up the disk's torque");
}

/// The two descriptions differ by 0.02 % on this grid.
#[test]
fn a_disk_in_a_rotating_zone_takes_the_torque_of_a_turning_wall() {
    let case = |zone| Case { re: 1e3, g: 0.115, turbulent: false, corrected: false, cells: COARSE, zone, iterations: 600 };
    let (wall, zone) = (run(&case(false)), run(&case(true)));
    println!("C_M {:.6} with a turning wall, {:.6} in a rotating zone", wall.faces, zone.faces);
    assert!((zone.faces / wall.faces - 1.0).abs() < 1e-3);
}

/// The gaps Daily and Nece measured at, over the disk's radius.
const GAPS: [f64; 4] = [0.0255, 0.0637, 0.115, 0.217];

fn turbulent(re: f64, g: f64) -> Case {
    let [nr, nz, nc, nh] = TURBULENT;
    let nz = if re > 2e6 { 64 } else { nz };
    Case { re, g, turbulent: true, corrected: false, cells: [nr, nz, nc, nh], zone: false, iterations: 8000 }
}

#[test]
#[ignore = "minutes: eight turbulent disks (standard tier)"]
fn a_turbulent_disk_takes_the_measured_torque() {
    for (re, limit) in [(1e6, 4.0), (1e7, 8.0)] {
        for g in GAPS {
            let (_, off) = compared(&turbulent(re, g));
            assert!(off.abs() < limit, "Re {re:.0e} G {g}: the torque is {off:+.1} % off");
        }
    }
}

/// The curvature correction that the advisor suggests for all that turns.
#[test]
#[ignore = "minutes: four turbulent disks, the curvature correction on (full tier)"]
fn the_curvature_correction_keeps_the_disks_torque() {
    for g in GAPS {
        let (_, off) = compared(&Case { corrected: true, ..turbulent(1e6, g) });
        assert!(off.abs() < 4.0, "G {g}: the torque is {off:+.1} % off");
    }
}

/// Half and twice the cells each way: the torque stands still, so what is left of the difference is the model's.
#[test]
#[ignore = "minutes: a turbulent disk on three grids (full tier)"]
fn the_torque_of_a_turbulent_disk_does_not_hang_on_the_grid() {
    let on = |scale: f64| {
        let case = turbulent(1e6, 0.115);
        compared(&Case { cells: case.cells.map(|n| (n as f64 * scale) as usize), iterations: 12000, ..case }).0.faces
    };
    let [coarse, medium, fine] = [0.5, 1.0, 2.0].map(on);
    println!("half the cells {:+.2} %, twice the cells {:+.2} %", 100.0 * (coarse / medium - 1.0), 100.0 * (fine / medium - 1.0));
    assert!((fine / medium - 1.0).abs() < 0.02 && (coarse / medium - 1.0).abs() < 0.04);
}

/// The whole chart, laminar and turbulent. Near the borders between the four regimes the measurements' laws, fitted to each regime
/// by itself, leave more room.
#[test]
#[ignore = "an hour: the whole chart (full tier)"]
fn the_chart_of_daily_and_nece() {
    // (at Re 1e5 the liquid in the two wide gaps never comes to rest, not in 12 000 iterations either)
    let laminar = |re, g| Case { re, g, turbulent: false, corrected: false, cells: LAMINAR, zone: false, iterations: 4000 };
    let cases = GAPS.into_iter().flat_map(|g| [1e3, 1e4, 1e5].map(|re| laminar(re, g)).into_iter().chain([1e5, 3e5, 1e6, 3e6, 1e7].map(|re| turbulent(re, g))));
    let far: Vec<String> = cases
        .filter_map(|case| {
            let (_, off) = compared(&case);
            (off.abs() > 20.0).then(|| format!("Re {:.0e} G {}: {off:+.1} %", case.re, case.g))
        })
        .collect();
    assert!(far.is_empty(), "far from the measured torque: {far:?}");
}
