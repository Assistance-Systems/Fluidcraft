// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mixture (drift-flux) model of the finite-volume solver, through the case contract.
//!
//! * batch settling in a closed column: the top of the suspension falls at the hindered
//!   settling velocity u_t (1 − α₀)^n (Kynch 1952, *A theory of sedimentation*, Trans. Faraday
//!   Soc. 48, 166–176; Richardson & Zaki 1954), the sand is conserved to round-off and its
//!   fraction stays between 0 and the packing limit;
//! * a packed sand bed under clear water, at rest, stays at rest;
//! * air bubbles from an aerator rise through a tank and leave through its degassing surface:
//!   what came in is what left plus what the tank holds, step by step, and a checkpoint restarts
//!   the run exactly;
//! * a steady run with an inlet that brings sand settles without leaving the bounds.

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::mixture::FRACTION;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

const G: f64 = 9.80665;

/// A closed 2D box `w` × `h` m of `nx` × `ny` cells with the patches left, right, bottom, top.
fn box_mesh(nx: usize, ny: usize, w: f64, h: f64, top: PatchKind) -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [w, h], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", top)
        .build()
        .unwrap()
}

/// A case of water with `mixture` in a closed box (all walls; the top a slip wall that
/// degasses when `degassing`).
fn tank(time: &str, mixture: serde_json::Value, degassing: bool) -> Setup {
    let mut walls = json!([
        {"name": "Walls", "surfaces": ["left", "right", "bottom"], "type": "wall"},
        {"name": "Surface", "surfaces": ["top"], "type": "wall", "slip": true}
    ]);
    if degassing {
        walls[1]["dispersed"] = json!({"type": "degassing"});
    }
    serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": time, "turbulence": "laminar",
                     "gravity": [0.0, -G, 0.0], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]},
                     "mixture": mixture}],
        "regions": [{"name": "Tank", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": walls}]
    }))
    .unwrap()
}

fn fraction(s: &FvSolver) -> &[f64] {
    &s.flow.scalar(FRACTION).unwrap().cells
}

/// Dispersed volume in the domain, m³.
fn held(s: &FvSolver) -> f64 {
    fraction(s).iter().zip(s.flow.m.mesh.cell_volumes()).map(|(a, v)| a * v).sum()
}

/// Batch settling of fine sand (50 µm, 10 % by volume) in a closed column: Kynch's theory
/// with the Richardson–Zaki flux says the top of the suspension is a shock that falls at
/// u_t (1 − α₀)^n with n = 4.65 at these Reynolds numbers.
#[test]
fn batch_settling_follows_kynch_and_conserves_the_sand() {
    let (h, ny) = (0.1, 50);
    let mixture = json!({"dispersed": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 5e-5, "initial": 0.1});
    let setup = tank("transient", mixture, false);
    let mut s = FvSolver::new(&setup, "Tank", box_mesh(1, ny, 0.002, h, PatchKind::Wall)).unwrap();
    // the hindered settling velocity from the case's slip law
    let phys = setup.physics.by_name("Water").unwrap();
    let mut m = phys.mixture.clone().unwrap();
    let first = m.slip(&setup, phys).unwrap();
    m.refresh(Some(&first));
    let slip = m.slip(&setup, phys).unwrap();
    let ut = slip.terminal(G);
    let n = slip.exponent.unwrap();
    assert!((n - 4.65).abs() < 1e-12, "Stokes regime: {n}");
    // Stokes' velocity with Schiller & Naumann's correction 1 + 0.15 Re^0.687 (3 % at Re 0.1)
    let stokes = (2650.0 - slip.rho_c) * G * 5e-5 * 5e-5 / (18.0 * slip.mu_c);
    let re = slip.reynolds(G);
    assert!((ut * (1.0 + 0.15 * re.powf(0.687)) / stokes - 1.0).abs() < 1e-9, "{ut} {stokes}");
    let v = ut * 0.9f64.powf(n);
    let start = held(&s);
    let (dt, steps) = (0.25, 80);
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], dt, 30, 0.0).unwrap();
        // conserved to round-off, step by step
        assert!((held(&s) / start - 1.0).abs() < 1e-12, "{} {start}", held(&s));
    }
    let a = fraction(&s);
    let packing = slip.packing;
    assert!(a.iter().all(|x| *x >= 0.0 && *x <= packing + 1e-3), "{:?}", a.iter().fold((f64::MAX, f64::MIN), |(l, u), x| (l.min(*x), u.max(*x))));
    // the top of the suspension: where the fraction crosses α₀/2, from the top down
    let dy = h / ny as f64;
    let cc = s.flow.m.mesh.cell_centres();
    let mut cells: Vec<usize> = (0..a.len()).collect();
    cells.sort_by(|p, q| cc[*q][1].partial_cmp(&cc[*p][1]).unwrap());
    let k = cells.windows(2).position(|w| a[w[0]] < 0.05 && a[w[1]] >= 0.05).unwrap();
    let (c0, c1) = (cells[k], cells[k + 1]);
    let y = cc[c0][1] + (0.05 - a[c0]) / (a[c1] - a[c0]) * (cc[c1][1] - cc[c0][1]);
    let t = dt * steps as f64;
    let exact = h - v * t;
    println!("u_t {ut:.4e} m/s, hindered {v:.4e} m/s; top of the suspension at {y:.5} m, Kynch {exact:.5} m");
    assert!((y - exact).abs() < 1.5 * dy, "top of the suspension at {y}, Kynch {exact}");
    // below it, the suspension keeps its fraction and settles with the hindered slip
    let mid = cells[cells.len() / 2];
    assert!((a[mid] - 0.1).abs() < 1e-3, "{}", a[mid]);
    let fields = s.fields();
    let slip_field = fields.cell_values(0, "Slip velocity").unwrap();
    let us = slip_field[3 * mid + 1];
    assert!((us / (-ut * 0.9f64.powf(n - 1.0)) - 1.0).abs() < 0.02, "slip {us}");
    // a bed builds up at the bottom
    assert!(a[cells[cells.len() - 1]] > 0.5, "{}", a[cells[cells.len() - 1]]);
    let names: Vec<String> = fields.names(0).into_iter().map(|f| f.name).collect();
    for f in [FRACTION, "Slip velocity", "Dispersed phase velocity", "Mixture density", "Mixture viscosity"] {
        assert!(names.iter().any(|n| n == f), "{f} missing from {names:?}");
    }
    let lines = s.report_lines();
    println!("{lines:#?}");
    assert!(lines.iter().any(|l| l.contains("Sand since the start")), "{lines:?}");
    assert!(lines.iter().any(|l| l.contains("holdup")));
}

/// A packed bed of sand under clear water drifts nowhere (the slip vanishes at the packing
/// limit and in clear water) and its weight is balanced by the pressure on the faces: the
/// water stays at rest and the bed where it is.
#[test]
fn settled_bed_under_clear_water_stays_at_rest() {
    let mixture = json!({"dispersed": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 2e-4,
                         "start": [{"region": {"type": "layer", "from": -1.0, "to": 0.04}, "fraction": 0.62}]});
    let setup = tank("transient", mixture, false);
    let mut s = FvSolver::new(&setup, "Tank", box_mesh(4, 10, 0.04, 0.1, PatchKind::Wall)).unwrap();
    let before = fraction(&s).to_vec();
    assert!(before.iter().filter(|a| **a == 0.62).count() == 16, "{before:?}");
    for _ in 0..10 {
        step_coupled(&mut s, &mut [], 0.05, 10, 0.0).unwrap();
    }
    let speed = (0..s.flow.m.n_cells()).map(|c| (0..2).map(|i| s.flow.u[i].cells[c].abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    println!("largest speed {speed:e} m/s");
    assert!(speed < 1e-9, "spurious velocity {speed}");
    let moved = fraction(&s).iter().zip(&before).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    assert!(moved < 1e-12, "the bed moved: {moved:e}");
    // the mixture density: sand and water in the bed, water above
    let rho = s.fields().cell_values(0, "Mixture density").unwrap().to_vec();
    let rho_c = s.flow.density.as_ref().unwrap().rho_ref;
    let bed = 0.62 * 2650.0 + 0.38 * rho_c;
    assert!(rho.iter().all(|r| (r - bed).abs() < 1e-9 || (r - rho_c).abs() < 1e-9), "{rho:?}");
}

/// Air bubbles of 3 mm from an aerator in the floor of a small tank rise (Ishii–Zuber drag,
/// distorted regime: about 0.23 m/s) and leave through the degassing surface. Each step what
/// came in equals what left plus what the tank gained, and a checkpoint restart continues
/// exactly.
#[test]
fn bubbles_rise_from_an_aerator_and_leave_through_the_surface() {
    let mixture = json!({"dispersed": {"type": "bubbles", "gas": "air"}, "diameter": 3e-3, "drag": {"type": "ishii_zuber"},
                         "injections": [{"name": "Aerator", "place": {"type": "zone", "shape": {"type": "box", "min": [0.04, 0.0, -1.0], "max": [0.06, 0.02, 1.0]}},
                                         "rate": {"volume_flow": 2e-6}}]});
    let setup = tank("transient", mixture, true);
    let mesh = || box_mesh(10, 15, 0.1, 0.15, PatchKind::Wall);
    let mut s = FvSolver::new(&setup, "Tank", mesh()).unwrap();
    let x = s.flow.mixture.as_ref().unwrap();
    let ut = x.terminal(G);
    assert!((0.2..0.26).contains(&ut), "distorted bubbles rise at about 0.23 m/s: {ut}");
    let rho_d = x.slip.rho_d;
    assert!((1.1..1.3).contains(&rho_d), "air at 15 °C and 1 atm: {rho_d}");
    let dt = 0.02;
    let mut injected = 0.0;
    for step in 0..40 {
        step_coupled(&mut s, &mut [], dt, 20, 0.0).unwrap();
        injected += 2e-6 * dt;
        let x = s.flow.mixture.as_ref().unwrap();
        let b = x.balance();
        assert!((b.injected / injected - 1.0).abs() < 1e-12, "step {step}: {} {injected}", b.injected);
        let error = held(&s) - (b.into_domain() - b.out_of_domain());
        assert!(error.abs() < 1e-12 * injected.max(1e-12) + 1e-18, "step {step}: balance error {error:e} of {injected:e}");
        assert!(fraction(&s).iter().all(|a| *a >= 0.0), "negative fraction");
    }
    let b = s.flow.mixture.as_ref().unwrap().balance();
    println!("in {:e} m³, out through the surface {:e} m³, held {:e} m³", b.into_domain(), b.degassing, held(&s));
    assert!(b.degassing > 0.0, "bubbles reach the surface in 0.8 s");
    // the bubbles drive the water up over the aerator
    let c = (0..s.flow.m.n_cells()).min_by(|p, q| {
        let d = |c: usize| {
            let x = s.flow.m.mesh.cell_centres()[c];
            (x[0] - 0.05).abs() + (x[1] - 0.075).abs()
        };
        d(*p).partial_cmp(&d(*q)).unwrap()
    });
    assert!(s.flow.u[1].cells[c.unwrap()] > 0.0, "the plume lifts the water");
    let lines = s.report_lines();
    println!("{lines:#?}");
    assert!(lines.iter().any(|l| l.contains("Air bubbles since the start")), "{lines:?}");
    // restart
    let mut w = Writer::new();
    w.object("fv", &s);
    let bytes = w.finish();
    let ia = step_coupled(&mut s, &mut [], dt, 20, 0.0).unwrap();
    let mut r = FvSolver::new(&setup, "Tank", mesh()).unwrap();
    Reader::new(bytes).unwrap().object("fv", &mut r).unwrap();
    let ib = step_coupled(&mut r, &mut [], dt, 20, 0.0).unwrap();
    assert_eq!(ia.outer_iters, ib.outer_iters);
    let diff = |p: &[f64], q: &[f64]| p.iter().zip(q).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    assert!(diff(&s.flow.u[1].cells, &r.flow.u[1].cells) < 1e-12);
    assert!(diff(fraction(&s), fraction(&r)) < 1e-15);
    let (ba, bb) = (s.flow.mixture.as_ref().unwrap().balance(), r.flow.mixture.as_ref().unwrap().balance());
    assert!((ba.degassing - bb.degassing).abs() < 1e-18 && (ba.injected - bb.injected).abs() < 1e-18);
}

/// A steady channel whose inlet brings 1 % sand: the run stays bounded and the sand that comes
/// in leaves or settles.
#[test]
fn steady_channel_with_sand_stays_bounded() {
    let setup: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "steady", "turbulence": "laminar",
                     "gravity": [0.0, -G, 0.0], "initial": {"type": "uniform", "velocity": [0.05, 0.0, 0.0]},
                     "mixture": {"dispersed": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 1e-4}}],
        "regions": [{"name": "Channel", "physics": "Water",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inlet", "surfaces": ["left"], "type": "inlet", "speed": 0.05, "direction": [1.0, 0.0, 0.0], "dispersed": {"type": "fraction", "value": 0.01}},
                        {"name": "Outlet", "surfaces": ["right"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["bottom", "top"], "type": "wall"}]}]
    }))
    .unwrap();
    let mesh = BlockMesh::new_2d(20, 6, [0.0, 0.0], [0.4, 0.06], 0.01)
        .side(0, "left", PatchKind::Patch)
        .side(1, "right", PatchKind::Patch)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let mut s = FvSolver::new(&setup, "Channel", mesh).unwrap();
    for _ in 0..80 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let a = fraction(&s);
    assert!(a.iter().all(|x| (0.0..=0.62 + 1e-3).contains(x)), "out of bounds");
    let x = s.flow.mixture.as_ref().unwrap();
    println!("{:?}; {:#?}", x.rates, s.report_lines());
    assert!(x.rates.inlets > 0.0);
    // the sand settles: more near the floor than near the top at the outlet end
    let cc = s.flow.m.mesh.cell_centres();
    let near = |y: f64| (0..a.len()).filter(|c| cc[*c][0] > 0.3 && (cc[*c][1] - y).abs() < 0.006).map(|c| a[c]).sum::<f64>();
    assert!(near(0.005) > near(0.055), "{} {}", near(0.005), near(0.055));
}
