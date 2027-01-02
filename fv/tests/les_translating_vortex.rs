// SPDX-License-Identifier: AGPL-3.0-or-later
//! The momentum convection of an LES against an exact solution that does not depend on the speed
//! of the mean flow: a Taylor–Green vortex that moves with a uniform velocity.
//!
//! The two-dimensional Taylor–Green vortex u = sin(kx) cos(ky), v = −cos(kx) sin(ky) is an exact
//! solution of the Navier–Stokes equations in a doubly periodic box: it keeps its shape and
//! its velocity decays as exp(−2 ν k² t), so the energy decays as exp(−4 ν k² t). Add a uniform
//! velocity U along x and the same solution is carried along: seen from a frame that moves with
//! U it is the same flow (Galilean invariance), so its decay must not depend on U.
//!
//! A convection scheme whose dissipation grows with the speed of the mean flow (an upwind-type
//! scheme: the numerical viscosity is U Δx/2) fails this at once, and in a turbulent channel, a
//! wake or a boundary layer, where the mean flow is ten times the fluctuations, it drains the
//! resolved eddies. Plain central differencing, the scheme an LES takes
//! ([`fluidcraft_fv::scale_resolving::convection`]), does not. The bounded central scheme (the
//! Gamma scheme of Jasak, Weller & Gosman 1999, which this solver took for LES before) goes towards
//! upwind where the change of the velocity falls off, and a vortex that is carried along loses 43 % of its
//! energy with it (80 % up to 0.14.0, when each component had a limiter of its own, and 18 % at rest,
//! where it loses nothing now): that is measured here for the record and not asserted.
//!
//! 16 × 16 cells in the plane (8 cells per wavelength: the coarse end of what an LES resolves) and
//! 4 in the thin direction, viscosity small enough for the exact decay to be 1.6 %, the same time
//! step for every speed (Courant number 0.15 at the largest), BDF2 with 3 outer iterations as in an
//! LES run. The energy is that of the velocity relative to the frame.
//!
//! What the runs also show: the energy that even central differencing loses is the
//! pressure–velocity coupling's, not the scheme's. What the flux of a face has over the
//! interpolated velocity evens out the pressure of the cells, and takes energy from the eddies while it lasts. How long
//! that is goes by the time the flow takes through a cell (`Simple::old_share`), so the loss is 2.5 % at
//! rest at this time step and at half of it, 3.4 % at 0.02 s and 5.2 % at 0.05 s; and neither the relaxation of the
//! momentum, the linear solvers' tolerances nor the number of outer iterations touch it
//! (see `sources_of_the_loss_of_central_differencing`).
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::periodic::PeriodicPair;
use fluidcraft_case::scale_resolving::{ScaleResolving, Statistics, SubgridModel};
use fluidcraft_case::setup::{Setup, SetupEdit};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::ops::Convection;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;
use std::f64::consts::TAU;

/// Cells per side in the plane, and waves of the vortex in the box (8 cells per wavelength).
const N: usize = 16;
const WAVES: f64 = 2.0;
/// Side of the box in the plane, m.
const L: f64 = TAU;
/// Kinematic viscosity, m²/s: the exact decay of the energy over `T` is exp(−4 ν k² T) = 0.984.
const NU: f64 = 1.0e-3;
/// Time of the run, s: about two turnovers of the vortex (k times the velocity amplitude is 2 1/s).
const T: f64 = 1.0;

fn box_mesh() -> PolyMesh {
    let h = L / N as f64;
    BlockMesh::new([N, N, 4], [0.0; 3], [L, L, 4.0 * h])
        .side(0, "xmin", PatchKind::Patch)
        .side(1, "xmax", PatchKind::Patch)
        .side(2, "ymin", PatchKind::Patch)
        .side(3, "ymax", PatchKind::Patch)
        .side(4, "zmin", PatchKind::Patch)
        .side(5, "zmax", PatchKind::Patch)
        .build()
        .unwrap()
}

/// Water-like fluid of density 1 and viscosity NU, LES with a subgrid constant too small to matter
/// (the scheme alone), periodic in all three directions.
fn setup() -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": NU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "les", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
        "regions": [{"name": "Box", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": []}]
    }))
    .unwrap();
    let mut sr = ScaleResolving { subgrid: SubgridModel::Smagorinsky, statistics: Statistics::Off, ..ScaleResolving::default() };
    sr.refresh();
    sr.constant.set(1.0e-6);
    s.physics.0[0].scale_resolving = Some(sr);
    for (name, a, b) in [("X", "xmin", "xmax"), ("Y", "ymin", "ymax"), ("Z", "zmin", "zmax")] {
        s.apply(SetupEdit::AddPeriodic { region: "Box".into(), pair: PeriodicPair::translation(name, &[a], &[b]) }).unwrap();
    }
    s
}

/// What a run changes in the solver's own choices (the diagnostic below varies them; the tests
/// below take the solver's own).
#[derive(Clone, Copy, Default)]
struct Tweak {
    /// Relative tolerance of the pressure and of the momentum solves.
    pressure_tol: Option<f64>,
    momentum_tol: Option<f64>,
    /// Outer iterations per step (3).
    outer: Option<usize>,
    /// Momentum under-relaxation.
    alpha_u: Option<f64>,
}

/// What a run gives: the energy ½⟨|u − U|²⟩ at the start (after the projection) and at the end,
/// and the largest Courant number.
struct Run {
    e0: f64,
    e1: f64,
    courant: f64,
}

/// The vortex moving at `shift` m/s along x, to the time `T` with the time step `dt`, with the
/// convection scheme `scheme` (`None`: the one the solver takes for an LES).
fn run(shift: f64, dt: f64, scheme: Option<Convection>) -> Run {
    run_with(shift, dt, scheme, Tweak::default())
}

fn run_with(shift: f64, dt: f64, scheme: Option<Convection>, tweak: Tweak) -> Run {
    let mut s = FvSolver::new(&setup(), "Box", box_mesh()).unwrap_or_else(|e| panic!("{}", e.message));
    if let Some(c) = scheme {
        s.flow.settings.convection = c;
    }
    if let Some(t) = tweak.pressure_tol {
        s.flow.linear.pressure.rel_tol = t;
    }
    if let Some(t) = tweak.momentum_tol {
        s.flow.linear.momentum.rel_tol = t;
    }
    if let Some(a) = tweak.alpha_u {
        s.flow.settings.alpha_u = a;
    }
    let outer = tweak.outer.unwrap_or(3);
    let k = WAVES * TAU / L;
    s.flow.set_velocity(|x| [shift + (k * x[0]).sin() * (k * x[1]).cos(), -(k * x[0]).cos() * (k * x[1]).sin(), 0.0]);
    s.flow.potential_start();
    let energy = |s: &FvSolver| {
        let u = &s.flow.u;
        let n = u[0].cells.len();
        (0..n).map(|c| 0.5 * ((u[0].cells[c] - shift).powi(2) + u[1].cells[c].powi(2) + u[2].cells[c].powi(2))).sum::<f64>() / n as f64
    };
    let e0 = energy(&s);
    let mut courant = 0.0f64;
    let steps = (T / dt).round() as usize;
    for step in 1..=steps {
        step_coupled(&mut s, &mut [], dt, outer, 0.0).unwrap_or_else(|e| panic!("step {step}: {}", e.message));
        if let Some((co, _)) = s.courant(dt) {
            courant = courant.max(co);
        }
    }
    for d in 0..3 {
        assert!(s.flow.u[d].cells.iter().all(|v| v.is_finite()), "the velocity is not finite at the speed {shift}");
    }
    Run { e0, e1: energy(&s), courant }
}

/// The energy at the end over the exact solution's: E(T)/E(0) over exp(−4 ν k² T).
fn over_exact(r: &Run) -> f64 {
    let k = WAVES * TAU / L;
    (r.e1 / r.e0) / (-4.0 * NU * k * k * T).exp()
}

/// The same time step for every speed: Courant number 0.15 at the largest speed (the velocity of the
/// vortex itself is 1 m/s).
fn time_step(max_shift: f64) -> f64 {
    0.15 * (L / N as f64) / (max_shift + 1.0)
}

#[test]
fn the_vortex_decays_as_the_exact_solution_whatever_uniform_velocity_is_added() {
    let shifts = [0.0, 10.0];
    let dt = time_step(*shifts.last().unwrap());
    println!("exact: the energy falls to {:.4} of its start; dt {dt:.5} s, {} steps", (-4.0 * NU * (WAVES * TAU / L).powi(2) * T).exp(), (T / dt).round());
    println!("speed | E(T)/E(0) over exact, Courant: the LES's own scheme (asserted) | bounded central, the scheme of an LES before (not asserted)");
    let mut own = Vec::new();
    for &u in &shifts {
        let c = run(u, dt, None);
        let b = run(u, dt, Some(Convection::BoundedCentral));
        println!("SHIFT {u:5.1} | {:.4}, {:.2} | {:.4}, {:.2}", over_exact(&c), c.courant, over_exact(&b), b.courant);
        assert!(c.courant < 0.25, "the Courant number {} at the speed {u}", c.courant);
        assert!((over_exact(&c) - 1.0).abs() < 0.05, "the LES's convection at the speed {u} m/s: the energy is {:.4} of the exact solution's", over_exact(&c));
        own.push(over_exact(&c));
    }
    // Galilean invariance: the speed changes the decay by less than 2 % of the energy
    let spread = own.iter().cloned().fold(f64::MIN, f64::max) - own.iter().cloned().fold(f64::MAX, f64::min);
    assert!(spread < 0.02, "the decay depends on the speed of the frame by {spread:.4} of the energy: {own:?}");
}

/// What the coupling of pressure and velocity takes from the vortex at the longer steps an LES is run with. Up to
/// 0.13.0 a tenth of what a face's flux has over the interpolated velocity went away in every step (four tenths when the momentum
/// is relaxed by 0.6), and a vortex at rest lost 8 % of its energy in the steps of 0.02 s here and 13 % in those of 0.05 s. Now it
/// lasts for a share of the time the flow takes through a cell, whatever the step and the relaxation.
#[test]
fn the_vortex_keeps_its_energy_at_longer_steps_whatever_the_relaxation() {
    for (shift, dt) in [(0.0, 0.02), (0.0, 0.05), (1.0, 0.02), (1.0, 0.05)] {
        let left = [0.9, 0.6].map(|alpha| over_exact(&run_with(shift, dt, None, Tweak { alpha_u: Some(alpha), outer: Some(8), ..Tweak::default() })));
        println!("at {shift} m/s in steps of {dt} s: {left:.4?} of the exact energy, relaxed by 0.9 and 0.6");
        let least = if dt < 0.03 { 0.96 } else { 0.935 };
        assert!(left.iter().all(|x| (least..1.0).contains(x)), "at {shift} m/s in steps of {dt} s the vortex keeps {left:.4?} of the exact energy");
        assert!((left[0] - left[1]).abs() < 0.005, "at {shift} m/s in steps of {dt} s what the vortex keeps depends on the relaxation: {left:.4?}");
    }
}

/// The scheme an LES takes is plain central differencing (what the run above exercises), for both
/// subgrid models the case file offers on the device and on the CPU.
#[test]
fn an_les_takes_central_differencing() {
    let s = FvSolver::new(&setup(), "Box", box_mesh()).unwrap_or_else(|e| panic!("{}", e.message));
    assert_eq!(s.flow.settings.convection, Convection::Central);
}

/// Where the energy that central differencing loses at rest comes from, and what the speed adds (not asserted):
/// the linear solvers' tolerances, the outer iterations, the under-relaxation and the time step.
///
/// `cargo test --release -p fluidcraft-fv --test les_translating_vortex sources -- --ignored --nocapture`
#[test]
#[ignore = "diagnostic: about a minute"]
fn sources_of_the_loss_of_central_differencing() {
    let dt0 = time_step(10.0);
    let tight = Some(1.0e-10);
    let cases: [(&str, f64, Tweak); 9] = [
        ("solver's own", dt0, Tweak::default()),
        ("pressure tolerance 1e-4", dt0, Tweak { pressure_tol: Some(1e-4), ..Tweak::default() }),
        ("pressure tolerance 1e-10", dt0, Tweak { pressure_tol: tight, ..Tweak::default() }),
        ("momentum tolerance 1e-10", dt0, Tweak { momentum_tol: tight, ..Tweak::default() }),
        ("both tolerances 1e-10", dt0, Tweak { pressure_tol: tight, momentum_tol: tight, ..Tweak::default() }),
        ("both 1e-10, 6 outer iterations", dt0, Tweak { pressure_tol: tight, momentum_tol: tight, outer: Some(6), ..Tweak::default() }),
        ("both 1e-10, alpha_u 1", dt0, Tweak { pressure_tol: tight, momentum_tol: tight, alpha_u: Some(1.0), ..Tweak::default() }),
        ("both 1e-10, half the time step", 0.5 * dt0, Tweak { pressure_tol: tight, momentum_tol: tight, ..Tweak::default() }),
        ("6 outer iterations only", dt0, Tweak { outer: Some(6), ..Tweak::default() }),
    ];
    println!("case | E(T)/E(0) over exact at the speeds 0, 5, 10 m/s");
    for (label, dt, tweak) in cases {
        let r: Vec<f64> = [0.0, 5.0, 10.0].iter().map(|&u| over_exact(&run_with(u, dt, Some(Convection::Central), tweak))).collect();
        println!("SOURCES {label} | {:.4} {:.4} {:.4}", r[0], r[1], r[2]);
    }
}
