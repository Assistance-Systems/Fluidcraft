// SPDX-License-Identifier: AGPL-3.0-or-later
//! The momentum convection of a DES against an exact solution that does not depend on the speed of the
//! mean flow: the Taylor–Green vortex of `les_translating_vortex.rs`, which moves with a uniform velocity.
//!
//! The hybrid scheme of a DES (Travin et al. 2000) blends central differencing with linear upwind by
//! the weight σ that the model computes: σ is 1 where the grid cannot carry the model's turbulence (an
//! attached boundary layer, laminar or irrotational flow) and small in resolved eddies. Until 2026-12-18
//! the central part of the blend was the bounded central scheme, which goes to upwind at every extremum of
//! the velocity and so damped the resolved eddies by the speed of the mean flow, as it did in an LES
//! (`les_translating_vortex.rs`); the central part is now plain central differencing.
//!
//! The box here is periodic and has no wall; the fluid starts with a turbulence of 20 % intensity and a
//! viscosity ratio of 10, so the model's eddy viscosity is about 0.01 m²/s, ten times the fluid's (the
//! blend is 0.1 to 0.25 on average in the box, from 0 in the vortex cores to 1 at the saddles between
//! them). That viscosity damps the vortex too, so the reference here is not the exact solution but the
//! same run with plain central differencing (same model, same viscosity): what a scheme loses beyond it
//! is the scheme's. 16 × 16 cells in the plane (8 per wavelength), the same time step for every speed
//! (Courant number 0.15 at the largest), BDF2 with 3 outer iterations as in an LES run.
//!
//! Measured when the bounded central part was replaced (SST-DDES; energy at the end over the exact
//! solution's, molecular viscosity only): at rest hybrid 0.729 before and 0.799 after, plain central
//! 0.851, bounded central 0.713; at 10 m/s hybrid 0.075 before and 0.425 after, plain central 0.852,
//! bounded central 0.114. What stays below plain central is the upwind part of the blend, which is the
//! blend's own doing (it takes 20 % of the weight here, and linear upwind damps with the speed too).
//! Since the coupling of pressure and velocity takes less from the eddies (`Simple::old_share`): at rest hybrid 0.798,
//! plain central 0.850, bounded central 0.714; at 10 m/s hybrid 0.462, plain central 0.855, bounded central 0.179.
//! After 0.14.0, with the whole turbulent stress and one limiter for the whole velocity (`ops::velocity_shares`): at rest hybrid 0.791,
//! plain central 0.844, bounded central 0.844; at 10 m/s hybrid 0.461, plain central 0.851, bounded central 0.505.
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::periodic::PeriodicPair;
use fluidcraft_case::scale_resolving::{DesBase, DesVariant, ScaleResolving, Statistics};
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

/// Fluid of density 1 and viscosity NU, a DES of the given base model and variant, periodic in all three
/// directions. The fluid starts with a turbulence of 20 % intensity and a viscosity ratio of 10 (the first
/// speed of the start, 1 m/s): the model's eddy viscosity (about 0.01 m²/s, ten times the fluid's) is what
/// puts the box in the LES branch of the hybrid blend, where `σ` is small: with the eddy viscosity of a
/// laminar vortex (nothing) the blend takes the box for under-resolved flow and goes to upwind at once.
fn setup(base: DesBase, variant: DesVariant) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Fluid", "density": 1.0, "viscosity": NU}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "transient", "turbulence": "des", "gravity": null,
                     "wall_treatment": "all_y_plus", "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]},
                     "initial_turbulence": {"intensity": 0.2, "viscosity_ratio": 10.0}}],
        "regions": [{"name": "Box", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": []}]
    }))
    .unwrap();
    let mut sr = ScaleResolving { des: variant, des_base: base, statistics: Statistics::Off, ..ScaleResolving::default() };
    sr.refresh();
    s.physics.0[0].scale_resolving = Some(sr);
    for (name, a, b) in [("X", "xmin", "xmax"), ("Y", "ymin", "ymax"), ("Z", "zmin", "zmax")] {
        s.apply(SetupEdit::AddPeriodic { region: "Box".into(), pair: PeriodicPair::translation(name, &[a], &[b]) }).unwrap();
    }
    s
}

/// What a run gives: the energy ½⟨|u − U|²⟩ at the start (after the projection) and at the end, the
/// largest Courant number and the mean upwind weight of the blend at the end (NaN when the model has none).
struct Run {
    e0: f64,
    e1: f64,
    courant: f64,
    sigma: f64,
}

/// The vortex moving at `shift` m/s along x, to the time `T` with the time step `dt`, with the convection
/// scheme `scheme` (`None`: the one the solver takes for a DES, the hybrid scheme).
fn run(base: DesBase, variant: DesVariant, shift: f64, dt: f64, scheme: Option<Convection>) -> Run {
    let mut s = FvSolver::new(&setup(base, variant), "Box", box_mesh()).unwrap_or_else(|e| panic!("{}", e.message));
    if let Some(c) = scheme {
        s.flow.settings.convection = c;
    } else {
        assert_eq!(s.flow.settings.convection, Convection::Hybrid, "a DES takes the hybrid scheme");
    }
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
        step_coupled(&mut s, &mut [], dt, 3, 0.0).unwrap_or_else(|e| panic!("step {step}: {}", e.message));
        if let Some((co, _)) = s.courant(dt) {
            courant = courant.max(co);
        }
    }
    for d in 0..3 {
        assert!(s.flow.u[d].cells.iter().all(|v| v.is_finite()), "the velocity is not finite at the speed {shift}");
    }
    let sigma = s.flow.turbulence.as_ref().and_then(|t| t.model.convection_blend()).map(|v| v.iter().sum::<f64>() / v.len() as f64).unwrap_or(f64::NAN);
    Run { e0, e1: energy(&s), courant, sigma }
}

/// The energy at the end over the exact solution's (molecular viscosity only): E(T)/E(0) over exp(−4 ν k² T).
fn over_exact(r: &Run) -> f64 {
    let k = WAVES * TAU / L;
    (r.e1 / r.e0) / (-4.0 * NU * k * k * T).exp()
}

/// The same time step for every speed: Courant number 0.15 at the largest speed (the velocity of the
/// vortex itself is 1 m/s).
fn time_step(max_shift: f64) -> f64 {
    0.15 * (L / N as f64) / (max_shift + 1.0)
}

/// SST-DDES at rest and at 10 m/s: the blend and the bounded central scheme against plain central differencing with the same model.
#[test]
fn the_hybrid_scheme_keeps_the_resolved_eddies_that_its_bounded_central_part_drained() {
    let shifts = [0.0, 10.0];
    let dt = time_step(*shifts.last().unwrap());
    println!("speed | hybrid (the DES's own), plain central (the reference), bounded central: E(T)/E(0) over exact; hybrid's mean upwind weight; Courant");
    let (mut ratios, mut bounded) = (Vec::new(), Vec::new());
    for &u in &shifts {
        let h = run(DesBase::KOmegaSst, DesVariant::Ddes, u, dt, None);
        let c = run(DesBase::KOmegaSst, DesVariant::Ddes, u, dt, Some(Convection::Central));
        let b = run(DesBase::KOmegaSst, DesVariant::Ddes, u, dt, Some(Convection::BoundedCentral));
        println!("SHIFT {u:5.1} | {:.4} {:.4} {:.4} | sigma {:.3} | Courant {:.2}", over_exact(&h), over_exact(&c), over_exact(&b), h.sigma, h.courant);
        assert!(h.courant < 0.25, "the Courant number {} at the speed {u}", h.courant);
        assert!(h.sigma < 0.5, "the box is in the blend's eddy-resolving branch: the mean upwind weight is {:.3}", h.sigma);
        ratios.push(over_exact(&h) / over_exact(&c));
        bounded.push(over_exact(&b) / over_exact(&c));
    }
    // at rest the blend is within 15 % of plain central; at 10 m/s it keeps more than a third of what plain central does
    // (the bounded central part gave 0.09 of it)
    assert!(ratios[0] > 0.85, "at rest the blend keeps {:.3} of what plain central differencing keeps", ratios[0]);
    assert!(ratios[1] > 0.35, "at 10 m/s the blend keeps {:.3} of what plain central differencing keeps", ratios[1]);
    // the bounded scheme (SAS has it) weighs the whole velocity at once: nothing is lost at rest, and at 10 m/s it keeps 0.59 of what plain
    // central does. Up to 0.14.0 each component had a limiter of its own, and it kept 0.84 at rest and 0.21 at 10 m/s, less than half of the blend
    assert!(bounded[0] > 0.98, "at rest the bounded scheme keeps {:.3} of what plain central differencing keeps", bounded[0]);
    assert!(bounded[1] > 0.5, "at 10 m/s the bounded scheme keeps {:.3} of what plain central differencing keeps", bounded[1]);
}

/// The other variants of the SST-based DES take the hybrid scheme too and keep the eddies at 10 m/s. (Spalart–Allmaras' DES
/// uses the same blend and the same operator; its initial turbulence gives this box almost no eddy viscosity, so the blend is
/// more upwind there (0.33 on average) and the box says nothing about the central part: it is not run.)
#[test]
fn the_other_sst_variants_keep_the_resolved_eddies_at_speed() {
    let dt = time_step(10.0);
    println!("variant | hybrid, plain central: E(T)/E(0) over exact at 10 m/s; hybrid's mean upwind weight");
    for (variant, name) in [(DesVariant::Des, "SST-DES"), (DesVariant::Iddes, "SST-IDDES")] {
        let h = run(DesBase::KOmegaSst, variant, 10.0, dt, None);
        let c = run(DesBase::KOmegaSst, variant, 10.0, dt, Some(Convection::Central));
        println!("VARIANT {name} | {:.4} {:.4} | sigma {:.3}", over_exact(&h), over_exact(&c), h.sigma);
        assert!(over_exact(&h) / over_exact(&c) > 0.35, "{name}: the blend keeps {:.3} of what plain central differencing keeps", over_exact(&h) / over_exact(&c));
    }
}
