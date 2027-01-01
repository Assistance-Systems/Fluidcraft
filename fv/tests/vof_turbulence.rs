// SPDX-License-Identifier: AGPL-3.0-or-later
//! RANS turbulence in the two-phase solver: the NASA TMR flat plate (Re = 5 million per unit
//! length) run with [`TwoPhase`] filled with one fluid, time-stepped to steady state, must give
//! the skin friction of the steady single-phase solver ([`common::solve`]) and TMR's value.
//! This is the friction half of a ship's resistance.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_turbulence -- --nocapture` prints the numbers.

mod common;

use common::*;
use fluidcraft_fv::turbulence::{curvature, Model, WallTreatment};
use fluidcraft_fv::vof::inter::{Phases, Settings};
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::geom::norm;

fn plate_cf(s: &TwoPhase, x: f64) -> f64 {
    let plate = s.m.mesh.patch("plate").unwrap();
    let sf = s.m.mesh.face_areas();
    let mut v: Vec<(f64, f64)> = s
        .wall_tractions("plate")
        .iter()
        .zip(plate.faces())
        .map(|((c, _, fv), f)| (c[0], fv[0] / norm(sf[f]) / 0.5))
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let k = v.iter().position(|p| p.0 > x).unwrap();
    let (a, b) = (v[k - 1], v[k]);
    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
}

fn run(treatment: WallTreatment, mesh: fluidcraft_mesh::PolyMesh, steps: usize, dt: f64) -> TwoPhase {
    // One fluid: both phases have ρ = 1 and ν = 2e-7, so α does not matter.
    let phases = Phases {
        rho_water: 1.0,
        rho_air: 1.0,
        mu_water: NU,
        mu_air: NU,
    };
    let settings = Settings {
        phases,
        gravity: [0.0; 3],
        ..Settings::default()
    };
    let bcs = [
        (
            "inlet",
            FreeSurfaceBc::Inlet {
                velocity: [1.0, 0.0, 0.0],
                alpha: 1.0,
            },
        ),
        ("outlet", FreeSurfaceBc::Atmosphere(0.0)),
        ("plate", FreeSurfaceBc::Wall([0.0; 3])),
        ("top", FreeSurfaceBc::Slip),
        ("ahead", FreeSurfaceBc::Slip),
    ];
    let names: Vec<String> = mesh.patches().iter().map(|p| p.name.clone()).collect();
    let bcs: Vec<_> = bcs.into_iter().filter(|(n, _)| names.iter().any(|m| m == n)).collect();
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_water(|_| true);
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, tmr_freestream(), &[])
        .unwrap();
    for i in 0..steps {
        let r = s.step(dt);
        if i % 100 == 0 {
            println!(
                "step {i}: Co {:.2}, p res {:.2e}, cf {:.6}",
                r.courant,
                r.pressure_residual,
                plate_cf(&s, X_097)
            );
        }
    }
    s
}

#[test]
fn flat_plate_skin_friction_in_the_two_phase_solver() {
    let s = run(WallTreatment::LowYPlus, block_plate(60, 80), 500, 0.02);
    let cf = plate_cf(&s, X_097);
    println!(
        "TwoPhase SST low y+: C_f(0.97) = {cf:.6} (TMR {CF_TMR_SST_097}, {:+.2} %)",
        percent(cf, CF_TMR_SST_097)
    );
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.05, "C_f {cf}");
}

#[test]
fn wall_law_on_a_coarse_plate_in_the_two_phase_solver() {
    // TMR layout with y+ ≈ 40 in the wall cells, as a ship model's hull mesh has.
    let s = run(WallTreatment::AllYPlus, tmr_mesh(16, 60, 30, 40.0), 500, 0.02);
    let cf = plate_cf(&s, X_097);
    println!(
        "TwoPhase SST all y+, y+ 40: C_f(0.97) = {cf:.6} (TMR {CF_TMR_SST_097}, {:+.2} %)",
        percent(cf, CF_TMR_SST_097)
    );
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.08, "C_f {cf}");
}

/// A moving-body run redoes a time step in every outer iteration from a snapshot of its start.
/// The turbulence goes back with the rest: k, ω and ν_t (and the wall state the momentum
/// equation takes its wall viscosity from) are where they were, and the redone step gives them
/// bit for bit as the first try did. Without it the model advanced once per outer iteration.
/// So does the curvature correction, whose factor holds how the strain changed since the step before.
#[test]
fn a_step_redone_from_a_snapshot_advances_the_turbulence_once() {
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
    let state = |s: &TwoPhase| {
        let t = s.turbulence.as_ref().unwrap();
        let factor = t.curvature.as_ref().map(|c| bits(&c.factor));
        (bits(t.k().unwrap()), bits(&t.omega().unwrap()), bits(t.nut()), bits(&s.u[0].cells), factor)
    };
    for corrected in [false, true] {
        let mut s = run(WallTreatment::AllYPlus, tmr_mesh(16, 60, 30, 40.0), 25, 0.02);
        if corrected {
            let n = s.m.n_cells();
            curvature::switch_on(s.turbulence.as_mut().unwrap(), n, Some(&Default::default()), std::iter::empty());
            s.step(0.02);
            s.step(0.02);
        }
        let start = state(&s);
        let snap = s.snapshot();
        s.step(0.02);
        let first = state(&s);
        assert_ne!(first.0, start.0, "the step must change k, or the test shows nothing");
        assert_eq!(first.4 != start.4, corrected, "and the correction's factor");
        // back to the start of the step, in the turbulence too
        s.restore(&snap);
        let back = state(&s);
        assert_eq!((&back.0, &back.1, &back.2, &back.4), (&start.0, &start.1, &start.2, &start.4), "restore must put k, ω, ν_t and the factor back");
        // and the step again: the same turbulence bit for bit (it used to advance twice)
        s.step(0.02);
        let second = state(&s);
        assert_eq!(second.0, first.0, "k differs after the redone step");
        assert_eq!(second.1, first.1, "ω differs after the redone step");
        assert_eq!(second.2, first.2, "ν_t differs after the redone step");
        assert_eq!(second.3, first.3, "the velocity differs after the redone step");
        assert_eq!(second.4, first.4, "the correction's factor differs after the redone step");
    }
}
