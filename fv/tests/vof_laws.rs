// SPDX-License-Identifier: AGPL-3.0-or-later
//! Temperature-dependent properties of the two fluids of a free-surface run
//! ([`fluidcraft_fv::vof::laws`]), built from case files: water's viscosity μ(T) (IAPWS 2008),
//! and conductivity and specific heat laws, in a closed tank with a warm slug of water.
//!
//! * the run is finite, the energy balance closes to round-off with a viscosity law (the
//!   viscosity does not touch the energy) and to the lag of the specific heat within a step
//!   with a specific-heat law, and the temperature stays within its initial bounds;
//! * the viscosity changes the flow: warm water (μ lower by half) slumps faster;
//! * runs without laws are the same as before (the fingerprints are in `vof_heat.rs`,
//!   `vof_turbulence_unchanged.rs`);
//! * RANS turbulence in a free-surface run takes the liquid's viscosity at each cell's
//!   temperature.
//!
//! Run with `cargo test -p fluidcraft-fv --profile fast --test vof_laws`.
#![allow(clippy::needless_range_loop)]

use fluidcraft_case::properties::Fluid;
use fluidcraft_case::property_law::PropertyLaw;
use fluidcraft_case::solver::Solver;
use fluidcraft_case::setup::{material, Material, Setup, SetupEdit};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::vof::case::free_surface_run;
use fluidcraft_fv::vof::FreeSurfaceRun;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

fn water(viscosity: bool, conductivity: bool, specific_heat: bool) -> Material {
    let mut w = material("Water").unwrap();
    if viscosity {
        w.laws.viscosity = Some(PropertyLaw::Reference { fluid: Fluid::Water });
    }
    if conductivity {
        // 0.598 W/(m K) at 293 K, rising 0.2 % per K
        w.laws.conductivity = Some(PropertyLaw::Table { points: vec![(273.0, 0.56), (373.0, 0.68)] });
    }
    if specific_heat {
        w.laws.specific_heat = Some(PropertyLaw::Table { points: vec![(273.0, 4100.0), (373.0, 4300.0)] });
    }
    w
}

/// A closed square tank, 0.1 m, 16 cells: water to 0.07 m on the left, air above, adiabatic walls.
fn tank(w: Material, turbulence: &str) -> FreeSurfaceRun {
    let mut s: Setup = serde_json::from_value(json!({
        "physics": [{"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                     "turbulence": turbulence, "gravity": [0.0, -9.81, 0.0], "initial": {"type": "calm_water", "level": 0.07},
                     "energy": {"initial_temperature": 300.0}}],
        "regions": [{"name": "Tank", "physics": "Flow", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [{"name": "Walls", "surfaces": ["left", "right", "bottom", "top"], "type": "wall", "slip": false}]}]
    }))
    .unwrap();
    s.apply(SetupEdit::AddMaterial { material: w }).unwrap();
    s.resolve();
    let mesh = BlockMesh::new_2d(16, 16, [0.0, 0.0], [0.1, 0.1], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let mut run = free_surface_run(&s, "Tank", mesh).unwrap().0;
    // a dam of warm water on the left, cool air
    run.solver.set_water(|x| x[0] < 0.05 && x[1] < 0.07);
    let m = &run.solver.m;
    let h = run.solver.heat.as_mut().unwrap();
    h.set_temperature(m, |x| if x[1] < 0.07 && x[0] < 0.05 { 330.0 + 30.0 * x[1] / 0.07 } else { 290.0 - 20.0 * x[0] });
    let alpha = run.solver.alpha.cells.clone();
    let h = run.solver.heat.as_mut().unwrap();
    h.reset_monitor(&run.solver.m, &alpha);
    run
}

fn go(run: &mut FreeSurfaceRun, steps: usize) {
    for _ in 0..steps {
        let dt = run.max_dt().unwrap();
        run.begin_step(dt).unwrap();
        run.outer_iter(&[]).unwrap();
        run.end_step().unwrap();
    }
}

fn bounds(run: &FreeSurfaceRun) -> (f64, f64) {
    let t = &run.solver.heat.as_ref().unwrap().t.cells;
    (t.iter().cloned().fold(f64::INFINITY, f64::min), t.iter().cloned().fold(f64::NEG_INFINITY, f64::max))
}

fn check_finite_and_bounded(run: &FreeSurfaceRun, lo: f64, hi: f64) {
    let s = &run.solver;
    for i in 0..2 {
        assert!(s.u[i].cells.iter().all(|v| v.is_finite()));
    }
    assert!(s.p_rgh.cells.iter().all(|v| v.is_finite()));
    for &t in &s.heat.as_ref().unwrap().t.cells {
        assert!(t.is_finite() && t >= lo - 1e-6 && t <= hi + 1e-6, "{t} outside [{lo}, {hi}]");
    }
}

#[test]
fn water_with_a_viscosity_law_runs_conserves_energy_and_flows_differently() {
    let mut with = tank(water(true, false, false), "laminar");
    let mut without = tank(water(false, false, false), "laminar");
    let (lo, hi) = bounds(&with);
    // the law is on: the mixture viscosity follows the temperature
    let (cells, _) = with.solver.law_viscosity().expect("a viscosity law");
    let (mu_lo, mu_hi) = cells.iter().fold((f64::INFINITY, 0.0f64), |(a, b), v| (a.min(*v), b.max(*v)));
    assert!(without.solver.law_viscosity().is_none());
    eprintln!("mixture viscosity {mu_lo:.3e} to {mu_hi:.3e} Pa s");
    go(&mut with, 25);
    go(&mut without, 25);
    check_finite_and_bounded(&with, lo, hi);
    let s = &with.solver;
    assert!(s.u[0].cells.iter().any(|u| u.abs() > 1e-3), "the water moved");
    let h = s.heat.as_ref().unwrap();
    let (err, rel) = h.energy_error(&s.m, &s.alpha.cells);
    assert!(rel.abs() < 1e-10, "energy error {err} J ({rel:e})");
    // the water at 330 K to 360 K has a third of the viscosity of the run's constant 1.002 mPa s
    // (IAPWS: 0.49 mPa s at 330 K): the flow differs
    let diff: f64 = (0..s.m.n_cells()).map(|c| (s.u[0].cells[c] - without.solver.u[0].cells[c]).abs()).sum();
    assert!(diff > 1e-6, "{diff}");
}

#[test]
fn water_with_conductivity_and_specific_heat_laws_conserves_its_enthalpy() {
    let mut run = tank(water(true, true, true), "laminar");
    let (lo, hi) = bounds(&run);
    go(&mut run, 25);
    check_finite_and_bounded(&run, lo, hi);
    let s = &run.solver;
    let h = s.heat.as_ref().unwrap();
    let (err, rel) = h.energy_error(&s.m, &s.alpha.cells);
    eprintln!("energy error {err:.3e} J ({rel:.2e} of the energy turned over)");
    // the specific heat is lagged within a step: the balance closes to the change of c_p over one step
    assert!(rel.abs() < 1e-3, "energy error {err} J ({rel:e})");
    // the constants' run is a different run
    let mut plain = tank(water(false, false, false), "laminar");
    go(&mut plain, 25);
    let t0 = &plain.solver.heat.as_ref().unwrap().t.cells;
    let t1 = &h.t.cells;
    let diff: f64 = t0.iter().zip(t1).map(|(a, b)| (a - b).abs()).sum();
    assert!(diff > 1e-3, "{diff}");
}

#[test]
fn rans_turbulence_in_a_free_surface_run_takes_the_liquids_viscosity_at_each_cells_temperature() {
    let on = |mut run: FreeSurfaceRun| {
        let nu = 1e-6;
        run.solver.enable_turbulence(Model::KOmegaSst, WallTreatment::AllYPlus, Inflow::from_intensity(0.3, 0.05, 10.0, nu), &[]).unwrap();
        run
    };
    let mut run = on(tank(water(true, false, false), "laminar"));
    go(&mut run, 6);
    let s = &run.solver;
    let t = s.turbulence.as_ref().expect("a RANS model");
    let local = t.local_nu.as_ref().expect("the liquid's viscosity at each temperature");
    let (lo, hi) = local.cells.iter().fold((f64::INFINITY, 0.0f64), |(a, b), v| (a.min(*v), b.max(*v)));
    eprintln!("ν of the liquid in the turbulence: {lo:.3e} to {hi:.3e} m²/s");
    assert!(lo < 0.9 * hi, "{lo} {hi}");
    assert!(t.nut().iter().all(|v| v.is_finite()));
    // without a law the turbulence has the one number
    let mut plain = on(tank(water(false, false, false), "laminar"));
    go(&mut plain, 3);
    assert!(plain.solver.turbulence.as_ref().unwrap().local_nu.is_none());
}
