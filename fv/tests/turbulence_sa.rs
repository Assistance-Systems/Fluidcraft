// SPDX-License-Identifier: AGPL-3.0-or-later
//! Spalart–Allmaras (SA-noft2) on the zero-pressure-gradient flat plate (NASA Turbulence
//! Modeling Resource, Re = 5 million per unit length), run incompressible, against TMR's
//! incompressible SA result, with every wall treatment; and the model through the solver
//! contract.
//!
//! Meshes: the plate starting at the inlet (a block mesh), and TMR's layout with a symmetry
//! plane ahead of the plate, where the boundary layer has to turn turbulent on its own from the
//! free stream (ν̃ = 3ν). The first cell from y+ 0.25 (resolved sublayer) through the buffer
//! layer (y+ 10, 20) to the log layer (y+ 30–100, wall laws).

mod common;

use common::*;
use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::simple::Simple;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_fv::turbulence::sa::{fv1, SaWallLaw};
use fluidcraft_fv::turbulence::{Inflow, Model, WallLaw, WallTreatment};
use serde_json::json;

/// TMR incompressible SA at x = 0.97 on the finest grid (FUN3D, 545 × 385 points; SC/Tetra
/// gives 0.00272937 on the same grid), file FlatPlate/validation/cf_incomp_results_sa.dat.
const CF_TMR_SA_097: f64 = 2.729_090_163e-3;

/// CFL3D's SA C_f along the plate on the finest grid, compressible (M = 0.2), interpolated
/// linearly between the points of TMR's file FlatPlate/SA/cf_plate.dat. At x = 0.97 the
/// incompressible result above is 0.87 % higher.
const CF_CFL3D_SA: [(f64, f64); 7] = [
    (0.05, 4.182_443e-3),
    (0.1, 3.794_975e-3),
    (0.25, 3.304_159e-3),
    (0.5, 2.978_224e-3),
    (1.0, 2.694_030e-3),
    (1.5, 2.545_686e-3),
    (1.9, 2.466_903e-3),
];

/// TMR's free stream for SA, ν̃ = 3ν, as the k and ω of an [`Inflow`]: ν_t/ν = 3 f_v1(3) =
/// 0.2104 (k is TMR's k-ω value; SA only uses k/ω).
fn sa_freestream() -> Inflow {
    let k = tmr_freestream().k;
    Inflow {
        k,
        omega: k / (3.0 * fv1(3.0) * NU),
    }
}

fn solve_sa(mesh: fluidcraft_mesh::PolyMesh, treatment: WallTreatment, iterations: usize) -> Simple {
    solve_plate(mesh, Model::SpalartAllmaras, treatment, sa_freestream(), iterations)
}

/// C_f at x = 0.97, printed with the y+ of the wall cells.
fn report(name: &str, s: &Simple) -> f64 {
    let cf = cf_097(s);
    let (lo, hi, mean) = s.turbulence.as_ref().unwrap().wall.y_plus_summary(&s.m).unwrap();
    println!(
        "{name}: C_f at x = 0.97 {cf:.6} (TMR {CF_TMR_SA_097}, {:+.2} %), wall y+ {lo:.2} to {hi:.2}, mean {mean:.2}",
        percent(cf, CF_TMR_SA_097)
    );
    cf
}

/// Turbulent from close to the leading edge: C_f at x = 0.05, 0.1 and 0.25 well above the
/// laminar (Blasius) 0.664/√Re_x (a third to a sixth of the turbulent value there).
fn assert_turbulent_from_the_leading_edge(s: &Simple) {
    for x in [0.05, 0.1, 0.25] {
        let cf = cf_at(s, x);
        let laminar = 0.664 / (x / NU).sqrt();
        assert!(cf > 2.0 * laminar, "laminar at x = {x}: C_f {cf} (Blasius {laminar})");
    }
}

#[test]
fn sa_flat_plate_skin_friction() {
    // plate from the inlet, 60 × 80, y+ ≈ 1 at x = 1
    let s = solve_sa(block_plate(60, 80), WallTreatment::LowYPlus, 2500);
    let cf = report("SA, plate from the inlet, 60 × 80, low y+", &s);
    // measured +2.30 %
    assert!((cf / CF_TMR_SA_097 - 1.0).abs() < 0.035, "C_f {cf}");
}

#[test]
fn sa_flat_plate_with_a_free_leading_edge_turns_turbulent() {
    // TMR's layout, (16 + 60) × 80, y+ ≈ 1
    let s = solve_sa(tmr_mesh(16, 60, 80, 1.0), WallTreatment::LowYPlus, 2500);
    let cf = report("SA, TMR layout, 76 × 80, y+ 1, low y+", &s);
    assert_turbulent_from_the_leading_edge(&s);
    // measured +0.60 % (+1.4 % at y+ 2)
    assert!((cf / CF_TMR_SA_097 - 1.0).abs() < 0.015, "C_f {cf}");
}

#[test]
fn sa_skin_friction_at_y_plus_a_quarter() {
    let s = solve_sa(tmr_mesh(16, 60, 80, 0.25), WallTreatment::LowYPlus, 2000);
    let cf = report("SA, TMR layout, 76 × 80, y+ 0.25, low y+", &s);
    // measured +0.25 %
    assert!((cf / CF_TMR_SA_097 - 1.0).abs() < 0.01, "C_f {cf}");
    // along the plate, against the compressible CFL3D result: measured +0.6 % to +2.1 %
    for (x, reference) in CF_CFL3D_SA {
        let cf = cf_at(&s, x);
        println!(
            "  x = {x}: C_f {cf:.6} (CFL3D {reference:.6}, {:+.2} %)",
            percent(cf, reference)
        );
        assert!((cf / reference - 1.0).abs() < 0.03, "C_f {cf} at x = {x}");
    }
}

#[test]
fn sa_all_y_plus_on_fine_and_coarse_meshes() {
    // resolved sublayer: the wall cell held at κ u_τ d gives the low-y+ result
    let s = solve_sa(tmr_mesh(16, 60, 80, 1.0), WallTreatment::AllYPlus, 2500);
    let fine = report("SA, TMR layout, 76 × 80, y+ 1, all y+", &s);
    assert_turbulent_from_the_leading_edge(&s);
    // measured +0.60 %, as with low y+
    assert!((fine / CF_TMR_SA_097 - 1.0).abs() < 0.015, "C_f {fine}");
    // first cell in the log layer
    let s = solve_sa(tmr_mesh(16, 60, 30, 40.0), WallTreatment::AllYPlus, 1000);
    let coarse = report("SA, TMR layout, 76 × 30, y+ 40, all y+", &s);
    assert_turbulent_from_the_leading_edge(&s);
    assert_on_the_wall_law(&s);
    // measured +0.74 %
    assert!((coarse / CF_TMR_SA_097 - 1.0).abs() < 0.02, "C_f {coarse}");
}

/// The wall state follows SA's own law of the wall: u_t/u_τ = u+(y+) and ν_w = ν y+/u+ on
/// every wall face.
fn assert_on_the_wall_law(s: &Simple) {
    let law = SaWallLaw::new();
    let w = &s.turbulence.as_ref().unwrap().wall;
    for i in 0..w.faces.len() {
        let (ut, u_tau, yp) = (w.u_t[i], w.u_tau[i], w.y_plus[i]);
        let up = law.u_plus(yp);
        assert!(
            (ut / u_tau / up - 1.0).abs() < 1e-9,
            "face {i}: u+ {} against {up}",
            ut / u_tau
        );
        assert!((yp - w.faces[i].d * u_tau / NU).abs() <= 1e-12 * yp);
        assert!(
            (w.nu_w[i] / (NU * (yp / up).max(1.0)) - 1.0).abs() < 1e-9,
            "face {i}: ν_w {}",
            w.nu_w[i]
        );
    }
}

#[test]
fn sa_all_y_plus_in_the_buffer_layer() {
    // measured +1.53 % at y+ 20 and +4.85 % at y+ 10 (+8.3 % at y+ 5)
    for (y_plus, rows, tol) in [(20.0, 40, 0.03), (10.0, 50, 0.06)] {
        let s = solve_sa(tmr_mesh(16, 60, rows, y_plus), WallTreatment::AllYPlus, 1500);
        let cf = report(&format!("SA, TMR layout, 76 × {rows}, y+ {y_plus}, all y+"), &s);
        assert_turbulent_from_the_leading_edge(&s);
        assert_on_the_wall_law(&s);
        assert!((cf / CF_TMR_SA_097 - 1.0).abs() < tol, "C_f {cf} at y+ {y_plus}");
    }
}

#[test]
fn sa_wall_functions() {
    // measured +0.85 % at y+ 30 and +0.90 % at y+ 100 (+0.70 % at y+ 60)
    for y_plus in [30.0, 100.0] {
        let s = solve_sa(tmr_mesh(16, 60, 30, y_plus), WallTreatment::WallFunctions, 1000);
        let cf = report(&format!("SA, TMR layout, 76 × 30, y+ {y_plus}, wall functions"), &s);
        assert_turbulent_from_the_leading_edge(&s);
        assert_on_the_wall_law(&s);
        assert!((cf / CF_TMR_SA_097 - 1.0).abs() < 0.02, "C_f {cf} at y+ {y_plus}");
    }
}

fn cylinder_mesh() -> fluidcraft_mesh::PolyMesh {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/dfg_h010.msh");
    fluidcraft_mesh::gmsh::read(std::path::Path::new(path), 0.01).unwrap()
}

/// Cylinder in a channel, inflow 0.2 m/s, ν = 1e-3 m²/s, with Spalart–Allmaras.
fn cylinder_setup(time: &str, wall_treatment: &str) -> Setup {
    serde_json::from_value(json!({
        "materials": [{"name": "Test fluid", "density": 1000.0, "viscosity": 1.0}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Test fluid"}, "time": time,
                     "turbulence": "spalart_allmaras", "wall_treatment": wall_treatment, "gravity": null,
                     "initial": {"type": "uniform", "velocity": [0.2, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 0.2, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Channel walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "cylinder", "surfaces": [], "type": "wall"}]}]
    }))
    .unwrap()
}

fn max(v: &[f64]) -> f64 {
    v.iter().cloned().fold(f64::MIN, f64::max)
}

#[test]
fn sa_runs_through_the_solver_contract() {
    // steady, default (all y+) wall treatment
    let mut s = FvSolver::new(&cylinder_setup("steady", "all_y_plus"), "Channel", cylinder_mesh()).unwrap();
    assert!(s.name().contains("Spalart"), "{}", s.name());
    for _ in 0..40 {
        step_coupled(&mut s, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let fs = s.fields();
    let nt = fs.cell_values(0, "Modified turbulent viscosity").unwrap();
    assert!(nt.iter().all(|v| v.is_finite() && *v >= 0.0));
    // the automatic inflow (1 %, ν_t/ν = 10) is ν̃ = 12.05 ν; it decays downstream
    let inflow = fluidcraft_case::setup::sa_chi_for_ratio(10.0) * 1e-3;
    assert!((inflow / 1e-3 - 12.05).abs() < 0.01, "{inflow}");
    assert!(
        max(&nt) > 0.9 * inflow && max(&nt) <= inflow * (1.0 + 1e-9),
        "{} vs {inflow}",
        max(&nt)
    );
    let ratio = fs.cell_values(0, "Turbulent viscosity ratio").unwrap();
    assert!(ratio.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(fs.cell_values(0, "Turbulent kinetic energy").is_none());

    // a checkpoint carries ν̃ and the run continues exactly (with the wall laws too, see
    // fv/tests/contract.rs)
    let make = || FvSolver::new(&cylinder_setup("steady", "low_y_plus"), "Channel", cylinder_mesh()).unwrap();
    let mut a = make();
    for _ in 0..20 {
        step_coupled(&mut a, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    for x in [&mut a, &mut b] {
        step_coupled(x, &mut [], 1.0, 1, 0.0).unwrap();
    }
    let nu_tilde = |x: &FvSolver| x.flow.turbulence.as_ref().unwrap().model.nu_tilde().unwrap().to_vec();
    assert_eq!(nu_tilde(&a), nu_tilde(&b), "restart continues exactly");

    // transient
    let mut t = FvSolver::new(&cylinder_setup("transient", "all_y_plus"), "Channel", cylinder_mesh()).unwrap();
    for _ in 0..2 {
        let info = step_coupled(&mut t, &mut [], 0.05, 10, 0.0).unwrap();
        assert!(info.residuals.iter().all(|r| r.value.is_finite()), "{info:?}");
    }
    assert!(nu_tilde(&t).iter().all(|v| v.is_finite() && *v >= 0.0));
}
