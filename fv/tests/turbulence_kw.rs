// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wilcox's 2006 k-ω model on the zero-pressure-gradient flat plate (NASA Turbulence Modeling
//! Resource, TMR, Re = 5 million per unit length), run incompressible, with all three wall
//! treatments.
//!
//! TMR has no incompressible Wilcox2006 results. The reference is CFL3D's compressible (M = 0.2)
//! C_f at x = 0.97 on the finest grid; FUN3D gives 0.1 % more. For SST and Spalart–Allmaras the
//! incompressible codes come out about 1 % above the compressible ones.

mod common;

use common::*;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_mesh::PolyMesh;

/// TMR, Wilcox2006 (run as "Wilcox2006-klim-m"), CFL3D, x = 0.970084, 545 × 385 grid.
const CF_TMR_W06_097: f64 = 2.715_104_73e-3;

/// C_f at x = 0.97 of a converged, turbulent plate.
fn cf(mesh: PolyMesh, treatment: WallTreatment, inflow: Inflow, iterations: usize) -> f64 {
    let s = solve_plate(mesh, Model::KOmega, treatment, inflow, iterations);
    let t = s.turbulence.as_ref().unwrap();
    let (_, _, y_plus) = t.wall.y_plus_summary(&s.m).unwrap();
    let cf = cf_097(&s);
    println!(
        "C_f at x = 0.97: {cf:.6} (TMR {CF_TMR_W06_097}, {:+.2} %), mean y+ {y_plus:.2}",
        percent(cf, CF_TMR_W06_097)
    );
    cf
}

fn rel(cf: f64) -> f64 {
    (cf / CF_TMR_W06_097 - 1.0).abs()
}

#[test]
fn flat_plate_skin_friction() {
    // plate from the inlet, 60 × 80, y+ ≈ 1 at x = 1: measured −1.9 %
    let c = cf(block_plate(60, 80), WallTreatment::LowYPlus, tmr_freestream(), 2500);
    assert!(rel(c) < 0.03, "C_f {c}");
}

#[test]
fn free_leading_edge_turns_turbulent_whatever_the_free_stream_omega() {
    // TMR's layout, 76 × 80, y+ ≈ 1: measured −2.8 %
    let c = cf(
        tmr_mesh(16, 60, 80, 1.0),
        WallTreatment::LowYPlus,
        tmr_freestream(),
        2500,
    );
    assert!(rel(c) < 0.04, "C_f {c}");
    // ten times TMR's free-stream ω (ν_t/ν = 0.0009 instead of 0.009): measured −0.27 %
    let high = Inflow {
        omega: 10.0 * tmr_freestream().omega,
        ..tmr_freestream()
    };
    let c10 = cf(tmr_mesh(16, 60, 80, 1.0), WallTreatment::LowYPlus, high, 2500);
    assert!((c10 / c - 1.0).abs() < 0.01, "C_f {c10} against {c}");
}

#[test]
fn low_free_stream_omega() {
    // a hundredth of TMR's free-stream ω (ν_t/ν = 0.9), the direction that shows up Wilcox's
    // 1988 model: measured −1.4 %, +1.4 % from TMR's free stream (the 1988 constants on the
    // same mesh: +7.9 %, +7.0 % from TMR's free stream; ten times ω changes either by < 0.5 %)
    let low = Inflow {
        omega: 0.01 * tmr_freestream().omega,
        ..tmr_freestream()
    };
    let c = cf(tmr_mesh(16, 60, 80, 1.0), WallTreatment::LowYPlus, low, 2500);
    assert!(rel(c) < 0.04, "C_f {c}");
}

#[test]
fn fine_first_cell() {
    // TMR's layout at y+ 0.25: measured −0.6 %
    let c = cf(
        tmr_mesh(16, 60, 80, 0.25),
        WallTreatment::LowYPlus,
        tmr_freestream(),
        2000,
    );
    assert!(rel(c) < 0.02, "C_f {c}");
}

#[test]
fn all_y_plus_resolves_the_sublayer_on_a_fine_mesh() {
    // y+ 1: the low-Reynolds treatment (measured −2.8 %, low y+'s result to four digits)
    let c = cf(
        tmr_mesh(16, 60, 80, 1.0),
        WallTreatment::AllYPlus,
        tmr_freestream(),
        2500,
    );
    assert!(rel(c) < 0.04, "C_f {c}");
}

#[test]
fn all_y_plus_on_coarse_meshes() {
    // first cell centre in the buffer layer (y+ 10, measured −2.7 %) and in the log layer
    // (y+ 40, measured +0.6 %)
    for (rows, y_plus, tol) in [(50, 10.0, 0.04), (30, 40.0, 0.03)] {
        let c = cf(
            tmr_mesh(16, 60, rows, y_plus),
            WallTreatment::AllYPlus,
            tmr_freestream(),
            1500,
        );
        assert!(rel(c) < tol, "y+ {y_plus}: C_f {c}");
    }
}

#[test]
fn wall_functions() {
    // y+ 40 (measured +0.9 %) and y+ 100 (measured +2.8 %)
    for (rows, y_plus, tol) in [(30, 40.0, 0.03), (25, 100.0, 0.05)] {
        let c = cf(
            tmr_mesh(16, 60, rows, y_plus),
            WallTreatment::WallFunctions,
            tmr_freestream(),
            1500,
        );
        assert!(rel(c) < tol, "y+ {y_plus}: C_f {c}");
    }
}
