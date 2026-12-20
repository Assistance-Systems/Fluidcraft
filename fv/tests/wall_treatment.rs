//! Wall treatments of k-ω SST on TMR's flat plate: all y+ (default) on a mesh that resolves the
//! sublayer and on a coarse one, and high-y+ wall functions, against TMR's incompressible SST
//! skin friction at x = 0.97.

mod common;

use common::*;
use fluidcraft_fv::turbulence::{Model, WallTreatment};

fn run(mesh: fluidcraft_mesh::PolyMesh, treatment: WallTreatment, iterations: usize) -> (f64, (f64, f64, f64)) {
    let s = solve_plate(mesh, Model::KOmegaSst, treatment, tmr_freestream(), iterations);
    let cf = cf_097(&s);
    let t = s.turbulence.as_ref().unwrap();
    let yp = t.wall.y_plus_summary(&s.m).unwrap();
    println!(
        "{treatment:?}: C_f at x = 0.97 {cf:.6} ({:+.2} % against TMR), wall y+ {:.2}–{:.2}, mean {:.2}",
        percent(cf, CF_TMR_SST_097),
        yp.0,
        yp.1,
        yp.2
    );
    (cf, yp)
}

#[test]
fn all_y_plus_matches_the_resolved_wall_on_a_fine_mesh() {
    let (cf, yp) = run(tmr_mesh(16, 60, 80, 1.0), WallTreatment::AllYPlus, 4000);
    assert!(yp.2 < 2.0, "the mesh resolves the sublayer: mean y+ {}", yp.2);
    // low y+ gives −0.4 % on this mesh (−4.3 % before SST took the cell mean of its ω sources next to walls)
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.015, "C_f {cf}");
}

#[test]
fn all_y_plus_on_a_coarse_mesh() {
    let (cf, yp) = run(tmr_mesh(16, 60, 30, 40.0), WallTreatment::AllYPlus, 4000);
    assert!(yp.2 > 20.0, "coarse mesh: mean y+ {}", yp.2);
    // measured +1.0 % (−0.7 % before SST took the cell mean of its ω sources next to walls)
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.02, "C_f {cf}");
}

#[test]
fn wall_functions_at_high_y_plus() {
    let (cf, yp) = run(tmr_mesh(16, 60, 30, 40.0), WallTreatment::WallFunctions, 4000);
    assert!(yp.2 > 20.0, "coarse mesh: mean y+ {}", yp.2);
    // measured +1.5 % (−0.1 % before SST took the cell mean of its ω sources next to walls)
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.025, "C_f {cf}");
}
