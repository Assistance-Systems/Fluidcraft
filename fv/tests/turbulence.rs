//! k-ω SST on the zero-pressure-gradient flat plate (NASA Turbulence Modeling Resource,
//! Re = 5 million per unit length), run incompressible.
//!
//! Two meshes: the plate starting at the inlet (a block mesh), and TMR's layout with a short
//! symmetry plane ahead of the plate, where the boundary layer has to turn turbulent on its own
//! from the low free-stream turbulence.

mod common;

use common::*;

#[test]
fn flat_plate_skin_friction() {
    // plate from the inlet, 60 × 80, y+ ≈ 1 at x = 1
    let s = solve(block_plate(60, 80), 2500);
    let cf = cf_097(&s);
    println!("C_f at x = 0.97: {cf:.6} (TMR {CF_TMR_SST_097}, {:+.2} %)", percent(cf, CF_TMR_SST_097));
    // measured −2.7 %
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.035, "C_f {cf}");
}

#[test]
fn flat_plate_with_a_free_leading_edge_turns_turbulent() {
    // TMR's layout, 76 × 80, y+ ≈ 1. Before the bounded convection of k and ω this boundary
    // layer stayed laminar over the whole plate (C_f 89 % low).
    let s = solve(tmr_mesh(16, 60, 80, 1.0), 4000);
    let cf = cf_097(&s);
    println!("C_f at x = 0.97: {cf:.6} (TMR {CF_TMR_SST_097}, {:+.2} %)", percent(cf, CF_TMR_SST_097));
    // measured −4.3 % (−2.2 % at y+ 0.25, −0.8 % at y+ 0.05: the first cell's height matters)
    assert!((cf / CF_TMR_SST_097 - 1.0).abs() < 0.055, "C_f {cf}");
}
