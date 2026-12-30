// SPDX-License-Identifier: AGPL-3.0-or-later
//! Validation case `overset-vs-wdm-drop`: a free-falling cylinder entering water, overset body
//! mesh (MOT-06) against whole-domain motion (MOT-04), both coupled to a 6-DOF body. The
//! fine run (64 cells around) is `cargo run --release -p fluidcraft-overset --example
//! cylinder_drop -- 64 0.1`.

#[path = "../examples/cylinder_drop.rs"]
#[allow(dead_code)]
mod drop;

#[test]
fn free_fall_overset_matches_whole_domain_motion() {
    let w = drop::whole_domain(32, 0.1);
    let o = drop::overset(32, 0.1);
    let (peak, rms, dv, dy) = drop::compare(&o, &w);
    println!(
        "cylinder drop, 32 around: peak force {:+.2} %, RMS {:.2} % of the peak, speed {:.2} % of V0, position {:.2} % of the fall; overset {} cells in {:.0} s, whole domain {} cells in {:.0} s; hand-over correction {:.1e}",
        100.0 * peak,
        100.0 * rms,
        100.0 * dv,
        100.0 * dy,
        o.cells,
        o.seconds,
        w.cells,
        w.seconds,
        o.correction
    );
    // validation/overset-vs-wdm-drop/tolerances.toml
    assert!(peak.abs() < 0.06, "peak force {peak}");
    assert!(rms < 0.025, "RMS force difference {rms}");
    assert!(dv < 0.005, "speed difference {dv}");
    assert!(dy < 0.003, "position difference {dy}");
    assert!(o.mass_error.abs() < 1e-10 && w.mass_error.abs() < 1e-10, "mass {} {}", o.mass_error, w.mass_error);
    // The water the hand-over correction puts back stays small (it was 2.8 % while moving
    // cut cells kept their p_rgh).
    assert!(o.correction.abs() < 2e-3, "hand-over correction {}", o.correction);
}
