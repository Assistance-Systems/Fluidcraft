// SPDX-License-Identifier: AGPL-3.0-or-later
//! k-ω SST on the 2D backward-facing step of Driver & Seegmiller (1985), Re_H = 36 000, as the
//! NASA Turbulence Modeling Resource (TMR) sets it up: the reattachment length, skin friction
//! and pressure along the lower wall and the velocity profiles, against the experiment and
//! against TMR's CFL3D SST results. The case itself lives in `common/backstep.rs` and takes
//! any model and wall treatment.

mod common;

use common::backstep::*;
use fluidcraft_fv::turbulence::{Model, WallTreatment};

/// SST against the experiment. SST itself misses the measured reattachment (CFL3D on TMR's
/// second-finest grid: x_r/H = 6.54, 0.28 H too long) and gives a stronger backflow than
/// measured, so these limits hold the solver to what the model gives, not to the experiment's
/// band.
const SST_VS_EXPERIMENT: Limits = Limits {
    x_r: 0.20,
    cf_upstream: 0.08,
    cf_min: 0.45,
    cf_recovery: 0.22,
    u_rms: 0.08,
};

/// SST against CFL3D SST on TMR's grid (code to code). Measured on the coarse and the fine grid:
/// x_r 0.17 and 0.13 H short, C_f within 0.3 % ahead of the step, 1 % at the strongest backflow
/// and 4 % in the recovery, u/U_ref rms at most 0.007.
const SST_VS_CFL3D: Limits = Limits {
    x_r: 0.25,
    cf_upstream: 0.02,
    cf_min: 0.06,
    cf_recovery: 0.06,
    u_rms: 0.02,
};

/// Solve on `grid` (printing the progress), print the comparison, and check convergence, the
/// shape of C_f and C_p, and the numbers against the experiment and CFL3D.
fn sst(grid: Grid, treatment: WallTreatment, controls: &Controls) -> Results {
    let run = solve_with(
        mesh(&grid),
        Model::KOmegaSst,
        treatment,
        tmr_freestream(),
        controls,
        progress,
    );
    let res = Results::new(&run.simple, &profile_heights());
    print(&run, &res);
    if let Ok(dir) = std::env::var("BACKSTEP_OUT") {
        let dir = std::path::Path::new(&dir).join(format!("sst-{treatment:?}-{}", grid.cells()));
        res.write_csv(&dir).unwrap();
        println!("  curves written to {}", dir.display());
    }
    let label = format!("SST {treatment:?}, {} cells", grid.cells());
    let mut checks = vec![converged(&run)];
    checks.extend(shape_checks(&res));
    checks.extend(compare(&res, "experiment", &SST_VS_EXPERIMENT));
    checks.extend(compare(&res, "cfl3d_sst", &SST_VS_CFL3D));
    assert_checks(&label, &checks);
    res
}

/// About 12 000 cells, y+ ≈ 1; two to three minutes.
#[test]
fn backstep_sst_low_y_plus() {
    sst(Grid::coarse(), WallTreatment::LowYPlus, &Controls::default());
}

/// The same with the all-y+ wall treatment, which at y+ ≈ 1 must give the same flow.
#[test]
fn backstep_sst_all_y_plus() {
    sst(Grid::coarse(), WallTreatment::AllYPlus, &Controls::default());
}

/// Twice as fine in each direction (about 47 000 cells, y+ ≈ 0.5); about 5 900 iterations,
/// a quarter of an hour. Each iteration moves the solution less on this grid, so the default
/// settle criterion would stop it further from convergence: the recovery's wall shear has to
/// stay within half the band over twice the window.
#[test]
#[ignore]
fn backstep_sst_low_y_plus_fine() {
    let controls = Controls {
        window: 600,
        settle: 0.0025,
        max_iter: 12_000,
        ..Controls::default()
    };
    sst(Grid::coarse().refined(2.0), WallTreatment::LowYPlus, &controls);
}
