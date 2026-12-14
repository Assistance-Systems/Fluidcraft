// SPDX-License-Identifier: AGPL-3.0-or-later
//! Realizable k-ε with two layers on the zero-pressure-gradient flat plate (NASA Turbulence
//! Modeling Resource, Re = 5 million per unit length), run incompressible.
//!
//! The skin friction at x = 0.97 is compared with TMR's incompressible SST and SA results, with
//! White's correlation and with Kármán–Schoenherr at the computed momentum-thickness Reynolds
//! number; the velocity profile there with the log law u+ = ln(y+)/0.41 + 5.0. All three wall
//! treatments, TMR's free stream and one of 1 % intensity with ν_t/ν = 10, TMR's layout (a
//! symmetry plane ahead of the plate, where the boundary layer has to turn turbulent by itself)
//! and the plate from the inlet.

mod common;

use common::*;
use fluidcraft_fv::simple::Simple;
use fluidcraft_fv::turbulence::rke::RealizableKEpsilon;
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_mesh::PolyMesh;

/// TMR incompressible SA at x = 0.97 on the finest grid (FUN3D, 545 × 385).
const CF_TMR_SA_097: f64 = 2.729_090_163e-3;

/// White's correlation C_f = 0.455 / ln²(0.06 Re_x).
fn white(re_x: f64) -> f64 {
    0.455 / (0.06 * re_x).ln().powi(2)
}

/// Kármán–Schoenherr in terms of the momentum-thickness Reynolds number (as given by Hopkins &
/// Inouye 1971): 1/C_f = 17.08 (log Re_θ)² + 25.11 log Re_θ + 6.012.
fn karman_schoenherr(re_theta: f64) -> f64 {
    let l = re_theta.log10();
    1.0 / (17.08 * l * l + 25.11 * l + 6.012)
}

/// Laminar (Blasius) skin friction 0.664 / √Re_x.
fn laminar(x: f64) -> f64 {
    0.664 / (x / NU).sqrt()
}

/// Velocity along the plate in the column of cells nearest to `x`, as (y, u), from the wall.
fn profile(s: &Simple, x: f64) -> Vec<(f64, f64)> {
    column(s, x)
        .into_iter()
        .map(|c| (s.m.mesh.cell_centres()[c][1], s.u[0].cells[c]))
        .collect()
}

/// The cells of the column nearest to `x`, from the wall up.
fn column(s: &Simple, x: f64) -> Vec<usize> {
    let cc = s.m.mesh.cell_centres();
    let xc = cc
        .iter()
        .map(|c| c[0])
        .min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs()))
        .unwrap();
    let mut col: Vec<usize> = (0..cc.len()).filter(|&c| (cc[c][0] - xc).abs() < 1e-9).collect();
    col.sort_by(|a, b| cc[*a][1].total_cmp(&cc[*b][1]));
    col
}

/// Momentum thickness ∫ u/U (1 − u/U) dy (trapezoidal, from u = 0 at the wall) up to the edge of
/// the boundary layer, where u first reaches 0.9995 U, U the largest speed in the column (the
/// tiny deviations of the free stream from U would add up over the height of the domain).
fn momentum_thickness(p: &[(f64, f64)]) -> f64 {
    let ue = p.iter().map(|v| v.1).fold(0.0, f64::max);
    let f = |u: f64| u / ue * (1.0 - u / ue);
    let mut prev = (0.0, 0.0);
    let mut t = 0.0;
    for &(y, u) in p {
        t += 0.5 * (f(prev.1) + f(u)) * (y - prev.0);
        prev = (y, u);
        if u >= 0.9995 * ue {
            break;
        }
    }
    t
}

/// Momentum-thickness Reynolds number U θ / ν of a profile.
fn re_theta(p: &[(f64, f64)]) -> f64 {
    momentum_thickness(p) * p.iter().map(|v| v.1).fold(0.0, f64::max) / NU
}

/// Largest and mean |u+ − (ln y+ / 0.41 + 5.0)| over the cells with 30 < y+ < 300.
fn log_law_deviation(p: &[(f64, f64)], u_tau: f64) -> (f64, f64) {
    let d: Vec<f64> = p
        .iter()
        .map(|&(y, u)| (y * u_tau / NU, u / u_tau))
        .filter(|&(yp, _)| yp > 30.0 && yp < 300.0)
        .map(|(yp, up)| (up - (yp.ln() / 0.41 + 5.0)).abs())
        .collect();
    assert!(!d.is_empty(), "no cell with 30 < y+ < 300");
    (
        d.iter().cloned().fold(0.0, f64::max),
        d.iter().sum::<f64>() / d.len() as f64,
    )
}

/// What one run gives at x = 0.97, and the onset of turbulence.
struct Plate {
    cf: f64,
    /// Kármán–Schoenherr at the computed Re_θ.
    cf_ks: f64,
    /// Largest |Δu+| from the log law, 30 < y+ < 300.
    log_dev: f64,
    /// C_f at x = 0.05.
    cf_05: f64,
}

impl Plate {
    /// C_f within `tol` of TMR's SST and SA, within 7 % of Kármán–Schoenherr and 10 % of White
    /// (which is 5–6 % above TMR's codes), the log law within `log_dev` in u+, and turbulent
    /// at x = 0.05 (above 2.5 times the laminar C_f; turbulent is 3.7 times).
    fn assert_close(&self, tol: f64, log_dev: f64) {
        let cf = self.cf;
        assert!(
            (cf / CF_TMR_SST_097 - 1.0).abs() < tol,
            "C_f {cf} against SST {CF_TMR_SST_097}"
        );
        assert!(
            (cf / CF_TMR_SA_097 - 1.0).abs() < tol,
            "C_f {cf} against SA {CF_TMR_SA_097}"
        );
        assert!(
            (cf / self.cf_ks - 1.0).abs() < 0.07,
            "C_f {cf} against Kármán–Schoenherr {}",
            self.cf_ks
        );
        let cf_w = white(X_097 / NU);
        assert!((cf / cf_w - 1.0).abs() < 0.10, "C_f {cf} against White {cf_w}");
        assert!(self.log_dev < log_dev, "log law: |Δu+| up to {}", self.log_dev);
        assert!(
            self.cf_05 > 2.5 * laminar(0.05),
            "laminar at x = 0.05: C_f {}",
            self.cf_05
        );
    }
}

/// Print C_f at x = 0.97 against TMR's SST and SA, White and Kármán–Schoenherr, the velocity
/// profile there against the log law, and the turbulence of the free stream at x = 1.
fn check(s: &Simple, label: &str) -> Plate {
    let cf = cf_097(s);
    let u_tau = (0.5 * cf).sqrt();
    let p = profile(s, X_097);
    let re_theta = re_theta(&p);
    let cf_w = white(X_097 / NU);
    let cf_ks = karman_schoenherr(re_theta);
    let (dmax, dmean) = log_law_deviation(&p, u_tau);
    let t = s.turbulence.as_ref().unwrap();
    let (lo, hi, mean) = t.wall.y_plus_summary(&s.m).unwrap();
    let cf_05 = cf_at(s, 0.05);
    println!(
        "{label}: C_f(0.97) = {cf:.6}: SST {:+.2} %, SA {:+.2} %, White {:+.2} % ({cf_w:.6}), \
         Kármán–Schoenherr {:+.2} % ({cf_ks:.6} at Re_θ = {re_theta:.0}); log law |Δu+| max {dmax:.2}, \
         mean {dmean:.2} (30 < y+ < 300); wall y+ {lo:.2}..{hi:.2}, mean {mean:.2}; C_f(0.05) = {cf_05:.5} \
         ({:.1} × laminar)",
        percent(cf, CF_TMR_SST_097),
        percent(cf, CF_TMR_SA_097),
        percent(cf, cf_w),
        percent(cf, cf_ks),
        cf_05 / laminar(0.05),
    );
    let top = *column(s, 1.0).last().unwrap();
    let k = t.model.k().unwrap()[top];
    println!(
        "  free stream at x = 1, y = 1: k {k:.3e}, ν_t/ν {:.3}",
        t.nut()[top] / NU
    );
    Plate {
        cf,
        cf_ks,
        log_dev: dmax,
        cf_05,
    }
}

/// 1 % turbulence intensity and ν_t/ν = 10 at U = 1.
fn one_percent() -> Inflow {
    Inflow::from_intensity(1.0, 0.01, 10.0, NU)
}

fn run(mesh: PolyMesh, treatment: WallTreatment, inflow: Inflow, iterations: usize) -> Simple {
    solve_plate(mesh, Model::RealizableKEpsilon, treatment, inflow, iterations)
}

/// The plate from the inlet, like `block_plate`, with the first cell centre at `y_plus` near
/// x = 1 (u_τ ≈ 0.0369 there).
fn inlet_plate(nx: usize, ny: usize, y_plus: f64) -> PolyMesh {
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;
    let h1 = 2.0 * y_plus * NU / 0.0369;
    let height = |r: f64| h1 * (r.powi(ny as i32) - 1.0) / (r - 1.0);
    let (mut lo, mut hi) = (1.0 + 1e-9, 2.0);
    for _ in 0..200 {
        let r = 0.5 * (lo + hi);
        if height(r) < 1.0 {
            lo = r
        } else {
            hi = r
        }
    }
    let r = 0.5 * (lo + hi);
    BlockMesh::new_2d(nx, ny, [0.0, 0.0], [2.0, 1.0], 0.01)
        .grading([10.0, r.powi(ny as i32 - 1), 1.0])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "plate", PatchKind::Wall)
        .side(3, "top", PatchKind::Symmetry)
        .build()
        .unwrap()
}

#[test]
fn tmr_layout_resolved_wall_with_tmr_free_stream() {
    // TMR's layout, (16 + 60) × 80, y+ ≈ 1, TMR's free stream (ν_t/ν = 0.009 at the inlet). The
    // boundary layer is turbulent from the leading edge.
    let s = run(
        tmr_mesh(16, 60, 80, 1.0),
        WallTreatment::LowYPlus,
        tmr_freestream(),
        1500,
    );
    let r = check(&s, "TMR layout, y+ 1, LowYPlus, TMR free stream");
    // measured: SST −3.0 %, SA −3.4 %, White −8.3 %, Kármán–Schoenherr −4.4 %; |Δu+| ≤ 0.78
    // (the model's log layer is a little steeper: √(νε) in the ε sink lowers its κ to about
    // 0.37 at y+ 100); C_f(0.05) 3.2 times laminar
    r.assert_close(0.05, 1.0);
}

#[test]
fn tmr_layout_resolved_wall_with_one_percent_free_stream() {
    // The same with 1 % intensity and ν_t/ν = 10 at the inlet.
    let s = run(tmr_mesh(16, 60, 80, 1.0), WallTreatment::LowYPlus, one_percent(), 1800);
    let r = check(&s, "TMR layout, y+ 1, LowYPlus, 1 % free stream");
    // measured: SST −3.0 %, SA −3.4 %
    r.assert_close(0.05, 1.0);
}

#[test]
fn tmr_layout_all_y_plus_fine_and_coarse() {
    // AllYPlus at y+ 1 (the sublayer resolved) and with the first cell in the log layer
    // (y+ ≈ 40, 30 rows), where the wall law carries the wall shear and the production.
    let fine = check(
        &run(
            tmr_mesh(16, 60, 80, 1.0),
            WallTreatment::AllYPlus,
            tmr_freestream(),
            1500,
        ),
        "TMR layout, y+ 1, AllYPlus",
    );
    let coarse = check(
        &run(
            tmr_mesh(16, 60, 30, 40.0),
            WallTreatment::AllYPlus,
            tmr_freestream(),
            1000,
        ),
        "TMR layout, y+ 40, AllYPlus",
    );
    // measured: SST −3.0 % (y+ 1) and −2.0 % (y+ 40); |Δu+| ≤ 0.78 and 0.35
    fine.assert_close(0.05, 1.0);
    coarse.assert_close(0.05, 1.0);
    // the coarse mesh within 3 % of the resolved sublayer (measured +1.1 %)
    assert!(
        (coarse.cf / fine.cf - 1.0).abs() < 0.03,
        "{} against {}",
        coarse.cf,
        fine.cf
    );
}

#[test]
fn tmr_layout_wall_functions() {
    // Standard wall functions with the first cell at y+ ≈ 50 and 100 (30 rows).
    for y_plus in [50.0, 100.0] {
        let s = run(
            tmr_mesh(16, 60, 30, y_plus),
            WallTreatment::WallFunctions,
            tmr_freestream(),
            1000,
        );
        let r = check(&s, &format!("TMR layout, y+ {y_plus}, WallFunctions"));
        // measured: SST −0.4 % (y+ 50), −0.0 % (y+ 100); 3 % above the resolved sublayer
        r.assert_close(0.05, 1.0);
    }
}

#[test]
fn plate_from_inlet_resolved_wall() {
    // The plate from the inlet, 60 × 80, y+ ≈ 1 and 0.25 (the meshes of the SST test, and one
    // with a finer first cell).
    let y1 = check(
        &run(block_plate(60, 80), WallTreatment::LowYPlus, tmr_freestream(), 2000),
        "plate from the inlet, y+ 1, LowYPlus",
    );
    let y025 = check(
        &run(
            inlet_plate(60, 80, 0.25),
            WallTreatment::LowYPlus,
            tmr_freestream(),
            2000,
        ),
        "plate from the inlet, y+ 0.25, LowYPlus",
    );
    // measured: SST −1.4 % (y+ 1), −1.9 % (y+ 0.25)
    y1.assert_close(0.05, 1.0);
    y025.assert_close(0.05, 1.0);
    assert!((y025.cf / y1.cf - 1.0).abs() < 0.015, "{} against {}", y025.cf, y1.cf);
}

/// Like `solve_plate`, printing the residuals every 200 iterations and not asserting.
fn solve_logged(mesh: PolyMesh, wt: WallTreatment, inflow: Inflow, iterations: usize) -> Simple {
    use fluidcraft_fv::simple::{FlowBc, Settings};
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let settings = Settings {
        nu: NU,
        alpha_u: 0.7,
        alpha_p: 0.3,
        ..Default::default()
    };
    let mut s = Simple::new(fluidcraft_fv::FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(Model::RealizableKEpsilon, wt, inflow, &[]).unwrap();
    let (it, r) = s.solve(1e-7, iterations, |i, r| {
        if i % 200 == 0 {
            println!(
                "{i:6} u {:.2e} v {:.2e} p {:.2e} k {:.2e} eps {:.2e}",
                r.u[0], r.u[1], r.p, r.turbulence[0], r.turbulence[1]
            );
        }
    });
    println!("{it} iterations, {r:?}");
    s
}

/// One run chosen with environment variables, for the other rows of the validation table:
/// `RKE_MESH` = tmr | inlet, `RKE_YP` (first cell y+), `RKE_NY`, `RKE_NX` (columns on the
/// plate), `RKE_WT` = low | all | wf, `RKE_FS` = tmr | 1pct, `RKE_IT`. Prints C_f along the
/// plate and the profile at x = 0.97.
#[test]
#[ignore]
fn survey() {
    let var = |n: &str, d: &str| std::env::var(n).unwrap_or_else(|_| d.to_string());
    let yp: f64 = var("RKE_YP", "1.0").parse().unwrap();
    let ny: usize = var("RKE_NY", "80").parse().unwrap();
    let nx: usize = var("RKE_NX", "60").parse().unwrap();
    let it: usize = var("RKE_IT", "2000").parse().unwrap();
    let mesh = match var("RKE_MESH", "tmr").as_str() {
        "inlet" => inlet_plate(nx, ny, yp),
        _ => tmr_mesh(nx * 16 / 60, nx, ny, yp),
    };
    let wt = match var("RKE_WT", "low").as_str() {
        "all" => WallTreatment::AllYPlus,
        "wf" => WallTreatment::WallFunctions,
        _ => WallTreatment::LowYPlus,
    };
    let fs = match var("RKE_FS", "tmr").as_str() {
        "1pct" => one_percent(),
        _ => tmr_freestream(),
    };
    let t0 = std::time::Instant::now();
    let s = solve_logged(mesh, wt, fs, it);
    check(&s, &format!("survey {wt:?} y+ {yp} ny {ny}"));
    println!("{:.1} s", t0.elapsed().as_secs_f64());
    let x0 = s
        .face_forces(&["plate"])
        .iter()
        .map(|(c, _)| c[0])
        .fold(f64::INFINITY, f64::min);
    for x in [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.97, 1.5, 1.9] {
        if x <= x0 {
            continue;
        }
        let rt = re_theta(&profile(&s, x));
        println!(
            "x {x:6.3}: C_f {:.6}  Re_θ {rt:7.0}  K-S {:.6}  White {:.6}  laminar {:.6}",
            cf_at(&s, x),
            karman_schoenherr(rt),
            white(x / NU),
            laminar(x)
        );
    }
    let t = s.turbulence.as_ref().unwrap();
    let rke: &RealizableKEpsilon = t.model.as_any().downcast_ref().unwrap();
    let u_tau = (0.5 * cf_097(&s)).sqrt();
    println!("   y+      u+   loglaw     k+     eps+    nut/nu   lambda   C_mu");
    for (c, (y, u)) in column(&s, X_097).into_iter().zip(profile(&s, X_097)) {
        let yp = y * u_tau / NU;
        if yp > 3000.0 {
            break;
        }
        println!(
            "{yp:8.2} {:7.3} {:7.3} {:8.4} {:9.3e} {:8.2} {:6.3} {:6.4}",
            u / u_tau,
            yp.ln() / 0.41 + 5.0,
            rke.k.cells[c] / (u_tau * u_tau),
            rke.epsilon.cells[c] * NU / u_tau.powi(4),
            rke.nut[c] / NU,
            rke.lambda[c],
            rke.c_mu[c]
        );
    }
}
