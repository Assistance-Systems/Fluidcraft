// SPDX-License-Identifier: AGPL-3.0-or-later
//! Smoke runs of the Reynolds stress models on the zero-pressure-gradient flat plate of the
//! NASA Turbulence Modeling Resource (TMR; Re = 5 million per unit length, run incompressible,
//! TMR's layout and free stream), on coarse meshes that run in seconds:
//!
//! * the EARSM (Hellsten 2005) with all y+ (first cell at y+ ≈ 40) and a resolved sublayer
//!   (y+ ≈ 1): the boundary layer turns turbulent and C_f at x = 0.97 lies near TMR's SST
//!   value; in the log layer the shear stress follows the model's equilibrium anisotropy and
//!   the normal stresses differ (u'² > w'² > v'², with w'² = ⅔k in a 2D mean flow);
//! * the SSG/LRR-ω Reynolds stress model with a resolved sublayer: the same, from the
//!   transported stresses.
//!
//! The validation against the full TMR grids is in validation/fv-flat-plate-earsm and
//! fv-flat-plate-rsm.

mod common;

use common::*;
use fluidcraft_fv::simple::Simple;
use fluidcraft_fv::turbulence::earsm::Earsm;
use fluidcraft_fv::turbulence::rsm::Rsm;
use fluidcraft_fv::turbulence::{Model, WallTreatment};

/// C_f at x = 0.97 and its difference from TMR's SST, printed.
fn cf(s: &Simple, label: &str) -> f64 {
    let cf = cf_097(s);
    let t = s.turbulence.as_ref().unwrap();
    let (lo, hi, mean) = t.wall.y_plus_summary(&s.m).unwrap();
    println!(
        "{label}: C_f(0.97) = {cf:.6} ({:+.2} % against TMR SST), C_f(0.05) = {:.6}; wall y+ {lo:.1}..{hi:.1}, mean {mean:.1}",
        percent(cf, CF_TMR_SST_097),
        cf_at(s, 0.05)
    );
    cf
}

/// Laminar (Blasius) skin friction 0.664 / √Re_x.
fn laminar(x: f64) -> f64 {
    0.664 / (x / NU).sqrt()
}

/// The cells of the column nearest to x = 0.97 whose y+ lies in `range`, with their y+.
fn log_layer(s: &Simple, range: (f64, f64)) -> Vec<(usize, f64)> {
    let cc = s.m.mesh.cell_centres();
    let x = cc
        .iter()
        .map(|c| c[0])
        .min_by(|a, b| (a - X_097).abs().total_cmp(&(b - X_097).abs()))
        .unwrap();
    let u_tau = (0.5 * cf_097(s)).sqrt();
    (0..cc.len())
        .filter(|&c| (cc[c][0] - x).abs() < 1e-12)
        .map(|c| (c, cc[c][1] * u_tau / NU))
        .filter(|(_, yp)| *yp > range.0 && *yp < range.1)
        .collect()
}

/// The EARSM on the plate: turbulent from the leading edge; C_f at x = 0.97 within 3 % of
/// TMR's SST with all y+ at y+ ≈ 40 (measured −0.9 %) and within 10 % with a resolved
/// sublayer on this 30-row mesh (measured −7.0 %; k-ω SST gives −7.6 % on the same mesh,
/// −4.3 % on 80 rows, where the EARSM gives −2.9 %). In the log layer −u'v'/k is the model's
/// equilibrium value −a12 = 0.295 (measured 0.295–0.297), u'² > w'² > v'², and the spanwise
/// stress has no anisotropy (a33 = 0 in any 2D mean flow, Wallin & Johansson 2000): a spurious
/// wall-normal velocity, as the wall-normal normal stress gives a collocated solver unless the
/// pressure takes it, would show as a33 ≠ 0.
#[test]
fn earsm_on_the_plate() {
    for (treatment, y_plus, tol) in [
        (WallTreatment::AllYPlus, 40.0, 0.03),
        (WallTreatment::LowYPlus, 1.0, 0.10),
    ] {
        let s = solve_plate(
            tmr_mesh(16, 60, 30, y_plus),
            Model::Earsm,
            treatment,
            tmr_freestream(),
            2000,
        );
        let label = format!("EARSM, {treatment:?}, y+ {y_plus}");
        let c = cf(&s, &label);
        assert!((c / CF_TMR_SST_097 - 1.0).abs() < tol, "{label}: C_f {c}");
        assert!(
            cf_at(&s, 0.05) > 2.5 * laminar(0.05),
            "{label}: laminar at x = 0.05"
        );
        let t = s.turbulence.as_ref().unwrap();
        let e: &Earsm = t.model.as_any().downcast_ref().unwrap();
        let cells = log_layer(&s, (60.0, 300.0));
        assert!(!cells.is_empty(), "{label}: no cell in the log layer");
        for (c, yp) in cells {
            let a = e.a[c];
            println!(
                "{label}: y+ {yp:.0}: a11 {:.3} a22 {:.3} a33 {:.3} a12 {:.3}, C_mu {:.4}",
                a[0][0], a[1][1], a[2][2], a[0][1], e.c_mu[c]
            );
            assert!(
                (a[0][1] / -0.2953 - 1.0).abs() < 0.03,
                "{label}: a12 {}",
                a[0][1]
            );
            assert!(
                a[2][2].abs() < 0.01 && a[0][0] > 0.2 && a[1][1] < -0.2,
                "{label}: {a:?}"
            );
        }
    }
}

/// The SSG/LRR-ω Reynolds stress model on the plate with a resolved sublayer: turbulent from
/// the leading edge and C_f within 10 % of TMR's SST at x = 0.97 (measured −6.5 % on this
/// 30-row mesh, where k-ω SST gives −7.6 %; −3.2 % on 80 rows); in the log layer the
/// transported stresses are realizable, u'² > w'² > v'², and −u'v'/k lies near the LRR
/// equilibrium of the model's ω set (0.31 in homogeneous shear at P/ε = 1.5; about 0.3 in
/// the log layer).
#[test]
fn rsm_on_the_plate() {
    let s = solve_plate(
        tmr_mesh(16, 60, 30, 1.0),
        Model::SsgLrrRsm,
        WallTreatment::LowYPlus,
        tmr_freestream(),
        3000,
    );
    let label = "SSG/LRR-ω, LowYPlus, y+ 1";
    let c = cf(&s, label);
    assert!((c / CF_TMR_SST_097 - 1.0).abs() < 0.10, "{label}: C_f {c}");
    assert!(
        cf_at(&s, 0.05) > 2.5 * laminar(0.05),
        "{label}: laminar at x = 0.05"
    );
    let t = s.turbulence.as_ref().unwrap();
    let r: &Rsm = t.model.as_any().downcast_ref().unwrap();
    let cells = log_layer(&s, (60.0, 300.0));
    assert!(!cells.is_empty(), "{label}: no cell in the log layer");
    for (c, yp) in cells {
        let m = r.tensor(c);
        let k = r.k[c];
        println!(
            "{label}: y+ {yp:.0}: u'u'/k {:.3} v'v'/k {:.3} w'w'/k {:.3} -u'v'/k {:.3}",
            m[0][0] / k,
            m[1][1] / k,
            m[2][2] / k,
            -m[0][1] / k
        );
        assert!(m[0][0] > m[2][2] && m[2][2] > m[1][1], "{label}: {m:?}");
        assert!(
            (-m[0][1] / k - 0.3).abs() < 0.06,
            "{label}: -u'v'/k {}",
            -m[0][1] / k
        );
    }
}
