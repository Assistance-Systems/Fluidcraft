// SPDX-License-Identifier: AGPL-3.0-or-later
//! Turbulent heat transfer from a flat plate at uniform temperature: the NASA TMR plate
//! (Re = 5 million per unit length, k-ω SST) with the plate heated, air (Pr = 0.71).
//!
//! References, both open textbook results:
//! * Kays & Crawford, *Convective Heat and Mass Transfer* (3rd ed., §13): for a turbulent
//!   boundary layer on an isothermal plate, St Pr^0.4 = 0.0287 Re_x^−0.2 (5e5 < Re_x < 5e6,
//!   from Reynolds' analogy with the measured C_f; within a few per cent of the data).
//! * Reynolds' analogy in the same form, St Pr^0.4 = C_f/2, with the plate's own skin
//!   friction, which checks the heat transfer against the momentum transfer of the same run.
//!
//! The wall's heat flux is measured with the resolved sublayer (y+ ≈ 1) and with the first
//! cell in the log layer (y+ ≈ 40), where the thermal wall function (Kader 1981) carries it.

mod common;

use common::*;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Model, WallTreatment};
use fluidcraft_fv::FvMesh;

const PR: f64 = 0.71;

fn heated_plate(mesh: fluidcraft_mesh::PolyMesh, treatment: WallTreatment) -> Simple {
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu: NU,
            alpha_u: 0.7,
            alpha_p: 0.3,
            ..Default::default()
        },
    )
    .unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(Model::KOmegaSst, treatment, tmr_freestream(), &[])
        .unwrap();
    // T = 1 on the plate, 0 in the free stream
    s.add_scalar(
        ScalarSpec::temperature(NU, PR, 0.0)
            .bc("plate", ScalarBc::Value(1.0))
            .bc("inlet", ScalarBc::Value(0.0)),
    )
    .unwrap();
    s.scalar_relax = 0.9;
    let (it, r) = s.solve(1e-7, 5000, |_, _| {});
    println!("{treatment:?}: {it} iterations, {r:?}");
    // the flow converges to round-off; the temperature's residual levels off near 1e-5, from
    // a few dozen cells at the edge of the thermal layer where T is below 1e-3 (the TVD
    // limiter's switching), which does not move the wall's heat flux
    assert!(r.u[0] < 1e-6 && r.p < 1e-5 && r.scalars < 1e-4, "not converged: {r:?}");
    let st0 = stanton_at(&s, X_097);
    for _ in 0..50 {
        s.iterate();
    }
    let drift = (stanton_at(&s, X_097) / st0 - 1.0).abs();
    println!("  St at x = 0.97 moves {drift:.1e} over 50 more iterations");
    assert!(drift < 1e-4, "St still moves: {drift}");
    s
}

/// Stanton number St = q / (U ΔT) at `x`, interpolated between the plate's faces.
fn stanton_at(s: &Simple, x: f64) -> f64 {
    let fc = s.m.mesh.face_centres();
    let mut v: Vec<(f64, f64)> = s
        .scalar_wall_flux(0, &["plate"])
        .into_iter()
        .map(|(f, q)| (fc[f][0], q))
        .collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let k = v.iter().position(|p| p.0 > x).unwrap();
    let (a, b) = (v[k - 1], v[k]);
    a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0)
}

/// Kays & Crawford's St for the isothermal turbulent plate.
fn st_kays(x: f64) -> f64 {
    0.0287 * (x / NU).powf(-0.2) * PR.powf(-0.4)
}

fn check(s: &Simple, tol_kays: f64, tol_analogy: f64) {
    for x in [0.5, X_097, 1.5] {
        let st = stanton_at(s, x);
        let cf = cf_at(s, x);
        // Reynolds' analogy in Kays & Crawford's form, with this run's own skin friction
        let colburn = 0.5 * cf * PR.powf(-0.4);
        println!(
            "x {x:.3} (Re_x {:.2e}): St {st:.4e}, Kays & Crawford {:.4e} ({:+.1} %), (C_f/2) Pr^-0.4 {colburn:.4e} ({:+.1} %)",
            x / NU,
            st_kays(x),
            percent(st, st_kays(x)),
            percent(st, colburn)
        );
        assert!(
            (st / st_kays(x) - 1.0).abs() < tol_kays,
            "x {x}: St {st} vs Kays & Crawford {}",
            st_kays(x)
        );
        assert!(
            (st / colburn - 1.0).abs() < tol_analogy,
            "x {x}: St {st} vs Reynolds' analogy {colburn}"
        );
    }
}

#[test]
fn heated_plate_resolved_wall() {
    let s = heated_plate(tmr_mesh(16, 60, 80, 1.0), WallTreatment::LowYPlus);
    // measured +3.4, +6.9 and +9.5 % (Kays & Crawford), +4.5, +4.3 and +4.1 % (analogy) at x = 0.5, 0.97, 1.5.
    // The skin friction is TMR's now (−0.4 % at x = 0.97): 2.9 % above the 1/5-power-law friction that Kays &
    // Crawford's St rests on at x = 0.97 and 5.2 % above it at x = 1.5, and the SST's turbulent Prandtl number adds
    // the 4 % of the analogy; before the cell mean of ω's sources the friction was 4 % low and the comparison
    // read −0.5, +3.1 and +5.7 % (analogy +4.5 to +4.8 %).
    check(&s, 0.12, 0.06);
}

#[test]
fn heated_plate_wall_functions() {
    let s = heated_plate(tmr_mesh(16, 60, 30, 40.0), WallTreatment::AllYPlus);
    // measured +0.7, +3.2 and +5.5 % (Kays & Crawford), −0.7 % (analogy) at x = 0.5, 0.97, 1.5 (before the cell mean of ω's
    // sources next to walls −0.9, +1.5 and +3.8 %: the friction above the wall cell rose by 1.6 %)
    check(&s, 0.08, 0.02);
}
