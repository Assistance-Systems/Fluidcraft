// SPDX-License-Identifier: AGPL-3.0-or-later
//! Turbulent heat transfer in a heated plane channel: air (Pr = 0.71) enters a channel of
//! height 2h with uniform velocity at T = 0, both walls held at T = 1. Far downstream the flow
//! and the temperature profile are fully developed, and the Nusselt number (on the hydraulic
//! diameter D_h = 4h) and the friction factor stop changing. k-ω SST, half the channel with a
//! symmetry plane on the centreline.
//!
//! References, open textbook correlations for fully developed turbulent flow in ducts:
//! * Gnielinski (1976), Int. Chem. Eng. 16, 359: Nu = (f/8)(Re − 1000) Pr /
//!   (1 + 12.7 √(f/8) (Pr^(2/3) − 1)), for 3000 < Re < 5·10⁶, about ±10 % of the data.
//!   Evaluated with the run's own friction factor, it checks heat against momentum transfer;
//!   with Petukhov's f = (0.790 ln Re − 1.64)⁻² it is the textbook prediction.
//! * Dittus & Boelter (1930), in the form of McAdams: Nu = 0.023 Re^0.8 Pr^0.4 (heating).
//! * Dean (1978), J. Fluids Eng. 100, 215: for the plane channel, C_f = 0.073 Re_m^−0.25 with
//!   Re_m = U_b 2h / ν, from the measurements of many channels (about ±5 %).
//!
//! Pipe correlations hold for a plane channel on the hydraulic diameter to about 10 % in
//! turbulent flow (Kays & Crawford, §14); Dean's correlation is the channel's own.

mod common;

use common::*;
use fluidcraft_fv::scalar::{ScalarBc, ScalarSpec};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::{Inflow, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

const PR: f64 = 0.71;
/// Hydraulic diameter of the channel: half-height h = 1, so D_h = 4h.
const DH: f64 = 4.0;
/// Channel length, 60 hydraulic diameters.
const LENGTH: f64 = 60.0 * DH;

/// Half the channel: wall at y = 0 ("plate"), centreline at y = 1 (symmetry), from x = 0 to
/// `LENGTH`; `ny` rows graded to a first cell of `first` at the wall, `nx` columns graded from
/// the inlet.
fn channel_mesh(nx: usize, ny: usize, first: f64) -> PolyMesh {
    let ys = graded(ny, 1.0, first);
    let xs = graded(nx, LENGTH, 0.1);
    let pid = |i: usize, j: usize, k: usize| i + (nx + 1) * (j + (ny + 1) * k);
    let mut pts = vec![];
    for z in [0.0, 0.1] {
        for y in &ys {
            for x in &xs {
                pts.push([*x, *y, z]);
            }
        }
    }
    let mut cells = vec![];
    for j in 0..ny {
        for i in 0..nx {
            let c = [
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ];
            cells.push(hex_faces(&c));
        }
    }
    let specs = vec![
        PatchSpec::new("inlet", PatchKind::Patch),
        PatchSpec::new("outlet", PatchKind::Patch),
        PatchSpec::new("plate", PatchKind::Wall),
        PatchSpec::new("centre", PatchKind::Symmetry),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    build(pts, &cells, &specs, |_, p| {
        let all = |f: &dyn Fn(&[f64; 3]) -> bool| p.iter().all(f);
        if all(&|q| q[2].abs() < 1e-12) || all(&|q| (q[2] - 0.1).abs() < 1e-12) {
            4
        } else if all(&|q| q[0].abs() < 1e-12) {
            0
        } else if all(&|q| (q[0] - LENGTH).abs() < 1e-9) {
            1
        } else if all(&|q| q[1].abs() < 1e-14) {
            2
        } else {
            3
        }
    })
    .unwrap()
}

/// The channel at Re = U_b D_h / ν = `re`, with `ny` rows and the first cell centre at about
/// `y_plus` in the developed flow.
fn heated_channel(re: f64, ny: usize, y_plus: f64, treatment: WallTreatment) -> Simple {
    let nu = DH / re;
    // first cell height from Dean's friction for the channel
    let cf = 0.073 * (re / 2.0).powf(-0.25);
    let first = 2.0 * y_plus * nu / (0.5 * cf).sqrt();
    let bcs = [
        ("inlet", FlowBc::inlet(|_| [1.0, 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("plate", FlowBc::Wall([0.0; 3])),
    ];
    let mesh = channel_mesh(150, ny, first);
    let mut s = Simple::new(
        FvMesh::new(mesh),
        &bcs,
        Settings {
            nu,
            alpha_u: 0.7,
            alpha_p: 0.3,
            ..Default::default()
        },
    )
    .unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(
        Model::KOmegaSst,
        treatment,
        Inflow::from_intensity(1.0, 0.05, 10.0, nu),
        &[],
    )
    .unwrap();
    s.add_scalar(
        ScalarSpec::temperature(nu, PR, 0.0)
            .bc("plate", ScalarBc::Value(1.0))
            .bc("inlet", ScalarBc::Value(0.0)),
    )
    .unwrap();
    s.scalar_relax = 0.9;
    let (it, r) = s.solve(1e-7, 6000, |i, r| {
        if i % 500 == 0 {
            println!("  {i}: {r:?}");
        }
    });
    println!("Re {re:.0e}, {treatment:?}, first cell {first:.2e}: {it} iterations, {r:?}");
    s
}

/// Wall heat flux at `x`, interpolated between the wall's faces.
fn heat_flux_at(s: &Simple, x: f64) -> f64 {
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

/// Bulk (mixing-cup) temperature and bulk velocity of the cell column nearest `x`.
fn bulk_at(s: &Simple, x: f64) -> (f64, f64) {
    let cc = s.m.mesh.cell_centres();
    let vol = s.m.mesh.cell_volumes();
    let t = &s.scalar("T").unwrap().cells;
    let u = &s.u[0].cells;
    let xc = cc
        .iter()
        .map(|c| c[0])
        .min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs()))
        .unwrap();
    let (mut ut, mut uu, mut v) = (0.0, 0.0, 0.0);
    for c in 0..cc.len() {
        if (cc[c][0] - xc).abs() < 1e-9 {
            ut += u[c] * t[c] * vol[c];
            uu += u[c] * vol[c];
            v += vol[c];
        }
    }
    (ut / uu, uu / v)
}

/// Nusselt number and Darcy friction factor at `x`.
fn nu_f_at(s: &Simple, re: f64, x: f64) -> (f64, f64) {
    let alpha = DH / re / PR;
    let (tb, ub) = bulk_at(s, x);
    let nu = heat_flux_at(s, x) * DH / (alpha * (1.0 - tb));
    // cf_at normalises by ½ ρ U², U = 1 = U_b
    let f = 4.0 * cf_at(s, x) / (ub * ub);
    (nu, f)
}

fn gnielinski(re: f64, f: f64) -> f64 {
    (f / 8.0) * (re - 1000.0) * PR / (1.0 + 12.7 * (f / 8.0).sqrt() * (PR.powf(2.0 / 3.0) - 1.0))
}

fn petukhov(re: f64) -> f64 {
    (0.790 * re.ln() - 1.64).powi(-2)
}

fn dittus_boelter(re: f64) -> f64 {
    0.023 * re.powf(0.8) * PR.powf(0.4)
}

fn report(s: &Simple, re: f64) -> (f64, f64) {
    for xd in [20.0, 30.0, 40.0, 50.0] {
        let (nu, f) = nu_f_at(s, re, xd * DH);
        let (tb, ub) = bulk_at(s, xd * DH);
        let f_dean = 4.0 * 0.073 * (re / 2.0).powf(-0.25);
        println!(
            "x/D_h {xd:.0}: T_b {tb:.3}, U_b {ub:.4}; f {f:.4e} (Dean {:+.1} %, Petukhov {:+.1} %); Nu {nu:.1} \
             (Gnielinski own f {:+.1} %, Gnielinski Petukhov f {:+.1} %, Dittus-Boelter {:+.1} %)",
            percent(f, f_dean),
            percent(f, petukhov(re)),
            percent(nu, gnielinski(re, f)),
            percent(nu, gnielinski(re, petukhov(re))),
            percent(nu, dittus_boelter(re)),
        );
    }
    nu_f_at(s, re, 50.0 * DH)
}

/// Check the developed channel at x = 50 D_h: mass conserved, the flow and the heat transfer
/// fully developed (within 1 % between 40 and 50 D_h), the friction factor against Dean and
/// the Nusselt number against Gnielinski (with the run's own f) and Dittus–Boelter.
fn check(s: &Simple, re: f64, tol_f: f64, tol_gnielinski: f64, tol_dittus: f64) {
    let (nu, f) = report(s, re);
    let (nu40, f40) = nu_f_at(s, re, 40.0 * DH);
    let flow = |name: &str| {
        let p = s.m.mesh.patch(name).unwrap();
        (p.start..p.start + p.len).map(|f| s.flux[f]).sum::<f64>()
    };
    assert!(
        (flow("outlet") + flow("inlet")).abs() < 1e-6 * flow("outlet"),
        "mass not conserved"
    );
    assert!(
        (nu / nu40 - 1.0).abs() < 0.01 && (f / f40 - 1.0).abs() < 0.01,
        "not developed: Nu {nu40} -> {nu}, f {f40} -> {f}"
    );
    let f_dean = 4.0 * 0.073 * (re / 2.0).powf(-0.25);
    assert!((f / f_dean - 1.0).abs() < tol_f, "f {f} against Dean {f_dean}");
    assert!(
        (nu / gnielinski(re, f) - 1.0).abs() < tol_gnielinski,
        "Nu {nu} against Gnielinski {}",
        gnielinski(re, f)
    );
    assert!(
        (nu / dittus_boelter(re) - 1.0).abs() < tol_dittus,
        "Nu {nu} against Dittus-Boelter {}",
        dittus_boelter(re)
    );
}

/// Slow (10–20 minutes): run with `--ignored`.
#[test]
#[ignore]
fn heated_channel_resolved_wall_re_2e4() {
    let s = heated_channel(2e4, 60, 1.0, WallTreatment::LowYPlus);
    // measured at x = 50 D_h: f −0.6 % (Dean), Nu +3.8 % (Gnielinski, own f), +8.7 % (Dittus–Boelter);
    // before SST took the cell mean of its ω sources next to walls (2026-12-19): −5.1 %, +4.5 %, +4.1 %.
    // Nu follows f, so it moved away from Dittus–Boelter's fit, which is good to 15–25 %: the
    // old agreement with it rested on a friction 5 % low
    check(&s, 2e4, 0.02, 0.06, 0.11);
}

/// Slow (a quarter of an hour on 4 cores): run with `--ignored`.
#[test]
#[ignore]
fn heated_channel_resolved_wall_re_1e5() {
    let s = heated_channel(1e5, 60, 1.0, WallTreatment::LowYPlus);
    // measured at x = 50 D_h: f +0.1 % (Dean), Nu +5.7 % (Gnielinski, own f), +3.8 % (Dittus–Boelter);
    // before 2026-12-19 (the ω cell mean): −4.5 %, +6.5 %, −0.5 %
    check(&s, 1e5, 0.02, 0.08, 0.06);
}

#[test]
fn heated_channel_wall_functions_re_1e5() {
    let s = heated_channel(1e5, 25, 40.0, WallTreatment::AllYPlus);
    // measured at x = 50 D_h: f +4.2 % (Dean), Nu 0.0 % (Gnielinski, own f), +2.5 % (Dittus–Boelter);
    // before 2026-12-19 (the ω cell mean): +3.1 %, 0.0 %, +1.4 %
    check(&s, 1e5, 0.06, 0.03, 0.04);
}

#[test]
fn heated_channel_wall_functions_re_5e5() {
    let s = heated_channel(5e5, 25, 40.0, WallTreatment::AllYPlus);
    // measured at x = 50 D_h: f +8.5 % (Dean), Nu +2.4 % (Gnielinski, own f), −0.7 % (Dittus–Boelter);
    // before 2026-12-19 (the ω cell mean): +7.2 %, +2.5 %, −1.9 %
    check(&s, 5e5, 0.10, 0.05, 0.05);
}
