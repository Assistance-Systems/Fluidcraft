// SPDX-License-Identifier: AGPL-3.0-or-later
//! Smoke runs of the models added with the turbulence "zoo" on the zero-pressure-gradient flat
//! plate of the NASA Turbulence Modeling Resource (TMR; Re = 5 million per unit length, run
//! incompressible, TMR's layout and free stream), on coarse meshes that run in seconds:
//!
//! * standard and RNG k-ε with wall functions (first cell at y+ ≈ 50) and all-y+ two layers
//!   (y+ ≈ 40), the standard model also with Kato–Launder production: the boundary layer turns
//!   turbulent and C_f at x = 0.97 lies near TMR's SST value;
//! * SST-SAS is SST in an attached boundary layer (Q_SAS = 0 in the log layer);
//! * the quadratic constitutive relation on SA and SST converges on the plate and changes the
//!   skin friction of a two-dimensional boundary layer little (it moves the normal stresses,
//!   not the shear stress).
//!
//! The validation against the full TMR grids is in validation/fv-flat-plate-ske and
//! fv-flat-plate-rng.

mod common;

use common::*;
use fluidcraft_case::turbulence_options::QcrVariant;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::turbulence::qcr::Qcr;
use fluidcraft_fv::turbulence::sas::Sas;
use fluidcraft_fv::turbulence::{Inflow, KOmegaSst, Model, WallTreatment};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::PolyMesh;

/// Like `solve_plate`, with the quadratic constitutive relation `qcr` on the model.
fn plate(
    mesh: PolyMesh,
    model: Model,
    treatment: WallTreatment,
    inflow: Inflow,
    iterations: usize,
    qcr: Option<QcrVariant>,
) -> Simple {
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
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(model, treatment, inflow, &[]).unwrap();
    s.turbulence.as_mut().unwrap().qcr = qcr.map(Qcr::new);
    let (it, r) = s.solve(1e-7, iterations, |_, _| {});
    println!(
        "{} {treatment:?} QCR {qcr:?}: {it} iterations, {r:?}",
        model.label()
    );
    assert!(r.u[0] < 1e-6 && r.p < 1e-5, "not converged: {r:?}");
    let t = s.turbulence.as_ref().unwrap();
    assert!(t.nut().iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(
        t.nut().iter().cloned().fold(0.0, f64::max) / NU > 100.0,
        "the boundary layer is turbulent"
    );
    s
}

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

/// TMR incompressible SA at x = 0.97 on the finest grid (FUN3D, 545 × 385).
const CF_TMR_SA_097: f64 = 2.729_090_163e-3;

/// Laminar (Blasius) skin friction 0.664 / √Re_x.
fn laminar(x: f64) -> f64 {
    0.664 / (x / NU).sqrt()
}

/// Standard k-ε with wall functions, and with all-y+ two layers and Kato–Launder production
/// (which leaves a thin shear layer alone: S = Ω there): turbulent from the leading edge (C_f
/// at x = 0.05 well above the laminar value) and C_f within 8 % of TMR's SST at x = 0.97 (the
/// tolerance of SST's own coarse-mesh tests).
#[test]
fn standard_k_epsilon_on_the_plate() {
    for (kl, treatment, y_plus) in [
        (false, WallTreatment::WallFunctions, 50.0),
        (true, WallTreatment::AllYPlus, 40.0),
    ] {
        let model = Model::StandardKEpsilon { kato_launder: kl };
        let s = plate(
            tmr_mesh(16, 60, 30, y_plus),
            model,
            treatment,
            tmr_freestream(),
            1500,
            None,
        );
        let label = format!("{}, {treatment:?}, y+ {y_plus}", model.label());
        let c = cf(&s, &label);
        // measured +3.9 % (wall functions) and +3.4 % (all y+)
        assert!((c / CF_TMR_SST_097 - 1.0).abs() < 0.08, "{label}: C_f {c}");
        assert!(
            cf_at(&s, 0.05) > 2.5 * laminar(0.05),
            "{label}: laminar at x = 0.05"
        );
    }
}

/// RNG k-ε with wall functions and with all-y+ two layers, as the standard model.
#[test]
fn rng_k_epsilon_on_the_plate() {
    for (treatment, y_plus) in [
        (WallTreatment::WallFunctions, 50.0),
        (WallTreatment::AllYPlus, 40.0),
    ] {
        let model = Model::RngKEpsilon {
            kato_launder: false,
        };
        let s = plate(
            tmr_mesh(16, 60, 30, y_plus),
            model,
            treatment,
            tmr_freestream(),
            1500,
            None,
        );
        let label = format!("{}, {treatment:?}, y+ {y_plus}", model.label());
        let c = cf(&s, &label);
        assert!((c / CF_TMR_SST_097 - 1.0).abs() < 0.08, "{label}: C_f {c}");
        assert!(
            cf_at(&s, 0.05) > 2.5 * laminar(0.05),
            "{label}: laminar at x = 0.05"
        );
    }
}

/// SST-SAS in a steady attached boundary layer: the von Kármán length is that of the log law,
/// Q_SAS vanishes there, and the skin friction is SST's within 1 %.
#[test]
fn sst_sas_is_sst_in_an_attached_boundary_layer() {
    let run = |model: Model| {
        plate(
            tmr_mesh(16, 60, 30, 40.0),
            model,
            WallTreatment::AllYPlus,
            tmr_freestream(),
            2000,
            None,
        )
    };
    let sst = run(Model::KOmegaSst);
    let sas = run(Model::SstSas);
    let (a, b) = (cf(&sst, "SST"), cf(&sas, "SST-SAS"));
    // measured: the same to six digits
    assert!((b / a - 1.0).abs() < 0.01, "SAS {b} against SST {a}");
    let t = sas.turbulence.as_ref().unwrap();
    let model: &KOmegaSst = t.model.as_any().downcast_ref().unwrap();
    let q: &Sas = model.sas.as_ref().unwrap();
    // where the source acts at all, it is small against the destruction β ω² of the ω equation
    let omega = t.omega().unwrap();
    let active = (0..q.source.len())
        .filter(|&c| q.source[c] > 0.01 * 0.075 * omega[c] * omega[c])
        .count();
    println!(
        "Q_SAS above 1 % of β ω² in {active} of {} cells",
        q.source.len()
    );
    assert!(active * 20 < q.source.len(), "{active} cells");
}

/// QCR on SA and SST: in a two-dimensional boundary layer it splits the normal stresses and
/// leaves the shear stress; their streamwise gradient moves C_f by about 1 %, and the run
/// converges as without it. (SA gives +0.8 % against TMR's SA on this mesh without QCR.)
#[test]
fn qcr_on_sa_and_sst_on_the_plate() {
    for (model, reference) in [
        (Model::SpalartAllmaras, CF_TMR_SA_097),
        (Model::KOmegaSst, CF_TMR_SST_097),
    ] {
        let s = plate(
            tmr_mesh(16, 60, 30, 40.0),
            model,
            WallTreatment::AllYPlus,
            tmr_freestream(),
            2000,
            Some(QcrVariant::Qcr2000),
        );
        let c = cf(&s, &format!("{} with QCR2000", model.label()));
        // measured: SA +1.8 % against TMR's SA
        assert!(
            (c / reference - 1.0).abs() < 0.03,
            "{}: C_f {c} against {reference}",
            model.label()
        );
    }
}

/// One run chosen with environment variables, logging the residuals and the ranges of k, ε and
/// ν_t every 50 iterations: `ZOO_MODEL` = ske | rng | sas | sst | sa, `ZOO_WT` = wf | all | low,
/// `ZOO_YP`, `ZOO_NY`, `ZOO_IT`, `ZOO_KL` = 1 (Kato–Launder), `ZOO_QCR` = 1.
#[test]
#[ignore]
fn survey() {
    let var = |n: &str, d: &str| std::env::var(n).unwrap_or_else(|_| d.to_string());
    let kl = var("ZOO_KL", "0") == "1";
    let model = match var("ZOO_MODEL", "rng").as_str() {
        "ske" => Model::StandardKEpsilon { kato_launder: kl },
        "sas" => Model::SstSas,
        "sst" => Model::KOmegaSst,
        "sa" => Model::SpalartAllmaras,
        _ => Model::RngKEpsilon { kato_launder: kl },
    };
    let treatment = match var("ZOO_WT", "wf").as_str() {
        "all" => WallTreatment::AllYPlus,
        "low" => WallTreatment::LowYPlus,
        _ => WallTreatment::WallFunctions,
    };
    let yp: f64 = var("ZOO_YP", "50").parse().unwrap();
    let ny: usize = var("ZOO_NY", "30").parse().unwrap();
    let iterations: usize = var("ZOO_IT", "1500").parse().unwrap();
    let every: usize = var("ZOO_EVERY", "50").parse().unwrap();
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
    let mut s = Simple::new(FvMesh::new(tmr_mesh(16, 60, ny, yp)), &bcs, settings).unwrap();
    s.set_velocity(|_| [1.0, 0.0, 0.0]);
    s.enable_turbulence(model, treatment, tmr_freestream(), &[])
        .unwrap();
    if var("ZOO_QCR", "0") == "1" {
        s.turbulence.as_mut().unwrap().qcr = Some(Qcr::new(QcrVariant::Qcr2000));
    }
    let range = |v: &[f64]| {
        v.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
                (a.min(*x), b.max(*x))
            })
    };
    for it in 0..iterations {
        let r = s.iterate();
        if it % every == 0 || !r.p.is_finite() {
            let t = s.turbulence.as_ref().unwrap();
            let fields: Vec<String> = t
                .model
                .fields()
                .iter()
                .map(|f| {
                    let (a, b) = range(&f.cells);
                    format!("{} {a:.2e}..{b:.2e}", f.name)
                })
                .collect();
            let (a, b) = range(t.nut());
            println!(
                "{it:5} u {:.2e} p {:.2e} t {:.2e} {:.2e} | {} | nut/nu {:.2e}..{:.2e}",
                r.u[0],
                r.p,
                r.turbulence[0],
                r.turbulence[1],
                fields.join(" "),
                a / NU,
                b / NU
            );
            if !r.p.is_finite() {
                break;
            }
        }
        if std::env::var("ZOO_FLOOR").is_ok() {
            let t = s.turbulence.as_ref().unwrap();
            let f = t.model.fields();
            let cc = s.m.mesh.cell_centres();
            for (c, centre) in cc.iter().enumerate().take(s.m.n_cells()) {
                if f[1].cells[c] < 1e-19 {
                    let ke: &fluidcraft_fv::turbulence::ke::KEpsilon =
                        t.model.as_any().downcast_ref().unwrap();
                    println!("  it {it}: floor in cell {c} at {:?}: k {:.3e} nut/nu {:.3e} lambda {:.3} y {:.3e}", centre, f[0].cells[c], t.nut()[c] / NU, ke.lambda[c], t.y[c]);
                }
            }
        }
    }
    cf(&s, "survey");
}
