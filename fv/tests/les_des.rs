// SPDX-License-Identifier: AGPL-3.0-or-later
//! Large-eddy and detached-eddy simulation through the solver contract on a tiny channel: the
//! models build from the case, take the automatic time step, stay finite over a few steps with
//! a disturbed start, gather time statistics, take synthetic inflow turbulence and restart from
//! a checkpoint exactly.

use fluidcraft_case::checkpoint::{Reader, Writer};
use fluidcraft_case::scale_resolving::{
    DesBase, DesVariant, ScaleResolving, Statistics, SubgridModel,
};
use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::FieldSource;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use serde_json::json;

/// A channel 2 × 0.5 × 0.5 m of 10 × 6 × 4 cells: inflow at x = 0, walls at y = 0 and 0.5,
/// symmetry planes at z = 0 and 0.5.
fn mesh() -> fluidcraft_mesh::PolyMesh {
    BlockMesh::new([10, 6, 4], [0.0; 3], [2.0, 0.5, 0.5])
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .side(4, "sides", PatchKind::Symmetry)
        .side(5, "sides", PatchKind::Symmetry)
        .build()
        .unwrap()
}

fn setup(turbulence: &str, time: &str, sr: ScaleResolving) -> Setup {
    let mut s: Setup = serde_json::from_value(json!({
        "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
        "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Air"}, "time": time,
                     "turbulence": turbulence, "gravity": null,
                     "initial": {"type": "uniform", "velocity": [1.0, 0.0, 0.0]}}],
        "regions": [{"name": "Channel", "physics": "Flow",
                     "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                     "boundaries": [
                        {"name": "Inflow", "surfaces": ["inlet"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                        {"name": "Outflow", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                        {"name": "Walls", "surfaces": ["walls"], "type": "wall"},
                        {"name": "Sides", "surfaces": ["sides"], "type": "symmetry"}]}]
    }))
    .unwrap();
    s.physics.0[0].scale_resolving = Some(sr);
    s
}

/// Statistics from the first step on.
fn from_the_start() -> ScaleResolving {
    let mut sr = ScaleResolving::default();
    sr.statistics_start.set(0.0);
    sr
}

/// A repeatable disturbance of the velocity, so the subgrid models see resolved eddies.
fn disturb(s: &mut FvSolver) {
    let cc = s.flow.m.mesh.cell_centres();
    for (c, x) in cc.iter().enumerate() {
        let (a, b) = (
            std::f64::consts::TAU * x[0],
            std::f64::consts::TAU * 2.0 * x[2],
        );
        s.flow.u[1].cells[c] += 0.2 * a.sin() * b.cos();
        s.flow.u[2].cells[c] += 0.2 * a.cos() * b.sin();
    }
}

fn run(mut s: FvSolver, steps: usize) -> FvSolver {
    let dt = s.max_dt().expect("an automatic time step");
    // Courant ½ (LES) or 1 (DES) at 1 m/s in cells of V^(1/3) = 0.128 m
    assert!(dt > 0.06 && dt < 0.13, "{dt}");
    for _ in 0..steps {
        step_coupled(&mut s, &mut [], dt, 8, 0.0).unwrap();
    }
    s
}

fn finite(s: &FvSolver, what: &str) {
    for u in &s.flow.u {
        assert!(
            u.cells.iter().all(|v| v.is_finite()),
            "{what}: velocity"
        );
    }
    assert!(
        s.flow.p.cells.iter().all(|v| v.is_finite()),
        "{what}: pressure"
    );
    let nut = s.flow.turbulence.as_ref().unwrap().nut();
    assert!(
        nut.iter().all(|v| v.is_finite() && *v >= 0.0),
        "{what}: eddy viscosity"
    );
}

#[test]
fn les_subgrid_models_run_a_few_finite_steps() {
    for subgrid in [
        SubgridModel::Wale,
        SubgridModel::Smagorinsky,
        SubgridModel::DynamicSmagorinsky,
    ] {
        let mut sr = from_the_start();
        sr.subgrid = subgrid;
        sr.refresh();
        let mut s = FvSolver::new(&setup("les", "transient", sr), "Channel", mesh()).unwrap();
        assert!(s.name().contains("LES"), "{}", s.name());
        disturb(&mut s);
        let s = run(s, 3);
        let what = format!("{subgrid:?}");
        finite(&s, &what);
        let nut = s.flow.turbulence.as_ref().unwrap().nut();
        assert!(
            nut.iter().any(|v| *v > 0.0),
            "{what}: the subgrid model is on"
        );
        let names: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
        for f in [
            "Mean velocity",
            "Velocity RMS",
            "Resolved turbulent kinetic energy",
            "Subgrid filter width",
            "Courant number",
        ] {
            assert!(names.iter().any(|n| n == f), "{what}: {f} in {names:?}");
        }
        assert_eq!(s.stats.as_ref().unwrap().samples, 3);
    }
}

#[test]
fn des_variants_run_a_few_finite_steps() {
    for (base, variant) in [
        (DesBase::KOmegaSst, DesVariant::Des),
        (DesBase::KOmegaSst, DesVariant::Ddes),
        (DesBase::KOmegaSst, DesVariant::Iddes),
        (DesBase::SpalartAllmaras, DesVariant::Ddes),
        (DesBase::SpalartAllmaras, DesVariant::Iddes),
    ] {
        let sr = ScaleResolving {
            des_base: base,
            des: variant,
            ..from_the_start()
        };
        let mut s = FvSolver::new(&setup("des", "transient", sr), "Channel", mesh()).unwrap();
        assert!(s.name().contains("DES"), "{}", s.name());
        disturb(&mut s);
        let s = run(s, 3);
        let what = format!("{base:?} {variant:?}");
        finite(&s, &what);
        let names: Vec<String> = s.names(0).into_iter().map(|f| f.name).collect();
        assert!(
            names.iter().any(|n| n == "DES LES region"),
            "{what}: {names:?}"
        );
        assert!(
            names.iter().any(|n| n == "Mean pressure"),
            "{what}: {names:?}"
        );
    }
}

#[test]
fn les_restart_continues_the_statistics_exactly() {
    let make = || {
        FvSolver::new(
            &setup("les", "transient", from_the_start()),
            "Channel",
            mesh(),
        )
        .unwrap()
    };
    let mut first = make();
    disturb(&mut first);
    let mut a = run(first, 2);
    let mut w = Writer::new();
    w.object("fv", &a);
    let bytes = w.finish();
    let mut b = make();
    Reader::new(bytes).unwrap().object("fv", &mut b).unwrap();
    assert_eq!(a.stats, b.stats);
    let dt = a.max_dt().unwrap();
    for x in [&mut a, &mut b] {
        step_coupled(x, &mut [], dt, 8, 0.0).unwrap();
    }
    let (sa, sb) = (a.stats.as_ref().unwrap(), b.stats.as_ref().unwrap());
    assert_eq!(sa.samples, 3);
    let diff = sa.mean_u[0]
        .iter()
        .zip(&sb.mean_u[0])
        .map(|(x, y)| (x - y).abs())
        .fold(0.0, f64::max);
    assert!(diff < 1e-12, "{diff}");
}

#[test]
fn statistics_of_a_laminar_transient_run_when_switched_on() {
    let off = FvSolver::new(
        &setup("laminar", "transient", from_the_start()),
        "Channel",
        mesh(),
    )
    .unwrap();
    assert!(off.stats.is_none() && off.max_dt().is_none());
    let sr = ScaleResolving {
        statistics: Statistics::On,
        ..from_the_start()
    };
    let mut s = FvSolver::new(&setup("laminar", "transient", sr), "Channel", mesh()).unwrap();
    step_coupled(&mut s, &mut [], 0.02, 8, 0.0).unwrap();
    assert_eq!(s.stats.as_ref().unwrap().samples, 1);
}

#[test]
fn steady_les_is_a_plain_error() {
    let e = FvSolver::new(
        &setup("les", "steady", ScaleResolving::default()),
        "Channel",
        mesh(),
    )
    .err()
    .unwrap();
    assert!(e.message.contains("transient") && e.hint.is_some(), "{e}");
}

/// The velocity of the inlet faces.
fn inlet(s: &FvSolver) -> Vec<[f64; 3]> {
    let m = &s.flow.m;
    let ni = m.n_internal();
    let k = m
        .mesh
        .patches()
        .iter()
        .position(|p| p.name == "inlet")
        .unwrap();
    m.mesh.patches()[k]
        .faces()
        .map(|f| [0, 1, 2].map(|i| s.flow.u[i].boundary[f - ni]))
        .collect()
}

#[test]
fn synthetic_inflow_turbulence_at_the_inlet() {
    let mut sr = from_the_start();
    sr.synthetic_inflow = true;
    let mut case = setup("les", "transient", sr);
    // 5 % turbulence intensity at the inlet
    let nu = 1.8e-5 / 1.2;
    let mut t = InletTurbulence::auto(1.0, nu);
    t.intensity.set(0.05);
    t.refresh(1.0, nu);
    case.regions.0[0].boundaries.0[0].turbulence = Some(t);
    let make = || FvSolver::new(&case, "Channel", mesh()).unwrap();
    let s = make();
    assert!(inlet(&s).iter().all(|u| *u == [1.0, 0.0, 0.0]));
    let mut a = run(s, 2);
    finite(&a, "synthetic inflow");
    // fluctuations of about 5 % of the 1 m/s inflow in every component
    let u = inlet(&a);
    let ms = u
        .iter()
        .map(|v| (v[0] - 1.0).powi(2) + v[1].powi(2) + v[2].powi(2))
        .sum::<f64>()
        / (3.0 * u.len() as f64);
    assert!(ms.sqrt() > 0.015 && ms.sqrt() < 0.15, "{}", ms.sqrt());
    // a restart carries on with the same eddies
    let mut w = Writer::new();
    w.object("fv", &a);
    let mut b = make();
    Reader::new(w.finish())
        .unwrap()
        .object("fv", &mut b)
        .unwrap();
    let dt = a.max_dt().unwrap();
    for x in [&mut a, &mut b] {
        step_coupled(x, &mut [], dt, 8, 0.0).unwrap();
    }
    assert_ne!(inlet(&a), u);
    assert_eq!(inlet(&a), inlet(&b));
    // without the switch the inflow stays steady
    let plain = run(
        FvSolver::new(
            &setup("les", "transient", from_the_start()),
            "Channel",
            mesh(),
        )
        .unwrap(),
        1,
    );
    assert!(inlet(&plain).iter().all(|u| *u == [1.0, 0.0, 0.0]));
}
