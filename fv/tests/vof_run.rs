// SPDX-License-Identifier: AGPL-3.0-or-later
//! The free-surface solver behind the shared contracts: driven through `Solver`, saved and
//! restored through `Checkpointable`, the automatic time step explains itself, and the
//! preflight catches the usual mistakes.

#![allow(clippy::needless_range_loop)]

use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_case::{Checkpointable, Reader, Severity, Writer};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{help, FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

fn column(distort: f64, settings: Settings) -> TwoPhase {
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.4, 0.2], 0.4 / 24.0)
        .distort(distort)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [
        ("walls", FreeSurfaceBc::Wall([0.0; 3])),
        ("atmosphere", FreeSurfaceBc::Atmosphere(0.0)),
    ];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_water(|x| x[0] < 0.1 && x[1] < 0.12);
    s
}

#[test]
fn runs_through_the_solver_contract_and_restarts_exactly() {
    let mut run = FreeSurfaceRun::new(column(0.0, Settings::default()), TimeStepControl::default());
    assert!(run.dt.is_auto());
    let reports = [ReportSpec {
        id: "water".into(),
        quantity: ReportQuantity::VolumeIntegral {
            field: "Water fraction".into(),
            zone: None,
            component: 0,
        },
    }];
    let v0 = run.sample(&reports)[0].value;
    for _ in 0..40 {
        let dt = run.max_dt().unwrap();
        let info = step_coupled(&mut run, &mut [], dt, 1, 1e-3).unwrap();
        assert!(info.cfl_iface.unwrap() <= 0.25 + 1e-9, "{info:?}");
    }
    let why = run.dt.explain("Δt");
    println!("{why}");
    assert!(why.contains("Courant"), "{why}");
    let v1 = run.sample(&reports)[0].value;
    assert!(((v1 - v0) / v0).abs() < 1e-12);
    assert!(run.solver.mass_error().abs() < 1e-12);

    // Save, run on, restore, run on again: identical results.
    let mut w = Writer::new();
    run.save(&mut w);
    let bytes = w.finish();
    for _ in 0..5 {
        let dt = run.max_dt().unwrap();
        step_coupled(&mut run, &mut [], dt, 1, 1e-3).unwrap();
    }
    let reference = run.solver.alpha.cells.clone();
    let mut other = FreeSurfaceRun::new(column(0.0, Settings::default()), TimeStepControl::default());
    other.load(&mut Reader::new(bytes).unwrap()).unwrap();
    other.last.dt = other.dt.value;
    for _ in 0..5 {
        let dt = other.max_dt().unwrap();
        step_coupled(&mut other, &mut [], dt, 1, 1e-3).unwrap();
    }
    let diff = reference
        .iter()
        .zip(&other.solver.alpha.cells)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0, f64::max);
    assert!(diff < 1e-12, "restart differs by {diff}");
    assert!(run.fields().names(0).iter().any(|f| f.name == "Water fraction"));
}

#[test]
fn the_loads_on_each_wall_add_up_to_the_load_on_all_walls() {
    // the column's tank with its three walls named apart
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.4, 0.2], 0.4 / 24.0)
        .side(0, "wall 0", PatchKind::Wall)
        .side(1, "wall 1", PatchKind::Wall)
        .side(2, "wall 2", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let wall = FreeSurfaceBc::Wall([0.0; 3]);
    let bcs = [("wall 0", wall.clone()), ("wall 1", wall.clone()), ("wall 2", wall), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
    s.set_water(|x| x[0] < 0.1 && x[1] < 0.12);
    let mut run = FreeSurfaceRun::new(s, TimeStepControl::default());
    for _ in 0..10 {
        let dt = run.max_dt().unwrap();
        step_coupled(&mut run, &mut [], dt, 1, 1e-3).unwrap();
    }
    let loads = run.surface_loads();
    let mut names: Vec<&str> = loads.iter().map(|l| l.surface.as_str()).collect();
    names.sort_unstable();
    assert_eq!(names, ["wall 0", "wall 1", "wall 2"]);
    let all = run.wall_load([0.0; 3]);
    let scale = all.force.iter().map(|f| f.abs()).fold(0.0, f64::max);
    assert!(scale > 0.0, "the water weighs on the tank: {all:?}");
    for i in 0..3 {
        let (f, m) = (loads.iter().map(|l| l.force[i]).sum::<f64>(), loads.iter().map(|l| l.moment[i]).sum::<f64>());
        assert!((f - all.force[i]).abs() <= 1e-12 * scale, "force {i}: {f} against {}", all.force[i]);
        assert!((m - all.moment[i]).abs() <= 1e-12 * scale, "moment {i}: {m} against {}", all.moment[i]);
    }
    // each wall carries its own share
    assert!(loads.iter().filter(|l| l.force.iter().any(|f| f.abs() > 1e-6 * scale)).count() >= 2, "{loads:?}");
}

#[test]
fn preflight_catches_missing_gravity_and_irregular_surface_cells() {
    let ok = column(0.0, Settings::default());
    let issues = help::check(&ok, Some(1e-3), "Water and air");
    assert!(issues.is_empty(), "{issues:?}");

    let no_g = column(
        0.0,
        Settings {
            gravity: [0.0; 3],
            ..Default::default()
        },
    );
    let issues = help::check(&no_g, None, "Water and air");
    let g = issues
        .iter()
        .find(|i| i.rule == "vof.gravity.missing")
        .expect("gravity rule");
    assert_eq!(g.severity, Severity::Error);
    assert!(g.fix.is_some());

    let skewed = column(0.2, Settings::default());
    let issues = help::check(&skewed, None, "Water and air");
    assert!(issues.iter().any(|i| i.rule == "vof.mesh.surface_band"), "{issues:?}");
}

#[test]
fn glossary_covers_the_ui_terms() {
    for term in [
        "Free surface (VOF)",
        "Water fraction",
        "Pressure without hydrostatics",
        "Free-surface Courant number",
    ] {
        assert!(help::GLOSSARY.iter().any(|g| g.term == term), "{term}");
    }
}
