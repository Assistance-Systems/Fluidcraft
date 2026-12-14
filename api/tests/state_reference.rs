// SPDX-License-Identifier: AGPL-3.0-or-later
//! A saved state opens with the reference values its run used. The pressure coefficient, the total
//! pressure coefficient, the skin friction coefficient and the acoustic power level divide by them,
//! and a restart file or a `.vtu` file does not keep them itself, so they come from the run folder
//! (`run.json`), then from the case the state is opened under, and only without either are they
//! made up (air at 1 m/s). Opened with made-up values, a water run at 2 m/s showed a pressure
//! coefficient 3300 times too large.

use fluidcraft_api::fields::{case_reference, FieldSet};
use fluidcraft_api::run::RunEvent;
use fluidcraft_api::states::{self, ReferenceFrom, SavedState, StateKind};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::results::{read_manifest, RunManifest};
use fluidcraft_post::{Evaluator, Reference};
use serde_json::json;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// A laminar steady finite-volume case around a ball in a block mesh, `speed` m/s in `fluid`, ten
/// iterations, results in a fresh folder; run to its end. The run's last fields come back too: what a
/// live scene of the run shows.
fn tiny_run(tag: &str, fluid: &str, speed: f64) -> (Session, PathBuf, Arc<FieldSet>) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-state-ref-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": speed, "fluid": fluid, "out": dir.join("out")})).unwrap();
    execute(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "solver.use_mesh", json!({"mesh": "Block"})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Tunnel sides", "kind": {"type": "wall", "slip": false}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Ten", "type": "steps", "steps": 10}})).unwrap();
    let last: Arc<Mutex<Option<Arc<FieldSet>>>> = Arc::default();
    let l = last.clone();
    s.tap = Some(Arc::new(move |_: u64, e: RunEvent| {
        if let RunEvent::Fields(f) = e {
            *l.lock().unwrap() = Some(f);
        }
    }));
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let live = last.lock().unwrap().take().expect("the run's last fields");
    (s, dir, live)
}

/// The run folder of the only run of `out`.
fn run_folder(out: &Path) -> PathBuf {
    let runs = fluidcraft_case::results::list(out);
    assert_eq!(runs.len(), 1, "{runs:?}");
    runs[0].1.clone()
}

/// The latest saved state of `kind` in `out`.
fn latest(out: &Path, kind: StateKind) -> SavedState {
    let l = states::list(out).unwrap();
    l.states.iter().filter(|s| s.kind == kind).max_by_key(|s| s.step).cloned().unwrap_or_else(|| panic!("no {kind:?} state in {:?}", l.states))
}

/// The values of a field of the first zone.
fn values(set: &FieldSet, name: &str) -> Vec<f64> {
    set.zones[0].field(name).unwrap_or_else(|| panic!("no field {name}")).values.to_vec()
}

/// The pressure coefficient the way the scenes derive it.
fn cp(set: &FieldSet) -> Vec<f64> {
    Evaluator::new(set, &[]).field(0, "Pressure coefficient").unwrap().values.to_vec()
}

/// Every reference value of `a` within the relative `tol` of `b`'s (zero pressure: absolutely).
fn same_reference(a: &Reference, b: &Reference, tol: f64) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= tol * x.abs().max(y.abs()).max(1.0e-300) || x == y;
    near(a.density, b.density) && near(a.speed, b.speed) && near(a.pressure, b.pressure) && near(a.viscosity, b.viscosity) && near(a.length, b.length) && near(a.area, b.area)
}

/// A saved state's fields, and what the load said of their reference values (it also says what it
/// reads, which is left out here).
fn load_noting(st: &SavedState, case: Option<&fluidcraft::case::Case>) -> (FieldSet, Vec<String>) {
    let notes = Mutex::new(vec![]);
    let set = states::load(st, case, &|m| notes.lock().unwrap().push(m.to_string())).unwrap();
    let said = notes.into_inner().unwrap().into_iter().filter(|n| n.contains("reference values")).collect();
    (set, said)
}

/// Take `reference` out of a run folder's `run.json`, as a run from before it was kept has it.
fn forget_reference(run: &Path) {
    let file = run.join("run.json");
    let mut j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&file).unwrap()).unwrap();
    assert!(j.as_object_mut().unwrap().remove("reference").is_some(), "the run kept a reference");
    std::fs::write(&file, serde_json::to_string_pretty(&j).unwrap()).unwrap();
    assert!(read_manifest(run).unwrap().reference.is_none());
}

/// A restart file of a water run at 2 m/s opens with the water's density and the 2 m/s its run
/// had, whichever case is open, and its pressure coefficient divides by ½ρU² of those.
#[test]
fn a_restart_state_opens_with_the_reference_of_its_run() {
    let (s, dir, live) = tiny_run("restart", "water", 2.0);
    let out = dir.join("out");
    let (rho, speed) = (live.reference.density, live.reference.speed);
    assert!(rho > 990.0 && rho < 1010.0 && speed == 2.0, "{:?}", live.reference);

    // the run folder keeps all six reference values of its run
    let kept = read_manifest(&run_folder(&out)).unwrap().reference.expect("a run keeps its reference values");
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    assert!(near(kept.density, rho) && near(kept.speed, speed) && near(kept.area, live.reference.area) && near(kept.length, live.reference.length), "{kept:?}");
    assert!(near(kept.pressure.unwrap(), live.reference.pressure) && near(kept.viscosity.unwrap(), live.reference.viscosity), "{kept:?}");
    assert!(kept.viscosity.unwrap() < 2e-6, "water: {:?}", kept.viscosity);

    let st = latest(&out, StateKind::Restart);
    let (loaded, notes) = load_noting(&st, Some(&s.case));
    assert!(same_reference(&loaded.reference, &live.reference, 1e-12), "the live snapshot's values: {:?} against {:?}", loaded.reference, live.reference);
    assert!(notes.iter().all(|n| !n.contains("reference values")), "the run's own values need no word: {notes:?}");
    assert_eq!(states::reference_warning(&st, Some(&s.case)), None);
    assert_eq!(states::reference_for(&st, Some(&s.case)).1, ReferenceFrom::Run);

    // without a case, and under another case (air at 1 m/s): still the run's
    let (alone, _) = load_noting(&st, None);
    assert!(same_reference(&alone.reference, &live.reference, 1e-12));
    let other = fluidcraft::case::Case::default();
    assert!(same_reference(&load_noting(&st, Some(&other)).0.reference, &live.reference, 1e-12));

    // the pressure coefficient is (p - p_ref) / (½ ρ U²) with the run's ρ and U
    let (p, c) = (values(&loaded, "Pressure"), cp(&loaded));
    let q = 0.5 * rho * speed * speed;
    assert!(p.iter().any(|p| *p != 0.0), "ten iterations have made a pressure");
    for i in 0..p.len() {
        let want = (p[i] - live.reference.pressure) / q;
        assert!((c[i] - want).abs() <= 1e-12 * want.abs().max(1e-30) + 1e-300, "cell {i}: {} against {want}", c[i]);
    }
    // and both are the live snapshot's: the restart file of the pressure-based solver holds p / ρ,
    // and the state shows it in Pa, as the snapshot does
    let (p_live, c_live) = (values(&live, "Pressure"), cp(&live));
    let (p_scale, c_scale) = (p_live.iter().fold(0.0_f64, |m, p| m.max(p.abs())), c_live.iter().fold(0.0_f64, |m, c| m.max(c.abs())));
    for i in 0..p.len() {
        assert!((p[i] - p_live[i]).abs() <= 1e-9 * p_scale, "cell {i}: pressure {} against {}", p[i], p_live[i]);
        assert!((c[i] - c_live[i]).abs() <= 1e-9 * c_scale, "cell {i}: coefficient {} against {}", c[i], c_live[i]);
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// A run folder from before the reference was kept has none in its `run.json`: a case opened
/// with the state gives it, as a live snapshot of that case takes it; with no case the values
/// are made up, and the note says so.
#[test]
fn a_run_from_before_the_reference_was_kept_takes_the_open_cases() {
    let (s, dir, live) = tiny_run("older", "air", 20.0);
    let out = dir.join("out");
    forget_reference(&run_folder(&out));
    assert_eq!(live.reference.speed, 20.0);

    let st = latest(&out, StateKind::Restart);
    let (with_case, notes) = load_noting(&st, Some(&s.case));
    assert!(same_reference(&with_case.reference, &live.reference, 1e-12), "{:?} against {:?}", with_case.reference, live.reference);
    assert_eq!(with_case.reference.speed, 20.0);
    let said = states::reference_warning(&st, Some(&s.case)).expect("a word about where the values come from");
    assert!(said.contains("open case"), "{said}");
    assert_eq!(notes, [said], "the note callback says it too");
    assert_eq!(states::reference_for(&st, Some(&s.case)).1, ReferenceFrom::Case);
    assert!(same_reference(&case_reference(&s.case).unwrap(), &live.reference, 1e-12));

    // without a case: made up, and said
    let (alone, notes) = load_noting(&st, None);
    assert_eq!(alone.reference, Reference::default());
    assert_eq!(states::reference_for(&st, None).1, ReferenceFrom::MadeUp);
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].contains("made-up") && notes[0].contains("no case"), "{notes:?}");
    // the coefficient then divides by ½ · 1.2 · 1², as before: 400 times more than the run's 20 m/s
    let (p, c) = (values(&alone, "Pressure"), cp(&alone));
    let i = p.iter().position(|p| p.abs() > 0.0).expect("a pressure");
    assert!((c[i] - p[i] / 0.6).abs() <= 1e-12 * c[i].abs(), "{} against {}", c[i], p[i] / 0.6);

    // the run's post file keeps its own reference whatever the manifest says
    let post = latest(&out, StateKind::Fields);
    let (fields, notes) = load_noting(&post, None);
    assert!(same_reference(&fields.reference, &live.reference, 1e-6), "{:?}", fields.reference);
    assert!(notes.is_empty() && states::reference_warning(&post, None).is_none(), "{notes:?}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A `.vtu` file of a program has no run: it opens with the case's reference values, and made-up
/// ones without a case.
#[test]
fn a_vtu_state_opens_with_the_open_cases_reference() {
    let (s, dir, live) = tiny_run("vtu", "water", 2.0);
    let prog = dir.join("program");
    std::fs::create_dir_all(&prog).unwrap();
    std::env::set_var("FLUIDCRAFT_CACHE", dir.join("cache"));
    let fluidcraft_api::fields::ZoneMesh::Poly(mesh) = &live.zones[0].mesh else { panic!("a polyhedral zone") };
    let velocity: Vec<[f64; 3]> = values(&live, "Velocity").as_chunks::<3>().0.to_vec();
    let pressure = values(&live, "Pressure");
    fluidcraft_mesh::vtk::write_vtu(&prog.join("mesh.vtu"), mesh, &[]).unwrap();
    let fields = [fluidcraft_mesh::vtk::CellField::Vector("U", &velocity), fluidcraft_mesh::vtk::CellField::Scalar("p", &pressure)];
    fluidcraft_mesh::vtk::write_vtu(&prog.join("fields_001.00.vtu"), mesh, &fields).unwrap();

    let l = states::list(&prog).unwrap();
    let st = l.states.iter().find(|s| s.kind == StateKind::Vtu).cloned().expect("the .vtu state");
    let (loaded, notes) = load_noting(&st, Some(&s.case));
    assert!(same_reference(&loaded.reference, &live.reference, 1e-12), "{:?} against {:?}", loaded.reference, live.reference);
    assert_eq!(states::reference_for(&st, Some(&s.case)).1, ReferenceFrom::Case);
    assert_eq!(notes.len(), 1, "{notes:?}");
    // the same pressure over the same ½ρU² as the run's own snapshot
    let (c, c_live) = (cp(&loaded), cp(&live));
    let worst = c.iter().zip(&c_live).map(|(a, b)| (a - b).abs() / (b.abs() + 1e-9)).fold(0.0, f64::max);
    assert!(worst < 1e-6, "the pressure coefficient of the opened state differs from the run's by {worst}");

    // made up without a case: the water run's coefficient comes out 3300 times too large
    let (alone, notes) = load_noting(&st, None);
    assert_eq!(alone.reference, Reference::default());
    assert!(notes.iter().any(|n| n.contains("made-up")), "{notes:?}");
    let i = pressure.iter().position(|p| p.abs() > 0.0).expect("a pressure");
    let ratio = cp(&alone)[i] / c_live[i];
    assert!((ratio - live.reference.density * 4.0 / 1.2).abs() < 1e-3 * ratio, "{ratio}");
    std::env::remove_var("FLUIDCRAFT_CACHE");
    std::fs::remove_dir_all(&dir).ok();
}

/// A lattice run saves its states as post files, which keep the reference of the snapshot they
/// were saved from; its manifest keeps the same values (and its restart files hold distributions,
/// not fields, so they do not open).
#[test]
fn a_lattice_run_state_opens_with_its_reference() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-state-ref-lattice-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out"), "cells": 8, "flow_throughs": 0.2, "device": "cpu"})).unwrap();
    let ctx = s.report_context().unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    let out = dir.join("out");
    let kept: RunManifest = read_manifest(&run_folder(&out)).unwrap();
    let kept = kept.reference.expect("the run keeps its reference values");
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-12 * x.abs().max(y.abs());
    assert!(near(kept.density, ctx.rho) && near(kept.speed, ctx.speed) && near(kept.area, ctx.frontal_area) && near(kept.length, ctx.length), "{kept:?}");
    assert!(kept.pressure == Some(0.0) && near(kept.viscosity.unwrap(), s.case.tunnel.nu), "{kept:?}");
    let post = latest(&out, StateKind::Fields);
    let (loaded, notes) = load_noting(&post, Some(&s.case));
    let r = loaded.reference;
    assert!(near(r.density, kept.density) && near(r.speed, kept.speed) && near(r.area, kept.area) && near(r.length, kept.length) && r.pressure == 0.0, "{r:?} against {kept:?}");
    assert!(notes.is_empty(), "{notes:?}");
    // the case alone gives the same values as the run
    let c = case_reference(&s.case).unwrap();
    assert!(same_reference(&c, &r, 1e-6), "{c:?} against {r:?}");
    std::fs::remove_dir_all(&dir).ok();
}
