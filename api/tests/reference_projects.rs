// SPDX-License-Identifier: AGPL-3.0-or-later
//! The projects shipped to users, opened and run through Studio's command layer. Copy each
//! project first: no checkout-relative assets or test-only solver setup may be needed.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

/// Copy the files of project `id` that `package-files.txt` lists (one `<id>/<file>` per line) and no others. The
/// Windows package ships exactly those, so a file that is in the project's folder but not in the list must be
/// missing here too, and fail the test, not pass it. A listed file that is not in the folder fails it as well.
fn copy_project(id: &str, destination: &Path) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/reference-cases");
    let list = std::fs::read_to_string(root.join("package-files.txt")).unwrap();
    let prefix = format!("{id}/");
    let files: Vec<&str> = list.lines().map(str::trim).filter_map(|line| line.strip_prefix(prefix.as_str())).collect();
    assert!(!files.is_empty(), "package-files.txt lists no file of the project {id}");
    for file in files {
        let source = root.join(id).join(file);
        assert!(source.is_file(), "package-files.txt lists {id}/{file}, which is not in examples/reference-cases/{id}");
        let target = destination.join(file);
        std::fs::create_dir_all(target.parent().unwrap()).unwrap();
        std::fs::copy(&source, &target).unwrap();
    }
}

/// A new folder name for a test of project `id`. The project and the purpose are in it, with the process and the
/// clock: two tests that start in the same clock tick must not share a folder, as each deletes its own at the end.
fn scratch(id: &str, purpose: &str) -> PathBuf {
    let unique = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_nanos();
    std::env::temp_dir().join(format!("FluidCraft reference {id} {purpose} {} {unique}", std::process::id()))
}

fn run_project(id: &str) {
    let copy = scratch(id, "run").join(id);
    copy_project(id, &copy);
    println!("{id}: project and results in {}", copy.display());

    let mut session = Session::default();
    execute(&mut session, "case.open", json!({"path": copy.join("case.fluidcraft.toml")})).unwrap();
    assert!(session.case.tunnel.out.starts_with(&copy), "output must stay beside the copied project");
    let check = execute(&mut session, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{id}: {check}");
    // what stands above Studio's tree when the project is opened: a case we ship has nothing to put right
    let to_do: Vec<String> = session.issues().into_iter().filter(|i| i.severity != fluidcraft::case::Severity::Info).map(|i| i.message).collect();
    assert!(to_do.is_empty(), "{id}: {to_do:?}");
    if id != "fv-cylinder-2d1" {
        assert!(!session.case.tables.0.is_empty(), "the comparison profile must be included");
    }
    for table in session.case.tables.iter() {
        assert!(table.rows.len() >= 2, "{id}: {} has no reference profile", table.name);
        assert!(table.rows.iter().all(|row| row.len() == table.columns.len() && row.iter().all(|v| v.is_finite())), "{id}: {} has invalid reference data", table.name);
    }
    // Do not make a mesh cache first: this must cover Studio's first Open -> Run path.
    execute(&mut session, "run.start", json!({})).unwrap();
    let started = Instant::now();
    loop {
        let status = execute(&mut session, "run.status", json!({"wait_s": 30, "until_end": true})).unwrap().json;
        match status["state"].as_str() {
            Some("finished") => {
                println!("{id}: finished in {:.1} s, reason {}", started.elapsed().as_secs_f64(), status["reason"]);
                assert_eq!(status["reason"], "Residual limit", "the numerical checks require convergence: {status}");
                break;
            }
            Some("failed" | "stopped") => panic!("{id}: {status}"),
            _ => assert!(started.elapsed() < Duration::from_secs(600), "{id} timed out: {status}"),
        }
    }

    let reports = execute(&mut session, "report.get", json!({})).unwrap().json;
    let expected = std::fs::read_to_string(copy.join("expected.csv")).unwrap();
    let mut rows = expected.lines().filter(|line| !line.trim().is_empty() && !line.starts_with('#'));
    assert_eq!(rows.next(), Some("report,expected,absolute_tolerance"));
    let mut checked = 0;
    for row in rows {
        let columns: Vec<&str> = row.split(',').collect();
        assert_eq!(columns.len(), 3, "{row}");
        let reference = columns[1].parse::<f64>().unwrap();
        let tolerance = columns[2].parse::<f64>().unwrap();
        assert!(reference.is_finite() && tolerance.is_finite() && tolerance > 0.0, "{row}");
        let value = reports["reports"][columns[0]]["latest"].as_f64().unwrap_or(f64::NAN);
        println!("{id}: {} = {value:.8}; expected {reference:.8} +/- {tolerance}", columns[0]);
        assert!(value.is_finite() && (value - reference).abs() <= tolerance, "{id}: {}: {value} vs {reference} +/- {tolerance}", columns[0]);
        checked += 1;
    }
    assert!(checked > 0, "every project needs a numerical acceptance check");

    // Render the field scenes and read every plot through the same API Studio uses. Mesh
    // scenes have their own Studio renderer; the run above has already read their mesh.
    let scenes: Vec<String> = session.case.scenes.iter().filter(|scene| matches!(scene.kind, fluidcraft::case::SceneKind::Field(_))).map(|scene| scene.name.clone()).collect();
    assert!(!scenes.is_empty());
    for name in scenes {
        let picture = execute(&mut session, "scene.render", json!({"scene": name, "width": 320, "height": 200})).unwrap();
        assert_eq!(picture.images.len(), 1, "{id}: {name}");
    }
    for monitor in session.case.monitors.iter() {
        let plot = fluidcraft_api::plots::plot_of(&session, &monitor.name, None).unwrap();
        assert!(!plot.series.is_empty(), "{id}: {} has no data", monitor.name);
        for series in plot.series {
            assert!(!series.x.is_empty() && series.x.len() == series.y.len(), "{id}: {}", series.name);
            assert!(series.x.iter().chain(&series.y).all(|v| v.is_finite()), "{id}: {} contains missing/non-finite data", series.name);
        }
    }
    // Leave failed runs for diagnosis; successful copies are disposable and confined to this
    // uniquely created temporary project directory.
    let parent: PathBuf = copy.parent().unwrap().to_path_buf();
    drop(session);
    // The solver thread can still be closing its result files on Windows.
    let _ = std::fs::remove_dir_all(parent);
}

#[test]
fn fv_poiseuille_project() {
    run_project("fv-poiseuille");
}

#[test]
fn fv_cavity_re100_project() {
    run_project("fv-cavity-re100");
}

#[test]
fn fv_cylinder_2d1_project() {
    run_project("fv-cylinder-2d1");
}

/// Open a project in Studio, press Save, and move its folder: the paths in the saved case file are relative to it
/// (and `tables/reference.csv` already is), so the case opens from its new place with the files it finds there.
#[test]
fn a_saved_project_opens_from_a_moved_folder() {
    let id = "fv-poiseuille";
    let parent = scratch(id, "moved");
    let (first, second) = (parent.join("first").join(id), parent.join("second").join(id));
    copy_project(id, &first);
    let mut session = Session::default();
    execute(&mut session, "case.open", json!({"path": first.join("case.fluidcraft.toml")})).unwrap();
    assert!(session.case.tunnel.out.starts_with(&first), "the output folder is taken from the project's folder");
    execute(&mut session, "case.save", json!({})).unwrap();
    drop(session);
    std::fs::create_dir_all(second.parent().unwrap()).unwrap();
    std::fs::rename(&first, &second).unwrap();

    let mut session = Session::default();
    execute(&mut session, "case.open", json!({"path": second.join("case.fluidcraft.toml")})).unwrap();
    assert!(session.case.tunnel.out.starts_with(&second), "output must stay beside the moved project: {}", session.case.tunnel.out.display());
    let meshes: Vec<PathBuf> = session
        .case
        .meshes
        .iter()
        .filter_map(|m| match &m.kind {
            fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::File { path, .. } } => Some(path.clone()),
            _ => None,
        })
        .collect();
    assert!(!meshes.is_empty() && meshes.iter().all(|path| path.starts_with(&second) && path.is_file()), "mesh files: {meshes:?}");
    let profiles: Vec<PathBuf> = session.case.setup.regions.iter().flat_map(|r| r.boundaries.iter()).filter_map(|b| b.profile.as_ref().map(|p| p.file.clone())).collect();
    assert!(!profiles.is_empty() && profiles.iter().all(|path| path.starts_with(&second) && path.is_file()), "inlet profiles: {profiles:?}");
    let check = execute(&mut session, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{id}: {check}");
    assert!(session.case.tables.iter().all(|t| t.rows.len() >= 2), "the comparison profile is read from the moved folder");
    drop(session);
    let _ = std::fs::remove_dir_all(parent);
}
