// SPDX-License-Identifier: AGPL-3.0-or-later
//! A part that could not be made (its file is gone, SolidCraft is not installed) is an error on
//! the part, where the case's issues, case.check, the verdict and the run say why the case has no
//! geometry; a run that needs no part (a finite-volume run on an imported mesh) is only warned.

use fluidcraft::case::{MeshKind, PolySource, Severity};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

/// Opening a case and starting a run make the parts again: the tests of this file take turns, so
/// the failures one has noted are not forgotten by another.
static ONE_AT_A_TIME: Mutex<()> = Mutex::new(());

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-part-not-made-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn ball_stl(file: &Path) {
    fluidcraft::stl::write_stl(file, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
}

fn issue<'a>(issues: &'a Value, rule: &str) -> Option<&'a Value> {
    issues.as_array().unwrap().iter().find(|i| i["rule"] == rule)
}

/// What an agent reads of the part's failure, in the issues of one command's reply.
fn is_error_on(r: &Value, node: &str, words: &[&str]) {
    let i = issue(&r["issues"], "part.not_made").unwrap_or_else(|| panic!("no issue for the part: {r}"));
    assert_eq!((&i["severity"], &i["node"]), (&json!("error"), &json!(node)), "{i}");
    let message = i["message"].as_str().unwrap();
    assert!(words.iter().all(|w| message.contains(w)), "{words:?} in {i}");
    assert!(i["hint"].as_str().unwrap().contains("case.open"), "{i}");
}

#[test]
fn a_part_that_could_not_be_made_is_an_error_on_the_part() {
    let _turn = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tmp("parts");
    let stl = dir.join("wing.stl");
    ball_stl(&stl);
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    execute(&mut s, "parts.add", json!({"name": "Wing", "source": {"type": "discrete", "file": stl}})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.1, "device": "cpu"})).unwrap();
    let file = dir.join("wing.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    // with its part, the case has no such issue
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(issue(&check["issues"], "part.not_made").is_none(), "{check}");

    // the file is gone when the case is opened again
    std::fs::remove_file(&stl).unwrap();
    let mut t = Session::default();
    let opened = execute(&mut t, "case.open", json!({"path": file})).unwrap().json;
    assert!(t.part.is_none(), "the part could not be made");
    assert!(opened["notes"].to_string().contains("could not be made"), "{opened}");
    is_error_on(&opened, "geometry/parts/Wing", &["Wing", "could not be made"]);
    is_error_on(&execute(&mut t, "case.get", json!({})).unwrap().json, "geometry/parts/Wing", &["Wing", "could not be made"]);

    let check = execute(&mut t, "case.check", json!({})).unwrap().json;
    is_error_on(&check, "geometry/parts/Wing", &["Wing", "could not be made"]);
    assert_eq!((&check["status"]["geometry"], &check["can_run"]), (&json!("error"), &json!(false)), "{check}");
    let next = check["next_step"].as_str().unwrap();
    assert!(next.contains("could not be made") && !next.contains("import a part first"), "the next step names the cause: {next}");
    assert_eq!(check["verdict"]["stage"], "not_runnable", "{check}");
    // the verdict names the first error of the case in its order of categories, this one when it is alone
    assert!(check["verdict"]["next"].as_str().unwrap().contains("Wing"), "{check}");
    // and a run says why, rather than that a part is missing
    let e = execute(&mut t, "run.start", json!({})).unwrap_err();
    assert!(e.message.contains("could not be made") && !e.message.contains("import a part first"), "{e}");

    // the file is back: run.start makes the part again, and so does opening the case
    ball_stl(&stl);
    execute(&mut t, "run.start", json!({})).unwrap();
    assert!(t.part.is_some(), "run.start made the part again");
    execute(&mut t, "run.stop", json!({})).unwrap();
    let check = execute(&mut t, "case.check", json!({})).unwrap().json;
    assert!(issue(&check["issues"], "part.not_made").is_none(), "{check}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The case's one STL file, imported with geometry.import, is a part as well.
#[test]
fn an_stl_file_that_is_gone_is_an_error_on_its_part() {
    let _turn = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tmp("stl");
    let stl = dir.join("ball.stl");
    ball_stl(&stl);
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    let file = dir.join("ball.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(issue(&check["issues"], "part.not_made").is_none(), "{check}");

    std::fs::remove_file(&stl).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    assert!(t.part.is_none());
    let check = execute(&mut t, "case.check", json!({})).unwrap().json;
    is_error_on(&check, "geometry/Part", &["could not be read", "ball.stl"]);
    assert_eq!(check["can_run"], false, "{check}");
    let next = check["next_step"].as_str().unwrap();
    assert!(next.contains("ball.stl") && next.contains("geometry.import") && !next.contains("import a part first"), "{next}");
    let e = execute(&mut t, "run.start", json!({})).unwrap_err();
    assert!(e.message.contains("ball.stl"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The check of a case tries its parts (the setup is made from their surfaces), so a part that
/// cannot be made is found by the first check, before any run or reopening; and the check does
/// not fail a part it cannot try (a study plan's variants are not made).
#[test]
fn the_first_check_finds_a_part_that_cannot_be_made() {
    let _turn = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tmp("untried");
    let mut s = Session::default();
    let part = fluidcraft::parts::Part {
        name: "Untried".into(),
        source: fluidcraft::parts::PartSource::Discrete { file: dir.join("never-made.stl"), unit: fluidcraft::parts::LengthUnit::M, solid: None },
        placement: Default::default(),
        surface_ops: vec![],
        feature_angle: fluidcraft::parts::auto_feature_angle(),
    };
    s.case.tunnel.parts.push(part.clone());
    let rules = |s: &Session| s.case.issues().into_iter().map(|i| i.rule).collect::<Vec<_>>();
    assert!(rules(&s).contains(&"part.not_made".to_string()), "{:?}", rules(&s));
    assert!(part.surface_names(Path::new(".")).is_err());
    // while a study is planned the part is not made, and not said to have failed for that
    let failed_in_plan = fluidcraft::parts::planning(|| {
        let mut t = Session::default();
        t.case.tunnel.parts.push(fluidcraft::parts::Part { name: "Planned".into(), ..part.clone() });
        t.case.issues().into_iter().any(|i| i.rule == "part.not_made")
    });
    assert!(!failed_in_plan, "a part a plan cannot make is not an error of the case");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A finite-volume run on an imported mesh needs no part: the part that could not be made is a
/// warning, and nothing stops the run.
#[test]
fn a_run_on_an_imported_mesh_needs_no_part() {
    let _turn = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tmp("own-mesh");
    let mut s = Session::default();
    s.case.tunnel.parts.push(fluidcraft::parts::Part {
        name: "Gone".into(),
        source: fluidcraft::parts::PartSource::Discrete { file: dir.join("gone.stl"), unit: fluidcraft::parts::LengthUnit::M, solid: None },
        placement: Default::default(),
        surface_ops: vec![],
        feature_angle: fluidcraft::parts::auto_feature_angle(),
    });
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let severity = |s: &Session| s.case.issues().into_iter().find(|i| i.rule == "part.not_made").map(|i| i.severity);
    // the part is tried (any command does), and the mesh the solver uses is still a lattice
    execute(&mut s, "case.get", json!({})).unwrap();
    let i = s.case.meshes.find(&s.case.solver.mesh).expect("the solver's mesh");
    s.case.meshes.get_mut(i).unwrap().kind = MeshKind::Polyhedral { source: PolySource::file(dir.join("mesh.msh")) };
    assert_eq!(severity(&s), Some(Severity::Warning));
    assert!(s.missing_for_run().is_none());
    let _ = std::fs::remove_dir_all(&dir);
}
