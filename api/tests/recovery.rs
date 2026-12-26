// SPDX-License-Identifier: AGPL-3.0-or-later
//! Autosave, crash recovery and named versions, through the command layer.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::{Path, PathBuf};

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-recovery-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn files(dir: &Path, ext: &str) -> Vec<PathBuf> {
    std::fs::read_dir(dir).unwrap().flatten().map(|e| e.path()).filter(|p| p.to_string_lossy().ends_with(ext)).collect()
}

/// The id of a process that has ended.
fn dead_pid() -> u32 {
    let mut c = std::process::Command::new("true").spawn().unwrap();
    let pid = c.id();
    c.wait().unwrap();
    pid
}

/// Make a session's recovery file look like it was left by a process that crashed.
fn crash(s: Session, dir: &Path) {
    std::mem::forget(s); // no clean shutdown: the recovery file stays
    for f in files(dir, ".json") {
        let mut v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&f).unwrap()).unwrap();
        v["pid"] = json!(dead_pid());
        std::fs::write(&f, v.to_string()).unwrap();
    }
}

#[test]
fn unsaved_work_survives_a_crash() {
    let dir = tmp("crash");
    let case_file = dir.join("wing.fluidcraft.toml");
    let mut a = Session::default();
    a.enable_autosave(dir.join("recovery"));
    execute(&mut a, "case.set", json!({"speed": 15.0})).unwrap();
    execute(&mut a, "case.save", json!({"path": case_file})).unwrap();
    // saved: nothing to recover
    assert!(files(&dir.join("recovery"), ".fluidcraft.toml").is_empty());
    assert_eq!(execute(&mut a, "session.info", json!({})).unwrap().json["unsaved_changes"], false);

    execute(&mut a, "case.set", json!({"speed": 22.0})).unwrap();
    assert_eq!(execute(&mut a, "session.info", json!({})).unwrap().json["unsaved_changes"], true);
    assert_eq!(files(&dir.join("recovery"), ".fluidcraft.toml").len(), 1);
    // a live session's work is not offered to another session
    let mut b = Session::default();
    b.enable_autosave(dir.join("recovery"));
    assert_eq!(execute(&mut b, "recovery.list", json!({})).unwrap().json["recovered"].as_array().unwrap().len(), 0);
    crash(a, &dir.join("recovery"));

    let list = execute(&mut b, "recovery.list", json!({})).unwrap().json;
    let found = list["recovered"].as_array().unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0]["last_change"], "case.set");
    assert_eq!(found[0]["case_path"], json!(case_file));
    let id = found[0]["id"].as_str().unwrap().to_string();

    let r = execute(&mut b, "recovery.open", json!({"id": id})).unwrap().json;
    assert_eq!(b.case.tunnel.speed, 22.0);
    assert_eq!(b.case_path.as_deref(), Some(case_file.as_path()));
    assert!(r["since_saved"]["summary"].as_array().unwrap().iter().any(|l| l.as_str().unwrap().contains("speed")), "{}", r["since_saved"]);
    // recovered work is unsaved until saved, and now belongs to this session
    assert_eq!(execute(&mut b, "session.info", json!({})).unwrap().json["unsaved_changes"], true);
    assert_eq!(execute(&mut b, "recovery.list", json!({})).unwrap().json["recovered"].as_array().unwrap().len(), 0);
    assert_eq!(files(&dir.join("recovery"), ".fluidcraft.toml").len(), 1);
    // undo brings back the case b had before
    execute(&mut b, "case.undo", json!({})).unwrap();
    assert_ne!(b.case.tunnel.speed, 22.0);
    drop(b);
    // a clean shutdown leaves nothing behind
    assert!(files(&dir.join("recovery"), ".fluidcraft.toml").is_empty());
}

#[test]
fn work_that_cannot_be_kept_for_recovery_is_told_once() {
    let dir = tmp("cannot");
    let folder = dir.join("recovery");
    // a file where the folder should be
    std::fs::write(&folder, "").unwrap();
    let mut s = Session::default();
    s.enable_autosave(folder.clone());
    for speed in [15.0, 16.0] {
        execute(&mut s, "case.set", json!({"speed": speed})).unwrap();
    }
    let told = std::mem::take(&mut s.notices);
    assert!(told.len() == 1 && told[0].contains("unsaved work is not kept for recovery") && told[0].contains(&folder.display().to_string()), "{told:?}");
    // once it can be written, the work is kept, and a new failure is told again
    std::fs::remove_file(&folder).unwrap();
    execute(&mut s, "case.set", json!({"speed": 17.0})).unwrap();
    assert_eq!((s.notices.len(), files(&folder, ".fluidcraft.toml").len()), (0, 1));
    std::fs::remove_dir_all(&folder).unwrap();
    std::fs::write(&folder, "").unwrap();
    execute(&mut s, "case.set", json!({"speed": 18.0})).unwrap();
    assert_eq!(s.notices.len(), 1);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn recovered_work_can_be_discarded() {
    let dir = tmp("discard");
    let mut a = Session::default();
    a.enable_autosave(dir.clone());
    execute(&mut a, "case.set", json!({"speed": 30.0})).unwrap();
    crash(a, &dir);
    let mut b = Session::default();
    b.enable_autosave(dir.clone());
    let id = execute(&mut b, "recovery.list", json!({})).unwrap().json["recovered"][0]["id"].as_str().unwrap().to_string();
    execute(&mut b, "recovery.discard", json!({"id": id})).unwrap();
    assert!(files(&dir, ".fluidcraft.toml").is_empty() && files(&dir, ".json").is_empty());
    assert_eq!(execute(&mut b, "recovery.open", json!({"id": id})).unwrap_err().code, "state");
}

#[test]
fn several_can_be_discarded_at_once() {
    let dir = tmp("discard-all");
    let session = || {
        std::thread::sleep(std::time::Duration::from_millis(2)); // ids are pid and millisecond
        let mut s = Session::default();
        s.enable_autosave(dir.clone());
        execute(&mut s, "case.set", json!({"speed": 30.0})).unwrap();
        s
    };
    for _ in 0..3 {
        crash(session(), &dir);
    }
    let live = session();
    let found = fluidcraft_api::recovery::pending(&dir);
    assert_eq!(found.len(), 3);
    let live_id = live.autosave.as_ref().unwrap().id.clone();
    // only what is asked for goes, and never a running session's work
    let ids = [found[0].id.as_str(), found[1].id.as_str(), "none-such", live_id.as_str()];
    assert_eq!(fluidcraft_api::recovery::discard_all(&dir, &ids), Ok(2));
    assert_eq!(fluidcraft_api::recovery::pending(&dir), found[2..]);
    assert_eq!(files(&dir, ".fluidcraft.toml").len(), 2);
}

#[test]
fn named_versions_diff_restore_and_persist() {
    let dir = tmp("versions");
    let case_file = dir.join("boat.fluidcraft.toml");
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 10.0})).unwrap();
    execute(&mut s, "version.save", json!({"name": "base", "note": "first try"})).unwrap();
    execute(&mut s, "case.save", json!({"path": case_file})).unwrap();
    assert!(dir.join("boat.versions/index.json").exists());

    execute(&mut s, "case.set", json!({"speed": 25.0})).unwrap();
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag coefficient", "new_name": "Cd"})).unwrap();
    // by default: what changed since the last save
    let d = execute(&mut s, "version.diff", json!({})).unwrap().json;
    let paths: Vec<String> = d["changes"].as_array().unwrap().iter().map(|c| c["path"].as_str().unwrap().to_string()).collect();
    assert!(paths.iter().any(|p| p.ends_with("speed")), "{paths:?}");
    assert!(paths.iter().any(|p| p.ends_with("/Cd")) && paths.iter().any(|p| p.ends_with("/Drag coefficient")), "{paths:?}");
    let speed = d["changes"].as_array().unwrap().iter().find(|c| c["path"].as_str().unwrap().ends_with("speed")).unwrap();
    assert_eq!((speed["kind"].as_str().unwrap(), speed["from"].as_f64().unwrap(), speed["to"].as_f64().unwrap()), ("changed", 10.0, 25.0));

    execute(&mut s, "version.save", json!({"name": "fast"})).unwrap();
    assert_eq!(execute(&mut s, "version.diff", json!({"from": "fast", "to": "current"})).unwrap().json["same"], true);
    assert!(execute(&mut s, "version.diff", json!({"from": "base", "to": "fast"})).unwrap().json["count"].as_u64().unwrap() >= 3);
    assert_eq!(execute(&mut s, "version.diff", json!({"from": "nope"})).unwrap_err().code, "bad_params");

    execute(&mut s, "version.restore", json!({"name": "base"})).unwrap();
    assert_eq!(s.case.tunnel.speed, 10.0);
    assert!(s.case.reports.iter().any(|r| r.name == "Drag coefficient"));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.tunnel.speed, 25.0);

    // versions are stored next to the case file and come back when it is opened
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": case_file})).unwrap();
    let l = execute(&mut t, "version.list", json!({})).unwrap().json;
    let names: Vec<_> = l["versions"].as_array().unwrap().iter().map(|v| v["name"].as_str().unwrap().to_string()).collect();
    assert_eq!(names, ["base", "fast"]);
    assert_eq!(l["versions"][0]["note"], "first try");
    assert_eq!(l["unsaved_changes"], false);
    execute(&mut t, "version.delete", json!({"name": "fast"})).unwrap();
    assert_eq!(files(&dir.join("boat.versions"), ".fluidcraft.toml").len(), 1);
}
