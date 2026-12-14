//! Undo/redo, the journal, scripts and the case check, through the command layer.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-journal-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn report_names(s: &Session) -> Vec<String> {
    s.case.reports.iter().map(|r| r.name.clone()).collect()
}

#[test]
fn undo_redo_round_trip() {
    let mut s = Session::default();
    let start = s.case.clone();
    assert_eq!(execute(&mut s, "case.undo", json!({})).unwrap_err().code, "state");
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag coefficient", "new_name": "Cd"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
    // read-only and failing-without-change commands leave no undo point
    execute(&mut s, "case.get", json!({})).unwrap();
    assert!(execute(&mut s, "object.delete", json!({"kind": "report", "name": "nope"})).is_err());
    let after = s.case.clone();

    let r = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(r["undone"], "set inlet speed to 12 m/s");
    assert_eq!(r["can_undo"], "rename report \"Drag coefficient\" to \"Cd\"");
    assert_eq!(r["can_redo"], "set inlet speed to 12 m/s");
    assert_eq!(s.case.tunnel.speed, start.tunnel.speed);
    assert!(report_names(&s).contains(&"Cd".to_string()));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case, start);
    assert!(execute(&mut s, "case.undo", json!({})).is_err());

    execute(&mut s, "case.redo", json!({})).unwrap();
    let r = execute(&mut s, "case.redo", json!({})).unwrap().json;
    assert_eq!(r["redone"], "set inlet speed to 12 m/s");
    assert_eq!(s.case, after);
    assert!(r["can_redo"].is_null());

    // a new change after undo drops the redo branch
    execute(&mut s, "case.undo", json!({})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": 10}})).unwrap();
    assert_eq!(execute(&mut s, "case.redo", json!({})).unwrap_err().code, "state");

    // a GUI edit made outside the commands is undoable too
    s.mark_undo("properties: inlet speed");
    s.case.tunnel.speed = 99.0;
    let r = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(r["undone"], "properties: inlet speed");
    assert_ne!(s.case.tunnel.speed, 99.0);
}

#[test]
fn journal_and_scripts() {
    let dir = tmp("script");
    let mut s = Session::default();
    execute(&mut s, "report.add", json!({"report": {"name": "Lift coefficient", "type": "force_coefficient", "direction": [0, 0, 1]}})).unwrap();
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Lift coefficient", "new_name": "Cl"})).unwrap();
    let _ = execute(&mut s, "object.rename", json!({"kind": "report", "name": "nope", "new_name": "x"}));
    let j = execute(&mut s, "journal.get", json!({})).unwrap().json;
    let e = j["entries"].as_array().unwrap();
    assert_eq!(e.len(), 3, "{j}");
    assert_eq!(e[0]["command"], "report.add");
    assert_eq!(e[0]["by"], "user");
    assert_eq!(e[2]["ok"], false);
    assert_eq!(e[2]["undoable"], false);
    assert_eq!(j["can_undo"], "rename report \"Lift coefficient\" to \"Cl\"");
    // the journal says in plain words what each change did
    assert_eq!(e[0]["label"], "add report \"Lift coefficient\"");
    assert!(e[2].get("label").is_none(), "a failed command changed nothing");

    let path = dir.join("setup.jsonl");
    let r = execute(&mut s, "journal.save", json!({"path": path})).unwrap().json;
    assert_eq!(r["commands"], 2, "failed commands are left out");

    // play it back on a fresh session: same tree
    let mut t = Session::default();
    let r = execute(&mut t, "script.run", json!({"path": path})).unwrap().json;
    assert_eq!(r["failed"], 0, "{r}");
    assert_eq!(t.case, s.case);
    let tj = execute(&mut t, "journal.get", json!({})).unwrap().json;
    assert!(tj["entries"].as_array().unwrap().iter().all(|e| e["by"] == "script"));
    // each script command is its own undo step
    execute(&mut t, "case.undo", json!({})).unwrap();
    assert!(report_names(&t).contains(&"Lift coefficient".to_string()));

    // inline commands, stop at the first failure unless keep_going
    let cmds = json!([{"command": "object.rename", "params": {"kind": "report", "name": "nope", "new_name": "x"}}, {"command": "case.set", "params": {"speed": 3.0}}]);
    let r = execute(&mut t, "script.run", json!({"commands": cmds})).unwrap().json;
    assert_eq!(r["failed"], 1);
    assert_ne!(t.case.tunnel.speed, 3.0);
    execute(&mut t, "script.run", json!({"commands": cmds, "keep_going": true})).unwrap();
    assert_eq!(t.case.tunnel.speed, 3.0);
    assert!(execute(&mut t, "script.run", json!({"commands": [{"command": "script.run"}]})).is_err());
}

#[test]
fn check_gives_nodes_status_and_runnable_fixes() {
    let mut s = Session::default();
    let n = s.case.stopping.get(0).unwrap().name.clone();
    execute(&mut s, "stopping.enable", json!({"name": n, "enabled": false})).unwrap();
    let r = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(r["status"]["stopping"], "warning", "{r}");
    assert_eq!(r["status"]["reports"], "ok");
    assert_eq!(r["can_run"], false, "no part yet");
    assert!(r["next_step"].as_str().unwrap().contains("geometry.import"));
    let i = &r["issues"][0];
    assert_eq!(i["node"], "stopping");
    assert_eq!(i["error"], false);
    // the fix is a command that can be executed as is
    execute(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()).unwrap();
    let r = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(r["issues"], json!([]));
    assert_eq!(r["status"]["stopping"], "ok");
}

#[test]
fn a_change_made_outside_the_commands_is_labelled_by_what_changed() {
    let mut s = Session::default();
    // Studio's fields change the case directly and leave an undo point without a label
    s.mark_undo("");
    s.case.tunnel.speed = 30.0;
    assert_eq!(s.history.label(false, &s.case).as_deref(), Some("set inlet speed to 30 m/s"));
    let j = execute(&mut s, "journal.get", json!({})).unwrap().json;
    assert_eq!(j["can_undo"], "set inlet speed to 30 m/s");
    let r = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(r["undone"], "set inlet speed to 30 m/s");
    assert_eq!(r["can_redo"], "set inlet speed to 30 m/s");
    let r = execute(&mut s, "case.redo", json!({})).unwrap().json;
    assert_eq!(r["redone"], "set inlet speed to 30 m/s");
    assert_eq!(s.case.tunnel.speed, 30.0);
}

#[test]
fn only_steps_on_what_a_run_takes_as_it_goes_are_live() {
    let mut s = Session::default();
    assert!(!s.undo_is_live(false), "nothing to undo");
    // a report deleted (as during a run) can be undone while the run goes
    execute(&mut s, "object.delete", json!({"kind": "report", "name": "Drag coefficient"})).unwrap();
    assert!(s.undo_is_live(false));
    // a change to the set-up waits until the run stops
    execute(&mut s, "case.set", json!({"speed": 25.0})).unwrap();
    assert!(!s.undo_is_live(false));
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.undo_is_live(false), "the report's deletion is next");
    assert!(!s.undo_is_live(true), "redoing the speed waits too");
    // stopping criteria, plots and scenes are live as well
    let n = s.case.stopping.get(0).unwrap().name.clone();
    execute(&mut s, "stopping.enable", json!({"name": n, "enabled": false})).unwrap();
    assert!(s.undo_is_live(false));
    let scene = s.case.scenes.get(0).unwrap().name.clone();
    execute(&mut s, "object.rename", json!({"kind": "scene", "name": scene, "new_name": "My scene"})).unwrap();
    assert!(s.undo_is_live(false));
    // so are Enable all / Disable all and a residual plot's normalisation
    execute(&mut s, "stopping.enable_all", json!({"enabled": false})).unwrap();
    assert!(s.undo_is_live(false));
    let plot = s.case.monitors.iter().find(|m| m.residuals).unwrap().name.clone();
    execute(&mut s, "monitor.normalisation", json!({"name": plot, "normalisation": "first_5"})).unwrap();
    assert!(s.undo_is_live(false));
    // and the solver's numerics, which a running case takes from its next iteration, and the
    // Step count, which only the next Step reads; the solver itself waits
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    assert!(!s.undo_is_live(false));
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "momentum_relaxation", "value": 0.5})).unwrap();
    assert!(s.undo_is_live(false));
    execute(&mut s, "value.set", json!({"node": "solvers/solver", "field": "step_size", "value": 3})).unwrap();
    assert!(s.undo_is_live(false));
}

#[test]
fn the_history_lists_the_steps_and_goes_back_or_forward_several_at_once() {
    let mut s = Session::default();
    let start = s.case.clone();
    let h = execute(&mut s, "case.history", json!({})).unwrap().json;
    assert_eq!(h["steps"], json!([]));
    assert!(h["start"].is_null());
    execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
    // a field edit, its words told from what changed, by an agent
    s.history.by = "agent".into();
    s.mark_undo("");
    s.case.tunnel.speed = 20.0;
    s.history.by = String::new();
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag coefficient", "new_name": "Cd"})).unwrap();
    let after = s.case.clone();
    let h = execute(&mut s, "case.history", json!({})).unwrap().json;
    let labels: Vec<&str> = h["steps"].as_array().unwrap().iter().map(|t| t["label"].as_str().unwrap()).collect();
    assert_eq!(labels, ["rename report \"Drag coefficient\" to \"Cd\"", "set inlet speed to 20 m/s", "set inlet speed to 12 m/s"]);
    let by: Vec<&str> = h["steps"].as_array().unwrap().iter().map(|t| t["by"].as_str().unwrap()).collect();
    assert_eq!(by, ["user", "agent", "user"]);
    assert!(h["steps"][0]["go"].is_null(), "the case is there now");
    assert_eq!(h["steps"][2]["go"], json!({"command": "case.undo", "params": {"steps": 2}}));
    assert_eq!(h["start"], json!({"command": "case.undo", "params": {"steps": 3}}));
    assert!(h["steps"][0]["at_ms"].as_u64().unwrap() > 1_700_000_000_000);

    // back to right after the first step: two steps at once
    let r = execute(&mut s, "case.undo", json!({"steps": 2})).unwrap().json;
    assert_eq!(r["undone"], "2 steps, back to before set inlet speed to 20 m/s");
    assert_eq!(r["labels"], json!(["rename report \"Drag coefficient\" to \"Cd\"", "set inlet speed to 20 m/s"]));
    assert_eq!(s.case.tunnel.speed, 12.0);
    let h = execute(&mut s, "case.history", json!({})).unwrap().json;
    let rows: Vec<(bool, &str)> = h["steps"].as_array().unwrap().iter().map(|t| (t["undone"].as_bool().unwrap(), t["label"].as_str().unwrap())).collect();
    assert_eq!(rows, [(true, "rename report \"Drag coefficient\" to \"Cd\""), (true, "set inlet speed to 20 m/s"), (false, "set inlet speed to 12 m/s")]);
    assert_eq!(h["steps"][0]["go"], json!({"command": "case.redo", "params": {"steps": 2}}));
    assert_eq!(h["steps"][1]["go"], json!({"command": "case.redo", "params": {"steps": 1}}));
    assert_eq!(h["steps"][1]["by"], "agent", "who did it stays with the step");
    // too far is refused, saying how far it goes
    let e = execute(&mut s, "case.redo", json!({"steps": 3})).unwrap_err();
    assert!(e.message.contains("1 to 2 steps"), "{}", e.message);
    // forward again, to the latest
    let r = execute(&mut s, "case.redo", json!({"steps": 2})).unwrap().json;
    assert_eq!(r["redone"], "2 steps, up to rename report \"Drag coefficient\" to \"Cd\"");
    assert_eq!(s.case, after);
    // and back to the start
    execute(&mut s, "case.undo", json!({"steps": 3})).unwrap();
    assert_eq!(s.case, start);
    // a step at a time as before
    let r = execute(&mut s, "case.redo", json!({})).unwrap().json;
    assert_eq!(r["redone"], "set inlet speed to 12 m/s");
}

#[test]
fn how_far_undo_goes_while_a_run_goes() {
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 25.0})).unwrap();
    execute(&mut s, "object.delete", json!({"kind": "report", "name": "Drag coefficient"})).unwrap();
    let n = s.case.stopping.get(0).unwrap().name.clone();
    execute(&mut s, "stopping.enable", json!({"name": n, "enabled": false})).unwrap();
    // the criterion and the report can be undone during a run, the speed not
    assert_eq!(s.live_steps(false, 10), 2);
    assert_eq!(s.live_steps(false, 1), 1);
    execute(&mut s, "case.undo", json!({"steps": 3})).unwrap();
    assert_eq!(s.live_steps(true, 10), 0, "redoing the speed comes first, and waits");
}

#[test]
fn a_recording_saves_what_was_done_after_it_began_without_the_paused_stretches() {
    let dir = tmp("macro");
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 5.0})).unwrap();
    // Start recording: remember where the journal is
    let start = execute(&mut s, "journal.get", json!({})).unwrap().json["last_seq"].as_u64().unwrap();
    assert_eq!(start, 1);
    execute(&mut s, "report.add", json!({"report": {"name": "Lift coefficient", "type": "force_coefficient", "direction": [0, 0, 1]}})).unwrap();
    // Pause (after the report), do something not to record, Resume
    let paused_at = execute(&mut s, "journal.get", json!({})).unwrap().json["last_seq"].as_u64().unwrap();
    execute(&mut s, "case.set", json!({"speed": 99.0})).unwrap();
    let resumed_at = execute(&mut s, "journal.get", json!({})).unwrap().json["last_seq"].as_u64().unwrap();
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Lift coefficient", "new_name": "Cl"})).unwrap();
    // a failing command and a read are not recorded either
    let _ = execute(&mut s, "object.rename", json!({"kind": "report", "name": "nope", "new_name": "x"}));
    execute(&mut s, "case.get", json!({})).unwrap();

    let path = dir.join("steps.fcj");
    let r = execute(&mut s, "journal.save", json!({"path": path, "since": start, "paused": [[paused_at + 1, resumed_at]], "comments": true})).unwrap().json;
    assert_eq!(r["commands"], 2, "{r}");
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.starts_with('#') && text.contains("# add report \"Lift coefficient\"\n") && text.contains("# rename report"), "{text}");
    assert!(!text.contains("99"), "the paused stretch is left out: {text}");
    // without the new parameters the file is what it always was
    let plain = dir.join("plain.jsonl");
    let r = execute(&mut s, "journal.save", json!({"path": plain})).unwrap().json;
    assert_eq!(r["commands"], 4, "{r}");
    assert_eq!(std::fs::read_to_string(&plain).unwrap().lines().filter(|l| l.starts_with('#')).count(), 1);

    // it plays back on a fresh case: the report, renamed, and not the paused speed
    let mut t = Session::default();
    let r = execute(&mut t, "script.run", json!({"path": path})).unwrap().json;
    assert_eq!(r["failed"], 0, "{r}");
    assert!(report_names(&t).contains(&"Cl".to_string()));
    assert_ne!(t.case.tunnel.speed, 99.0);
}
