//! Compare the open case with another case file (`case.diff`) and take its values one by one
//! (`case.take`): one undo step each, in the journal.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn dir(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-case-diff-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// The case as saved in `other`, and a session whose case then differs from it: a stopping
/// criterion changed, a report added here, and a report only the other case has.
fn two_cases(name: &str) -> (Session, std::path::PathBuf) {
    let d = dir(name);
    let other = d.join("other.fluidcraft.toml");
    let mut s = Session::default();
    execute(&mut s, "report.add", json!({"report": {"name": "Only other", "type": "force", "direction": [0.0, 1.0, 0.0]}})).unwrap();
    s.case.save(&other).unwrap();
    // this case has a file in the same folder (relative paths compare as the files read them)
    execute(&mut s, "case.save", json!({"path": d.join("this.fluidcraft.toml")})).unwrap();
    // now change this case
    execute(&mut s, "object.delete", json!({"kind": "report", "name": "Only other"})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Only here", "type": "force", "direction": [0.0, 0.0, 1.0]}})).unwrap();
    let stop = s.case.stopping.get(0).unwrap().name.clone();
    let mut o = serde_json::to_value(s.case.stopping.get(0).unwrap()).unwrap();
    o["enabled"] = json!(false);
    execute(&mut s, "object.set", json!({"kind": "stop", "name": stop, "object": o})).unwrap();
    (s, other)
}

#[test]
fn case_diff_lists_what_differs_and_leaves_both_cases_alone() {
    let (mut s, other) = two_cases("list");
    let before = s.case.clone();
    let file = std::fs::read_to_string(&other).unwrap();
    let r = execute(&mut s, "case.diff", json!({"path": other})).unwrap().json;
    assert_eq!(r["same"], false);
    let rows = r["changes"].as_array().unwrap();
    let find = |p: &str| rows.iter().find(|c| c["path"] == p).unwrap_or_else(|| panic!("{p} not in {r}"));
    assert_eq!((find("reports/Only here")["kind"].as_str(), find("reports/Only here")["only_in"].as_str()), (Some("removed"), Some("this case")));
    assert_eq!((find("reports/Only other")["kind"].as_str(), find("reports/Only other")["only_in"].as_str()), (Some("added"), Some("the other case")));
    let stop = s.case.stopping.get(0).unwrap().name.clone();
    let c = find(&format!("stopping/{stop}/enabled"));
    assert_eq!((&c["kind"], &c["from"], &c["to"]), (&json!("changed"), &json!(false), &json!(true)));
    assert_eq!(c["take"]["command"], "case.take");
    assert_eq!(c["take"]["params"]["change"], c["path"]);
    // the engine of version.diff gives the rows: its summary lines are the same kind
    assert_eq!(r["summary"].as_array().unwrap().len(), rows.len());
    assert!(r["summary"].as_array().unwrap().iter().any(|l| l.as_str().unwrap().starts_with("reports/Only here: removed")), "{r}");
    // read only: no undo step, no change, the other file as it was
    assert_eq!(s.case, before);
    assert!(s.history.label(false, &s.case).is_some_and(|l| !l.contains("case.diff")));
    assert_eq!(std::fs::read_to_string(&other).unwrap(), file);
    // the same case: no difference
    let r = execute(&mut s, "case.diff", json!({"path": other})).unwrap().json;
    assert!(r["count"].as_u64().unwrap() >= 3);
    s.case.save(&other).unwrap();
    let r = execute(&mut s, "case.diff", json!({"path": other})).unwrap().json;
    assert_eq!(r["same"], true, "{}", r["summary"]);
    assert_eq!(execute(&mut s, "case.diff", json!({"path": "/nonexistent/x.toml"})).unwrap_err().code, "io");
}

#[test]
fn take_this_value_is_one_undo_step_and_journaled() {
    let (mut s, other) = two_cases("take");
    let stop = s.case.stopping.get(0).unwrap().name.clone();
    let count = |s: &mut Session| execute(s, "case.diff", json!({"path": other})).unwrap().json["count"].as_u64().unwrap();
    let n = count(&mut s);
    // a changed value
    let steps = s.history.undo_steps();
    let r = execute(&mut s, "case.take", json!({"path": other, "change": format!("stopping/{stop}/enabled")})).unwrap().json;
    assert_eq!(r["differences_left"].as_u64().unwrap(), n - 1);
    assert!(s.case.stopping.get(0).unwrap().enabled);
    assert_eq!(s.history.undo_steps(), steps + 1);
    // an object only the other case has is added; one only this case has is removed
    execute(&mut s, "case.take", json!({"path": other, "change": "reports/Only other"})).unwrap();
    assert!(s.case.reports.find("Only other").is_some());
    execute(&mut s, "case.take", json!({"path": other, "change": "reports/Only here"})).unwrap();
    assert!(s.case.reports.find("Only here").is_none());
    let r = execute(&mut s, "case.diff", json!({"path": other})).unwrap().json;
    assert_eq!(count(&mut s), 0, "every difference taken: {}", r["summary"]);
    assert_eq!(execute(&mut s, "case.diff", json!({"path": other})).unwrap().json["same"], true);
    // a row that is not there (taken already) is refused, with where to look
    let e = execute(&mut s, "case.take", json!({"path": other, "change": "reports/Only other"})).unwrap_err();
    assert_eq!(e.code, "bad_params");
    assert!(e.message.contains("case.diff"), "{}", e.message);
    // the journal has the takes, and each takes back with Undo
    let j = execute(&mut s, "journal.get", json!({})).unwrap().json.to_string();
    assert_eq!(j.matches("case.take").count(), 3 + 1, "{j}");
    let label = execute(&mut s, "case.undo", json!({})).unwrap().json["undone"].as_str().unwrap().to_string();
    assert!(label.contains("take") && label.contains("Only here"), "{label}");
    assert!(s.case.reports.find("Only here").is_some());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.reports.find("Only other").is_none());
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(!s.case.stopping.get(0).unwrap().enabled);
    assert_eq!(count(&mut s), n);
}

#[test]
fn take_works_on_numbers_inside_the_setup_and_the_solver() {
    let d = dir("setup");
    let other = d.join("o.fluidcraft.toml");
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"speed": 25.0})).unwrap();
    s.case.save(&other).unwrap();
    execute(&mut s, "case.save", json!({"path": d.join("this.fluidcraft.toml")})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0})).unwrap();
    // taking one difference may settle others that follow it (the inlet's speed is the tunnel's)
    for _ in 0..10 {
        let r = execute(&mut s, "case.diff", json!({"path": other})).unwrap().json;
        let Some(p) = r["changes"].as_array().unwrap().iter().find(|c| c["to"] == json!(25.0) || c["to"] == json!(25)).map(|c| c["path"].as_str().unwrap().to_string()) else { break };
        execute(&mut s, "case.take", json!({"path": other, "change": p})).unwrap_or_else(|e| panic!("{p}: {e}"));
    }
    assert_eq!(s.case.tunnel.speed, 25.0);
    let r = execute(&mut s, "case.diff", json!({"path": other})).unwrap().json;
    assert_eq!(r["same"], true, "{}", r["summary"]);
    execute(&mut s, "case.undo", json!({})).unwrap();
}
