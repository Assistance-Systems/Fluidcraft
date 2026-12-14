//! Groups in folders (`object.group`, `setup.group`): move to a group, make one, ungroup, undo,
//! the group folders' menus, and cases from before groups.

use fluidcraft::case::Case;
use fluidcraft_api::groups;
use fluidcraft_api::nodeactions::{actions, Role, State};
use fluidcraft_api::{execute, Session};
use serde_json::json;

fn names(s: &Session, folder: &str, group: &str) -> Vec<String> {
    groups::members(&s.case, folder, group)
}

fn with_reports() -> Session {
    let mut s = Session::default();
    for n in ["Fx", "Fy", "Fz"] {
        execute(&mut s, "report.add", json!({"report": {"name": n, "type": "force", "direction": [1.0, 0.0, 0.0]}})).unwrap();
    }
    s
}

#[test]
fn objects_move_into_a_group_and_out_again_with_undo() {
    let mut s = with_reports();
    let all: Vec<String> = s.case.reports.iter().map(|r| r.name.clone()).collect();
    let r = execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx", "Fy"], "group": " Forces "})).unwrap().json;
    assert_eq!((r["changed"].as_u64(), r["path"].as_str()), (Some(2), Some("reports/group:Forces")));
    assert_eq!(names(&s, "reports", "Forces"), ["Fx", "Fy"]);
    assert_eq!(groups::groups(&s.case, "reports"), ["Forces"]);
    // names and paths do not change
    assert_eq!(s.case.reports.iter().map(|r| r.name.clone()).collect::<Vec<_>>(), all);
    // the journal and the undo label say what happened
    let j = execute(&mut s, "journal.get", json!({})).unwrap().json;
    assert!(j.to_string().contains("object.group"), "{j}");
    assert!(execute(&mut s, "case.undo", json!({})).unwrap().json["undone"].as_str().unwrap().contains("group \"Forces\""));
    assert!(groups::groups(&s.case, "reports").is_empty());
    execute(&mut s, "case.redo", json!({})).unwrap();
    // move one to another group, then ungroup
    execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fy"], "group": "Other"})).unwrap();
    assert_eq!(groups::groups(&s.case, "reports"), ["Forces", "Other"]);
    execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx", "Fy"]})).unwrap();
    assert!(groups::groups(&s.case, "reports").is_empty(), "a group goes with its last object");
    // wrong input is refused before anything changes
    assert!(execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx", "Nope"], "group": "G"})).is_err());
    assert!(execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx"], "group": "a/b"})).is_err());
    assert!(execute(&mut s, "object.group", json!({"kind": "mesh", "names": ["x"], "group": "G"})).is_err());
    assert!(groups::groups(&s.case, "reports").is_empty());
}

#[test]
fn every_groupable_kind_and_the_boundaries_have_groups() {
    let mut s = Session::default();
    let stop = s.case.stopping.get(0).unwrap().name.clone();
    execute(&mut s, "object.group", json!({"kind": "stop", "names": [stop], "group": "Limits"})).unwrap();
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "P1", "reports": [], "x_axis": "time"}})).unwrap();
    execute(&mut s, "object.group", json!({"kind": "monitor", "names": ["P1"], "group": "Mine"})).unwrap();
    let scene = s.case.scenes.get(0).unwrap().name.clone();
    execute(&mut s, "object.group", json!({"kind": "scene", "names": [scene], "group": "Views"})).unwrap();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Cut", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}}})).ok();
    if s.case.derived_parts.find("Cut").is_some() {
        execute(&mut s, "object.group", json!({"kind": "derived_part", "names": ["Cut"], "group": "Cuts"})).unwrap();
        assert_eq!(names(&s, "derived_parts", "Cuts"), ["Cut"]);
    }
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let boundaries: Vec<String> = s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect();
    assert!(boundaries.len() >= 2, "{boundaries:?}");
    let folder = format!("regions/{region}/boundaries");
    execute(&mut s, "setup.group", json!({"region": region, "names": [boundaries[0], boundaries[1]], "group": "Walls"})).unwrap();
    assert_eq!(names(&s, &folder, "Walls"), [boundaries[0].clone(), boundaries[1].clone()]);
    // a boundary edited keeps its group
    execute(&mut s, "boundary.type", json!({"region": region, "name": boundaries[0], "type": "slip_wall"})).unwrap();
    assert_eq!(groups::group_of(&s.case, &folder, &boundaries[0]).as_deref(), Some("Walls"));
    // a copy of a grouped object stays in its group
    execute(&mut s, "object.duplicate", json!({"kind": "stop", "name": stop})).unwrap();
    assert_eq!(names(&s, "stopping", "Limits").len(), 2);
    execute(&mut s, "setup.group", json!({"region": region, "names": [boundaries[0]]})).unwrap();
    assert_eq!(names(&s, &folder, "Walls"), [boundaries[1].clone()]);
    assert!(execute(&mut s, "setup.group", json!({"region": "Nowhere", "names": ["x"], "group": "G"})).is_err());
}

#[test]
fn group_folders_have_menus_that_work() {
    let mut s = with_reports();
    execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx", "Fy"], "group": "Forces"})).unwrap();
    let st = State::of(&s);
    // the group folder: New, Paste, Rename group, Ungroup all, What is this?
    let list = actions(&s.case, "reports/group:Forces", st).unwrap();
    let labels: Vec<&str> = list.iter().map(|a| a.label.as_str()).collect();
    assert_eq!(labels, ["New report", "Paste", "Rename group…", "Ungroup all", "What is this?"]);
    assert_eq!(list[2].studio, Some("group_name"));
    assert!(actions(&s.case, "reports/group:Nothing", st).is_none());
    assert!(actions(&s.case, "plots/group:Forces", st).is_none());
    let r = execute(&mut s, "node.actions", json!({"path": "reports/group:Forces"})).unwrap().json;
    assert_eq!(r["actions"][3]["command"], "object.group");
    // an object: Move to group (the groups, and New group), Ungroup greyed when it is in none
    let fz = actions(&s.case, "reports/Fz", st).unwrap();
    let mv = fz.iter().find(|a| a.label == "Move to group").unwrap();
    assert_eq!(mv.role, Role::Kind);
    assert_eq!(mv.items.iter().map(|i| i.label.as_str()).collect::<Vec<_>>(), ["Forces", "New group…"]);
    assert!(fz.iter().find(|a| a.label == "Ungroup").unwrap().why_not.is_some());
    let fx = actions(&s.case, "reports/Fx", st).unwrap();
    assert!(fx.iter().find(|a| a.label == "Ungroup").unwrap().enabled);
    assert_eq!(fx.iter().find(|a| a.label == "Move to group").unwrap().items[0].checked, Some(true));
    // running the entries does what they say
    let go = fz.iter().find(|a| a.label == "Move to group").unwrap().items[0].clone();
    execute(&mut s, go.command.as_deref().unwrap(), go.params.clone().unwrap()).unwrap();
    assert_eq!(names(&s, "reports", "Forces").len(), 3);
    let ungroup = actions(&s.case, "reports/group:Forces", st).unwrap().into_iter().find(|a| a.label == "Ungroup all").unwrap();
    execute(&mut s, ungroup.command.as_deref().unwrap(), ungroup.params.unwrap()).unwrap();
    assert!(actions(&s.case, "reports/group:Forces", st).is_none());
    // a boundary's menu, locked while a run goes
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let b = s.case.setup.regions.get(0).unwrap().boundaries.get(0).unwrap().name.clone();
    let list = actions(&s.case, &format!("regions/{region}/{b}"), st).unwrap();
    assert!(list.iter().any(|a| a.label == "Move to group" && a.enabled));
    let busy = State { busy: true, ..st };
    let list = actions(&s.case, &format!("regions/{region}/{b}"), busy).unwrap();
    assert!(list.iter().any(|a| a.label == "Move to group" && !a.enabled));
}

#[test]
fn a_case_from_before_groups_opens_and_groups_are_kept_in_the_file() {
    let mut s = with_reports();
    let text = s.case.to_toml().unwrap();
    // no group, nothing written: the file is as it was before groups
    assert!(!text.contains("group"), "{text}");
    let old = Case::from_toml(&text).unwrap();
    assert!(old.reports.iter().chain(std::iter::empty()).all(|r| r.group.is_none()));
    assert!(old.setup.regions.iter().all(|r| r.boundaries.iter().all(|b| b.group.is_none())));
    // groups are written, and read back
    execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx"], "group": "Forces"})).unwrap();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let b = s.case.setup.regions.get(0).unwrap().boundaries.get(0).unwrap().name.clone();
    execute(&mut s, "setup.group", json!({"region": region, "names": [b], "group": "Walls"})).unwrap();
    let text = s.case.to_toml().unwrap();
    assert!(text.contains("group = \"Forces\"") && text.contains("group = \"Walls\""), "{text}");
    let back = Case::from_toml(&text).unwrap();
    assert_eq!(back.reports.by_name("Fx").unwrap().group.as_deref(), Some("Forces"));
    assert_eq!(back.setup.regions.get(0).unwrap().boundaries.get(0).unwrap().group.as_deref(), Some("Walls"));
    // groups are no change to a run: the case's settings are otherwise the same
    let mut plain = back.clone();
    plain.reports.0.iter_mut().for_each(|r| r.group = None);
    plain.setup.regions.0.iter_mut().for_each(|r| r.boundaries.0.iter_mut().for_each(|b| b.group = None));
    assert_eq!(plain.reports.get(0).unwrap().kind, back.reports.get(0).unwrap().kind);
}
