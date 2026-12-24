// SPDX-License-Identifier: AGPL-3.0-or-later
//! Parameter studies of the cases people make now: a part in a wind tunnel on an automated mesh.
//! What can be varied (`study.inputs`), what a plan says before anything runs (`study.plan`), and
//! that a study's variants are ordinary runs of the case, which are not made twice, are there when
//! the case is opened again, and give the case their set-up (`version.restore`).

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn tmp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-parameter-study-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

fn refused(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).map(|o| o.json).expect_err("refused").message
}

/// A box with its middle at the origin.
fn write_box(file: &Path, size: [f64; 3]) {
    let at = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 1 { 0.5 * size[a] } else { -0.5 * size[a] });
    let sides = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    let tris: Vec<[[f64; 3]; 3]> = sides.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).map(|t| t.map(at)).collect();
    fluidcraft::stl::write_stl(file, &tris).unwrap();
}

/// A session as Studio's: a case without a file writes to a folder all of them share.
fn session(dir: &Path) -> Session {
    let mut s = Session::default();
    s.unsaved_output_root = Some(dir.join("Documents"));
    s
}

/// A steady laminar flow of a few iterations round the plate in `stl`, on some thousand cells.
fn set_up(s: &mut Session, stl: &Path) {
    ok(s, "case.new", json!({}));
    ok(s, "geometry.import", json!({"path": stl, "unit": "m"}));
    ok(s, "case.set", json!({"speed": 1.0}));
    ok(s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 1.0, "prism_layers": 0}}));
    ok(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    ok(s, "solver.use_mesh", json!({"mesh": "Auto"}));
    ok(s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
    ok(s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
}

/// Run the study to its end; the status then.
fn study(s: &mut Session, p: Value) -> Value {
    ok(s, "study.start", p);
    for _ in 0..200 {
        let st = ok(s, "study.status", json!({"wait_s": 5}));
        if st["state"] != "running" {
            return st;
        }
    }
    panic!("the study did not end");
}

/// The runs of the case by number, each with what a study gave it ("" for one of the case as it was).
fn runs(s: &mut Session) -> Vec<(u64, String)> {
    let l = ok(s, "results.list", json!({}));
    let of = |r: &Value| (r["run"].as_u64().unwrap(), r["variant"].as_str().unwrap_or("").to_string());
    l["runs"].as_array().unwrap().iter().filter(|r| r.get("of_case").is_none()).map(of).collect()
}

fn drag(o: &Value) -> f64 {
    o["goals"]["Drag force"].as_f64().unwrap_or_else(|| panic!("no drag: {o}"))
}

/// Every input that is listed can be varied, with the values it is listed with; and what the solver
/// of the case has no use for is refused with what to vary in its place.
#[test]
fn what_can_be_varied() {
    let dir = tmp("inputs");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.1, 1.0, 1.0]);
    let mut s = session(&dir);
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 20.0}}));
    ok(&mut s, "parameter.add", json!({"name": "Gust", "value": "5 m/s"}));
    let keys = |s: &mut Session| -> Vec<(String, Value)> {
        let v = ok(s, "study.inputs", json!({}));
        v["inputs"].as_array().unwrap().iter().map(|i| (i["key"].as_str().unwrap().to_string(), i.clone())).collect()
    };
    let all = keys(&mut s);
    let of = |k: &str| &all.iter().find(|i| i.0 == k).unwrap_or_else(|| panic!("no {k} among {:?}", all.iter().map(|i| &i.0).collect::<Vec<_>>())).1;
    // the speed and the fidelity first
    assert_eq!((all[0].0.as_str(), all[1].0.as_str()), ("speed", "fidelity"));
    assert_eq!(
        (&of("speed")["label"], &of("speed")["unit"], &of("speed")["now"], &of("speed")["try"]),
        (&json!("Inlet speed"), &json!("m/s"), &json!(20.0), &json!([16.0, 20.0, 24.0]))
    );
    assert_eq!((&of("fidelity")["now"], &of("fidelity")["choices"]), (&json!("Standard"), &json!(["Draft", "Standard", "Final"])));
    let turn = of("Part/rotate.y");
    assert_eq!((&turn["label"], &turn["unit"], &turn["try"], &turn["group"]), (&json!("Part turned about Y"), &json!("°"), &json!([-5.0, 0.0, 5.0]), &json!("Part")));
    assert_eq!(of("Part/file")["now"], json!(stl));
    assert_eq!((&of("${Gust}")["group"], &of("${Gust}")["now"]), (&json!("Parameters"), &json!(5.0)));
    // the case's own objects, the inlet's speed under its short name only
    assert!(all.iter().any(|i| i.0.ends_with("/density")), "{:?}", all.iter().map(|i| &i.0).collect::<Vec<_>>());
    assert!(!all.iter().any(|i| ["cells", "flow_throughs"].contains(&i.0.as_str()) || i.0.ends_with("Inlet/speed")));
    // no number that a steady run without heat does not read
    assert!(!all.iter().any(|i| i.0.contains("/thermal.") || i.0.ends_with("time_step")));
    // a size FluidCraft chooses for the mesh is what to start from, and not the case's own
    let base = of("meshes/Automated mesh/base_size");
    assert_eq!((&base["label"], &base["unit"], &base["now"], base["try"].as_array().unwrap().len()), (&json!("Automated mesh: base size"), &json!("m"), &Value::Null, 3), "{base}");
    // the free length of a domain that each solver sizes itself
    assert_eq!(of("regions/Tunnel/domain.x_max")["label"], "Tunnel: free length towards +X, in part lengths");

    for (key, i) in &all {
        let values = i["try"].as_array().unwrap();
        if values.is_empty() {
            continue;
        }
        let plan = ok(&mut s, "study.plan", json!({"parameters": [{"key": key, "values": values}]}));
        assert_eq!(plan["count"], values.len(), "{key}: {plan}");
        for v in plan["variants"].as_array().unwrap() {
            assert_eq!(v.get("error"), None, "{key}: {v}");
        }
        // the value it has now is the case as it is
        let is_case: Vec<bool> = plan["variants"].as_array().unwrap().iter().map(|v| v["is_the_case_as_it_is"] == true).collect();
        let now = values.iter().position(|v| *v == i["now"]);
        assert_eq!(is_case.iter().position(|c| *c), now, "{key}: {values:?}, now {}", i["now"]);
        assert!(is_case.iter().filter(|c| **c).count() <= 1, "{key}: {plan}");
    }

    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "cells", "values": [16, 32]}]}));
    assert!(e.contains("lattice") && e.contains("fidelity"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "flow_throughs", "values": [2, 4]}]}));
    assert!(e.contains("steady"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "fidelity", "values": ["Coarse"]}]}));
    assert!(e.contains("Draft, Standard, Final"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "Part/file", "values": ["gone.stl"]}]}));
    assert!(e.contains("no file"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Before anything runs a plan says what each variant is, what it costs and which cannot run.
#[test]
fn a_plan_says_what_the_runs_take() {
    let dir = tmp("plan");
    let stl = dir.join("plate.stl");
    write_box(&stl, [0.1, 1.0, 1.0]);
    let mut s = session(&dir);
    ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 10.0}}));
    // a value with a unit, and a choice in small letters
    let p = json!({"parameters": [{"key": "speed", "values": ["36 km/h", 20]}, {"key": "fidelity", "values": ["draft", "Standard"]}]});
    let plan = ok(&mut s, "study.plan", p);
    let v = plan["variants"].as_array().unwrap();
    assert_eq!(
        v.iter().map(|v| v["in_words"].as_str().unwrap()).collect::<Vec<_>>(),
        ["Inlet speed 10 m/s, Fidelity Draft", "Inlet speed 10 m/s, Fidelity Standard", "Inlet speed 20 m/s, Fidelity Draft", "Inlet speed 20 m/s, Fidelity Standard"]
    );
    let cells: Vec<f64> = v.iter().map(|v| v["cells"].as_f64().unwrap_or_else(|| panic!("no cells: {v}"))).collect();
    assert!(cells[0] < 0.5 * cells[1] && cells[2] < 0.5 * cells[3], "{cells:?}");
    assert!(v.iter().all(|v| v["time"].is_string()) && plan["time"].is_string(), "{plan}");
    assert_eq!((v[1]["is_the_case_as_it_is"].clone(), plan["to_run"].clone(), plan["invalid"].clone()), (json!(true), json!(4), json!(0)));

    let p = json!({"parameters": [{"key": "speed", "values": [10, -5]}]});
    let plan = ok(&mut s, "study.plan", p.clone());
    assert_eq!((&plan["invalid"], &plan["variants"][0]["cannot_run"]), (&json!(1), &Value::Null), "{plan}");
    let why = plan["variants"][1]["cannot_run"].as_str().unwrap().to_string();
    let e = refused(&mut s, "study.start", p);
    assert!(e.contains("Inlet speed -5 m/s") && e.contains(&why), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The variants are runs of the case like any other: they stand among them with what the study gave
/// them, none is made twice, the case takes the set-up of one, and the study is there again when the
/// case is opened later.
#[test]
fn a_study_makes_ordinary_runs_of_the_case() {
    let dir = tmp("runs");
    let (stl, file) = (dir.join("plate.stl"), dir.join("work/plate.fluidcraft.toml"));
    std::fs::create_dir_all(dir.join("work")).unwrap();
    write_box(&stl, [0.4, 2.0, 2.0]);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({ "path": file }));
    let was = s.case.clone();

    let turns = |v: &[f64]| json!({"parameters": [{"key": "Part/rotate.y", "values": v}], "name": "Angles"});
    let st = study(&mut s, turns(&[0.0, 60.0]));
    let of = |st: &Value| -> Vec<Value> { st["outcomes"].as_array().unwrap().clone() };
    let o = of(&st);
    assert_eq!((st["state"].as_str(), o.len()), (Some("finished"), 2), "{st}");
    assert_eq!(o.iter().map(|o| o["in_words"].as_str().unwrap()).collect::<Vec<_>>(), ["Part turned about Y 0°", "Part turned about Y 60°"]);
    assert!(drag(&o[1]) < 0.9 * drag(&o[0]), "a plate turned away from the wind has less drag: {st}");
    // the case is as it was, and the run of it as it was is its own
    assert_eq!(s.case, was);
    assert_eq!(runs(&mut s), [(1, String::new()), (2, "Part turned about Y 60°".to_string())]);
    assert_eq!(ok(&mut s, "report.get", json!({}))["from_run"]["run"], 1, "the case shows the answer it has, not a variant's");

    // one more value: only that one is run
    let st = study(&mut s, turns(&[0.0, 30.0, 60.0]));
    let o = of(&st);
    assert_eq!(o.iter().map(|o| (o["run"].as_u64().unwrap(), o["from_before"] == true)).collect::<Vec<_>>(), [(1, true), (3, false), (2, true)], "{st}");
    let d: Vec<f64> = o.iter().map(drag).collect();
    let plan = ok(&mut s, "study.plan", turns(&[0.0, 30.0, 45.0]));
    assert_eq!((&plan["to_run"], &plan["variants"][0]["already_run"]), (&json!(1 + 1), &json!(1)), "{plan}");

    // opened later the case has the study and its runs
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    let st = ok(&mut t, "study.status", json!({}));
    assert_eq!((&st["name"], &st["state"]), (&json!("Angles"), &json!("finished")), "{st}");
    // a number read from a file may differ in its last digit
    assert!(of(&st).len() == 3 && of(&st).iter().zip(&d).all(|(o, d)| (drag(o) - d).abs() < 1e-12 * d.abs()), "{st}");
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 1);
    // the case takes the set-up of the one at 30 degrees, whose run is its own from then on
    ok(&mut t, "version.restore", json!({"name": "run 3"}));
    assert_eq!(t.case.tunnel.parts[0].placement.rotate[1], 30.0);
    assert_eq!(runs(&mut t)[2], (3, String::new()));
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 3);
    ok(&mut t, "run.start", json!({}));
    let r = ok(&mut t, "run.status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!((&r["before"]["compared_with_run"], &r["before"]["changed"]), (&json!(3), &json!([])), "{}", r["before"]);

    // another case has no study
    ok(&mut t, "case.new", json!({}));
    assert!(refused(&mut t, "study.status", json!({})).contains("no study"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A case that has no file yet: the study's runs go where its others go, and with the case when it
/// is saved. The file of a part is one more thing to vary.
#[test]
fn a_study_before_the_case_is_saved() {
    let dir = tmp("unsaved");
    let (a, b) = (dir.join("plate.stl"), dir.join("small.stl"));
    write_box(&a, [0.4, 2.0, 2.0]);
    write_box(&b, [0.4, 1.4, 1.4]);
    let mut s = session(&dir);
    set_up(&mut s, &a);
    let st = study(&mut s, json!({"parameters": [{"key": "Part/file", "values": [a, b]}], "worst": {"Drag force": "max"}}));
    let o = st["outcomes"].as_array().unwrap();
    assert_eq!(o[1]["in_words"], "Part from file small.stl");
    assert!(drag(&o[1]) < 0.8 * drag(&o[0]), "{st}");
    assert!(o.iter().all(|o| Path::new(o["folder"].as_str().unwrap()).starts_with(dir.join("Documents"))), "{st}");
    assert_eq!(s.case.tunnel.stl, a);
    assert_eq!(runs(&mut s).len(), 2);

    let file = dir.join("plate.fluidcraft.toml");
    ok(&mut s, "case.save", json!({ "path": file }));
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(runs(&mut t), [(1, String::new()), (2, "Part from file small.stl".to_string())]);
    let st = ok(&mut t, "study.status", json!({}));
    assert_eq!((&st["done"], &st["outcomes"][1]["run"]), (&json!(2), &json!(2)));
    // a study of load cases names the one that governs
    let page = dir.join("study.html");
    ok(&mut t, "study.report", json!({ "path": page }));
    let text = std::fs::read_to_string(&page).unwrap();
    assert!(text.contains("Governing variant: V01") && text.contains("Part from file small.stl"), "{text}");
    let _ = std::fs::remove_dir_all(&dir);
}
