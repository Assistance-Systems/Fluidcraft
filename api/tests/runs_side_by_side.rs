// SPDX-License-Identifier: AGPL-3.0-or-later
//! The runs of a case side by side: what was changed from one to the next and what the answer was
//! then (`results.list`, `run.status`); which runs are a case's own, also when it was run before it
//! was saved, writes to the same folder as another case, was renamed or comes back after a crash;
//! and going back to the set-up of an earlier run (`version.restore` with "run 3").

use fluidcraft_api::runs::{self, Reading, ReportsSince};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn tmp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fluidcraft-side-by-side-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

fn ball(file: &Path, radius: f64) {
    fluidcraft::stl::write_stl(file, &fluidcraft::stl::icosphere([0.0; 3], radius, 2)).unwrap();
}

/// A session as Studio's: a case without a file writes to a folder all of them share.
fn session(dir: &Path) -> Session {
    let mut s = Session::default();
    s.unsaved_output_root = Some(dir.join("Documents"));
    s
}

/// A few iterations of a steady flow, laminar at Reynolds numbers of a few hundred, round the part in `stl`, on some thousand cells.
fn set_up(s: &mut Session, stl: &Path) {
    ok(s, "case.new", json!({}));
    ok(s, "geometry.import", json!({"path": stl, "unit": "m"}));
    ok(s, "case.set", json!({"speed": 1.0, "nu": 0.01}));
    ok(s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 1.0, "prism_layers": 1}}));
    ok(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    ok(s, "solver.use_mesh", json!({"mesh": "Auto"}));
    ok(s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
    ok(s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
}

/// Run the case to its end; the status then.
fn run(s: &mut Session) -> Value {
    ok(s, "run.start", json!({}));
    let st = ok(s, "run.status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    st
}

/// Runs that differ only in their cells say how far the mesh decides the answer, in whatever order they
/// were made: the one with the finest cells may be an earlier one.
#[test]
fn a_finer_run_made_before_says_how_far_the_mesh_decides_the_answer() {
    let dir = tmp("cells");
    let stl = dir.join("ball.stl");
    ball(&stl, 0.5);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    let cells_of = |s: &mut Session, m: f64| ok(s, "value.set", json!({"node": "meshes/Auto", "field": "base_size", "value": m}));
    cells_of(&mut s, 0.5);
    let first = run(&mut s);
    assert_eq!(first["mesh_study"], Value::Null, "alone a run says nothing of its mesh");
    let answer = |st: &Value| st["answer"]["values"][0]["value"].as_str().unwrap().to_string();

    let runs = |m: &Value| m["grids"].as_array().unwrap().iter().map(|g| g["run"].as_u64().unwrap()).collect::<Vec<_>>();
    cells_of(&mut s, 2.0);
    let st = run(&mut s);
    let m = &st["mesh_study"];
    assert_eq!((runs(m), &m["finest"]), (vec![2, 1], &json!({"run": 1, "gave": answer(&first)})), "{m}");
    assert!(m["in_words"].as_str().unwrap().ends_with(&format!(" Run 1, with finer cells, gave {}.", answer(&first))), "{m}");

    cells_of(&mut s, 1.0);
    let st = run(&mut s);
    assert_eq!((runs(&st["mesh_study"]), &st["mesh_study"]["finest"]["run"]), (vec![2, 3, 1], &json!(1)), "{st}");
    // the numbers are of the run's own answer
    let e = ok(&mut s, "uncertainty.estimate", json!({}));
    assert_eq!(e, st["mesh_study"]);
    let goal = e["estimates"][0]["goal"].as_str().unwrap();
    let own = ok(&mut s, "report.get", json!({"run": 3}))["reports"][goal]["latest"].as_f64().unwrap();
    let value = e["estimates"][0]["value"].as_f64().unwrap();
    assert!((value - own).abs() < 1e-9 * own.abs(), "{e} {own}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A report that comes after the runs, or is worked out in another way since, has in each of them the value that the run gives
/// when it has it from its start: once the flow that the run saved is read for it.
#[test]
fn a_report_that_came_after_the_runs_is_read_from_their_flows() {
    let dir = tmp("later");
    let (stl, file) = (dir.join("ball.stl"), dir.join("ball.fluidcraft.toml"));
    ball(&stl, 0.5);
    let names = ["Friction", "Loss", "Speed there"];
    let add = |s: &mut Session| {
        for r in [
            json!({"name": "Friction", "type": "force", "direction": [1.0, 0.0, 0.0], "part": "shear"}),
            json!({"name": "Loss", "type": "pressure_drop", "from": ["Inlet"], "to": ["Outlet"]}),
            json!({"name": "Speed there", "type": "probe", "at": [0.0, 0.9, 0.1], "quantity": "speed"}),
        ] {
            ok(s, "report.add", json!({ "report": r }));
        }
    };
    let two_runs = |s: &mut Session| {
        for speed in [1.0, 2.0] {
            ok(s, "case.set", json!({ "speed": speed }));
            run(s);
        }
    };
    let reports = |s: &mut Session, names: &[&str]| -> Vec<Value> {
        let l = ok(s, "results.list", json!({ "reports": names }));
        l["runs"].as_array().unwrap().iter().map(|r| r["reports"].clone()).collect()
    };
    let values = |r: &[Value]| -> Vec<[f64; 3]> { r.iter().map(|r| names.map(|n| r[n]["value"].as_f64().unwrap_or_else(|| panic!("no {n}: {r}")))).collect() };
    let alike = |a: &[[f64; 3]], b: &[[f64; 3]]| a.iter().flatten().zip(b.iter().flatten()).all(|(x, y)| (x - y).abs() <= 2e-5 * y.abs());
    let since = |added: &[&str], changed: &[&str]| {
        let of = |v: &[&str]| v.iter().map(|n| n.to_string()).collect::<Vec<_>>();
        ReportsSince { added: of(added), changed: of(changed), runs: vec![2, 1] }
    };

    let mut whole = session(&dir.join("whole"));
    set_up(&mut whole, &stl);
    add(&mut whole);
    two_runs(&mut whole);
    let from_the_start = reports(&mut whole, &names);
    assert_eq!(whole.reports_since_runs(None), (ReportsSince::default(), 0));

    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({ "path": file }));
    two_runs(&mut s);
    // another day, in the case opened again
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(t.reports_since_runs(None), (ReportsSince::default(), 0));
    add(&mut t);
    assert_eq!(t.reports_since_runs(None), (since(&names, &[]), 0));
    let table = |s: &Session| runs::table(s, None, None).0;
    assert!(table(&t).iter().all(|l| names.iter().all(|n| l.of(n).is_none()) && l.of("Drag force").is_some()), "nothing is read before it is asked for");
    let l = ok(&mut t, "results.list", json!({}));
    assert_eq!(l["runs"][0].get("reports"), None);

    let read = reports(&mut t, &names);
    assert!(alike(&values(&read), &values(&from_the_start)), "{read:?}, and with them from the start {from_the_start:?}");
    // the change from the run before stands with it, as with one the runs were made with
    for n in names {
        assert_eq!((&read[0][n]["change"], &read[1][n]["change"]), (&Value::Null, &from_the_start[1][n]["change"]), "{n}");
        assert_eq!((&read[1][n]["unit"], &read[1][n]["in_words"]), (&from_the_start[1][n]["unit"], &json!("made after the run")), "{n}");
    }
    assert!(read[1]["Loss"]["change"].as_str().unwrap().starts_with('+'), "{read:?}");
    assert_eq!(t.reports_since_runs(None), (ReportsSince::default(), 0));
    assert_eq!(table(&t)[0].of("Loss").unwrap().latest, read[1]["Loss"]["value"].as_f64(), "the table has them from then on");

    // a point that is moved is told, and read where it is now; put back it has the value it had
    let move_it = |s: &mut Session, x: f64| ok(s, "object.patch", json!({"kind": "report", "name": "Speed there", "path": "/at/0", "value": x}));
    move_it(&mut t, -3.0);
    assert_eq!(t.reports_since_runs(None), (since(&[names[2]], &[]), 0));
    assert_eq!(reports(&mut t, &["Loss"])[1]["Loss"], read[1]["Loss"]);
    assert!(table(&t)[0].of("Speed there").unwrap().latest.is_none(), "that was not asked for");
    let r = Reading::start(&t, &[2, 1]).unwrap();
    while !r.is_finished() {
        std::thread::sleep(std::time::Duration::from_millis(5));
    }
    assert_eq!(r.progress(), (2, 2));
    let moved = reports(&mut t, &names);
    assert_ne!(moved[0]["Speed there"]["value"], read[0]["Speed there"]["value"]);
    move_it(&mut t, 0.0);
    assert_eq!((t.reports_since_runs(None).1, reports(&mut t, &names)), (0, read.clone()));
    assert!(Reading::start(&t, &[]).is_none());
    // the day after they are in the table as soon as the case is opened, but for a run whose values another version worked out
    ok(&mut t, "case.save", json!({}));
    let kept = dir.join("out/runs/001/read_since.json");
    let other = std::fs::read_to_string(&kept).unwrap().replace(env!("CARGO_PKG_VERSION"), "0.1.0");
    std::fs::write(&kept, other).unwrap();
    let mut u = session(&dir);
    ok(&mut u, "case.open", json!({ "path": file }));
    let loss = table(&u).iter().map(|l| l.of("Loss").and_then(|v| v.latest)).collect::<Vec<_>>();
    assert_eq!((loss, u.reports_since_runs(None)), (vec![read[1]["Loss"]["value"].as_f64(), None], (ReportsSince { runs: vec![1], ..since(&names, &[]) }, 0)));
    // one that the runs had is worked out in another way now
    let its_file = dir.join("whole/ball.fluidcraft.toml");
    ok(&mut whole, "case.save", json!({ "path": its_file }));
    let mut w = session(&dir);
    ok(&mut w, "case.open", json!({ "path": its_file }));
    move_it(&mut w, -3.0);
    assert_eq!(w.reports_since_runs(None), (since(&[], &[names[2]]), 0));
    assert_eq!(table(&w)[0].of("Speed there").unwrap().latest, from_the_start[1]["Speed there"]["value"].as_f64());
    assert!(alike(&values(&reports(&mut w, &names)), &values(&moved)));

    // what the flow at the end does not tell, and a name that is not there
    ok(&mut t, "report.add", json!({"report": {"name": "Mean loss", "type": "statistic", "of": "Loss", "statistic": "mean"}}));
    assert_eq!(reports(&mut t, &["Mean loss"]), vec![json!({"Mean loss": null}); 2]);
    assert_eq!(t.reports_since_runs(None), (ReportsSince::default(), 0));
    let e = execute(&mut t, "results.list", json!({"reports": ["Mean los"]})).unwrap_err().to_string();
    assert!(e.contains("no report named \"Mean los\"") && e.contains("\"Mean loss\""), "{e}");
    // one that only the runs have
    ok(&mut t, "object.delete", json!({"kind": "report", "name": "Drag force"}));
    assert_eq!(reports(&mut t, &["Drag force"])[0]["Drag force"]["unit"], "N");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The runs `results.list` gives, by number: "3" for one of the case, "(3)" for another case's.
fn listed(s: &mut Session) -> Vec<String> {
    let l = ok(s, "results.list", json!({}));
    l["runs"].as_array().unwrap().iter().map(|r| if r.get("of_case").is_some() { format!("({})", r["run"]) } else { r["run"].to_string() }).collect()
}

#[test]
fn a_run_is_told_beside_the_one_before_it() {
    let dir = tmp("before");
    let stl = dir.join("ball.stl");
    ball(&stl, 0.5);
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    let first = run(&mut s);
    assert_eq!(first["before"], Value::Null, "there is none before it");

    ok(&mut s, "case.set", json!({"speed": 2.0}));
    let st = run(&mut s);
    let b = &st["before"];
    assert_eq!((&b["compared_with_run"], &b["changed"]), (&json!(1), &json!(["Speed 1 → 2 m/s"])), "{b}");
    // four times the force and somewhat less, at twice the speed
    let was = b["was"].as_array().unwrap().iter().find(|w| w["report"] == "Drag force").unwrap();
    let old = first["answer"]["values"].as_array().unwrap().iter().find(|v| v["report"] == "Drag force").unwrap();
    assert_eq!(was["value"], old["value"]);
    assert!(was["change"].as_str().unwrap().starts_with('+'), "{was}");

    // the part's file holds another part now, under the same name
    std::thread::sleep(std::time::Duration::from_millis(20));
    ball(&stl, 0.4);
    let st = run(&mut s);
    assert_eq!(st["before"]["changed"], json!(["Part: another shape than before, in the same file"]), "{}", st["before"]);
    // and the same case again: the same answer
    let st = run(&mut s);
    assert_eq!(st["before"]["changed"], json!([]));
    assert!(st["before"]["was"].as_array().unwrap().iter().all(|w| w["change"] == "the same"), "{}", st["before"]);

    let l = ok(&mut s, "results.list", json!({}));
    let runs = l["runs"].as_array().unwrap();
    assert_eq!(runs.iter().map(|r| r["compared_with_run"].clone()).collect::<Vec<_>>(), [Value::Null, json!(1), json!(2), json!(3)]);
    assert_eq!(runs[1]["changed"], json!(["Speed 1 → 2 m/s"]));
    assert!(runs[1]["cells"].as_f64().unwrap() > 500.0, "{}", runs[1]);
    assert_eq!(runs[1]["fidelity"], Value::Null, "the user gave the cell size");
    assert_eq!(runs[0]["answer"]["values"], first["answer"]["values"]);

    // back to the first run's set-up: its speed, with what looks at the flow as it is now
    ok(&mut s, "scene.add", json!({"scene": {"name": "Seen from the side", "type": "velocity_vertical"}}));
    let d = ok(&mut s, "version.diff", json!({"from": "run 1"}));
    assert_eq!(d["in_words"], json!(["Speed 1 → 2 m/s"]), "{d}");
    ok(&mut s, "version.restore", json!({"name": "run 1"}));
    assert_eq!(s.case.tunnel.speed, 1.0);
    assert!(s.case.scenes.by_name("Seen from the side").is_some());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_runs_of_a_case_follow_it_when_it_is_saved() {
    let dir = tmp("saved");
    let work = dir.join("work");
    std::fs::create_dir_all(&work).unwrap();
    let (stl, other) = (dir.join("ball.stl"), dir.join("small.stl"));
    ball(&stl, 0.5);
    ball(&other, 0.25);

    // run twice before the case has a file
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    run(&mut s);
    ok(&mut s, "case.set", json!({"speed": 2.0}));
    let answer = run(&mut s)["answer"]["values"].clone();
    let file = work.join("ball.fluidcraft.toml");
    let saved = ok(&mut s, "case.save", json!({ "path": file }));
    assert_eq!(saved.get("notes"), None, "{saved}");
    assert_eq!(listed(&mut s), ["1", "2"]);
    // opened again it shows its newest run, and its next one counts on
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(listed(&mut t), ["1", "2"]);
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 2);
    assert_eq!(ok(&mut t, "results.list", json!({}))["runs"][1]["answer"]["values"], answer);
    let st = run(&mut t);
    assert_eq!((t.run_number(), &st["before"]["compared_with_run"], &st["before"]["changed"]), (3, &json!(2), &json!([])));

    // another case beside it, which writes to the same folder: neither shows the other's answer
    set_up(&mut s, &other);
    assert_eq!(listed(&mut s), ["(1)", "(2)"], "the case before it is another one");
    // asked for its flow it says that it has none, and opens another case's only when told to
    let e = execute(&mut s, "results.open", json!({})).unwrap_err().to_string();
    assert!(e.contains("no run of this case has saved states"), "{e}");
    execute(&mut s, "export.vtk", json!({"path": dir.join("flow.vtu")})).unwrap_err();
    // (what Render in Blender does)
    let e = fluidcraft_api::blender::export(&s, &Default::default(), &mut |_, _| {}).map(|_| ()).unwrap_err();
    assert!(e.contains("no run of this case has saved fields yet"), "{e}");
    assert_eq!(ok(&mut s, "results.open", json!({"run": 1}))["opened"]["run"], 1);
    ok(&mut s, "results.close", json!({}));
    let st = run(&mut s);
    assert_eq!((s.run_number(), &st["before"]), (3, &Value::Null), "the folder of the unsaved cases counts on");
    ok(&mut s, "case.save", json!({"path": work.join("small.fluidcraft.toml")}));
    // (3 is taken there)
    assert_eq!((listed(&mut s), s.run_number()), (vec!["(1)".into(), "(2)".into(), "(3)".into(), "4".into()], 4));
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(listed(&mut t), ["1", "2", "3", "(4)"]);
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 3);
    ok(&mut t, "case.open", json!({"path": work.join("small.fluidcraft.toml")}));
    assert_eq!(ok(&mut t, "report.get", json!({}))["from_run"]["run"], 4);

    // saved as another file, the runs so far go with it; the file it had keeps them
    ok(&mut t, "case.open", json!({ "path": file }));
    ok(&mut t, "case.save", json!({"path": work.join("fast.fluidcraft.toml")}));
    ok(&mut t, "case.set", json!({"speed": 3.0}));
    let st = run(&mut t);
    assert_eq!((t.run_number(), &st["before"]["changed"]), (5, &json!(["Speed 2 → 3 m/s"])));
    assert_eq!(listed(&mut t), ["1", "2", "3", "(4)", "5"]);
    ok(&mut t, "case.open", json!({ "path": file }));
    assert_eq!(listed(&mut t), ["1", "2", "3", "(4)", "(5)"]);

    // a file renamed outside FluidCraft still has its runs, and not the others'
    let renamed = work.join("fast ball.fluidcraft.toml");
    std::fs::rename(work.join("fast.fluidcraft.toml"), &renamed).unwrap();
    ok(&mut t, "case.open", json!({ "path": renamed }));
    assert_eq!(listed(&mut t).last().unwrap(), "5");
    assert!(listed(&mut t).contains(&"(4)".to_string()));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_copy_takes_the_runs_along_and_leaves_the_session_with_its_own() {
    let dir = tmp("copy");
    let (work, other) = (dir.join("work"), dir.join("other"));
    std::fs::create_dir_all(&work).unwrap();
    std::fs::create_dir_all(&other).unwrap();
    let stl = dir.join("ball.stl");
    ball(&stl, 0.5);
    // a case in the copy's folder has a run there already
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({"path": other.join("before.fluidcraft.toml")}));
    run(&mut s);

    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({"path": work.join("ball.fluidcraft.toml")}));
    run(&mut s);
    ok(&mut s, "case.save", json!({"path": other.join("copy.fluidcraft.toml"), "copy": true}));
    assert_eq!((s.run_number(), listed(&mut s)), (1, vec!["1".to_string()]), "the session's run is still the first of its folder");
    run(&mut s);
    assert_eq!((s.run_number(), listed(&mut s)), (2, vec!["1".to_string(), "2".to_string()]));
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({"path": other.join("copy.fluidcraft.toml")}));
    assert_eq!(listed(&mut t), ["(1)", "2"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The folder of a case can be moved, copied or passed on: its runs had the parts that lie beside it now, not those of
/// where it was.
#[test]
fn a_case_whose_folder_moved_has_the_set_up_its_runs_had() {
    let dir = tmp("moved");
    let (old, new) = (dir.join("old"), dir.join("new"));
    std::fs::create_dir_all(&old).unwrap();
    ball(&old.join("ball.stl"), 0.5);
    ball(&old.join("small.stl"), 0.25);
    let mut s = session(&dir);
    set_up(&mut s, &old.join("ball.stl"));
    ok(&mut s, "parts.add", json!({"name": "Small", "source": {"type": "discrete", "file": old.join("small.stl"), "unit": "m"}, "placement": {"translate": [2.0, 0.0, 0.0]}}));
    ok(&mut s, "case.save", json!({"path": old.join("two.fluidcraft.toml")}));
    run(&mut s);
    drop(s);
    std::fs::rename(&old, &new).unwrap();

    let since = |s: &Session| fluidcraft_api::runs::since(s, &fluidcraft_api::runs::shown(s).expect("its run")).iter().map(|c| c.text()).collect::<Vec<_>>();
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({"path": new.join("two.fluidcraft.toml")}));
    assert_eq!((listed(&mut t), since(&t)), (vec!["1".to_string()], vec![]));
    // the report on it and the comparison with the copy it has kept find them too
    let page = |t: &mut Session| {
        ok(t, "report.html", json!({"path": new.join("report.html")}));
        std::fs::read_to_string(new.join("report.html")).unwrap()
    };
    let told = page(&mut t);
    assert!(!told.contains("could not be made") && !told.contains("No such file") && !told.contains(&*old.to_string_lossy()), "{}", &told[..2000]);
    assert!(told.contains("<h1>Simulation report: two</h1>") && !told.contains("The parts have been changed since this run"));
    let kept = t.runs_of_case()[0].1.join("case.fluidcraft.toml");
    let differs = ok(&mut t, "case.diff", json!({"path": kept}));
    assert_eq!(differs["summary"], json!([]), "{differs}");
    ok(&mut t, "case.set", json!({"speed": 2.0}));
    assert_eq!(since(&t), ["Speed 1 → 2 m/s"]);
    // back at the run's set-up, with the files that are there now
    ok(&mut t, "version.restore", json!({"name": "run 1"}));
    let files: Vec<PathBuf> =
        t.case.tunnel.parts.iter().filter_map(|p| if let fluidcraft::parts::PartSource::Discrete { file, .. } = &p.source { Some(file.clone()) } else { None }).collect();
    assert_eq!((t.case.tunnel.speed, files), (1.0, vec![new.join("ball.stl"), new.join("small.stl")]));
    assert_eq!(run(&mut t)["before"]["changed"], json!([]));

    // the file beside the case holds another part than the run had
    ball(&new.join("small.stl"), 0.3);
    let mut t = session(&dir);
    ok(&mut t, "case.open", json!({"path": new.join("two.fluidcraft.toml")}));
    assert_eq!(since(&t), ["Part: another shape than before, in the same file"]);
    assert!(page(&mut t).contains("The parts have been changed since this run"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A run can come to its end with a flow that cannot be, however still its values stand. The case says so wherever it
/// tells them, also when it is opened again; a later run is compared with the last sound one, and a study leaves the
/// values out.
#[test]
fn a_run_with_a_wrong_flow_gives_no_answer() {
    let dir = tmp("wrong");
    let stl = dir.join("ball.stl");
    ball(&stl, 0.5);
    let file = dir.join("ball.fluidcraft.toml");
    let mut s = session(&dir);
    set_up(&mut s, &stl);
    ok(&mut s, "case.save", json!({"path": file}));
    run(&mut s);
    ok(&mut s, "case.set", json!({"speed": 2.0}));
    let st = run(&mut s);
    assert!(st["answer"].get("wrong").is_none() && ok(&mut s, "report.get", json!({})).get("wrong").is_none(), "{st}");
    ok(&mut s, "case.save", json!({}));
    let manifest = s.run_dir.clone().unwrap().join("run.json");
    drop(s);
    // as the run writes it when the solver finds cells that hold more energy than what drives the flow
    let mut m: Value = serde_json::from_str(&std::fs::read_to_string(&manifest).unwrap()).unwrap();
    assert!(m.get("energy_spot").is_none(), "a sound flow has none: {m}");
    m["energy_spot"] = json!({"at": [0.5, 0.0, 0.25], "speed": 40.0, "times": 399.0, "cells": 3});
    std::fs::write(&manifest, m.to_string()).unwrap();

    let mut s = session(&dir);
    ok(&mut s, "case.open", json!({"path": file}));
    let why = "the flow is wrong in 3 cells, which hold up to 399 times more energy than what drives it";
    assert_eq!(ok(&mut s, "report.get", json!({}))["wrong"], json!(format!("Do not use these values: {why}.")));
    assert!(ok(&mut s, "report.get", json!({"run": 1})).get("wrong").is_none());
    let advice = ok(&mut s, "advice.list", json!({}));
    let told = advice["advice"].as_array().unwrap().iter().find(|i| i["rule"] == "bp.convergence.energy").unwrap_or_else(|| panic!("{advice}"));
    assert!(told["message"].as_str().unwrap().contains("near (0.5, 0, 0.25) m"), "{told}");

    // the next run stands beside the first one, whose flow is sound
    ok(&mut s, "case.set", json!({"speed": 3.0}));
    let st = run(&mut s);
    assert_eq!((&st["before"]["compared_with_run"], &st["before"]["changed"]), (&json!(1), &json!(["Speed 1 → 3 m/s"])), "{st}");
    let l = ok(&mut s, "results.list", json!({}));
    let second = &l["runs"][1];
    assert_eq!((&second["answer"]["wrong"], &second["answer"]["trend"]), (&json!(true), &Value::Null), "{second}");
    assert_eq!(second["answer"]["in_words"], json!(format!("Do not use this answer: {why}.")));

    // the study takes the three runs as they are, and compares the two that count
    ok(&mut s, "study.start", json!({"parameters": [{"key": "speed", "values": [1, 2, 3]}]}));
    let mut st = ok(&mut s, "study.status", json!({"wait_s": 60}));
    while st["state"] == "running" {
        st = ok(&mut s, "study.status", json!({"wait_s": 60}));
    }
    let of = |i: usize, key: &str| st["outcomes"][i].get(key).cloned().unwrap_or(Value::Null);
    assert_eq!([of(0, "run"), of(1, "run"), of(2, "run")], [json!(1), json!(2), json!(3)], "{st}");
    assert_eq!([of(0, "error"), of(1, "error"), of(2, "error")], [Value::Null, json!(why), Value::Null], "{st}");
    assert_eq!(of(1, "goals"), json!({}));
    let drag = st["envelope"]["goals"].as_array().unwrap().iter().find(|g| g["goal"] == "Drag force").unwrap();
    assert_eq!(drag["count"], json!(2), "{drag}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn undo_and_a_crash_bring_the_runs_back_with_the_case() {
    let dir = tmp("back");
    let stl = dir.join("ball.stl");
    ball(&stl, 0.5);
    let mut s = session(&dir);
    s.enable_autosave(dir.join("recovery"));
    set_up(&mut s, &stl);
    run(&mut s);
    run(&mut s);
    // a new case has no runs, and undo gives the first one's back
    ok(&mut s, "case.new", json!({}));
    assert_eq!(listed(&mut s), ["(1)", "(2)"]);
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(listed(&mut s), ["1", "2"]);

    // the program dies with the case unsaved: what it leaves is another process's recovery file
    let info = std::fs::read_dir(dir.join("recovery")).unwrap().flatten().map(|e| e.path()).find(|p| p.extension().is_some_and(|e| e == "json")).unwrap();
    let mut v: Value = serde_json::from_str(&std::fs::read_to_string(&info).unwrap()).unwrap();
    v["pid"] = json!(4_000_000);
    std::fs::write(&info, v.to_string()).unwrap();
    std::mem::forget(s);
    let mut t = session(&dir);
    t.enable_autosave(dir.join("recovery"));
    let list = ok(&mut t, "recovery.list", json!({}));
    ok(&mut t, "recovery.open", json!({"id": list["recovered"][0]["id"]}));
    assert_eq!(listed(&mut t), ["1", "2"]);
    let _ = std::fs::remove_dir_all(&dir);
}
