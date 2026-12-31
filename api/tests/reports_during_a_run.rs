// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reports added while a run goes, or after it has ended: a finite-volume run samples point
//! probes, surface statistics and statistics of them from its next sample on, so their values and
//! curves start there, and one that has ended gives them their values at once, from the solution
//! it keeps. A report follows the derived part and the field function it is taken on. Until it has
//! values, and where the running solver cannot take a report as it goes, report.get says when it
//! gets them.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A ball of diameter 1 m in a steady laminar finite-volume run on a coarse mesh, `steps`
/// iterations long.
fn ball(tag: &str, steps: usize) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-reports-during-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 1.5e-3, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { base_size, prism_layers, .. } } = &mut m.kind {
            *base_size = 0.5;
            *prism_layers = 1;
        }
    }
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": steps}})).unwrap();
    (s, dir)
}

fn add(s: &mut Session, r: Value) {
    execute(s, "report.add", json!({ "report": r })).unwrap_or_else(|e| panic!("{r}: {e}"));
}

/// The values of every report through the run, by column name ("Wake speed [m/s]").
fn history(s: &mut Session) -> impl Fn(&str) -> Vec<f64> {
    let h = execute(s, "report.history", json!({"max_points": 1_000_000})).unwrap().json;
    move |name: &str| {
        let cols: Vec<&str> = h["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap()).collect();
        let k = cols.iter().position(|c| *c == name).unwrap_or_else(|| panic!("{name} in {cols:?}"));
        h["rows"].as_array().unwrap().iter().map(|r| r[k].as_f64().unwrap_or(f64::NAN)).collect()
    }
}

fn pending(s: &mut Session, name: &str) -> Value {
    execute(s, "report.get", json!({})).unwrap().json["reports"][name]["pending"].clone()
}

/// The latest value of report `name`, which waits for nothing.
fn value(s: &mut Session, name: &str) -> f64 {
    let r = execute(s, "report.get", json!({})).unwrap().json["reports"][name].clone();
    assert!(r["pending"].is_null(), "{name}: {r}");
    r["latest"].as_f64().unwrap_or_else(|| panic!("{name} has no value: {r}"))
}

/// Start or go on with the run, and wait until it has ended.
fn run(s: &mut Session, command: &str, params: Value) {
    execute(s, command, params).unwrap();
    let st = execute(s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" && st["can_go_on"] == true, "{st}");
}

/// A plane across the wake at `x`.
fn plane(s: &mut Session, name: &str, x: f64) {
    execute(s, "derived_part.add", json!({"part": {"name": name, "shape": {"type": "plane", "origin": [x, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}}})).unwrap();
}

/// The mean speed over the derived part `on`.
fn mean_speed(name: &str, on: &str) -> Value {
    json!({"name": name, "type": "surface", "statistic": "area_average", "field": "Velocity", "parts": [on]})
}

/// The case of `s` saved in `dir` and opened in a new session, which reads the run from its folder.
fn opened_again(mut s: Session, dir: &std::path::Path) -> Session {
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();
    drop(s);
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({ "path": path })).unwrap();
    assert!(t.run.is_none());
    t
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

#[test]
fn a_report_added_after_the_run_has_its_value_at_once() {
    let reports = |s: &mut Session| {
        let inlet = s.case.setup.regions.0[0].boundaries.iter().find(|b| format!("{:?}", b.kind).starts_with("Inlet")).map(|b| b.name.clone()).expect("an inlet");
        plane(s, "Wake plane", 1.0);
        for r in [
            json!({"name": "Wake speed", "type": "probe", "at": [1.0, 0.0, 0.0], "quantity": "speed"}),
            json!({"name": "Wake pressure", "type": "probe", "at": [1.0, 0.2, 0.0], "field": "Pressure"}),
            json!({"name": "Inlet mass flow", "type": "surface", "statistic": "mass_flow", "parts": [inlet]}),
            json!({"name": "Wake flow", "type": "surface", "statistic": "mass_flow", "parts": ["Wake plane"]}),
            json!({"name": "Force on the walls", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": ["*"]}),
            json!({"name": "Pressure force", "type": "force", "direction": [1.0, 0.0, 0.0], "part": "pressure"}),
            json!({"name": "Mean wake speed", "type": "statistic", "of": "Wake speed", "statistic": "mean"}),
            json!({"name": "Cells", "type": "system", "quantity": "cell_count"}),
        ] {
            add(s, r);
        }
    };
    let new = ["Wake speed", "Wake pressure", "Inlet mass flow", "Wake flow", "Force on the walls", "Pressure force", "Mean wake speed", "Cells"];

    let (mut s, dir) = ball("after", 10);
    run(&mut s, "run.start", json!({}));
    let drag = history(&mut s)("Drag force [N]");
    reports(&mut s);
    let values = new.map(|n| value(&mut s, n));
    // what the run says of one of them
    let got = execute(&mut s, "report.get", json!({})).unwrap().json;
    let row = got["table"].as_array().unwrap().iter().find(|r| r["name"] == "Wake speed").unwrap().clone();
    assert!(row["step"] == 10 && row["samples"] == 1 && row["made_after"] == true, "{row}");
    // those the run had keep theirs
    assert_eq!(history(&mut s)("Drag force [N]"), drag);

    // the same values as in a run that had the reports from its start
    let (mut t, dir_t) = ball("before", 10);
    reports(&mut t);
    run(&mut t, "run.start", json!({}));
    for (n, v) in new.iter().zip(values).filter(|(n, _)| **n != "Mean wake speed") {
        let w = value(&mut t, n);
        assert!(close(v, w), "{n}: {v} after the run, {w} in it");
    }
    assert!(value(&mut t, "Inlet mass flow") < 0.0, "what comes in through the inlet is negative");

    // the run goes on from there: their curves start at the step it had ended at
    run(&mut s, "run.step", json!({"n": 5}));
    let col = history(&mut s);
    for n in ["Wake speed [m/s]", "Wake pressure [Pa]", "Inlet mass flow [kg/s]", "Wake flow [kg/s]", "Force on the walls [N]", "Mean wake speed [m/s]"] {
        let v = col(n);
        assert!(v.len() == 15 && v[..9].iter().all(|x| x.is_nan()) && v[9..].iter().all(|x| x.is_finite()), "{n}: {v:?}");
    }
    // the mean over all samples is over those that have values
    let speed = col("Wake speed [m/s]");
    assert!(close(speed[9], values[0]), "{} was {}", speed[9], values[0]);
    assert!(close(col("Mean wake speed [m/s]")[14], speed[9..].iter().sum::<f64>() / 6.0), "{speed:?}");
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Wake", "reports": ["Wake speed"], "x_axis": "step"}})).unwrap();
    let p = execute(&mut s, "plot.render", json!({"name": "Wake", "width": 400, "height": 300})).unwrap().json;
    assert_eq!(p["series"][0]["starts_at"], 10.0, "{p}");
    for d in [dir, dir_t] {
        std::fs::remove_dir_all(&d).ok();
    }
}

#[test]
fn a_report_follows_what_it_is_taken_on() {
    let (mut s, dir) = ball("follows", 10);
    plane(&mut s, "Wake plane", 1.0);
    execute(&mut s, "field_function.add", json!({"function": {"name": "Twice the speed", "expression": "2 * mag($Velocity)", "unit": "m/s"}})).unwrap();
    add(&mut s, mean_speed("Plane speed", "Wake plane"));
    add(&mut s, json!({"name": "Twice", "type": "probe", "at": [1.0, 0.0, 0.0], "field": "Twice the speed"}));
    run(&mut s, "run.start", json!({}));
    let columns = ["Plane speed [m/s]", "Twice [m/s]"];
    let whole = columns.map(|c| history(&mut s)(c));
    assert!(whole.iter().all(|v| v.len() == 10 && v.iter().all(|x| x.is_finite())), "{whole:?}");
    let last_only = |v: &[f64]| v[..9].iter().all(|x| x.is_nan()) && v[9].is_finite();

    // other changes leave their values alone, and so does a new name of what they are taken on
    execute(&mut s, "parameter.add", json!({"name": "far", "value": "2 m"})).unwrap();
    plane(&mut s, "Another plane", 2.0);
    execute(&mut s, "object.rename", json!({"kind": "derived_part", "name": "Wake plane", "new_name": "Behind the ball"})).unwrap();
    assert_eq!(columns.map(|c| history(&mut s)(c)), whole);

    // moved: the value there, and none of its values from where it was
    execute(&mut s, "value.bind", json!({"node": "derived_parts/Behind the ball", "field": "shape.origin.0", "expression": "far"})).unwrap();
    add(&mut s, mean_speed("Speed there", "Another plane"));
    let there = value(&mut s, "Speed there");
    assert!(close(value(&mut s, "Plane speed"), there) && !close(there, whole[0][9]), "{there} against {}", whole[0][9]);
    execute(&mut s, "parameter.set", json!({"name": "far", "value": "3 m"})).unwrap();
    let further = history(&mut s)(columns[0]);
    assert!(last_only(&further) && !close(further[9], there), "{further:?}");
    assert_eq!(history(&mut s)(columns[1]), whole[1], "the other report is on nothing that moved");
    // back again, with all its values
    execute(&mut s, "case.undo", json!({"steps": 3})).unwrap();
    assert_eq!(columns.map(|c| history(&mut s)(c)), whole);

    // a function that gives something else, and back
    let set = |s: &mut Session, times: u32| {
        execute(
            s,
            "object.set",
            json!({"kind": "field_function", "name": "Twice the speed", "object": {"name": "Twice the speed", "expression": format!("{times} * mag($Velocity)"), "unit": "m/s"}}),
        )
        .unwrap();
    };
    set(&mut s, 6);
    let v = history(&mut s)(columns[1]);
    assert!(last_only(&v) && close(v[9], 3.0 * whole[1][9]), "{v:?} against {:?}", whole[1]);
    set(&mut s, 2);
    assert_eq!(columns.map(|c| history(&mut s)(c)), whole);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn values_from_after_the_run_are_kept_with_it() {
    let (mut s, dir) = ball("kept", 10);
    add(&mut s, json!({"name": "First", "type": "probe", "at": [1.0, 0.0, 0.0], "quantity": "speed"}));
    run(&mut s, "run.start", json!({}));
    let untouched = execute(&mut s, "report.html", json!({"path": dir.join("a.html"), "scenes": false})).unwrap().json;
    plane(&mut s, "Wake plane", 1.0);
    add(&mut s, mean_speed("Plane speed", "Wake plane"));
    add(&mut s, json!({"name": "Second", "type": "probe", "at": [2.0, 0.0, 0.0], "quantity": "pressure"}));
    add(&mut s, json!({"name": "Force on the walls", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": ["*"]}));
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Behind the ball", "reports": ["First", "Second"]}})).unwrap();
    let names = ["First", "Plane speed", "Second", "Force on the walls", "Drag force"];
    let values = names.map(|n| value(&mut s, n));

    // the page has them, and the plot, and trusts the run no less for them
    let page = execute(&mut s, "report.html", json!({"path": dir.join("b.html"), "scenes": false})).unwrap().json;
    let html = std::fs::read_to_string(dir.join("b.html")).unwrap();
    for x in ["Plane speed", "Force on the walls", "Behind the ball", "made after the run"] {
        assert!(html.contains(x), "{x} is not on the page");
    }
    assert_eq!(page["notices"], untouched["notices"]);

    let mut t = opened_again(s, &dir);
    for (n, v) in names.iter().zip(values) {
        assert!(close(value(&mut t, n), v), "{n}: {} was {v}", value(&mut t, n));
    }
    let col = history(&mut t);
    assert!(col("First [m/s]").iter().all(|v| v.is_finite()));
    for n in ["Plane speed [m/s]", "Second [Pa]", "Force on the walls [N]"] {
        let v = col(n);
        assert!(v.len() == 10 && v[..9].iter().all(|x| x.is_nan()) && v[9].is_finite(), "{n}: {v:?}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// A case opened again has the values that its reports ask for now, not those they asked for when it
/// ran: of a plane that was moved since, and of a point added since, from the flow the run saved.
#[test]
fn a_case_opened_again_has_the_values_its_reports_ask_for_now() {
    let (mut s, dir) = ball("again", 10);
    let path = dir.join("case.fluidcraft.toml");
    plane(&mut s, "Wake plane", 1.0);
    plane(&mut s, "Further plane", 2.0);
    // the lowest speed behind the ball, which grows with the way from it (the mean stays the same)
    for (name, on) in [("Plane speed", "Wake plane"), ("Further speed", "Further plane")] {
        add(&mut s, json!({"name": name, "type": "surface", "statistic": "minimum", "field": "Velocity", "parts": [on]}));
    }
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();
    run(&mut s, "run.start", json!({}));
    let (near, far) = (history(&mut s)("Plane speed [m/s]"), history(&mut s)("Further speed [m/s]"));
    assert!(far[9] > 1.1 * near[9], "{near:?} {far:?}");
    let points = [
        json!({"name": "Point speed", "type": "probe", "at": [1.0, 0.2, 0.0], "quantity": "speed"}),
        json!({"name": "Point pressure", "type": "probe", "at": [1.0, 0.2, 0.0], "field": "Pressure"}),
    ];
    let open = || {
        let mut t = Session::default();
        execute(&mut t, "case.open", json!({ "path": path })).unwrap();
        assert!(t.run.is_none());
        t
    };
    let move_to = |s: &mut Session, x: f64| {
        execute(s, "object.patch", json!({"kind": "derived_part", "name": "Wake plane", "path": "/shape/origin/0", "value": x})).unwrap();
    };
    // (the fields are saved with fewer digits than the solver has)
    let about = |a: f64, b: f64| (a - b).abs() <= 1e-4 * a.abs().max(b.abs());

    let mut t = open();
    assert_eq!(history(&mut t)("Plane speed [m/s]"), near);
    // moved, it has the value the run itself gives for the new place, at the end only
    let moved = [&mut s, &mut t].map(|s| {
        move_to(s, 1.5);
        let v = history(s)("Plane speed [m/s]");
        assert!(v[..9].iter().all(|x| x.is_nan()), "{v:?}");
        let table = execute(s, "report.get", json!({})).unwrap().json["table"].clone();
        assert_eq!(table.as_array().unwrap().iter().find(|r| r["name"] == "Plane speed").unwrap()["made_after"], true);
        execute(s, "case.undo", json!({})).unwrap();
        assert_eq!(history(s)("Plane speed [m/s]"), near, "back where it was, with all its values");
        v[9]
    });
    assert!(about(moved[0], moved[1]) && moved[0] > 1.02 * near[9] && moved[0] < 0.98 * far[9], "{moved:?} between {} and {}", near[9], far[9]);
    // where another report was taken while the run went it has all of that one's
    move_to(&mut t, 2.0);
    assert_eq!(history(&mut t)("Plane speed [m/s]"), far);
    execute(&mut t, "case.undo", json!({})).unwrap();

    // points added now have the values they get after the run itself
    let after = [&mut s, &mut t].map(|s| {
        points.iter().for_each(|p| add(s, p.clone()));
        ["Point speed", "Point pressure"].map(|n| value(s, n))
    });
    assert!(after[0].iter().zip(after[1]).all(|(a, b)| about(*a, b)), "{after:?}");

    // moved after the run, saved, and opened again: also in a run folder from before what a value is
    // of was kept with it
    move_to(&mut s, 1.5);
    execute(&mut s, "case.save", json!({})).unwrap();
    let there = value(&mut s, "Plane speed");
    assert!(close(there, moved[0]));
    drop(s);
    assert!(close(value(&mut open(), "Plane speed"), there), "the value it had");
    let kept = std::fs::read_dir(dir.join("out/runs")).unwrap().next().unwrap().unwrap().path().join("reports.json");
    let mut defs: Vec<Value> = serde_json::from_str(&std::fs::read_to_string(&kept).unwrap()).unwrap();
    assert_eq!(defs.iter().filter_map(|d| d.as_object().unwrap().get("of")).count(), 2, "{defs:?}");
    defs.iter_mut().for_each(|d| drop(d.as_object_mut().unwrap().remove("of")));
    std::fs::write(&kept, serde_json::to_string(&defs).unwrap()).unwrap();
    assert!(about(value(&mut open(), "Plane speed"), there));
    std::fs::remove_dir_all(&dir).ok();
}

/// So have the reports of what is on the faces of a boundary, which a run keeps beside the fields of its
/// cells at its end: the values are those that the run itself gives after it.
#[test]
fn a_case_opened_again_has_the_values_on_its_boundaries() {
    let (mut s, dir) = ball("boundaries", 10);
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();
    run(&mut s, "run.start", json!({}));
    let named =
        |kind: &str| s.case.setup.regions.0[0].boundaries.iter().find(|b| format!("{:?}", b.kind).starts_with(kind)).map(|b| b.name.clone()).unwrap_or_else(|| panic!("no {kind}"));
    let (inlet, outlet) = (named("Inlet"), named("Outlet"));
    let new = [
        json!({"name": "Force on the walls", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": ["*"]}),
        json!({"name": "Force coefficient", "type": "force_coefficient", "direction": [1.0, 0.0, 0.0], "surfaces": ["*"]}),
        json!({"name": "Moment on the walls", "type": "moment", "axis": [0.0, 0.0, 1.0], "about": [0.0, 1.0, 0.0], "surfaces": ["*"]}),
        json!({"name": "Shear force", "type": "force", "direction": [1.0, 0.0, 0.0], "part": "shear"}),
        json!({"name": "Mass flow out", "type": "surface", "statistic": "mass_flow", "parts": [outlet]}),
        json!({"name": "Total pressure in", "type": "surface", "statistic": "mass_flow_average", "field": "Total pressure", "parts": [inlet]}),
        json!({"name": "Pressure on the ball", "type": "surface", "statistic": "minimum", "field": "Pressure", "parts": ["Part surface"]}),
        json!({"name": "Shear on the ball", "type": "surface", "statistic": "maximum", "field": "Wall shear stress", "parts": ["Part surface"]}),
        json!({"name": "Pressure drop", "type": "pressure_drop", "from": [inlet], "to": [outlet]}),
    ];
    let names = new.each_ref().map(|r| r["name"].as_str().unwrap().to_string());
    let open = || {
        let mut t = Session::default();
        execute(&mut t, "case.open", json!({ "path": path })).unwrap();
        new.iter().for_each(|r| add(&mut t, r.clone()));
        t
    };
    // (read before the run's own session has them, which keeps them with the run)
    let mut t = open();
    let stored: Vec<f64> = names.iter().map(|n| value(&mut t, n)).collect();

    // the runs of older versions kept nothing of that; those reports wait for the next run then, while one
    // in the cells has its value
    let post = std::fs::read_dir(dir.join("out/runs")).unwrap().next().unwrap().unwrap().path().join("post");
    let kept: Vec<_> = std::fs::read_dir(&post).unwrap().map(|f| f.unwrap().path()).filter(|f| f.to_string_lossy().ends_with(".boundaries.fcck")).collect();
    assert_eq!(kept.len(), 1, "{kept:?}");
    let whole = std::fs::read(&kept[0]).unwrap();
    std::fs::remove_file(&kept[0]).unwrap();
    let mut t = open();
    add(&mut t, json!({"name": "Point pressure", "type": "probe", "at": [1.0, 0.2, 0.0], "field": "Pressure"}));
    assert!(value(&mut t, "Point pressure").is_finite());
    names.iter().for_each(|n| assert_eq!(pending(&mut t, n), "gets a value from the next run", "{n}"));
    // a file that is cut short gives no value, and no other one
    std::fs::write(&kept[0], &whole[..whole.len() / 2]).unwrap();
    let got = execute(&mut open(), "report.get", json!({})).unwrap().json["reports"].clone();
    names.iter().for_each(|n| assert!(got[n]["latest"].is_null(), "{n}: {}", got[n]));

    new.iter().for_each(|r| add(&mut s, r.clone()));
    for (n, v) in names.iter().zip(stored) {
        let run = value(&mut s, n);
        assert!(run.is_finite() && (run - v).abs() <= 1e-4 * run.abs().max(1e-12), "{n}: {run} after the run, {v} in the case opened again");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// Eight probes and eight forces on named surfaces take every slot a sample has for them. One of each
/// that is changed after the run keeps its new value too when the run is opened again.
#[test]
fn a_probe_and_a_force_changed_in_a_run_full_of_them_are_kept_with_it() {
    let (mut s, dir) = ball("full", 10);
    for i in 0..8 {
        let x = 0.1 * i as f64;
        add(&mut s, json!({"name": format!("Probe {i}"), "type": "probe", "at": [1.0 + x, 0.0, 0.0], "quantity": "speed"}));
        add(&mut s, json!({"name": format!("Force {i}"), "type": "force", "direction": [1.0, x, 0.0], "surfaces": ["*"]}));
    }
    run(&mut s, "run.start", json!({}));
    let before = ["Probe 7", "Force 7"].map(|n| value(&mut s, n));
    for (name, path, new) in [("Probe 7", "/at", [1.0, 0.7, 0.0]), ("Force 7", "/direction", [1.0, 0.0, 0.7])] {
        execute(&mut s, "object.patch", json!({"kind": "report", "name": name, "path": path, "value": new})).unwrap();
    }
    let names = ["Probe 0", "Probe 7", "Force 0", "Force 7"];
    let values = names.map(|n| value(&mut s, n));
    assert!(values[1] != before[0] && values[3] != before[1], "{before:?} {values:?}");
    let mut t = opened_again(s, &dir);
    for (n, v) in names.iter().zip(values) {
        assert!(close(value(&mut t, n), v), "{n}: {} was {v}", value(&mut t, n));
    }
    // one that is moved in the case opened again has its value from the flow the run saved
    execute(&mut t, "object.patch", json!({"kind": "report", "name": "Probe 6", "path": "/at", "value": [1.0, 0.0, -0.7]})).unwrap();
    assert!((value(&mut t, "Probe 6") - values[1]).abs() < 0.05 * values[1], "beside the ball the flow is much the same on either side");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn reports_added_while_the_run_goes_are_sampled_from_the_next_step() {
    let (mut s, dir) = ball("goes", 400);
    plane(&mut s, "Wake plane", 1.0);
    add(&mut s, mean_speed("Plane speed", "Wake plane"));
    execute(&mut s, "run.start", json!({})).unwrap();
    let step = |s: &mut Session| execute(s, "run.status", json!({"wait_s": 30})).unwrap().json["step"].as_u64().unwrap_or(0);
    let t0 = std::time::Instant::now();
    while step(&mut s) < 3 {
        assert!(t0.elapsed().as_secs() < 300, "the run did not get going");
    }
    add(&mut s, json!({"name": "Wake speed", "type": "probe", "at": [1.0, 0.0, 0.0], "quantity": "speed"}));
    let added = step(&mut s);
    while step(&mut s) < added + 5 {
        assert!(t0.elapsed().as_secs() < 300, "the run stopped going");
    }
    execute(&mut s, "run.stop", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "stopped", "{st}");
    let col = history(&mut s);
    let speed = col("Wake speed [m/s]");
    let n = speed.len();
    // none before it was added, every one from the step after the run took it
    assert!(speed[..3].iter().all(|v| v.is_nan()), "{speed:?}");
    let from = speed.iter().position(|v| v.is_finite()).expect("values");
    assert!(speed[from..].iter().all(|v| v.is_finite()) && n - from >= 4, "{speed:?}");
    assert!(pending(&mut s, "Wake speed").is_null());
    // the run's folder has every value of both, though it was written again as the report came
    let live = ["Plane speed [m/s]", "Wake speed [m/s]"].map(&col);
    let mut t = opened_again(s, &dir);
    let kept = ["Plane speed [m/s]", "Wake speed [m/s]"].map(history(&mut t));
    let same = |a: &Vec<f64>, b: &Vec<f64>| a.len() == b.len() && a.iter().zip(b).all(|(a, b)| a == b || a.is_nan() && b.is_nan());
    assert!(live[0].iter().all(|v| v.is_finite()) && live.iter().zip(&kept).all(|(a, b)| same(a, b)), "{live:?}\n{kept:?}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_lattice_says_when_it_takes_reports_added_as_it_goes() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-reports-during-lattice-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert!(st["state"] == "finished" && st["can_go_on"] == true, "{st}");
    // a probe from the next sample; a force on named surfaces needs the part's surfaces, which
    // a lattice run finds as it starts when it has reports on them
    add(&mut s, json!({"name": "Probe", "type": "probe", "at": [1.5, 0.0, 0.0], "quantity": "speed"}));
    add(&mut s, json!({"name": "Front force", "type": "force", "direction": [1.0, 0.0, 0.0], "surfaces": ["*"]}));
    assert_eq!(pending(&mut s, "Probe"), "starts at the next sample");
    assert_eq!(pending(&mut s, "Front force"), "takes effect when the run restarts or resumes");
    // a surface statistic needs the finite-volume solver, which its panel says
    add(&mut s, json!({"name": "Area", "type": "surface", "statistic": "area", "parts": ["Inlet"]}));
    assert!(pending(&mut s, "Area").is_null());
    std::fs::remove_dir_all(&dir).ok();
}
