// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mean over time of the wind and of what it carries in a lattice Boltzmann run, through the commands (what Studio and an agent do), on
//! the CPU: from when on it is, that a picture and a report at a point read it, and that a case can go without it.

use fluidcraft_api::scenes::catalog;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn names(s: &Session) -> Vec<String> {
    catalog(&s.case, None).into_iter().map(|f| f.name).collect()
}

/// A stack 1 m wide and 3 m high in a wind of 4 m/s, which lets out air with smoke in it at its top, straight up. The plume swings.
fn stack(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Stack", "source": {"type": "cylinder", "radius": 0.5, "length": 3.0, "axis": "z"}}));
    ok(&mut s, "case.set", json!({"cells": 10, "device": "cpu", "speed": 4.0, "flow_throughs": 1.5, "out": dir.join("out")}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 3.0, "x_max": 6.0, "y_min": 3.0, "y_max": 3.0, "z_min": 3.0, "z_max": 4.0}}));
    ok(&mut s, "scalar.add", json!({"physics": "Fluid", "scalar": {"name": "Smoke", "unit": "g/m3", "diffusivity": 1e-5}}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Part surface"}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Part surface Top", "kind": {"type": "inlet", "speed": 4.0, "direction": [0.0, 0.0, 1.0]}}));
    ok(&mut s, "boundary.scalar", json!({"region": "Tunnel", "name": "Part surface Top", "scalar": "Smoke", "value": 2.0}));
    s
}

#[test]
fn a_report_at_a_point_reads_the_mean_of_the_wind_and_the_smoke() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-means-{}", std::process::id()));
    let mut s = stack(&dir);
    // (the case has the means before the run, and can go without them)
    let means = ["Mean velocity", "Mean pressure", "Velocity RMS", "Resolved turbulent kinetic energy", "Mean Smoke"];
    let has = |s: &Session| means.map(|m| names(s).iter().any(|n| n == m));
    assert_eq!(has(&s), [true; 5], "{:?}", names(&s));
    ok(&mut s, "scale_resolving.set", json!({"physics": "Fluid", "statistics": "off"}));
    assert_eq!(has(&s), [false; 5], "{:?}", names(&s));
    ok(&mut s, "scale_resolving.set", json!({"physics": "Fluid", "statistics": "on", "statistics_start": 1.5}));
    assert_eq!(has(&s), [true; 5], "{:?}", names(&s));
    // behind the stack, over its mouth: the field at each moment with its mean since then, and the field that holds the mean
    let at = [1.5, 0.0, 2.25];
    for (name, field, mean, component) in [("Wind", "Velocity", "Mean velocity", Some("x")), ("Smoke there", "Smoke", "Mean Smoke", None)] {
        let probe = |name: String, field: &str, over: Option<Value>| {
            let field = component.map_or(json!(field), |c| json!({"name": field, "component": c}));
            let mut r = json!({"name": name, "type": "probe", "at": at, "field": field});
            if let Some(over) = over {
                r["average_over"] = over;
            }
            json!({"report": r})
        };
        ok(&mut s, "report.add", probe(name.into(), field, None));
        ok(&mut s, "report.add", probe(format!("{name}, since then"), field, Some(json!({"since_time": 1.5}))));
        ok(&mut s, "report.add", probe(format!("{name}, its mean"), mean, None));
    }
    // the strongest suction of a gust, as a function of the mean and of how far it swings
    ok(&mut s, "field_function.add", json!({"function": {"name": "Suction", "expression": "${Mean pressure} - 3.5 * ${Pressure RMS}"}}));
    for (name, field) in [("Pressure", "Mean pressure"), ("Swings", "Pressure RMS"), ("Suction", "Suction")] {
        ok(&mut s, "report.add", json!({"report": {"name": format!("{name} there"), "type": "probe", "at": at, "field": field}}));
    }
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let notes = s.run.as_ref().unwrap().progress(|p| p.notes.clone());
    println!("{notes:?}");
    assert!(notes.iter().any(|n| n.contains("the mean of the flow over time is from 1.5")), "{notes:?}");
    let reports = ok(&mut s, "report.get", json!({}))["reports"].clone();
    let last = |name: &str| reports[name]["latest"].as_f64().unwrap_or_else(|| panic!("{name}: {reports}"));
    for (name, unit) in [("Wind", "m/s"), ("Smoke there", "g/m3")] {
        let [now, since, mean] = [last(name), last(&format!("{name}, since then")), last(&format!("{name}, its mean"))];
        println!("{name}: {now} at the end, {since} on the mean of the report, {mean} in the field that holds the mean, {unit}");
        assert_eq!(reports[&format!("{name}, its mean")]["unit"], unit);
        assert!((mean / since - 1.0).abs() < 0.03, "{name}: {mean} for {since}");
    }
    let [mean, swings, suction] = ["Pressure there", "Swings there", "Suction there"].map(last);
    println!("pressure: {mean} Pa on the mean, swings of {swings} Pa, suction {suction} Pa");
    assert!(swings > 0.05 && (suction - (mean - 3.5 * swings)).abs() < 0.05 * swings, "{suction} for {mean} - 3.5 * {swings}");
    // the run's last fields have them too
    let fields = s.run.as_ref().unwrap().progress(|p| p.fields.clone()).expect("fields");
    let there: Vec<String> = catalog(&s.case, Some(&fields)).into_iter().map(|f| f.name).collect();
    assert!(means.iter().all(|m| there.iter().any(|n| n == m)), "{there:?}");
    let _ = std::fs::remove_dir_all(&dir);
}
