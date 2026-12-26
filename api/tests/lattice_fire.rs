// SPDX-License-Identifier: AGPL-3.0-or-later
//! A fire in a lattice Boltzmann run through the commands (what Studio and an agent do), on the CPU: what is in a bin burns in a
//! light wind, and reports tell how hot it is over it, how far one sees in the smoke and how much CO there is.

use fluidcraft_api::scenes::catalog;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

#[test]
fn a_bin_burns_in_the_wind() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-fire-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Bin", "source": {"type": "cylinder", "radius": 0.5, "length": 1.0, "axis": "z"}}));
    ok(&mut s, "case.set", json!({"cells": 8, "device": "cpu", "speed": 2.0, "flow_throughs": 1.0, "out": dir.join("out")}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 1.5, "x_max": 3.0, "y_min": 1.5, "y_max": 1.5, "z_min": 0.5, "z_max": 3.5}}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Part surface"}));
    // it takes a second to get to 1 MW
    let fire = json!({"name": "Bin", "shape": {"type": "burner", "boundary": "Part surface Top"}, "hrr": {"type": "table", "points": [[0.0, 0.0], [1.0, 1e6]]}});
    ok(&mut s, "fire.set", json!({"physics": "Fluid", "fire": fire}));
    // the case knows what there will be to see, and has nothing against it but the radiation that is left out
    let fields: Vec<String> = catalog(&s.case, None).into_iter().map(|f| f.name).collect();
    let smoke = ["Temperature", "Smoke density", "Visibility", "CO concentration", "CO2 volume percent", "O2 volume percent"];
    assert!(smoke.iter().all(|n| fields.iter().any(|f| f == n)), "{fields:?}");
    let issues = ok(&mut s, "case.check", json!({}))["issues"].clone();
    let about: Vec<&Value> = issues.as_array().unwrap().iter().filter(|i| i["rule"].as_str().is_some_and(|r| r.contains("fire"))).collect();
    assert!(!about.is_empty() && about.iter().all(|i| i["severity"] == "info"), "{about:#?}");
    // where the flames end on the lee side, in the smoke behind them and before the bin in the wind, over the last second
    let at = [("Flames", [0.5, 0.0, 1.0]), ("Smoke", [2.1, 0.0, 2.4]), ("Before", [-1.5, 0.0, 1.0])];
    for (place, at) in at {
        for field in ["Temperature", "Visibility", "CO concentration", "O2 volume percent"] {
            ok(&mut s, "report.add", json!({"report": {"name": format!("{place}: {field}"), "type": "probe", "at": at, "field": field, "average_over": {"last_time": 1.0}}}));
        }
    }
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let reports = ok(&mut s, "report.get", json!({}))["reports"].clone();
    let last = |place: &str| ["Temperature", "Visibility", "CO concentration", "O2 volume percent"].map(|f| reports[format!("{place}: {f}")]["latest"].as_f64().unwrap_or_else(|| panic!("{place}, {f}: {reports}")));
    let [flames, smoke, before] = at.map(|(place, _)| last(place));
    println!("temperature, visibility, CO and O2 in the lee of the flames {flames:.1?}, in the smoke {smoke:.1?} and before the bin {before:.1?}");
    let outside = before[0];
    assert!(before[1] == 30.0 && before[2].abs() < 0.1 && (before[3] - 20.95).abs() < 0.05, "{before:?}");
    // the flames stand 2.7 m high, and 650 kW stay in the 5 m³ or so of air that go through them in a second: some 100 K
    for (place, [t, sight, co, o2]) in [("flames", flames), ("smoke", smoke)] {
        assert!((outside + 50.0..outside + 300.0).contains(&t) && sight < 2.0 && co > 100.0 && o2 < 20.5, "{place}: {t}, {sight}, {co}, {o2} where the wind has {before:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
