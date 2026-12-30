// SPDX-License-Identifier: AGPL-3.0-or-later
//! A fire in a lattice Boltzmann run through the commands (what Studio and an agent do), on the CPU: what is in a bin burns in a
//! light wind, and reports tell how hot it is over it, how far one sees in the smoke and how much CO there is. The same bin burns
//! on a day without a wind, in a room that one command opens all round.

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

/// Without a wind: one command takes it out of the case, what burns rises straight up, and air comes in to it from all sides alike.
#[test]
fn a_bin_burns_in_still_air() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-still-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Bin", "source": {"type": "cylinder", "radius": 0.5, "length": 1.0, "axis": "z"}}));
    ok(&mut s, "case.set", json!({"cells": 8, "device": "cpu", "out": dir.join("out")}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 1.5, "x_max": 1.5, "y_min": 1.5, "y_max": 1.5, "z_min": 0.5, "z_max": 3.5}}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Part surface"}));
    let fire = json!({"name": "Bin", "shape": {"type": "burner", "boundary": "Part surface Top"}, "hrr": {"type": "constant", "hrr": 3e5}});
    ok(&mut s, "fire.set", json!({"physics": "Fluid", "fire": fire}));
    let still = ok(&mut s, "case.still_air", json!({"seconds": 2.0}));
    assert!(still["issues"].as_array().unwrap().iter().all(|i| i["severity"] == "info"), "{:#}", still["issues"]);
    // it says by itself how warm it is and how fast the air rises over the flames, which stand 1.28 m high
    let over = ["Temperature over the fire", "Upward speed over the fire"];
    let at = s.case.reports.iter().take(2).map(|r| (r.name.as_str(), serde_json::to_value(&r.kind).unwrap()["at"].clone())).collect::<Vec<_>>();
    assert_eq!(at, over.map(|n| (n, json!([0.0, 0.0, 2.42]))), "{:#}", still["changes"]);
    // over the last half second: how warm it is and how fast it rises over the middle of the bin, and how fast the air comes in low down
    // on each of its four sides
    let probe = |name: &str, at: [f64; 3], field: Value| json!({"report": {"name": name, "type": "probe", "at": at, "field": field, "average_over": {"last_time": 0.5}}});
    ok(&mut s, "report.add", probe("Warm", [0.0, 0.0, 2.0], json!({"name": "Temperature"})));
    ok(&mut s, "report.add", probe("Rises", [0.0, 0.0, 2.0], json!({"name": "Velocity", "component": "z"})));
    let sides = [("West", -1.4, 0.0, "x"), ("East", 1.4, 0.0, "x"), ("South", 0.0, -1.4, "y"), ("North", 0.0, 1.4, "y")];
    for (name, x, y, component) in sides {
        ok(&mut s, "report.add", probe(name, [x, y, 0.7], json!({"name": "Velocity", "component": component})));
        ok(&mut s, "report.add", probe(&format!("{name}, warm"), [x, y, 0.7], json!({"name": "Temperature"})));
    }
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let told = ok(&mut s, "report.get", json!({}));
    let (time, reports) = (told["time_s"].as_f64().unwrap(), &told["reports"]);
    let last = |name: &str| reports[name]["latest"].as_f64().unwrap_or_else(|| panic!("{name}: {reports}"));
    let (warm, rises) = (last("Warm"), last("Rises"));
    let inward = sides.map(|(name, x, y, _)| -last(name) * (x + y).signum());
    let outside = last("West, warm");
    println!("{} steps and {time:.2} s: over the bin {:.0} K warmer than outside and {rises:.2} m/s upward, in from the sides {inward:.3?} m/s", st["step"], warm - outside);
    assert!((1.99..2.1).contains(&time), "{time} s, {st}");
    // the flames stand 1.3 m high, and right over them McCaffrey's plume (1979) is some 400 K warm and rises at 5 to 6 m/s
    assert!((100.0..900.0).contains(&(warm - outside)) && (1.0..9.0).contains(&rises), "{warm}, {outside}, {rises}");
    // (a draught through the room would come in on one side and go out on the other)
    let mean = inward.iter().sum::<f64>() / 4.0;
    assert!(mean > 0.02 && inward.iter().all(|v| (v / mean - 1.0).abs() < 0.4), "{inward:?}");
    assert!(sides.iter().all(|(name, ..)| (last(&format!("{name}, warm")) - outside).abs() < 1.0), "{reports}");
    // the answer starts with those two, and nobody waits for the force on the bin to settle
    let answer = &st["answer"];
    assert_eq!([0, 1].map(|k| answer["values"][k]["report"].as_str().unwrap()), over, "{answer:#}");
    assert!((350.0..1200.0).contains(&last(over[0])) && (1.0..9.0).contains(&last(over[1])), "{answer:#}");
    let checked = ok(&mut s, "case.check", json!({}));
    let forces = |i: &&Value| i["rule"] == "bp.convergence.settled" && ["Drag", "Lift", "Side"].iter().any(|f| i["node"].as_str().unwrap().contains(f));
    assert_eq!(checked["issues"].as_array().unwrap().iter().filter(forces).count(), 0, "{:#}", checked["issues"]);
    let _ = std::fs::remove_dir_all(&dir);
}
