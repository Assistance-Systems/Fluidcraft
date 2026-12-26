// SPDX-License-Identifier: AGPL-3.0-or-later
//! Smoke and warm gas in a lattice Boltzmann run through the commands (what Studio and an agent do), on the CPU: a stack
//! lets them out in a wind, and a report follows them at a point behind it.

use fluidcraft_api::fields::FieldSet;
use fluidcraft_api::scenes::catalog;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

/// A stack 1 m wide and 3 m high in a wind of 4 m/s, which lets out air with smoke in it at its top, straight up.
fn stack(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Stack", "source": {"type": "cylinder", "radius": 0.5, "length": 3.0, "axis": "z"}}));
    ok(&mut s, "case.set", json!({"cells": 12, "device": "cpu", "speed": 4.0, "flow_throughs": 1.0, "out": dir.join("out")}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 3.0, "x_max": 6.0, "y_min": 3.0, "y_max": 3.0, "z_min": 3.0, "z_max": 4.0}}));
    ok(&mut s, "scalar.add", json!({"physics": "Fluid", "scalar": {"name": "Smoke", "unit": "g/m3", "diffusivity": 1e-5}}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Part surface"}));
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Part surface Top", "kind": {"type": "inlet", "speed": 4.0, "direction": [0.0, 0.0, 1.0]}}));
    ok(&mut s, "boundary.scalar", json!({"region": "Tunnel", "name": "Part surface Top", "scalar": "Smoke", "value": 2.0}));
    s
}

fn names(s: &Session, run: Option<&FieldSet>) -> Vec<String> {
    catalog(&s.case, run).into_iter().map(|f| f.name).collect()
}

fn rules(s: &mut Session) -> Vec<String> {
    let issues = ok(s, "case.check", json!({}))["issues"].clone();
    issues.as_array().unwrap().iter().map(|i| i["rule"].as_str().unwrap_or("").to_string()).collect()
}

#[test]
fn a_stack_lets_smoke_out_into_the_wind() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-gas-{}", std::process::id()));
    let mut s = stack(&dir);
    // the case knows the smoke before the run
    assert!(names(&s, None).iter().any(|n| n == "Smoke"), "{:?}", names(&s, None));
    // over the stack's mouth, before the stack in the wind, and in the air that the plume goes through
    let at = [("Mouth", [0.0, 0.0, 1.75]), ("Before", [-2.0, 0.0, 1.75]), ("Plume", [2.0, 0.0, 2.5])];
    for (name, at) in at {
        ok(&mut s, "report.add", json!({"report": {"name": name, "type": "probe", "at": at, "field": "Smoke"}}));
    }
    // how much there is of it there for half a second at the most, after the plume has come
    ok(&mut s, "report.add", json!({"report": {"name": "Plume, half a second", "type": "probe", "at": at[2].1, "field": "Smoke", "average_over": {"last_time": 0.5}}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Worst half second", "type": "statistic", "of": "Plume, half a second", "statistic": "maximum", "window": {"since_time": 1.5}}}));
    let said = rules(&mut s);
    assert!(!said.iter().any(|r| r == "report.needs_finite_volume" || r.starts_with("bp.species")), "{said:?}");
    ok(&mut s, "run.start", json!({}));
    let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let reports = ok(&mut s, "report.get", json!({}))["reports"].clone();
    let last = |name: &str| reports[name]["latest"].as_f64().unwrap_or_else(|| panic!("{name}: {reports}"));
    let [mouth, before, plume] = [last("Mouth"), last("Before"), last("Plume")];
    let [mean, worst] = [last("Plume, half a second"), last("Worst half second")];
    println!("smoke over the mouth {mouth}, before the stack {before}, in the plume {plume} g/m3, {mean} over the last half second and {worst} over the worst");
    assert!((1.2..2.02).contains(&mouth) && before.abs() < 1e-3 && (0.02..1.5).contains(&plume), "{mouth}, {before}, {plume}");
    assert!(worst >= mean && (0.02..1.5).contains(&worst) && reports["Worst half second"]["unit"] == "g/m3", "{mean}, {worst}: {}", reports["Worst half second"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A report on the smoke that comes when the run has ended has its values as soon as the run goes on, and one that has moved is
/// read where it is now.
#[test]
fn a_run_that_goes_on_reads_the_smoke_where_the_reports_are_now() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-lattice-gas-more-{}", std::process::id()));
    let mut s = stack(&dir);
    ok(&mut s, "case.set", json!({"cells": 8}));
    let probe = |name: &str, at: [f64; 3]| json!({"report": {"name": name, "type": "probe", "at": at, "field": "Smoke"}});
    ok(&mut s, "report.add", probe("Moves", [-2.0, 0.0, 1.75]));
    ok(&mut s, "run.step", json!({"n": 300}));
    let latest = |s: &mut Session, name: &str| ok(s, "report.get", json!({}))["reports"][name]["latest"].as_f64();
    ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    let first = latest(&mut s, "Moves");
    assert!(first.is_some_and(|v| v.abs() < 1e-3), "before the stack in the wind: {first:?}");
    // over the mouth, from now on
    ok(&mut s, "object.patch", json!({"kind": "report", "name": "Moves", "path": "/at", "value": [0.0, 0.0, 1.75]}));
    ok(&mut s, "report.add", probe("Late", [0.0, 0.0, 1.75]));
    ok(&mut s, "run.step", json!({"n": 40}));
    ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    let (moves, late) = (latest(&mut s, "Moves"), latest(&mut s, "Late"));
    assert!(late.is_some_and(|v| (0.5..2.02).contains(&v)) && moves == late, "{moves:?} and {late:?}");
    let _ = std::fs::remove_dir_all(&dir);
}
