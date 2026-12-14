// SPDX-License-Identifier: AGPL-3.0-or-later
//! Plots as pictures and data (plot.render, plot.export) and their style (Monitor.style through
//! object.set): titles, log axes, locked ranges, a second axis for a report in another unit,
//! each series' line. Studio, agents and the HTML report draw them the same way.

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::PathBuf;

/// A session with a ball of diameter 1 m, its results in a fresh folder.
fn ball(tag: &str) -> (Session, PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-plots-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    // a force and a coefficient in one plot
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "Mixed", "reports": ["Drag force", "Drag coefficient"]}})).unwrap();
    (s, dir)
}

fn picture(out: &fluidcraft_api::commands::Output) -> fluidcraft_post::raster::Image {
    fluidcraft_post::raster::Image::from_png(&out.images[0].bytes).unwrap()
}

#[test]
fn plots_are_pictures_and_data_with_units() {
    let (mut s, dir) = ball("render");
    // before a run: a picture that says so
    let r = execute(&mut s, "plot.render", json!({"name": "Mixed"})).unwrap();
    assert!(r.json["note"].as_str().is_some_and(|n| n.contains("no data")), "{}", r.json);
    assert_eq!((picture(&r).width, picture(&r).height), (1200, 600));

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let n = s.run.as_ref().unwrap().progress(|p| p.samples.len());

    let r = execute(&mut s, "plot.render", json!({"name": "Mixed", "width": 800, "height": 400})).unwrap();
    let j = &r.json;
    assert!(j.get("note").is_none(), "{j}");
    assert_eq!((j["first_axis"].as_str(), j["second_axis"].as_str(), j["x_axis"].as_str()), (Some("Drag force [N]"), Some("Drag coefficient"), Some("Physical time [s]")), "{j}");
    assert_eq!((j["series"][0]["axis"].as_str(), j["series"][1]["axis"].as_str()), (Some("first"), Some("second")), "a number without a unit goes on the second axis: {j}");
    assert_eq!(j["series"][0]["points"].as_u64(), Some(n as u64));
    let latest = execute(&mut s, "report.get", json!({})).unwrap().json["reports"]["Drag force"]["latest"].clone();
    assert_eq!(j["series"][0]["latest"], latest, "the plot's latest value is the report's");
    assert_eq!((picture(&r).width, picture(&r).height), (800, 400));

    // the data: a column for time and one per series, headed with their units
    let csv = dir.join("mixed.csv");
    let e = execute(&mut s, "plot.export", json!({"name": "Mixed", "path": csv})).unwrap().json;
    assert_eq!(e["rows"].as_u64(), Some(n as u64), "{e}");
    let text = std::fs::read_to_string(&csv).unwrap();
    assert_eq!(text.lines().next(), Some("Physical time [s],Drag force [N],Drag coefficient [-]"));
    assert_eq!(text.lines().count(), n + 1);
    // the pictures
    let svg = dir.join("mixed.svg");
    execute(&mut s, "plot.export", json!({"name": "Mixed", "path": svg, "width": 1000, "height": 500})).unwrap();
    let doc = std::fs::read_to_string(&svg).unwrap();
    assert!(doc.contains("<svg") && doc.contains("width=\"1000\"") && doc.contains("<title>Mixed</title>"), "{doc}");
    let png = dir.join("mixed.picture");
    execute(&mut s, "plot.export", json!({"name": "Mixed", "path": png, "format": "png"})).unwrap();
    assert!(std::fs::read(&png).unwrap().starts_with(b"\x89PNG"));
    // from the stored run: the same
    let stored = execute(&mut s, "plot.render", json!({"name": "Mixed", "run": 1})).unwrap().json;
    assert_eq!(stored["series"][0]["latest"], latest, "{stored}");
    // the residuals plot draws too
    execute(&mut s, "plot.render", json!({"name": "Residuals"})).unwrap();

    for (bad, why) in [
        (json!({"name": "Nope"}), "no plot named"),
        (json!({"name": "Mixed", "width": 10}), "64 to 4096"),
    ] {
        let e = execute(&mut s, "plot.render", bad).unwrap_err();
        assert!(e.code == "bad_params" && e.message.contains(why), "{}", e.message);
    }
    let e = execute(&mut s, "plot.export", json!({"name": "Mixed", "path": dir.join("mixed.xyz")})).unwrap_err();
    assert_eq!(e.code, "bad_params", "{}", e.message);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_plots_style_is_an_object_set_with_one_undo_step() {
    let (mut s, dir) = ball("style");
    let style = json!({
        "title": "Drag of the ball",
        "y": {"log": true, "format": {"scientific": 2}},
        "x": {"window": 0.5},
        "series": {"Drag coefficient": {"axis": "first", "colour": "#d62728", "width": 2.5, "dashed": true}}
    });
    let m = json!({"name": "Mixed", "reports": ["Drag force", "Drag coefficient"], "style": style});
    execute(&mut s, "object.set", json!({"kind": "monitor", "name": "Mixed", "object": m})).unwrap();
    let r = execute(&mut s, "plot.render", json!({"name": "Mixed"})).unwrap().json;
    assert_eq!(r["title"], "Drag of the ball");
    assert!(r.get("second_axis").is_none(), "the coefficient is on the first axis now: {r}");
    let mon = s.case.monitors.by_name("Mixed").unwrap();
    assert!(mon.style.y.log && mon.style.x.window == Some(0.5));
    // the case file keeps it, and reads it back
    let back = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(back.monitors.by_name("Mixed").unwrap().style, mon.style);
    // a renamed report takes its line along
    execute(&mut s, "object.rename", json!({"kind": "report", "name": "Drag coefficient", "new_name": "Cd"})).unwrap();
    assert!(s.case.monitors.by_name("Mixed").unwrap().style.series.contains_key("Cd"));
    execute(&mut s, "case.undo", json!({})).unwrap();
    // one undo step takes the style away
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.monitors.by_name("Mixed").unwrap().style.is_default());

    // a range that cannot be drawn is a warning on the plot
    let m = json!({"name": "Mixed", "reports": ["Drag force"], "style": {"y": {"min": 5.0, "max": 1.0}}});
    execute(&mut s, "object.set", json!({"kind": "monitor", "name": "Mixed", "object": m})).unwrap();
    let issues = s.case.issues();
    let i = issues.iter().find(|i| i.rule == "plot.style").expect("a warning on the plot's style");
    assert!(i.message.contains("not below its maximum"), "{}", i.message);
    std::fs::remove_dir_all(&dir).ok();
}
