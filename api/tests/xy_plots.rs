// SPDX-License-Identifier: AGPL-3.0-or-later
//! XY plots: fields along line probes, across section planes and on boundaries against the
//! distance or X, Y, Z, from the flow as it is or from saved steps; made with plot.add or a line
//! probe's Plot along line, read with plot.data, drawn with plot.render and plot.export, renamed
//! along with what they are on, and checked for parts the case lacks.

use fluidcraft_api::nodeactions::{actions, State};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A ball of diameter 1 m in a steady laminar finite-volume run of 20 iterations on a coarse
/// mesh, with its fields saved every 10, a line probe across its wake and a plane through it.
fn ball(tag: &str) -> (Session, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("fluidcraft-xy-plots-{tag}-{}", std::process::id()));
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
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Twenty", "type": "steps", "steps": 20}})).unwrap();
    execute(&mut s, "run.save_fields", json!({"every": 10, "unit": "steps", "keep": 0})).unwrap();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Wake line", "shape": {"type": "line", "from": [1.0, -1.0, 0.0], "to": [1.0, 1.0, 0.0], "points": 41}}})).unwrap();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Mid plane", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}}})).unwrap();
    (s, dir)
}

fn data(s: &mut Session, name: &str) -> Value {
    execute(s, "plot.data", json!({ "name": name })).unwrap_or_else(|e| panic!("{name}: {e}")).json
}

fn numbers(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap_or(f64::NAN)).collect()
}

#[test]
fn xy_plots_draw_fields_along_lines_across_planes_and_on_boundaries() {
    let (mut s, dir) = ball("draw");
    let inlet = s.case.setup.regions.0[0].boundaries.iter().find(|b| format!("{:?}", b.kind).starts_with("Inlet")).map(|b| b.name.clone()).expect("an inlet");
    // before any run there is no flow to draw from
    execute(&mut s, "plot.add", json!({"type": "xy", "name": "Early", "parts": ["Wake line"]})).unwrap();
    let e = execute(&mut s, "plot.data", json!({"name": "Early"})).unwrap_err();
    assert!(e.message.contains("run"), "{e}");
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");

    // right-click the line probe > Plot along line: the speed against the distance along it
    let list = actions(&s.case, "derived_parts/Wake line", State::of(&s)).unwrap();
    let a = list.iter().find(|a| a.label == "Plot along line").expect("Plot along line");
    assert!(a.enabled, "{a:?}");
    execute(&mut s, a.command.as_deref().unwrap(), a.params.clone().unwrap()).unwrap();
    let plane = actions(&s.case, "derived_parts/Mid plane", State::of(&s)).unwrap();
    assert!(plane.iter().any(|a| a.label == "Plot along line" && !a.enabled), "greyed on a plane, with why");
    let d = data(&mut s, "Wake line plot");
    assert_eq!(d["x_axis"], "Distance [m]", "{d}");
    let series = d["series"].as_array().unwrap();
    assert_eq!(series.len(), 1, "{d}");
    assert_eq!((series[0]["name"].as_str(), series[0]["unit"].as_str()), (Some("Velocity"), Some("m/s")), "{d}");
    let (x, y) = (numbers(&series[0]["x"]), numbers(&series[0]["y"]));
    assert!(x.len() >= 30 && x.windows(2).all(|w| w[0] <= w[1]) && x[0] < 0.1 && *x.last().unwrap() > 1.9, "{x:?}");
    // the wake behind the ball: slower in the middle of the line than at its ends
    let mid = y[y.len() / 2];
    assert!(y.iter().all(|v| v.is_finite()) && mid < y[0].max(*y.last().unwrap()), "{y:?}");

    // two fields on the line and on the inlet, against Y
    let r = execute(&mut s, "plot.add", json!({"type": "xy", "name": "Across", "parts": ["Wake line", inlet.clone()], "x": "y", "fields": ["Pressure", {"name": "Velocity", "component": "x"}]})).unwrap().json;
    assert_eq!(r["touched"]["name"], "Across", "{r}");
    let d = data(&mut s, "Across");
    let names: Vec<&str> = d["series"].as_array().unwrap().iter().map(|x| x["name"].as_str().unwrap()).collect();
    assert_eq!(names.len(), 4, "{d}");
    assert_eq!(names[0], "Pressure on Wake line", "{d}");
    assert!(names[3].contains(&inlet), "{names:?}");
    let on_inlet = numbers(&d["series"][3]["x"]);
    assert!(on_inlet.len() > 4 && on_inlet.windows(2).all(|w| w[0] <= w[1]), "{on_inlet:?}");
    // the inlet is the speed of the case along X
    let ux = numbers(&d["series"][3]["y"]);
    assert!(ux.iter().all(|u| (u - 1.5e-3).abs() < 2e-4), "{ux:?}");

    // across the plane, against X, its vertices in order
    execute(&mut s, "plot.add", json!({"type": "xy", "name": "Plane", "parts": ["Mid plane"], "x": "x", "fields": ["Pressure"]})).unwrap();
    let d = data(&mut s, "Plane");
    let x = numbers(&d["series"][0]["x"]);
    assert!(x.len() > 20 && x.windows(2).all(|w| w[0] <= w[1]), "{d}");
    // distance on a surface is along X, and the plot says so
    execute(&mut s, "plot.add", json!({"type": "xy", "name": "Plane by distance", "parts": ["Mid plane"], "fields": ["Pressure"]})).unwrap();
    let d = data(&mut s, "Plane by distance");
    assert!(d["notes"].to_string().contains("plotted against X"), "{d}");

    // the saved steps, a series each: iterations, as the run is steady
    let mut m = execute(&mut s, "object.get", json!({"kind": "monitor", "name": "Wake line plot"})).unwrap().json["object"].clone();
    m["xy"]["steps"] = json!([10, 20]);
    execute(&mut s, "object.set", json!({"kind": "monitor", "name": "Wake line plot", "object": m})).unwrap();
    let d = data(&mut s, "Wake line plot");
    let names: Vec<&str> = d["series"].as_array().unwrap().iter().map(|x| x["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Velocity, iteration 10", "Velocity, iteration 20"], "{d}");
    assert_eq!(d["steps"][1]["step"], 20, "{d}");
    // the last saved step is the flow as it is (to the precision it is saved with)
    let saved = numbers(&d["series"][1]["y"]);
    assert!(saved.len() == y.len() && saved.iter().zip(&y).all(|(a, b)| (a - b).abs() <= 1e-6 * b.abs().max(1e-12)), "{saved:?} vs {y:?}");

    // a picture and a CSV file, as of any plot
    let p = execute(&mut s, "plot.render", json!({"name": "Across", "width": 400, "height": 300})).unwrap();
    assert_eq!(p.json["series"].as_array().unwrap().len(), 4, "{}", p.json);
    assert!(!p.images.is_empty());
    let csv = dir.join("across.csv");
    execute(&mut s, "plot.export", json!({"name": "Across", "path": csv})).unwrap();
    let text = std::fs::read_to_string(&csv).unwrap();
    assert!(text.lines().next().unwrap().contains("Pressure on Wake line [Pa]"), "{text}");
    // and in the HTML report, from the run's fields
    let html = dir.join("report.html");
    execute(&mut s, "report.html", json!({"path": html, "scenes": false})).unwrap();
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("<h3>Across</h3>") && page.contains("Pressure on Wake line"), "the XY plot is in the report");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn xy_plots_follow_renames_and_the_case_check_names_what_they_lack() {
    let (mut s, dir) = ball("renames");
    let region = s.case.setup.regions.0[0].name.clone();
    let inlet = s.case.setup.regions.0[0].boundaries.iter().find(|b| format!("{:?}", b.kind).starts_with("Inlet")).map(|b| b.name.clone()).expect("an inlet");
    let parts = json!(["Wake line", "Nowhere", inlet, format!("{region}/{inlet}")]);
    execute(&mut s, "plot.add", json!({"type": "xy", "name": "Profile", "parts": parts, "fields": [{"name": "Velocity", "component": "x"}]})).unwrap();
    let issues = execute(&mut s, "case.check", json!({})).unwrap().json.to_string();
    assert!(issues.contains("plot.part_unknown") && issues.contains("Nowhere") && !issues.contains(&format!("is on \\\"{inlet}")), "{issues}");
    // a derived part, a boundary and its region renamed: the plot follows
    execute(&mut s, "object.rename", json!({"kind": "derived_part", "name": "Wake line", "new_name": "Wake"})).unwrap();
    execute(&mut s, "setup.rename", json!({"kind": "boundary", "region": region, "name": inlet, "new_name": "Way in"})).unwrap();
    execute(&mut s, "setup.rename", json!({"kind": "region", "name": region, "new_name": "Channel"})).unwrap();
    let m = execute(&mut s, "object.get", json!({"kind": "monitor", "name": "Profile"})).unwrap().json["object"].clone();
    assert_eq!(m["xy"]["parts"], json!(["Wake", "Nowhere", "Way in", "Channel/Way in"]), "{m}");
    assert_eq!(m["xy"]["x"], "distance");
    // a plot of reports cannot take an XY plot's place in its menu
    let list = actions(&s.case, "plots/Profile", State::of(&s)).unwrap();
    let shown = list.iter().find(|a| a.label == "Reports shown").unwrap();
    assert!(!shown.enabled && shown.why_not.as_deref().unwrap().contains("XY plot"), "{shown:?}");
    // a case file keeps it
    let path = dir.join("case.fluidcraft.toml");
    execute(&mut s, "case.save", json!({ "path": path })).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({ "path": path })).unwrap();
    assert_eq!(t.case.monitors.by_name("Profile").unwrap().xy, s.case.monitors.by_name("Profile").unwrap().xy);
    std::fs::remove_dir_all(&dir).ok();
}
