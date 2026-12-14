// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface statistic and pressure drop reports: a finite-volume run computes them at every
//! sample on boundaries and derived parts (the inlet's mass flow is −ρ U A, what comes in goes
//! out, the inlet's area-averaged velocity is the inlet speed), they go into reports.csv as named
//! columns and read back from a stored run, the lattice says it cannot give them, and renames
//! carry them along.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn ball_case(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    // Re = U d / ν = 100 in air: a laminar steady run that stays bounded on this coarse mesh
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
    s
}

fn add(s: &mut Session, name: &str, mut r: serde_json::Value) {
    r["name"] = json!(name);
    execute(s, "report.add", json!({ "report": r })).unwrap_or_else(|e| panic!("{name}: {e:?}"));
}

#[test]
fn surface_statistics_follow_the_flow_through_boundaries_and_planes() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-surface-stats-{}", std::process::id()));
    let mut s = ball_case(&dir);
    let region = s.case.setup.regions.0[0].name.clone();
    let boundaries: Vec<(String, String)> = s.case.setup.regions.0[0].boundaries.iter().map(|b| (b.name.clone(), format!("{:?}", b.kind))).collect();
    let inlet = boundaries.iter().find(|b| b.1.starts_with("Inlet")).map(|b| b.0.clone()).expect("an inlet");
    let outlet = boundaries.iter().find(|b| b.1.starts_with("Outlet")).map(|b| b.0.clone()).expect("an outlet");
    // a plane across the flow behind the ball, its normal along +X
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Wake plane", "shape": {"type": "plane", "origin": [1.0, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]}}})).unwrap();
    add(&mut s, "Inlet mass flow", json!({"type": "surface", "statistic": "mass_flow", "parts": [inlet]}));
    add(&mut s, "Outlet mass flow", json!({"type": "surface", "statistic": "mass_flow", "parts": [format!("{region}/{outlet}")]}));
    add(&mut s, "Inlet area", json!({"type": "surface", "statistic": "area", "parts": [inlet]}));
    add(&mut s, "Inlet speed", json!({"type": "surface", "statistic": "area_average", "field": {"name": "Velocity", "component": "x"}, "parts": [inlet]}));
    add(&mut s, "Inlet volume flow", json!({"type": "surface", "statistic": "volume_flow", "parts": [inlet], "display_unit": "L/min"}));
    add(&mut s, "Inlet pressure", json!({"type": "surface", "statistic": "area_average", "field": "Pressure", "parts": [inlet]}));
    add(&mut s, "Outlet pressure", json!({"type": "surface", "statistic": "area_average", "parts": [outlet]}));
    add(&mut s, "Inlet total pressure", json!({"type": "surface", "statistic": "mass_flow_average", "field": "Total pressure", "parts": [inlet]}));
    add(&mut s, "Outlet total pressure", json!({"type": "surface", "statistic": "mass_flow_average", "field": "Total pressure", "parts": [outlet]}));
    add(&mut s, "Ball pressure", json!({"type": "surface", "statistic": "maximum", "parts": ["Part/*"]}));
    add(&mut s, "Ball uniformity", json!({"type": "surface", "statistic": "uniformity_index", "field": "Velocity", "parts": [inlet]}));
    add(&mut s, "Wake flow", json!({"type": "surface", "statistic": "mass_flow", "parts": ["Wake plane"]}));
    add(&mut s, "Wake speed", json!({"type": "surface", "statistic": "area_average", "field": "Velocity", "parts": ["Wake plane"]}));
    add(&mut s, "Pressure drop", json!({"type": "pressure_drop"}));
    add(&mut s, "Static drop by area", json!({"type": "pressure_drop", "pressure": "static", "weighting": "area", "from": [inlet], "to": [outlet]}));
    add(&mut s, "Nowhere", json!({"type": "surface", "statistic": "area", "parts": ["Nowhere"]}));
    // a field the case does not have is refused when the report is added
    let e = execute(&mut s, "report.add", json!({"report": {"name": "Typo", "type": "surface", "statistic": "area_average", "field": "Pressur", "parts": [inlet]}})).unwrap_err();
    assert!(format!("{e:?}").contains("did you mean \\\"Pressure\\\""), "{e:?}");
    // the units follow the statistic and the field
    let unit = |n: &str| s.case.reports.by_name(n).unwrap().unit().into_owned();
    assert_eq!((unit("Inlet mass flow"), unit("Inlet area"), unit("Inlet speed"), unit("Inlet volume flow")), ("kg/s".into(), "m²".into(), "m/s".into(), "m³/s".into()));
    assert_eq!((unit("Inlet total pressure"), unit("Pressure drop"), unit("Ball uniformity")), ("Pa".into(), "Pa".into(), String::new()));
    // a part the case does not have is said before the run
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    assert!(check.to_string().contains("no boundary, derived part or mesh surface called \\\"Nowhere\\\""), "{check}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(st["notes"].to_string().contains("\\\"Nowhere\\\" has no value: no boundary, derived part or mesh surface is called \\\"Nowhere\\\""), "{st}");

    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN);
    for n in [
        "Inlet mass flow",
        "Outlet mass flow",
        "Inlet area",
        "Inlet speed",
        "Inlet volume flow",
        "Inlet pressure",
        "Outlet pressure",
        "Inlet total pressure",
        "Outlet total pressure",
        "Ball pressure",
        "Wake flow",
        "Wake speed",
        "Pressure drop",
        "Static drop by area",
    ] {
        println!("{n} = {:e} {}", v(n), r["reports"][n]["unit"]);
    }
    let rho = s.case.tunnel.rho;
    let u = 1.5e-3;
    let close = |a: f64, b: f64, rel: f64| (a - b).abs() <= rel * b.abs().max(1e-300);
    // the inlet's velocity is the inlet speed on every face, so its mass flow is −ρ U A
    assert!(close(v("Inlet speed"), u, 1e-9), "inlet speed {}", v("Inlet speed"));
    assert!(v("Inlet area") > 0.0);
    assert!(close(v("Inlet mass flow"), -rho * u * v("Inlet area"), 1e-6), "inlet mass flow {} against {}", v("Inlet mass flow"), -rho * u * v("Inlet area"));
    // in L/min, kept in SI: −U A
    let vol = r["reports"]["Inlet volume flow"].clone();
    assert_eq!(vol["unit"], "L/min", "{vol}");
    assert!(close(vol["latest"].as_f64().unwrap(), -u * v("Inlet area") * 60_000.0, 1e-6), "{vol}");
    // what comes in goes out, through the outlet and through a plane on the way
    assert!(close(v("Outlet mass flow"), -v("Inlet mass flow"), 0.02), "outlet {} inlet {}", v("Outlet mass flow"), v("Inlet mass flow"));
    assert!(close(v("Wake flow"), -v("Inlet mass flow"), 0.1), "wake plane {} inlet {}", v("Wake flow"), v("Inlet mass flow"));
    assert!(v("Wake speed") > 0.0);
    // a uniform inlet is uniform
    assert!(close(v("Ball uniformity"), 1.0, 1e-9), "{}", v("Ball uniformity"));
    // the drops are the differences of the averages they are made of
    assert!(close(v("Pressure drop"), v("Inlet total pressure") - v("Outlet total pressure"), 1e-9), "{} against {} − {}", v("Pressure drop"), v("Inlet total pressure"), v("Outlet total pressure"));
    assert!(close(v("Static drop by area"), v("Inlet pressure") - v("Outlet pressure"), 1e-9), "{}", v("Static drop by area"));
    assert!(v("Pressure drop") > 0.0, "the flow loses total pressure past the ball: {}", v("Pressure drop"));
    assert!(v("Ball pressure").is_finite());
    assert!(v("Nowhere").is_nan());

    // stored: reports.csv, a column per report, read back with the run
    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    let folder = std::path::PathBuf::from(g["folder"].as_str().unwrap());
    let (defs, head, rows) = fluidcraft_case::results::read_reports(&folder).unwrap();
    assert!(head.iter().any(|h| h == "Inlet mass flow [kg/s]") && head.iter().any(|h| h == "Pressure drop [Pa]"), "{head:?}");
    assert_eq!(defs.len() + 2, head.len());
    assert_eq!(rows.len(), 20);
    let run = fluidcraft_api::report::StoredRun::load(&folder).unwrap();
    let last = run.samples.last().unwrap();
    let ctx = run.ctx.unwrap();
    for name in ["Inlet mass flow", "Pressure drop", "Wake flow", "Inlet speed"] {
        let rep = run.case.reports.by_name(name).unwrap();
        let stored = rep.value(last, &ctx);
        assert!(close(stored, v(name), 1e-6), "{name}: stored {stored} live {}", v(name));
    }

    // renames carry the reports along: a derived part, a boundary
    execute(&mut s, "object.rename", json!({"kind": "derived_part", "name": "Wake plane", "new_name": "Behind"})).unwrap();
    assert!(matches!(&s.case.reports.by_name("Wake flow").unwrap().kind, fluidcraft::case::ReportKind::Surface { parts, .. } if parts == &["Behind"]));
    execute(&mut s, "setup.rename", json!({"kind": "boundary", "region": region, "name": inlet, "new_name": "Way in"})).unwrap();
    assert!(matches!(&s.case.reports.by_name("Inlet area").unwrap().kind, fluidcraft::case::ReportKind::Surface { parts, .. } if parts == &["Way in"]));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_lattice_says_surface_statistics_need_the_finite_volume_solver() {
    let mut s = Session::default();
    add(&mut s, "Inlet mass flow", json!({"type": "surface", "statistic": "mass_flow", "parts": ["Inlet"]}));
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(check.to_string().contains("it needs the finite-volume solver"), "{check}");
    // the case file keeps it, and reads it back
    let toml = s.case.to_toml().unwrap();
    assert!(toml.contains("type = \"surface\"") && toml.contains("statistic = \"mass_flow\""), "{toml}");
    let back = fluidcraft::case::Case::from_toml(&toml).unwrap();
    assert_eq!(back.reports.by_name("Inlet mass flow"), s.case.reports.by_name("Inlet mass flow"));
}
