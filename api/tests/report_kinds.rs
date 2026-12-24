// SPDX-License-Identifier: AGPL-3.0-or-later
//! Probes of any field and probe sets, volume reports, pressure and shear forces, centres of
//! pressure, per-surface breakdowns and system reports, through `execute`, in a short
//! finite-volume run.

use fluidcraft_api::{execute, Session};
use serde_json::json;

fn ball_case(dir: &std::path::Path) -> Session {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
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
    s
}

fn add(s: &mut Session, name: &str, mut r: serde_json::Value) {
    r["name"] = json!(name);
    execute(s, "report.add", json!({ "report": r })).unwrap_or_else(|e| panic!("{name}: {e:?}"));
}

fn latest(r: &serde_json::Value, n: &str) -> f64 {
    r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN)
}

#[test]
fn probes_volumes_force_parts_per_surface_and_system_reports_of_a_finite_volume_run() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-report-kinds-{}", std::process::id()));
    let mut s = ball_case(&dir);
    let region = s.case.setup.regions.0[0].name.clone();
    // a probe set of ten points from a file: one report and one column each, past the eight a
    // sample has slots for
    let pts: String = (0..10).map(|k| format!("{}, 0.0, 0.8\n", -1.5 + 0.3 * k as f64)).collect();
    std::fs::write(dir.join("points.csv"), format!("x,y,z\n{pts}")).unwrap();
    let r = execute(&mut s, "report.probe_set", json!({"name": "Rake", "path": dir.join("points.csv"), "field": "Pressure"})).unwrap().json;
    assert_eq!(r["points"], 10, "{r}");
    assert_eq!(s.case.reports.iter().filter(|r| r.name.starts_with("Rake ")).count(), 10);
    // one undo step takes the whole set back, one redo puts it back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.reports.iter().all(|r| !r.name.starts_with("Rake ")));
    execute(&mut s, "case.redo", json!({})).unwrap();
    assert_eq!(s.case.reports.iter().filter(|r| r.name.starts_with("Rake ")).count(), 10);
    // a probe of a derived field, a probe of the old kind, and a probe on a point derived part
    add(&mut s, "Cp ahead", json!({"type": "probe", "at": [-1.0, 0.0, 0.0], "field": "Pressure coefficient"}));
    add(&mut s, "Old speed", json!({"type": "probe", "at": [-1.0, 0.0, 0.0], "quantity": "speed"}));
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Gauge", "shape": {"type": "point", "at": [-1.0, 0.0, 0.0]}}})).unwrap();
    add(&mut s, "Gauge speed", json!({"type": "probe", "at_part": "Gauge", "field": "Velocity"}));
    // a volume report on the whole region, and the same with a box
    add(&mut s, "Fluid volume", json!({"type": "volume", "statistic": "volume", "parts": [region]}));
    add(&mut s, "Fluid mass", json!({"type": "volume", "statistic": "mass", "parts": [region]}));
    add(&mut s, "Mean speed", json!({"type": "volume", "statistic": "volume_average", "field": "Velocity", "parts": [region]}));
    add(&mut s, "Max speed", json!({"type": "volume", "statistic": "maximum", "field": "Velocity", "parts": [region]}));
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Near ball", "shape": {"type": "box", "min": [-1.0, -1.0, -1.0], "max": [1.0, 1.0, 1.0]}}})).unwrap();
    add(&mut s, "Near volume", json!({"type": "volume", "statistic": "volume", "parts": ["Near ball"]}));
    // pressure and shear forces, and the force on each surface
    add(&mut s, "Drag", json!({"type": "force", "direction": [1, 0, 0]}));
    add(&mut s, "Pressure drag", json!({"type": "force", "direction": [1, 0, 0], "part": "pressure"}));
    add(&mut s, "Shear drag", json!({"type": "force", "direction": [1, 0, 0], "part": "shear"}));
    add(&mut s, "Drag by surface", json!({"type": "force", "direction": [1, 0, 0], "surfaces": ["Part/*", "domain/z-"], "per_surface": true}));
    add(&mut s, "Lift centre", json!({"type": "centre_of_pressure", "direction": [0, 0, 1], "plane": {"axis": "z", "value": 0.0}}));
    add(&mut s, "Drag centre", json!({"type": "centre_of_pressure", "direction": [1, 0, 0], "plane": {"axis": "x", "value": 0.0}, "surfaces": ["Part/*"], "part": "pressure"}));
    add(&mut s, "Cells", json!({"type": "system", "quantity": "cell_count"}));
    add(&mut s, "Step time", json!({"type": "system", "quantity": "step_time"}));
    add(&mut s, "Elapsed", json!({"type": "system", "quantity": "elapsed_time"}));
    add(&mut s, "Rate", json!({"type": "system", "quantity": "mlups"}));
    // the case knows what they are taken on
    let unknown: Vec<String> = s.case.issues().into_iter().filter(|i| i.rule == "report.part_unknown").map(|i| i.message).collect();
    assert!(unknown.is_empty(), "{unknown:?}");
    // units
    let unit = |s: &Session, n: &str| s.case.reports.by_name(n).unwrap().unit().into_owned();
    assert_eq!((unit(&s, "Fluid volume"), unit(&s, "Fluid mass"), unit(&s, "Mean speed"), unit(&s, "Cp ahead")), ("m³".into(), "kg".into(), "m/s".into(), String::new()));
    assert_eq!((unit(&s, "Lift centre"), unit(&s, "Step time"), unit(&s, "Cells")), ("m".into(), "s".into(), String::new()));
    // a probe of a field the case does not have is refused, with a hint
    let e = execute(&mut s, "report.add", json!({"report": {"name": "Typo", "type": "probe", "at": [0, 0, 0], "field": "Pressur"}})).unwrap_err();
    assert!(format!("{e:?}").contains("did you mean"), "{e:?}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| latest(&r, n);
    for n in ["Cp ahead", "Old speed", "Gauge speed", "Fluid volume", "Fluid mass", "Mean speed", "Max speed", "Near volume", "Drag", "Pressure drag", "Shear drag", "Lift centre", "Drag centre", "Cells", "Step time", "Elapsed", "Rate"] {
        println!("{n} = {:e}", v(n));
        assert!(v(n).is_finite(), "{n} has no value: {}", r["reports"][n]);
    }
    for k in 1..=10 {
        assert!(v(&format!("Rake {k}")).is_finite(), "Rake {k}");
    }
    // the volume of the region is the mesh's volume, its mass the density times it
    let rho = s.case.tunnel.rho;
    let close = |a: f64, b: f64, rel: f64| (a - b).abs() <= rel * b.abs().max(1e-300);
    assert!(close(v("Fluid mass"), rho * v("Fluid volume"), 1e-6), "{} against {}", v("Fluid mass"), rho * v("Fluid volume"));
    assert!(v("Near volume") > 0.0 && v("Near volume") < v("Fluid volume"));
    assert!(v("Max speed") >= v("Mean speed") && v("Mean speed") > 0.0);
    // the probe on the part reads what a probe at its place reads, and the old probe the speed there
    assert!(close(v("Gauge speed"), v("Old speed"), 0.2), "{} against {}", v("Gauge speed"), v("Old speed"));
    // pressure and shear add up to the force on the part
    assert!(close(v("Pressure drag") + v("Shear drag"), v("Drag"), 1e-6), "{} + {} against {}", v("Pressure drag"), v("Shear drag"), v("Drag"));
    // the system reports: the mesh's cells
    assert!(v("Cells") > 100.0 && v("Step time") > 0.0 && v("Rate") > 0.0);
    // one value for each surface, listed under the report, adding up to its total
    let rows = execute(&mut s, "report.get", json!({})).unwrap().json["table"].as_array().unwrap().clone();
    let names: Vec<String> = rows.iter().map(|r| r["name"].as_str().unwrap().to_string()).collect();
    let at = names.iter().position(|n| n == "Drag by surface").expect("the report");
    let siblings: Vec<&String> = names[at + 1..].iter().take_while(|n| n.starts_with("Drag by surface: ")).collect();
    assert!(siblings.len() >= 2, "{names:?}");
    // a surface that is no wall (the tunnel's floor here) has no force: no value
    let sum: f64 = siblings.iter().map(|n| v(n)).filter(|x| x.is_finite()).sum();
    assert!(close(sum, v("Drag by surface"), 1e-6), "{sum} against {}", v("Drag by surface"));
    // read back from the stored run
    let g = execute(&mut s, "results.get", json!({})).unwrap().json;
    let folder = std::path::PathBuf::from(g["folder"].as_str().unwrap());
    let (_, head, rows) = fluidcraft_case::results::read_reports(&folder).unwrap();
    assert!(head.iter().any(|h| h == "Cells [-]" || h.starts_with("Cells")), "{head:?}");
    assert!(head.len() > 12 + 2 && rows.len() == 20, "{head:?}");
    let run = fluidcraft_api::report::StoredRun::load(&folder).unwrap();
    let last = run.samples.last().unwrap();
    let ctx = run.ctx.unwrap();
    for name in ["Fluid volume", "Pressure drag", "Rake 4", "Cells"] {
        let rep = run.case.reports_with_parameters().by_name(name).cloned().unwrap();
        assert!(close(rep.value(last, &ctx), v(name), 1e-6), "{name}: stored {} live {}", rep.value(last, &ctx), v(name));
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn old_probes_and_the_new_kinds_survive_a_case_file() {
    let mut s = Session::default();
    add(&mut s, "Old", json!({"type": "probe", "at": [1, 0, 0.3], "quantity": "pressure"}));
    add(&mut s, "New", json!({"type": "probe", "at": [1, 0, 0.3], "field": "Turbulent kinetic energy"}));
    add(&mut s, "Shear", json!({"type": "force", "direction": [1, 0, 0], "part": "shear", "per_surface": true}));
    add(&mut s, "Centre", json!({"type": "centre_of_pressure", "direction": [0, 0, 1], "plane": {"axis": "y", "value": 0.2}}));
    let toml = s.case.to_toml().unwrap();
    let back = fluidcraft::case::Case::from_toml(&toml).unwrap();
    assert_eq!(back.reports, s.case.reports, "{toml}");
    // a file from before has a probe with a quantity only
    let old = toml.replace("field = \"Turbulent kinetic energy\"", "quantity = \"speed\"");
    assert!(fluidcraft::case::Case::from_toml(&old).is_ok());
    // the lattice says what it cannot give
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    println!("{check}");
}

#[test]
fn a_value_for_each_surface_on_the_lattice_solver_says_so_and_offers_the_finite_volume_solver() {
    // the lattice solver gives the total force on the surfaces you tick, not a value for each:
    // the case check says that in words about the report and offers the switch as one fix
    let mut s = Session::default();
    add(&mut s, "Drag by part", json!({"type": "force", "direction": [1, 0, 0], "per_surface": true}));
    let issues = |s: &mut Session| execute(s, "case.check", json!({})).unwrap().json["issues"].as_array().unwrap().clone();
    let found = issues(&mut s);
    let issue = found.iter().find(|i| i["rule"] == "report.needs_finite_volume").unwrap_or_else(|| panic!("{found:?}"));
    let message = issue["message"].as_str().unwrap();
    assert!(message.contains("\"Drag by part\"") && message.contains("a value for each surface"), "{message}");
    assert!(issue["hint"].as_str().unwrap().contains("one report for each part"), "{issue}");
    assert_eq!(issue["fix"]["command"], "solver.set", "{issue}");
    // one click on the fix: the solver is the finite-volume one and the warning is gone
    execute(&mut s, "solver.set", issue["fix"]["params"].clone()).unwrap();
    assert!(matches!(s.case.solver.method, fluidcraft::case::SolverMethod::FvRans { .. }), "{:?}", s.case.solver.method);
    assert!(issues(&mut s).iter().all(|i| i["rule"] != "report.needs_finite_volume"));
    // a plain force report on the lattice solver has nothing to say
    let mut t = Session::default();
    add(&mut t, "Drag", json!({"type": "force", "direction": [1, 0, 0]}));
    assert!(issues(&mut t).iter().all(|i| i["rule"] != "report.needs_finite_volume"));
}

#[test]
fn histograms_of_cells_and_of_faces_read_the_run_and_old_files_without_them_open() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-histograms-{}", std::process::id()));
    let mut s = ball_case(&dir);
    let region = s.case.setup.regions.0[0].name.clone();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    // the volume of the cells by their size: the bins hold the region's volume
    execute(&mut s, "plot.add", json!({"type": "histogram", "name": "Sizes", "field": "Cell size", "parts": [region], "bins": 8, "weighting": "volume"})).unwrap();
    let d = execute(&mut s, "plot.data", json!({"name": "Sizes"})).unwrap().json;
    let w: Vec<f64> = d["bins"]["weights"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert_eq!((w.len(), d["bins"]["edges"].as_array().unwrap().len()), (8, 9), "{d}");
    let volume = {
        let r = execute(&mut s, "plot.add", json!({"type": "histogram", "name": "Counts", "field": "Cell volume", "parts": [region], "bins": 4, "weighting": "volume", "cumulative": true})).unwrap();
        let _ = r;
        let c = execute(&mut s, "plot.data", json!({"name": "Counts"})).unwrap().json;
        c["bins"]["weights"].as_array().unwrap().last().unwrap().clone()
    };
    let total: f64 = w.iter().sum();
    assert!((total - volume.as_f64().unwrap()).abs() < 1e-9 * total, "{total} against {volume}");
    assert!(total > 100.0, "{total}");
    // counts of the faces of the part's surface by area: the part's area
    execute(&mut s, "plot.add", json!({"type": "histogram", "name": "Face pressure", "field": "Pressure", "parts": ["Part/*"], "bins": 10, "weighting": "area"})).unwrap();
    let d = execute(&mut s, "plot.data", json!({"name": "Face pressure"})).unwrap().json;
    let area: f64 = d["bins"]["weights"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).sum();
    assert!((area - 4.0 * std::f64::consts::PI * 0.25).abs() < 0.15 * area, "{area}");
    // area on cells and volume on faces are refused, saying what to pick
    execute(&mut s, "plot.add", json!({"type": "histogram", "name": "Wrong", "field": "Pressure", "parts": [region], "weighting": "area"})).unwrap();
    let e = execute(&mut s, "plot.data", json!({"name": "Wrong"})).unwrap_err();
    assert!(format!("{e:?}").contains("boundaries and surfaces"), "{e:?}");
    // it draws as steps and keeps its settings through a case file; one undo takes the plot back
    let p = execute(&mut s, "plot.render", json!({"name": "Sizes", "width": 400, "height": 300})).unwrap();
    assert_eq!(p.images.len(), 1);
    let n = s.case.monitors.len();
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.monitors.len(), n - 1);
    let text = fluidcraft::case::Case::default().to_toml().unwrap();
    assert!(!text.contains("histogram"), "a case without histograms writes none");
    let again = fluidcraft::case::Case::from_toml(&s.case.to_toml().unwrap()).unwrap();
    assert_eq!(again.monitors.by_name("Sizes").and_then(|m| m.histogram.clone()), s.case.monitors.by_name("Sizes").and_then(|m| m.histogram.clone()));
}

/// A volume report on the case's region, or on a solid that conducts heat, is one the case knows: no
/// warning, both to pick, their new names followed, and both found in the solution, the solid with a
/// density of its own.
#[test]
fn a_volume_report_knows_the_cases_regions_and_solids() {
    use fluidcraft_case::field::CellType;
    use fluidcraft_post::{Field, FieldKind, FieldSet, Zone, ZoneMesh};
    let mut s = Session::default();
    let ok = |s: &mut Session, id: &str, p: serde_json::Value| execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}"));
    ok(&mut s, "parts.add", json!({"name": "Chip", "source": {"type": "box", "size": [0.02, 0.02, 0.003]}}));
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
    let physics = s.case.setup.physics.get(0).unwrap().name.clone();
    ok(&mut s, "energy.set", json!({"physics": physics, "energy": {"initial_temperature": 293.15}}));
    ok(&mut s, "solid.add", json!({"solid": {"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper"}}));
    ok(
        &mut s,
        "solid.add",
        json!({"solid": {"name": "Lid", "shape": {"type": "thin_wall", "surfaces": ["Chip/z+"], "thickness": 0.001, "outside": {"type": "adiabatic"}}, "material": "Steel"}}),
    );
    add(&mut s, "Chip temperature", json!({"type": "volume", "statistic": "maximum", "field": "Temperature", "parts": ["Chip"]}));
    add(&mut s, "Chip mass", json!({"type": "volume", "statistic": "mass", "parts": ["Chip"]}));
    add(&mut s, "Mean speed", json!({"type": "volume", "statistic": "volume_average", "field": "Velocity", "parts": ["Tunnel"]}));
    ok(&mut s, "plot.add", json!({"type": "histogram", "name": "Speeds", "field": "Velocity", "parts": ["Tunnel"], "bins": 4}));
    let unknown =
        |s: &Session| s.case.issues().into_iter().filter(|i| i.rule == "report.part_unknown").map(|i| format!("{} {}", i.message, i.hint.unwrap_or_default())).collect::<Vec<_>>();
    assert!(unknown(&s).is_empty(), "{:?}", unknown(&s));
    // to pick from: a thin wall has no cells
    assert_eq!(s.case.volume_part_choices(), ["Tunnel", "Chip"]);
    // a name nothing has is told, with those there are
    add(&mut s, "Typo", json!({"type": "volume", "statistic": "volume", "parts": ["Chp"]}));
    assert!(matches!(&unknown(&s)[..], [one] if one.contains("\"Chp\"") && one.contains("Tunnel, Chip")), "{:?}", unknown(&s));
    ok(&mut s, "object.delete", json!({"kind": "report", "name": "Typo"}));

    ok(&mut s, "setup.rename", json!({"kind": "solid", "name": "Chip", "new_name": "CPU"}));
    ok(&mut s, "setup.rename", json!({"kind": "region", "name": "Tunnel", "new_name": "Duct"}));
    let on = |s: &Session, r: &str| s.case.reports.by_name(r).unwrap().parts().join(", ");
    assert_eq!((on(&s, "Chip temperature"), on(&s, "Chip mass"), on(&s, "Mean speed")), ("CPU".into(), "CPU".into(), "Duct".into()));
    assert_eq!(s.case.monitors.by_name("Speeds").unwrap().histogram.as_ref().unwrap().parts, ["Duct"]);
    assert!(unknown(&s).is_empty(), "{:?}", unknown(&s));

    // eight cells of 1 cm in each zone, as the solver gives them; the free-surface solver has a name
    // of its own for the region
    let zone = |name: &str, field: Field| Zone {
        name: name.into(),
        mesh: ZoneMesh::Lattice { dims: [2, 2, 2], origin: [0.0; 3], spacing: 0.01 },
        transform: Default::default(),
        mask: std::sync::Arc::new(vec![CellType::Active; 8]),
        fields: vec![field],
    };
    for fluid in ["Duct", "Fluid"] {
        let speed = Field::new("Velocity", "m/s", FieldKind::Vector, [3.0, 4.0, 0.0].repeat(8));
        let warm = Field::new("Temperature", "K", FieldKind::Scalar, (0..8).map(|k| 320.0 + k as f64).collect());
        let set = FieldSet { zones: vec![zone(fluid, speed), zone("CPU", warm)], ..Default::default() };
        let (values, notes) = fluidcraft_api::surface_reports::compute(&s.case, &set);
        let v = |n: &str| values.iter().find(|v| v.0 == n).unwrap_or_else(|| panic!("no {n}: {values:?}")).1;
        assert!(notes.is_empty(), "{fluid}: {notes:?}");
        assert!(v("Chip temperature") == 327.0 && (v("Mean speed") - 5.0).abs() < 1e-12, "{fluid}: {values:?}");
        // copper, 8 cm³
        assert!((v("Chip mass") - 8933.0 * 8e-6).abs() < 1e-9, "{fluid}: {}", v("Chip mass"));
    }
}
