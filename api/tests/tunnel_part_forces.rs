// SPDX-License-Identifier: AGPL-3.0-or-later
//! Forces per part of a wind tunnel made of parts: the setup has a part for each, with its
//! named surfaces in the parts' wall; with the finite-volume solver each surface is a patch of
//! the mesh, so reports on one part or on some surfaces add up to the force on all of them.
//! Renaming and deleting a part takes the setup and the reports along. A tunnel's one STL part
//! keeps the name you gave it in the setup. A part's file written again shows its new surfaces
//! at the next command, and a boundary of your own leaves the parts to the parts commands. A
//! value you locked stays locked, although the setup follows the parts at every command.

use fluidcraft_api::{execute, Session};
use serde_json::json;

#[test]
fn reports_on_each_part_add_up_to_the_whole_tunnel() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-tunnel-part-forces-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let mut s = Session::default();
    // two balls, one behind the other
    execute(&mut s, "parts.add", json!({"name": "Front", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Back", "source": {"type": "sphere", "radius": 0.5}, "placement": {"translate": [1.5, 0.0, 0.0]}})).unwrap();
    let names = |s: &Session| s.case.setup.parts.iter().map(|p| p.name.clone()).collect::<Vec<_>>();
    let wall = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces.clone();
    assert_eq!(names(&s), ["Front", "Back"]);
    assert_eq!(wall(&s), ["Front/Surface", "Back/Surface"]);

    // Re = U d / ν = 100 in air: a laminar steady run that stays bounded on this coarse mesh
    execute(&mut s, "case.set", json!({"speed": 1.5e-3, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    let name = s.case.solver.mesh.clone();
    let mut coarse = false;
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { base_size, prism_layers, .. } } = &mut m.kind {
            *base_size = 0.5;
            *prism_layers = 1;
            coarse = true;
        }
    }
    assert!(coarse, "the solver's mesh is the automated mesh");
    // the mesh has a patch for each part's surface
    let plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    let patches: Vec<String> = plan.parts.iter().map(|(n, _)| n.clone()).collect();
    assert_eq!(patches, ["Front/Surface", "Back/Surface"]);

    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Twenty", "type": "steps", "steps": 20}})).unwrap();
    for (name, surfaces) in [("Drag", json!([])), ("Front drag", json!(["Front/*"])), ("Back drag", json!(["Back/Surface"])), ("Both balls", json!(["*/Surface"]))] {
        execute(&mut s, "report.add", json!({"report": {"name": name, "type": "force", "direction": [1, 0, 0], "surfaces": surfaces}})).unwrap();
    }
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert_eq!(check["can_run"], true, "{check}");
    assert!(!check.to_string().contains("report.surface_unknown"), "every report names surfaces the parts have: {check}");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    assert!(!st["notes"].to_string().contains("no wall surface matches"), "{st}");

    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN);
    println!("drag {:.4e} N: front ball {:.4e} N, back ball {:.4e} N", v("Drag"), v("Front drag"), v("Back drag"));
    assert!(v("Drag").is_finite() && v("Drag") > 0.0, "the run stayed bounded: drag {}", v("Drag"));
    let tol = 1e-9 * v("Drag").abs();
    let share = v("Front drag").abs() + v("Back drag").abs();
    assert!(v("Front drag").abs() > 1e-3 * share && v("Back drag").abs() > 1e-3 * share, "each ball has its own force: front {} back {}", v("Front drag"), v("Back drag"));
    assert!((v("Front drag") + v("Back drag") - v("Drag")).abs() < tol, "the parts add up: {} + {} against {}", v("Front drag"), v("Back drag"), v("Drag"));
    assert!((v("Both balls") - v("Drag")).abs() < tol, "{} against {}", v("Both balls"), v("Drag"));

    // a renamed part takes its setup part, its wall surfaces and its reports along
    execute(&mut s, "parts.rename", json!({"name": "Front", "new_name": "Lead"})).unwrap();
    assert_eq!(names(&s), ["Lead", "Back"]);
    assert_eq!(wall(&s), ["Lead/Surface", "Back/Surface"]);
    assert_eq!(s.case.reports.by_name("Front drag").unwrap().surfaces, ["Lead/*"]);
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(!check.to_string().contains("report.surface_unknown"), "{check}");

    // a deleted part goes from the setup, and the report still on it is named
    let out = execute(&mut s, "parts.delete", json!({"name": "Back"})).unwrap().json;
    assert!(out["warning"].to_string().contains("Back drag"), "{out}");
    assert_eq!(names(&s), ["Lead"]);
    assert_eq!(wall(&s), ["Lead/Surface"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The force on "the whole part" is the force on the part: a no-slip floor of the tunnel (a road
/// that moves with the wind is one too) is not in it, nor in the rows that break it down, and
/// pressure and shear still add up to it. A report on the floor by name gives its friction.
#[test]
fn the_whole_part_leaves_out_the_tunnels_own_no_slip_floor() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-whole-part-floor-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    let mut s = Session::default();
    execute(&mut s, "parts.add", json!({"name": "Front", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Back", "source": {"type": "sphere", "radius": 0.5}, "placement": {"translate": [1.5, 0.0, 0.0]}})).unwrap();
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
    // the tunnel's −Z face on its own, a wall with no slip
    let region = s.case.setup.regions.0[0].name.clone();
    execute(&mut s, "boundary.split", json!({"region": region, "name": "Tunnel sides"})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": region, "name": "Tunnel sides \u{2212}Z", "kind": {"type": "wall", "slip": false}})).unwrap();

    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Twenty", "type": "steps", "steps": 20}})).unwrap();
    for (name, extra) in [
        ("Drag", json!({})),
        ("Pressure drag", json!({"part": "pressure"})),
        ("Shear drag", json!({"part": "shear"})),
        ("Both balls", json!({"surfaces": ["*/Surface"]})),
        ("Floor", json!({"surfaces": ["domain/z-"]})),
        ("Drag by surface", json!({"per_surface": true})),
        ("Lift", json!({"direction": [0, 0, 1]})),
    ] {
        let mut r = json!({"name": name, "type": "force", "direction": [1, 0, 0]});
        r.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
        execute(&mut s, "report.add", json!({ "report": r })).unwrap();
    }
    // the rows of "the whole part" are the part's surfaces
    s.case.sync_setup();
    let rows = s.case.breakdown_surfaces(s.case.reports.by_name("Drag by surface").unwrap());
    assert_eq!(rows, ["Front/Surface", "Back/Surface"], "the tunnel's floor is not a surface of the part");

    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let r = execute(&mut s, "report.get", json!({})).unwrap().json;
    let v = |n: &str| r["reports"][n]["latest"].as_f64().unwrap_or(f64::NAN);
    println!("drag {:.4e} N, both balls {:.4e} N, floor {:.4e} N", v("Drag"), v("Both balls"), v("Floor"));
    assert!(v("Drag").is_finite() && v("Drag") > 0.0, "the run stayed bounded: drag {}", v("Drag"));
    assert!(v("Floor").abs() > 1e-3 * v("Drag").abs(), "the floor has friction of its own: {} against the drag {}", v("Floor"), v("Drag"));
    assert!((v("Drag") - v("Both balls")).abs() < 1e-9 * v("Drag").abs(), "the whole part is the balls, not the floor: {} against {}", v("Drag"), v("Both balls"));
    assert!((v("Pressure drag") + v("Shear drag") - v("Drag")).abs() < 1e-6 * v("Drag").abs(), "{} + {} against {}", v("Pressure drag"), v("Shear drag"), v("Drag"));
    let table = execute(&mut s, "report.get", json!({})).unwrap().json["table"].as_array().unwrap().clone();
    let names: Vec<&str> = table.iter().map(|r| r["name"].as_str().unwrap()).collect();
    assert!(!names.iter().any(|n| n.starts_with("Drag by surface: domain/")), "{names:?}");

    // the report after the one split by surface has its own values wherever they are read, not
    // those of a surface: the history, the file of forces, what a study compares and the page
    let (lift, front) = (v("Lift"), v("Drag by surface: Front/Surface"));
    assert!((lift - front).abs() > 1e-3 * front.abs(), "the two can be told apart: {lift} and {front}");
    let last = |columns: Vec<String>, row: Vec<f64>| {
        let at = |n: &str| row[columns.iter().position(|c| c == n).unwrap_or_else(|| panic!("no column {n}: {columns:?}"))];
        [at("Lift [N]"), at("Drag by surface: Front/Surface [N]")]
    };
    let close =
        |a: [f64; 2], what: &str| assert!((a[0] - lift).abs() <= 1e-6 * lift.abs() && (a[1] - front).abs() <= 1e-6 * front.abs(), "{what}: {a:?} against {lift} and {front}");
    let h = execute(&mut s, "report.history", json!({})).unwrap().json;
    let row = h["rows"].as_array().unwrap().last().unwrap().as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    close(last(h["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap().to_string()).collect(), row), "report.history");
    execute(&mut s, "export.forces", json!({"path": dir.join("forces.csv")})).unwrap();
    let csv = std::fs::read_to_string(dir.join("forces.csv")).unwrap();
    let row = csv.lines().last().unwrap().split(',').map(|v| v.parse().unwrap()).collect();
    close(last(csv.lines().next().unwrap().split(',').map(String::from).collect(), row), "export.forces");
    let folder = execute(&mut s, "results.get", json!({})).unwrap().json["folder"].as_str().unwrap().to_string();
    let stored = fluidcraft_api::report::StoredRun::load(std::path::Path::new(&folder)).unwrap();
    let means = stored.goal_means();
    let row = |n: &str| table.iter().find(|r| r["name"] == n).unwrap()["mean"].as_f64().unwrap();
    assert!((means["Lift"] - row("Lift")).abs() <= 1e-6 * row("Lift").abs(), "a study: {means:?} against {}", row("Lift"));
    execute(&mut s, "report.html", json!({"path": dir.join("report.html"), "scenes": false})).unwrap();
    let html = std::fs::read_to_string(dir.join("report.html")).unwrap();
    let cell = html.split("<tr><td>Lift<").nth(1).expect("a row for the lift").split("</tr>").next().unwrap();
    assert!(cell.contains(&format!("<b>{} N</b>", fluidcraft_api::report_table::number(lift))), "{cell}");
    assert!(html.contains("<td class=\"under\">Drag by surface: Front/Surface"), "{html}");
    // the page knows how many cells the run had, and that it counted iterations
    let cells: usize = stored.manifest.summary.split("; ").find_map(|x| x.strip_suffix(" cells")).expect("the run says its cells").parse().unwrap();
    assert!(html.contains(&format!("<th>Cells</th><td>{}</td>", fluidcraft_report::html::count(cells))) && html.contains("<th>Iterations</th><td>20</td>"), "{html}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A wind tunnel's one STL part that you renamed keeps its name when a setting changes, and the
/// automated mesh names its patch after it. A part added then keeps the STL part under that
/// name. In a tunnel made of parts the setup's parts are the tunnel's: they are renamed, added
/// and deleted with the parts commands.
#[test]
fn a_renamed_stl_part_keeps_its_name() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-renamed-stl-part-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();

    let mut s = Session::default();
    let names = |s: &Session| s.case.setup.parts.iter().map(|p| p.name.clone()).collect::<Vec<_>>();
    let wall = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces.clone();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "setup.rename", json!({"kind": "part", "name": "Part", "new_name": "Hull"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 2.0})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Hull drag", "type": "force", "direction": [1, 0, 0], "surfaces": ["Hull/surface"]}})).unwrap();
    assert_eq!(names(&s), ["Hull"]);
    assert_eq!(wall(&s), ["Hull/surface"]);
    let plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    assert_eq!(plan.parts.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>(), ["Hull/surface"]);

    // a part added keeps the STL part, under the name you gave it
    let out = execute(&mut s, "parts.add", json!({"name": "Sting", "source": {"type": "cylinder", "radius": 0.05, "length": 1.0, "axis": "x"}, "placement": {"translate": [1.0, 0.0, 0.0]}})).unwrap().json;
    assert!(out["note"].to_string().contains("Hull"), "{out}");
    // its surface is named as the part names it, and the report on it follows
    assert!(out["note"].to_string().contains("Hull/Surface"), "{out}");
    assert_eq!(s.case.reports.by_name("Hull drag").unwrap().surfaces, ["Hull/Surface"]);
    assert_eq!(names(&s), ["Hull", "Sting"]);
    assert_eq!(wall(&s), ["Hull/Surface", "Sting/Side", "Sting/Bottom", "Sting/Top"]);
    let plan = fluidcraft_api::fv::automated_plan(&s.case).unwrap();
    assert_eq!(plan.parts.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>(), ["Hull/Surface", "Sting/Side", "Sting/Bottom", "Sting/Top"]);

    // the setup's parts are the tunnel's now: a rename takes the tunnel's part along, and parts
    // are added and deleted with parts.*
    execute(&mut s, "setup.rename", json!({"kind": "part", "name": "Sting", "new_name": "Support"})).unwrap();
    assert!(s.case.tunnel.parts.iter().any(|p| p.name == "Support"));
    assert_eq!(wall(&s), ["Hull/Surface", "Support/Side", "Support/Bottom", "Support/Top"]);
    for (id, params) in [
        ("part.add", json!({"part": {"name": "Fin", "file": "fin.stl", "scale": 1.0, "surfaces": ["surface"]}})),
        ("setup.delete", json!({"kind": "part", "name": "Support"})),
    ] {
        let e = execute(&mut s, id, params).unwrap_err();
        assert!(e.message.contains("parts."), "{id}: {}", e.message);
    }
    assert_eq!(names(&s), ["Hull", "Support"]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A part's file written again with other pieces (an STL exported anew) shows its new surfaces
/// at the next command, without opening the case again: the wall takes them, and a boundary can
/// take one at once.
#[test]
fn a_part_file_written_again_shows_its_new_surfaces_at_the_next_command() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-part-file-again-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("wing.stl");
    // an ASCII STL with a solid (one triangle) for each name
    let write = |names: &[&str]| {
        let text: String = names
            .iter()
            .enumerate()
            .map(|(i, n)| format!("solid {n}\nfacet normal 0 0 1\nouter loop\nvertex {i} 0 0\nvertex {} 0 0\nvertex {i} 1 0\nendloop\nendfacet\nendsolid {n}\n", i + 1))
            .collect();
        std::fs::write(&file, text).unwrap();
    };
    write(&["Main", "Flap"]);
    let mut s = Session::default();
    execute(&mut s, "parts.add", json!({"name": "Wing", "source": {"type": "discrete", "file": file, "unit": "m"}})).unwrap();
    let wall = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces.clone();
    assert_eq!(wall(&s), ["Wing/Main", "Wing/Flap"]);

    write(&["Main", "Slat", "Tab"]);
    let got = execute(&mut s, "setup.get", json!({})).unwrap().json;
    assert!(got.to_string().contains("Slat"), "{got}");
    assert_eq!(wall(&s), ["Wing/Main", "Wing/Slat", "Wing/Tab"]);
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Part surface", "surfaces": ["Wing/Main", "Wing/Tab"]})).unwrap();
    execute(&mut s, "boundary.add", json!({"region": "Tunnel", "boundary": {"name": "Slat wall", "surfaces": ["Wing/Slat"], "type": "wall", "slip": true}})).unwrap();
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(!check.to_string().contains("surface_missing") && !check.to_string().contains("surface_twice"), "{check}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A value you locked (`value.set`) in an object the template made stays: the setup follows the
/// parts at every command, and when a part comes, but makes nothing else again; a new speed or
/// fluid makes the template's objects again, with what you locked in them.
#[test]
fn a_value_you_locked_stays_in_a_tunnel_made_of_parts() {
    let mut s = Session::default();
    execute(&mut s, "parts.add", json!({"name": "Front", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Back", "source": {"type": "sphere", "radius": 0.5}, "placement": {"translate": [1.5, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "value.set", json!({"node": "regions/Tunnel/Inlet/turbulence", "field": "intensity", "value": 0.005})).unwrap();
    execute(&mut s, "value.set", json!({"node": "physics/Fluid", "field": "time_step", "value": "0.5 ms"})).unwrap();
    let locked = |s: &Session| {
        let inlet = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap().intensity;
        let step = s.case.setup.physics.get(0).unwrap().time_step.clone();
        inlet.locked && (inlet.value - 0.005).abs() < 1e-12 && step.locked && (step.value - 5e-4).abs() < 1e-15
    };
    assert!(locked(&s));
    let before = s.case.clone();
    execute(&mut s, "setup.get", json!({})).unwrap();
    execute(&mut s, "value.explain", json!({"node": "physics/Fluid", "field": "time_step"})).unwrap();
    execute(&mut s, "case.check", json!({})).unwrap();
    assert!(locked(&s), "{:?}", s.case.setup.physics.get(0).unwrap().time_step);
    assert!(s.case == before, "commands that change nothing leave the case as it was");
    // a part added, renamed and deleted leaves them locked too
    execute(&mut s, "parts.add", json!({"name": "Sting", "source": {"type": "cylinder", "radius": 0.05, "length": 1.0, "axis": "x"}, "placement": {"translate": [2.5, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "parts.rename", json!({"name": "Back", "new_name": "Rear"})).unwrap();
    execute(&mut s, "parts.delete", json!({"name": "Sting"})).unwrap();
    assert!(locked(&s), "{:?}", s.case.setup.physics.get(0).unwrap().time_step);
    // a new speed and another fluid: the inlet and the physics take them, and keep what you
    // locked; what you did not lock follows
    let ratio = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap().viscosity_ratio;
    execute(&mut s, "case.set", json!({"speed": 3.0})).unwrap();
    let inlet = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind.clone();
    assert!(matches!(inlet, fluidcraft_case::setup::BoundaryKind::Inlet { speed, .. } if speed == 3.0), "{inlet:?}");
    assert!(locked(&s), "{:?}", s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence);
    execute(&mut s, "case.set", json!({"fluid": "water"})).unwrap();
    assert!(format!("{:?}", s.case.setup.physics.get(0).unwrap().phases).contains("Water"), "{:?}", s.case.setup.physics.get(0).unwrap().phases);
    assert!(locked(&s), "{:?}", s.case.setup.physics.get(0).unwrap().time_step);
    assert!(!ratio(&s).locked && ratio(&s).is_auto(), "{:?}", ratio(&s));
}

/// A boundary of your own on a part's surface keeps the case a wind tunnel, in its own tree; its
/// parts are still the tunnel's, added, renamed and deleted with the parts commands.
#[test]
fn a_boundary_of_your_own_leaves_the_parts_commands_working() {
    let mut s = Session::default();
    let names = |s: &Session| s.case.setup.parts.iter().map(|p| p.name.clone()).collect::<Vec<_>>();
    let surfaces = |s: &Session, b: &str| s.case.setup.regions.get(0).unwrap().boundaries.by_name(b).unwrap().surfaces.clone();
    execute(&mut s, "parts.add", json!({"name": "Front", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Back", "source": {"type": "sphere", "radius": 0.5}, "placement": {"translate": [1.5, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Part surface", "surfaces": ["Front/Surface"]})).unwrap();
    execute(&mut s, "boundary.add", json!({"region": "Tunnel", "boundary": {"name": "Back wall", "surfaces": ["Back/Surface"], "type": "wall", "slip": true}})).unwrap();
    assert!(!fluidcraft_api::setupedit::is_setup_case(&s.case.setup));

    execute(&mut s, "parts.add", json!({"name": "Sting", "source": {"type": "cylinder", "radius": 0.05, "length": 1.0, "axis": "x"}, "placement": {"translate": [2.5, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "parts.rename", json!({"name": "Back", "new_name": "Rear"})).unwrap();
    assert_eq!(names(&s), ["Front", "Rear", "Sting"]);
    assert_eq!(surfaces(&s, "Back wall"), ["Rear/Surface"]);
    assert_eq!(surfaces(&s, "Part surface"), ["Front/Surface", "Sting/Side", "Sting/Bottom", "Sting/Top"]);
    let list = execute(&mut s, "parts.list", json!({})).unwrap().json;
    assert_eq!(list["parts"].as_array().map(Vec::len), Some(3), "{list}");
    execute(&mut s, "parts.delete", json!({"name": "Sting"})).unwrap();
    assert_eq!(names(&s), ["Front", "Rear"]);
    assert_eq!(surfaces(&s, "Part surface"), ["Front/Surface"]);
    let check = execute(&mut s, "case.check", json!({})).unwrap().json;
    assert!(!check.to_string().contains("surface_missing") && !check.to_string().contains("surface_twice"), "{check}");
}
