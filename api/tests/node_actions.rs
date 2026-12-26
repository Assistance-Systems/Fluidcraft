//! One list of what each node of the simulation tree can do (`node.actions`), and copy and paste
//! of tree objects (`clipboard.copy`, `clipboard.paste`).

use fluidcraft::case::{Case, MeshKind, PolySource, ReportKind};
use fluidcraft_api::nodeactions::{actions, NodeAction, Role, State};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// A CSV file of measurements in a folder of its own.
fn measurements() -> String {
    let dir = std::env::temp_dir().join(format!("fluidcraft-node-actions-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    // a file of its own for each call: tests run side by side
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let path = dir.join(format!("tank{}.csv", N.fetch_add(1, std::sync::atomic::Ordering::SeqCst)));
    std::fs::write(&path, "t [s],Drag (N)\n0,0\n1,2\n2,4\n").unwrap();
    path.to_string_lossy().into_owned()
}

/// A lifeboat case with one of most kinds of setup object.
fn lifeboat() -> Session {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0});
    execute(&mut s, "template.apply", json!({ "inputs": inputs })).unwrap();
    let r = s.case.setup.regions.get(0).unwrap().name.clone();
    for (id, p) in [
        ("frame.add", json!({"frame": {"name": "Frame", "body": null, "origin": [0.0, 0.0, 0.0], "x": [1.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}})),
        ("zone.add", json!({"region": r, "zone": {"name": "Porous zone", "shape": {"type": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0]}, "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [10.0, 10.0, 10.0]}}})),
        ("periodic.add", json!({"region": r, "pair": {"name": "Periodic pair", "side_a": [], "side_b": [], "transform": {"type": "translation"}}})),
        ("material.add", json!({"material": {"name": "Oil", "density": 900.0, "viscosity": 0.03}})),
        ("parameter.add", json!({"name": "U", "value": "3 m/s"})),
        ("table.import", json!({"path": measurements(), "name": "Tank"})),
    ] {
        execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {e}"));
    }
    // groups: a report and a stopping criterion in one, a boundary in another
    execute(&mut s, "report.add", json!({"report": {"name": "Fx", "type": "force", "direction": [1.0, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "object.group", json!({"kind": "report", "names": ["Fx"], "group": "Forces"})).unwrap();
    let first = s.case.stopping.get(0).unwrap().name.clone();
    execute(&mut s, "object.group", json!({"kind": "stop", "names": [first], "group": "Limits"})).unwrap();
    let b = s.case.setup.regions.get(0).unwrap().boundaries.get(0).unwrap().name.clone();
    execute(&mut s, "setup.group", json!({"region": r, "names": [b], "group": "Walls"})).unwrap();
    // a mooring line on the boat
    let line = fluidcraft_case::mooring::new_line(&s.case.setup, s.case.setup.bodies.by_name("Lifeboat").unwrap(), fluidcraft_case::mooring::LineType::Spring);
    execute(&mut s, "body.mooring_add", json!({"body": "Lifeboat", "line": line})).unwrap();
    s
}

/// Every tree path of the case: its folders and every node in them.
fn paths(case: &Case) -> Vec<String> {
    let s = &case.setup;
    let mut v: Vec<String> = ["meshes", "solvers", "stopping", "reports", "plots", "scenes", "derived_parts", "field_functions", "parameters", "tables", "geometry", "materials", "physics", "regions", "solids", "bodies", "panels", "frames", "fsi", "injectors", "acoustics"]
        .iter()
        .map(|x| x.to_string())
        .collect();
    v.push("solvers/solver".into());
    // the solver's children, the parts of the run that have numerics
    v.extend(case.solver_parts().iter().map(|p| format!("solvers/solver/{}", p.id())));
    v.extend(case.meshes.iter().map(|x| format!("meshes/{}", x.name)));
    // an automated mesh's surface controls and refinement zones, in folders of their own
    for m in case.meshes.iter().filter(|_| !case.meshes_from_sea_plan()) {
        if let MeshKind::Polyhedral { source: PolySource::Automated { zones, controls, .. } } = &m.kind {
            v.extend([format!("meshes/{}/controls", m.name), format!("meshes/{}/zones", m.name)]);
            v.extend(controls.surfaces.iter().map(|c| format!("meshes/{}/controls/{}", m.name, c.name)));
            v.extend(zones.iter().map(|z| format!("meshes/{}/zones/{}", m.name, z.name)));
        }
    }
    v.extend(case.stopping.iter().map(|x| format!("stopping/{}", x.name)));
    v.extend(case.reports.iter().map(|x| format!("reports/{}", x.name)));
    v.extend(case.monitors.iter().map(|x| format!("plots/{}", x.name)));
    v.extend(case.scenes.iter().map(|x| format!("scenes/{}", x.name)));
    // a field scene's displayers, in a folder of their own
    for sc in case.scenes.iter() {
        if let fluidcraft::case::SceneKind::Field(f) = &sc.kind {
            v.push(format!("scenes/{}/displayers", sc.name));
            v.extend((0..f.displayers.len()).map(|i| format!("scenes/{}/displayers/{i}", sc.name)));
        }
    }
    v.extend(case.derived_parts.iter().map(|x| format!("derived_parts/{}", x.name)));
    v.extend(case.field_functions.iter().map(|x| format!("field_functions/{}", x.name)));
    v.extend(case.parameters.iter().map(|x| format!("parameters/{}", x.name)));
    v.extend(case.tables.iter().map(|x| format!("tables/{}", x.name)));
    v.extend(case.tunnel.parts.iter().map(|x| format!("geometry/parts/{}", x.name)));
    // a wind tunnel made of parts shows them as its parts, not as setup parts
    if case.tunnel.parts.is_empty() {
        v.extend(s.parts.iter().map(|x| format!("geometry/{}", x.name)));
    }
    // a part's surfaces, in a folder of their own
    for p in case.tunnel.parts.iter() {
        v.push(format!("geometry/parts/{}/surfaces", p.name));
        v.extend(p.surface_names(std::path::Path::new(".")).unwrap_or_default().into_iter().map(|n| format!("geometry/parts/{}/surfaces/{n}", p.name)));
    }
    v.extend(s.materials.iter().map(|x| format!("materials/{}", x.name)));
    for c in s.physics.iter() {
        v.push(format!("physics/{}", c.name));
        v.extend(["phases", "time", "turbulence", "gravity", "initial"].iter().map(|m| format!("physics/{}/{m}", c.name)));
        match &c.phases {
            fluidcraft_case::setup::Phases::Single { material, .. } => v.push(format!("materials/{material}")),
            fluidcraft_case::setup::Phases::FreeSurface { liquid, gas, .. } => v.extend([format!("materials/{liquid}"), format!("materials/{gas}")]),
        }
    }
    for r in s.regions.iter() {
        v.extend([format!("regions/{}", r.name), format!("regions/{}/boundaries", r.name), format!("regions/{}/zones", r.name), format!("regions/{}/joins", r.name)]);
        for b in r.boundaries.iter() {
            v.push(format!("regions/{}/{}", r.name, b.name));
            if b.damping.is_some() {
                v.push(format!("regions/{}/{}/damping", r.name, b.name));
            }
        }
        if r.sea_mesh.is_some() {
            v.push(format!("regions/{}/sea_mesh", r.name));
        }
        v.extend(r.zones.iter().map(|z| format!("regions/{}/zones/{}", r.name, z.name)));
        v.extend(r.periodic.iter().map(|z| format!("regions/{}/periodic/{}", r.name, z.name)));
    }
    for b in s.bodies.iter() {
        v.push(format!("bodies/{}", b.name));
        if b.launch.is_some() {
            v.push(format!("bodies/{}/launch", b.name));
        }
        if !b.mooring.is_empty() {
            v.push(format!("bodies/{}/mooring", b.name));
        }
    }
    v.extend(s.frames.iter().map(|x| format!("frames/{}", x.name)));
    if let Some(a) = &s.acoustics {
        v.extend(["acoustics/sources".to_string(), "acoustics/receivers".to_string()]);
        v.extend(a.sources.iter().map(|x| format!("acoustics/sources/{}", x.name)));
        v.extend(a.receivers.iter().map(|x| format!("acoustics/receivers/{}", x.name)));
    }
    // the group folders (a group's path is its folder's, then group:<name>)
    let mut folders: Vec<String> = ["stopping", "reports", "plots", "scenes", "derived_parts"].iter().map(|f| f.to_string()).collect();
    folders.extend(s.regions.iter().map(|r| format!("regions/{}/boundaries", r.name)));
    for f in folders {
        v.extend(fluidcraft_api::groups::groups(case, &f).into_iter().map(|g| fluidcraft_api::groups::path(&f, &g)));
    }
    v.sort();
    v.dedup();
    v
}

/// The place of each role in the fixed order of every menu.
fn rank(r: Role) -> usize {
    [Role::Default, Role::New, Role::Rename, Role::Duplicate, Role::Copy, Role::Paste, Role::PasteValues, Role::Delete, Role::Kind, Role::Help].iter().position(|x| *x == r).unwrap()
}

/// Do `a` (with `new_name` for a rename) and take it back again, as the menu would.
fn try_action(s: &mut Session, path: &str, a: &NodeAction) {
    let (Some(id), Some(p)) = (&a.command, &a.params) else { return };
    let mut p = p.clone();
    match a.fill {
        Some("clip") => return,
        // an export writes where it is told: into a folder of its own
        Some("path") => p["path"] = json!(std::env::temp_dir().join(format!("fluidcraft-node-actions-export-{}", std::process::id())).join(p["format"].as_str().unwrap_or("vtu"))),
        Some(f) => p[f] = json!("Renamed"),
        None => {}
    }
    let steps = s.history.undo_steps();
    execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{path}: \"{}\" ({id} {p}) failed: {e}", a.label));
    if s.history.undo_steps() > steps {
        execute(s, "case.undo", json!({})).unwrap();
    }
}

/// Every menu of every node: the fixed order, every standard entry, and every entry that can
/// be done does what it says through its command (undone again after each).
fn check_every_menu(mut s: Session) {
    // Save to library writes the user's library file: a file of this test's own
    std::env::set_var("FLUIDCRAFT_MATERIAL_LIBRARY", std::env::temp_dir().join(format!("fluidcraft-node-actions-library-{}.json", std::process::id())));
    let st = State::of(&s);
    for path in paths(&s.case) {
        let Some(list) = actions(&s.case, &path, st) else { panic!("no menu for {path}") };
        let ranks: Vec<usize> = list.iter().map(|a| rank(a.role)).collect();
        assert!(ranks.windows(2).all(|w| w[0] <= w[1]), "{path}: out of order: {:?}", list.iter().map(|a| &a.label).collect::<Vec<_>>());
        assert_eq!(list.last().map(|a| a.role), Some(Role::Help), "{path}");
        let folder = !list.iter().any(|a| a.role == Role::Default);
        let roles: &[Role] = if folder { &[Role::Paste, Role::Help] } else { &[Role::Default, Role::Rename, Role::Duplicate, Role::Copy, Role::Paste, Role::Delete, Role::Help] };
        for r in roles {
            assert_eq!(list.iter().filter(|a| a.role == *r).count(), 1, "{path}: one {r:?}");
        }
        for a in &list {
            assert_eq!(a.enabled, a.why_not.is_none(), "{path}: {}", a.label);
            if !a.enabled {
                continue;
            }
            try_action(&mut s, &path, a);
            for i in a.items.iter().filter(|i| i.enabled && i.checked != Some(true)) {
                try_action(&mut s, &path, i);
            }
        }
    }
}

/// A wind tunnel with reports of several kinds, a field function, derived parts, a plot and a scene.
fn tunnel() -> Session {
    let mut s = Session::default();
    execute(&mut s, "parameter.add", json!({"name": "U", "value": "30 m/s"})).unwrap();
    // reports that take other reports, the parameters or the case's boundaries
    for r in [
        json!({"name": "Mean drag", "type": "statistic", "of": "Drag force", "statistic": "mean"}),
        json!({"name": "Drag per speed", "type": "expression", "expression": "${Drag force} / U"}),
        json!({"name": "Inlet pressure", "type": "surface", "statistic": "area_average", "field": {"name": "Pressure"}, "parts": ["Inlet"]}),
        json!({"name": "Pressure drop", "type": "pressure_drop"}),
    ] {
        execute(&mut s, "report.add", json!({ "report": r })).unwrap();
    }
    // a field function: its node has the standard menu, and a plot of it is one more field
    execute(&mut s, "field_function.add", json!({"function": {"name": "Speed ratio", "expression": "mag($Velocity) / 20", "unit": ""}})).unwrap();
    // a line probe and a plane, and an XY plot along the one and across the other
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Wake line", "shape": {"type": "line", "from": [1.0, -1.0, 0.0], "to": [1.0, 1.0, 0.0]}}})).unwrap();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Mid plane", "shape": {"type": "plane", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}}})).unwrap();
    execute(&mut s, "plot.add", json!({"type": "xy", "name": "Profile", "parts": ["Wake line", "Mid plane"], "fields": ["Pressure"]})).unwrap();
    // a field scene: Show in scene adds to it
    let walls = json!({"name": "Walls", "shape": {"type": "surfaces", "names": []}, "color": {"type": "field", "field": {"name": "Pressure"}}});
    execute(&mut s, "scene.add", json!({"scene": {"name": "Flow", "type": "field", "displayers": [walls, {"name": "Slice", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0]}, "color": {"type": "field", "field": {"name": "Pressure"}}}]}})).unwrap();
    s
}

#[test]
fn every_menu_entry_of_the_wind_tunnel_does_what_it_says() {
    check_every_menu(tunnel());
    // with far-field noise on: its node, its sources and its receivers
    let mut s = tunnel();
    execute(&mut s, "acoustics.source", json!({"name": "Walls", "source": {"type": "walls", "surfaces": ["Part/*"]}})).unwrap();
    execute(&mut s, "acoustics.receiver", json!({"name": "Mic", "receiver": {"type": "point", "position": [0.0, 0.0, 10.0]}})).unwrap();
    assert!(s.case.setup.acoustics.as_ref().is_some_and(|a| !a.sources.is_empty() && !a.receivers.is_empty()));
    check_every_menu(s);
}

/// Field functions are tree nodes with the standard menu, and each entry does what it says.
#[test]
fn a_field_function_has_the_standard_menu() {
    let mut s = Session::default();
    execute(&mut s, "field_function.add", json!({"function": {"name": "Speed ratio", "expression": "mag($Velocity) / 20", "unit": ""}})).unwrap();
    let st = State::of(&s);
    let list = actions(&s.case, "field_functions/Speed ratio", st).unwrap();
    let labels: Vec<&str> = list.iter().map(|a| a.label.as_str()).collect();
    assert_eq!(&labels[..8], ["Edit", "New field function", "Rename", "Duplicate", "Copy", "Paste", "Paste values", "Delete"], "{labels:?}");
    assert_eq!(list.iter().find(|a| a.role == Role::Rename).unwrap().command.as_deref(), Some("object.rename"));
    assert_eq!(list.iter().find(|a| a.role == Role::Duplicate).unwrap().command.as_deref(), Some("object.duplicate"));
    assert_eq!(list.iter().find(|a| a.role == Role::Delete).unwrap().command.as_deref(), Some("object.delete"));
    // the folder adds one named for the case, and the edits go through object.patch
    let folder = actions(&s.case, "field_functions", st).unwrap();
    assert_eq!(folder[0].command.as_deref(), Some("field_function.add"));
    execute(&mut s, "object.patch", json!({"kind": "field_function", "name": "Speed ratio", "path": "/expression", "value": "mag($Velocity) / 10"})).unwrap();
    assert_eq!(s.case.field_functions.by_name("Speed ratio").unwrap().expression, "mag($Velocity) / 10");
    check_every_menu(s);
}

/// A table and a derived part, with saved fields to read them from: Extract values to table,
/// Extract, and the rest of their menus.
#[test]
fn every_menu_entry_of_a_table_does_what_it_says() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-node-actions-table-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    // run 1 saved the fields of a box at step 10
    let m = std::sync::Arc::new(fluidcraft_mesh::block::BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]).build().unwrap());
    let n = m.n_cells();
    let zone = fluidcraft_api::fields::Zone {
        name: "Fluid".into(),
        mesh: fluidcraft_api::fields::ZoneMesh::Poly(m),
        transform: Default::default(),
        mask: std::sync::Arc::new(vec![fluidcraft_case::field::CellType::Active; n]),
        fields: vec![fluidcraft_api::fields::Field::new("Pressure", "Pa", fluidcraft_api::fields::FieldKind::Scalar, vec![1.0; n]), fluidcraft_api::fields::Field::new("Velocity", "m/s", fluidcraft_api::fields::FieldKind::Vector, vec![1.0; 3 * n])],
    };
    let set = fluidcraft_api::fields::FieldSet { zones: vec![zone], time: 1.0, step: 10, ..Default::default() };
    let mut w = fluidcraft_case::results::RunWriter::create(&dir.join("out"), fluidcraft_case::results::RunManifest::new(0, "fv_rans"), "").unwrap();
    let f = fluidcraft_post::io::write(&w.dir.join("post"), &set, fluidcraft_post::io::ValueType::F32).unwrap();
    w.add_post(10, 1.0, format!("post/{}", f.file_name().unwrap().to_string_lossy())).unwrap();
    w.finish("finished", None).unwrap();
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Cut", "shape": {"type": "plane", "origin": [0.5, 0.5, 0.5], "normal": [1.0, 0.0, 0.0]}}})).unwrap();
    execute(&mut s, "table.add", json!({"table": {"name": "Cut values", "extract": {"parts": ["Cut"], "fields": [{"name": "Pressure"}]}}})).unwrap();
    // and a table of measurements read from a file, with a plot to show it in
    let csv = dir.join("m.csv");
    std::fs::write(&csv, "x [m],y [N]\n1,2\n2,4\n").unwrap();
    execute(&mut s, "table.import", json!({"path": csv, "name": "Measured"})).unwrap();
    check_every_menu(s);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn every_menu_entry_of_a_lifeboat_does_what_it_says() {
    check_every_menu(lifeboat());
}

/// The automated mesh around a part: Check mesh, New surface control and New refinement zone in
/// its menu, and its surface controls and refinement zones with menus of their own.
#[test]
fn every_menu_entry_of_an_automated_mesh_does_what_it_says() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-node-actions-mesh-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 10.0, "out": dir.join("out")})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    let mesh = s.case.solver.mesh.clone();
    // a coarse mesh, so Check mesh is quick
    execute(&mut s, "value.set", json!({"node": format!("meshes/{mesh}"), "field": "base_size", "value": "0.5 m"})).unwrap();
    execute(&mut s, "mesh.control.add", json!({"mesh": mesh, "name": "Nose", "surfaces": ["*"]})).unwrap();
    execute(&mut s, "mesh.zone.add", json!({"mesh": mesh, "name": "Ahead"})).unwrap();
    let st = State::of(&s);
    let labels = |path: &str| -> Vec<String> { actions(&s.case, path, st).unwrap().into_iter().map(|a| a.label).collect() };
    let own = labels(&format!("meshes/{mesh}"));
    for l in ["Check mesh", "New surface control", "New refinement zone"] {
        assert!(own.iter().any(|x| x == l), "{l}: {own:?}");
    }
    assert_eq!(&labels(&format!("meshes/{mesh}/zones/Ahead"))[..7], ["Edit", "New refinement zone", "Rename", "Duplicate", "Copy", "Paste", "Delete"]);
    let check = actions(&s.case, &format!("meshes/{mesh}"), st).unwrap().into_iter().find(|a| a.label == "Check mesh").unwrap();
    assert_eq!((check.command.as_deref(), check.studio), (Some("mesh.check"), Some("check_mesh")));
    // without a part, nothing to check a made mesh around nor to place a zone at
    let bare = State { has_part: false, ..st };
    let check = actions(&s.case, &format!("meshes/{mesh}"), bare).unwrap().into_iter().find(|a| a.label == "Check mesh").unwrap();
    assert_eq!(check.why_not.as_deref(), Some("Import a part first: the mesh is made around it"));
    // duplicated in the same place, as "Ahead copy"
    let dup = actions(&s.case, &format!("meshes/{mesh}/zones/Ahead"), st).unwrap().into_iter().find(|a| a.role == Role::Duplicate).unwrap();
    assert_eq!(dup.params.as_ref().unwrap()["name"], "Ahead copy");
    check_every_menu(s);
}

/// A part's surfaces: Rename, Split by angle, Split apart and Combine with, each doing what it says.
#[test]
fn every_menu_entry_of_a_part_surface_does_what_it_says() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-node-actions-surfaces-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 1)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "discrete", "file": stl, "unit": "m"}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Rod", "source": {"type": "cylinder", "radius": 0.1, "length": 1.0, "axis": "z"}})).unwrap();
    let st = State::of(&s);
    let labels = |path: &str| -> Vec<String> { actions(&s.case, path, st).unwrap().into_iter().map(|a| a.label).collect() };
    let l = labels("geometry/parts/Rod/surfaces");
    assert_eq!(l, ["Paste", "What is this?"], "{l:?}");
    let surface = s.case.tunnel.parts[1].surface_names(std::path::Path::new(".")).unwrap()[0].clone();
    let l = labels(&format!("geometry/parts/Rod/surfaces/{surface}"));
    assert_eq!(&l[..6], ["Edit", "Rename", "Duplicate", "Copy", "Paste", "Delete"]);
    for want in ["Split by angle…", "Split apart", "Combine with"] {
        assert!(l.iter().any(|x| x == want), "{want}: {l:?}");
    }
    let rename = actions(&s.case, &format!("geometry/parts/Rod/surfaces/{surface}"), st).unwrap().into_iter().find(|a| a.role == Role::Rename).unwrap();
    assert_eq!((rename.command.as_deref(), rename.fill), (Some("part.surface.rename"), Some("to")));
    check_every_menu(s);
}

/// Menus say X, Y and Z for directions, never up, down, left, right, top or bottom.
#[test]
fn menus_name_no_directions() {
    let bad = ["up", "down", "left", "right", "top", "bottom", "upstream", "downstream"];
    for s in [Session::default(), lifeboat()] {
        for path in paths(&s.case) {
            let list = actions(&s.case, &path, State::default()).unwrap();
            // a submenu's choices are often the names of other objects ("Combine with" a boundary)
            let all = list.iter().map(|a| (a, true)).chain(list.iter().flat_map(|a| a.items.iter()).map(|a| (a, false)));
            for (a, own) in all {
                for text in [own.then_some(&a.label), a.hint.as_ref(), a.why_not.as_ref()].into_iter().flatten() {
                    let t = text.to_lowercase().replace("set-up", "setup");
                    let words: Vec<&str> = t.split(|c: char| !c.is_alphanumeric()).collect();
                    assert!(!bad.iter().any(|b| words.contains(b)), "{path}: \"{text}\"");
                }
            }
        }
    }
}

#[test]
fn node_actions_gives_agents_what_the_menu_offers() {
    let mut s = Session::default();
    let r = execute(&mut s, "node.actions", json!({"path": "reports/Drag force"})).unwrap().json;
    let labels: Vec<&str> = r["actions"].as_array().unwrap().iter().map(|a| a["label"].as_str().unwrap()).collect();
    assert_eq!(&labels[..8], ["Edit", "New report", "Rename", "Duplicate", "Copy", "Paste", "Paste values", "Delete"], "{r}");
    assert_eq!(labels.last(), Some(&"What is this?"));
    let delete = &r["actions"][7];
    assert_eq!(delete["command"], "object.delete");
    assert_eq!(delete["params"], json!({"kind": "report", "name": "Drag force"}));
    assert_eq!(delete["shortcut"], "Del");
    // a built-in material says why it cannot be renamed
    execute(&mut s, "physics.set", json!({"name": "Fluid", "phases": {"type": "single", "material": "Water"}})).unwrap();
    let r = execute(&mut s, "node.actions", json!({"path": "materials/Water"})).unwrap().json;
    let rename = r["actions"].as_array().unwrap().iter().find(|a| a["role"] == "rename").unwrap().clone();
    assert_eq!(rename["enabled"], false);
    assert_eq!(rename["why_not"], "Built-in material: duplicate it to change it");
    // the case's only mesh cannot go
    let mesh = s.case.meshes.get(0).unwrap().name.clone();
    let r = execute(&mut s, "node.actions", json!({ "path": format!("meshes/{mesh}") })).unwrap().json;
    let delete = r["actions"].as_array().unwrap().iter().find(|a| a["role"] == "delete").unwrap().clone();
    assert!(delete["why_not"].as_str().unwrap().contains("at least one mesh"), "{delete}");
    // a folder offers its New, Paste, Show as table (folder.table for agents) and What is this?
    let r = execute(&mut s, "node.actions", json!({"path": "regions/Tunnel/boundaries"})).unwrap().json;
    let roles: Vec<&str> = r["actions"].as_array().unwrap().iter().map(|a| a["role"].as_str().unwrap()).collect();
    assert_eq!(roles, ["new", "paste", "kind", "help"], "{r}");
    assert_eq!(r["actions"][1]["params"], json!({"region": "Tunnel"}));
    assert_eq!((&r["actions"][2]["label"], &r["actions"][2]["command"]), (&json!("Show as table"), &json!("folder.table")));
    assert!(execute(&mut s, "node.actions", json!({"path": "reports/Nothing here"})).is_err());
}

/// A body's mooring lines: the body's menu adds a line of one of three kinds, the lines' node
/// adds more, and its Delete takes them all away in one step.
#[test]
fn mooring_lines_in_the_menus() {
    let mut s = lifeboat();
    let st = State::of(&s);
    let body = actions(&s.case, "bodies/Lifeboat", st).unwrap();
    let add = body.iter().find(|a| a.label == "Add a mooring line").expect("the body adds a mooring line");
    assert_eq!(add.items.len(), 3);
    let lines = actions(&s.case, "bodies/Lifeboat/mooring", st).unwrap();
    let new = lines.iter().find(|a| a.role == Role::New).unwrap();
    assert_eq!(new.items.iter().map(|a| a.label.as_str()).collect::<Vec<_>>(), ["New catenary line (chain)", "New spring", "New taut line"]);
    assert_eq!(lines.last().unwrap().params, Some(json!({"term": "Mooring line"})));
    let del = lines.iter().find(|a| a.role == Role::Delete).unwrap();
    execute(&mut s, del.command.as_deref().unwrap(), del.params.clone().unwrap()).unwrap();
    assert!(s.case.setup.bodies.by_name("Lifeboat").unwrap().mooring.is_empty());
    assert!(actions(&s.case, "bodies/Lifeboat/mooring", st).is_none(), "no lines, no node");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.setup.bodies.by_name("Lifeboat").unwrap().mooring.len(), 1, "one undo brings them back");
    // the dispersed phase of a physics is explained as such
    let c = s.case.setup.physics.get(0).unwrap().name.clone();
    let mixture = actions(&s.case, &format!("physics/{c}/mixture"), st).unwrap();
    assert_eq!(mixture.last().unwrap().params, Some(json!({"term": "Dispersed phase"})));
}

/// The Stopping criteria folder switches every criterion on or off as one step, greyed when
/// there is nothing to switch; a report's menu adds its other criteria.
#[test]
fn stopping_criteria_in_the_menus() {
    let mut s = Session::default();
    let menu = |s: &Session, path: &str| actions(&s.case, path, State::of(s)).unwrap();
    let labels = |list: &[NodeAction]| list.iter().map(|a| a.label.clone()).collect::<Vec<_>>();
    let list = menu(&s, "stopping");
    assert_eq!(labels(&list), ["New stopping criterion", "Paste", "Enable all", "Disable all", "Show as table", "What is this?"]);
    assert_eq!(list[2].why_not.as_deref(), Some("Every stopping criterion is on already"));
    assert_eq!((&list[3].command, &list[3].params), (&Some("stopping.enable_all".to_string()), &Some(json!({"enabled": false}))));
    execute(&mut s, "stopping.enable_all", json!({"enabled": false})).unwrap();
    assert!(s.case.stopping.iter().all(|c| !c.enabled));
    let list = menu(&s, "stopping");
    assert!(list[2].enabled && list[3].why_not.as_deref() == Some("Every stopping criterion is off already"));
    // one undo brings them all back on
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.stopping.iter().all(|c| c.enabled));
    // a report adds a criterion of each other kind on itself
    let list = menu(&s, "reports/Drag force");
    let more = list.iter().find(|a| a.label == "More stopping criteria").unwrap();
    assert_eq!(labels(&more.items), ["Below / above a value", "Standard deviation", "Relative change"]);
    let types: Vec<&Value> = more.items.iter().map(|i| &i.params.as_ref().unwrap()["criterion"]["type"]).collect();
    assert_eq!(types, [&json!("report_limit"), &json!("standard_deviation"), &json!("relative_change")]);
    let sd = &more.items[1];
    execute(&mut s, sd.command.as_deref().unwrap(), sd.params.clone().unwrap()).unwrap();
    assert!(s.case.stopping.iter().any(|c| c.name == "Drag force standard deviation"), "{:?}", s.case.stopping.iter().map(|c| &c.name).collect::<Vec<_>>());
    // no criteria at all: both say how to get one
    for c in s.case.stopping.iter().map(|c| c.name.clone()).collect::<Vec<_>>() {
        execute(&mut s, "object.delete", json!({"kind": "stop", "name": c})).unwrap();
    }
    let list = menu(&s, "stopping");
    assert!(list[2..4].iter().all(|a| a.why_not.as_deref() == Some("The case has no stopping criteria: add one with New stopping criterion")));
}

/// A report's Create statistic adds a report of its mean, extremes or spread over all samples,
/// also while a run goes.
#[test]
fn a_report_creates_statistics_of_itself() {
    let mut s = Session::default();
    let list = actions(&s.case, "reports/Drag force", State { busy: true, ..State::of(&s) }).unwrap();
    let create = list.iter().find(|a| a.label == "Create statistic").expect("Create statistic");
    let labels: Vec<&str> = create.items.iter().map(|i| i.label.as_str()).collect();
    assert_eq!(labels, ["Mean", "Minimum", "Maximum", "Standard deviation", "RMS", "Sum"]);
    assert!(create.enabled && create.items.iter().all(|i| i.enabled && i.command.as_deref() == Some("report.add")));
    let sd = &create.items[3];
    execute(&mut s, "report.add", sd.params.clone().unwrap()).unwrap();
    let r = s.case.reports.by_name("Standard deviation of Drag force").expect("added");
    assert!(matches!(&r.kind, ReportKind::Statistic { of, .. } if of == "Drag force"), "{r:?}");
    assert_eq!(r.unit(), "N");
}

#[test]
fn copy_and_paste_within_a_case_and_into_another() {
    let mut s = Session::default();
    let c = execute(&mut s, "clipboard.copy", json!({"paths": ["reports/Drag force", "regions/Tunnel/Inlet", "regions/Tunnel"]})).unwrap().json;
    let clip = c["clip"].as_str().unwrap().to_string();
    assert!(clip.starts_with("fluidcraft-clip/1\n"), "{clip}");
    assert_eq!(c["objects"].as_array().unwrap().len(), 2, "{c}");
    assert_eq!(c["skipped"][0]["why"], "A region holds its parts: make another with New region, in the Regions folder's menu", "{c}");
    let reports = s.case.reports.len();
    let boundaries = s.case.setup.regions.get(0).unwrap().boundaries.len();

    // into the same case: new names, and the inlet's surfaces stay with the inlet
    let r = execute(&mut s, "clipboard.paste", json!({ "clip": clip })).unwrap().json;
    let names: Vec<&str> = r["pasted"].as_array().unwrap().iter().map(|p| p["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Drag force 2", "Inlet 2"], "{r}");
    assert_eq!(r["pasted"][0]["node"], "reports/Drag force 2");
    assert_eq!(r["pasted"][1]["node"], "regions/Tunnel/Inlet 2");
    let inlet = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().surfaces.clone();
    if !inlet.is_empty() {
        assert!(r["dropped"][0]["why"].as_str().unwrap().contains("belongs to the boundary \"Inlet\""), "{r}");
    }
    assert_eq!(s.case.reports.len(), reports + 1);
    // one undo takes the whole paste back, and says what it was
    let u = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(u["undone"], "paste 2 objects", "{u}");
    assert_eq!(s.case.reports.len(), reports);
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.len(), boundaries);

    // into a lifeboat: the boundary goes into its region
    let mut boat = lifeboat();
    let region = boat.case.setup.regions.get(0).unwrap().name.clone();
    let r = execute(&mut boat, "clipboard.paste", json!({ "clip": clip })).unwrap().json;
    assert_eq!(r["pasted"].as_array().unwrap().len(), 2, "{r}");
    assert_eq!(r["pasted"][1]["node"], format!("regions/{region}/Inlet"), "{r}");

    // a monitor plot keeps the reports the other case has
    let plot = format!("plots/{}", s.case.monitors.get(0).unwrap().name);
    let clip = execute(&mut s, "clipboard.copy", json!({ "paths": [plot] })).unwrap().json["clip"].as_str().unwrap().to_string();
    let mut empty = lifeboat();
    let before = empty.case.reports.len();
    let r = execute(&mut empty, "clipboard.paste", json!({ "clip": clip })).unwrap().json;
    assert_eq!(empty.case.reports.len(), before);
    assert_eq!(r["pasted"].as_array().unwrap().len(), 1, "{r}");

    // text that is not a clip
    let e = execute(&mut s, "clipboard.paste", json!({"clip": "Drag force"})).unwrap_err();
    assert!(e.message.contains("not a FluidCraft clip"), "{e}");
}

/// Reports that take other reports or boundaries paste with what the case has: a surface
/// statistic keeps the boundaries the case has and lists the others; a statistic or an
/// expression of a report the case lacks cannot go in, and the paste says why.
#[test]
fn reports_of_reports_and_boundaries_paste_with_what_the_case_has() {
    let mut s = Session::default();
    for r in [
        json!({"name": "Mean drag", "type": "statistic", "of": "Drag force", "statistic": "mean"}),
        json!({"name": "Drag per speed", "type": "expression", "expression": "${Drag force} / (30 m/s)"}),
        json!({"name": "Inlet pressure", "type": "surface", "statistic": "area_average", "field": {"name": "Pressure"}, "parts": ["Inlet", "Nowhere"]}),
    ] {
        execute(&mut s, "report.add", json!({ "report": r })).unwrap();
    }
    let paths = ["reports/Mean drag", "reports/Drag per speed", "reports/Inlet pressure"];
    let clip = execute(&mut s, "clipboard.copy", json!({ "paths": paths })).unwrap().json["clip"].as_str().unwrap().to_string();
    let r = execute(&mut s, "clipboard.paste", json!({ "clip": clip })).unwrap().json;
    let names: Vec<&str> = r["pasted"].as_array().unwrap().iter().map(|p| p["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Mean drag 2", "Drag per speed 2", "Inlet pressure 2"], "{r}");
    let dropped = &r["dropped"].as_array().unwrap()[..];
    assert!(dropped.len() == 1 && dropped[0]["what"] == "part \"Nowhere\"", "{r}");
    let ReportKind::Surface { parts, .. } = &s.case.reports.by_name("Inlet pressure 2").unwrap().kind else { panic!() };
    assert_eq!(parts, &["Inlet"]);
    assert_eq!(s.case.reports.by_name("Mean drag 2").unwrap().unit(), "N");

    // into a case without the drag: the statistic and the expression stay out, with why
    let mut other = Session::default();
    execute(&mut other, "object.delete", json!({"kind": "report", "name": "Drag force"})).unwrap();
    let r = execute(&mut other, "clipboard.paste", json!({ "clip": clip })).unwrap().json;
    let skipped: Vec<(&str, &str)> = r["skipped"].as_array().unwrap().iter().map(|p| (p["name"].as_str().unwrap(), p["why"].as_str().unwrap())).collect();
    assert_eq!(skipped.len(), 2, "{r}");
    assert!(skipped[0].0 == "Mean drag" && skipped[0].1.contains("\"Drag force\", which is not a report of the case"), "{r}");
    assert!(skipped[1].0 == "Drag per speed" && skipped[1].1.contains("there is no report or parameter \"Drag force\""), "{r}");
    assert_eq!(r["pasted"][0]["name"], "Inlet pressure", "{r}");

    // an XY plot keeps the parts the case it goes into has
    execute(&mut s, "derived_part.add", json!({"part": {"name": "Wake line", "shape": {"type": "line", "from": [1.0, -1.0, 0.0], "to": [1.0, 1.0, 0.0]}}})).unwrap();
    execute(&mut s, "plot.add", json!({"type": "xy", "name": "Profile", "parts": ["Wake line", "Inlet"], "x": "y", "fields": ["Pressure"]})).unwrap();
    let clip = execute(&mut s, "clipboard.copy", json!({ "paths": ["plots/Profile"] })).unwrap().json["clip"].as_str().unwrap().to_string();
    let r = execute(&mut other, "clipboard.paste", json!({ "clip": clip })).unwrap().json;
    assert!(r["dropped"].as_array().unwrap().iter().any(|d| d["what"] == "part \"Wake line\""), "{r}");
    let xy = other.case.monitors.by_name("Profile").unwrap().xy.clone().unwrap();
    assert_eq!((xy.parts, xy.x), (vec!["Inlet".to_string()], fluidcraft::case::XyAxis::Y));
}

#[test]
fn copy_of_what_cannot_be_copied_says_why() {
    let mut s = Session::default();
    let e = execute(&mut s, "clipboard.copy", json!({"paths": ["physics/Fluid/turbulence"]})).unwrap_err();
    assert!(e.message.contains("copy the physics \"Fluid\""), "{e}");
    let _: Value = json!(null);
}

/// The solver's children, time stepping, flow, turbulence and energy, follow the models the run
/// uses: none for the lattice solver, time stepping and flow for a laminar run, the turbulence
/// with a RANS model; each has a menu of its own that cannot rename, copy or delete it.
#[test]
fn the_solver_has_children_that_follow_its_models() {
    let mut s = Session::default();
    assert!(s.case.solver_parts().is_empty(), "the lattice solver keeps its own numerics");
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    let ids = |s: &Session| s.case.solver_parts().iter().map(|p| p.id()).collect::<Vec<_>>();
    assert_eq!(ids(&s), ["time_stepping", "flow"]);
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst"})).unwrap();
    assert_eq!(ids(&s), ["time_stepping", "flow", "turbulence"]);
    check_every_menu(s);
}

// ------------------------------------------------------------------------------ paste values

fn clip_of(s: &mut Session, path: &str) -> String {
    execute(s, "clipboard.copy", json!({ "paths": [path] })).unwrap().json["clip"].as_str().unwrap().to_string()
}

#[test]
fn paste_values_gives_settings_but_not_name_or_references_in_one_step() {
    let mut s = Session::default();
    execute(&mut s, "report.add", json!({"report": {"name": "Hull force", "type": "force", "direction": [0.0, 0.0, 1.0], "surfaces": ["Part/surface"]}})).unwrap();
    let steps = s.history.undo_steps();
    // the clip's direction goes onto two reports of their own names and surfaces
    let clip = clip_of(&mut s, "reports/Hull force");
    let r = execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": ["reports/Drag force", "reports/Side force"]})).unwrap().json;
    assert_eq!(r["pasted_onto"], json!(["reports/Drag force", "reports/Side force"]), "{r}");
    for n in ["Drag force", "Side force"] {
        let o = &execute(&mut s, "object.get", json!({"kind": "report", "name": n})).unwrap().json["object"];
        assert_eq!(o["direction"], json!([0.0, 0.0, 1.0]), "{n}");
        assert_eq!(o["name"], n);
        assert!(o["surfaces"].is_null(), "{n} keeps its own (no) surfaces");
    }
    // one journal line, one undo step with a label that says what and where
    assert_eq!(s.history.undo_steps(), steps + 1);
    let u = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(u["undone"], "paste values of report \"Hull force\" onto 2 objects");
    let o = &execute(&mut s, "object.get", json!({"kind": "report", "name": "Drag force"})).unwrap().json["object"];
    assert_eq!(o["direction"], json!([1.0, 0.0, 0.0]));
    execute(&mut s, "case.redo", json!({})).unwrap();
    // the references stay: a plot keeps its own reports
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "A", "reports": ["Drag force"], "x_axis": "time"}})).unwrap();
    execute(&mut s, "monitor.add", json!({"monitor": {"name": "B", "reports": ["Side force"], "x_axis": "step"}})).unwrap();
    let clip = clip_of(&mut s, "plots/B");
    execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": ["plots/A"]})).unwrap();
    let a = &execute(&mut s, "object.get", json!({"kind": "monitor", "name": "A"})).unwrap().json["object"];
    assert_eq!((a["x_axis"].as_str(), a["reports"].clone()), (Some("step"), json!(["Drag force"])));
}

#[test]
fn paste_values_onto_a_boundary_keeps_its_name_and_surfaces() {
    let mut s = Session::default();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let wall = format!("regions/{region}/Part surface");
    let sides = format!("regions/{region}/Tunnel sides");
    let before = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Tunnel sides").unwrap().clone();
    assert!(matches!(before.kind, fluidcraft_case::setup::BoundaryKind::Wall { slip: true }));
    let clip = clip_of(&mut s, &wall);
    execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": [sides]})).unwrap();
    let after = s.case.setup.regions.get(0).unwrap().boundaries.by_name("Tunnel sides").unwrap();
    assert!(matches!(after.kind, fluidcraft_case::setup::BoundaryKind::Wall { slip: false }), "{:?}", after.kind);
    assert_eq!((after.name.as_str(), &after.surfaces), ("Tunnel sides", &before.surfaces));
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.len(), 4, "the clip's boundary is not left behind");
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(matches!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Tunnel sides").unwrap().kind, fluidcraft_case::setup::BoundaryKind::Wall { slip: true }));
}

#[test]
fn paste_values_of_another_kind_is_refused_with_the_reason_and_changes_nothing() {
    let mut s = Session::default();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let clip = clip_of(&mut s, "reports/Drag force");
    let was = s.case.clone();
    let e = execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": [format!("regions/{region}/Inlet")]})).unwrap_err().message;
    assert!(e.contains("report") && e.contains("boundary"), "{e}");
    let e = execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": ["reports/Lift force", "stopping/Flow-throughs"]})).unwrap_err().message;
    assert!(e.contains("stopping criterion"), "{e}");
    assert!(execute(&mut s, "clipboard.paste_values", json!({"clip": "not a clip", "onto": ["reports/Lift force"]})).is_err());
    assert!(execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": []})).is_err());
    assert!(execute(&mut s, "clipboard.paste_values", json!({"clip": clip, "onto": ["reports/Nope"]})).is_err());
    assert!(s.case == was);
    // the menu says so: Paste values is greyed by Studio from this check
    assert!(fluidcraft_api::clipboard::values_fit(&s.case, &clip, "reports/Lift force").is_ok());
    assert!(fluidcraft_api::clipboard::values_fit(&s.case, &clip, &format!("regions/{region}/Inlet")).unwrap_err().contains("same kind"));
}

#[test]
fn paste_values_is_in_the_menu_of_what_takes_it_and_in_the_selections() {
    let mut s = Session::default();
    let st = State::of(&s);
    let report = actions(&s.case, "reports/Drag force", st).unwrap();
    let a = report.iter().find(|a| a.role == Role::PasteValues).unwrap();
    assert_eq!((a.label.as_str(), a.shortcut, a.command.as_deref(), a.fill), ("Paste values", Some("Ctrl+Shift+V"), Some("clipboard.paste_values"), Some("clip")));
    assert_eq!(a.params, Some(json!({"onto": ["reports/Drag force"]})));
    // folders and what has no settings to take have none
    assert!(!actions(&s.case, "reports", st).unwrap().iter().any(|a| a.role == Role::PasteValues));
    assert!(!actions(&s.case, "solvers/solver", st).unwrap().iter().any(|a| a.role == Role::PasteValues));
    // several reports selected: one entry that pastes onto each
    let r = execute(&mut s, "node.actions", json!({"paths": ["reports/Drag force", "reports/Lift force"]})).unwrap().json;
    let a = r["actions"].as_array().unwrap().iter().find(|a| a["role"] == "paste_values").expect("paste values for the selection").clone();
    assert_eq!(a["params"], json!({"onto": ["reports/Drag force", "reports/Lift force"]}));
}

// ------------------------------------------------------------ the guide's table of nodes

const TABLE_START: &str = "<!-- node-table:start (generated by `cargo test -p fluidcraft-api --test node_actions`: UPDATE_GUIDE=1 rewrites it) -->";
const TABLE_END: &str = "<!-- node-table:end -->";

/// "What each node can do", from the menus themselves: a row for each kind of node of a wind
/// tunnel, a lifeboat and a case with the rest, a column for what the menu offers. *yes*: every
/// node of the kind has the entry enabled, *some*: only some do (a built-in material cannot be
/// renamed, a solid with no part left cannot be duplicated), *no*: none does (greyed with the
/// reason, or not in its menu).
fn node_table() -> String {
    use std::collections::BTreeMap;
    let columns = ["Rename", "Duplicate", "Move earlier", "Copy", "Paste values", "Delete"];
    let mut rows: BTreeMap<String, Vec<[bool; 6]>> = BTreeMap::new();
    let mut sessions = vec![lifeboat(), tunnel(), Session::default()];
    execute(&mut sessions[2], "parameter.add", json!({"name": "U", "value": "30 m/s"})).unwrap();
    for s in &sessions {
        let st = State::of(s);
        for path in paths(&s.case) {
            let Some(list) = actions(&s.case, &path, st) else { continue };
            // folders and groups have no default action; leave them out
            if !list.iter().any(|a| a.role == Role::Default) {
                continue;
            }
            let Some(word) = fluidcraft_api::nodeactions::node_word(&s.case, &path) else { continue };
            let on = |role: Role| list.iter().any(|a| a.role == role && a.enabled);
            // Move earlier is in the menu of a node that can move, and greyed on the first only
            let moves = list.iter().any(|a| a.label == "Move earlier");
            rows.entry(word).or_default().push([on(Role::Rename), on(Role::Duplicate), moves, on(Role::Copy), on(Role::PasteValues), on(Role::Delete)]);
        }
    }
    let word = |v: &[[bool; 6]], i: usize| match v.iter().filter(|r| r[i]).count() {
        0 => "no",
        n if n == v.len() => "yes",
        _ => "some",
    };
    let mut t = format!("| Node | {} |\n|---|{}\n", columns.join(" | "), "---|".repeat(columns.len()));
    for (w, v) in &rows {
        let cells: Vec<&str> = (0..columns.len()).map(|i| word(v, i)).collect();
        t += &format!("| {w} | {} |\n", cells.join(" | "));
    }
    t
}

#[test]
fn the_guides_table_of_what_each_node_can_do_is_what_the_menus_offer() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/user-guide.md");
    // on Windows git ends the guide's lines with two characters
    let guide = std::fs::read_to_string(&path).unwrap().replace("\r\n", "\n");
    let (a, b) = (guide.find(TABLE_START).expect("the guide has no node table: add the start marker"), guide.find(TABLE_END).expect("the guide's node table has no end marker"));
    let table = node_table();
    let want = format!("{TABLE_START}\n\n{table}\n{TABLE_END}");
    if std::env::var_os("UPDATE_GUIDE").is_some() {
        std::fs::write(&path, format!("{}{want}{}", &guide[..a], &guide[b + TABLE_END.len()..])).unwrap();
        return;
    }
    let have = &guide[a..b + TABLE_END.len()];
    assert_eq!(have, want, "docs/user-guide.md's table of what each node can do differs from the menus: run `UPDATE_GUIDE=1 cargo test -p fluidcraft-api --test node_actions the_guides_table` and commit it");
}

/// A physics' menu has Models…: the Models window of Studio, whose choices an agent reads with
/// physics.choices.
#[test]
fn a_physics_menu_has_a_models_window() {
    let s = Session::default();
    let st = State::of(&s);
    let name = s.case.setup.physics.get(0).unwrap().name.clone();
    let a = actions(&s.case, &format!("physics/{name}"), st).unwrap().into_iter().find(|a| a.label == "Models…").expect("Models…");
    assert_eq!((a.command.as_deref(), a.studio, a.enabled), (Some("physics.choices"), Some("models"), true));
    assert_eq!(a.params, Some(json!({ "name": name })));
    check_every_menu(s);
}
