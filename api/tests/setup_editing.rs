//! Editing a case's setup as a STAR-CCM+ or Fluent user expects, through the command layer that
//! Studio's tree and an agent both use: a boundary changed to another type keeps sensible values,
//! a boundary's conditions copy onto others, parts go into regions, and a rename follows
//! everywhere.

use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::{Boundary, BoundaryKind, InletGiven};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {e:?}")).json
}

fn boundary(s: &Session, name: &str) -> Boundary {
    s.case.setup.regions.get(0).unwrap().boundaries.by_name(name).unwrap_or_else(|| panic!("no boundary {name}")).clone()
}

/// SET-09: a new type starts from the boundary's own last values of that type, another inlet of
/// the region, the physics' initial velocity or the tunnel's speed, and says which.
#[test]
fn a_boundary_changed_to_another_type_keeps_sensible_values() {
    let mut s = Session::default();
    ok(&mut s, "case.set", json!({"speed": 40.0}));
    let schema = fluidcraft_api::commands::find("boundary.type").expect("a command").input_schema().to_string();
    assert!(schema.contains("slip_wall") && schema.contains("free_stream"), "{schema}");

    // the outlet made an inlet: the tunnel inlet's 40 m/s, coming into the tunnel through +X
    let r = ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Outlet", "type": "inlet"}));
    assert_eq!(boundary(&s, "Outlet").kind, BoundaryKind::inlet(40.0, [-1.0, 0.0, 0.0]));
    let why = &r["changes"][0];
    assert_eq!((why["field"].as_str(), why["value"].as_str()), (Some("Inlet velocity"), Some("40 m/s along \u{2212}X")), "{r}");
    assert!(why["reason"].as_str().unwrap().starts_with("inlet \"Inlet\" of the region"), "{why}");
    let undo = ok(&mut s, "case.undo", json!({}));
    assert_eq!(undo["undone"], "make boundary \"Outlet\" an inlet", "{undo}");
    assert_eq!(boundary(&s, "Outlet").kind, BoundaryKind::Outlet { pressure: 0.0 });

    // the inlet made a wall and back: its own speed and direction, not 1 m/s along +X
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 40.0, "direction": [1.0, 0.0, 0.1]}}));
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "wall"}));
    assert_eq!(boundary(&s, "Inlet").kind, BoundaryKind::Wall { slip: false });
    let r = ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "inlet"}));
    assert_eq!(boundary(&s, "Inlet").kind, BoundaryKind::inlet(40.0, [1.0, 0.0, 0.1]));
    assert_eq!(r["changes"][0]["reason"], "the boundary's own last inlet values");

    // with no inlet left and the flow starting at rest: the tunnel's speed along +X
    ok(&mut s, "physics.set", json!({"name": "Fluid", "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}));
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "slip_wall"}));
    let r = ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Part surface", "type": "inlet"}));
    assert_eq!(r["changes"][0]["reason"], "the case's speed", "{r}");
    assert!(matches!(boundary(&s, "Part surface").kind, BoundaryKind::Inlet { speed: 40.0, given: InletGiven::SpeedAndDirection, .. }));

    // what is refused
    let e = execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Inlet", "type": "valve"})).unwrap_err();
    assert_eq!(e.code, "bad_params");
    assert!(execute(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Nope", "type": "wall"})).unwrap_err().message.contains("Nope"));
}

/// SET-10: one boundary's conditions copy onto several others in one step: its type and values,
/// heat and wall roughness among them. They keep their names and surfaces, and the values of
/// their own type for a change back.
#[test]
fn a_boundarys_conditions_copy_onto_several_in_one_undo_step() {
    let mut s = Session::default();
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    ok(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": "Part surface", "roughness": {"type": "sand_grain", "height": 1e-4}}));
    ok(&mut s, "boundary.thermal", json!({"region": "Tunnel", "name": "Part surface", "thermal": {"type": "temperature", "value": 350.0}}));
    ok(&mut s, "boundary.contact_angle", json!({"region": "Tunnel", "name": "Part surface", "angle": 70.0}));
    let sides = ["Tunnel sides +Z", "Tunnel sides \u{2212}Z"];
    let before: Vec<Boundary> = sides.iter().map(|n| boundary(&s, n)).collect();
    let r = ok(&mut s, "boundary.copy_conditions", json!({"region": "Tunnel", "from": "Part surface", "to": sides}));
    assert_eq!(r["node"], "regions/Tunnel/Tunnel sides +Z", "{r}");
    let part = boundary(&s, "Part surface");
    assert!(part.roughness.is_some() && part.thermal.is_some() && part.contact_angle == Some(70.0));
    for (n, b) in sides.iter().zip(&before) {
        let now = boundary(&s, n);
        assert_eq!((&now.kind, now.roughness, now.thermal, now.contact_angle), (&part.kind, part.roughness, part.thermal, part.contact_angle), "{n}");
        assert_eq!((&now.name, &now.surfaces), (&b.name, &b.surfaces), "{n} keeps its name and surfaces");
    }
    let undo = ok(&mut s, "case.undo", json!({}));
    assert_eq!(undo["undone"], "copy the conditions of boundary \"Part surface\" to 2 boundaries", "{undo}");
    for (n, b) in sides.iter().zip(&before) {
        assert_eq!(&boundary(&s, n), b, "{n}: one undo step");
    }

    // an outlet given an inlet's conditions gets its own pressure back when made an outlet again;
    // the command's old id still runs, for scripts and journals written with it
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "kind": {"type": "outlet", "pressure": 120.0}}));
    ok(&mut s, "boundary.copy", json!({"region": "Tunnel", "from": "Inlet", "to": ["Outlet"]}));
    assert_eq!(boundary(&s, "Outlet").kind, boundary(&s, "Inlet").kind);
    let r = ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Outlet", "type": "outlet"}));
    assert_eq!(boundary(&s, "Outlet").kind, BoundaryKind::Outlet { pressure: 120.0 });
    assert_eq!(r["changes"][0]["reason"], "the boundary's own last outlet values", "{r}");

    // what is refused
    for (to, why) in [(json!([]), "name one or more"), (json!(["Outlet", "Outlet"]), "named twice"), (json!(["Nope"]), "Nope"), (json!(["Inlet"]), "come from")] {
        let e = execute(&mut s, "boundary.copy_conditions", json!({"region": "Tunnel", "from": "Inlet", "to": to})).unwrap_err();
        assert!(e.message.contains(why), "{to}: {e:?}");
    }
}

fn lifeboat() -> Session {
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": "/nonexistent/hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0});
    ok(&mut s, "template.apply", json!({"inputs": inputs}));
    s
}

/// SET-17: a new region, and parts assigned to it, each one undo step: the part's surfaces
/// leave the boundaries they were in and become boundaries of the region, keeping their
/// conditions.
#[test]
fn parts_assigned_to_a_new_region_take_their_boundaries_along() {
    let mut s = lifeboat();
    let schema = fluidcraft_api::commands::find("parts.assign").expect("a command").input_schema().to_string();
    assert!(schema.contains("per_surface") && schema.contains("one"), "{schema}");
    let r = ok(&mut s, "region.add", json!({"name": "Inner"}));
    assert_eq!(r["node"], "regions/Inner");
    let inner = s.case.setup.regions.by_name("Inner").unwrap().clone();
    assert_eq!((inner.physics.as_str(), inner.boundaries.len()), (s.case.setup.regions.get(0).unwrap().physics.as_str(), 1));
    assert!(s.case.issues().iter().any(|i| i.rule == "region.not_run" && i.node.0 == "regions/Inner"), "{:?}", s.case.issues());
    let undo = ok(&mut s, "case.undo", json!({}));
    assert_eq!(undo["undone"], "add region \"Inner\"", "{undo}");
    assert!(s.case.setup.regions.by_name("Inner").is_none());

    // the hull to a region of its own, made on the way, in one boundary named after it
    let before = s.case.setup.clone();
    let hull = before.regions.by_name("Sea").unwrap().boundaries.iter().find(|b| b.surfaces.iter().any(|x| x.starts_with("Hull/"))).expect("the hull's boundary").clone();
    let r = ok(&mut s, "parts.assign", json!({"parts": ["Hull"], "region": "Hull region", "boundaries": "one"}));
    assert_eq!(r["node"], "regions/Hull region", "{r}");
    let sea = s.case.setup.regions.by_name("Sea").unwrap();
    assert!(sea.boundaries.iter().all(|b| b.surfaces.iter().all(|x| !x.starts_with("Hull/"))), "the sea has no hull surface left");
    let region = s.case.setup.regions.by_name("Hull region").unwrap();
    assert_eq!(region.physics, sea.physics, "the physics of the region the hull was in");
    let b = region.boundaries.by_name("Hull").unwrap();
    assert_eq!((&b.surfaces, &b.kind), (&hull.surfaces, &hull.kind), "its surfaces, with the conditions they had");
    assert_eq!(s.case.setup.parts_in("Hull region"), ["Hull"]);
    let undo = ok(&mut s, "case.undo", json!({}));
    assert_eq!(undo["undone"], "assign part \"Hull\" to region \"Hull region\"", "{undo}");
    assert_eq!(s.case.setup, before, "one undo step");

    // what is refused
    let e = execute(&mut s, "parts.assign", json!({"parts": ["Hull"], "region": "Inner", "boundaries": "some"})).unwrap_err();
    assert_eq!(e.code, "bad_params");
    assert!(execute(&mut s, "parts.assign", json!({"parts": ["Keel"], "region": "Sea"})).unwrap_err().message.contains("Keel"));
}

/// SET-20: renaming a setup part, a boundary or a region follows its references outside the
/// setup too (reports, scenes, the parameter study, mesh controls, bound numbers, accepted
/// deviations), in one undo step, through the one rename every rename command uses.
#[test]
fn renames_follow_into_reports_scenes_studies_and_bindings() {
    let mut s = lifeboat();
    ok(&mut s, "report.add", json!({"report": {"name": "Hull drag", "type": "force", "direction": [1, 0, 0], "surfaces": ["Hull/*"]}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Top force", "type": "force", "direction": [0, 0, 1], "surfaces": ["Top"]}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Top speed", "type": "volume", "statistic": "maximum", "field": "Velocity", "parts": ["Sea"]}}));
    ok(&mut s, "plot.add", json!({"type": "histogram", "name": "Speeds", "field": "Velocity", "parts": ["Sea"], "bins": 8}));
    let scene = json!({"name": "On the hull", "type": "field", "displayers": [
        {"name": "Hull", "shape": {"type": "surfaces", "names": ["Hull/surface", "Top"]}, "color": {"type": "field", "field": {"name": "Pressure"}}}]});
    ok(&mut s, "scene.add", json!({"scene": scene}));
    let names = |s: &Session| match &s.case.scenes.by_name("On the hull").unwrap().kind {
        fluidcraft::case::SceneKind::Field(f) => f.displayers[0].surface_names().iter().map(|n| n.to_string()).collect::<Vec<_>>(),
        _ => unreachable!(),
    };
    // (the command puts a boundary's surfaces in place of its name; a case file may have the name)
    assert_eq!(names(&s), ["Hull/surface", "domain/z+"]);
    let i = s.case.scenes.find("On the hull").unwrap();
    if let fluidcraft::case::SceneKind::Field(f) = &mut s.case.scenes.0[i].kind {
        f.displayers[0].surface_names_mut().unwrap()[1] = "Top".into();
    }
    ok(&mut s, "mesh.add", json!({"mesh": {"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0, "prism_layers": 3}}));
    // (a sea's mesh takes its sizes from its plan: the control is put in by hand)
    let i = s.case.meshes.find("Auto").unwrap();
    if let fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { controls, .. } } = &mut s.case.meshes.0[i].kind {
        controls.surfaces.push(fluidcraft::case::SurfaceControl { name: "Hull cells".into(), surfaces: vec!["Hull/*".into()], ..Default::default() });
    }
    ok(&mut s, "parameter.add", json!({"name": "p_top", "value": "120 Pa"}));
    ok(&mut s, "value.bind", json!({"node": "regions/Sea/Top", "field": "pressure", "expression": "${p_top}"}));
    s.case.study.variables.push(fluidcraft::study::Variable { target: "Hull/scale".into(), values: vec![] });
    s.case.accepted.push(fluidcraft_advisor::Accepted { rule: "bp.test".into(), node: fluidcraft_case::NodePath::from("regions/Sea/Top"), reason: "test".into() });

    // the part the report is on
    let r = ok(&mut s, "setup.rename", json!({"kind": "part", "name": "Hull", "new_name": "Boat hull"}));
    assert_eq!(r["node"], "geometry/Boat hull");
    assert_eq!(s.case.reports.by_name("Hull drag").unwrap().surfaces, ["Boat hull/*"]);
    assert_eq!(names(&s), ["Boat hull/surface", "Top"]);
    assert_eq!(s.case.study.variables[0].target, "Boat hull/scale");
    let controls = |s: &Session| match &s.case.meshes.by_name("Auto").unwrap().kind {
        fluidcraft::case::MeshKind::Polyhedral { source: fluidcraft::case::PolySource::Automated { controls, .. } } => controls.surfaces[0].surfaces.clone(),
        _ => unreachable!(),
    };
    assert_eq!(controls(&s), ["Boat hull/*"]);
    assert_eq!(s.case.setup.bodies.get(0).unwrap().surfaces, ["Boat hull/surface"], "the setup's own references too");
    assert!(s.case.issues().iter().all(|i| i.node.0 != "reports/Hull drag"), "{:?}", s.case.issues());

    // a boundary, by its name, and the numbers bound on it
    ok(&mut s, "setup.rename", json!({"kind": "boundary", "region": "Sea", "name": "Top", "new_name": "Sky"}));
    assert_eq!(names(&s), ["Boat hull/surface", "Sky"]);
    assert_eq!(s.case.reports.by_name("Top force").unwrap().surfaces, ["Sky"]);
    assert_eq!(s.case.bindings[0].node, "regions/Sea/Sky");
    assert_eq!(s.case.accepted[0].node.0, "regions/Sea/Sky");

    // a region: what is under it moves with it
    ok(&mut s, "setup.rename", json!({"kind": "region", "name": "Sea", "new_name": "Ocean"}));
    assert_eq!(s.case.bindings[0].node, "regions/Ocean/Sky");
    assert_eq!(s.case.accepted[0].node.0, "regions/Ocean/Sky");
    // and what is taken over the whole of it, which is no unknown part
    assert_eq!(s.case.reports.by_name("Top speed").unwrap().parts(), ["Ocean"]);
    assert_eq!(s.case.monitors.by_name("Speeds").unwrap().histogram.as_ref().unwrap().parts, ["Ocean"]);
    let on_report = |s: &Session| s.case.issues().into_iter().filter(|i| i.node.0 == "reports/Top speed").map(|i| i.message).collect::<Vec<_>>();
    assert!(on_report(&s).is_empty(), "{:?}", on_report(&s));
    ok(&mut s, "object.patch", json!({"kind": "report", "name": "Top speed", "path": "/parts", "value": ["Sky"]}));
    assert!(on_report(&s).concat().contains("no region, solid or derived part with cells in it called \"Sky\""), "{:?}", on_report(&s));
    ok(&mut s, "case.undo", json!({}));

    // each rename is one undo step
    ok(&mut s, "case.undo", json!({}));
    ok(&mut s, "case.undo", json!({}));
    assert_eq!((names(&s), s.case.bindings[0].node.as_str()), (vec!["Boat hull/surface".to_string(), "Top".to_string()], "regions/Sea/Top"));
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(s.case.reports.by_name("Hull drag").unwrap().surfaces, ["Hull/*"]);
    assert_eq!(controls(&s), ["Hull/*"]);
}

/// A wind tunnel's part renamed takes the scenes along too, by either command.
#[test]
fn a_wind_tunnels_part_renamed_takes_its_scenes_along() {
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.2}}));
    let scene = json!({"name": "Ball scene", "type": "field", "displayers": [
        {"name": "Ball", "shape": {"type": "surfaces", "names": ["Ball/Surface", "Ball"]}, "color": {"type": "field", "field": {"name": "Pressure"}}}]});
    ok(&mut s, "scene.add", json!({"scene": scene}));
    let names = |s: &Session| match &s.case.scenes.by_name("Ball scene").unwrap().kind {
        fluidcraft::case::SceneKind::Field(f) => f.displayers[0].surface_names().iter().map(|n| n.to_string()).collect::<Vec<_>>(),
        _ => unreachable!(),
    };
    ok(&mut s, "parts.rename", json!({"name": "Ball", "new_name": "Sphere"}));
    assert_eq!(names(&s), ["Sphere/Surface", "Sphere"], "a lattice names a part's surfaces by the part");
    ok(&mut s, "setup.rename", json!({"kind": "part", "name": "Sphere", "new_name": "Globe"}));
    assert!(s.case.tunnel.parts.iter().any(|p| p.name == "Globe"), "the tunnel's part is renamed with its setup part");
    assert!(s.case.setup.parts.find("Globe").is_some());
    assert_eq!(names(&s), ["Globe/Surface", "Globe"]);
    assert!(s.case.issues().iter().all(|i| !i.is_error()), "{:?}", s.case.issues());
}

/// A wind tunnel whose region has a name of your own is still a wind tunnel: its inlet has the
/// tunnel's speed, and the parts that come and go are on its wall.
#[test]
fn a_wind_tunnel_you_renamed_follows_its_speed_and_its_parts() {
    use fluidcraft_case::setup::BoundaryKind;
    let mut s = Session::default();
    ok(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.05}}));
    ok(&mut s, "setup.rename", json!({"kind": "region", "name": "Tunnel", "new_name": "Air around the ball"}));
    let region = |s: &Session| s.case.setup.regions.by_name("Air around the ball").unwrap().clone();
    let speed = |s: &Session| match region(s).boundaries.by_name("Inlet").unwrap().kind {
        BoundaryKind::Inlet { speed, .. } => speed,
        _ => unreachable!(),
    };
    let wall = |s: &Session| region(s).boundaries.by_name("Part surface").unwrap().surfaces.clone();
    ok(&mut s, "case.set", json!({"speed": 22.0}));
    assert_eq!((s.case.tunnel.speed, speed(&s)), (22.0, 22.0));
    ok(&mut s, "parts.add", json!({"name": "Mast", "source": {"type": "cylinder", "radius": 0.01, "length": 0.3, "axis": "z"}}));
    assert_eq!(wall(&s), ["Ball/Surface", "Mast/Side", "Mast/Bottom", "Mast/Top"]);
    ok(&mut s, "parts.delete", json!({"name": "Ball"}));
    assert_eq!(wall(&s), ["Mast/Side", "Mast/Bottom", "Mast/Top"]);
    assert!(s.case.issues().iter().all(|i| !i.is_error()), "{:?}", s.case.issues());
    // also when the case is opened again
    let file = std::env::temp_dir().join(format!("fluidcraft-renamed-tunnel-{}.fluidcraft.toml", std::process::id()));
    ok(&mut s, "case.save", json!({"path": file}));
    let mut s = Session::default();
    ok(&mut s, "case.open", json!({"path": file}));
    ok(&mut s, "case.set", json!({"speed": 30.0}));
    assert_eq!((speed(&s), wall(&s).len(), s.case.setup.regions.len()), (30.0, 3, 1));
    let _ = std::fs::remove_file(&file);
}

/// SET-24: a start from the inlets or from expressions of x, y, z, with an initial pressure (that
/// may follow a parameter) and turbulence, and a region's own start; each an undo step.
#[test]
fn initial_conditions_take_the_inlets_expressions_pressure_turbulence_and_regions() {
    use fluidcraft_case::setup::{Initial, StartTurbulence};
    let mut s = Session::default();
    for id in ["initial.set", "region.initial"] {
        assert!(fluidcraft_api::commands::find(id).is_some(), "{id}");
    }
    let schema = fluidcraft_api::commands::find("physics.set").unwrap().input_schema().to_string();
    assert!(schema.contains("from_inlets") && schema.contains("field"), "{schema}");
    let physics = |s: &Session| s.case.setup.physics.get(0).unwrap().clone();
    let undo = |s: &mut Session| ok(s, "case.undo", json!({}))["undone"].as_str().unwrap().to_string();

    ok(&mut s, "physics.set", json!({"name": "Fluid", "initial": {"type": "from_inlets"}}));
    assert_eq!(physics(&s).initial, Initial::FromInlets);
    assert!(!ok(&mut s, "case.check", json!({})).to_string().contains("initial.no_inlet"), "the tunnel has an inlet");
    let r = ok(&mut s, "initial.set", json!({"physics": "Fluid", "pressure": 120.0, "turbulence": {"intensity": 0.02, "viscosity_ratio": 5.0}}));
    assert!(r["issues"].is_array(), "{r}");
    assert_eq!((physics(&s).initial_pressure, physics(&s).initial_turbulence), (120.0, Some(StartTurbulence { intensity: 0.02, viscosity_ratio: 5.0 })));
    assert_eq!(undo(&mut s), "change the initial conditions of physics \"Fluid\"");
    assert_eq!(physics(&s).initial_pressure, 0.0);
    // the pressure follows a parameter
    ok(&mut s, "parameter.add", json!({"name": "p0", "value": "2 kPa"}));
    ok(&mut s, "value.bind", json!({"node": "physics/Fluid", "field": "initial_pressure", "expression": "${p0}"}));
    assert_eq!(physics(&s).initial_pressure, 2000.0);
    let e = execute(&mut s, "value.bind", json!({"node": "physics/Fluid", "field": "initial_pressure", "expression": "3 m/s"})).unwrap_err();
    assert!(e.message.contains("pressure"), "{}", e.message);

    // expressions that do not read change nothing
    let before = s.case.setup.clone();
    let e = execute(&mut s, "initial.set", json!({"physics": "Fluid", "initial": {"type": "field", "velocity": ["2 * z", "0", "0"]}})).unwrap_err();
    assert!(e.code == "bad_params" && e.message.contains("is a length"), "{e:?}");
    assert!(execute(&mut s, "initial.set", json!({"physics": "Fluid", "turbulence": {"intensity": 0.02, "viscosity_ratio": 0.0}})).is_err());
    assert_eq!(s.case.setup, before);

    // a region's own start, and its physics' again
    let own = json!({"type": "field", "velocity": ["10 m/s * z / 2 m", "0", "0"]});
    ok(&mut s, "region.initial", json!({"region": "Tunnel", "initial": own}));
    assert!(matches!(&s.case.setup.regions.get(0).unwrap().initial, Some(Initial::Field { velocity }) if velocity[0] == "10 m/s * z / 2 m"));
    ok(&mut s, "region.initial", json!({"region": "Tunnel"}));
    assert_eq!(s.case.setup.regions.get(0).unwrap().initial, None);
    assert_eq!(undo(&mut s), "start region \"Tunnel\" as its physics");
    assert_eq!(undo(&mut s), "give region \"Tunnel\" initial conditions of its own");
    assert_eq!(s.case.setup.regions.get(0).unwrap().initial, None);
}

/// SET-09, SET-10 and SET-17 in the menus (the node-actions list every tree menu and
/// `node.actions` take): a boundary's Type runs boundary.type, Copy conditions to… is Studio's
/// dialog for boundary.copy_conditions, the Regions folder adds a region at once and assigns
/// parts, and a part's Assign to region… takes the region to fill.
#[test]
fn the_menus_offer_new_region_assign_to_region_type_and_copy_conditions() {
    let mut s = Session::default();
    let actions = |s: &mut Session, path: &str| ok(s, "node.actions", json!({ "path": path }))["actions"].as_array().unwrap().clone();
    let entry = |list: &[Value], label: &str| list.iter().find(|a| a["label"] == label).cloned().unwrap_or_else(|| panic!("no {label} in {list:?}"));
    let outlet = actions(&mut s, "regions/Tunnel/Outlet");
    let to_inlet = entry(entry(&outlet, "Type")["items"].as_array().unwrap(), "Inlet (velocity)");
    assert_eq!((&to_inlet["command"], &to_inlet["params"]), (&json!("boundary.type"), &json!({"region": "Tunnel", "name": "Outlet", "type": "inlet"})));
    let copy = entry(&outlet, "Copy conditions to…");
    assert_eq!((&copy["command"], &copy["studio"], copy["enabled"].as_bool()), (&json!("boundary.copy_conditions"), &json!("copy_conditions"), Some(true)), "{copy}");
    let regions = actions(&mut s, "regions");
    let new = entry(&regions, "New region");
    assert_eq!((&new["role"], &new["command"], &new["params"]), (&json!("new"), &json!("region.add"), &json!({"name": "Region"})));
    let assign = entry(&regions, "Assign parts to a region…");
    assert_eq!((&assign["command"], &assign["studio"], assign["params"].is_null()), (&json!("parts.assign"), &json!("assign_parts"), true), "{assign}");
    assert_eq!(entry(&actions(&mut s, "geometry"), "Assign parts to a region…")["studio"], "assign_parts");
    // the part's entry, with the region filled in as Studio's dialog does
    let part = s.case.setup.parts.get(0).unwrap().name.clone();
    let a = entry(&actions(&mut s, &format!("geometry/{part}")), "Assign to region…");
    assert_eq!((&a["params"], &a["fill"]), (&json!({ "parts": [part] }), &json!("region")), "{a}");
    let mut p = a["params"].clone();
    p["region"] = json!("Around the part");
    assert_eq!(ok(&mut s, "parts.assign", p)["node"], "regions/Around the part");
    // a boundary with no other in its region says why it cannot copy
    ok(&mut s, "region.add", json!({"name": "Inner"}));
    let copy = entry(&actions(&mut s, "regions/Inner/Domain sides"), "Copy conditions to…");
    assert_eq!((copy["enabled"].as_bool(), copy["why_not"].as_str()), (Some(false), Some("The region has no other boundary")), "{copy}");
}

#[test]
fn setup_duplicate_puts_the_copy_after_the_original_and_setup_move_moves_it() {
    let mut s = Session::default();
    ok(&mut s, "boundary.add", json!({"region": "Tunnel", "boundary": {"name": "Hull", "surfaces": [], "type": "wall", "slip": false}}));
    let names = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect::<Vec<_>>();
    let n = names(&s).len();
    // the copy of the first boundary comes right after it, with no surfaces
    let first = names(&s)[0].clone();
    let r = ok(&mut s, "setup.duplicate", json!({"kind": "boundary", "name": first, "region": "Tunnel"}));
    assert_eq!(names(&s).len(), n + 1);
    assert_eq!(names(&s)[1], format!("{first} copy"), "{r}");
    assert!(boundary(&s, &format!("{first} copy")).surfaces.is_empty());
    assert_eq!(r["name"], format!("{first} copy"));
    // again: the next free name
    ok(&mut s, "setup.duplicate", json!({"kind": "boundary", "name": first, "region": "Tunnel"}));
    assert_eq!(names(&s)[1], format!("{first} copy 2"));
    let u = ok(&mut s, "case.undo", json!({}));
    assert!(u["undone"].as_str().unwrap().starts_with("duplicate boundary"), "{u}");
    // a region and a part are duplicable now
    ok(&mut s, "setup.duplicate", json!({"kind": "region", "name": "Tunnel"}));
    assert_eq!(s.case.setup.regions.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(), ["Tunnel", "Tunnel copy"]);
    assert!(s.case.setup.regions.get(1).unwrap().boundaries.iter().all(|b| b.surfaces.is_empty()));
    // move
    ok(&mut s, "setup.move", json!({"kind": "boundary", "name": "Hull", "region": "Tunnel", "by": -1}));
    let i = names(&s).iter().position(|x| x == "Hull").unwrap();
    ok(&mut s, "setup.move", json!({"kind": "boundary", "name": "Hull", "region": "Tunnel", "by": 1}));
    assert_eq!(names(&s).iter().position(|x| x == "Hull").unwrap(), i + 1);
    let e = execute(&mut s, "setup.move", json!({"kind": "region", "name": "Tunnel", "by": -1})).unwrap_err();
    assert!(e.message.contains("first in its list"), "{e}");
    let e = execute(&mut s, "setup.duplicate", json!({"kind": "boundary", "name": "Nope", "region": "Tunnel"})).unwrap_err();
    assert!(e.message.contains("Nope"), "{e}");
}

#[test]
fn a_regions_domain_takes_the_sides_by_axis_and_the_old_words_too() {
    let mut s = Session::default();
    let region = s.case.setup.regions.get(0).unwrap().name.clone();
    let sides = |s: &Session| s.case.setup.regions.get(0).unwrap().domain.sides();
    // the new keys: the side of the box towards -X, +X, -Y, +Y, -Z, +Z
    ok(&mut s, "region.set", json!({"name": region, "domain": {"minus_x": 2.0, "plus_x": 4.0, "minus_y": 1.0, "plus_y": 1.5, "minus_z": 0.5, "plus_z": 3.0}}));
    assert_eq!(sides(&s), [2.0, 4.0, 1.0, 1.5, 0.5, 3.0]);
    // the keys of the case file's own, and the words a domain was once given in
    ok(&mut s, "region.set", json!({"name": region, "domain": {"x_min": 1.0, "x_max": 2.0, "y_min": 3.0, "y_max": 4.0, "z_min": 5.0, "z_max": 6.0}}));
    assert_eq!(sides(&s), [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
    ok(&mut s, "region.set", json!({"name": region, "domain": {"upstream": 2.0, "downstream": 7.0, "sides": 1.0, "above": 3.0, "below": 0.5}}));
    assert_eq!(sides(&s), [2.0, 7.0, 1.0, 1.0, 0.5, 3.0]);
}
