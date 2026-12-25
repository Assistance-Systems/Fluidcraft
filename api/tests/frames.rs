//! Local coordinate systems (SET-26, FF-05): cylindrical frames, directions written in a frame, parts
//! placed in one, and the frame lists the pickers and expressions read, all through the command layer.

use fluidcraft_api::nodeactions::{actions, Role, State};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::setup::FrameKind;
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {e:?}")).json
}

fn near(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() < 1e-9)
}

#[test]
fn the_frames_folder_offers_both_kinds_and_each_makes_its_frame() {
    let mut s = Session::default();
    let st = State::of(&s);
    let list = actions(&s.case, "frames", st).expect("a menu");
    let news: Vec<&str> = list.iter().filter(|a| a.role == Role::New).map(|a| a.label.as_str()).collect();
    assert_eq!(news, ["New Cartesian frame", "New cylindrical frame"]);
    for a in list.iter().filter(|a| a.role == Role::New) {
        ok(&mut s, a.command.as_deref().unwrap(), a.params.clone().unwrap());
    }
    let kinds: Vec<(String, FrameKind)> = s.case.setup.frames.iter().map(|f| (f.name.clone(), f.kind)).collect();
    assert!(kinds.contains(&("Frame".to_string(), FrameKind::Cartesian)), "{kinds:?}");
    assert!(kinds.contains(&("Cylindrical frame".to_string(), FrameKind::Cylindrical)), "{kinds:?}");
}

#[test]
fn a_frame_changes_kind_and_old_frames_open_as_cartesian() {
    let mut s = Session::default();
    ok(&mut s, "frame.add", json!({"frame": {"name": "Old", "origin": [0, 0, 0], "x": [1, 0, 0], "z": [0, 0, 1]}}));
    assert_eq!(s.case.setup.frames.by_name("Old").unwrap().kind, FrameKind::Cartesian);
    let mut f = serde_json::to_value(s.case.setup.frames.by_name("Old").unwrap()).unwrap();
    f["kind"] = json!("cylindrical");
    ok(&mut s, "frame.set", json!({"frame": f}));
    assert_eq!(s.case.setup.frames.by_name("Old").unwrap().kind, FrameKind::Cylindrical);
    ok(&mut s, "case.undo", json!({}));
    assert_eq!(s.case.setup.frames.by_name("Old").unwrap().kind, FrameKind::Cartesian);
    let schema = fluidcraft_api::commands::find("frame.add").expect("a command").input_schema().to_string();
    assert!(schema.contains("cylindrical"), "{schema}");
}

#[test]
fn an_inlet_direction_in_a_frame_is_resolved_when_a_run_is_made_and_a_rename_follows() {
    let mut s = Session::default();
    ok(&mut s, "case.set", json!({"speed": 10.0}));
    ok(&mut s, "frame.add", json!({"frame": {"name": "Duct", "origin": [0, 0, 0], "x": [0, 1, 0], "z": [0, 0, 1]}}));
    let schema = fluidcraft_api::commands::find("boundary.direction_frame").expect("a command").input_schema().to_string();
    assert!(schema.contains("frame"), "{schema}");
    let r = execute(&mut s, "boundary.direction_frame", json!({"region": "Tunnel", "name": "Inlet", "frame": "Nowhere"}));
    assert!(r.unwrap_err().to_string().contains("no frame named"));
    ok(&mut s, "boundary.direction_frame", json!({"region": "Tunnel", "name": "Inlet", "frame": "Duct"}));
    let inlet = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().clone();
    assert_eq!(inlet(&s).direction_frame.as_deref(), Some("Duct"));

    // the run is made from the lab direction: along the duct's X, which is the lab Y
    let mut run = s.case.clone();
    assert!(run.resolve_frames().is_empty());
    assert!(near(inlet_dir(&run), [0.0, 1.0, 0.0]), "{:?}", inlet_dir(&run));
    assert_eq!(s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().direction_frame.as_deref(), Some("Duct"));

    // a rename follows: the inlet, a field function naming it in quotes, a part placed in it
    ok(&mut s, "field_function.add", json!({"function": {"name": "Swirl", "expression": "tangential($Velocity, \"Duct\")", "unit": "m/s"}}));
    ok(&mut s, "setup.rename", json!({"kind": "frame", "name": "Duct", "new_name": "Pipe"}));
    assert_eq!(inlet(&s).direction_frame.as_deref(), Some("Pipe"));
    assert_eq!(s.case.field_functions.by_name("Swirl").unwrap().expression, "tangential($Velocity, \"Pipe\")");
    // the case check names a frame that is gone
    ok(&mut s, "setup.delete", json!({"kind": "frame", "name": "Pipe"}));
    let issues = ok(&mut s, "case.check", json!({}));
    assert!(issues.to_string().contains("no frame named"), "{issues}");
}

fn inlet_dir(c: &fluidcraft::case::Case) -> [f64; 3] {
    c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().inflow_direction().unwrap()
}

#[test]
fn the_functions_the_scenes_read_carry_the_frames() {
    let mut s = Session::default();
    ok(&mut s, "frame.add", json!({"frame": {"name": "Prop", "kind": "cylindrical", "origin": [0, 0, 0], "x": [1, 0, 0], "z": [0, 0, 1]}}));
    let f = fluidcraft_api::scenes::functions(&s.case);
    let (_, frames) = fluidcraft_post::expr::split_frames(&f);
    assert!(frames.iter().any(|x| x.name == "Prop" && x.kind == FrameKind::Cylindrical), "{frames:?}");
}

/// A part placed in a frame stands where the frame puts it before the run too: in the size of the case's part, which the
/// lattice and what it costs are worked out from, in what the scenes draw and in the box a mesh is made from. It follows
/// the frame when that is moved.
#[test]
fn a_part_in_a_frame_is_measured_drawn_and_meshed_where_the_frame_puts_it() {
    let mut s = Session::default();
    let part = |name: &str, translate: [f64; 3], frame: Option<&str>| json!({"name": name, "source": {"type": "box", "size": [1, 1, 1]}, "placement": {"translate": translate, "frame": frame}});
    let site = |x: f64| json!({"frame": {"name": "Site", "origin": [x, 0, 0], "x": [0, 1, 0], "z": [0, 0, 1]}});
    // the frame first: a case with only a frame in it still takes parts
    ok(&mut s, "frame.add", site(5.0));
    ok(&mut s, "parts.add", part("First", [0.0; 3], None));
    let e = execute(&mut s, "parts.add", part("Second", [3.0, 0.0, 0.0], Some("Nowhere"))).unwrap_err().to_string();
    assert!(e.contains("no frame named"), "{e}");
    ok(&mut s, "parts.add", part("Second", [3.0, 0.0, 0.0], Some("Site")));

    // the same case with the second part placed in the lab
    let mut lab = Session::default();
    ok(&mut lab, "parts.add", part("First", [0.0; 3], None));
    ok(&mut lab, "parts.add", part("Second", [5.0, 3.0, 0.0], None));

    let extents = |s: &Session| {
        let drawn = fluidcraft_api::scenes::part_geometry(&s.case);
        let points = drawn.iter().flat_map(|g| g.triangles.iter().flatten().map(|p| p.map(f64::from)));
        points.fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| ([0, 1, 2].map(|a| lo[a].min(p[a])), [0, 1, 2].map(|a| hi[a].max(p[a]))))
    };
    let same = |s: &Session, lab: &Session, size: [f64; 3]| {
        assert!(near(s.part.as_ref().unwrap().size, size), "{:?} against {size:?}", s.part.as_ref().unwrap().size);
        let (a, b) = (s.estimate().unwrap(), lab.estimate().unwrap());
        assert_eq!((a.dims, a.cells, a.memory), (b.dims, b.cells, b.memory));
        let boxes = |s: &Session| [("drawn", extents(s)), ("meshed", fluidcraft_api::mesh::part_box_of(&s.case).unwrap()), ("measured", s.part_box().unwrap())];
        for ((what, a), (_, b)) in boxes(s).into_iter().zip(boxes(lab)) {
            assert!(near(a.0, b.0) && near(a.1, b.1), "{what}: {a:?} against {b:?}");
        }
    };
    same(&s, &lab, [6.0, 4.0, 1.0]);

    // the frame moved, and undone
    ok(&mut s, "frame.set", site(7.0));
    ok(&mut lab, "part.set", json!({"name": "Second", "placement": {"translate": [7, 3, 0]}}));
    same(&s, &lab, [8.0, 4.0, 1.0]);
    ok(&mut s, "case.undo", json!({}));
    ok(&mut lab, "case.undo", json!({}));
    same(&s, &lab, [6.0, 4.0, 1.0]);

    // the mesh of a finite-volume run is planned round the same place
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.0, "prism_layers": 3});
    let plan = |s: &mut Session| {
        ok(s, "mesh.add", json!({"mesh": auto}));
        ok(s, "mesh.plan", json!({"mesh": "Auto"}))
    };
    assert_eq!(plan(&mut s), plan(&mut lab));

    // a turn about the frame's x axis is one about the y axis of the lab, in the size the parts commands tell too
    let plate = json!({"name": "Second", "source": {"type": "box", "size": [2, 1, 0.5]}, "placement": {"rotate": [90, 0, 0], "frame": "Site"}});
    let r = ok(&mut s, "parts.set", plate);
    let told: Vec<f64> = r["part"]["size_m"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    assert!(near([told[0], told[1], told[2]], [0.5, 1.0, 2.0]), "{r}");
}
