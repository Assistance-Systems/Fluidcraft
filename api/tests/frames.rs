//! Local coordinate systems (SET-26, FF-05): cylindrical frames, directions written in a frame,
//! and the frame lists the pickers and expressions read, all through the command layer.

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
