// SPDX-License-Identifier: AGPL-3.0-or-later
//! A flow that comes in at an angle. Round a wing section on a 2D mesh the flow turns, and the drag and the lift with
//! it; in a wind tunnel, whose sides are walls, the part is turned instead. Until 2026-12-25 a section whose inlet was
//! turned kept its drag along the chord, and a wing in a tunnel with its inlet tilted 8° had next to no lift (0.8 N
//! where the wing turned 8° has 107 N), without a word about either.

use fluidcraft::case::{CaseIssue, ReportKind};
use fluidcraft_api::changes::{between, Shape};
use fluidcraft_api::study::variant_session;
use fluidcraft_api::{execute, Session};
use fluidcraft_report::study::{Parameter, Setting, Variant};
use serde_json::{json, Value};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];
const STANDARD: [&str; 4] = ["Drag force", "Drag coefficient", "Lift force", "Lift coefficient"];

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {}", e.message)).json
}

fn refused(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).unwrap_err().message
}

/// NACA 0012 at 0° on a small mesh.
fn section() -> Session {
    let mut s = Session::default();
    run(&mut s, "mesh.airfoil", json!({"naca": "0012", "points_around": 40, "radius_chords": 10}));
    s
}

fn direction(s: &Session, name: &str) -> [f64; 3] {
    match s.case.reports.by_name(name).unwrap_or_else(|| panic!("no report {name}")).kind {
        ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } => direction,
        _ => panic!("{name} is no force"),
    }
}

/// Along a flow at `degrees`, and square to it.
fn at(degrees: f64) -> [[f64; 3]; 2] {
    let (y, x) = degrees.to_radians().sin_cos();
    [[x, y, 0.0], [-y, x, 0.0]]
}

fn close(a: [f64; 3], b: [f64; 3]) -> bool {
    (0..3).all(|i| (a[i] - b[i]).abs() < 1e-12)
}

/// The standard reports are along a flow at `degrees` and square to it.
fn turned_to(s: &Session, degrees: f64) {
    let [flow, lift] = at(degrees);
    for (name, d) in STANDARD.iter().zip([flow, flow, lift, lift]) {
        assert!(close(direction(s, name), d), "{name} at {degrees}°: {:?}", direction(s, name));
    }
}

fn inlet(s: &Session) -> (String, String) {
    s.case.tunnel_inlet().map(|(r, b)| (r.to_string(), b.to_string())).unwrap()
}

/// What is said of the flow's direction.
fn told(s: &Session) -> Vec<CaseIssue> {
    s.issues().into_iter().filter(|i| i.rule.starts_with("boundary.inflow") || i.rule == "report.off_the_flow").collect()
}

/// Do what the one issue about the flow's direction offers.
fn put_right(s: &mut Session) -> CaseIssue {
    let [i] = <[_; 1]>::try_from(told(s)).unwrap_or_else(|v| panic!("one issue: {v:?}"));
    let fix = i.fix.clone().unwrap_or_else(|| panic!("a fix: {i:?}"));
    run(s, &fix.command, fix.params);
    assert!(told(s).is_empty(), "{:?}", told(s));
    i
}

#[test]
fn the_drag_and_the_lift_of_a_section_turn_with_its_flow() {
    let mut s = section();
    let start = s.case.clone();
    let mesh = s.case.active_mesh().cloned();
    let derived = |s: &mut Session| run(s, "case.get", json!({}))["derived"]["angle_of_attack"].clone();
    assert_eq!(derived(&mut s), 0.0);
    let of_it = run(&mut s, "case.get", json!({}))["derived"].clone();
    assert!(of_it["reference_length_m"] == 1.0 && of_it["reynolds"].as_f64().is_some_and(|re| re > 1e5), "{of_it}");

    // turned at the inlet
    let (region, name) = inlet(&s);
    let r = run(&mut s, "boundary.set", json!({"region": region, "name": name, "kind": {"type": "inlet", "speed": 30.0, "direction": at(4.0)[0]}}));
    turned_to(&s, 4.0);
    assert_eq!(
        r["notes"],
        json!(["\"Drag force\" and \"Drag coefficient\" are along the flow now", "\"Lift force\" and \"Lift coefficient\" are square to the flow now"]),
        "{r}"
    );
    assert_eq!((derived(&mut s), told(&s)), (json!(4.0), vec![]));

    // and by the case's own name for it: the speed and the mesh stay, a report with a direction of its own too
    run(&mut s, "object.patch", json!({"kind": "report", "name": "Drag force", "path": "/direction", "value": X}));
    let r = run(&mut s, "case.set", json!({"angle_of_attack": 10}));
    assert_eq!((&r["derived"]["angle_of_attack"], s.case.active_mesh().cloned()), (&json!(10.0), mesh));
    assert!(close(direction(&s, "Drag coefficient"), at(10.0)[0]) && close(direction(&s, "Lift force"), at(10.0)[1]));
    assert_eq!(direction(&s, "Drag force"), X);
    let speed = |s: &Session| s.case.setup.inflow_speed(s.case.setup.regions.get(0).unwrap());
    assert_eq!(speed(&s), Some(30.0));
    let steps = run(&mut s, "case.history", json!({})).to_string();
    assert!(steps.contains("set angle of attack to 10°"), "{steps}");

    // back to where it was, one step at a time
    for _ in 0..3 {
        run(&mut s, "case.undo", json!({}));
    }
    assert!(s.case == start);
    turned_to(&s, 0.0);
}

/// The force along the chord with the name of the drag, as a case saved before 2026-12-25 can have it.
#[test]
fn a_drag_that_is_not_along_the_flow_is_told() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-off-the-flow-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = section();
    run(&mut s, "case.set", json!({"angle_of_attack": 6}));
    for (name, d) in STANDARD.iter().zip([X, X, Y, Y]) {
        run(&mut s, "object.patch", json!({"kind": "report", "name": name, "path": "/direction", "value": d}));
    }
    let path = dir.join("section.fluidcraft.toml");
    run(&mut s, "case.save", json!({"path": path}));
    let mut s = Session::default();
    run(&mut s, "case.open", json!({"path": path}));
    assert_eq!(STANDARD.map(|n| direction(&s, n)), [X, X, Y, Y], "nothing was turned behind your back");
    let i = put_right(&mut s);
    assert_eq!(i.rule, "report.off_the_flow");
    assert!(i.message.starts_with("the flow comes in 6° off +X, and \"Drag force\", \"Drag coefficient\", \"Lift force\" and \"Lift coefficient\" are not along it"), "{}", i.message);
    turned_to(&s, 6.0);
    // with a name of its own a force stays along the chord, and nothing is said
    run(&mut s, "report.add", json!({"report": {"name": "Along the chord", "type": "force", "direction": X}}));
    assert_eq!(told(&s), vec![]);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn one_mesh_serves_a_study_of_several_angles() {
    let mut s = section();
    let inputs = run(&mut s, "study.inputs", json!({}));
    let of = |key: &str| inputs["inputs"].as_array().unwrap().iter().find(|i| i["key"] == key).cloned();
    let angle = of("angle_of_attack").unwrap_or_else(|| panic!("{inputs}"));
    assert_eq!((&angle["label"], &angle["unit"], &angle["now"], &angle["try"]), (&json!("Angle of attack"), &json!("°"), &json!(0.0), &json!([0.0, 4.0, 8.0])), "{angle}");
    assert!(of("wind_from").is_none());
    // of the other numbers only those that this case's run reads: not the sides of the wind tunnel that the case had
    // before it got this mesh, the outlet there, or the pressure that a flow of one density is at
    let keys: Vec<&str> = inputs["inputs"].as_array().unwrap().iter().filter_map(|i| i["key"].as_str()).collect();
    let (region, _) = inlet(&s);
    assert!(keys.contains(&format!("regions/{region}/outlet/pressure").as_str()) && !keys.contains(&format!("regions/{region}/Outlet/pressure").as_str()), "{keys:?}");
    assert!(!keys.iter().any(|k| k.contains("domain.") || k.contains("initial_pressure") || k.contains("reference_pressure")), "{keys:?}");
    assert!(keys.iter().any(|k| k.ends_with("/viscosity")), "{keys:?}");

    let params: Vec<Parameter> = serde_json::from_value(json!([{"key": "angle_of_attack", "values": [-4, 0, "0.1 rad"]}])).unwrap();
    let plan = run(&mut s, "study.plan", json!({"parameters": params}));
    assert_eq!(plan["variants"].as_array().map(Vec::len), Some(3), "{plan}");
    for a in [-4.0, 8.0] {
        let v = Variant { id: "1".into(), values: vec![Setting::Number(a)] };
        let one = variant_session(&s, &params, &v).unwrap();
        turned_to(&one, a);
        assert_eq!((one.case.angle_of_attack(), &one.case.meshes), (Some(a), &s.case.meshes));
    }
    // beside the run before it, a run tells of the angle, and not of what turned with it
    let before = s.case.clone();
    run(&mut s, "case.set", json!({"angle_of_attack": 4}));
    let told: Vec<String> = between(&before, &s.case, Shape::Same, &["Drag coefficient", "Lift coefficient"]).iter().map(|c| c.text()).collect();
    assert_eq!(told, ["Angle of attack 0° → 4°"]);
    // the number in the inlet's panel opens the study of it
    let (region, name) = inlet(&s);
    assert_eq!(fluidcraft_api::study::key_of(&s.case, &format!("regions/{region}/{name}"), "angle_of_attack").as_deref(), Ok("angle_of_attack"));
}

/// A run's drag is along the flow it had, also after the flow of the case was turned.
#[test]
fn a_run_keeps_its_drag_when_the_flow_is_turned_after_it() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-turned-after-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = section();
    run(&mut s, "case.set", json!({"out": dir.join("out"), "angle_of_attack": 6}));
    run(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 12}}));
    run(&mut s, "report.add", json!({"report": {"name": "Along the chord", "type": "force", "direction": X}}));
    run(&mut s, "report.add", json!({"report": {"name": "On the section", "type": "force", "direction": X, "surfaces": ["wall_airfoil"]}}));
    let path = dir.join("section.fluidcraft.toml");
    run(&mut s, "case.save", json!({"path": path}));
    run(&mut s, "run.start", json!({}));
    let st = run(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");

    // the numbers a run gives, in every place that tells them
    let names = ["Drag force", "Drag coefficient", "Lift force", "Lift coefficient", "Along the chord", "On the section"];
    let told = |s: &mut Session, n: Value| -> Vec<Vec<f64>> {
        let table = run(s, "report.get", json!({ "run": n }))["reports"].clone();
        let computed = run(s, "report.compute", json!({ "run": n }))["reports"].clone();
        let history = run(s, "report.history", json!({ "run": n }));
        let plot = run(s, "plot.data", json!({ "name": "Drag coefficient monitor", "run": n }));
        let column = |name: &str| history["columns"].as_array().unwrap().iter().position(|c| c.as_str().unwrap().starts_with(&format!("{name} ["))).unwrap();
        let of = |name: &str| {
            let row = computed.as_array().unwrap().iter().find(|r| r["name"] == name).unwrap();
            vec![table[name]["latest"].as_f64().unwrap(), row["latest"].as_f64().unwrap(), history["rows"].as_array().unwrap().last().unwrap()[column(name)].as_f64().unwrap()]
        };
        let mut v: Vec<Vec<f64>> = names.iter().map(|n| of(n)).collect();
        let drawn = plot["series"][0]["y"].as_array().and_then(|y| y.last()?.as_f64());
        v[1].push(drawn.unwrap_or_else(|| panic!("{plot}")));
        v
    };
    let at_6 = told(&mut s, Value::Null);
    let [f, l, chord] = [at_6[0][0], at_6[2][0], at_6[4][0]];
    for v in &at_6 {
        assert!(v.iter().all(|x| (x - v[0]).abs() < 1e-9 * v[0].abs()), "the same everywhere: {at_6:?}");
    }
    let (y, x) = 6f64.to_radians().sin_cos();
    assert!((x * f - y * l - chord).abs() < 1e-9 * l.abs() && (chord - f).abs() > 0.01 * f.abs(), "the force along the chord is another one: {at_6:?}");

    // turned: the run has its own drag still, also read back from its folder
    let answer = |s: &mut Session| run(s, "run.status", json!({}))["answer"]["values"].clone();
    let was = answer(&mut s);
    run(&mut s, "case.set", json!({"angle_of_attack": -10}));
    turned_to(&s, -10.0);
    assert_eq!((told(&mut s, Value::Null), told(&mut s, json!(1))), (at_6.clone(), at_6.clone()));
    assert_eq!(answer(&mut s), was);
    assert!(run(&mut s, "report.get", json!({}))["reports"]["On the section"].get("pending").is_none());
    let said = run(&mut s, "report.get", json!({}))["reports"]["Drag force"]["definition"]["direction"].clone();
    assert!(close(serde_json::from_value(said).unwrap(), at(6.0)[0]), "it says along what");
    let page = dir.join("page.html");
    run(&mut s, "report.html", json!({"path": page, "scenes": false}));
    let html = std::fs::read_to_string(&page).unwrap();
    assert!(!html.contains("NaN"));

    // the next run has the new one, and stands beside the first
    run(&mut s, "run.start", json!({}));
    let st = run(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!(st["before"]["changed"], json!(["Angle of attack 6° → -10°"]), "{}", st["before"]);
    // (told with its unit, in four figures)
    let then = st["before"]["was"].as_array().unwrap().iter().find(|w| w["report"] == "Drag force").unwrap()["value"].as_str().unwrap();
    assert!((then.strip_suffix(" N").unwrap().parse::<f64>().unwrap() - f).abs() < 1e-3 * f.abs(), "{then} and {f}");
    let now = told(&mut s, Value::Null);
    assert!(now[0][0] > 0.0 && now[2][0] < 0.0 && now != at_6, "{now:?}");
    assert_eq!(told(&mut s, json!(1)), at_6);

    // opened again, and back to the set-up of the first run: its reports are along its flow
    let mut s = Session::default();
    run(&mut s, "case.open", json!({"path": path}));
    assert_eq!((told(&mut s, json!(1)), told(&mut s, json!(2))), (at_6.clone(), now));
    run(&mut s, "case.set", json!({"angle_of_attack": 3}));
    run(&mut s, "version.restore", json!({"name": "run 1"}));
    turned_to(&s, 6.0);
    assert_eq!((direction(&s, "Along the chord"), s.case.angle_of_attack()), (X, Some(6.0)));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_flow_that_cannot_be_turned_says_why() {
    // in space it is the part that is turned
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Wing", "source": {"type": "box", "size": [1.0, 2.0, 0.1]}}));
    let e = refused(&mut s, "case.set", json!({"angle_of_attack": 5}));
    assert!(e.starts_with("angle_of_attack: it is the angle of the flow round a wing section on a 2D mesh") && e.contains("turn the part instead"), "{e}");
    let e = refused(&mut s, "study.plan", json!({"parameters": [{"key": "angle_of_attack", "values": [0, 4]}]}));
    assert!(e.contains("turn the part instead"), "{e}");
    assert!(run(&mut s, "case.get", json!({}))["derived"].get("angle_of_attack").is_none());

    // a cylinder between the walls of a channel
    let file = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../examples/reference-cases/fv-cylinder-2d1/dfg_h010.msh");
    run(&mut s, "mesh.import", json!({"path": file}));
    let (region, name) = inlet(&s);
    let blow = |d: [f64; 3]| json!({"region": region, "name": name, "kind": {"type": "inlet", "speed": 1.0, "direction": d}});
    let e = refused(&mut s, "case.set", json!({"angle_of_attack": 5}));
    assert!(e.contains("the flow comes in along no direction of its own"), "it is normal to the inlet: {e}");
    run(&mut s, "boundary.set", blow(X));
    let e = refused(&mut s, "case.set", json!({"angle_of_attack": 5}));
    assert!(e.ends_with("goes along the flow, which cannot pass it at an angle"), "{e}");
    assert!(told(&s).is_empty());
    run(&mut s, "boundary.set", blow(at(5.0)[0]));
    let said = told(&s);
    assert_eq!(said.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), ["boundary.inflow_at_walls"], "{said:?}");
    assert!(said[0].message.contains("comes in 5° off +X") && said[0].fix.is_none(), "{said:?}");
}

/// The way a wind tunnel's inlet has its angle of attack turns a section's flow out of the plane of its mesh.
#[test]
fn a_flow_out_of_the_plane_is_told_and_put_right() {
    let mut s = section();
    let (region, name) = inlet(&s);
    let up = 8f64.to_radians();
    run(&mut s, "boundary.set", json!({"region": region, "name": name, "kind": {"type": "inlet", "speed": 30.0, "direction": [up.cos(), 0.0, up.sin()]}}));
    let i = put_right(&mut s);
    assert_eq!((i.rule.as_str(), i.fix.as_ref().map(|f| f.label.as_str())), ("boundary.inflow_off_plane", Some("Set the angle of attack to 8°")));
    assert!(i.message.contains("comes in 8° out of the plane of the 2D mesh"), "{}", i.message);
    assert_eq!(s.case.angle_of_attack(), Some(8.0));
    turned_to(&s, 8.0);
}

/// The walls of a wind tunnel turn a flow that is tilted at its inlet back along +X.
#[test]
fn in_a_wind_tunnel_the_part_is_turned_instead_of_the_flow() {
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Wing", "source": {"type": "box", "size": [1.0, 2.0, 0.1]}, "placement": {"translate": [0.0, 0.0, 1.0]}}));
    assert!(told(&s).is_empty());
    let (region, name) = inlet(&s);
    let blow = |s: &mut Session, d: [f64; 3]| run(s, "boundary.set", json!({"region": region, "name": name, "kind": {"type": "inlet", "speed": 30.0, "direction": d}}));
    let nose = |s: &Session| {
        // the front edge of the wing's box, turned as the part is
        let p = &s.case.tunnel.parts[0].placement;
        p.apply([-0.5, 0.0, 0.0])
    };
    let up = 8f64.to_radians();
    blow(&mut s, [up.cos(), 0.0, up.sin()]);
    let i = put_right(&mut s);
    assert_eq!((i.rule.as_str(), i.fix.as_ref().map(|f| f.label.as_str())), ("boundary.inflow_at_walls", Some("Turn \"Wing\" 8° instead")));
    assert!(i.message.contains("comes in 8° off +X, and \"Tunnel sides\" turns it back"), "{}", i.message);
    assert_eq!(s.case.tunnel.parts[0].placement.rotate, [0.0, 8.0, 0.0]);
    assert!((nose(&s)[2] - (1.0 + 0.5 * up.sin())).abs() < 1e-12, "its nose went up: {:?}", nose(&s));
    let steps = run(&mut s, "case.history", json!({})).to_string();
    assert!(steps.contains("turn \\\"Wing\\\" 8° in the flow"), "{steps}");

    // a wind that goes towards +Y meets the side towards −Y: that side turns to the wind along +X, and the nose goes towards +Y
    blow(&mut s, [up.cos(), up.sin(), 0.0]);
    put_right(&mut s);
    assert!((nose(&s)[1] - 0.5 * up.cos() * up.sin()).abs() < 1e-12, "{:?}", nose(&s));

    // with several parts it is for you to say how
    run(&mut s, "parts.add", json!({"name": "Tail", "source": {"type": "box", "size": [0.3, 0.6, 0.05]}, "placement": {"translate": [3.0, 0.0, 1.0]}}));
    blow(&mut s, [up.cos(), 0.0, up.sin()]);
    let said = told(&s);
    assert!(said.len() == 1 && said[0].fix.is_none() && said[0].hint.as_deref().is_some_and(|h| h.contains("turn the parts instead")), "{said:?}");

    // on the ground the wind runs along it: a part there turns to the side, and its nose does not go up
    let mut car = Session::default();
    run(&mut car, "parts.add", json!({"name": "Car", "source": {"type": "box", "size": [4.0, 1.8, 1.4]}}));
    car.case.ground_parts().unwrap();
    let (r, n) = inlet(&car);
    let blow_at = |s: &mut Session, d: [f64; 3]| run(s, "boundary.set", json!({"region": r, "name": n, "kind": {"type": "inlet", "speed": 30.0, "direction": d}}));
    blow_at(&mut car, [up.cos(), 0.0, up.sin()]);
    assert_eq!(put_right(&mut car).fix.unwrap().label, "Let the flow come in along +X");
    assert_eq!(car.case.tunnel.parts[0].placement.rotate, [0.0; 3]);
    blow_at(&mut car, [up.cos(), up.sin(), 0.0]);
    assert_eq!(put_right(&mut car).fix.unwrap().label, "Turn \"Car\" 8° instead");
    assert_eq!(car.case.tunnel.parts[0].placement.rotate, [0.0, 0.0, -8.0]);

    // sides that let the flow through: only the drag along X is told of, as the wind's own axes are another choice there
    run(&mut s, "boundary.set", json!({"region": region, "name": "Tunnel sides", "kind": {"type": "outlet", "pressure": 0.0}}));
    let i = put_right(&mut s);
    assert_eq!((i.rule.as_str(), i.is_error(), i.severity == fluidcraft::case::Severity::Info), ("report.off_the_flow", false, true));
    assert!(close(direction(&s, "Drag force"), [up.cos(), 0.0, up.sin()]) && close(direction(&s, "Lift force"), [-up.sin(), 0.0, up.cos()]), "{:?}", direction(&s, "Lift force"));
    assert!(direction(&s, "Lift force") != Z);
}
