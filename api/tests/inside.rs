// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid inside the parts through the command layer: the switch closes the openings of a pipe
//! and makes them the case's inlet and outlet, `region.inside` lists them, and back around the pipe
//! the case is as it was.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::io::Write;
use std::path::{Path, PathBuf};

const N: usize = 32;

/// A pipe along x from 0 to `length`, one solid without a name.
fn pipe_stl(dir: &Path, name: &str, length: f64, outer: f64, bore: f64) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let at = |r: f64, k: usize, x: f64| {
        let a = std::f64::consts::TAU * (k % N) as f64 / N as f64;
        [x, r * a.cos(), r * a.sin()]
    };
    let mut tris: Vec<[[f64; 3]; 3]> = vec![];
    let mut quad = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| tris.extend([[a, b, c], [a, c, d]]);
    for k in 0..N {
        quad(at(outer, k, 0.0), at(outer, k + 1, 0.0), at(outer, k + 1, length), at(outer, k, length));
        quad(at(bore, k, length), at(bore, k + 1, length), at(bore, k + 1, 0.0), at(bore, k, 0.0));
        quad(at(bore, k, 0.0), at(bore, k + 1, 0.0), at(outer, k + 1, 0.0), at(outer, k, 0.0));
        quad(at(outer, k, length), at(outer, k + 1, length), at(bore, k + 1, length), at(bore, k, length));
    }
    let stl = dir.join(name);
    let mut f = std::fs::File::create(&stl).unwrap();
    writeln!(f, "solid").unwrap();
    for t in tris {
        writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
        for v in t {
            writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
        }
        writeln!(f, "endloop\nendfacet").unwrap();
    }
    writeln!(f, "endsolid").unwrap();
    stl
}

fn folder(tag: &str) -> PathBuf {
    std::env::temp_dir().join(format!("fluidcraft-inside-{tag}-{}", std::process::id()))
}

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

/// The boundaries of the case's region with their surfaces.
fn boundaries(s: &Session) -> Vec<(String, Vec<String>)> {
    s.case.setup.regions.get(0).unwrap().boundaries.iter().map(|b| (b.name.clone(), b.surfaces.clone())).collect()
}

fn names<T: fluidcraft_case::objects::Named + Clone>(l: &fluidcraft_case::objects::ObjectList<T>) -> Vec<String> {
    l.iter().map(|x| x.name().to_string()).collect()
}

#[test]
fn the_fluid_goes_inside_an_imported_pipe_and_back() {
    let d = folder("switch");
    let stl = pipe_stl(&d, "pipe.stl", 1.0, 0.06, 0.05);
    let mut s = Session::default();
    run(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
    assert_eq!(run(&mut s, "region.inside", json!({}))["inside"], false);
    let around = s.case.clone();
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    let notes = out["notes"].as_array().unwrap().iter().map(|n| n.as_str().unwrap()).collect::<Vec<_>>().join("\n");
    for told in ["is a part of its own now", "2 openings of part \"Part\" got a lid (Part/Opening 1, Part/Opening 2)", "finite-volume", "report \"Pressure drop\" in place of reports \"Drag force\", \"Drag coefficient\", \"Lift force\", \"Side force\""] {
        assert!(notes.contains(told), "{told:?} in {notes}");
    }
    let of = |v: &Value| v["openings"].as_array().unwrap().iter().map(|o| [&o["surface"], &o["boundary"], &o["type"]].map(|x| x.as_str().unwrap().to_string())).collect::<Vec<_>>();
    assert_eq!(of(&out["inside"]), [["Part/Opening 1", "Inlet", "inlet"], ["Part/Opening 2", "Outlet", "outlet"]]);
    let errors: Vec<&Value> = out["issues"].as_array().unwrap().iter().filter(|i| i["error"] == true).collect();
    assert!(errors.is_empty(), "{errors:?}");
    assert_eq!(names(&s.case.reports), ["Pressure drop"]);
    assert_eq!(names(&s.case.monitors), ["Pressure drop monitor", "Residuals"]);
    assert!(s.case.solver.method.is_fv());
    let i = run(&mut s, "region.inside", json!({}));
    let o = &i["openings"][1];
    let near = |v: &Value, x: f64, tol: f64| (v.as_f64().unwrap() - x).abs() < tol;
    assert!(near(&o["centre_m"][0], 1.0, 1e-9) && near(&o["normal_out"][0], 1.0, 1e-9), "{o}");
    assert!(near(&o["hydraulic_diameter_m"], 0.1, 1e-3) && near(&i["hydraulic_diameter_m"], 0.1, 1e-3), "{i}");
    assert!(near(&i["volume_m3"], std::f64::consts::PI * 0.0025, 1e-4) && i["bodies"] == 0);
    // a lid named after what it is
    run(&mut s, "part.surface.rename", json!({"part": "Part", "from": "Opening 2", "to": "Inlet"}));
    assert_eq!(boundaries(&s)[..2], [("Inlet".into(), vec!["Part/Inlet".into()]), ("Outlet".into(), vec!["Part/Opening 1".into()])]);
    // set again it is no news, and undone it is all as before
    assert!(run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}})).get("notes").is_none());
    for _ in 0..2 {
        assert!(s.case.fluid_inside());
        run(&mut s, "case.undo", json!({}));
    }
    assert!(s.case.setup == around.setup && s.case.reports == around.reports && s.case.solver == around.solver);
    run(&mut s, "case.redo", json!({}));
    assert!(s.case.fluid_inside());
    // around again: the pipe with its lids is a closed body in a tunnel
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "around", "automatic": true}}));
    assert!(out.get("inside").is_none() && out["notes"][0].as_str().unwrap().contains("in place of report \"Pressure drop\""), "{out}");
    assert_eq!(boundaries(&s).iter().map(|b| b.0.as_str()).collect::<Vec<_>>(), ["Inlet", "Outlet", "Tunnel sides", "Part surface"]);
    assert_eq!((names(&s.case.reports), names(&s.case.monitors)), (names(&around.reports), names(&around.monitors)));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_new_case_starts_with_the_fluid_inside_its_part() {
    let d = folder("template");
    // drawn in millimetres, which its size tells
    let stl = pipe_stl(&d, "pipe.stl", 1000.0, 60.0, 50.0);
    let mut s = Session::default();
    run(&mut s, "case.set", json!({"speed": 3.0}));
    let old = s.case.clone();
    let apply = |inputs: Value| json!({ "inputs": inputs });
    let out = run(&mut s, "template.apply", apply(json!({"template": "internal_flow", "part": stl})));
    assert!(out.get("part_not_read").is_none() && out["notes"].to_string().contains("2 openings of part \\\"Part\\\" got a lid"), "{}", out["notes"]);
    assert_eq!(boundaries(&s)[..2], [("Inlet".into(), vec!["Part/Opening 1".into()]), ("Outlet".into(), vec!["Part/Opening 2".into()])]);
    // which end it comes in at is told, in words and by where the openings are
    assert!(out["notes"].to_string().contains("the fluid comes in through Part/Opening 1 and leaves through Part/Opening 2"), "{}", out["notes"]);
    let openings: Vec<_> = out["inside"]["openings"].as_array().unwrap().iter().map(|o| (o["type"].as_str().unwrap(), o["centre_m"][0].as_f64().unwrap())).collect();
    assert!(matches!(openings[..], [("inlet", from), ("outlet", to)] if from < to), "{openings:?}");
    assert_eq!(names(&s.case.reports), ["Pressure drop"]);
    // water at 1 m/s through a bore 0.1 m wide
    let flow = |s: &Session| (s.advice_facts().passage.map(|p| (p.speed, (p.diameter * 100.0).round())), s.case.tunnel_material().unwrap().name);
    assert_eq!(flow(&s), (Some((1.0, 10.0)), "Water".to_string()));
    assert_eq!(s.case.setup.regions.get(0).unwrap().name, "Fluid volume");
    // and it can run as it is
    let ready = run(&mut s, "run.preflight", json!({}));
    assert_eq!(ready["can_run"], true, "{ready}");
    // until the pressure drop stands still, not for its most iterations
    assert!(s.case.stopping.iter().any(|c| c.enabled && c.name == "Pressure drop converged"), "{:?}", names(&s.case.stopping));
    // a study leaves out what changes nothing here: where the pipe is, how it is turned while there is no gravity,
    // and when the water boils
    let varied = |s: &mut Session| -> Vec<String> {
        let v = run(s, "study.inputs", json!({}));
        v["inputs"].as_array().unwrap().iter().map(|i| i["key"].as_str().unwrap().to_string()).collect()
    };
    let has = |keys: &[String], end: &str| keys.iter().any(|k| k.ends_with(end));
    let keys = varied(&mut s);
    assert!(has(&keys, "/viscosity") && has(&keys, "Part/scale") && has(&keys, "Part/file"), "{keys:?}");
    assert!(!["Part/translate.x", "Part/rotate.y", "/vapour_pressure"].iter().any(|k| has(&keys, k)), "{keys:?}");
    run(&mut s, "physics.set", json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]}));
    let keys = varied(&mut s);
    assert!(has(&keys, "Part/rotate.y"), "{keys:?}");
    run(&mut s, "case.undo", json!({}));
    // one step back
    run(&mut s, "case.undo", json!({}));
    assert!(s.case == old);
    // the unit, the speed and the fluid you give
    run(&mut s, "template.apply", apply(json!({"template": "internal_flow", "part": stl, "scale": 0.0005, "speed": 12.0, "fluid": "Air"})));
    assert_eq!(flow(&s), (Some((12.0, 5.0)), "Air".to_string()));
    // and a new speed comes in at the inlet
    run(&mut s, "case.set", json!({"speed": 15.0}));
    assert_eq!(flow(&s).0, Some((15.0, 5.0)));
    let e = execute(&mut s, "template.apply", apply(json!({"template": "internal_flow", "part": stl, "fluid": "Oil"}))).unwrap_err();
    assert!(e.message.contains("\"Water\"") && s.case.tunnel.speed == 15.0, "{}", e.message);
    // without its part there is nothing to be inside of: said, with what puts it right
    let out = run(&mut s, "template.apply", apply(json!({"template": "internal_flow", "part": d.join("gone.stl")})));
    assert!(out["part_not_read"].is_string() && out["notes"].to_string().contains("region.set") && !s.case.fluid_inside(), "{}", out["notes"]);
    let _ = std::fs::remove_dir_all(&d);
}

/// How much comes in takes the place of the speed: as a volume or a mass each second, which is what a data sheet has. The
/// flow makes the case's speed, a study varies the flow, and the inlet brings as much when it is to give its speed.
#[test]
fn a_flow_inside_a_part_can_be_given_as_how_much_comes_in() {
    use fluidcraft_case::setup::{BoundaryKind, InletGiven};
    let d = folder("flow");
    // a bore of 50 mm, drawn in millimetres
    let stl = pipe_stl(&d, "pipe.stl", 1000.0, 30.0, 25.0);
    let area = 0.5 * N as f64 * (std::f64::consts::TAU / N as f64).sin() * 0.025f64.powi(2);
    let mut s = Session::default();
    let start = |s: &mut Session, how: Value| {
        let mut i = json!({"template": "internal_flow", "part": stl});
        i.as_object_mut().unwrap().extend(how.as_object().unwrap().clone());
        execute(s, "template.apply", json!({ "inputs": i })).map(|o| o.json)
    };
    let kind = |s: &Session| s.case.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind.clone();
    let close = |a: f64, b: f64| (a / b - 1.0).abs() < 1e-3;
    // 2 L/s of water: the inlet has it, and what it comes to is told
    let out = start(&mut s, json!({"flow": 0.002})).unwrap();
    assert_eq!(kind(&s), BoundaryKind::VolumeFlowInlet { volume_flow_rate: 0.002, direction: None });
    let notes = out["notes"].to_string();
    assert!(notes.contains("the flow comes in at 1.025 m/s on average, through 0.001951 m²"), "{notes}");
    assert!(close(s.case.tunnel.speed, 0.002 / area) && close(s.advice_facts().passage.unwrap().speed, 0.002 / area), "{}", s.case.tunnel.speed);
    let i = &run(&mut s, "region.inside", json!({}))["inlets"];
    assert_eq!((i.as_array().unwrap().len(), &i[0]["boundary"], &i[0]["volume_flow_m3_s"]), (1, &json!("Inlet"), &json!(0.002)), "{i}");
    assert!(close(i[0]["mass_flow_kg_s"].as_f64().unwrap(), 1.9964) && close(i[0]["area_m2"].as_f64().unwrap(), area), "{i}");
    let ready = run(&mut s, "run.preflight", json!({}));
    assert_eq!(ready["can_run"], true, "{ready}");
    // the layers at the wall are made for that speed
    let first_layer = |s: &Session| fluidcraft_api::fv::automated_plan(&s.case).unwrap().first_layer.value;
    let layer = first_layer(&s);
    // a study is of the flow: the speed would change nothing
    let inputs = run(&mut s, "study.inputs", json!({}))["inputs"].clone();
    let (key, first) = ("regions/Fluid volume/Inlet/volume_flow_rate", &inputs[0]);
    assert_eq!((&first["key"], &first["unit"], first["group"].as_str().unwrap_or("")), (&json!(key), &json!("m³/s"), ""), "{first}");
    assert_eq!(inputs.as_array().unwrap().iter().filter(|i| i["key"] == key || i["key"] == "speed").count(), 1);
    let plan = |s: &mut Session, key: &str| execute(s, "study.plan", json!({"parameters": [{"key": key, "values": [0.001, 0.002, 0.004]}]})).map(|o| o.json);
    let made = plan(&mut s, key).unwrap();
    assert!(made["variants"].as_array().unwrap().iter().all(|v| v.get("error").is_none()) && made["count"] == 3, "{made}");
    let e = plan(&mut s, "speed").unwrap_err().message;
    assert!(e.contains(key), "{e}");
    // nor can the case be given another, but by its flow
    let e = execute(&mut s, "case.set", json!({"speed": 2.0})).unwrap_err().message;
    assert!(e.contains("\"Inlet\"") && e.contains("boundary.set") && s.case.tunnel.speed != 2.0, "{e}");
    let before = s.case.clone();
    run(&mut s, "boundary.set", json!({"region": "Fluid volume", "name": "Inlet", "kind": {"type": "volume_flow_inlet", "volume_flow_rate": 0.004}}));
    assert!(close(s.case.tunnel.speed, 0.004 / area) && first_layer(&s) < layer, "{} {layer} {}", s.case.tunnel.speed, first_layer(&s));
    let told: Vec<String> = fluidcraft_api::changes::between(&before, &s.case, Default::default(), &[]).iter().map(|c| c.text()).collect();
    assert_eq!(told, ["Volume flow rate of boundary \"Inlet\" 0.002 → 0.004 m³/s"]);
    // the file says so too, whatever speed is in it
    let text = s.case.to_toml().unwrap();
    let mut back = fluidcraft::case::Case::from_toml(&text).unwrap();
    back.sync_setup();
    assert_eq!(back.tunnel.speed, s.case.tunnel.speed);
    // the same flow as a mass, and as a speed; then the speed is the case's again
    let to = |s: &mut Session, t: &str| run(s, "boundary.type", json!({"region": "Fluid volume", "name": "Inlet", "type": t}))["changes"][0].clone();
    let c = to(&mut s, "mass_flow_inlet");
    assert_eq!((kind(&s), &c["reason"]), (BoundaryKind::MassFlowInlet { mass_flow_rate: 3.993, direction: None }, &json!("what the inlet brought before")), "{c}");
    to(&mut s, "inlet");
    let BoundaryKind::Inlet { speed, given: InletGiven::Normal, .. } = kind(&s) else { panic!("{:?}", kind(&s)) };
    assert!(close(speed, 0.004 / area) && s.case.tunnel.speed == speed, "{speed}");
    assert_eq!(run(&mut s, "study.inputs", json!({}))["inputs"][0]["key"], "speed");
    run(&mut s, "case.set", json!({"speed": 2.0}));
    assert_eq!(kind(&s), BoundaryKind::Inlet { speed: 2.0, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal });
    // a mass from the start, in a pipe drawn at another scale
    start(&mut s, json!({"mass_flow": 0.5, "scale": 0.0005})).unwrap();
    assert_eq!(kind(&s), BoundaryKind::MassFlowInlet { mass_flow_rate: 0.5, direction: None });
    assert!(close(s.case.tunnel.speed, 0.5 / 998.2 / (0.25 * area)), "{}", s.case.tunnel.speed);
    // one of them, and more than nothing; and the case is as it was
    let kept = s.case.clone();
    for (how, why) in [(json!({"flow": 0.002, "speed": 1.0}), "one of speed, flow and mass_flow"), (json!({"flow": 0.0}), "flow"), (json!({"mass_flow": -1.0}), "mass_flow")] {
        let e = start(&mut s, how).unwrap_err().message;
        assert!(e.contains(why) && s.case == kept, "{e}");
    }
    // without its part it is told what gives the flow then
    let out = run(&mut s, "template.apply", json!({"inputs": {"template": "internal_flow", "part": d.join("gone.stl"), "flow": 0.002}}));
    assert!(out["notes"].to_string().contains("volume_flow_inlet"), "{}", out["notes"]);
    let _ = std::fs::remove_dir_all(&d);
}

/// A block 100 mm long with a bore 20 mm square along x and a branch of the same up from its middle.
fn tee_stl(dir: &Path) -> PathBuf {
    std::fs::create_dir_all(dir).unwrap();
    let solid = |c: [i32; 3]| {
        let [x, y, z] = c;
        (0..5).contains(&x) && (0..3).contains(&y) && (0..3).contains(&z) && (y, z) != (1, 1) && (x, y, z) != (2, 1, 2)
    };
    let mut tris: Vec<[[f64; 3]; 3]> = vec![];
    for c in (0..45).map(|k| [k % 5, k / 5 % 3, k / 15]).filter(|c| solid(*c)) {
        for (a, side) in [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)] {
            let mut next = c;
            next[a] += 2 * side - 1;
            if solid(next) {
                continue;
            }
            let corner = |u: i32, v: i32| {
                let mut p = c;
                p[a] += side;
                p[(a + 1) % 3] += u;
                p[(a + 2) % 3] += v;
                p.map(|x| 0.02 * x as f64)
            };
            let q = if side == 1 { [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)] } else { [corner(0, 0), corner(0, 1), corner(1, 1), corner(1, 0)] };
            tris.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
        }
    }
    let stl = dir.join("tee.stl");
    fluidcraft::stl::write_stl(&stl, &tris).unwrap();
    stl
}

/// Who has a pipe with a branch wants to know how much goes each way. The case starts with a report of it for each outlet,
/// the answer tells how the flow divides, and around the part again they are gone.
#[test]
fn a_part_with_several_outlets_is_told_how_the_flow_divides() {
    let d = folder("tee");
    let stl = tee_stl(&d);
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "internal_flow", "part": stl, "scale": 1.0}}));
    assert_eq!(boundaries(&s)[..2], [("Inlet".into(), vec!["Part/Opening 1".into()]), ("Outlet".into(), vec!["Part/Opening 2".into(), "Part/Opening 3".into()])]);
    assert_eq!(names(&s.case.reports), ["Pressure drop", "Flow through Opening 2", "Flow through Opening 3"]);
    assert_eq!(names(&s.case.monitors), ["Pressure drop monitor", "Flow through the outlets", "Residuals"]);
    assert!(s.case.issues().iter().all(|i| !i.node.0.starts_with("reports/")), "{:?}", s.case.issues());
    assert_eq!(s.case.headline_report().unwrap().name, "Pressure drop");
    // some steps on large cells are enough to see where it goes
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    run(&mut s, "value.set", json!({"node": mesh, "field": "base_size", "value": "10 mm"}));
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 12}}));
    run(&mut s, "case.save", json!({"path": d.join("tee.fluidcraft.toml")}));
    run(&mut s, "run.start", json!({}));
    let status = run(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    let answer = &status["answer"];
    assert_eq!(answer["values"].as_array().unwrap().len(), 1, "{answer}");
    let says = answer["divided"].as_str().unwrap_or_else(|| panic!("{status}"));
    let shares: Vec<f64> = says.split(" %").take(2).filter_map(|x| x.rsplit(' ').next()?.parse().ok()).collect();
    assert!(says.contains("% leaves through Opening 2 and ") && says.ends_with("% through Opening 3"), "{says}");
    assert!(shares.len() == 2 && (99.0..=101.0).contains(&(shares[0] + shares[1])) && shares.iter().all(|x| *x > 5.0), "{says}");
    run(&mut s, "region.set", json!({"name": "Fluid volume", "domain": {"fluid": "around"}}));
    assert!(!names(&s.case.reports).iter().chain(&names(&s.case.monitors)).any(|n| n.contains("Flow through")), "{:?}", names(&s.case.reports));
    let _ = std::fs::remove_dir_all(&d);
}

/// Who lets hot water into a pipe through its branch switches heat on, makes the branch's opening an inlet and gives it a
/// temperature. The reports, the plots, the pictures, the advice and the answer follow, and go back with it.
#[test]
fn two_flows_that_meet_are_set_up_one_opening_at_a_time() {
    let d = folder("mixing");
    let stl = tee_stl(&d);
    let mut s = Session::default();
    run(&mut s, "template.apply", json!({"inputs": {"template": "internal_flow", "part": stl, "scale": 1.0, "speed": 1.0, "fluid": "Water"}}));
    let notes = |v: &Value| v["notes"].as_array().into_iter().flatten().filter_map(Value::as_str).map(str::to_string).collect::<Vec<_>>();
    let scenes = |s: &Session| names(&s.case.scenes);
    let (region, usual) = ("regions/Fluid volume", scenes(&s));

    // heat: how warm the water leaves comes to the reports, and its picture to the scenes
    let heat = json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}});
    let done = run(&mut s, "energy.set", heat.clone());
    assert_eq!(notes(&done), ["report \"Outlet temperature\" added", "scene \"Temperature, Y section\" added"]);
    assert_eq!(names(&s.case.reports), ["Outlet temperature", "Pressure drop", "Flow through Opening 2", "Flow through Opening 3"]);
    let first = usual.iter().position(|n| n.starts_with("Velocity")).unwrap();
    assert_eq!((scenes(&s)[first].as_str(), scenes(&s).len()), ("Temperature, Y section", usual.len() + 1));
    // the branch and both ends lie in it, and a run opens on the speed in the same one
    let mut speed_only = s.case.clone();
    speed_only.scenes.0.remove(first);
    assert_eq!(fluidcraft_api::scenes::live_scene(&speed_only, s.part.as_ref().map(|p| p.size)).unwrap().name, "Velocity, Y section");
    assert_eq!(s.case.headline_report().unwrap().name, "Pressure drop");
    // nothing is warmer or colder yet
    let even = told(&s, "bp.heat.nothing_warmer").expect("it says so");
    assert!(even.message.contains("all of it stays at the 293.15 K it starts with"), "{}", even.message);

    // the branch's opening alone becomes an inlet, from the outlet that both ends share
    let at = format!("{region}/Outlet");
    let of_one = run(&mut s, "node.actions", json!({ "path": at }))["actions"].as_array().unwrap().iter().find(|a| a["label"] == "Type of one surface").unwrap().clone();
    let opening = of_one["items"].as_array().unwrap().iter().find(|a| a["label"] == "Opening 2").unwrap_or_else(|| panic!("{of_one}"));
    let inlet = opening["items"].as_array().unwrap().iter().find(|a| a["label"] == "Inlet (velocity)").unwrap();
    assert_eq!((inlet["command"].as_str(), &inlet["params"]["surface"]), (Some("boundary.type"), &json!("Part/Opening 2")));
    let done = run(&mut s, "boundary.type", inlet["params"].clone());
    assert_eq!(done["changes"][0], json!({"field": "Boundary", "value": "Opening 2", "reason": "Opening 2 has a boundary of its own now, and \"Outlet\" keeps Opening 3"}));
    assert_eq!(notes(&done), ["reports \"Flow through Opening 2\", \"Flow through Opening 3\" removed"]);
    let list = [("Inlet".to_string(), vec!["Part/Opening 1".to_string()]), ("Outlet".into(), vec!["Part/Opening 3".into()]), ("Opening 2".into(), vec!["Part/Opening 2".into()])];
    assert_eq!(boundaries(&s)[..3], list);
    assert_eq!(names(&s.case.reports), ["Outlet temperature", "Pressure drop"]);
    // one undo takes all of it back
    assert_eq!(run(&mut s, "case.undo", json!({}))["undone"], "make surface \"Opening 2\" an inlet");
    assert!(boundaries(&s)[1].1.len() == 2 && s.case.reports.len() == 4, "{:?}", boundaries(&s));
    run(&mut s, "boundary.type", inlet["params"].clone());

    // with a temperature of its own there is something to solve, and the answer says what leaves
    run(&mut s, "boundary.thermal", json!({"region": "Fluid volume", "name": "Opening 2", "thermal": {"type": "temperature", "value": 333.15}}));
    assert!(told(&s, "bp.heat.nothing_warmer").is_none());
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    run(&mut s, "value.set", json!({"node": mesh, "field": "base_size", "value": "10 mm"}));
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 60}}));
    run(&mut s, "case.save", json!({"path": d.join("tee.fluidcraft.toml")}));
    run(&mut s, "run.start", json!({}));
    let status = run(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    let values = status["answer"]["values"].as_array().unwrap_or_else(|| panic!("{status}"));
    let told_of = |k: usize| (values[k]["report"].as_str().unwrap(), values[k]["value"].as_str().unwrap());
    assert!(values.len() == 2 && told_of(0).0 == "Pressure drop" && told_of(1).0 == "Outlet temperature", "{values:?}");
    // as much cold water as hot comes in through openings of the same size: 40 °C
    let warm: f64 = told_of(1).1.strip_suffix(" °C").unwrap().parse().unwrap();
    assert!((warm - 40.0).abs() < 2.0, "{warm} °C");

    // without heat the report and the picture go again
    let done = run(&mut s, "energy.set", json!({"physics": "Fluid", "energy": null}));
    assert_eq!(notes(&done), ["report \"Outlet temperature\" removed", "scene \"Temperature, Y section\" removed"]);
    assert_eq!((names(&s.case.reports), scenes(&s)), (vec!["Pressure drop".to_string()], usual));
    // a picture of yours that shows the temperature is enough, and stays
    run(&mut s, "energy.set", heat.clone());
    run(&mut s, "object.rename", json!({"kind": "scene", "name": "Temperature, Y section", "new_name": "Mixing"}));
    run(&mut s, "energy.set", json!({"physics": "Fluid", "energy": null}));
    assert_eq!(scenes(&s)[first], "Mixing");
    // one that came by itself goes too when the fluid is to be round the part
    run(&mut s, "object.delete", json!({"kind": "scene", "name": "Mixing"}));
    run(&mut s, "energy.set", heat);
    assert!(scenes(&s).contains(&"Temperature, Y section".to_string()));
    let done = run(&mut s, "region.set", json!({"name": "Fluid volume", "domain": {"fluid": "around", "automatic": true}}));
    assert!(notes(&done).contains(&"scene \"Temperature, Y section\" removed".to_string()), "{done}");
    let _ = std::fs::remove_dir_all(&d);
}

/// What an inlet brings as a flow counts as a speed too: the Mach number, and with it the advice on a gas that is pressed
/// together, go by the fastest opening of the passages.
#[test]
fn the_mach_number_is_that_of_the_narrowest_opening() {
    let d = folder("nozzle");
    // 20 mm wide inside where it starts, 10 mm where it ends
    let stl = {
        std::fs::create_dir_all(&d).unwrap();
        let at = |r: f64, k: usize, x: f64| {
            let a = std::f64::consts::TAU * (k % N) as f64 / N as f64;
            [x, r * a.cos(), r * a.sin()]
        };
        let ring = [(0.0, 0.01), (0.1, 0.005), (0.1, 0.012), (0.0, 0.012)];
        let quad = |p: (f64, f64), q: (f64, f64), k: usize| {
            let (a, b, c, e) = (at(p.1, k, p.0), at(q.1, k, q.0), at(q.1, k + 1, q.0), at(p.1, k + 1, p.0));
            [[a, c, b], [a, e, c]]
        };
        let tris: Vec<[[f64; 3]; 3]> = (0..4).flat_map(|i| (0..N).flat_map(move |k| quad(ring[i], ring[(i + 1) % 4], k))).collect();
        let stl = d.join("nozzle.stl");
        fluidcraft::stl::write_stl(&stl, &tris).unwrap();
        stl
    };
    let mut s = Session::default();
    let start = |s: &mut Session, speed: Value| {
        let mut inputs = json!({"template": "internal_flow", "part": stl, "scale": 1.0, "fluid": "Air"});
        inputs.as_object_mut().unwrap().extend(speed.as_object().unwrap().clone());
        run(s, "template.apply", json!({ "inputs": inputs }))["derived"].clone()
    };
    // 30 m/s into the wide end are 120 m/s out of the narrow one: Mach 0.35
    let derived = start(&mut s, json!({"speed": 30.0}));
    let mach = derived["mach"].as_f64().unwrap_or_else(|| panic!("{derived}"));
    assert!((mach - 0.353).abs() < 0.005, "{mach}");
    assert!(told(&s, "bp.physics.compressibility").is_some());
    // and so are as many cubic metres a second
    let area = 0.5 * N as f64 * (std::f64::consts::TAU / N as f64).sin() * 0.01 * 0.01;
    let derived = start(&mut s, json!({"flow": 30.0 * area}));
    assert!((derived["mach"].as_f64().unwrap_or_else(|| panic!("{derived}")) / mach - 1.0).abs() < 1e-6, "{derived}");
    start(&mut s, json!({"speed": 3.0}));
    assert!(told(&s, "bp.physics.compressibility").is_none());

    // a pressure gives the speed it can where the way is narrowest: 3 bar 434 m/s out of the narrow end, and no more there
    // for the wide one before it; and how much flows is what the run is made for
    let pressure = json!({"type": "total_pressure_inlet", "total_pressure": 3e5});
    run(&mut s, "boundary.set", json!({"region": "Fluid volume", "name": "Inlet", "kind": pressure}));
    let mach = |s: &mut Session| run(s, "case.get", json!({}))["derived"]["mach"].as_f64().unwrap();
    assert!((mach(&mut s) - 1.275).abs() < 0.005, "{}", mach(&mut s));
    let shocks = told(&s, "bp.physics.shock_waves").unwrap();
    assert!(shocks.message.contains("Mach 1.28 (434 m/s in air at 15 °C)"), "{}", shocks.message);
    assert_eq!((names(&s.case.reports), s.case.headline_report().unwrap().name.as_str()), (vec!["Volume flow".to_string(), "Pressure drop".into()], "Volume flow"));
    // the density-based solver says the same, and there it is the mass that flows
    let fix = shocks.fix.unwrap();
    run(&mut s, &fix.command, fix.params);
    assert!((mach(&mut s) - 1.275).abs() < 0.005, "{}", mach(&mut s));
    assert_eq!(names(&s.case.reports)[0], "Mass flow");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn lids_go_on_a_part_and_come_off_again() {
    let d = folder("lids");
    let stl = pipe_stl(&d, "pipe.stl", 1.0, 0.06, 0.05);
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Pipe", "source": {"type": "discrete", "file": stl, "unit": "m"}}));
    run(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.02}, "placement": {"translate": [0.5, 0, 0]}}));
    let out = run(&mut s, "part.surface.close_openings", json!({"part": "Pipe", "name": "End"}));
    assert_eq!(out["surfaces"], json!(["Surface", "End 1", "End 2"]));
    assert_eq!((out["openings"].as_array().unwrap().len(), &out["openings"][0]["surface"]), (2, &json!("End 1")));
    assert!(out["next"].as_str().unwrap().contains("region.set"));
    assert!(execute(&mut s, "part.surface.close_openings", json!({"part": "Pipe"})).unwrap_err().message.contains("closed already"));
    assert!(execute(&mut s, "part.surface.close_openings", json!({"part": "Ball"})).unwrap_err().message.contains("no hollow"));
    run(&mut s, "part.surface.rename", json!({"part": "Pipe", "from": "End 2", "to": "Far end"}));
    run(&mut s, "part.surface.rename", json!({"part": "Pipe", "from": "Surface", "to": "Wall"}));
    // the ball is a body in the pipe's fluid
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    assert_eq!((&out["inside"]["bodies"], out["inside"]["openings"].as_array().unwrap().len()), (&json!(1), 2));
    assert_eq!(boundaries(&s), [("Inlet".to_string(), vec!["Pipe/End 1".to_string()]), ("Outlet".into(), vec!["Pipe/Far end".into()]), ("Part surface".into(), vec!["Pipe/Wall".into(), "Ball/Surface".into()])]);
    // a boundary of your own on a lid is told when the lid goes
    run(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Outlet", "surfaces": []}));
    run(&mut s, "boundary.add", json!({"region": "Tunnel", "boundary": {"name": "Vent", "surfaces": ["Pipe/Far end"], "type": "outlet", "pressure": 0.0}}));
    let out = run(&mut s, "part.surface.close_openings", json!({"part": "Pipe", "remove": true}));
    assert_eq!((&out["removed"], &out["surfaces"]), (&json!(["End 1", "Far end"]), &json!(["Wall"])));
    assert!(out["warning"].as_str().unwrap().contains("boundary \"Vent\" still names a lid"), "{out}");
    assert_eq!(s.case.tunnel.parts[0].surface_ops.len(), 1, "the wall keeps its name");
    let _ = std::fs::remove_dir_all(&d);
}

/// The menu entry `label` of the node at `path`, and the command it runs.
fn menu(s: &mut Session, path: &str, label: &str) -> Option<(String, Value)> {
    fn find(items: &Value, label: &str) -> Option<(String, Value)> {
        items.as_array()?.iter().find_map(|a| match a["label"] == label {
            true => Some((a["command"].as_str().unwrap_or_default().to_string(), a["params"].clone())),
            false => find(&a["items"], label),
        })
    }
    find(&run(s, "node.actions", json!({ "path": path }))["actions"], label)
}

#[test]
fn the_menus_close_a_pipe_and_put_the_fluid_in_it() {
    let d = folder("menus");
    let stl = pipe_stl(&d, "pipe.stl", 1.0, 0.06, 0.05);
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Pipe", "source": {"type": "discrete", "file": stl, "unit": "m"}}));
    run(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.02}, "placement": {"translate": [0.5, 0, 0]}}));
    let (close, open) = ("Close the openings with lids", "Take the lids off");
    // a ball has no openings
    assert!(menu(&mut s, "geometry/parts/Ball", close).is_none() && menu(&mut s, "geometry/parts/Pipe", open).is_none());
    // an imported part might have, and is told apart when it has no hollow: a rod
    let rod = pipe_stl(&d, "rod.stl", 1.0, 0.06, 0.0);
    run(&mut s, "parts.add", json!({"name": "Rod", "source": {"type": "discrete", "file": rod, "unit": "m"}, "placement": {"translate": [0, 1, 0]}}));
    for (part, enabled) in [("Pipe", true), ("Rod", false)] {
        let menu = run(&mut s, "node.actions", json!({ "path": format!("geometry/parts/{part}") }));
        let entry = menu["actions"].as_array().unwrap().iter().find(|a| a["label"] == close).unwrap().clone();
        assert_eq!(entry["enabled"], enabled, "{part}: {entry}");
        assert_eq!(entry["why_not"].as_str().is_some_and(|w| w.contains("no hollow")), !enabled, "{part}: {entry}");
    }
    run(&mut s, "parts.delete", json!({"name": "Rod"}));
    for (label, lids) in [(close, 1), (open, 0)] {
        let (id, p) = menu(&mut s, "geometry/parts/Pipe", label).unwrap_or_else(|| panic!("{label}"));
        run(&mut s, &id, p);
        assert_eq!(s.case.tunnel.parts[0].surface_ops.len(), lids, "{label}");
    }
    for (label, inside) in [("Inside the parts", true), ("Around the parts", false)] {
        let (id, p) = menu(&mut s, "regions/Tunnel", label).unwrap_or_else(|| panic!("{label}"));
        run(&mut s, &id, p);
        assert_eq!(s.case.fluid_inside(), inside, "{label}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_part_that_is_the_fluid_opens_where_a_boundary_says_so() {
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Duct", "source": {"type": "box", "size": [2.0, 1.0, 1.0]}}));
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    // its six sides are walls until you say otherwise
    assert_eq!(out["inside"]["openings"], json!([]));
    // nothing flows through it so far, so no run is made for its pressure drop: a torque leads once there is one
    let advice = |s: &mut Session| run(s, "advice.list", json!({}))["advice"].to_string();
    assert_eq!(s.case.headline_report(), None);
    assert!(!advice(&mut s).contains("\"report\":\"Pressure drop\""));
    run(&mut s, "report.add", json!({"report": {"name": "Torque", "type": "moment", "axis": [0, 0, 1], "about": [0, 0, 0]}}));
    assert_eq!(s.case.headline_report().map(|r| r.name.as_str()), Some("Torque"));
    let sides = s.case.tunnel.parts[0].surface_names(Path::new(".")).unwrap();
    assert_eq!(sides.len(), 6);
    let end = |x: f64| {
        let made = s.case.inside().unwrap().unwrap();
        let at = |p: &fluidcraft::inside::Piece| p.tris.iter().flatten().all(|v| (v[0] - x).abs() < 1e-9);
        made.pieces.iter().find(|p| at(p)).unwrap().name.clone()
    };
    let (a, b) = (end(-1.0), end(1.0));
    let walls = s.case.setup.regions.get(0).unwrap().boundary_for(&a).unwrap().name.clone();
    run(&mut s, "boundary.split", json!({"region": "Tunnel", "name": walls}));
    let piece = |s: &Session, name: &str| s.case.setup.regions.get(0).unwrap().boundary_for(name).unwrap().name.clone();
    let (a, b) = (piece(&s, &a), piece(&s, &b));
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": a, "type": "inlet"}));
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": b, "type": "outlet"}));
    let i = run(&mut s, "region.inside", json!({}));
    let of: Vec<_> = i["openings"].as_array().unwrap().iter().map(|o| (o["boundary"].as_str().unwrap(), o["type"].as_str().unwrap(), o["hydraulic_diameter_m"].as_f64().unwrap().round(), o["normal_out"][0].as_f64().unwrap().round())).collect();
    assert_eq!(of, [(a.as_str(), "inlet", 1.0, -1.0), (b.as_str(), "outlet", 1.0, 1.0)], "{i}");
    // four walls of 2 m² around 2 m³
    assert!((i["hydraulic_diameter_m"].as_f64().unwrap() - 1.0).abs() < 1e-9, "{i}");
}

/// Water in a pipe 0.1 m long and 20 mm wide with a wall 2 mm thick, at 0.02 m/s (Re 400), its
/// fluid inside it.
fn water_pipe(tag: &str) -> (Session, PathBuf) {
    let d = folder(tag);
    let stl = pipe_stl(&d, "pipe.stl", 0.1, 0.012, 0.01);
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "Pipe", "source": {"type": "discrete", "file": stl, "unit": "m"}}));
    run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    run(&mut s, "case.set", json!({"speed": 0.02, "out": d.join("out")}));
    run(&mut s, "physics.set", json!({"name": "Fluid", "turbulence": "laminar", "phases": {"type": "single", "material": "Water"}}));
    (s, d)
}

/// The advice and the checks now, by rule.
fn told(s: &Session, rule: &str) -> Option<fluidcraft_case::issue::Issue> {
    s.issues().into_iter().find(|i| i.rule == rule)
}

#[test]
fn the_turbulence_model_follows_the_reynolds_number_of_the_passage() {
    let (mut s, d) = water_pipe("turbulence");
    let model = |s: &Session| (s.case.setup.physics.get(0).unwrap().turbulence.id(), s.case.solver.method.clone());
    // the model you pick stays
    run(&mut s, "case.set", json!({"speed": 1.0}));
    assert_eq!(model(&s).0, "laminar");
    // the automatic one is laminar at Re 400 and k-ω SST at Re 20 000, for the solver too
    run(&mut s, "value.reset", json!({"node": "physics/Fluid", "field": "turbulence_choice"}));
    let (fast, by) = model(&s);
    assert_eq!(fast, "k_omega_sst");
    let why = run(&mut s, "value.explain", json!({"node": "physics/Fluid", "field": "turbulence_choice"})).to_string();
    assert!(why.contains("Reynolds number of the passages"), "{why}");
    run(&mut s, "case.set", json!({"speed": 0.02}));
    let (slow, then) = model(&s);
    assert!(slow == "laminar" && then != by, "{slow}: {then:?}");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn the_advice_and_the_values_are_those_of_a_passage() {
    let (mut s, d) = water_pipe("facts");
    let f = s.advice_facts();
    let p = f.passage.unwrap();
    assert!((p.speed - 0.02).abs() < 1e-12 && (p.diameter / 0.02 - 1.0).abs() < 0.01 && (350.0..450.0).contains(&p.re()), "{p:?}");
    assert!(f.flow.is_none() && f.domain.is_none(), "there is no body in a stream and no box");
    // laminar at Re 400, turbulent at 50 times the speed
    assert!(told(&s, "bp.physics.passage_regime").is_none());
    run(&mut s, "case.set", json!({"speed": 1.0}));
    let i = told(&s, "bp.physics.passage_regime").unwrap();
    assert!(i.message.contains("turbulent"), "{}", i.message);
    let fix = i.fix.unwrap();
    run(&mut s, &fix.command, fix.params.clone());
    assert!(told(&s, "bp.physics.passage_regime").is_none());
    // no sides of a box to size, and none to set
    let rows = run(&mut s, "value.list", json!({}));
    let of_box = |v: &&Value| v["field"].as_str().is_some_and(|f| f.starts_with("domain."));
    assert_eq!(rows["values"].as_array().unwrap().iter().filter(of_box).count(), 0);
    let e = execute(&mut s, "value.set", json!({"node": "regions/Tunnel", "field": "domain.x_min", "value": 3.0})).unwrap_err();
    assert!(e.message.contains("inside the parts"), "{}", e.message);
    // the plan: no box and no wake, the passage's own size, and the openings
    let plan = run(&mut s, "mesh.plan", json!({}));
    assert!(plan.get("wake").is_none() && plan["inside"]["openings"] == json!(["Pipe/Opening 1", "Pipe/Opening 2"]), "{plan}");
    assert!((plan["hydraulic_diameter"].as_f64().unwrap() / 0.02 - 1.0).abs() < 0.01, "{plan}");
    let fields: Vec<&str> = plan["sizes"].as_array().unwrap().iter().filter_map(|v| v["field"].as_str()).collect();
    assert!(fields.contains(&"base_size") && !fields.iter().any(|f| f.contains("wake")), "{fields:?}");
    // a new refinement zone is as wide as the pipe
    let z = run(&mut s, "mesh.zone.add", json!({}));
    assert!((z["zone"]["shape"]["radius"].as_f64().unwrap() / 0.01 - 1.0).abs() < 0.01, "{z}");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn a_mesher_that_only_works_around_the_parts_is_told_with_a_fix() {
    let (mut s, d) = water_pipe("mesher");
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    let set = |s: &mut Session, field: &str, v: Value| run(s, "value.set", json!({"node": mesh, "field": field, "value": v}));
    for (field, value, rule) in [("mesher", json!("polyhedral"), "mesh.inside_mesher"), ("adaptive_quality", json!(true), "mesh.inside_adaptive")] {
        assert!(told(&s, rule).is_none());
        set(&mut s, field, value);
        let fix = told(&s, rule).unwrap().fix.unwrap();
        run(&mut s, &fix.command, fix.params);
        assert!(told(&s, rule).is_none());
    }
    // chosen for the flow around the pipe, it goes when the fluid moves inside
    run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "around", "automatic": true}}));
    set(&mut s, "mesher", json!("polyhedral"));
    let out = run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"fluid": "inside"}}));
    assert!(out["notes"].to_string().contains("trimmed hexahedra now"), "{out}");
    assert!(told(&s, "mesh.inside_mesher").is_none());
    let _ = std::fs::remove_dir_all(&d);
}

/// A name in OpenFOAM is one word, and FluidCraft calls a part's surfaces "Pipe/Opening 1": a mesh written with
/// those names could not be read, not even here. Read here again it has them, so each surface goes to its boundary.
#[test]
fn a_mesh_written_for_openfoam_can_be_read_back() {
    let (mut s, d) = water_pipe("foam");
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    run(&mut s, "value.set", json!({"node": mesh, "field": "base_size", "value": "5 mm"}));
    run(&mut s, "value.set", json!({"node": mesh, "field": "prism_layers", "value": 0}));
    let to = d.join("polyMesh");
    let wrote = run(&mut s, "mesh.export", json!({"path": to, "format": "openfoam"}));
    assert_eq!((&wrote["renamed"]["Pipe/Opening 1"], &wrote["renamed"]["Pipe/Opening 2"]), (&json!("Pipe_Opening_1"), &json!("Pipe_Opening_2")), "{wrote}");
    let read = run(&mut s, "mesh.import", json!({"path": to, "name": "Read back"}));
    let names: Vec<&str> = read["patches"].as_array().unwrap().iter().filter_map(|x| x["name"].as_str()).collect();
    assert!(names.contains(&"Pipe/Opening 1") && names.contains(&"Pipe/Opening 2"), "{read}");
    // ParaView's file keeps the names as they are
    assert!(run(&mut s, "mesh.export", json!({"path": d.join("pipe.vtu")})).get("renamed").is_none());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn the_heat_made_in_a_pipes_wall_leaves_with_the_water() {
    // 50 W in the wall and nothing through its outside: the water takes all of it, and warms by
    // Q / (ρ U A c_p)
    let (mut s, d) = water_pipe("heat");
    run(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
    run(&mut s, "solid.add", json!({"solid": {"name": "Wall", "shape": {"type": "part", "part": "Pipe"}, "material": "Copper", "heat_source": {"type": "total", "value": 50.0}}}));
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    run(&mut s, "value.set", json!({"node": mesh, "field": "base_size", "value": "2.5 mm"}));
    run(&mut s, "value.set", json!({"node": mesh, "field": "prism_layers", "value": 2}));
    run(&mut s, "report.add", json!({"report": {"name": "Heat", "type": "surface", "statistic": "integral", "field": "Wall heat flux", "parts": ["Pipe/Surface"]}}));
    run(&mut s, "report.add", json!({"report": {"name": "Warm", "type": "surface", "statistic": "mass_flow_average", "field": "Temperature", "parts": ["Outlet"]}}));
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 150}}));
    let errors: Vec<_> = s.issues().into_iter().filter(|i| i.is_error()).collect();
    assert!(errors.is_empty(), "{errors:?}");
    run(&mut s, "run.start", json!({}));
    let st = run(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let latest = |r: &str| st["reports"][r]["latest"].as_f64().unwrap();
    assert!((latest("Heat") / 50.0 - 1.0).abs() < 1e-3, "{} W go into the water", latest("Heat"));
    let area = 0.5 * N as f64 * (std::f64::consts::TAU / N as f64).sin() * 0.01 * 0.01;
    let water = s.case.setup.material("Water").unwrap();
    let warmer = 50.0 / (water.density * 0.02 * area * water.thermal.unwrap().specific_heat);
    assert!(((latest("Warm") - 293.15) / warmer - 1.0).abs() < 0.01, "{} K warmer, not {warmer}", latest("Warm") - 293.15);
    // the outside of the pipe, on the same surface as its bore, takes none of it
    assert!(st["summary"].as_str().unwrap().contains("touches neither the fluid nor another solid; no heat crosses it there"), "{st}");
    let _ = std::fs::remove_dir_all(&d);
}
