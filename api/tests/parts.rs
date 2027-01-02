// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case's parts through the command layer, as an agent or Studio's tree changes them: add,
//! list, set, rename and delete; an STL case that keeps its part; and a parameter study that
//! varies a part's value.

use fluidcraft::parts::{LengthUnit, PartSource};
use fluidcraft_api::{execute, Session};
use serde_json::json;

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-parts-api-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn parts_are_added_changed_renamed_and_deleted() {
    let dir = tmp("edit");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let l = execute(&mut s, "parts.list", json!({})).unwrap().json;
    assert_eq!(l["parts"], json!([]));
    assert!(l["note"].as_str().unwrap().contains("parts.add"), "{l}");

    let r = execute(&mut s, "parts.add", json!({"source": {"type": "sphere", "radius": 0.05}})).unwrap().json;
    assert_eq!(r["added"]["name"], "Sphere", "{r}");
    assert_eq!(r["added"]["kind"], "sphere");
    assert_eq!(r["added"]["surfaces"], json!(["Sphere/Surface"]));
    assert_eq!(r["node"], "geometry/parts/Sphere");
    // the session's part is made from the parts (file units are metres here)
    assert_eq!(s.case.tunnel.scale, 1.0);
    let size = s.part.as_ref().expect("a part").size;
    assert!((size[0] - 0.1).abs() < 1e-3, "{size:?}");

    // a second sphere gets a name of its own
    execute(&mut s, "parts.add", json!({"source": {"type": "sphere", "radius": 0.02}, "placement": {"translate": [0.2, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "parts.add", json!({"name": "Plate", "source": {"type": "box", "size": [0.01, 0.2, 0.2]}})).unwrap();
    let l = execute(&mut s, "parts.list", json!({})).unwrap().json;
    let names: Vec<&str> = l["parts"].as_array().unwrap().iter().map(|p| p["name"].as_str().unwrap()).collect();
    assert_eq!(names, ["Sphere", "Sphere 2", "Plate"]);
    assert_eq!(l["parts"][2]["surfaces"].as_array().unwrap().len(), 6, "{l}");
    let targets: Vec<&str> = l["parts"][0]["values"].as_array().unwrap().iter().map(|v| v["target"].as_str().unwrap()).collect();
    assert!(targets.contains(&"Sphere/radius") && targets.contains(&"Sphere/rotate.z") && targets.contains(&"Sphere/scale"), "{targets:?}");
    assert_eq!(l["parts"][0]["values"][0]["unit"], "m");
    assert_eq!(execute(&mut s, "case.get", json!({})).unwrap().json["tunnel"]["parts"].as_array().map(Vec::len), Some(3));

    // a taken name, a name with a slash and a part that cannot be made change nothing
    assert!(execute(&mut s, "parts.add", json!({"name": "Plate", "source": {"type": "sphere", "radius": 0.01}})).unwrap_err().message.contains("already"));
    assert!(execute(&mut s, "parts.add", json!({"name": "A/B", "source": {"type": "sphere", "radius": 0.01}})).is_err());
    assert!(execute(&mut s, "parts.add", json!({"source": {"type": "discrete", "file": dir.join("missing.stl")}})).is_err());
    assert!(execute(&mut s, "parts.add", json!({"source": {"type": "sphere", "radius": 0.0}})).is_err());
    assert_eq!(s.case.tunnel.parts.len(), 3);

    // values by the names a study uses, with units; the geometry follows
    let r = execute(&mut s, "parts.set", json!({"name": "Sphere", "values": {"radius": "100 mm", "translate.y": 0.5}})).unwrap().json;
    assert_eq!(s.case.tunnel.parts[0].source, PartSource::Sphere { radius: 0.1 });
    assert_eq!(s.case.tunnel.parts[0].placement.translate[1], 0.5);
    assert!((r["part"]["size_m"][0].as_f64().unwrap() - 0.2).abs() < 2e-3, "{r}");
    let bad = execute(&mut s, "parts.set", json!({"name": "Sphere", "values": {"size.x": 1}})).unwrap_err();
    assert!(bad.message.contains("radius"), "the error lists the values the part has: {}", bad.message);
    assert!(execute(&mut s, "parts.set", json!({"name": "Sphere", "values": {"radius": -1}})).is_err());
    assert!(execute(&mut s, "parts.set", json!({"name": "Sphere"})).is_err(), "nothing to change");
    assert!(execute(&mut s, "parts.set", json!({"name": "Nope", "values": {"radius": 1}})).unwrap_err().message.contains("Sphere 2"));
    assert_eq!(s.case.tunnel.parts[0].source, PartSource::Sphere { radius: 0.1 }, "a failed change changes nothing");

    // a new source as a whole keeps the placement
    execute(&mut s, "parts.set", json!({"name": "Sphere 2", "source": {"type": "cylinder", "radius": 0.01, "length": 0.1, "axis": "y"}})).unwrap();
    assert!(matches!(s.case.tunnel.parts[1].source, PartSource::Cylinder { .. }));
    assert_eq!(s.case.tunnel.parts[1].placement.translate[0], 0.2);
    // and an undo puts the sphere back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert_eq!(s.case.tunnel.parts[1].source, PartSource::Sphere { radius: 0.02 });

    // a renamed part takes the reports on its surfaces and the study's variables along
    execute(&mut s, "report.add", json!({"report": {"name": "Plate drag", "type": "force", "direction": [1, 0, 0], "surfaces": ["Plate/*"]}})).unwrap();
    s.case.study.variables.push(fluidcraft::study::Variable { target: "Plate/size.x".into(), values: vec![fluidcraft::study::Value::Number(0.02)] });
    let r = execute(&mut s, "parts.rename", json!({"name": "Plate", "new_name": "Fin"})).unwrap().json;
    assert_eq!(r["node"], "geometry/parts/Fin");
    assert_eq!(s.case.reports.by_name("Plate drag").unwrap().surfaces, ["Fin/*"]);
    assert_eq!(s.case.study.variables[0].target, "Fin/size.x");
    assert!(execute(&mut s, "parts.rename", json!({"name": "Fin", "new_name": "Sphere"})).is_err(), "a taken name");
    assert!(execute(&mut s, "parts.rename", json!({"name": "Fin", "new_name": "F*"})).is_err());

    // deleting a part says what still names it
    let r = execute(&mut s, "parts.delete", json!({"name": "Fin"})).unwrap().json;
    let w = r["warning"].as_str().unwrap();
    assert!(w.contains("report \"Plate drag\", study input Fin/size.x still name the deleted part"), "{w}");

    // deleting the last part leaves the case without geometry
    let r = execute(&mut s, "parts.delete", json!({"name": "Sphere 2"})).unwrap().json;
    assert_eq!(r["parts"], json!(["Sphere"]));
    let r = execute(&mut s, "parts.delete", json!({"name": "Sphere"})).unwrap().json;
    assert!(r["note"].as_str().unwrap().contains("no geometry"), "{r}");
    assert!(s.part.is_none());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_stl_case_keeps_its_part_when_parts_are_added() {
    let dir = tmp("stl");
    let stl = dir.join("ball.stl");
    // a 100 mm ball, in millimetres
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 50.0, 2)).unwrap();
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "mm"})).unwrap();
    let before = s.part.as_ref().unwrap().size;
    let l = execute(&mut s, "parts.list", json!({})).unwrap().json;
    assert!(l["note"].as_str().unwrap().contains("ball.stl"), "{l}");

    let r = execute(&mut s, "parts.add", json!({"name": "Sting", "source": {"type": "cylinder", "radius": 0.005, "length": 0.2, "axis": "x"}, "placement": {"translate": [0.15, 0.0, 0.0]}})).unwrap().json;
    assert!(r["note"].as_str().unwrap().contains("\"Part\""), "{r}");
    assert_eq!(r["parts"], json!(["Part", "Sting"]));
    assert_eq!(s.case.tunnel.parts[0].source, PartSource::Discrete { file: stl.clone(), unit: LengthUnit::Mm, solid: None });
    // the ball is as large as before (in the case's millimetres), and the sting reaches out behind it
    let after = s.part.as_ref().unwrap().size;
    assert!((after[1] - before[1]).abs() < 1e-9 * before[1], "{before:?} {after:?}");
    assert!((after[0] - 300.0).abs() < 1.0, "from the ball's front at -50 mm to the sting's end at 250 mm: {after:?}");

    // each part has its own unit: the tunnel's STL import and unit are refused
    let e = execute(&mut s, "geometry.import", json!({"path": stl})).unwrap_err();
    assert!(e.message.contains("parts.add") && e.message.contains("Part, Sting"), "{}", e.message);
    assert!(execute(&mut s, "case.set", json!({"unit": "m"})).unwrap_err().message.contains("parts.set"));
    assert!(execute(&mut s, "case.set", json!({"speed": 3.0})).is_ok(), "other tunnel settings still change");

    // the case file keeps the parts
    let file = dir.join("sting.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    assert_eq!(t.case.tunnel.parts, s.case.tunnel.parts);
    assert_eq!(t.part.as_ref().unwrap().size, after);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_study_varies_a_part_value() {
    let dir = tmp("study");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    // a study of part values needs parts
    let e = execute(&mut s, "study.plan", json!({"parameters": [{"key": "Ball/radius", "values": [1]}]})).unwrap_err();
    assert!(e.message.contains("no parts"), "{}", e.message);
    execute(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}})).unwrap();
    execute(&mut s, "case.set", json!({"speed": 2.0, "cells": 8, "flow_throughs": 0.1, "device": "cpu"})).unwrap();
    // a value the part does not have, one it cannot take, and a part the case does not have
    let e = execute(&mut s, "study.plan", json!({"parameters": [{"key": "Ball/size.x", "values": [1]}]})).unwrap_err();
    assert!(e.message.contains("radius"), "{}", e.message);
    let e = execute(&mut s, "study.plan", json!({"parameters": [{"key": "Ball/radius", "values": [0.5, -1]}]})).unwrap_err();
    assert!(e.message.contains("positive"), "{}", e.message);
    assert!(execute(&mut s, "study.plan", json!({"parameters": [{"key": "Bal/radius", "values": [1]}]})).unwrap_err().message.contains("no part"));
    let e = execute(&mut s, "study.plan", json!({"parameters": [{"key": "colour", "values": [1]}]})).unwrap_err();
    assert!(e.message.contains("speed") && e.message.contains("Part/value"), "{}", e.message);

    let params = json!([{"key": "Ball/radius", "values": [0.4, 0.6]}]);
    let plan = execute(&mut s, "study.plan", json!({"parameters": params})).unwrap().json;
    assert_eq!(plan["count"], 2, "{plan}");
    assert_eq!(plan["invalid"], 0, "{plan}");
    assert_eq!(plan["parameters"][0]["unit"], "m");
    assert_eq!(plan["parameters"][0]["label"], "Ball radius");
    assert_eq!(plan["variants"][1]["settings"]["Ball/radius"], 0.6);
    let v = fluidcraft_report::study::Variant { id: "V02".into(), values: vec![0.6.into()] };
    let p: Vec<fluidcraft_report::study::Parameter> = serde_json::from_value(plan["parameters"].clone()).unwrap();
    let vs = fluidcraft_api::study::variant_session(&s, &p, &v).unwrap();
    assert_eq!(vs.case.tunnel.parts[0].source, PartSource::Sphere { radius: 0.6 }, "the variant's case has its own ball");

    execute(&mut s, "study.start", json!({"parameters": params, "name": "Ball size"})).unwrap();
    let mut st = json!(null);
    for _ in 0..60 {
        st = execute(&mut s, "study.status", json!({"wait_s": 10})).unwrap().json;
        if st["state"] != "running" {
            break;
        }
    }
    assert_eq!(st["state"], "finished", "{st}");
    // each variant ran with its own ball: the larger one has the larger drag
    let drag: Vec<f64> = st["outcomes"].as_array().unwrap().iter().map(|o| o["goals"]["Drag force"].as_f64().expect("drag")).collect();
    assert!(drag[1] > 1.3 * drag[0], "drag of the 0.4 m and the 0.6 m ball: {drag:?}");
    // the session's own case keeps its ball
    assert_eq!(s.case.tunnel.parts[0].source, PartSource::Sphere { radius: 0.5 });
    std::fs::remove_dir_all(&dir).ok();
}

/// A part's placement follows parameters (ƒx): a turn written in degrees is bound as an angle,
/// the part is made again where it is now, and its numbers stay bound when it is renamed.
#[test]
fn a_parts_placement_follows_parameters() {
    let dir = tmp("bind");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    execute(&mut s, "parts.add", json!({"name": "Plate", "source": {"type": "box", "size": [0.01, 0.2, 0.2]}})).unwrap();
    execute(&mut s, "parameter.add", json!({"name": "x0", "value": "250 mm"})).unwrap();
    execute(&mut s, "parameter.add", json!({"name": "yaw", "value": "15 deg"})).unwrap();
    let node = "geometry/parts/Plate";
    let r = execute(&mut s, "value.bind", json!({"node": node, "field": "placement.translate.0", "expression": "${x0}"})).unwrap().json;
    assert_eq!(r["text"], "0.25 m", "{r}");
    execute(&mut s, "value.bind", json!({"node": node, "field": "placement.rotate.2", "expression": "2 * yaw"})).unwrap();
    let p = &s.case.tunnel.parts[0].placement;
    assert_eq!(p.translate[0], 0.25);
    assert!((p.rotate[2] - 30.0).abs() < 1e-9, "kept in degrees: {:?}", p.rotate);
    assert_eq!(p.rotate[0], 0.0, "a turn the binding leaves keeps its number");
    // a speed is no length; a plain number of a turn is in radians, as every bound angle
    let e = execute(&mut s, "value.bind", json!({"node": node, "field": "placement.translate.1", "expression": "3 m/s"})).unwrap_err();
    assert!(e.message.contains("a length"), "{e}");
    // the parameter changes: the part moves, and is made again there
    execute(&mut s, "parameter.set", json!({"name": "x0", "value": "0.5 m"})).unwrap();
    assert_eq!(s.case.tunnel.parts[0].placement.translate[0], 0.5);
    assert!(s.part.is_some(), "the part is made");
    // renamed, it keeps following
    execute(&mut s, "parts.rename", json!({"name": "Plate", "new_name": "Fin"})).unwrap();
    assert!(s.case.bindings.iter().all(|b| b.node == "geometry/parts/Fin"), "{:?}", s.case.bindings);
    execute(&mut s, "parameter.set", json!({"name": "yaw", "value": "10 deg"})).unwrap();
    assert!((s.case.tunnel.parts[0].placement.rotate[2] - 20.0).abs() < 1e-9);
    // let go, it keeps the value it has
    execute(&mut s, "value.unbind", json!({"node": "geometry/parts/Fin", "field": "placement.rotate.2"})).unwrap();
    execute(&mut s, "parameter.set", json!({"name": "yaw", "value": "5 deg"})).unwrap();
    assert!((s.case.tunnel.parts[0].placement.rotate[2] - 20.0).abs() < 1e-9);
    std::fs::remove_dir_all(&dir).ok();
}

/// SET-14: part.set places a part as a whole, turned and scaled about its centre unless it says
/// the origin; a quarter turn of Studio's is such a placement. The case's one STL part becomes a
/// part of its own, also in a case of the setup tree; a lifeboat's hull stays where its file puts
/// it.
#[test]
fn a_part_is_placed_about_its_centre_or_the_origin() {
    use fluidcraft::parts::{Pivot, Placement};
    let dir = tmp("place");
    let stl = dir.join("ball.stl");
    // a ball 10 m along X from the origin of its file
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([10.0, 0.0, 0.0], 0.5, 2)).unwrap();
    let near = |a: [f64; 3], b: [f64; 3]| (0..3).all(|i| (a[i] - b[i]).abs() < 1e-6);
    let centre = |s: &Session, i: usize| {
        let (lo, hi) = s.case.tunnel.parts[i].surface(&dir).unwrap().aabb();
        [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]))
    };
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let schema = fluidcraft_api::commands::find("part.set").expect("a command").input_schema().to_string();
    assert!(schema.contains("pivot") && schema.contains("centre") && schema.contains("origin"), "{schema}");

    // the case's one STL part, placed, becomes a part of its own; it turns in place
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    let r = execute(&mut s, "part.set", json!({"name": "Part", "placement": {"rotate": [0.0, 0.0, 90.0]}})).unwrap().json;
    assert_eq!(r["node"], "geometry/parts/Part", "{r}");
    assert!(r["note"].as_str().unwrap().contains("a part of its own"), "{r}");
    assert_eq!(r["part"]["placement"]["pivot"], "centre");
    assert_eq!(s.case.tunnel.parts.len(), 1);
    assert!(near(centre(&s, 0), [10.0, 0.0, 0.0]), "{:?}", centre(&s, 0));
    let undo = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(undo["undone"], "place part \"Part\"", "{undo}");
    assert!(s.case.tunnel.parts.is_empty(), "one undo step");

    // about the origin of its file it swings round; moved after it is turned
    execute(&mut s, "part.set", json!({"name": "Part", "placement": {"translate": [0.0, 0.0, 1.0], "rotate": [0.0, 0.0, 90.0], "pivot": "origin"}})).unwrap();
    assert!(near(centre(&s, 0), [0.0, 10.0, 1.0]), "{:?}", centre(&s, 0));
    // a quarter turn about X through the pivot, after the turn it has (Studio's 90° about X)
    let turned = s.case.tunnel.parts[0].placement.turned(0, 90.0);
    execute(&mut s, "part.set", json!({"name": "Part", "placement": turned})).unwrap();
    assert!(near(centre(&s, 0), [0.0, 0.0, 11.0]), "Y towards Z, about the origin moved to Z 1: {:?}", centre(&s, 0));

    // a new part takes its centre; parts.set's values keep the pivot
    execute(&mut s, "parts.add", json!({"name": "Ball 2", "source": {"type": "discrete", "file": stl, "unit": "m"}})).unwrap();
    assert_eq!(s.case.tunnel.parts[1].placement, Placement::centred());
    execute(&mut s, "parts.set", json!({"name": "Ball 2", "values": {"scale": 2}})).unwrap();
    assert_eq!(s.case.tunnel.parts[1].placement.pivot, Pivot::Centre);
    assert!(near(centre(&s, 1), [10.0, 0.0, 0.0]), "it grows in place: {:?}", centre(&s, 1));
    // what is refused: a field it does not know, a scale not above 0, a part there is not
    assert_eq!(execute(&mut s, "part.set", json!({"name": "Part", "placement": {"rotation": [0.0, 0.0, 9.0]}})).unwrap_err().code, "bad_params");
    assert!(execute(&mut s, "part.set", json!({"name": "Part", "placement": {"scale": 0.0}})).is_err());
    assert!(execute(&mut s, "part.set", json!({"name": "Nope", "placement": {}})).unwrap_err().message.contains("Ball 2"));

    // the case file keeps the pivots
    let file = dir.join("placed.fluidcraft.toml");
    execute(&mut s, "case.save", json!({"path": file})).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains("pivot = \"origin\"") && text.contains("pivot = \"centre\""), "{text}");
    let mut t = Session::default();
    execute(&mut t, "case.open", json!({"path": file})).unwrap();
    assert_eq!(t.case.tunnel.parts, s.case.tunnel.parts);

    // a wind tunnel set up in the setup tree (a region of its own) places its STL part too
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "region.add", json!({"name": "Inner"})).unwrap();
    assert!(fluidcraft_api::setupedit::is_setup_case(&s.case.setup));
    assert_eq!(fluidcraft_api::commands::stl_part_placeable(&s.case), Ok(()));
    execute(&mut s, "part.set", json!({"name": "Part", "placement": {"translate": [1.0, 0.0, 0.0]}})).unwrap();
    assert!(near(centre(&s, 0), [11.0, 0.0, 0.0]), "{:?}", centre(&s, 0));
    assert!(s.case.setup.regions.by_name("Inner").is_some(), "the setup keeps what you made");
    let surfaces = s.case.tunnel.parts[0].surface_names(&dir).unwrap();
    let walls: Vec<&String> = s.case.setup.regions.get(0).unwrap().boundaries.iter().flat_map(|b| &b.surfaces).filter(|x| x.starts_with("Part/")).collect();
    assert!(!walls.is_empty() && walls.iter().all(|x| surfaces.iter().any(|n| **x == format!("Part/{n}"))), "{walls:?} {surfaces:?}");

    // a lifeboat's hull stays where its file puts it
    let mut s = Session::default();
    let inputs = json!({"template": "free_fall_lifeboat", "hull": stl, "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0});
    execute(&mut s, "template.apply", json!({"inputs": inputs})).unwrap();
    let hull = fluidcraft_api::commands::stl_part_name_of(&s.case);
    let e = execute(&mut s, "part.set", json!({"name": hull, "placement": {"rotate": [0.0, 0.0, 90.0]}})).unwrap_err();
    assert!(e.message.contains("hull of body") && e.message.contains("coordinates of the file"), "{}", e.message);
    assert!(s.case.tunnel.parts.is_empty());
    std::fs::remove_dir_all(&dir).ok();
}

/// SET-15: geometry.import takes several files at once, a unit each (µm and ft too; guessed when
/// not given), each a part of the case, or each solid of an STL file a part; one undo step. One
/// STL file still takes the place of the case's part.
#[test]
fn several_files_are_imported_with_a_unit_each() {
    let dir = tmp("import");
    // a ball one unit across, and a file with two solids
    let ball = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&ball, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let two = dir.join("two.stl");
    std::fs::write(
        &two,
        "solid Left\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid Left\n\
         solid Right\nfacet normal 0 0 1\nouter loop\nvertex 2 0 0\nvertex 3 0 0\nvertex 2 1 0\nendloop\nendfacet\nendsolid Right\n",
    )
    .unwrap();
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let schema = fluidcraft_api::commands::find("geometry.import").expect("a command").input_schema().to_string();
    assert!(schema.contains("per_solid") && schema.contains("\"ft\"") && schema.contains("\"um\""), "{schema}");

    let r = execute(&mut s, "geometry.import", json!({"files": [{"path": ball, "unit": "ft"}, {"path": two}]})).unwrap().json;
    assert_eq!(r["added"], json!(["ball", "two"]), "{r}");
    assert!(r["note"].as_str().unwrap().contains("the unit of two.stl is taken to be m"), "{r}");
    assert_eq!(s.case.tunnel.parts[0].source, PartSource::Discrete { file: ball.clone(), unit: LengthUnit::Ft, solid: None });
    let (lo, hi) = s.case.tunnel.parts[0].surface(&dir).unwrap().aabb();
    assert!((hi[0] - lo[0] - 0.3048).abs() < 1e-9, "a foot across: {lo:?} {hi:?}");
    let undo = execute(&mut s, "case.undo", json!({})).unwrap().json;
    assert_eq!(undo["undone"], "import 2 files", "{undo}");
    assert!(s.case.tunnel.parts.is_empty(), "one undo step");

    // a part for each solid, named after it
    let r = execute(&mut s, "geometry.import", json!({"files": [{"path": two, "unit": "mm"}], "parts": "per_solid"})).unwrap().json;
    assert_eq!(r["added"], json!(["Left", "Right"]), "{r}");
    let surfaces: Vec<Vec<String>> = s.case.tunnel.parts.iter().map(|p| p.surface_names(&dir).unwrap()).collect();
    assert_eq!(surfaces, [vec!["Left".to_string()], vec!["Right".to_string()]]);
    // what is refused, changing nothing: a file and files, a file not read, a solid of a STEP file
    assert!(execute(&mut s, "geometry.import", json!({"path": ball, "files": [{"path": two}]})).is_err());
    assert!(execute(&mut s, "geometry.import", json!({"files": [{"path": ball}, {"path": dir.join("missing.stl")}]})).is_err());
    assert_eq!(s.case.tunnel.parts.len(), 2, "nothing added");
    assert_eq!(execute(&mut s, "geometry.import", json!({"files": [{"path": ball, "unit": "yd"}]})).unwrap_err().code, "bad_params");

    // the case's one STL part, in micrometres
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let r = execute(&mut s, "geometry.import", json!({"path": ball, "unit": "um"})).unwrap().json;
    assert_eq!(s.case.tunnel.scale, 1e-6);
    assert_eq!(r["tunnel"]["unit"], "um", "{r}");
    execute(&mut s, "case.set", json!({"unit": "ft"})).unwrap();
    assert_eq!(s.case.tunnel.scale, 0.3048);
    std::fs::remove_dir_all(&dir).ok();
}

/// A new wind tunnel takes a part that carries its own unit (3MF, and STEP through SolidCraft) as
/// well as an STL file, on the ground too; so does geometry.import's one `path`. A part that
/// cannot be read leaves an empty tunnel and says why.
#[test]
fn a_new_tunnel_takes_a_part_that_carries_its_unit() {
    let dir = tmp("template-3mf");
    let ball = dir.join("ball.3mf");
    let tris = fluidcraft::stl::icosphere([0.0, 0.0, 0.3], 0.05, 2);
    fluidcraft::threemf::write(&ball, &[fluidcraft::threemf::Body { name: "Ball".into(), tris, ..Default::default() }]).unwrap();
    let mut s = Session::default();
    // (a unit picked for an STL file does not scale it)
    let r = execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": ball, "scale": 0.001, "speed": 5.0, "ground": true}})).unwrap().json;
    assert!(r["part_not_read"].is_null(), "{r}");
    assert_eq!(r["notes"], json!(["ball is 0.1 m along the flow, 0.1 m across it and 0.1 m high"]), "{r}");
    assert_eq!((s.case.tunnel.parts.len(), s.case.tunnel.scale, s.case.tunnel.speed), (1, 1.0, 5.0));
    let size = s.part.as_ref().expect("the part is made").size;
    assert!((size[0] - 0.1).abs() < 1e-3, "ten centimetres across: {size:?}");
    let floor = s.case.setup.regions.get(0).unwrap().domain.z_min;
    assert!(floor.abs() < 1e-9, "the tunnel's floor touches it: {floor}");
    // one step back
    execute(&mut s, "case.undo", json!({})).unwrap();
    assert!(s.case.tunnel.parts.is_empty());

    let mut s = Session::default();
    let r = execute(&mut s, "geometry.import", json!({"path": ball})).unwrap().json;
    assert_eq!((&r["added"], s.case.tunnel.parts.len()), (&json!(["ball"]), 1), "{r}");

    for (name, text) in [("broken.3mf", "not a package"), ("empty.stl", "solid nothing\nendsolid nothing\n")] {
        let file = dir.join(name);
        std::fs::write(&file, text).unwrap();
        let mut s = Session::default();
        let r = execute(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": file, "ground": true}})).unwrap().json;
        assert!(r["part_not_read"].as_str().is_some_and(|e| e.contains(name)), "{r}");
        assert_eq!(r["notes"].as_array().map(Vec::len), Some(1), "what follows from it is not told: {r}");
        assert!(s.part.is_none() && s.case.tunnel.parts.is_empty());
    }
    std::fs::remove_dir_all(&dir).ok();
}
