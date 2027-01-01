// SPDX-License-Identifier: AGPL-3.0-or-later
//! A study of the wind comfort round a building through the command layer, as an agent runs it: set up, climate
//! read from a weather file, the directions run one by one, stopped and gone on with, and judged by one standard
//! and another without a new run; in the lattice Boltzmann solver, and one direction in the finite volumes.

use fluidcraft::preflight::{level_of, Level};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

fn folder(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-wind-comfort-api-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")).json
}

fn refused(s: &mut Session, id: &str, p: Value) -> String {
    execute(s, id, p).err().unwrap_or_else(|| panic!("{id} went well")).message
}

/// The file of the wind from `from` with this ending, in the folder `study` that a study keeps its directions in.
fn of_direction(study: &Path, from: &str, ending: &str) -> PathBuf {
    let mut found: Vec<PathBuf> = std::fs::read_dir(study).unwrap().map(|f| f.unwrap().path()).collect();
    found.retain(|f| f.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with(&format!("from_{from}-")) && n.ends_with(ending)));
    assert_eq!(found.len(), 1, "{found:?}");
    found.remove(0)
}

/// A house 8 × 8 × 6 m on the ground, the wind of open farmland on it, 8 m/s at 10 m. The points of a lattice 1 m
/// apart are half a metre from its walls, whichever way it is turned.
fn house() -> Session {
    let mut s = Session::default();
    run(&mut s, "parts.add", json!({"name": "House", "source": {"type": "box", "size": [8.0, 8.0, 6.0]}, "placement": {"translate": [0.0, 0.0, 3.0]}}));
    run(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let ground = "Tunnel sides \u{2212}Z";
    run(&mut s, "boundary.type", json!({"region": "Tunnel", "name": ground, "type": "wall"}));
    run(&mut s, "boundary.roughness", json!({"region": "Tunnel", "name": ground, "roughness": {"type": "roughness_length", "length": 0.1}}));
    run(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 16.0, "x_max": 30.0, "y_min": 16.0, "y_max": 16.0, "z_min": 0.0, "z_max": 18.0}}));
    run(&mut s, "case.set", json!({"speed": 8.0}));
    s
}

fn wind(s: &mut Session) {
    run(s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.1}}));
}

/// A year of hours in the way of KNMI and others: a south-westerly that blows harder than the rest.
fn weather(dir: &Path) -> PathBuf {
    let mut text = String::from("time,wind_speed_10m (m/s),wind_direction_10m (°)\n");
    for h in 0..8760u32 {
        // spread over the directions, half of the hours from between south and west
        let from = if h % 2 == 0 { 180.0 + f64::from(h * 7 % 91) } else { f64::from(h * 13 % 360) };
        let speed = 0.5 + f64::from(h * 31 % 97) / 97.0 * if (180.0..=270.0).contains(&from) { 14.0 } else { 7.0 };
        text += &format!("2025-01-01T{h},{speed:.1},{from:.0}\n");
    }
    let f = dir.join("weather.csv");
    std::fs::write(&f, text).unwrap();
    f
}

/// The share of the inlet's wind at a place when it blows from each direction, by bearing.
fn at(r: &Value, i: usize) -> Vec<(f64, f64)> {
    let list = r["at"][i]["wind_by_direction"].as_array().unwrap_or_else(|| panic!("{r}"));
    list.iter().map(|d| (d["from"].as_f64().unwrap(), d["share_of_inlet_wind"].as_f64().unwrap_or(f64::NAN))).collect()
}

#[test]
fn a_study_runs_every_direction_and_judges_the_ground_by_any_standard() {
    let dir = folder("lattice");
    let mut s = house();
    let file = dir.join("house.fluidcraft.toml");
    // what is missing is said, one thing at a time
    let r = run(&mut s, "wind_comfort.set", json!({"directions": 4}));
    assert!(r["not_ready"].as_str().is_some_and(|m| m.contains("boundary.wind")), "{r}");
    assert!(refused(&mut s, "wind_comfort.start", json!({})).contains("boundary.wind"));
    wind(&mut s);
    // cells of 1 m, and a run of a third of a pass: long enough for the lee to show
    run(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.35}));
    run(&mut s, "case.save", json!({"path": file}));
    assert!(refused(&mut s, "wind_comfort.set", json!({"directions": 3})).contains("4 to 36"));
    let p = run(&mut s, "wind_comfort.plan", json!({}));
    assert_eq!((&p["ready"], &p["plan"]["to_run"]), (&json!(true), &json!([0.0, 90.0, 180.0, 270.0])), "{p}");
    // 14 m to each side: the house is 6 m high, and 8 m wide
    assert_eq!(p["plan"]["map"]["points"], json!(p["plan"]["map"]["count"][0].as_u64().unwrap().pow(2)), "{p}");
    assert!(p["directions"][1]["cells"].as_u64().is_some_and(|n| n > 30_000), "{p}");

    // two of the directions, then the two that are left
    let r = run(&mut s, "wind_comfort.start", json!({"from": [270, 90]}));
    assert_eq!(r["directions"], json!([270.0, 90.0]), "{r}");
    assert!(refused(&mut s, "wind_comfort.start", json!({})).contains("wind_comfort.stop"));
    assert!(refused(&mut s, "run.start", json!({})).contains("wind_comfort.stop"));
    assert!(refused(&mut s, "study.start", json!({"parameters": [{"key": "speed", "values": [6, 10]}]})).contains("wind_comfort.stop"));
    // it goes on while another case is looked at
    run(&mut s, "case.new", json!({}));
    assert!(refused(&mut s, "run.start", json!({})).contains("wind_comfort.stop"));
    run(&mut s, "case.open", json!({"path": file}));
    let wait = |s: &mut Session| loop {
        let r = run(s, "wind_comfort.status", json!({"wait_s": 60}));
        if r["state"] != "running" {
            break r;
        }
    };
    let r = wait(&mut s);
    assert_eq!((&r["state"], &r["plan"]["to_run"], r["failed"].is_null()), (&json!("finished"), &json!([0.0, 180.0]), true), "{r}");
    assert!(refused(&mut s, "wind_comfort.results", json!({})).contains("wind_comfort.start"));
    run(&mut s, "wind_comfort.start", json!({}));
    let r = wait(&mut s);
    assert_eq!((&r["state"], &r["plan"]["to_run"], r["done"].as_array().map(Vec::len)), (&json!("finished"), &json!([]), Some(4)), "{r}");
    assert!(refused(&mut s, "wind_comfort.results", json!({})).contains("wind_comfort.climate"));

    // the wind of the place
    let c = run(&mut s, "wind_comfort.climate", json!({"path": weather(&dir), "place": "Test town", "sectors": 12}));
    assert_eq!((&c["hours"], &c["climate"]["place"], c["climate"]["sectors"].as_array().map(Vec::len)), (&json!(8760), &json!("Test town"), Some(12)), "{c}");
    let nen = run(&mut s, "wind_comfort.results", json!({"at": [[8.0, 0.0], [0.0, 8.0], [-8.0, 0.0], [0.0, -8.0], [0.0, 0.0]]}));
    let whole = |r: &Value, list: &str| r[list].as_array().unwrap().iter().map(|c| c["percent_of_ground"].as_f64().unwrap()).sum::<f64>();
    assert!((whole(&nen, "classes") - 100.0).abs() < 0.3, "{nen}");
    assert_eq!(nen["at"][4]["note"], "in a building");
    // 4 m from each wall: calm in the lee of the house, whichever side that is, and the four sides alike when
    // the house stands with the same side to the wind
    let lee = [(270.0, 0), (180.0, 1), (90.0, 2), (0.0, 3)];
    for (from, side) in lee {
        let w = at(&nen, side);
        let here = |b: f64| w.iter().find(|(x, _)| *x == b).unwrap().1;
        let others = [90.0, 270.0].map(|t| here((from + t) % 360.0));
        assert!(here(from) < 0.6 * others[0] && here(from) < 0.6 * others[1], "from {from}: {w:?}");
        let first = at(&nen, 0);
        for turn in [0.0, 90.0, 180.0, 270.0] {
            let same = first.iter().find(|(x, _)| *x == (270.0 + turn) % 360.0).unwrap().1;
            assert!((here((from + turn) % 360.0) - same).abs() < 2e-3, "from {from}, turned {turn}: {w:?} and {first:?}");
        }
    }
    let open = &nen["open_land"];
    assert!(open["mean_ms"].as_f64().is_some_and(|m| m > 1.0 && m < 8.0), "{open}");

    // the page of the study
    for lang in ["en", "nb"] {
        let page = dir.join(format!("{lang}.html"));
        run(&mut s, "wind_comfort.report", json!({"path": page, "lang": lang}));
        let html = std::fs::read_to_string(&page).unwrap();
        assert!(html.contains("NEN 8100") && html.contains("Test town") && html.matches("<svg class=\"map\"").count() == 5, "{lang}");
        assert!(html.contains(if lang == "nb" { "Vindkomfort: house" } else { "Wind comfort: house" }));
    }

    // another standard, height and place: no new run
    run(&mut s, "wind_comfort.set", json!({"standard": "lawson"}));
    let lawson = run(&mut s, "wind_comfort.results", json!({}));
    assert_eq!((&lawson["height_m"], &nen["height_m"]), (&json!(1.5), &json!(1.75)));
    assert!(lawson["classes"] != nen["classes"] && (whole(&lawson, "classes") - 100.0).abs() < 0.3, "{lawson}");
    // the City of London's guidelines count gusts beside the mean: no new run for that either
    let beside = json!({"at": [[8.0, 0.0], [5.0, 5.0]]});
    run(&mut s, "wind_comfort.set", json!({"standard": "lawson_lddc"}));
    let gusty = run(&mut s, "wind_comfort.results", beside.clone());
    let set = run(&mut s, "wind_comfort.set", json!({"gusts": false}));
    let even = run(&mut s, "wind_comfort.results", beside.clone());
    assert!(set["settings"]["gusts"] == false && set["note"].is_null() && gusty["note"] != even["note"], "{set}");
    for i in 0..2 {
        let (g, e) = (&gusty["at"][i], &even["at"][i]);
        let passed = |p: &Value| p["speed_passed_5_percent_ms"].as_f64().unwrap();
        assert!(g["mean_ms"] == e["mean_ms"] && passed(g) >= passed(e), "{g} and {e}");
        assert!(g["wind_by_direction"].as_array().unwrap().iter().all(|d| d["deviation_share"].as_f64().is_some_and(|s| s >= 0.0)), "{g}");
    }
    // measured before the gusts were: they are asked for, and the mean is still there
    let old = of_direction(&dir.join("out/wind_comfort"), "090", ".json");
    let kept = std::fs::read_to_string(&old).unwrap();
    let mut one: Value = serde_json::from_str(&kept).unwrap();
    one.as_object_mut().unwrap().remove("swings").unwrap();
    std::fs::write(&old, one.to_string()).unwrap();
    assert_eq!(run(&mut s, "wind_comfort.results", beside.clone())["classes"], even["classes"]);
    run(&mut s, "wind_comfort.set", json!({"gusts": null}));
    assert!(refused(&mut s, "wind_comfort.results", json!({})).contains("from 90°"));
    std::fs::write(&old, kept).unwrap();
    assert_eq!(run(&mut s, "wind_comfort.results", beside), gusty);
    run(&mut s, "wind_comfort.set", json!({"standard": "lawson"}));
    // the case saved, and opened again somewhere else: still there
    run(&mut s, "case.save", json!({"path": file}));
    let moved = dir.join("moved");
    std::fs::create_dir_all(&moved).unwrap();
    for f in ["house.fluidcraft.toml", "out"] {
        std::fs::rename(dir.join(f), moved.join(f)).unwrap();
    }
    let mut again = Session::default();
    run(&mut again, "case.open", json!({"path": moved.join("house.fluidcraft.toml")}));
    assert_eq!(run(&mut again, "wind_comfort.results", json!({})), lawson);
    // each direction is a case of its own, with the flow in it
    let one = of_direction(&moved.join("out/wind_comfort"), "090", ".fluidcraft.toml");
    let mut from_east = Session::default();
    run(&mut from_east, "case.open", json!({"path": one}));
    assert!(run(&mut from_east, "results.list", json!({}))["runs"].as_array().is_some_and(|r| !r.is_empty()));
    // which it is opened at where people walk, whatever pictures the study's case has
    let pictures: Vec<&str> = from_east.case.scenes.iter().map(|s| s.name.as_str()).collect();
    assert_eq!(pictures[..2], ["Geometry", "Wind where people walk"], "{pictures:?}");
    assert_eq!(fluidcraft_api::scenes::live_scene(&from_east.case, None).unwrap().name, "Wind where people walk");
    // another wind at the inlet is another flow, and that it is another is said until the directions are being run again
    run(&mut again, "case.set", json!({"speed": 9.0}));
    let r = run(&mut again, "wind_comfort.status", json!({}));
    assert_eq!((&r["plan"]["to_run"], &r["changed_since"]), (&json!([0.0, 90.0, 180.0, 270.0]), &json!(["Speed 8 → 9 m/s"])), "{r}");
    run(&mut again, "wind_comfort.start", json!({"from": [270]}));
    let r = run(&mut again, "wind_comfort.status", json!({}));
    assert_eq!((&r["state"], &r["changed_since"]), (&json!("running"), &Value::Null), "{r}");
    run(&mut again, "wind_comfort.stop", json!({}));
    run(&mut again, "wind_comfort.set", json!({"remove": true}));
    assert!(refused(&mut again, "wind_comfort.status", json!({})).contains("wind_comfort.set"));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_finite_volumes_measure_the_wind_too() {
    let dir = folder("fv");
    let mut s = house();
    s.unsaved_output_root = Some(dir.join("FluidCraft"));
    wind(&mut s);
    run(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    for (field, value) in [("base_size", json!("4 m")), ("surface_size", json!("1 m")), ("prism_layers", json!(0))] {
        run(&mut s, "value.set", json!({"node": mesh, "field": field, "value": value}));
    }
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 150}}));
    run(&mut s, "wind_comfort.set", json!({"directions": 8}));
    let p = run(&mut s, "wind_comfort.plan", json!({}));
    assert!(p["directions"][3]["cells"].as_u64().is_some_and(|n| n > 5_000) && p["time_at_most"].is_string(), "{p}");
    // the house on its corner
    run(&mut s, "wind_comfort.start", json!({"from": [225]}));
    let r = loop {
        let r = run(&mut s, "wind_comfort.status", json!({"wait_s": 60}));
        if r["state"] != "running" {
            break r;
        }
    };
    assert!(r["state"] == "finished" && r["failed"].is_null(), "{r}");
    let done = &r["done"][0];
    assert!(done["from"] == 225.0 && done["samples"].as_u64().is_some_and(|n| n > 1) && done["drift_percent"].as_f64().is_some_and(|d| d < 10.0), "{r}");
    let study = dir.join("FluidCraft/Untitled/out/wind_comfort");
    let text = std::fs::read_to_string(of_direction(&study, "225", ".json")).unwrap();
    let m: Value = serde_json::from_str(&text).unwrap();
    // from the south-west: the open corner of the map there has the wind of the inlet, the north-east side is in the lee
    let known = fluidcraft_api::wind_comfort::Known::of(&s.case, &s.output_dir()).unwrap();
    let map = known.plan.map;
    let share = |x: f64, y: f64| m["share"][1][map.nearest(x, y).unwrap()].as_f64().unwrap();
    let inlet = (1.75f64 / 0.1 + 1.0).ln() / (10.0f64 / 0.1 + 1.0).ln();
    // along the middle of the lee, where the wind blows back towards the house
    let lee = (5..=10).map(|t| share(f64::from(t), f64::from(t))).sum::<f64>() / 6.0;
    println!("{} of the inlet's wind before the house, {inlet} at the inlet, {lee} behind it", share(-9.5, -9.5));
    // and how much it swings, by the energy in the turbulence model: before the house as the wind of the inlet does
    let swings = |x: f64, y: f64| m["swings"][1][map.nearest(x, y).unwrap()].as_f64().unwrap();
    let of_the_inlet = known.plan.wind.intensity();
    println!("swings {} before the house, {of_the_inlet} at the inlet, {} behind it", swings(-9.5, -9.5), swings(8.0, 8.0));
    assert!((swings(-9.5, -9.5) / of_the_inlet - 1.0).abs() < 0.3, "{} and {of_the_inlet}", swings(-9.5, -9.5));
    assert!((share(-9.5, -9.5) / inlet - 1.0).abs() < 0.15, "{} and {inlet}", share(-9.5, -9.5));
    assert!(lee < 0.6 * inlet, "{lee}");
    // saved for the first time, which gives it another output folder, and opened from its file, the case has the same
    // direction done
    let file = dir.join("house.fluidcraft.toml");
    run(&mut s, "case.save", json!({"path": file}));
    let mut again = Session::default();
    run(&mut again, "case.open", json!({"path": file}));
    let r = run(&mut again, "wind_comfort.status", json!({}));
    assert_eq!(r["done"].as_array().map(|d| d.iter().map(|d| d["from"].clone()).collect::<Vec<_>>()), Some(vec![json!(225.0)]), "{r}");
    // the mesh the wind from there was run on is not kept: those of all directions would fill the memory
    let mut turned = Session::default();
    run(&mut turned, "case.open", json!({"path": of_direction(&study, "225", ".fluidcraft.toml")}));
    let r = run(&mut turned, "mesh.status", json!({}));
    assert!(r["in_memory"].is_null(), "{r}");
    // where gusts count, a turbulence model without their energy cannot tell them
    let r = run(&mut again, "wind_comfort.set", json!({"standard": "lawson_lddc"}));
    assert!(r["note"].is_null(), "{r}");
    run(&mut again, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "spalart_allmaras"}}));
    let r = run(&mut again, "wind_comfort.plan", json!({}));
    assert!(r["note"].as_str().is_some_and(|n| n.contains("k-ω SST")), "{r}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// How far the wind of the inlet is above the ground, m, and the land it has: what the case says.
fn land(s: &Session) -> (f64, f64) {
    let r = &s.case.setup.regions.0[0];
    let w = r.main_inlet().unwrap().wind.unwrap();
    (w.reference_height, w.roughness_length)
}

#[test]
fn a_tunnel_is_made_ready_for_buildings_in_one_step() {
    let dir = folder("prepare");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    // without buildings, and with a model of some, it says what is wrong and changes nothing
    assert!(refused(&mut s, "wind_comfort.prepare", json!({})).contains("no parts"));
    run(&mut s, "parts.add", json!({"name": "House", "source": {"type": "box", "size": [0.08, 0.08, 0.06]}, "placement": {"translate": [0.0, 0.0, 0.03]}}));
    let was = s.case.clone();
    let e = refused(&mut s, "wind_comfort.prepare", json!({}));
    assert!(e.contains("0.06 m high") && e.contains("unit"), "{e}");
    assert_eq!(s.case, was);

    let mut s = house();
    s.case.tunnel.out = dir.join("out");
    run(&mut s, "parts.add", json!({"name": "Shed", "source": {"type": "box", "size": [4.0, 6.0, 3.0]}, "placement": {"translate": [9.0, 3.0, 1.5]}}));
    let r = run(&mut s, "wind_comfort.prepare", json!({"land": "farmland", "level": "draft"}));
    let did: Vec<&str> = r["did"].as_array().unwrap().iter().map(|d| d.as_str().unwrap()).collect();
    println!("{}", did.join("\n"));
    assert!(did.len() == 4 && did[0].contains("0.1 m (farmland") && did[1].contains("8 m/s 10 m above") && did[2].contains("30 m in front") && did[2].contains("6 m high"), "{did:?}");
    assert!(r["ready"] == true && r["level"] == "draft" && r["time_at_most"].is_string(), "{r}");
    let directions = r["directions"].as_array().unwrap();
    assert!(directions.len() == 12 && directions.iter().all(|d| d["cells"].as_u64().is_some_and(|n| n > 3_000) && d["errors"].is_null()), "{r}");
    assert_eq!(land(&s), (10.0, 0.1));

    // another land changes the land, and nothing else
    let was = s.case.clone();
    let r = run(&mut s, "wind_comfort.prepare", json!({"land": "city"}));
    assert!(r["level"] == "draft" && r["did"][0].as_str().is_some_and(|d| d.contains("town centre")), "{r}");
    assert_eq!((land(&s), &s.case.meshes, &s.case.stopping), ((10.0, 1.0), &was.meshes, &was.stopping));
    run(&mut s, "wind_comfort.prepare", json!({"land": "farmland"}));
    assert_eq!(s.case, was);
    assert!(refused(&mut s, "wind_comfort.prepare", json!({"land": "city", "roughness_length": 1.0})).contains("not both"));
    assert!(refused(&mut s, "wind_comfort.prepare", json!({"roughness_length": 30.0})).contains("30 m"));
    assert_eq!(s.case, was);

    // a lattice, which follows the gusts of the wind
    let r = run(&mut s, "wind_comfort.prepare", json!({"solver": "lattice"}));
    assert!(r["ready"] == true && r["did"][3].as_str().is_some_and(|d| d.contains("Gusts come in with the wind")), "{r}");

    // and back, with cells of your own: the wind reaches the buildings as it came in
    let r = run(&mut s, "wind_comfort.prepare", json!({"cell_size": 1.5}));
    assert!(r["did"][3].as_str().is_some_and(|d| d.contains("1.5 m where people walk")), "{r}");
    run(&mut s, "stopping.add", json!({"criterion": {"name": "Enough", "type": "steps", "steps": 120}}));
    run(&mut s, "wind_comfort.start", json!({"from": [0]}));
    let r = loop {
        let r = run(&mut s, "wind_comfort.status", json!({"wait_s": 60}));
        if r["state"] != "running" {
            break r;
        }
    };
    assert!(r["state"] == "finished" && r["failed"].is_null(), "{r}");
    let known = fluidcraft_api::wind_comfort::Known::of(&s.case, &s.output_dir()).unwrap();
    let m = known.measured[0].as_ref().unwrap();
    let share = |x: f64, y: f64| f64::from(m.share[1][known.plan.map.nearest(x, y).unwrap()].unwrap());
    let inlet = (1.75f64 / 0.1 + 1.0).ln() / (10.0f64 / 0.1 + 1.0).ln();
    println!("{} of the inlet's wind in front, {inlet} at the inlet, {} behind the house", share(-9.0, 9.0), share(0.0, -7.0));
    assert!((share(-9.0, 9.0) / inlet - 1.0).abs() < 0.12 && share(0.0, -7.0) < 0.6 * inlet);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The outline of a building on a map, `size` m east and north from its corner at (`x`, `y`) m, and its height.
fn on_a_map(x: f64, y: f64, size: [f64; 2], height: f64) -> Value {
    let at = |x: f64, y: f64| json!([5.32 + x / (111_320.0 * 60.39f64.to_radians().cos()), 60.39 + y / 111_320.0]);
    let ring = [at(x, y), at(x + size[0], y), at(x + size[0], y + size[1]), at(x, y + size[1]), at(x, y)];
    json!({"type": "Feature", "properties": {"building": "yes", "height": height}, "geometry": {"type": "Polygon", "coordinates": [ring]}})
}

#[test]
fn a_new_case_of_buildings_is_ready_to_run() {
    let dir = folder("template");
    let file = |name: &str| dir.join(name);
    let town = json!({"type": "FeatureCollection", "features": [on_a_map(0.0, 0.0, [20.0, 12.0], 18.0), on_a_map(20.0, 0.0, [10.0, 30.0], 9.0)]});
    std::fs::write(file("town.geojson"), town.to_string()).unwrap();
    let texts = |v: &Value| v.as_array().map(|v| v.iter().map(|t| t.as_str().unwrap().to_string()).collect::<Vec<_>>().join("\n")).unwrap_or_default();

    // a map, with the land and the wind of the place
    let mut s = Session::default();
    let r = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_comfort", "buildings": file("town.geojson"), "land": "city", "weather": weather(&dir)}}));
    let notes = texts(&r["notes"]);
    assert!(r["part_not_read"].is_null() && notes.contains("OpenStreetMap") && notes.contains("town centre") && notes.contains("where people walk"), "{r}");
    s.case.tunnel.out = dir.join("out");
    let p = run(&mut s, "wind_comfort.plan", json!({}));
    assert!(p["ready"] == true && p["plan"]["y_axis_bearing"] == 0.0 && p["plan"]["to_run"].as_array().map(Vec::len) == Some(12), "{p}");
    assert_eq!(p["settings"]["climate"]["place"], "weather");
    assert_eq!(land(&s), (10.0, 1.0));
    assert_eq!(level_of(&s.case), Some(Level::Draft), "a first look");

    // a model of it in millimetres, with nothing else given
    let (a, b) = ([0.0, 0.0, 0.0], [20e3, 12e3, 18e3]);
    let corner = |i: usize| [0, 1, 2].map(|k| if i >> k & 1 == 1 { b[k] } else { a[k] });
    let sides = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    let mut stl = String::from("solid town\n");
    for t in sides.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]) {
        stl += "facet normal 0 0 0\nouter loop\n";
        t.iter().map(|i| corner(*i)).for_each(|v| stl += &format!("vertex {} {} {}\n", v[0], v[1], v[2]));
        stl += "endloop\nendfacet\n";
    }
    std::fs::write(file("town.stl"), stl + "endsolid town\n").unwrap();
    let mut s = Session::default();
    let r = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_comfort", "buildings": file("town.stl"), "scale": 0.001, "level": "standard"}}));
    assert!(r["part_not_read"].is_null() && texts(&r["notes"]).contains("18 m high"), "{r}");
    s.case.tunnel.out = dir.join("out");
    assert!(s.case.tunnel.parts.len() == 1 && run(&mut s, "wind_comfort.plan", json!({}))["ready"] == true, "{:?}", s.case.tunnel.parts);
    assert_eq!(land(&s), (10.0, 0.5));
    assert_eq!(level_of(&s.case), Some(Level::Standard));
    // in metres it is a mountain, in micrometres no building
    let r = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_comfort", "buildings": file("town.stl"), "scale": 1e-6}}));
    assert!(texts(&r["notes"]).contains("could not be made ready for the buildings: the tallest part is 0.018 m high"), "{r}");

    // a file that is not there: the case waits for it
    let r = run(&mut s, "template.apply", json!({"inputs": {"template": "wind_comfort", "buildings": file("gone.json"), "weather": file("gone.csv")}}));
    assert!(r["part_not_read"].as_str().is_some_and(|m| m.contains("gone.json")), "{r}");
    let notes = texts(&r["notes"]);
    assert!(notes.contains("wind_comfort.prepare makes it so") && notes.contains("wind of the place could not be read"), "{notes}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The advisor finds nothing to mend in a tunnel that has just been made ready, for low houses over a large quarter and
/// for a tower on its own.
#[test]
fn a_tunnel_made_ready_needs_no_advice() {
    let dir = folder("advice");
    let row = |y: f64| (0..8).map(move |i| on_a_map(f64::from(i) * 30.0, y, [22.0, 12.0], 9.0));
    let quarter: Vec<Value> = [0.0, 30.0, 60.0, 90.0, 120.0].into_iter().flat_map(row).collect();
    for (name, buildings) in [("quarter", quarter), ("tower", vec![on_a_map(0.0, 0.0, [20.0, 20.0], 60.0)])] {
        let file = dir.join(name).with_extension("geojson");
        std::fs::write(&file, json!({"type": "FeatureCollection", "features": buildings}).to_string()).unwrap();
        for level in ["draft", "standard"] {
            let mut s = Session::default();
            run(&mut s, "template.apply", json!({"inputs": {"template": "wind_comfort", "buildings": file, "level": level}}));
            let r = run(&mut s, "advice.list", json!({}));
            let said: Vec<[&str; 2]> = r["advice"].as_array().or(r["issues"].as_array()).unwrap_or_else(|| panic!("{r}")).iter().map(|i| ["severity", "rule"].map(|k| i[k].as_str().unwrap())).collect();
            // at Draft the wind is taken from the second cell above the ground, and it says so
            assert_eq!(said, if level == "draft" { vec![["info", "bp.wind_comfort.cells"]] } else { vec![] }, "{name} {level}: {r}");
            // nor does the case of one of its directions, which is no study itself
            let one = dir.join(format!("{name}-{level}.fluidcraft.toml"));
            fluidcraft_api::wind_comfort::Known::of(&s.case, &s.output_dir()).unwrap().plan.case(90.0).save(&one).unwrap();
            run(&mut s, "case.open", json!({"path": one}));
            let r = run(&mut s, "advice.list", json!({}));
            assert_eq!(r["advice"].as_array().or(r["issues"].as_array()).map(Vec::len), Some(0), "{name} {level}: {r}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
