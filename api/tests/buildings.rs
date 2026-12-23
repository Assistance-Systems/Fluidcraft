// SPDX-License-Identifier: AGPL-3.0-or-later
//! Buildings from map data through the command layer, as an agent sets up a study of the wind
//! about a city block: import, import again, save and open, and the tunnel the reply's next
//! steps describe.

use fluidcraft::case::{RansModel, SolverMethod, TimeScheme};
use fluidcraft::parts::PartSource;
use fluidcraft::solver::Face;
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-buildings-api-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// A block at 60° N: a 0.001° square (about 56 m east, 111 m north) of `height`, `west` of it at
/// longitude 10°.
fn way(id: u32, west: f64, tags: &str) -> String {
    let (e, s, n) = (west + 0.001, 59.9995, 60.0005);
    let p = |lon: f64, lat: f64| format!(r#"{{"lat":{lat},"lon":{lon}}}"#);
    format!(r#"{{"type":"way","id":{id},"tags":{{{tags}}},"geometry":[{},{},{},{},{}]}}"#, p(west, s), p(e, s), p(e, n), p(west, n), p(west, s))
}

fn map(dir: &std::path::Path, name: &str, ways: &[String]) -> std::path::PathBuf {
    let f = dir.join(name);
    std::fs::write(&f, format!(r#"{{"version":0.6,"elements":[{}]}}"#, ways.join(","))).unwrap();
    f
}

fn two_blocks(dir: &std::path::Path) -> std::path::PathBuf {
    map(dir, "blocks.json", &[way(1, 10.0, r#""building":"yes","height":"40""#), way(2, 10.002, r#""building":"yes","building:levels":"4""#), way(3, 10.004, r#""building":"roof""#)])
}

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

#[test]
fn import_buildings_reports_what_it_made() {
    let dir = tmp("report");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let r = ok(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir)}));
    assert_eq!(r["added"]["name"], "Buildings", "{r}");
    assert_eq!(r["added"]["kind"], "buildings");
    assert_eq!(r["added"]["surfaces"], json!(["Buildings/Walls", "Buildings/Roofs", "Buildings/Bottoms"]));
    assert_eq!(r["buildings"]["buildings"], 2);
    assert_eq!(r["buildings"]["height_from"], json!({"height": 1, "levels": 1, "default": 0}));
    assert_eq!(r["buildings"]["left_out"].as_object().map(|m| m.values().filter_map(Value::as_u64).sum::<u64>()), Some(1));
    assert_eq!(r["buildings"]["turned_deg"], 0.0);
    let size = &r["added"]["size_m"];
    assert!((size[0].as_f64().unwrap() - 167.4).abs() < 1.0, "two squares of 55.8 m, one apart: {size}");
    assert!((size[1].as_f64().unwrap() - 111.4).abs() < 1.0, "{size}");
    assert_eq!(size[2], 40.0);
    assert_eq!(r["credit"], fluidcraft::buildings::CREDIT);
    assert!(r["next"].as_array().is_some_and(|n| !n.is_empty()), "{r}");
    assert_eq!(s.case.tunnel.parts.len(), 1);
}

#[test]
fn importing_again_replaces() {
    let dir = tmp("again");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let f = two_blocks(&dir);
    ok(&mut s, "geometry.import_buildings", json!({"path": f}));
    let r = ok(&mut s, "geometry.import_buildings", json!({"path": f, "wind_from": 225.0, "level_height": 4.0}));
    assert_eq!(r["replaced"]["name"], "Buildings", "{r}");
    assert!((r["buildings"]["turned_deg"].as_f64().unwrap() + 45.0).abs() < 1e-9, "{r}");
    assert_eq!(s.case.tunnel.parts.len(), 1);
    let PartSource::Buildings { wind_from, level_height, .. } = &s.case.tunnel.parts[0].source else { panic!("{:?}", s.case.tunnel.parts[0].source) };
    assert_eq!((*wind_from, *level_height), (Some(225.0), 4.0));
    // another name is another part; a part of another kind is not overwritten
    ok(&mut s, "geometry.import_buildings", json!({"path": f, "name": "More"}));
    ok(&mut s, "parts.add", json!({"name": "Mast", "source": {"type": "box", "size": [1.0, 1.0, 30.0]}}));
    let e = execute(&mut s, "geometry.import_buildings", json!({"path": f, "name": "Mast"})).unwrap_err();
    assert!(e.message.contains("Mast"), "{}", e.message);
    assert_eq!(s.case.tunnel.parts.len(), 3);
}

#[test]
fn a_bad_file_leaves_the_case_as_it_was() {
    let dir = tmp("bad");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    let e = execute(&mut s, "geometry.import_buildings", json!({"path": dir.join("none.json")})).unwrap_err();
    assert!(e.message.contains("no such file"), "{}", e.message);
    std::fs::write(dir.join("text.json"), "not a map").unwrap();
    assert!(execute(&mut s, "geometry.import_buildings", json!({"path": dir.join("text.json")})).is_err());
    let empty = map(&dir, "roofs.json", &[way(1, 10.0, r#""building":"roof""#)]);
    assert!(execute(&mut s, "geometry.import_buildings", json!({"path": empty})).is_err());
    assert!(execute(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir), "crop": {"metres": [1000.0, 1000.0, 2000.0, 2000.0]}})).is_err());
    assert!(s.case.tunnel.parts.is_empty(), "{:?}", s.case.tunnel.parts);
}

#[test]
fn the_case_saves_and_opens_with_its_buildings() {
    let dir = tmp("save");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    ok(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir), "wind_from": 270.0}));
    let case = dir.join("city.fluidcraft.toml");
    ok(&mut s, "case.save", json!({"path": case}));
    let mut again = Session::default();
    ok(&mut again, "case.open", json!({"path": case}));
    let l = ok(&mut again, "parts.list", json!({}));
    assert_eq!(l["parts"][0]["surfaces"], json!(["Buildings/Walls", "Buildings/Roofs", "Buildings/Bottoms"]), "{l}");
    assert!(matches!(again.case.tunnel.parts[0].source, PartSource::Buildings { wind_from: Some(w), .. } if w == 270.0));
}

/// The setup the reply's next steps describe: a wall for the ground, open sides, a box in
/// metres with the floor at the ground, and the wind's profile on the inlet.
#[test]
fn the_tunnel_of_the_next_steps_has_the_buildings_on_its_ground() {
    let dir = tmp("tunnel");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    ok(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir)}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides \u{2212}Z", "type": "wall"}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 100.0, "x_max": 200.0, "y_min": 80.0, "y_max": 80.0, "z_min": 0.0, "z_max": 120.0}}));
    ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.5}}));
    ok(&mut s, "case.set", json!({"speed": 10.0, "cells": 40, "collision": "cumulant"}));
    assert!(s.case.issues().iter().all(|i| !i.is_error()), "{:?}", s.case.issues());

    let o = s.case.tunnel_opts();
    let faces = o.faces.as_ref().expect("faces from the boundaries");
    assert_eq!(faces.kinds[2][0], Face::Wall);
    assert_eq!(faces.wind[0][0].map(|w| w.roughness_length), Some(0.5), "the inlet's wind");
    assert_eq!(faces.free_wind, faces.wind[0][0]);
    assert!(s.case.issues().iter().all(|i| !i.message.contains("wind")), "{:?}", s.case.issues());
    let part = fluidcraft::tunnel::read_part_whole(&o).unwrap();
    assert!(!part.solids.is_empty());
    let lattice = fluidcraft::tunnel::lattice_mesh(part.mesh(), &o).unwrap();
    use fluidcraft::meshview::MeshDisplay;
    let cells: usize = lattice.counts().iter().sum();
    assert!(cells > 50_000, "{cells} cells");
}

#[test]
fn the_finite_volume_solver_refuses_buildings() {
    let dir = tmp("fv");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    ok(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir)}));
    s.case.solver.method = SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst };
    assert!(s.case.issues().iter().any(|i| i.is_error() && i.message.contains("map data")), "{:?}", s.case.issues());
    let e = fluidcraft_api::fv::automated_plan(&s.case).unwrap_err();
    assert!(e.contains("map data"), "{e}");
}

#[test]
fn a_wind_that_lowers_the_lattice_speed_shortens_the_time_step() {
    let dir = tmp("timing");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    ok(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir)}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"unit": "metres", "x_min": 100.0, "x_max": 200.0, "y_min": 80.0, "y_max": 80.0, "z_min": 0.0, "z_max": 400.0}}));
    ok(&mut s, "case.set", json!({"speed": 10.0, "cells": 40}));
    let (before, _) = s.timing().expect("a lattice run has a time step");
    ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.5}}));
    let (after, _) = s.timing().unwrap();
    assert!(after < 0.95 * before, "{before} {after}");
}

/// The refinement's finest box does not reach the ground the buildings stand on: preflight says
/// so and the run does not start. Before, it ran with no drag and the wind as if there were none.
#[test]
fn refinement_of_buildings_on_the_ground_is_refused() {
    let dir = tmp("refine");
    let mut s = Session::default();
    s.case.tunnel.out = dir.join("out");
    ok(&mut s, "geometry.import_buildings", json!({"path": two_blocks(&dir), "wind_from": 225.0}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    ok(&mut s, "boundary.type", json!({"region": "Tunnel", "name": "Tunnel sides \u{2212}Z", "type": "wall"}));
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"x_min": 2.0, "x_max": 5.0, "y_min": 1.5, "y_max": 1.5, "z_min": 0.0, "z_max": 1.5}}));
    ok(&mut s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.5}}));
    for levels in [1, 2] {
        ok(&mut s, "case.set", json!({"speed": 10.0, "cells": 96, "refinement": {"mode": "fixed", "levels": levels}}));
        let r = ok(&mut s, "run.preflight", json!({}));
        assert_eq!(r["can_run"], false, "{r}");
        let why = |i: &Value| i["message"].as_str().is_some_and(|m| m.contains("refinement cannot hold the part") && m.contains("below"));
        assert!(r["issues"].as_array().is_some_and(|l| l.iter().any(why)), "{r}");
    }
    // fewer cells too: 96 across a grid without levels are 49 million in all, which take 11 GB
    ok(&mut s, "case.set", json!({"cells": 40, "refinement": {"mode": "off"}}));
    let r = ok(&mut s, "run.preflight", json!({}));
    assert_eq!(r["can_run"], true, "{r}");
}
