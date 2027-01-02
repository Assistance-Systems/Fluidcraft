// SPDX-License-Identifier: AGPL-3.0-or-later
//! The example cases on Studio's start page that need no outside file: a ball's wake, a wing's
//! tip vortices, water through a pipe bend, a house behind trees and a chip with a heat sink, each
//! a folder with its geometry, its case (with scenes that look good) and a `preview.png` the start
//! page shows on its card. Set up through the command layer as Studio or an agent would.
//!
//! `cargo run --release -p fluidcraft-api --example start_examples -- [--out folder]
//! [--only sphere-wake|wing-vortices|pipe-bend|house-and-trees|chip-cooling] [--run] [--cells N]`
//!
//! Each case goes to `<out>/<name>/`. With `--run` the case is run here too and its scenes are
//! drawn into the folder (`preview.png` is the first scene); without it the folder holds no
//! preview. `--cells` sets the tunnel's resolution instead of the Draft level (trial runs of the
//! ball and the wing only).

use fluidcraft_api::{execute, Output, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

type V3 = [f64; 3];
type Tris = Vec<[V3; 3]>;

/// The folder names of the examples.
const EXAMPLES: [&str; 5] = ["sphere-wake", "wing-vortices", "pipe-bend", "house-and-trees", "chip-cooling"];

struct Args {
    out: PathBuf,
    only: Option<String>,
    run: bool,
    cells: Option<u32>,
    /// Draw the scenes from the last run saved in the folder, without running.
    render: bool,
}

fn args() -> Args {
    let mut a = Args { out: PathBuf::from("examples-out"), only: None, run: false, cells: None, render: false };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        match v[i].as_str() {
            "--run" => a.run = true,
            "--render" => a.render = true,
            "--out" => {
                i += 1;
                a.out = PathBuf::from(&v[i]);
            }
            "--only" => {
                i += 1;
                a.only = Some(v[i].clone());
            }
            "--cells" => {
                i += 1;
                a.cells = Some(v[i].parse().expect("--cells"));
            }
            o => panic!("unknown argument {o}"),
        }
        i += 1;
    }
    a
}

fn ok(r: Result<Output, fluidcraft_api::ApiError>) -> Value {
    match r {
        Ok(o) => o.json,
        Err(e) => panic!("{e}"),
    }
}

fn main() {
    let a = args();
    for name in EXAMPLES {
        if a.only.as_deref().is_some_and(|o| o != name) {
            continue;
        }
        let dir = std::path::absolute(a.out.join(name)).unwrap();
        std::fs::create_dir_all(&dir).unwrap();
        let mut s = Session::default();
        if a.render {
            ok(execute(&mut s, "case.open", json!({"path": dir.join(format!("{name}.fluidcraft.toml"))})));
            let names: Vec<String> = s.case.scenes.0.iter().filter(|x| matches!(x.kind, fluidcraft::case::SceneKind::Field(_))).map(|x| x.name.clone()).collect();
            let f = ok(execute(&mut s, "results.fields", json!({})));
            let step = f["saved_fields"].as_array().and_then(|v| v.last()).map(|x| x["step"].clone()).expect("no saved fields");
            draw(&mut s, &dir, &names, Some(step));
            continue;
        }
        let scenes = set_up(name, &mut s, &dir, a.cells);
        let (title, what) = card_text(name);
        std::fs::write(dir.join("example.txt"), format!("{title}\n{what}\n")).unwrap();
        let check = ok(execute(&mut s, "case.check", json!({})));
        assert_eq!(check["can_run"], true, "{name}: {check}");
        let file = dir.join(format!("{name}.fluidcraft.toml"));
        ok(execute(&mut s, "case.save", json!({"path": file})));
        println!("case: {}", file.display());
        if a.run {
            run_here(&mut s, &dir, &scenes);
        }
    }
}

/// Set up example `name` in the empty session `s`, its geometry in `dir`; gives its scenes.
fn set_up(name: &str, s: &mut Session, dir: &Path, cells: Option<u32>) -> Vec<String> {
    match name {
        "sphere-wake" => sphere_wake(s, dir, cells),
        "wing-vortices" => wing_vortices(s, dir, cells),
        "pipe-bend" => pipe_bend(s, dir),
        "house-and-trees" => house_and_trees(s, dir),
        "chip-cooling" => chip_cooling(s, dir),
        _ => panic!("no example {name}"),
    }
}

/// The title and the one-line description of an example's card on the start page.
fn card_text(name: &str) -> (&'static str, &'static str) {
    match name {
        "sphere-wake" => {
            ("Wind past a ball", "The vortices a ball sheds in a 3 m/s wind, with streamlines and the wake on a plane. Draft quality, a few minutes. It is made for the pictures: the advisor will mark the forces as not validated, and that is right.")
        }
        "wing-vortices" => (
            "Wing tip vortices",
            "A finite wing at 10 degrees in a 20 m/s wind: the vortices at its tips and the pressure on its skin. Draft quality, a few minutes.",
        ),
        "pipe-bend" => ("Water through a pipe bend", "The flow inside a part: the swirl after the bend and the pressure lost in it. About 97 000 cells on the CPU, a few minutes."),
        "house-and-trees" => ("A house behind trees", "Wind over a house in the shelter of three trees. About 149 000 cells on the CPU, a few minutes."),
        _ => ("Cooling a chip", "A chip on a circuit board with a heat sink on it, in a stream of air: how hot the chip gets. About 132 000 cells on the CPU, a few minutes."),
    }
}

/// The fidelity the examples open at: Draft, which a modest PC finishes in minutes. `cells` (the
/// `--cells` option) overrides the grid, which makes the level "Custom": for trial runs only.
fn start_level(s: &mut Session, cells: Option<u32>) {
    ok(execute(s, "case.level", json!({"level": "draft"})));
    if let Some(c) = cells {
        ok(execute(s, "case.set", json!({"cells": c})));
    }
}

/// A ball in a wind tunnel: the vortices it sheds, the flow on the plane through it and the
/// near-wall flow on its skin.
fn sphere_wake(s: &mut Session, dir: &Path, cells: Option<u32>) -> Vec<String> {
    let stl = dir.join("sphere.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 4)).unwrap();
    ok(execute(s, "geometry.import", json!({"path": stl, "unit": "m"})));
    // (a ball of 1 m at more than about 7 m/s has a turbulent layer on it and a narrow wake)
    ok(execute(s, "case.set", json!({"speed": 3.0, "out": dir.join("results")})));
    start_level(s, cells);
    ok(execute(s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)", "unit": "m/s"}})));
    let speed = json!({"map": "plasma", "title": "Speed", "range": {"type": "fixed", "min": 0.0, "max": 4.2}});
    let side = json!({"type": "custom", "eye": [3.0, -7.5, 2.4], "target": [1.6, 0.0, 0.0], "up": [0.0, 0.0, 1.0]});
    let ball = json!({"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.92, 0.92, 0.95]}});
    let mut scenes = [
        json!({"name": "Vortices behind the ball", "type": "field", "view": side, "outline": false, "displayers": [
            ball.clone(),
            {"name": "Vortices", "shape": {"type": "isosurface", "field": {"name": "Q-criterion"}, "value": 4.5},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed.clone()}}
        ], "annotations": [{"text": "A ball in a 3 m/s wind: the vortices it sheds (Q-criterion)"}]}),
        json!({"name": "Wake on the mid plane", "type": "field", "view": {"type": "custom", "eye": [1.2, -8.0, 0.4], "target": [1.2, 0.0, 0.0], "up": [0.0, 0.0, 1.0]},
               "outline": false, "displayers": [
            ball.clone(),
            {"name": "Mid plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0]},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed.clone()}}
        ], "annotations": [{"text": "Speed on the plane through the ball: the wake is the slow air behind it"}]}),
        json!({"name": "Streamlines", "type": "field", "view": side, "outline": false, "displayers": [
            ball,
            {"name": "Streamlines", "shape": {"type": "streamlines", "field": "Velocity",
             "seeds": {"type": "plane", "origin": [-1.5, 0.0, 0.0], "normal": [1.0, 0.0, 0.0], "size": 1.4, "count": 9}, "direction": "forward", "max_length": 0.0},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed}}
        ], "annotations": [{"text": "Air that meets the ball, followed downstream"}]}),
    ];
    // the streamlines read well at every stage of a run: they open first
    scenes.rotate_right(1);
    for sc in scenes.iter() {
        ok(execute(s, "scene.add", json!({"scene": sc})));
    }
    scenes.iter().map(|x| x["name"].as_str().unwrap().to_string()).collect()
}

/// A finite wing at 10° to the wind: the vortices at its tips, the pressure on its skin.
fn wing_vortices(s: &mut Session, dir: &Path, cells: Option<u32>) -> Vec<String> {
    let stl = dir.join("wing.stl");
    fluidcraft::stl::write_stl(&stl, &wing(1.0, 3.0, 10f64.to_radians())).unwrap();
    ok(execute(s, "geometry.import", json!({"path": stl, "unit": "m"})));
    ok(execute(s, "case.set", json!({"speed": 20.0, "out": dir.join("results")})));
    start_level(s, cells);
    ok(execute(s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)", "unit": "m/s"}})));
    let speed = json!({"map": "plasma", "title": "Speed", "range": {"type": "fixed", "min": 0.0, "max": 30.0}});
    let eye = json!({"type": "custom", "eye": [-3.5, -6.5, 3.2], "target": [1.5, 0.0, 0.0], "up": [0.0, 0.0, 1.0]});
    let skin = json!({"name": "Wing", "shape": {"type": "surfaces", "names": []},
                      "color": {"type": "field", "field": {"name": "Pressure"}, "scale": {"map": "blue_red", "title": "Pressure"}}});
    let mut scenes = [
        json!({"name": "Tip vortices", "type": "field", "view": eye, "outline": false, "displayers": [
            skin.clone(),
            {"name": "Vortices", "shape": {"type": "isosurface", "field": {"name": "Q-criterion"}, "value": 30.0},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed.clone()}}
        ], "annotations": [{"text": "A wing at 10°: the vortices that leave its tips"}]}),
        json!({"name": "Flow around the wing", "type": "field", "view": eye, "outline": false, "displayers": [
            skin.clone(),
            {"name": "Streamlines", "shape": {"type": "streamlines", "field": "Velocity",
             "seeds": {"type": "line", "from": [-1.0, -2.0, -0.3], "to": [-1.0, 2.0, 0.3], "count": 28}, "direction": "forward", "max_length": 0.0},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed.clone()}}
        ], "annotations": [{"text": "Streamlines past the wing; the skin is coloured by pressure"}]}),
        json!({"name": "Mid-span section", "type": "field", "view": {"type": "custom", "eye": [0.6, -6.0, 0.3], "target": [0.6, 0.0, 0.0], "up": [0.0, 0.0, 1.0]},
               "outline": false, "displayers": [
            skin,
            {"name": "Mid-span plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0]},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed}}
        ], "annotations": [{"text": "Speed across the wing at mid-span: fast air over the top"}]}),
    ];
    // the streamlines read well at every stage of a run: they open first
    scenes.swap(0, 1);
    for sc in scenes.iter() {
        ok(execute(s, "scene.add", json!({"scene": sc})));
    }
    scenes.iter().map(|x| x["name"].as_str().unwrap().to_string()).collect()
}

/// The cell sizes of the case's automated mesh, near-wall layers and the number of iterations.
fn mesh_and_steps(s: &mut Session, base: &str, surface: &str, layers: u32, steps: u32) {
    let mesh = format!("meshes/{}", s.case.solver.mesh);
    for (field, value) in [("base_size", json!(base)), ("surface_size", json!(surface)), ("prism_layers", json!(layers))] {
        ok(execute(s, "value.set", json!({"node": mesh, "field": field, "value": value})));
    }
    ok(execute(s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": steps}})));
}

/// End the run before its most steps, when `report` moves by no more than `within`, in its unit, over
/// `window` iterations.
fn until_settled(s: &mut Session, report: &str, window: u32, within: f64) {
    let settled =
        json!({"name": "Settled", "type": "asymptotic", "report": report, "window": window, "start": window, "tolerance": within, "relative": false, "basis": "iterations"});
    ok(execute(s, "stopping.add", json!({"criterion": settled})));
}

/// Keep the example without thin cells along its walls, so that it ends in a few minutes, and say in
/// the case what that costs: the advice to add them then shows as accepted, with the reason.
fn without_layers(s: &mut Session, reason: &str) {
    let advice = ok(execute(s, "advice.list", json!({})));
    let missing: Vec<&Value> = advice["advice"].as_array().unwrap().iter().filter(|a| a["rule"] == "bp.mesh.prism_layers").collect();
    assert_eq!(missing.len(), 1, "{advice}");
    ok(execute(s, "advice.accept", json!({"rule": missing[0]["rule"], "node": missing[0]["node"], "reason": reason})));
}

fn add_scenes(s: &mut Session, scenes: &[Value]) -> Vec<String> {
    for sc in scenes {
        ok(execute(s, "scene.add", json!({"scene": sc})));
    }
    scenes.iter().map(|x| x["name"].as_str().unwrap().to_string()).collect()
}

/// Water at 1 m/s through a pipe bend of 90°, 50 mm wide inside: the fluid is inside the part, and
/// the speed at the inlet follows a function of the position, the 1/7 power law of a long pipe
/// (Schlichting, *Boundary-Layer Theory*, ch. XX: the mean is 49/60 of the speed at the centre).
fn pipe_bend(s: &mut Session, dir: &Path) -> Vec<String> {
    let stl = dir.join("pipe-bend.stl");
    fluidcraft::stl::write_stl(&stl, &bend(0.025, 0.03, 0.075, 0.15)).unwrap();
    // as Studio sets up a flow through a part, with the cells FluidCraft picks. (Cells of 2.5 mm at the wall round cells of
    // 6 mm in the middle, which this example had until 0.14.0, made the water gain pressure on its way through the pipe.)
    ok(execute(s, "template.apply", json!({"inputs": {"template": "internal_flow", "part": stl, "scale": 1.0, "speed": 1.0, "fluid": "Water"}})));
    ok(execute(s, "case.set", json!({"out": dir.join("results")})));
    ok(execute(s, "boundary.function", json!({"region": "Fluid volume", "name": "Inlet", "field": "speed", "expression": "1.224 * value * (2 * edge / width)^(1 / 7)"})));
    let speed = json!({"map": "plasma", "title": "Speed"});
    let eye = json!({"type": "custom", "eye": [0.02, 0.09, 0.62], "target": [-0.02, 0.09, 0.0], "up": [0.0, 1.0, 0.0]});
    let field = json!({"name": "Velocity", "component": "magnitude"});
    let scenes = [
        json!({"name": "Speed through the bend", "type": "field", "view": eye, "outline": false, "displayers": [
            {"name": "Mid plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]},
             "color": {"type": "field", "field": field, "scale": speed}}
        ], "annotations": [{"text": "Water through a bend: fast on the inside, then a slow zone after it"}]}),
        json!({"name": "Pressure on the wall", "type": "field", "view": eye, "outline": false, "displayers": [
            {"name": "Wall", "shape": {"type": "surfaces", "names": []},
             "color": {"type": "field", "field": {"name": "Pressure"}, "scale": {"map": "blue_red", "title": "Pressure"}}}
        ], "annotations": [{"text": "The pressure of the water on the pipe's wall"}]}),
    ];
    add_scenes(s, &scenes)
}

/// A house of 8 × 12 m, 7.5 m to the ridge, in a wind of 8 m/s at 10 m over farmland, behind three
/// broad-leaved trees.
fn house_and_trees(s: &mut Session, dir: &Path) -> Vec<String> {
    let stl = dir.join("house.stl");
    fluidcraft::stl::write_stl(&stl, &house(8.0, 12.0, 5.0, 7.5)).unwrap();
    ok(execute(s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "part": stl, "scale": 1.0, "speed": 8.0, "ground": true}})));
    ok(execute(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})));
    ok(execute(s, "case.set", json!({"out": dir.join("results")})));
    ok(execute(s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"})));
    let floor = "Tunnel sides \u{2212}Z";
    ok(execute(s, "boundary.type", json!({"region": "Tunnel", "name": floor, "type": "wall"})));
    ok(execute(s, "boundary.roughness", json!({"region": "Tunnel", "name": floor, "roughness": {"type": "roughness_length", "length": 0.05}})));
    ok(execute(s, "boundary.wind", json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.05}})));
    ok(execute(s, "region.initial", json!({"region": "Tunnel", "initial": {"type": "from_inlets"}})));
    let trees = ["Tree", "Tree 2", "Tree 3"];
    for (name, y) in trees.iter().zip([0.0, 8.0, -8.0]) {
        let crown = json!({"type": "cylinder", "centre": [-12.0, y, 6.5], "axis": [0.0, 0.0, 1.0], "radius": 3.0, "length": 7.0});
        ok(execute(s, "zone.add", json!({"region": "Tunnel", "zone": {"name": name, "shape": crown, "model": {"type": "vegetation", "plant": "tree"}}})));
    }
    // the tunnel is made for the house: the advice makes room for the trees too
    let advice = ok(execute(s, "advice.list", json!({})));
    for a in advice["advice"].as_array().unwrap().iter().filter(|a| a["rule"].as_str().is_some_and(|r| r.starts_with("bp.vegetation"))) {
        ok(execute(s, a["fix"]["command"].as_str().unwrap(), a["fix"]["params"].clone()));
    }
    // (it settles after some 540 iterations: the force that lifts the roof is the last to come to rest)
    mesh_and_steps(s, "2 m", "0.5 m", 0, 700);
    // (the trees' wake is slow to come to rest: closer than the 0.5 % of a Standard run)
    ok(execute(s, "object.patch", json!({"kind": "stop", "name": "Drag coefficient converged", "path": "/tolerance", "value": 0.002})));
    without_layers(s, "A quick example of the wind around a house. Thin cells along its walls give it about a sixth more drag, and take longer to compute.");
    let speed = json!({"map": "blue_red", "title": "Wind"});
    let field = json!({"name": "Velocity", "component": "magnitude"});
    let walls = json!({"name": "House", "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.80, 0.76, 0.68]}});
    let crowns = json!({"name": "Trees", "opacity": 0.55, "shape": {"type": "surfaces", "names": trees}, "color": {"type": "solid", "rgb": [0.10, 0.45, 0.16]}});
    let scenes = [
        json!({"name": "Wind around the house", "type": "field", "view": {"type": "custom", "eye": [-47.0, -47.0, 39.0], "target": [3.0, -2.0, 3.0], "up": [0.0, 0.0, 1.0]},
               "outline": false, "displayers": [
            walls.clone(),
            {"name": "Wind 5 m above the ground", "shape": {"type": "section", "origin": [0.0, 0.0, 5.0], "normal": [0.0, 0.0, 1.0]},
             "color": {"type": "field", "field": field.clone(), "scale": speed.clone()}},
            crowns.clone()
        ], "annotations": [{"text": "The wind 5 m above the ground: the house stands in the lee of the trees"}]})];
    add_scenes(s, &scenes)
}

/// A chip that makes 10 W on a circuit board, with an aluminium heat sink on it and thermal paste
/// between the two, in a stream of air at 5 m/s along the board.
fn chip_cooling(s: &mut Session, dir: &Path) -> Vec<String> {
    let mm = |v: V3| v.map(|x| x * 1e-3);
    let stl = dir.join("heat-sink.stl");
    fluidcraft::stl::write_stl(&stl, &heat_sink([30e-3, 30e-3, 3e-3], 6, 1.5e-3, 12e-3, mm([-15.0, -15.0, 5.0]))).unwrap();
    for (name, size, at) in [("Board", [70.0, 50.0, 2.0], [0.0, 0.0, 1.0]), ("Chip", [20.0, 20.0, 3.0], [0.0, 0.0, 3.5])] {
        ok(execute(s, "parts.add", json!({"name": name, "source": {"type": "box", "size": mm(size)}, "placement": {"translate": mm(at)}})));
    }
    ok(execute(s, "parts.add", json!({"name": "Heat sink", "source": {"type": "discrete", "file": stl, "unit": "m"}})));
    // (the layers of air stay laminar along the board and the fins, which the model has to know)
    ok(execute(s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst_gamma"}})));
    ok(execute(s, "case.set", json!({"speed": 5.0, "out": dir.join("results")})));
    let physics = s.case.setup.physics.get(0).unwrap().name.clone();
    ok(execute(s, "energy.set", json!({"physics": physics, "energy": {"initial_temperature": 293.15}})));
    ok(execute(s, "solid.add", json!({"solid": {"name": "Board", "shape": {"type": "part", "part": "Board"}, "material": "PVC"}})));
    ok(execute(s, "solid.add", json!({"solid": {"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper", "heat_source": {"type": "total", "value": 10.0}}})));
    ok(execute(s, "solid.add", json!({"solid": {"name": "Heat sink", "shape": {"type": "part", "part": "Heat sink"}, "material": "Aluminium"}})));
    ok(execute(s, "solid.contact", json!({"solids": ["Chip", "Heat sink"], "contact": {"type": "layer", "thickness": 1e-4, "conductivity": 1.0}})));
    mesh_and_steps(s, "16 mm", "1 mm", 3, 400);
    let hottest = "Highest temperature of Chip";
    let report = json!({"name": hottest, "type": "volume", "statistic": "maximum", "field": "Temperature", "parts": ["Chip"]});
    ok(execute(s, "report.add", json!({"report": report})));
    until_settled(s, hottest, 100, 0.2);
    let warm = json!({"map": "plasma", "title": "Temperature"});
    let eye = json!({"type": "custom", "eye": [-0.0866, -0.0978, 0.0757], "target": [0.002, 0.0, -0.006], "up": [0.0, 0.0, 1.0]});
    let scenes = [
        json!({"name": "How warm they get", "type": "field", "view": eye, "outline": false, "displayers": [
            {"name": "Parts", "shape": {"type": "surfaces", "names": []}, "color": {"type": "field", "field": {"name": "Temperature"}, "scale": warm}}
        ], "annotations": [{"text": "10 W from the chip: through the paste into the heat sink, and into the air"}]})];
    add_scenes(s, &scenes)
}

/// The quad `a b c d`, seen counter-clockwise from outside, as two triangles.
fn quad(a: V3, b: V3, c: V3, d: V3) -> [[V3; 3]; 2] {
    [[a, b, c], [a, c, d]]
}

/// A pipe of inner radius `bore` and outer radius `outer` that turns by 90° with radius `turn` in
/// the xy plane: a straight `leg` along x up to the origin, the bend, and a straight leg along y.
fn bend(bore: f64, outer: f64, turn: f64, leg: f64) -> Tris {
    use std::f64::consts::{FRAC_PI_2, TAU};
    const AROUND: usize = 48;
    // the centre line: points with the direction it runs in
    let mut line: Vec<([f64; 2], [f64; 2])> = (0..8).map(|i| ([leg * (i as f64 / 8.0 - 1.0), 0.0], [1.0, 0.0])).collect();
    line.extend((0..=24).map(|i| FRAC_PI_2 * i as f64 / 24.0).map(|a| ([turn * a.sin(), turn * (1.0 - a.cos())], [a.cos(), a.sin()])));
    line.extend((1..=8).map(|i| ([turn, turn + leg * i as f64 / 8.0], [0.0, 1.0])));
    let at = |i: usize, r: f64, k: usize| -> V3 {
        let ([x, y], [tx, ty]) = line[i];
        let a = TAU * (k % AROUND) as f64 / AROUND as f64;
        [x - ty * r * a.cos(), y + tx * r * a.cos(), r * a.sin()]
    };
    let end = line.len() - 1;
    let mut tris = vec![];
    for k in 0..AROUND {
        for i in 0..end {
            tris.extend(quad(at(i, outer, k), at(i, outer, k + 1), at(i + 1, outer, k + 1), at(i + 1, outer, k)));
            tris.extend(quad(at(i, bore, k), at(i + 1, bore, k), at(i + 1, bore, k + 1), at(i, bore, k + 1)));
        }
        tris.extend(quad(at(0, outer, k), at(0, bore, k), at(0, bore, k + 1), at(0, outer, k + 1)));
        tris.extend(quad(at(end, bore, k), at(end, outer, k), at(end, outer, k + 1), at(end, bore, k + 1)));
    }
    tris
}

/// A house on the ground with a saddle roof whose ridge runs along y, centred on the origin:
/// `depth` along x, `width` along y, `eaves` high at the walls and `ridge` high in the middle.
fn house(depth: f64, width: f64, eaves: f64, ridge: f64) -> Tris {
    let (x, y) = (0.5 * depth, 0.5 * width);
    // the gable, counter-clockwise seen from -y
    let gable = [[-x, 0.0], [x, 0.0], [x, eaves], [0.0, ridge], [-x, eaves]];
    let at = |i: usize, y: f64| -> V3 { [gable[i % 5][0], y, gable[i % 5][1]] };
    let mut tris: Tris = (0..5).flat_map(|i| quad(at(i, -y), at(i, y), at(i + 1, y), at(i + 1, -y))).collect();
    for i in 1..4 {
        tris.push([at(0, -y), at(i, -y), at(i + 1, -y)]);
        tris.push([at(0, y), at(i + 1, y), at(i, y)]);
    }
    tris
}

/// A heat sink with its lowest corner at `at`: a plate of size `plate` with `n` fins along x,
/// `thick` and `high`, evenly spread over its width.
fn heat_sink(plate: V3, n: usize, thick: f64, high: f64, at: V3) -> Tris {
    let gap = (plate[1] - n as f64 * thick) / (n - 1) as f64;
    // across the width: fin, gap, fin, ..., fin
    let y = |k: usize| at[1] + (k / 2) as f64 * (thick + gap) + (k % 2) as f64 * thick;
    let ([x0, x1], [z0, z1, z2]) = ([at[0], at[0] + plate[0]], [at[2], at[2] + plate[2], at[2] + plate[2] + high]);
    let mut tris = vec![];
    // the ends of a strip from y a to b and z c to d
    let ends = |a: f64, b: f64, c: f64, d: f64| [quad([x0, a, c], [x0, a, d], [x0, b, d], [x0, b, c]), quad([x1, a, c], [x1, b, c], [x1, b, d], [x1, a, d])];
    let strips = 2 * n - 1;
    for k in 0..strips {
        let (a, b, fin) = (y(k), y(k + 1), k % 2 == 0);
        let top = if fin { z2 } else { z1 };
        tris.extend(quad([x0, a, z0], [x0, b, z0], [x1, b, z0], [x1, a, z0]));
        tris.extend(quad([x0, a, top], [x1, a, top], [x1, b, top], [x0, b, top]));
        tris.extend(ends(a, b, z0, z1).concat());
        if fin {
            tris.extend(ends(a, b, z1, z2).concat());
            tris.extend(quad([x0, a, z1], [x1, a, z1], [x1, a, z2], [x0, a, z2]));
            tris.extend(quad([x0, b, z1], [x0, b, z2], [x1, b, z2], [x1, b, z1]));
        }
    }
    let (a, b) = (y(0), y(strips));
    tris.extend(quad([x0, a, z0], [x1, a, z0], [x1, a, z1], [x0, a, z1]));
    tris.extend(quad([x0, b, z0], [x0, b, z1], [x1, b, z1], [x1, b, z0]));
    tris
}

/// A closed wing of NACA 2412 section, `chord` and `span` m, its leading edge at the origin, span
/// along y (centred), turned `aoa` rad nose up about the y axis.
fn wing(chord: f64, span: f64, aoa: f64) -> Vec<[V3; 3]> {
    let (m, p, t) = (0.02, 0.4, 0.12);
    let n = 60;
    // x from 0 to 1 with cosine spacing: fine at the nose and the tail
    let xs: Vec<f64> = (0..=n).map(|i| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / n as f64).cos())).collect();
    let (mut upper, mut lower) = (vec![], vec![]);
    for &x in &xs {
        let yt = 5.0 * t * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4));
        let (yc, dy) = if x < p {
            (m / (p * p) * (2.0 * p * x - x * x), 2.0 * m / (p * p) * (p - x))
        } else {
            (m / ((1.0 - p).powi(2)) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x), 2.0 * m / ((1.0 - p).powi(2)) * (p - x))
        };
        let th = dy.atan();
        upper.push([x - yt * th.sin(), yc + yt * th.cos()]);
        lower.push([x + yt * th.sin(), yc - yt * th.cos()]);
    }
    // one closed outline: along the top to the tail, back along the bottom (no repeated points)
    let mut outline: Vec<[f64; 2]> = upper.clone();
    outline.extend(lower.iter().rev().skip(1).take(n - 1));
    let pt = |q: [f64; 2], y: f64| -> V3 {
        let (x, z) = ((q[0] - 0.25) * chord, q[1] * chord);
        let (c, s) = (aoa.cos(), aoa.sin());
        // nose up: the tail drops
        [0.25 * chord + x * c + z * s, y, -x * s + z * c]
    };
    let k = outline.len();
    let (y0, y1) = (-0.5 * span, 0.5 * span);
    let mut tris = vec![];
    for i in 0..k {
        let j = (i + 1) % k;
        let (a, b, c, d) = (pt(outline[i], y0), pt(outline[j], y0), pt(outline[j], y1), pt(outline[i], y1));
        // outwards normals: the outline runs along the top towards the tail, so the skin faces +z there
        tris.push([a, d, c]);
        tris.push([a, c, b]);
    }
    // the tip caps: fans from the middle of the section
    let mid = [outline.iter().map(|q| q[0]).sum::<f64>() / k as f64, outline.iter().map(|q| q[1]).sum::<f64>() / k as f64];
    for i in 0..k {
        let j = (i + 1) % k;
        tris.push([pt(mid, y0), pt(outline[j], y0), pt(outline[i], y0)]);
        tris.push([pt(mid, y1), pt(outline[i], y1), pt(outline[j], y1)]);
    }
    tris
}

/// Run the case here and draw its scenes into `dir`; the first scene is `preview.png`.
fn run_here(s: &mut Session, dir: &Path, scenes: &[String]) {
    let t = std::time::Instant::now();
    // FC_FLOW shortens a trial run of the ball and the wing
    if let Some(f) = std::env::var("FC_FLOW").ok().and_then(|v| v.parse::<f64>().ok()) {
        ok(execute(s, "case.set", json!({"flow_throughs": f})));
    }
    // the lattice asks for a graphics card, which the machine that builds the packages has none of
    if matches!(s.case.solver.method, fluidcraft::case::SolverMethod::Lbm { .. }) {
        ok(execute(s, "case.set", json!({"device": "cpu"})));
    }
    ok(execute(s, "run.start", json!({})));
    let st = loop {
        let st = ok(execute(s, "run.status", json!({"wait_s": 300, "until_end": true})));
        if !matches!(st["state"].as_str(), Some("starting" | "initialising" | "running")) {
            break st;
        }
    };
    println!("run: {} after {} steps ({:.0} s)", st["state"], st["step"], t.elapsed().as_secs_f64());
    draw(s, dir, scenes, None);
}

fn draw(s: &mut Session, dir: &Path, scenes: &[String], step: Option<Value>) {
    for (k, name) in scenes.iter().enumerate() {
        let (w, h) = if k == 0 { (960, 540) } else { (1600, 900) };
        let pic = execute(s, "scene.render", json!({"scene": name, "width": w, "height": h, "run": 1, "step": step.clone().unwrap_or(Value::Null)})).unwrap();
        let file = dir.join(if k == 0 { "preview.png".to_string() } else { format!("scene_{}.png", k + 1) });
        std::fs::write(&file, &pic.images[0].bytes).unwrap();
        println!("picture: {}", file.display());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each start-page example, set up and saved as the package does, opens in Studio's code path
    /// (`case.open`) from the folder the user has it in, and a modest PC runs it in minutes: the
    /// lattice Boltzmann ones are at the Draft fidelity level, and the finite-volume ones have the
    /// cells their card says.
    #[test]
    fn the_start_page_examples_open_anywhere_and_stay_small() {
        let root = std::env::temp_dir().join(format!("fluidcraft-start-examples-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        for name in EXAMPLES {
            let (made, moved) = (root.join(format!("{name} as made")), root.join(name));
            std::fs::create_dir_all(&made).unwrap();
            let mut s = Session::default();
            set_up(name, &mut s, &made, None);
            let file = format!("{name}.fluidcraft.toml");
            ok(execute(&mut s, "case.save", json!({"path": made.join(&file)})));
            let text = std::fs::read_to_string(made.join(&file)).unwrap();
            assert!(!text.contains("as made"), "{name}: the case file names the folder it was made in");
            std::fs::rename(&made, &moved).unwrap();

            let mut opened = Session::default();
            ok(execute(&mut opened, "case.open", json!({"path": moved.join(&file)})));
            let check = ok(execute(&mut opened, "case.check", json!({})));
            assert_eq!(check["can_run"], true, "{name}: {check}");
            // the text on the card says what it is
            let card = card_text(name).1;
            match opened.estimate() {
                Some(e) => {
                    assert_eq!(e.level, Some(fluidcraft::preflight::Level::Draft), "{name}: the card says Draft, the fidelity must be Draft, not Custom");
                    assert!(e.cells < 3_000_000, "{name}: {} cells is too many for a start-page example", e.cells);
                    assert!(card.contains("Draft quality"), "{name}: {card}");
                }
                None => {
                    let mesh = ok(execute(&mut opened, "mesh.generate", json!({})));
                    let cells = mesh["cells"].as_u64().unwrap();
                    let said: u64 = card.split_once("About ").and_then(|(_, t)| t.split_once(" cells")).map(|(n, _)| n.replace(' ', "").parse().unwrap()).unwrap_or_else(|| panic!("{name}: {card}"));
                    assert!(said < 200_000 && cells.abs_diff(said) < said / 10, "{name}: {cells} cells, and the card says {said}");
                }
            }
        }
        let _ = std::fs::remove_dir_all(&root);
    }
}
