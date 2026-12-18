// SPDX-License-Identifier: AGPL-3.0-or-later
//! The example cases on Studio's start page that need no outside file: a ball's wake and a wing's
//! tip vortices, each a folder with its geometry, its case (with scenes that look good) and a
//! `preview.png` the start page shows on its card. Set up through the command layer as Studio or
//! an agent would.
//!
//! `cargo run --release -p fluidcraft-api --example start_examples -- [--out folder]
//! [--only sphere-wake|wing-vortices] [--run] [--cells N]`
//!
//! Each case goes to `<out>/<name>/`. With `--run` the case is run here too and its scenes are
//! drawn into the folder (`preview.png` is the first scene); without it the folder holds no
//! preview. `--cells` sets the tunnel's resolution instead of the Draft level (trial runs only).

use fluidcraft_api::{execute, Output, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

type V3 = [f64; 3];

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
    for name in ["sphere-wake", "wing-vortices"] {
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
        let scenes = match name {
            "sphere-wake" => sphere_wake(&mut s, &dir, a.cells),
            _ => wing_vortices(&mut s, &dir, a.cells),
        };
        let (title, what) = card_text(name);
        std::fs::write(dir.join("example.txt"), format!("{title}\n{what}\n")).unwrap();
        let check = ok(execute(&mut s, "case.check", json!({})));
        assert_eq!(check["can_run"], true, "{name}: {check}");
        save_portable(&s, &dir.join(format!("{name}.fluidcraft.toml")));
        println!("case: {}", dir.join(format!("{name}.fluidcraft.toml")).display());
        if a.run {
            run_here(&mut s, &dir, &scenes);
        }
    }
}

/// The title and the one-line description of an example's card on the start page.
fn card_text(name: &str) -> (&'static str, &'static str) {
    match name {
        "sphere-wake" => {
            ("Wind past a ball", "The vortices a ball sheds in a 10 m/s wind, with streamlines and the wake on a plane. Draft quality, a few minutes: raise Fidelity for the picture shown.")
        }
        _ => (
            "Wing tip vortices",
            "A finite wing at 10 degrees in a 20 m/s wind: the vortices at its tips and the pressure on its skin. Draft quality, a few minutes: raise Fidelity for the picture shown.",
        ),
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
    ok(execute(s, "case.set", json!({"speed": 10.0, "out": dir.join("results")})));
    start_level(s, cells);
    ok(execute(s, "field_function.add", json!({"function": {"name": "Speed", "expression": "mag($Velocity)", "unit": "m/s"}})));
    let speed = json!({"map": "plasma", "title": "Speed", "range": {"type": "fixed", "min": 0.0, "max": 14.0}});
    let side = json!({"type": "custom", "eye": [3.0, -7.5, 2.4], "target": [1.6, 0.0, 0.0], "up": [0.0, 0.0, 1.0]});
    let ball = json!({"name": "Ball", "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.92, 0.92, 0.95]}});
    let mut scenes = [
        json!({"name": "Vortices behind the ball", "type": "field", "view": side, "outline": false, "displayers": [
            ball.clone(),
            {"name": "Vortices", "shape": {"type": "isosurface", "field": {"name": "Q-criterion"}, "value": 25.0},
             "color": {"type": "field", "field": {"name": "Speed"}, "scale": speed.clone()}}
        ], "annotations": [{"text": "A ball in a 10 m/s wind: the vortices it sheds (Q-criterion)"}]}),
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
            {"name": "Vortices", "shape": {"type": "isosurface", "field": {"name": "Q-criterion"}, "value": 150.0},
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
    // this machine has no GPU; FC_FLOW shortens a trial run
    if let Some(f) = std::env::var("FC_FLOW").ok().and_then(|v| v.parse::<f64>().ok()) {
        ok(execute(s, "case.set", json!({"flow_throughs": f})));
    }
    ok(execute(s, "case.set", json!({"device": "cpu"})));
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

/// Save the case with its files named relative to the case file, so the folder can be moved.
fn save_portable(s: &Session, path: &Path) {
    let dir = path.parent().unwrap();
    let mut case = s.case.clone();
    for p in &mut case.tunnel.parts {
        if let fluidcraft::parts::PartSource::Discrete { file, .. } = &mut p.source {
            if let Ok(rel) = file.strip_prefix(dir) {
                *file = rel.to_path_buf();
            }
        }
    }
    if let Ok(rel) = case.tunnel.out.strip_prefix(dir) {
        case.tunnel.out = rel.to_path_buf();
    }
    case.save(path).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each start-page example, set up and saved as the package does, opens in Studio's code
    /// path (`case.open`) at the Draft fidelity level with a grid a modest PC can run in minutes.
    #[test]
    fn the_start_page_examples_open_at_draft_and_stay_small() {
        for name in ["sphere-wake", "wing-vortices"] {
            let dir = std::env::temp_dir().join(format!("fluidcraft-start-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            let mut s = Session::default();
            if name == "sphere-wake" {
                sphere_wake(&mut s, &dir, None);
            } else {
                wing_vortices(&mut s, &dir, None);
            }
            let file = dir.join(format!("{name}.fluidcraft.toml"));
            save_portable(&s, &file);
            let mut opened = Session::default();
            ok(execute(&mut opened, "case.open", json!({"path": file})));
            let e = opened.estimate().unwrap_or_else(|| panic!("{name}: no estimate"));
            assert_eq!(e.level, Some(fluidcraft::preflight::Level::Draft), "{name}: the card says Draft, the fidelity must be Draft, not Custom");
            assert!(e.cells < 3_000_000, "{name}: {} cells is too many for a start-page example", e.cells);
            // the text on the card says what it is
            assert!(card_text(name).1.contains("Draft quality"), "{name}");
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}
