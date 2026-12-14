// SPDX-License-Identifier: AGPL-3.0-or-later
//! "Render in Blender" from start to end, for trying it out and for pictures of it.
//!
//! `cargo run --release -p fluidcraft-api --example blender_demo -- <folder> [tunnel|ocean] [preview|good|final]`
//!
//! tunnel: a small lattice run past a ball, saved along the way; a scene with the ball, a
//!         velocity section and streamlines, rendered as a video in the studio look.
//! ocean:  a made-up free surface with travelling waves and a boat-like body dropping into it
//!         (no solver), rendered in the ocean look: shows the water material and moving bodies.
//!
//! Blender is found as Studio finds it (FLUIDCRAFT_BLENDER, PATH, install folders); without it
//! the export folder is written and the command to render it is printed.

use fluidcraft::case::{Scene, SceneKind};
use fluidcraft_api::blender::{export, find_blender, render, Request, Stage, Steps};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::scene::{ColorBy, ColorScaleSpec, Colormap, Displayer, FieldRef, FieldScene, RangeSpec, Seeds, Shape, StreamDirection, View};
use fluidcraft_post::blender::{Frame, Look, Options, Quality};
use fluidcraft_post::{Drawing, Primitive, TriSurface};
use serde_json::json;
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let dir = PathBuf::from(args.get(1).map(String::as_str).unwrap_or("blender-demo"));
    let what = args.get(2).map(String::as_str).unwrap_or("tunnel");
    let quality = Quality::parse(args.get(3).map(String::as_str).unwrap_or("good")).expect("quality: preview, good or final");
    // picture size, e.g. 1280x720
    let size: Vec<u32> = args.get(4).map(|s| s.split('x').filter_map(|v| v.parse().ok()).collect()).unwrap_or_default();
    let (w, h) = if size.len() == 2 { (size[0], size[1]) } else { (960, 540) };
    std::fs::create_dir_all(&dir).unwrap();
    let dir = dir.canonicalize().unwrap();
    let folder = match what {
        "ocean" => ocean(&dir, quality, w, h),
        _ => tunnel(&dir, quality, w, h),
    };
    let Some(blender) = find_blender() else {
        println!("no Blender found; render later with:\n  blender -b -P {0}/fluidcraft_blender.py -- {0} render", folder.display());
        return;
    };
    println!("rendering with {}", blender.display());
    let t = std::time::Instant::now();
    let r = render(&blender, &folder, &AtomicBool::new(false), &mut |s| match s {
        Stage::Rendering(a, b) => println!("  frame {a}/{b} ({:.0} s)", t.elapsed().as_secs_f64()),
        Stage::Building(a, b) if a == b => println!("  scene built"),
        Stage::Overlay => println!("  colour bars"),
        Stage::Encoding => println!("  video"),
        _ => {}
    })
    .unwrap_or_else(|e| panic!("{e}"));
    println!("blend file: {}\npicture: {:?}\nvideo: {:?}\n({:.0} s)", r.blend.display(), r.picture, r.video, t.elapsed().as_secs_f64());
}

fn field(name: &str, map: Colormap) -> ColorBy {
    ColorBy::Field { field: FieldRef::new(name), scale: ColorScaleSpec { map, range: RangeSpec::Auto, ..ColorScaleSpec::default() } }
}

/// A lattice run past a ball, and a scene of it written for Blender.
fn tunnel(dir: &Path, quality: Quality, width: u32, height: u32) -> PathBuf {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 3)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 20, "flow_throughs": 1.2, "device": "cpu", "out": dir.join("out")})).unwrap();
    execute(&mut s, "run.start", json!({"history_every_s": 0.1})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 1800, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    let set = s.fields().unwrap();
    let (lo, hi) = set.bounds().unwrap();
    println!("domain {lo:?} .. {hi:?}");
    let part = Displayer::new("Ball", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [0.85, 0.32, 0.1] });
    let mut plane = Displayer::new("Velocity section", Shape::Section { origin: [0.0, 0.0, 0.0], normal: [0.0, 0.0, 1.0] }, field("Velocity", Colormap::Viridis));
    plane.opacity = 1.0;
    let x0 = lo[0] + 0.15 * (hi[0] - lo[0]);
    let seeds = Seeds::Plane { origin: [x0, 0.0, 0.0], normal: [1.0, 0.0, 0.0], size: 1.6, count: 7 };
    let mut lines = Displayer::new(
        "Streamlines",
        Shape::Streamlines { field: "Velocity".into(), seeds, direction: StreamDirection::default(), max_length: 0.0, step: 0.0, max_steps: 0 },
        field("Velocity", Colormap::Plasma),
    );
    lines.line_width = 3.0;
    let scene = FieldScene { displayers: vec![part, plane, lines], view: View::Iso, outline: false, axes: false, ..Default::default() };
    s.case.scenes.add(Scene::new("Ball in the tunnel", SceneKind::Field(scene)));
    // the case, to open in Studio (Tools > Render in Blender)
    execute(&mut s, "case.save", json!({"path": dir.join("ball.fluidcraft.toml")})).unwrap();
    let req = Request { scene: "Ball in the tunnel".into(), steps: Steps::Every(1), width, height, quality, look: Look::Auto, ..Default::default() };
    let w = export(&s, &req, &mut |a, b| println!("  drawn {a}/{b}")).unwrap();
    println!("wrote {} frames to {} ({:?} look)", w.frames, w.dir.display(), w.look);
    w.dir
}

/// A grid surface z = h(x, y), with a value per vertex when `value` gives one.
fn grid(n: usize, size: f32, h: impl Fn(f32, f32) -> f32) -> TriSurface {
    let mut t = TriSurface::default();
    for j in 0..=n {
        for i in 0..=n {
            let (x, y) = (-size / 2.0 + size * i as f32 / n as f32, -size / 2.0 + size * j as f32 / n as f32);
            t.positions.push([x, y, h(x, y)]);
        }
    }
    let row = (n + 1) as u32;
    for j in 0..n as u32 {
        for i in 0..n as u32 {
            let a = j * row + i;
            t.indices.extend([a, a + 1, a + row + 1, a, a + row + 1, a + row]);
        }
    }
    t
}

/// A made-up free surface with waves and a boat-like body dropping into it, written for Blender.
fn ocean(dir: &Path, quality: Quality, width: u32, height: u32) -> PathBuf {
    let water = Displayer::new("Free surface", Shape::Isosurface { field: FieldRef::new("Water fraction"), value: 0.5 }, ColorBy::Solid { rgb: [0.2, 0.4, 0.7] });
    let hull = Displayer::new("Lifeboat", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [1.0, 0.45, 0.05] });
    let scene = FieldScene {
        displayers: vec![water, hull],
        view: View::Custom { eye: [-22.0, -26.0, 9.0], target: [0.0, 0.0, 0.0], up: [0.0, 0.0, 1.0] },
        outline: false,
        axes: false,
        ..Default::default()
    };
    let n = 36;
    let mut frames = vec![];
    for f in 0..n {
        let t = f as f32 * 0.08;
        // the body falls, hits the water at about 1 s and bobs; the splash is a ring wave
        let zb = if t < 1.0 { 6.0 - 6.0 * t * t } else { -0.6 * (-(t - 1.0) * 1.5).exp() * (6.0 * (t - 1.0)).cos() };
        let pitch = 0.35 * (1.0 - (t / 1.4).min(1.0));
        let surf = grid(160, 40.0, |x, y| {
            let r = (x * x + y * y).sqrt();
            let swell = 0.25 * (0.5 * x - 1.6 * t).sin() + 0.12 * (0.8 * y + 0.4 * x - 2.1 * t).sin();
            let ring = if t > 1.0 { 0.5 * (-(r - 3.5 * (t - 1.0)).powi(2)).exp() * (2.5 * (r - 3.5 * (t - 1.0))).cos() / (1.0 + 0.3 * r) } else { 0.0 };
            swell + ring
        });
        // an ellipsoid hull, 7 m long, pitched nose down
        let mut hull = TriSurface::default();
        let (nu, nv) = (48usize, 24usize);
        for j in 0..=nv {
            let v = std::f32::consts::PI * j as f32 / nv as f32;
            for i in 0..nu {
                let u = std::f32::consts::TAU * i as f32 / nu as f32;
                let (x, y, z) = (3.5 * v.cos(), 1.3 * v.sin() * u.cos(), 1.1 * v.sin() * u.sin());
                let (xr, zr) = (x * pitch.cos() + z * pitch.sin(), -x * pitch.sin() + z * pitch.cos());
                hull.positions.push([xr, y, zr + zb]);
            }
        }
        for j in 0..nv as u32 {
            for i in 0..nu as u32 {
                let (a, b) = (j * nu as u32 + i, j * nu as u32 + (i + 1) % nu as u32);
                hull.indices.extend([a, a + nu as u32, b, b, a + nu as u32, b + nu as u32]);
            }
        }
        let mut d = Drawing { primitives: vec![Primitive::Triangles(surf), Primitive::Triangles(hull)], origins: vec![Some(0), Some(1)], ..Default::default() };
        d.fit_bounds();
        frames.push(Frame { step: f as u64 * 100, time: t as f64, drawing: d });
    }
    let folder = dir.join("ocean");
    let o = Options { name: "Lifeboat drop (made-up data)".into(), width, height, fps: 12, look: Look::Auto, quality, camera: None, outline: false, overlay: true };
    let w = fluidcraft_post::blender::write(&folder, &scene, &frames, &o).unwrap();
    println!("wrote {} frames to {} ({:?} look)", w.frames, w.dir.display(), w.look);
    w.dir
}
