// SPDX-License-Identifier: AGPL-3.0-or-later
//! Why Rudolph's nose is red, as a case to open in Studio: Santa's sleigh and Rudolph at
//! supersonic speed, set up through the command layer as Studio or an agent would.
//!
//! Air that is brought to rest in front of a body heats up by V²/(2 c_p). Rudolph flies in
//! front, and his nose is the very front of the team, where the air stops: at Mach 3.5 and
//! −10 °C that air is about 635 °C, hotter than the Draper point (525 °C), where things start
//! to glow dull red in the dark.
//!
//! Writes into the folder given (default `santa-case`):
//!
//! * `rudolph.stl`: Rudolph, with his nose as a surface of its own (`Rudolph/Nose`),
//! * `sleigh.stl`: the sleigh with Santa and his sack of presents,
//! * `santa_model.obj` and `.mtl`: a more detailed Santa, sleigh and Rudolph in colour, for show
//!   only: the scenes draw it over the flow (a "3D model" displayer),
//! * `santa.fluidcraft.toml`: the case, with its files named relative to it, so the folder can
//!   be moved; open it in Studio and press Run.
//!
//! The case: the density-based solver, air as an ideal gas coming in as a free stream at Mach
//! 3.5, −10 °C and 1 atm, free streams on the tunnel's sides too (the advisor's fix), so the
//! shock waves leave the domain; an automated mesh with a refinement zone of fine cells around
//! the nose; scenes of the Mach number, the temperature and a schlieren picture on the plane
//! through the team, and of Rudolph's surface temperature; a point at the tip of the nose and a
//! line into it to read the temperature on.
//!
//! `cargo run --release -p fluidcraft-api --example santa_case -- [--out folder] [--mach 3.5]
//! [--base 0.4] [--steps N] [--blender preview|good|final]` (`--base` is the automated mesh's
//! base size in m; `--steps` also runs the case here for N iterations and draws its scenes into
//! the folder; `--blender` then renders the scenes in Blender too, as Studio's Render in Blender
//! does, into `blender_*.png`).

use fluidcraft_api::{execute, Output, Session};
use fluidcraft_mesh::geom::V3;
use fluidcraft_mesh::implicit::triangulate;
use serde_json::{json, Value};
use std::io::Write;
use std::path::{Path, PathBuf};

#[path = "../../fv/examples/santa/scene.rs"]
mod scene;
#[path = "../../fv/examples/santa/detail.rs"]
mod detail;

/// The free stream's temperature, K (−10 °C) and the gas constant ratio of air.
const T_AIR: f64 = 263.15;
const GAMMA: f64 = 1.4;

struct Args {
    out: PathBuf,
    mach: f64,
    base: f64,
    steps: usize,
    /// Render the scenes in Blender after the run, at this quality.
    blender: Option<fluidcraft_post::blender::Quality>,
}

fn args() -> Args {
    let mut a = Args { out: PathBuf::from("santa-case"), mach: 3.5, base: 0.4, steps: 0, blender: None };
    let v: Vec<String> = std::env::args().skip(1).collect();
    for pair in v.chunks(2) {
        let value = pair.get(1).cloned().unwrap_or_default();
        match pair[0].as_str() {
            "--out" => a.out = PathBuf::from(value),
            "--mach" => a.mach = value.parse().expect("--mach"),
            "--base" => a.base = value.parse().expect("--base"),
            "--steps" => a.steps = value.parse().expect("--steps"),
            "--blender" => a.blender = Some(fluidcraft_post::blender::Quality::parse(&value).expect("--blender preview, good or final")),
            o => panic!("unknown argument {o}"),
        }
    }
    a
}

fn ok(r: Result<Output, fluidcraft_api::ApiError>) -> Value {
    match r {
        Ok(o) => o.json,
        Err(e) => panic!("{e}"),
    }
}

/// The case's frame: the air flows along +x as in a wind tunnel, so the team flies towards −x.
fn flip(p: V3) -> V3 {
    [-p[0], p[1], p[2]]
}

/// Rudolph's nose in the case's frame: its centre and radius, m.
fn nose() -> (V3, f64) {
    (flip(scene::NOSE.0), scene::NOSE.1)
}

fn main() {
    let a = args();
    std::fs::create_dir_all(&a.out).unwrap();
    let out = std::path::absolute(&a.out).unwrap();
    let t = std::time::Instant::now();

    // 1. The geometry: two closed solids, Rudolph's nose a surface of its own
    let rudolph = triangulate(&|p| scene::rudolph(flip(p)), [-1.4, -0.5, 0.55], [1.4, 0.5, 2.5], 0.018);
    let (mut body, mut tip) = (vec![], vec![]);
    for t in rudolph {
        let c = [0, 1, 2].map(|k| (t[0][k] + t[1][k] + t[2][k]) / 3.0);
        let [r, n, _, _] = scene::parts(flip(c));
        if n < r {
            tip.push(t);
        } else {
            body.push(t);
        }
    }
    write_ascii_stl(&out.join("rudolph.stl"), &[("Body", &body), ("Nose", &tip)]);
    let sleigh = triangulate(&|p| scene::sleigh(flip(p)), [2.1, -0.75, 0.3], [5.0, 0.75, 2.8], 0.025);
    write_binary_stl(&out.join("sleigh.stl"), "Sleigh", &sleigh);
    println!("geometry: Rudolph {} + {} triangles (nose), sleigh {}; {:.1} s", body.len(), tip.len(), sleigh.len(), t.elapsed().as_secs_f64());
    let t = std::time::Instant::now();
    let n = write_model(&out.join("santa_model.obj"));
    println!("3D model for show: {n} triangles; {:.1} s", t.elapsed().as_secs_f64());

    // 2. The case, through the commands
    let mut s = Session::default();
    ok(execute(&mut s, "case.set", json!({"out": out.join("out")})));
    for (name, file) in [("Rudolph", "rudolph.stl"), ("Sleigh", "sleigh.stl")] {
        ok(execute(&mut s, "parts.add", json!({"name": name, "source": {"type": "discrete", "file": out.join(file), "unit": "m"}})));
    }
    // the density-based solver: the physics becomes an inviscid, steady ideal gas (air)
    ok(execute(&mut s, "solver.set", json!({"method": {"method": "fv_density", "flux": "hlle"}})));
    ok(execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": T_AIR}})));
    let free = json!({"type": "free_stream", "mach": a.mach, "direction": [1.0, 0.0, 0.0], "pressure": 0.0, "temperature": T_AIR});
    ok(execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "Inlet", "kind": free})));
    // in supersonic flow nothing travels ahead of the bow shock: a short way upstream is enough,
    // and the sides only need room for the shock waves to leave
    ok(execute(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"upstream": 0.25, "downstream": 1.0, "sides": 0.6, "above": 0.5, "below": 0.5}})));
    // the advisor finds the tunnel's slip sides, which reflect the shock waves: take its fix.
    // Its domain rules are for subsonic flow: accept them, with the reason
    let advice = ok(execute(&mut s, "advice.list", json!({})));
    for i in advice["advice"].as_array().unwrap() {
        let reason = match i["rule"].as_str().unwrap() {
            "bp.boundary.reflecting_sides" => {
                ok(execute(&mut s, i["fix"]["command"].as_str().unwrap(), i["fix"]["params"].clone()));
                continue;
            }
            "bp.domain.size" => "Supersonic flow: no disturbance travels ahead of the bow shock, so a quarter of the team's length ahead of it is room enough; the sides are free streams that let the shock waves out, and the outflow behind is mostly supersonic. The rule's distances are for subsonic flow.",
            "bp.domain.blockage" => "The sides are free streams, not walls: the air can leave through them, so the domain does not squeeze the flow the way a closed wind tunnel would.",
            _ => continue,
        };
        ok(execute(&mut s, "advice.accept", json!({"rule": i["rule"], "node": i["node"], "reason": reason})));
    }
    // the nose is 11 cm across, which the surface cells (a sixteenth of the base size) cross in
    // four or five: a ball of finer cells around it lets the air stop at its tip. The rest is for a
    // picture of the shock waves: cells small enough for every antler would be a million
    let mesh = s.case.solver.mesh.clone();
    let (c, r) = nose();
    let zone = json!({"name": "Nose", "shape": {"type": "sphere", "centre": c, "radius": r + 0.1}, "size": r / 7.0});
    ok(execute(
        &mut s,
        "object.set",
        json!({"kind": "mesh", "name": mesh, "object": {"type": "polyhedral", "source": "automated", "base_size": a.base, "surface_size": a.base / 16.0, "curvature": 0.0, "prism_layers": 0, "zones": [zone]}}),
    ));
    // a steady run counts iterations: the tunnel's flow-throughs do not apply
    ok(execute(&mut s, "stopping.add", json!({"criterion": {"name": "Iterations", "type": "steps", "steps": 2000}})));
    ok(execute(&mut s, "stopping.enable", json!({"name": "Flow-throughs", "enabled": false})));
    things_to_look_at(&mut s, a.mach, &out.join("santa_model.obj"));

    let advice = ok(execute(&mut s, "advice.list", json!({})));
    for i in advice["advice"].as_array().unwrap() {
        println!("advice [{}] {}: {}", i["severity"], i["rule"], i["message"]);
    }
    let check = ok(execute(&mut s, "case.check", json!({})));
    assert_eq!(check["can_run"], true, "{check}");
    save_portable(&s, &out.join("santa.fluidcraft.toml"));
    println!("case: {}", out.join("santa.fluidcraft.toml").display());

    let t = std::time::Instant::now();
    let (plan, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    println!(
        "mesh: {} cells in {:.0} s; base {:.3} m, surface {:.4} m, wake {:.3} m, {} prism layers; domain {:?} to {:?}",
        auto.mesh.n_cells(),
        t.elapsed().as_secs_f64(),
        plan.base_size.value,
        plan.surface_size.value,
        plan.wake_size.value,
        plan.prism_layers.value,
        plan.min,
        plan.max
    );
    for w in &auto.warnings {
        println!("  mesh warning: {w}");
    }
    if a.steps > 0 {
        run_here(&mut s, a.steps, &out);
        if let Some(q) = a.blender {
            in_blender(&s, q, &out);
        }
    }
}

/// The scenes, the temperature in °C, and a point and a line at Rudolph's nose.
fn things_to_look_at(s: &mut Session, mach: f64, model: &Path) {
    let t0 = T_AIR * (1.0 + 0.5 * (GAMMA - 1.0) * mach * mach);
    ok(execute(s, "field_function.add", json!({"function": {"name": "Temperature in C", "expression": "$Temperature - 273.15", "unit": "°C"}})));
    let (c, r) = nose();
    // the point just ahead of the nose's tip, where the air stops, and a line along the axis
    // from well ahead of the bow shock into it
    let tip = [c[0] - r - 0.004, c[1], c[2]];
    ok(execute(s, "derived_part.add", json!({"part": {"name": "Nose tip", "shape": {"type": "point", "at": tip}}})));
    ok(execute(s, "derived_part.add", json!({"part": {"name": "Line into the nose", "shape": {"type": "line", "from": [c[0] - 0.8, c[1], c[2]], "to": tip, "points": 400}}})));
    // the plane through the team, seen from the side: the air comes from the left
    let side = json!({"type": "custom", "eye": [3.2, -13.0, 1.5], "target": [3.2, 0.0, 1.5], "up": [0.0, 0.0, 1.0]});
    let section = |name: &str, field: &str, scale: Value| {
        json!({"name": name, "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0]},
               "color": {"type": "field", "field": {"name": field}, "scale": scale}})
    };
    let celsius = json!({"map": "plasma", "title": "Temperature", "range": {"type": "fixed", "min": T_AIR - 273.15, "max": (t0 - 273.15).ceil()}});
    let note = format!("Air that stops at Rudolph's nose: up to {:.0} °C. Red glow from 525 °C", t0 - 273.15);
    // the detailed model over the flow, for show: the solver saw the simpler shapes under it
    let team = json!({"name": "Santa, sleigh and Rudolph", "shape": {"type": "model", "path": model}});
    let mach_scale = json!({"map": "blue_red", "range": {"type": "fixed", "min": 0.0, "max": mach}});
    let scenes = [
        json!({"name": "Mach number", "type": "field", "view": side, "outline": false, "displayers": [
            section("Plane through the team", "Mach number", mach_scale.clone()), team.clone()
        ], "annotations": [{"text": format!("Mach {mach}, −10 °C: the shock waves around Rudolph and Santa")}]}),
        json!({"name": "Temperature", "type": "field", "view": side, "outline": false, "displayers": [
            section("Plane through the team", "Temperature in C", celsius.clone()), team.clone()
        ], "annotations": [{"text": note.clone()}]}),
        json!({"name": "Schlieren", "type": "field", "view": side, "outline": false, "displayers": [
            section("Plane through the team", "Schlieren", json!({"map": "grayscale", "reversed": true, "log": true, "range": {"type": "fixed", "min": 0.05, "max": 50.0}})), team.clone()
        ], "annotations": [{"text": "Schlieren: where the density changes fast"}]}),
        // the team in 3D, seen from ahead and above on the plane through it, for Render in Blender
        json!({"name": "Shock waves in 3D", "type": "field",
               "view": {"type": "custom", "eye": [-4.5, -7.5, 3.6], "target": [2.4, 0.0, 1.35], "up": [0.0, 0.0, 1.0]},
               "outline": false, "displayers": [
            section("Plane through the team", "Mach number", mach_scale), team
        ], "annotations": [{"text": format!("Mach {mach}: the shock waves around Santa, his sleigh and Rudolph")}]}),
        json!({"name": "Rudolph's nose", "type": "field",
               "view": {"type": "custom", "eye": [c[0] - 1.6, -1.3, c[2] + 0.7], "target": [c[0] + 0.45, 0.0, c[2] - 0.1], "up": [0.0, 0.0, 1.0]},
               "outline": false, "displayers": [
            {"name": "Rudolph", "shape": {"type": "surfaces", "names": ["Rudolph/Body", "Rudolph/Nose"]},
             "color": {"type": "field", "field": {"name": "Temperature in C"}, "scale": celsius}}
        ], "annotations": [{"text": note}]}),
    ];
    for sc in scenes {
        ok(execute(s, "scene.add", json!({"scene": sc})));
    }
}

/// Render the scenes with the model in Blender (Render in Blender), each picture into `out`.
fn in_blender(s: &Session, quality: fluidcraft_post::blender::Quality, out: &Path) {
    use fluidcraft_api::blender::{export, find_blender, render, Request, Steps};
    let Some(blender) = find_blender() else {
        println!("no Blender found (set FLUIDCRAFT_BLENDER): the scenes are not rendered in Blender");
        return;
    };
    for name in ["Shock waves in 3D", "Temperature", "Mach number", "Schlieren"] {
        let t = std::time::Instant::now();
        let r = Request { scene: name.into(), steps: Steps::Last, quality, ..Request::default() };
        let w = export(s, &r, &mut |_, _| {}).unwrap_or_else(|e| panic!("{name}: {e}"));
        let done = render(&blender, &w.dir, &std::sync::atomic::AtomicBool::new(false), &mut |_| {}).unwrap_or_else(|e| panic!("{name}: {e}"));
        let file = out.join(format!("blender_{}.png", name.to_lowercase().replace(['\'', ' '], "_")));
        if let Some(p) = done.picture {
            std::fs::copy(&p, &file).unwrap();
        }
        println!("Blender: {} ({:.0} s; blend file {})", file.display(), t.elapsed().as_secs_f64(), done.blend.display());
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
    for sc in &mut case.scenes.0 {
        if let fluidcraft::case::SceneKind::Field(f) = &mut sc.kind {
            for d in &mut f.displayers {
                if let fluidcraft_case::scene::Shape::Model { path, .. } = &mut d.shape {
                    if let Ok(rel) = path.strip_prefix(dir) {
                        *path = rel.to_path_buf();
                    }
                }
            }
        }
    }
    case.save(path).unwrap();
}

/// Run the case here for `steps` iterations and draw its scenes into `out`.
fn run_here(s: &mut Session, steps: usize, out: &Path) {
    ok(execute(s, "object.set", json!({"kind": "stop", "name": "Iterations", "object": {"type": "steps", "steps": steps}})));
    let t = std::time::Instant::now();
    ok(execute(s, "run.start", json!({})));
    // run.status waits at most 300 s at a time: ask again until the run has ended
    let st = loop {
        let st = ok(execute(s, "run.status", json!({"wait_s": 300, "until_end": true})));
        if !matches!(st["state"].as_str(), Some("starting" | "initialising" | "running")) {
            break st;
        }
    };
    println!("run: {} after {} iterations, {} ({:.0} s)", st["state"], st["step"], st["summary"], t.elapsed().as_secs_f64());
    for (part, field) in [("Nose tip", "Temperature in C"), ("Nose tip", "Mach number")] {
        let v = ok(execute(s, "part.probe", json!({"part": part, "field": field})));
        println!("{part}: {field} {}", v["value"]);
    }
    let line = ok(execute(s, "part.probe", json!({"part": "Line into the nose", "field": "Temperature in C"})));
    println!("line into the nose: {} to {} °C", line["min"], line["max"]);
    for name in ["Mach number", "Temperature", "Schlieren", "Rudolph's nose", "Shock waves in 3D"] {
        let pic = execute(s, "scene.render", json!({"scene": name, "width": 1600, "height": 900})).unwrap();
        let file = out.join(format!("{}.png", name.to_lowercase().replace(['\'', ' '], "_")));
        std::fs::write(&file, &pic.images[0].bytes).unwrap();
        println!("picture: {}", file.display());
    }
}

/// The detailed model for show, in the case's frame, as a Wavefront OBJ with its materials in an
/// MTL file beside it; the number of triangles.
fn write_model(path: &Path) -> usize {
    use std::collections::{HashMap, HashSet};
    let paints = detail::materials();
    let mut positions: Vec<V3> = vec![];
    let mut faces: Vec<Vec<[usize; 3]>> = vec![vec![]; paints.len()];
    for pc in detail::pieces() {
        let Some((lo, hi)) = detail::piece_box(&pc) else { continue };
        // the case's frame is the team's mirrored in x
        let f = |p: V3| (pc.sdf)(flip(p));
        let tris = triangulate(&f, [-hi[0], lo[1], lo[2]], [-lo[0], hi[1], hi[2]], pc.h);
        // marching tetrahedra cut grid edges close to their ends, which leaves slivers: gather the
        // corners within a cluster cell into one, put it back on the surface, and drop the
        // triangles that fold away
        let cell = 0.8 * pc.h;
        let mut clusters: HashMap<[i64; 3], (usize, V3, usize)> = HashMap::new();
        let keyed: Vec<[[i64; 3]; 3]> = tris
            .iter()
            .map(|t| {
                t.map(|v| {
                    let key = v.map(|x| (x / cell).floor() as i64);
                    let n = clusters.len();
                    let c = clusters.entry(key).or_insert((n, [0.0; 3], 0));
                    (0..3).for_each(|k| c.1[k] += v[k]);
                    c.2 += 1;
                    key
                })
            })
            .collect();
        let e = 0.25 * pc.h;
        let grad = |v: V3| -> V3 {
            [0, 1, 2].map(|k| {
                let (mut a, mut b) = (v, v);
                a[k] += e;
                b[k] -= e;
                (f(a) - f(b)) / (2.0 * e)
            })
        };
        let base = positions.len();
        positions.resize(base + clusters.len(), [0.0; 3]);
        for (i, sum, n) in clusters.values() {
            let mut v = sum.map(|x| x / *n as f64);
            for _ in 0..2 {
                let g = grad(v);
                let d = f(v) / (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).max(1e-30);
                v = [0, 1, 2].map(|k| v[k] - d * g[k]);
            }
            positions[base + i] = v;
        }
        let (mut seen, m) = (HashSet::new(), detail::material_index(pc.material));
        for t in keyed {
            let k = t.map(|key| base + clusters[&key].0);
            let mut s = k;
            s.sort();
            if s[0] != s[1] && s[1] != s[2] && seen.insert(s) {
                faces[m].push(k);
            }
        }
    }
    let mtl = path.with_extension("mtl");
    let mut w = std::io::BufWriter::new(std::fs::File::create(&mtl).unwrap());
    writeln!(w, "# Santa, his sleigh and Rudolph: FluidCraft santa_case example (AGPL-3.0-or-later)").unwrap();
    for p in &paints {
        let [r, g, b] = p.color;
        writeln!(w, "newmtl {}\nKd {r:.3} {g:.3} {b:.3}\nPr {:.2}\nPm {:.2}", p.name, p.roughness, p.metallic).unwrap();
        if p.glow.iter().any(|x| *x > 0.0) {
            writeln!(w, "Ke {:.3} {:.3} {:.3}", p.glow[0], p.glow[1], p.glow[2]).unwrap();
        }
        // the plain-OBJ shininess, for readers without Pr
        writeln!(w, "Ns {:.0}\n", 1000.0 * (1.0 - p.roughness).powi(2)).unwrap();
    }
    // no normals: readers smooth the shading from the faces (FluidCraft and Blender do)
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    writeln!(w, "# Santa, his sleigh and Rudolph for show, in the frame of the santa_case example (m, x along the air, z up)").unwrap();
    writeln!(w, "# made of simple shapes by the FluidCraft santa_case example; AGPL-3.0-or-later").unwrap();
    writeln!(w, "mtllib {}", mtl.file_name().unwrap().to_string_lossy()).unwrap();
    for p in &positions {
        writeln!(w, "v {:.4} {:.4} {:.4}", p[0], p[1], p[2]).unwrap();
    }
    let mut count = 0;
    for (m, list) in faces.iter().enumerate().filter(|(_, l)| !l.is_empty()) {
        writeln!(w, "usemtl {}", paints[m].name).unwrap();
        for t in list {
            writeln!(w, "f {} {} {}", t[0] + 1, t[1] + 1, t[2] + 1).unwrap();
        }
        count += list.len();
    }
    count
}

/// An ASCII STL with one named solid per surface, which FluidCraft reads as the part's surfaces.
fn write_ascii_stl(path: &Path, solids: &[(&str, &Vec<[V3; 3]>)]) {
    use fluidcraft_mesh::geom::{cross, norm, sub};
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    for (name, tris) in solids {
        writeln!(w, "solid {name}").unwrap();
        for t in tris.iter() {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let l = norm(n).max(1e-300);
            writeln!(w, "facet normal {:.3} {:.3} {:.3}\nouter loop", n[0] / l, n[1] / l, n[2] / l).unwrap();
            for v in t {
                writeln!(w, "vertex {:.4} {:.4} {:.4}", v[0], v[1], v[2]).unwrap();
            }
            writeln!(w, "endloop\nendfacet").unwrap();
        }
        writeln!(w, "endsolid {name}").unwrap();
    }
}

fn write_binary_stl(path: &Path, name: &str, tris: &[[V3; 3]]) {
    use fluidcraft_mesh::geom::{cross, norm, sub};
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    let mut header = [b' '; 80];
    let title = format!("FluidCraft santa_case example: {name}");
    header[..title.len()].copy_from_slice(title.as_bytes());
    w.write_all(&header).unwrap();
    w.write_all(&(tris.len() as u32).to_le_bytes()).unwrap();
    for t in tris {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let l = norm(n).max(1e-300);
        for v in [[n[0] / l, n[1] / l, n[2] / l], t[0], t[1], t[2]] {
            for x in v {
                w.write_all(&(x as f32).to_le_bytes()).unwrap();
            }
        }
        w.write_all(&[0, 0]).unwrap();
    }
}
