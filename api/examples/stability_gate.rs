// SPDX-License-Identifier: AGPL-3.0-or-later
//! The stability gate: typical shapes and meshes, run long enough to show a slow break-down, before
//! every release.
//!
//! ```sh
//! cargo run --release -p fluidcraft-api --example stability_gate -- --tier quick
//! cargo run --release -p fluidcraft-api --example stability_gate -- --tier standard --out /tmp/gate
//! cargo run --release -p fluidcraft-api --example stability_gate -- --list
//! cargo run --release -p fluidcraft-api --example stability_gate -- --only car-layers-coarse --steps 400
//! ```
//!
//! Each case builds its geometry in code (no data files), meshes it with the automated mesher and
//! runs the finite-volume solver through the same commands Studio and the agents use. It FAILS when
//! the run stops with an error, when a force or the largest speed is not a number, when the largest
//! speed or the drag leaves the case's band, or when the drag is still growing at the end. A case
//! listed with a `known` text is expected to fail: it prints KNOWN and does not fail the gate; when
//! it passes it prints FIXED and asks you to remove the text. Steps: never fewer than 150 (a
//! break-down of 0.14.0 showed first at step 55 to 90, and 50 to 60 steps looked fine).
//! See docs/stability-gate.md.

use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::time::Instant;

type V3 = [f64; 3];
type Tris = Vec<[V3; 3]>;

// ---------------------------------------------------------------- shapes

fn quad(t: &mut Tris, a: V3, b: V3, c: V3, d: V3) {
    t.push([a, b, c]);
    t.push([a, c, d]);
}

/// A box with its corner at `lo` and edges `e` (outward normals).
fn cuboid(lo: V3, e: V3) -> Tris {
    let p = |i: usize, j: usize, k: usize| [lo[0] + e[0] * i as f64, lo[1] + e[1] * j as f64, lo[2] + e[2] * k as f64];
    let mut t = Vec::new();
    quad(&mut t, p(0, 0, 0), p(0, 1, 0), p(1, 1, 0), p(1, 0, 0)); // -z
    quad(&mut t, p(0, 0, 1), p(1, 0, 1), p(1, 1, 1), p(0, 1, 1)); // +z
    quad(&mut t, p(0, 0, 0), p(1, 0, 0), p(1, 0, 1), p(0, 0, 1)); // -y
    quad(&mut t, p(0, 1, 0), p(0, 1, 1), p(1, 1, 1), p(1, 1, 0)); // +y
    quad(&mut t, p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)); // -x
    quad(&mut t, p(1, 0, 0), p(1, 1, 0), p(1, 1, 1), p(1, 0, 1)); // +x
    t
}

/// A capped cylinder along y, diameter `d`, length `len`, centred on the origin.
fn cylinder_y(d: f64, len: f64, n: usize) -> Tris {
    let r = d / 2.0;
    let mut t = Vec::new();
    for i in 0..n {
        let (a0, a1) = (std::f64::consts::TAU * i as f64 / n as f64, std::f64::consts::TAU * (i + 1) as f64 / n as f64);
        let (p0, p1) = ([r * a0.cos(), 0.0, r * a0.sin()], [r * a1.cos(), 0.0, r * a1.sin()]);
        let (y0, y1) = (-len / 2.0, len / 2.0);
        quad(&mut t, [p0[0], y0, p0[2]], [p1[0], y0, p1[2]], [p1[0], y1, p1[2]], [p0[0], y1, p0[2]]);
        t.push([[0.0, y1, 0.0], [p0[0], y1, p0[2]], [p1[0], y1, p1[2]]]);
        t.push([[0.0, y0, 0.0], [p1[0], y0, p1[2]], [p0[0], y0, p0[2]]]);
    }
    t
}

/// A NACA 0012 wing section, chord 1 along x, span `span` along y, sharp trailing edge, at angle of
/// attack `aoa` degrees (nose at the origin). `cut` is where the section ends: 1.0 gives the sharp
/// trailing edge, less a blunt, flat one.
fn wing(span: f64, aoa: f64, cut: f64) -> Tris {
    let n = 60;
    let thick = |x: f64| 5.0 * 0.12 * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3) - 0.1036 * x.powi(4));
    // closed outline: upper surface from the trailing edge to the nose, then the lower surface back
    let mut pts: Vec<[f64; 2]> = Vec::new();
    for i in 0..=n {
        let x = cut * (1.0 - (std::f64::consts::FRAC_PI_2 * i as f64 / n as f64).sin());
        pts.push([x, thick(x)]);
    }
    for i in 1..=n {
        let x = cut * (1.0 - (std::f64::consts::FRAC_PI_2 * (n - i) as f64 / n as f64).sin());
        pts.push([x, -thick(x)]);
    }
    let a = aoa.to_radians();
    let rot = |p: [f64; 2]| [p[0] * a.cos() + p[1] * a.sin(), -p[0] * a.sin() + p[1] * a.cos()];
    let m = pts.len();
    let mut t = Vec::new();
    let (y0, y1) = (-span / 2.0, span / 2.0);
    for i in 0..m {
        let (p, q) = (rot(pts[i]), rot(pts[(i + 1) % m]));
        if (p[0] - q[0]).abs() + (p[1] - q[1]).abs() < 1e-12 {
            continue;
        }
        quad(&mut t, [p[0], y0, p[1]], [q[0], y0, q[1]], [q[0], y1, q[1]], [p[0], y1, p[1]]);
    }
    // end caps: fans from the mid-chord point
    let c = rot([0.5, 0.0]);
    for i in 0..m {
        let (p, q) = (rot(pts[i]), rot(pts[(i + 1) % m]));
        if (p[0] - q[0]).abs() + (p[1] - q[1]).abs() < 1e-12 {
            continue;
        }
        t.push([[c[0], y1, c[1]], [p[0], y1, p[1]], [q[0], y1, q[1]]]);
        t.push([[c[0], y0, c[1]], [q[0], y0, q[1]], [p[0], y0, p[1]]]);
    }
    t
}

/// A car-like body, 4.4 m long, 1.8 m wide, 1.45 m high, bottom at z = 0.2 (its wheels would reach
/// the road): a rounded cross-section lofted along x, a low nose, a cabin hump and a fast tail.
fn car(length: f64) -> Tris {
    let (nu, nv) = (120usize, 72usize);
    let n_exp = 3.0; // squareness of the cross-section
    let point = |u: f64, v: f64| -> V3 {
        let r = (1.0 - (2.0 * u - 1.0).abs().powi(6)).max(0.0).powf(0.3);
        let top = 0.55 + 0.9 * smooth((u - 0.12) / 0.35) - 0.45 * smooth((u - 0.62) / 0.38);
        let (zb, zt) = (0.2 + 0.12 * (1.0 - r), 0.2 + top * r.max(0.02));
        let (zc, hz) = ((zb + zt) / 2.0, (zt - zb) / 2.0);
        let (c, s) = (v.cos(), v.sin());
        let y = 0.9 * r * c.signum() * c.abs().powf(2.0 / n_exp);
        let z = zc + hz * s.signum() * s.abs().powf(2.0 / n_exp);
        [u * length, y, z]
    };
    let mut t = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let (u0, u1) = (i as f64 / nu as f64, (i + 1) as f64 / nu as f64);
            let (v0, v1) = (std::f64::consts::TAU * j as f64 / nv as f64, std::f64::consts::TAU * (j + 1) as f64 / nv as f64);
            let (a, b, c, d) = (point(u0, v0), point(u1, v0), point(u1, v1), point(u0, v1));
            let area = |p: V3, q: V3, r: V3| {
                let (e1, e2) = ([q[0] - p[0], q[1] - p[1], q[2] - p[2]], [r[0] - p[0], r[1] - p[1], r[2] - p[2]]);
                let n = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
                (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
            };
            if area(a, b, c) > 1e-12 {
                t.push([a, b, c]);
            }
            if area(a, c, d) > 1e-12 {
                t.push([a, c, d]);
            }
        }
    }
    t
}

fn smooth(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

// ---------------------------------------------------------------- the cases

#[derive(Clone, Copy, PartialEq, Debug)]
enum Tier {
    Quick,
    Standard,
}

struct Case {
    name: &'static str,
    tier: Tier,
    /// the shape: sphere, cube, plate, cylinder, wing, car
    shape: &'static str,
    speed: f64,
    turbulence: &'static str,
    /// prism layers (0 = none)
    layers: u32,
    /// moving road under the body (the car)
    road: bool,
    base: f64,
    surface: f64,
    steps: usize,
    /// reference area for the coefficient (m²)
    area: f64,
    /// the band the drag coefficient must stay in after step 40
    cd: (f64, f64),
    /// text: this case is expected to fail, and why
    known: Option<&'static str>,
}

fn cases() -> Vec<Case> {
    let c = |name, tier, shape, speed, turbulence, layers, road, base, surface, steps, area, cd, known| Case {
        name,
        tier,
        shape,
        speed,
        turbulence,
        layers,
        road,
        base,
        surface,
        steps,
        area,
        cd,
        known,
    };
    use Tier::*;
    vec![
        // quick: coarse meshes, 200 steps, a few minutes each on 4 cores
        c("sphere-layers", Quick, "sphere", 17.1, "k_omega_sst", 5, false, 0.5, 0.1, 200, 0.785, (-0.3, 1.5), None),
        c("sphere-nolayers", Quick, "sphere", 17.1, "k_omega_sst", 0, false, 0.5, 0.1, 200, 0.785, (-0.3, 1.5), None),
        c("sphere-laminar-re100", Quick, "sphere", 1.5e-3, "laminar", 3, false, 0.5, 0.1, 200, 0.785, (0.0, 3.0), None),
        c("cube-layers", Quick, "cube", 20.0, "k_omega_sst", 5, false, 0.5, 0.1, 200, 1.0, (0.2, 3.0), None),
        c("plate-normal", Quick, "plate", 20.0, "k_omega_sst", 0, false, 0.5, 0.04, 200, 1.0, (0.2, 3.5), None),
        c("cylinder-layers", Quick, "cylinder", 20.0, "k_omega_sst", 5, false, 0.5, 0.1, 200, 2.0, (0.0, 2.5), None),
        c("wing-layers", Quick, "wing", 40.0, "k_omega_sst", 5, false, 0.5, 0.04, 200, 2.0, (-0.2, 1.0), None),
        c("wing-blunt-layers", Quick, "wing-blunt", 40.0, "k_omega_sst", 5, false, 0.5, 0.04, 200, 2.0, (-0.2, 1.5), None),
        c("car-layers-coarse", Quick, "car", 30.0, "k_omega_sst", 5, true, 0.8, 0.125, 200, 2.0, (0.0, 1.5), None),
        c("car-nolayers-coarse", Quick, "car", 30.0, "k_omega_sst", 0, true, 0.8, 0.125, 200, 2.0, (0.0, 1.5), None),
        // standard: the mesh sizes people actually run (a few 100 000 cells), 300 steps
        c("car-layers-medium", Standard, "car", 30.0, "k_omega_sst", 5, true, 0.5, 0.0625, 300, 2.0, (0.0, 1.5), None),
        c("car-layers-fine", Standard, "car", 30.0, "k_omega_sst", 5, true, 0.45, 0.03, 300, 2.0, (0.0, 1.5), None),
        c("wing-blunt-layers-medium", Standard, "wing-blunt", 40.0, "k_omega_sst", 5, false, 0.3, 0.025, 300, 2.0, (-0.2, 1.5), None),
        c("sphere-layers-medium", Standard, "sphere", 17.1, "k_omega_sst", 8, false, 0.25, 0.04, 300, 0.785, (-0.3, 1.5), None),
        c("wing-layers-medium", Standard, "wing", 40.0, "k_omega_sst", 5, false, 0.3, 0.025, 300, 2.0, (-0.2, 1.0), Some("found by the gate 2026-12-31: diverges at step 30 on 325 000 to 357 000 cells with 5 or 8 layers, also with PR 115; the 113 000-cell wing-layers passes")),
    ]
}

// ---------------------------------------------------------------- running

fn ok(s: &mut Session, id: &str, p: Value) -> Result<Value, String> {
    execute(s, id, p).map(|o| o.json).map_err(|e| format!("{id}: {e:?}"))
}

struct Outcome {
    verdict: &'static str, // PASS, FAIL, KNOWN, FIXED
    text: String,
    cells: usize,
    seconds: f64,
    steps: usize,
    cd_last: f64,
    cd_min: f64,
    cd_max: f64,
}

fn run_case(c: &Case, out_dir: &Path, steps_override: Option<usize>) -> Result<Outcome, String> {
    let dir = out_dir.join(c.name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
    let stl = dir.join("body.stl");
    let tris = match c.shape {
        f if f.starts_with("file:") => fluidcraft::stl::read_stl(Path::new(&f[5..])).map_err(|e| format!("{}: {e}", &f[5..]))?,
        "sphere" => fluidcraft::stl::icosphere([0.0; 3], 0.5, 4),
        "cube" => cuboid([-0.5, -0.5, -0.5], [1.0, 1.0, 1.0]),
        "plate" => cuboid([-0.025, -0.5, -0.5], [0.05, 1.0, 1.0]),
        "cylinder" => cylinder_y(1.0, 2.0, 96),
        "wing" => wing(2.0, 4.0, 1.0),
        "wing-blunt" => wing(2.0, 4.0, 0.8),
        "car" => car(4.4),
        other => return Err(format!("unknown shape {other}")),
    };
    fluidcraft::stl::write_stl(&stl, &tris).map_err(|e| e.to_string())?;
    let steps = steps_override.unwrap_or(c.steps).max(150);
    let mut s = Session::default();
    ok(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}))?;
    ok(&mut s, "case.set", json!({"speed": c.speed, "out": dir.join("out")}))?;
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": c.turbulence}}))?;
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": c.turbulence}))?;
    let (zmin, zmax) = if c.road { (0.15, 4.5) } else { (3.5, 3.5) };
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"x_min": 5.0, "x_max": 12.0, "y_min": 3.5, "y_max": 3.5, "z_min": zmin, "z_max": zmax, "unit": "m"}}))?;
    if c.road {
        ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}))?;
        let floor = "Tunnel sides \u{2212}Z";
        ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": false}}))?;
        ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "slides", "velocity": [c.speed, 0.0, 0.0]}}))?;
    }
    let mesh = s.case.solver.mesh.clone();
    let mut controls = json!({"surface_size": {"metres": c.surface}, "wake_size": {"metres": 2.0 * c.surface}, "no_prism_layers": c.layers == 0});
    // GATE_MESHER=trimmed|tet|polyhedral|advancing_layers runs the case on another mesher than the default
    if let Ok(m) = std::env::var("GATE_MESHER") {
        controls["mesher"] = json!(m);
    }
    ok(
        &mut s,
        "object.set",
        json!({"kind": "mesh", "name": mesh, "object": {"type": "polyhedral", "source": "automated", "base_size": c.base, "prism_layers": c.layers, "controls": controls}}),
    )?;
    ok(&mut s, "report.add", json!({"report": {"name": "Drag", "type": "force", "direction": [1, 0, 0], "surfaces": ["Part/*"]}}))?;
    ok(&mut s, "report.add", json!({"report": {"name": "Cells", "type": "system", "quantity": "cell_count"}}))?;
    ok(&mut s, "stopping.add", json!({"criterion": {"name": "Iterations", "type": "steps", "steps": steps}}))?;
    let check = ok(&mut s, "case.check", json!({}))?;
    if check["can_run"] != json!(true) {
        return Err(format!("case.check: {}", check["summary"]));
    }
    // GATE_THIN=1 switches the thin-layer pressure gradient on (it is off by default)
    if std::env::var("GATE_THIN").is_ok_and(|v| v == "1") {
        ok(&mut s, "value.set", json!({"node": "solvers/solver", "field": "thin_layer_gradient", "value": 1}))?;
    }
    let t = Instant::now();
    ok(&mut s, "run.start", json!({}))?;
    let st = loop {
        let st = ok(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}))?;
        eprintln!("    ... {} step {} ({:.0} s)", st["state"], st["step"], t.elapsed().as_secs_f64());
        if !matches!(st["state"].as_str(), Some("starting" | "initialising" | "running")) {
            break st;
        }
    };
    let seconds = t.elapsed().as_secs_f64();
    let state = st["state"].as_str().unwrap_or("?").to_string();
    // what the run says about itself: its summary, or the whole status when it has none
    let summary = match (st["error"].as_str(), st["summary"].as_str()) {
        (Some(e), _) if !e.is_empty() => e.to_string(),
        (_, Some(t)) if !t.is_empty() => t.to_string(),
        _ => st.to_string().chars().take(400).collect(),
    };
    let finished = state == "finished";
    let h = ok(&mut s, "report.history", json!({"max_points": 5000}))?;
    let cols: Vec<String> = h["columns"].as_array().map(|a| a.iter().map(|v| v.as_str().unwrap_or("").to_string()).collect()).unwrap_or_default();
    let col = |prefix: &str| cols.iter().position(|n| n.starts_with(prefix));
    let (ci_step, ci_drag, ci_cells) = (col("step"), col("Drag"), col("Cells"));
    let rows: Vec<Vec<f64>> = h["rows"].as_array().map(|a| a.iter().map(|r| r.as_array().unwrap().iter().map(|v| v.as_f64().unwrap_or(f64::NAN)).collect()).collect()).unwrap_or_default();
    let q = 0.5 * 1.2 * c.speed * c.speed * c.area;
    let cd: Vec<(f64, f64)> = rows.iter().map(|r| (ci_step.map(|i| r[i]).unwrap_or(0.0), ci_drag.map(|i| r[i]).unwrap_or(f64::NAN) / q)).collect();
    let cells = ci_cells.and_then(|i| rows.last().map(|r| r[i])).unwrap_or(0.0) as usize;
    let reached = cd.last().map(|x| x.0 as usize).unwrap_or(0);

    // the verdict
    let mut problems: Vec<String> = Vec::new();
    if !finished {
        problems.push(format!("the run ended {state}: {summary}"));
    }
    // a steady run may stop early when it has converged (state finished); one that stops otherwise has failed
    if !finished && reached + 1 < steps {
        problems.push(format!("only {reached} of {steps} steps were taken"));
    }
    if let Some(i) = cd.iter().position(|x| !x.1.is_finite()) {
        problems.push(format!("the drag is not a number at step {}", cd[i].0));
    }
    let late: Vec<&(f64, f64)> = cd.iter().filter(|x| x.0 >= 40.0 && x.1.is_finite()).collect();
    for x in &late {
        if x.1 < c.cd.0 || x.1 > c.cd.1 {
            problems.push(format!("the drag coefficient is {:.3} at step {} (band {} to {})", x.1, x.0, c.cd.0, c.cd.1));
            break;
        }
    }
    // still growing at the end: the mean of the last fifth against the fifth before
    if late.len() >= 50 {
        let n = late.len() / 5;
        let mean = |v: &[&(f64, f64)]| v.iter().map(|x| x.1).sum::<f64>() / v.len() as f64;
        let (a, b) = (mean(&late[late.len() - 2 * n..late.len() - n]), mean(&late[late.len() - n..]));
        let scale = (c.cd.1 - c.cd.0).abs().max(0.2);
        if (b - a).abs() > 0.25 * scale {
            problems.push(format!("the drag is still moving at the end: {a:.3} then {b:.3}"));
        }
    }
    let (cd_min, cd_max) = if late.is_empty() { (f64::NAN, f64::NAN) } else { late.iter().fold((f64::MAX, f64::MIN), |(lo, hi), x| (lo.min(x.1), hi.max(x.1))) };
    let cd_last = cd.last().map(|x| x.1).unwrap_or(f64::NAN);
    let failed = !problems.is_empty();
    let (verdict, text) = match (failed, c.known) {
        (false, None) => ("PASS", String::new()),
        (false, Some(k)) => ("FIXED", format!("expected to fail ({k}) but passed: remove its `known` text")),
        (true, None) => ("FAIL", problems.join("; ")),
        (true, Some(k)) => ("KNOWN", format!("{k} | {}", problems.join("; "))),
    };
    let _ = std::fs::write(dir.join("cd.csv"), cd.iter().map(|x| format!("{},{}\n", x.0, x.1)).collect::<String>());
    Ok(Outcome { verdict, text, cells, seconds, steps: reached, cd_last, cd_min, cd_max })
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let flag = |n: &str| a.iter().position(|x| x == n).and_then(|i| a.get(i + 1)).cloned();
    if a.iter().any(|x| x == "--list") {
        for c in cases() {
            println!("{:<26} {:?} {} layers {} base {} surface {} steps {}{}", c.name, c.tier, c.shape, c.layers, c.base, c.surface, c.steps, c.known.map(|k| format!("  KNOWN: {k}")).unwrap_or_default());
        }
        return;
    }
    let tier = match flag("--tier").as_deref() {
        Some("standard") => Tier::Standard,
        _ => Tier::Quick,
    };
    let only = flag("--only");
    let mut extra: Vec<Case> = Vec::new();
    // an STL of your own (a DrivAer, a customer's car): --stl file.stl [--name n] [--road] [--speed 30] [--area 2.2]
    // [--base 0.5] [--surface 0.0625] [--layers 5] [--known "why it fails"]
    if let Some(f) = flag("--stl") {
        let leak = |t: String| -> &'static str { Box::leak(t.into_boxed_str()) };
        let num = |n: &str, d: f64| flag(n).and_then(|v| v.parse().ok()).unwrap_or(d);
        extra.push(Case {
            name: leak(flag("--name").unwrap_or_else(|| "own-stl".into())),
            tier: Tier::Standard,
            shape: leak(format!("file:{f}")),
            speed: num("--speed", 30.0),
            turbulence: "k_omega_sst",
            layers: num("--layers", 5.0) as u32,
            road: a.iter().any(|x| x == "--road"),
            base: num("--base", 0.5),
            surface: num("--surface", 0.0625),
            steps: num("--steps", 300.0) as usize,
            area: num("--area", 2.0),
            cd: (0.0, 1.5),
            known: flag("--known").map(leak),
        });
    }
    let steps = flag("--steps").and_then(|v| v.parse().ok());
    let out: PathBuf = flag("--out").map(PathBuf::from).unwrap_or_else(|| std::env::temp_dir().join("fluidcraft-stability-gate"));
    std::fs::create_dir_all(&out).unwrap();
    let chosen: Vec<Case> = if !extra.is_empty() { extra } else { cases() }.into_iter().filter(|c| match &only { Some(o) => o == c.name, None => tier == Tier::Standard || c.tier == Tier::Quick || c.shape.starts_with("file:") }).collect();
    println!("stability gate: {} cases, results in {}\n", chosen.len(), out.display());
    let mut rows = Vec::new();
    let mut failed = 0;
    for c in &chosen {
        eprintln!("== {} ({} steps)", c.name, steps.unwrap_or(c.steps).max(150));
        let o = run_case(c, &out, steps).unwrap_or_else(|e| Outcome { verdict: "FAIL", text: e, cells: 0, seconds: 0.0, steps: 0, cd_last: f64::NAN, cd_min: f64::NAN, cd_max: f64::NAN });
        println!("{:<5} {:<24} {:>8} cells {:>4} steps  Cd {:.3} ({:.3}..{:.3})  {:.0} s  {}", o.verdict, c.name, o.cells, o.steps, o.cd_last, o.cd_min, o.cd_max, o.seconds, o.text);
        if o.verdict == "FAIL" {
            failed += 1;
        }
        rows.push((c.name, o));
    }
    let mut md = String::from("# Stability gate\n\n| Verdict | Case | Cells | Steps | Cd last | Cd min..max | Time (s) | Note |\n|---|---|---|---|---|---|---|---|\n");
    for (n, o) in &rows {
        md.push_str(&format!("| {} | {} | {} | {} | {:.3} | {:.3}..{:.3} | {:.0} | {} |\n", o.verdict, n, o.cells, o.steps, o.cd_last, o.cd_min, o.cd_max, o.seconds, o.text.replace('|', "/")));
    }
    std::fs::write(out.join("gate.md"), &md).unwrap();
    println!("\n{} of {} cases failed (KNOWN cases do not count). Report: {}", failed, rows.len(), out.join("gate.md").display());
    std::process::exit(if failed > 0 { 1 } else { 0 });
}
