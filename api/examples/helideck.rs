// SPDX-License-Identifier: AGPL-3.0-or-later
//! Helideck study: wind over an offshore platform with a hot gas-turbine exhaust upwind of the
//! helideck. Is the air over the deck more than 2 K warmer than the ambient air (the helideck
//! limit of CAP 437 and NORSOK C-004)?
//!
//! The whole case is set up through the command layer, as a user or an agent would:
//! `cargo run --release -p fluidcraft-api --example helideck -- [iterations] [wind m/s]`
//! (environment: BASE = base cell size in m, OUT = output folder).
//!
//! The platform is generated here as one closed surface in three named faces: `Platform`
//! (topsides, legs, stack walls), `Helideck` (the deck's top) and `Exhaust` (the stack's
//! outlet), so the outlet gets its own boundary condition.
//!
//! The exhaust is an *equivalent source*: the solver is Boussinesq (constant density), so the
//! hot, light exhaust is replaced by an outflow at ambient density with the same heat flux
//! (hence the same buoyancy flux, g β Q / (ρ c_p) with β = 1/T_ambient) and the same momentum
//! flux. Downwind, where the plume is diluted to a few kelvin — the 2 K limit — this is the
//! real plume; within a few stack diameters it is not (buoyancy there is linear in T instead
//! of 1 − T_a/T).
use fluidcraft_api::{execute, Session};
use fluidcraft_case::solver::Solver;
use serde_json::json;
use std::io::Write;

/// Air at 15 °C.
const T_AMBIENT: f64 = 288.15;

/// The platform as boxes on a 1 m grid ([x0, y0, z0], [x1, y1, z1]).
struct Platform {
    boxes: Vec<([i32; 3], [i32; 3])>,
    /// Stack outlet: footprint and height of its top.
    stack: ([i32; 2], [i32; 2], i32),
    /// Helideck: footprint and height of its top.
    deck: ([i32; 2], [i32; 2], i32),
}

fn platform() -> Platform {
    // topsides 60 × 40 × 20 m on four legs, 20 m air gap; wind along +x
    let mut boxes = vec![([0, 0, 20], [60, 40, 40])];
    for (x, y) in [(4, 4), (52, 4), (4, 32), (52, 32)] {
        boxes.push(([x, y, 0], [x + 4, y + 4, 20]));
    }
    // gas-turbine exhaust stack, 4 × 4 m, 12 m above the roof, near the upwind edge
    boxes.push(([14, 18, 40], [18, 22, 52]));
    // helideck: 22 × 22 m, 1 m thick, cantilevered over the downwind edge, 1 m above the roof
    boxes.push(([56, 9, 41], [78, 31, 42]));
    // its support from the roof
    boxes.push(([56, 9, 40], [60, 31, 41]));
    Platform {
        boxes,
        stack: ([14, 18], [18, 22], 52),
        deck: ([56, 9], [78, 31], 42),
    }
}

/// The platform's surface as named faces: the boundary between filled and empty 1 m cells,
/// so the union of the boxes is closed however they overlap.
fn faces(p: &Platform) -> Vec<(&'static str, Vec<[[f64; 3]; 3]>)> {
    let lo = [0, 1, 2].map(|a| p.boxes.iter().map(|b| b.0[a]).min().unwrap() - 1);
    let hi = [0, 1, 2].map(|a| p.boxes.iter().map(|b| b.1[a]).max().unwrap() + 1);
    let n = [0, 1, 2].map(|a| (hi[a] - lo[a]) as usize);
    let idx = |c: [i32; 3]| ((c[2] - lo[2]) as usize * n[1] + (c[1] - lo[1]) as usize) * n[0] + (c[0] - lo[0]) as usize;
    let mut filled = vec![false; n[0] * n[1] * n[2]];
    for (a, b) in &p.boxes {
        for z in a[2]..b[2] {
            for y in a[1]..b[1] {
                for x in a[0]..b[0] {
                    filled[idx([x, y, z])] = true;
                }
            }
        }
    }
    let full = |c: [i32; 3]| (0..3).all(|a| c[a] >= lo[a] && c[a] < hi[a]) && filled[idx(c)];
    let inside =
        |c: [i32; 2], fp: &([i32; 2], [i32; 2])| c[0] >= fp.0[0] && c[0] < fp.1[0] && c[1] >= fp.0[1] && c[1] < fp.1[1];
    let (mut platform, mut deck, mut exhaust) = (vec![], vec![], vec![]);
    for z in lo[2]..hi[2] {
        for y in lo[1]..hi[1] {
            for x in lo[0]..hi[0] {
                let c = [x, y, z];
                if !full(c) {
                    continue;
                }
                for a in 0..3 {
                    for s in [-1, 1] {
                        let mut d = c;
                        d[a] += s;
                        if full(d) {
                            continue;
                        }
                        // the quad on side s of axis a, wound outwards
                        let (b, e) = ((a + 1) % 3, (a + 2) % 3);
                        let mut q = [[0.0; 3]; 4];
                        for (k, (i, j)) in [(0, 0), (1, 0), (1, 1), (0, 1)].into_iter().enumerate() {
                            let mut v = c.map(|v| v as f64);
                            v[a] += if s > 0 { 1.0 } else { 0.0 };
                            v[b] += i as f64;
                            v[e] += j as f64;
                            q[k] = v;
                        }
                        if s < 0 {
                            q.swap(1, 3);
                        }
                        let tris = [[q[0], q[1], q[2]], [q[0], q[2], q[3]]];
                        let top = a == 2 && s > 0;
                        let group = if top && z + 1 == p.stack.2 && inside([x, y], &(p.stack.0, p.stack.1)) {
                            &mut exhaust
                        } else if top && z + 1 == p.deck.2 && inside([x, y], &(p.deck.0, p.deck.1)) {
                            &mut deck
                        } else {
                            &mut platform
                        };
                        group.extend(tris);
                    }
                }
            }
        }
    }
    vec![("Platform", platform), ("Helideck", deck), ("Exhaust", exhaust)]
}

fn write_stl(path: &std::path::Path, faces: &[(&str, Vec<[[f64; 3]; 3]>)]) {
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    for (name, tris) in faces {
        writeln!(f, "solid {name}").unwrap();
        for t in tris {
            writeln!(f, "facet normal 0 0 0\nouter loop").unwrap();
            for v in t {
                writeln!(f, "vertex {} {} {}", v[0], v[1], v[2]).unwrap();
            }
            writeln!(f, "endloop\nendfacet").unwrap();
        }
        writeln!(f, "endsolid {name}").unwrap();
    }
}

/// The real exhaust and its Boussinesq equivalent (same area, heat flux and momentum flux).
struct Exhaust {
    speed: f64,
    temperature: f64,
}

fn equivalent(real: &Exhaust) -> Exhaust {
    // ρ_e = ρ_a T_a / T_e (ideal gas at one pressure)
    let r = T_AMBIENT / real.temperature;
    // momentum ρ_a V'² = ρ_e V²; heat ρ_a V' ΔT' = ρ_e V ΔT
    let speed = real.speed * r.sqrt();
    let dt = (real.temperature - T_AMBIENT) * r.sqrt();
    Exhaust {
        speed,
        temperature: T_AMBIENT + dt,
    }
}

fn ok<E: std::fmt::Debug>(r: Result<fluidcraft_api::commands::Output, E>) -> serde_json::Value {
    match r {
        Ok(v) => v.json,
        Err(e) => panic!("{e:?}"),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let iters: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(400);
    let wind: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(10.0);
    let dir = std::env::var("OUT")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|_| std::env::temp_dir().join("fluidcraft-helideck"));
    std::fs::create_dir_all(&dir).unwrap();
    let p = platform();
    let stl = dir.join("platform.stl");
    write_stl(&stl, &faces(&p));

    // a 500 °C gas-turbine exhaust at 20 m/s
    let real = Exhaust {
        speed: 20.0,
        temperature: 773.15,
    };
    let eq = equivalent(&real);
    println!(
        "exhaust: real {:.0} m/s at {:.0} K; equivalent {:.1} m/s at {:.0} K",
        real.speed, real.temperature, eq.speed, eq.temperature
    );

    let mut s = Session::default();
    ok(execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})));
    ok(execute(
        &mut s,
        "case.set",
        json!({"speed": wind, "out": dir.join("out")}),
    ));
    ok(execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}),
    ));
    ok(execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": "k_omega_sst", "wall_treatment": "all_y_plus", "gravity": [0.0, 0.0, -9.81]}),
    ));
    // the sea surface is the floor: the legs stand on it
    ok(execute(
        &mut s,
        "region.set",
        json!({"name": "Tunnel", "domain": {"upstream": 1.5, "downstream": 3.0, "sides": 1.2, "above": 1.0, "below": 0.0}}),
    ));
    if std::env::var("UNIFORM").is_err() {
        // the wind over open sea: 10 m/s means 10 m above the sea, slower below and faster above,
        // and the sea surface a wall it blows over
        ok(execute(
            &mut s,
            "boundary.wind",
            json!({"region": "Tunnel", "name": "Inlet", "wind": {"reference_height": 10.0, "roughness_length": 0.0002}}),
        ));
        ok(execute(
            &mut s,
            "boundary.set",
            json!({"region": "Tunnel", "name": "Tunnel sides", "surfaces": ["domain/y-", "domain/y+", "domain/z+"]}),
        ));
        ok(execute(
            &mut s,
            "boundary.add",
            json!({"region": "Tunnel", "boundary": {"name": "Sea surface", "surfaces": ["domain/z-"], "type": "wall", "slip": false}}),
        ));
    }
    ok(execute(
        &mut s,
        "energy.set",
        json!({"physics": "Fluid", "energy": {"initial_temperature": T_AMBIENT, "buoyancy": true}}),
    ));
    ok(execute(
        &mut s,
        "scalar.add",
        json!({"physics": "Fluid", "scalar": {"name": "Exhaust gas", "unit": "kg/kg", "diffusivity": 2e-5, "fraction": true}}),
    ));
    // the outlet of the stack blows the exhaust upwards; the rest of the platform stays a wall
    ok(execute(
        &mut s,
        "boundary.set",
        json!({"region": "Tunnel", "name": "Part surface", "surfaces": ["Part/Platform", "Part/Helideck"]}),
    ));
    ok(execute(
        &mut s,
        "boundary.add",
        json!({"region": "Tunnel", "boundary": {"name": "Exhaust", "surfaces": ["Part/Exhaust"], "type": "inlet", "speed": eq.speed, "direction": [0.0, 0.0, 1.0]}}),
    ));
    ok(execute(
        &mut s,
        "boundary.thermal",
        json!({"region": "Tunnel", "name": "Exhaust", "thermal": {"type": "temperature", "value": eq.temperature}}),
    ));
    ok(execute(
        &mut s,
        "boundary.scalar",
        json!({"region": "Tunnel", "name": "Exhaust", "scalar": "Exhaust gas", "value": 1.0}),
    ));
    if let Ok(b) = std::env::var("BASE").map(|v| v.parse::<f64>().unwrap()) {
        let name = s.case.solver.mesh.clone();
        for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
            if let fluidcraft::case::MeshKind::Polyhedral {
                source: fluidcraft::case::PolySource::Automated { base_size, .. },
            } = &mut m.kind
            {
                *base_size = b;
            }
        }
    }
    let advice = ok(execute(&mut s, "advice.list", json!({})));
    println!("advice: {}", serde_json::to_string_pretty(&advice).unwrap());

    let t = std::time::Instant::now();
    let (plan, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    println!(
        "mesh {:.1} s: {:?}\nbase {:.2} m, surface {:.2} m",
        t.elapsed().as_secs_f64(),
        auto.quality,
        plan.base_size.value,
        plan.surface_size.value
    );
    for w in &auto.warnings {
        println!("  warning: {w}");
    }
    for p in auto.mesh.patches() {
        println!("  patch {} ({} faces)", p.name, p.len);
    }
    let mut case = s.case.clone();
    case.sync_setup();
    let region = case.setup.regions.get(0).unwrap().name.clone();
    let mut solver = fluidcraft_fv::solver::FvSolver::new(&case.setup, &region, auto.mesh).unwrap();
    let t = std::time::Instant::now();
    for i in 0..iters {
        solver.begin_step(1.0).unwrap();
        let info = solver.outer_iter(&[]).unwrap();
        solver.end_step().unwrap();
        if (i + 1) % 25 == 0 || i + 1 == iters {
            let r: Vec<String> = info
                .residuals
                .iter()
                .map(|r| format!("{} {:.1e}", r.field, r.value))
                .collect();
            println!("{:5} {:7.1} s  {}", i + 1, t.elapsed().as_secs_f64(), r.join(", "));
            deck_report(&solver, &p);
        }
    }
    let reference = fluidcraft_api::fields::fv_reference(&case, None);
    let set = fluidcraft_api::fields::Snapshots::new(reference).take(solver.fields(), solver.time(), iters as u64);
    let path = fluidcraft_api::fields::write_vtk(&set, &dir.join("helideck"));
    println!("fields: {path:?}");
    pictures(&mut s, &set, &p, eq.temperature, &dir);
}

/// Pictures of the plume, drawn by FluidCraft's own scenes: the temperature rise on the
/// vertical plane through the stack and over the helideck, and the 2 K isosurface.
fn pictures(
    s: &mut Session,
    set: &fluidcraft_api::fields::FieldSet,
    p: &Platform,
    t_exhaust: f64,
    dir: &std::path::Path,
) {
    ok(execute(
        s,
        "field_function.add",
        json!({"function": {"name": "Temperature rise", "expression": format!("$Temperature - {T_AMBIENT}"), "unit": "K"}}),
    ));
    let y = 0.5 * (p.stack.0[1] + p.stack.1[1]) as f64;
    let rise = |max: f64| json!({"type": "field", "field": {"name": "Temperature rise"}, "scale": {"map": "plasma", "range": {"type": "fixed", "min": 0.0, "max": max}}});
    let platform = json!({"name": "Platform", "shape": {"type": "surfaces", "names": []}, "color": {"type": "solid", "rgb": [0.7, 0.7, 0.72]}});
    let scenes = [
        json!({"name": "Plume, side", "type": "field", "view": {"type": "custom", "eye": [40.0, -180.0, 60.0], "target": [50.0, y, 45.0], "up": [0.0, 0.0, 1.0]}, "outline": false, "displayers": [
            platform,
            {"name": "Plane through the stack", "shape": {"type": "section", "origin": [0.0, y, 0.0], "normal": [0.0, 1.0, 0.0]}, "color": rise(10.0)}
        ]}),
        json!({"name": "Plume, 2 K", "type": "field", "view": {"type": "custom", "eye": [-60.0, -120.0, 120.0], "target": [50.0, 20.0, 40.0], "up": [0.0, 0.0, 1.0]}, "outline": false, "displayers": [
            platform,
            {"name": "+2 K", "opacity": 0.6, "shape": {"type": "isosurface", "field": {"name": "Temperature rise"}, "value": 2.0}, "color": {"type": "solid", "rgb": [0.9, 0.3, 0.1]}}
        ]}),
    ];
    let _ = t_exhaust;
    for sc in scenes {
        let name = sc["name"].as_str().unwrap().to_string();
        ok(execute(s, "scene.add", json!({"scene": sc})));
        let scene = fluidcraft_api::scenes::field_scene(&s.case, &name).unwrap().clone();
        let d = fluidcraft_api::scenes::drawing(
            &scene,
            set,
            &fluidcraft_api::scenes::functions(&s.case),
            &fluidcraft_api::scenes::part_geometry(&s.case),
            &fluidcraft_api::scenes::derived_parts(&s.case),
            &fluidcraft_api::scenes::part_meshes(&s.case),
        );
        let im = fluidcraft_api::scenes::picture(&name, &scene, set, &d, 1600, 900);
        let file = dir.join(format!("{}.png", name.replace([',', ' '], "_").replace("__", "_")));
        std::fs::write(&file, im.to_png()).unwrap();
        println!("picture: {}", file.display());
    }
}

/// The air over the helideck: in the box over the deck up to 10 m above it, the largest
/// temperature rise and exhaust fraction, and the share of that box above +2 K.
fn deck_report(solver: &fluidcraft_fv::solver::FvSolver, p: &Platform) {
    let flow = &solver.flow;
    let cc = flow.m.mesh.cell_centres();
    let vol = flow.m.mesh.cell_volumes();
    let t = flow.scalar_index("T").map(|i| &flow.scalars[i].field.cells);
    let gas = flow.scalar_index("Exhaust gas").map(|i| &flow.scalars[i].field.cells);
    let (Some(t), Some(gas)) = (t, gas) else { return };
    let (lo, hi, z) = (p.deck.0, p.deck.1, p.deck.2 as f64);
    let (mut dt_max, mut gas_max, mut v, mut v_hot) = (f64::MIN, 0.0f64, 0.0, 0.0);
    for c in 0..cc.len() {
        let x = cc[c];
        if x[0] < lo[0] as f64
            || x[0] > hi[0] as f64
            || x[1] < lo[1] as f64
            || x[1] > hi[1] as f64
            || x[2] < z
            || x[2] > z + 10.0
        {
            continue;
        }
        let dt = t[c] - T_AMBIENT;
        dt_max = dt_max.max(dt);
        gas_max = gas_max.max(gas[c]);
        v += vol[c];
        if dt > 2.0 {
            v_hot += vol[c];
        }
    }
    println!(
        "      over the helideck: ΔT max {dt_max:.2} K, exhaust fraction max {gas_max:.4}, {:.1} % of the volume above +2 K",
        100.0 * v_hot / v.max(1e-30)
    );
}
