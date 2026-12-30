//! A car (STL with solids Body and optionally Light) in a 30 m/s tunnel on a moving road, steady
//! k-omega SST, drag with and without a taxi roof light (see examples/taxi-roof/README.md).
//! `taxi_roof <stl> <label> [steps] [base] [surface] [zone] [light x] [light|nolight]`
//! Environment: SAFE=1 (lower under-relaxation, needed with a light), DOWN=<m free length behind
//! the car, 12>, TRANS=<s> (run in time for that many seconds), GAP=<m between the lowest point and the road, 0.15>, GPU=1 (finite-volume solver on the GPU). Results go to ./runs/<label>.
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

fn ok(s: &mut Session, id: &str, p: Value) -> Value {
    execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let stl = a[1].clone();
    let label = a[2].clone();
    let steps: usize = a.get(3).and_then(|v| v.parse().ok()).unwrap_or(600);
    let base: f64 = a.get(4).and_then(|v| v.parse().ok()).unwrap_or(0.4);
    let surf: f64 = a.get(5).and_then(|v| v.parse().ok()).unwrap_or(0.025);
    let zone: f64 = a.get(6).and_then(|v| v.parse().ok()).unwrap_or(0.02);
    let xc: f64 = a.get(7).and_then(|v| v.parse().ok()).unwrap_or(2.45);
    let has_light = a.get(8).map(|v| v == "light").unwrap_or(true);
    let gap: f64 = std::env::var("GAP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.15);
    let down: f64 = std::env::var("DOWN").ok().and_then(|v| v.parse().ok()).unwrap_or(12.0);
    let out = std::path::PathBuf::from(format!("runs/{label}"));
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir_all(&out).unwrap();
    // TRANS=<seconds>: a run in time (URANS) of that many simulated seconds instead of a steady one
    let trans: Option<f64> = std::env::var("TRANS").ok().and_then(|v| v.parse().ok());
    let tmode = if trans.is_some() { "transient" } else { "steady" };
    let mut s = Session::default();
    ok(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
    ok(&mut s, "case.set", json!({"speed": 30.0, "out": out.join("out")}));
    ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": tmode, "turbulence": "k_omega_sst"}}));
    ok(&mut s, "physics.set", json!({"name": "Fluid", "time": tmode, "turbulence": "k_omega_sst"}));
    // 5 m ahead, 12 m behind, 3.5 m to each side, 4.5 m above, 0.15 m of road clearance below
    ok(&mut s, "region.set", json!({"name": "Tunnel", "domain": {"x_min": 5.0, "x_max": down, "y_min": 3.5, "y_max": 3.5, "z_min": gap, "z_max": 4.5, "unit": "m"}}));
    ok(&mut s, "boundary.split", json!({"region": "Tunnel", "name": "Tunnel sides"}));
    let floor = "Tunnel sides \u{2212}Z";
    ok(&mut s, "boundary.set", json!({"region": "Tunnel", "name": floor, "kind": {"type": "wall", "slip": false}}));
    ok(&mut s, "boundary.motion", json!({"region": "Tunnel", "name": floor, "motion": {"type": "slides", "velocity": [30.0, 0.0, 0.0]}}));
    if std::env::var("GPU").is_ok() {
        s.case.solver.numerics.set_device(Some(fluidcraft_case::numerics::RunDevice::Gpu));
    }
    if std::env::var("SAFE").is_ok() {
        let n = &mut s.case.solver.numerics;
        n.momentum_relaxation = Some(0.5);
        n.turbulence_relaxation = Some(0.5);
        n.pressure_relaxation = Some(0.25);
        n.start_iterations = Some(150);
        if std::env::var("FIRST").is_ok() {
            n.momentum_convection = Some(fluidcraft_case::numerics::Order::First);
            n.turbulence_convection = Some(fluidcraft_case::numerics::Order::First);
        }
    }
    let mesh = s.case.solver.mesh.clone();
    let zone_json = json!({"name": "Roof", "shape": {"type": "box", "min": [xc - 0.4, -0.35, 1.25], "max": [xc + 0.4, 0.35, 1.75]}, "size": zone});
    let mut controls = json!({"surface_size": {"metres": surf}, "wake_size": {"metres": 2.0 * surf}});
    if std::env::var("NOLAYERS").is_ok() {
        controls["no_prism_layers"] = json!(true);
    }
    if has_light {
        controls["surfaces"] = json!([{"name": "Light", "surfaces": ["Part/Light"], "size": {"metres": zone}, "prism_layers": "off"}]);
    }
    ok(&mut s, "object.set", json!({"kind": "mesh", "name": mesh, "object": {"type": "polyhedral", "source": "automated", "base_size": base, "prism_layers": 0,
        "zones": [zone_json], "controls": controls}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Drag by surface", "type": "force", "direction": [1, 0, 0], "surfaces": ["Part/*"], "per_surface": true}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Pressure drag", "type": "force", "direction": [1, 0, 0], "surfaces": ["Part/*"], "part": "pressure"}}));
    ok(&mut s, "report.add", json!({"report": {"name": "Cells", "type": "system", "quantity": "cell_count"}}));
    match trans {
        Some(sec) => {
            ok(&mut s, "stopping.add", json!({"criterion": {"name": "Time", "type": "physical_time", "seconds": sec}}));
            ok(&mut s, "stopping.enable", json!({"name": "Flow-throughs", "enabled": false}));
        }
        None => {
            ok(&mut s, "stopping.add", json!({"criterion": {"name": "Iterations", "type": "steps", "steps": steps}}));
        }
    }
    let check = ok(&mut s, "case.check", json!({}));
    println!("{label}: can_run {} ; {}", check["can_run"], check["summary"]);
    let t = std::time::Instant::now();
    let (plan, auto) = fluidcraft_api::fv::automated_mesh(&s.case).unwrap();
    println!("mesh: {} cells in {:.0} s; base {:.3} surface {:.4} layers {}", auto.mesh.n_cells(), t.elapsed().as_secs_f64(), plan.base_size.value, plan.surface_size.value, plan.prism_layers.value);
    for w in &auto.warnings {
        println!("  warn: {w}");
    }
    if steps == 0 {
        return;
    }
    let t = std::time::Instant::now();
    ok(&mut s, "run.start", json!({}));
    let st = loop {
        let st = ok(&mut s, "run.status", json!({"wait_s": 300, "until_end": true}));
        println!("  ... {} step {} ({:.0} s)", st["state"], st["step"], t.elapsed().as_secs_f64());
        if !matches!(st["state"].as_str(), Some("starting" | "initialising" | "running")) {
            break st;
        }
    };
    println!("run: {} after {} steps, {} ({:.0} s)", st["state"], st["step"], st["summary"], t.elapsed().as_secs_f64());
    let r = ok(&mut s, "report.get", json!({}));
    std::fs::write(out.join("reports.json"), serde_json::to_string_pretty(&r["table"]).unwrap()).unwrap();
    if let Ok(h) = execute(&mut s, "report.history", json!({"max_points": 600})) {
        std::fs::write(out.join("history.json"), serde_json::to_string(&h.json).unwrap()).unwrap();
    }
    println!("{}", serde_json::to_string(&r["reports"]).unwrap());
}
