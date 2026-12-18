// SPDX-License-Identifier: AGPL-3.0-or-later
//! NASA TMR 2D NACA 0012 at Re 6e6 on the finite-volume solver, through the commands a person
//! (or an agent) uses: `mesh.airfoil`, two coefficient reports, a steady run.
//! `cargo run --release -p fluidcraft-api --example naca0012 -- [alpha_deg] [points_around] [radius_chords] [iterations] [model]`
//! Prints the lift and drag coefficients of the last iteration.
use fluidcraft_api::{execute, Session};
use serde_json::json;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let num = |i: usize, d: f64| a.get(i).and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let (alpha, around, radius, iters) = (num(1, 0.0), num(2, 240.0) as usize, num(3, 100.0), num(4, 3000.0) as usize);
    let model = a.get(5).map(String::as_str).unwrap_or("k_omega_sst");
    let dir = std::env::temp_dir().join("fluidcraft-naca0012");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mut s = Session::default();
    execute(&mut s, "case.set", json!({"out": dir.join("out")})).unwrap();
    let r = execute(&mut s, "mesh.airfoil", json!({"naca": "0012", "reynolds": 6.0e6, "alpha_deg": alpha, "points_around": around, "radius_chords": radius})).unwrap().json;
    println!("{}", r["airfoil"]);
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": model}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": model, "wall_treatment": "low_y_plus"})).unwrap();
    let al = alpha.to_radians();
    execute(&mut s, "report.add", json!({"report": {"name": "Cd", "type": "force_coefficient", "direction": [al.cos(), al.sin(), 0.0]}})).unwrap();
    execute(&mut s, "report.add", json!({"report": {"name": "Cl", "type": "force_coefficient", "direction": [-al.sin(), al.cos(), 0.0]}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "Steps", "type": "steps", "steps": iters}})).unwrap();
    let c = execute(&mut s, "case.check", json!({})).unwrap().json;
    println!("can_run {} ; {}", c["can_run"], c["issues"].as_array().map(|v| v.iter().map(|i| i["message"].as_str().unwrap_or("").chars().take(110).collect::<String>()).collect::<Vec<_>>().join(" | ")).unwrap_or_default());
    let t = std::time::Instant::now();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 36000, "until_end": true})).unwrap().json;
    println!("{:.0} s: state {} reason {} steps {}", t.elapsed().as_secs_f64(), st["state"], st["reason"], st["steps"]);
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let cols: Vec<String> = g["manifest"]["columns"].as_array().unwrap().iter().map(|c| c["id"].as_str().or(c.as_str()).unwrap_or("").to_string()).collect();
    println!("{cols:?}");
    if let Some(row) = g["rows"].as_array().and_then(|r| r.last()) {
        println!("last row {row}");
    }
    println!("{}", st["reports"]);
}
