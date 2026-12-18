use fluidcraft_api::{execute, Session};
use serde_json::json;
fn main() {
    let mut s = Session::default();
    let re: f64 = std::env::args().nth(1).and_then(|v| v.parse().ok()).unwrap_or(20.0);
    execute(&mut s, "mesh.import", json!({"path": "/tmp/circ/circ.msh"})).unwrap();
    s.case.tunnel.speed = std::env::var("U").ok().and_then(|v| v.parse().ok()).unwrap_or(1.0);
    // unit diameter, nu so that Re = U D / nu with U = 1
    let u: f64 = std::env::var("U").ok().and_then(|v| v.parse().ok()).unwrap_or(1.0);
    execute(&mut s, "boundary.set", json!({"region": "Tunnel", "name": "inlet", "kind": {"type": "inlet", "speed": u, "direction": [1.0, 0.0, 0.0], "given": "speed_and_direction"}})).unwrap();
    execute(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}})).unwrap();
    execute(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"})).unwrap();
    let _ = re;
    execute(&mut s, "report.add", json!({"report": {"name": "Cd", "type": "force_coefficient", "direction": [1.0, 0.0, 0.0]}})).unwrap();
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "N", "type": "steps", "steps": 300}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    println!("{} {}", st["state"], st["steps"]);
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let rows = g["rows"].as_array().unwrap();
    for r in rows.iter().step_by((rows.len() / 8).max(1)) { println!("{} Cd={}", r[0], r[5]); }
}
