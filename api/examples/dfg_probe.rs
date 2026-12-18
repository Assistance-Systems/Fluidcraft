use fluidcraft_api::{execute, Session};
use serde_json::json;
fn main() {
    let mut s = Session::default();
    let p = std::env::args().nth(1).unwrap();
    execute(&mut s, "case.open", json!({"path": p})).unwrap();
    let n: usize = std::env::args().nth(2).and_then(|v| v.parse().ok()).unwrap_or(100);
    execute(&mut s, "stopping.add", json!({"criterion": {"name": "N", "type": "steps", "steps": n}})).unwrap();
    execute(&mut s, "run.start", json!({})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 600, "until_end": true})).unwrap().json;
    println!("{} {}", st["state"], st["steps"]);
    let g = execute(&mut s, "results.get", json!({"samples": true})).unwrap().json;
    let rows = g["rows"].as_array().unwrap();
    for r in rows.iter().step_by((rows.len() / 8).max(1)) { println!("{r}"); }
}
