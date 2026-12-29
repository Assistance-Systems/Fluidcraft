//! Pictures of a finished taxi_roof run. `taxi_pics <label> <out.png>`
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
fn ok(s: &mut Session, id: &str, p: Value) -> Value { execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}")).json }
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let label = &a[1];
    let dir = format!("runs/{label}/out/runs/001");
    let mut s = Session::default();
    ok(&mut s, "case.open", json!({"path": format!("{dir}/case.fluidcraft.toml")}));
    ok(&mut s, "results.open", json!({"run": 1}));
    let xc = 2.45;
    let scale = json!({"map": "blue_red", "title": "Hastighet m/s", "range": {"type": "fixed", "min": 0.0, "max": 45.0}});
    let sec = json!({"name": "Midtplan", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 1.0, 0.0]},
        "color": {"type": "field", "field": {"name": "Velocity"}, "scale": scale}});
    let view = json!({"type": "custom", "eye": [xc + 0.3, -3.2, 1.9], "target": [xc + 0.3, 0.0, 1.3], "up": [0.0, 0.0, 1.0]});
    let side = json!({"type": "custom", "eye": [2.35, -9.0, 1.2], "target": [2.35, 0.0, 1.0], "up": [0.0, 0.0, 1.0]});
    for (name, v) in [("roof", view), ("car", side)] {
        ok(&mut s, "scene.add", json!({"scene": {"name": name, "type": "field", "view": v, "outline": false, "displayers": [sec.clone()],
            "annotations": [{"text": label}]}}));
        let pic = execute(&mut s, "scene.render", json!({"scene": name, "width": 1400, "height": 800})).unwrap();
        std::fs::write(format!("runs/{label}_{name}.png"), &pic.images[0].bytes).unwrap();
    }
}
