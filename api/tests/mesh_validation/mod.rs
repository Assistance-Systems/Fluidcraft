// SPDX-License-Identifier: AGPL-3.0-or-later
//! Shared input for the geometry, prism and flow comparisons.
use fluidcraft::case::{MeshKind, PolySource};
use fluidcraft_api::{execute, Session};
use serde_json::json;

pub fn case(speed: f64, model: &str) -> (Session, std::path::PathBuf) {
    let base_size = 0.5;
    let dir = std::env::temp_dir().join(format!(
        "fluidcraft-mesh-{}-{model}-{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 4)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(
        &mut s,
        "case.set",
        json!({"speed": speed, "out": dir.join("out")}),
    )
    .unwrap();
    // the room these meshes were measured in, nine by five by five of the largest cells: in the one a
    // blunt part gets by itself they are a little smaller, and the ball lies otherwise in the grid
    execute(
        &mut s,
        "region.set",
        json!({"name": "Tunnel", "domain": {"automatic": false, "unit": "part_lengths", "x_min": 2.0, "x_max": 6.0,
            "y_min": 2.0, "y_max": 2.0, "z_min": 2.0, "z_max": 2.0}}),
    )
    .unwrap();
    execute(
        &mut s,
        "solver.set",
        json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": model}}),
    )
    .unwrap();
    execute(
        &mut s,
        "physics.set",
        json!({"name": "Fluid", "time": "steady", "turbulence": model}),
    )
    .unwrap();
    let name = s.case.solver.mesh.clone();
    for m in s.case.meshes.0.iter_mut().filter(|m| m.name == name) {
        if let MeshKind::Polyhedral {
            source: PolySource::Automated { base_size: b, .. },
        } = &mut m.kind
        {
            *b = base_size;
        }
    }
    (s, dir)
}
