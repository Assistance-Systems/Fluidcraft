//! Mesh a lifeboat drop: the sea (background) and the hull zone (overset) from the sea plan.
//!
//! cargo run --release -p fluidcraft-fv --example sea_mesh -- [draft|standard|final] [out.vtu]
//!
//! The hull is a stand-in: an 8 m ellipsoid 32 m above calm water.

use fluidcraft_case::setup::{MeshLevel, SeaMesh};
use fluidcraft_fv::sea_mesh::{background, hull_zone};
use fluidcraft_mesh::octree::{band_warnings, generate};
use fluidcraft_mesh::quality::check;
use fluidcraft_mesh::V3;
use std::f64::consts::PI;
use std::time::Instant;

fn ellipsoid(c: V3, r: V3, n: usize) -> Vec<[V3; 3]> {
    let p = |i: usize, j: usize| -> V3 {
        let th = PI * i as f64 / n as f64;
        let ph = 2.0 * PI * j as f64 / (2 * n) as f64;
        [
            c[0] + r[0] * th.sin() * ph.cos(),
            c[1] + r[1] * th.sin() * ph.sin(),
            c[2] + r[2] * th.cos(),
        ]
    };
    let mut t = Vec::new();
    for i in 0..n {
        for j in 0..2 * n {
            let (a, b, cc, d) = (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1));
            if i > 0 {
                t.push([a, b, d]);
            }
            if i + 1 < n {
                t.push([b, cc, d]);
            }
        }
    }
    t
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let level = match args.get(1).map(String::as_str) {
        Some("standard") => MeshLevel::Standard,
        Some("final") => MeshLevel::Final,
        _ => MeshLevel::Draft,
    };
    let sea = SeaMesh::new(8.0, 32.0, false, level);
    let hull = ellipsoid([0.0, 0.0, 33.5], [4.0, 1.5, 1.5], 32);
    for (name, spec) in [
        ("sea", background(&sea, &hull)),
        ("hull zone", hull_zone(&sea, &hull, "lifeboat")),
    ] {
        for w in band_warnings(&spec) {
            println!("warning: {w}");
        }
        let t = Instant::now();
        let m = generate(&spec).unwrap();
        let q = check(&m.mesh);
        println!(
            "{name}: {} cells in {:.1} s, closed {}",
            q.n_cells,
            t.elapsed().as_secs_f64(),
            q.ok()
        );
        for (s, n) in &m.sizes {
            println!("  {:>8} cells of {:.3} x {:.3} x {:.3} m", n, s[0], s[1], s[2]);
        }
        if name == "sea" {
            if let Some(out) = args.get(2) {
                fluidcraft_mesh::vtk::write_vtu(std::path::Path::new(out), &m.mesh, &[]).unwrap();
            }
        }
    }
}
