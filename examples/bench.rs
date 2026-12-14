//! Throughput benchmark: sphere in a 3D box.
use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};
use std::time::Instant;
fn main() {
    let n: usize = std::env::args().nth(1).and_then(|v| v.parse().ok()).unwrap_or(96);
    let grid = Grid::new([2 * n, n, n], [0.0; 3], 1.0);
    let mut s = Solver::new(Setup { collision: Default::default(),
        grid,
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Velocity], [Face::Symmetry, Face::Velocity]],
        nu: 0.01, smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [n as f64 / 2.0, 0.0, 0.0], r: n as f64 / 8.0 }), measure: true }],
        velocity: Box::new(|_| [0.05, 0.0, 0.0]), ramp_steps: 0, incompressible: true, sponge: None,
        precision: if std::env::var("DOUBLE").is_ok() { fluidcraft::case::Precision::Double } else { Default::default() },
    });
    for _ in 0..20 { s.step(); }
    let steps = 200;
    let t = Instant::now();
    for _ in 0..steps { s.step(); }
    let secs = t.elapsed().as_secs_f64();
    println!("{} cells, {:?}, {:.1} MLUPS", grid.n(), s.precision(), grid.n() as f64 * steps as f64 / secs / 1e6);
}
