//! Same sphere case run as a quarter domain (two symmetry planes) and as the full domain.
use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};
fn run(quarter: bool) -> f64 {
    let n = 8usize; let dx = 1.0 / n as f64; let u = 0.05; let re = 50.0; let w = 3.0;
    let nx = (10.0 / dx).round() as usize + 1; let nw = (w / dx).round() as usize;
    let (dims, origin, faces) = if quarter {
        ([nx, nw, nw], [-3.0, 0.5 * dx, 0.5 * dx], [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Velocity], [Face::Symmetry, Face::Velocity]])
    } else {
        ([nx, 2 * nw, 2 * nw], [-3.0, 0.5 * dx - w, 0.5 * dx - w], [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]])
    };
    let grid = Grid::new(dims, origin, dx);
    let mut s = Solver::new(Setup { collision: Default::default(), grid, faces, nu: u * n as f64 / re, smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }],
        velocity: Box::new(move |_| [u, 0.0, 0.0]), ramp_steps: 0, incompressible: true, sponge: None,
        precision: Default::default(), });
    for _ in 0..12000 { s.step(); }
    let k = if quarter { 4.0 } else { 1.0 };
    k * s.force[0] / (0.5 * u * u * std::f64::consts::PI * (n as f64 / 2.0).powi(2))
}
fn main() {
    let q = run(true);
    println!("quarter domain C_D = {q:.5}");
    let f = run(false);
    println!("full domain    C_D = {f:.5}   difference {:+.3} %", (q - f) / f * 100.0);
}
