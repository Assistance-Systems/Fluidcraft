//! Grid-scale noise probe for the LES configuration (square prism, Re = 22 000).
//! Prints the odd-even (checkerboard) amplitude of u_y upstream of the body; it grows over time,
//! which is the known limitation described in VALIDATION.md.
//! Usage: noise_probe [smagorinsky] [steps] [ramp] [body|nobody] [sym|per] [trt|cumulant]
use fluidcraft::geometry::{Cuboid, Grid};
use fluidcraft::solver::{Collision, Face, Obstacle, Setup, Solver};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let cs: f64 = a.get(1).and_then(|v| v.parse().ok()).unwrap_or(0.12);
    let steps: usize = a.get(2).and_then(|v| v.parse().ok()).unwrap_or(4000);
    let ramp: usize = a.get(3).and_then(|v| v.parse().ok()).unwrap_or(400);
    let body = a.get(4).map(|v| v != "nobody").unwrap_or(true);
    let side = a.get(5).map(|v| v.as_str()).unwrap_or("sym");
    let collision = if a.get(6).map(|v| v.as_str()) == Some("cumulant") { Collision::Cumulant } else { Collision::Trt };
    let n = 10usize; let dx = 1.0 / n as f64; let u = 0.05;
    let (nx, ny, nz) = (200, 140, 4);
    let grid = Grid::new([nx, ny, nz], [-4.5 + 0.5 * dx, -6.5 + 0.5 * dx, 0.5 * dx], dx);
    let mut s = Solver::new(Setup { collision, grid,
        faces: [[Face::Velocity, Face::Pressure], if side == "per" { [Face::Periodic, Face::Periodic] } else { [Face::Symmetry, Face::Symmetry] }, [Face::Periodic, Face::Periodic]],
        nu: u * n as f64 / 22000.0, smagorinsky: Some(cs),
        obstacles: if body { vec![Obstacle { shape: Box::new(Cuboid { lo: [0.0, 0.0, f64::NEG_INFINITY], hi: [1.0, 1.0, f64::INFINITY] }), measure: true }] } else { vec![] },
        velocity: Box::new(move |_| [u, 0.0, 0.0]), ramp_steps: ramp, incompressible: true, sponge: Some((10, 0.15)),
        precision: Default::default(), });
    for k in 1..=steps {
        s.step();
        if k % 1000 == 0 {
            // checkerboard amplitude of u_y and rho along x, upstream (x < -1 D) and in the wake rows far from the body
            let (mut cu, mut cr, mut m) = (0f64, 0f64, 0usize);
            for y in [10usize, 30, 110, 130] { for x in 12..30 { // x in [-3.3, -1.5] D
                let i = |x: usize| grid.idx(x, y, 1);
                let (r0, u0) = s.moments(i(x)); let (r1, u1) = s.moments(i(x + 1)); let (r2, u2) = s.moments(i(x + 2));
                cu += ((u0[1] - 2.0 * u1[1] + u2[1]) as f64).abs(); cr += ((r0 - 2.0 * r1 + r2) as f64).abs(); m += 1;
            }}
            println!("{collision:?} cs {cs} ramp {ramp} step {k}: upstream checkerboard |d2 u_y| {:.2e}  |d2 rho| {:.2e}  C_D {:.3}", cu / m as f64, cr / m as f64,
                s.force[0] / (0.5 * u * u * n as f64 * nz as f64));
        }
    }
}
