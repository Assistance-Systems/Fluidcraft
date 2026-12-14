// SPDX-License-Identifier: AGPL-3.0-or-later
//! Residuals fall by orders of magnitude as a steady laminar flow settles.

use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::sim::Sim;
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};

#[test]
fn residuals_fall_in_steady_flow() {
    let dx = 0.1;
    let cpu = Solver::new(Setup {
        collision: Default::default(),
        grid: Grid::new([60, 24, 24], [-2.0, 0.5 * dx, 0.5 * dx], dx),
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Velocity], [Face::Symmetry, Face::Velocity]],
        nu: 0.05,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }],
        velocity: Box::new(|_| [0.05, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Default::default(),
    });
    let mut sim = Sim::with_backend(cpu, false).unwrap();
    let mut first = None;
    let mut last = None;
    for _ in 0..60 {
        sim.submit(64);
        while let Some(c) = sim.collect() {
            if let Some(r) = c.residual {
                first.get_or_insert(r);
                last = Some(r);
            }
        }
    }
    let (a, b) = (first.unwrap(), last.unwrap());
    eprintln!("residual x-momentum {:.2e} -> {:.2e}, continuity {:.2e} -> {:.2e}", a.u[0], b.u[0], a.rho, b.rho);
    assert!(b.u[0] < a.u[0] / 100.0, "x-momentum residual {:.2e} -> {:.2e}", a.u[0], b.u[0]);
    assert!(b.rho < a.rho / 10.0, "continuity residual {:.2e} -> {:.2e}", a.rho, b.rho);
}
