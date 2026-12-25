// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wind at the inlet of a lattice Boltzmann tunnel whose speed rises steeply from the ground, over a mirror.

use fluidcraft::case::Precision;
use fluidcraft::geometry::Grid;
use fluidcraft::solver::{Collision, Face, Setup, Solver};

/// The air nearest to the ground keeps its speed on the first cells after the inlet, as the air above it does.
#[test]
fn a_wind_over_land_goes_on_as_it_came_in() {
    // 0.05 cells per step at 10 m over open land with trees, on cells of 5 m
    let land = |z: f64| 0.05 * ((z.max(0.0) + 0.3) / 0.3).ln() / (10.3f64 / 0.3).ln();
    let dx = 5.0;
    let wind = move |x: [f64; 3]| [land(x[2] + 0.5 * dx), 0.0, 0.0];
    for collision in [Collision::Trt, Collision::Cumulant] {
        let mut s = Solver::new(Setup {
            grid: Grid::new([24, 4, 24], [0.0; 3], dx),
            collision,
            faces: [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Symmetry; 2]],
            // air, that is, next to nothing
            nu: 2e-8,
            smagorinsky: Some(0.1),
            obstacles: vec![],
            velocity: Box::new(wind),
            ramp_steps: 0,
            incompressible: true,
            sponge: None,
            precision: Precision::Single,
        });
        s.set_equilibrium(|x| (1.0, wind(x)));
        for _ in 0..2500 {
            s.step();
        }
        for x in 1..4 {
            let of: Vec<f64> = (0..8).map(|z| s.moments64(s.grid.idx(x, 1, z)).1[0] / land((z as f64 + 0.5) * dx)).collect();
            println!("{collision:?}, cell {x}: {of:.3?}");
            assert!(of.iter().all(|r| (r - 1.0).abs() < 0.02), "{of:.3?}");
        }
    }
}
