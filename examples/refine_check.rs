// SPDX-License-Identifier: AGPL-3.0-or-later
//! Local refinement against a uniform fine grid: sphere at Re = 20 in a channel.
//! cargo run --release --example refine_check -- [cells_across] [flow_throughs]
use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};
use std::time::Instant;

const FACES: [[Face; 2]; 3] = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];
const U: f64 = 0.05;

fn setup(dx: f64, nu_lat: f64, body: bool) -> Setup {
    // domain [-3, 6] × [-3, 3]² (sphere of diameter 1 at the origin)
    let dims = [(9.0 / dx).round() as usize, (6.0 / dx).round() as usize, (6.0 / dx).round() as usize];
    Setup {
        collision: Default::default(),
        grid: Grid::new(dims, [-3.0 + 0.5 * dx, -3.0 + 0.5 * dx, -3.0 + 0.5 * dx], dx),
        faces: FACES,
        nu: nu_lat,
        smagorinsky: None,
        obstacles: if body { vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }] } else { vec![] },
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Default::default(),
    }
}

fn main() {
    let n: usize = std::env::args().nth(1).and_then(|v| v.parse().ok()).unwrap_or(8);
    let ft: f64 = std::env::args().nth(2).and_then(|v| v.parse().ok()).unwrap_or(2.0);
    let re = 20.0;
    let dxf = 1.0 / n as f64;
    let nu_f = U * n as f64 / re;
    // force coefficient: F_lat / (½ ρ u² A_lat), A in cells of the grid the force is measured on
    let cd = |f: f64, dx: f64| f / (0.5 * U * U * std::f64::consts::PI * (0.5 / dx).powi(2));

    // uniform fine grid
    let t = Instant::now();
    let mut s = Solver::new(setup(dxf, nu_f, true));
    let steps = (ft * 9.0 / dxf / U) as usize;
    let mut fsum = 0.0;
    let avg = steps / 5;
    for k in 0..steps {
        s.step();
        if k >= steps - avg {
            fsum += s.force[0];
        }
    }
    let cd_u = cd(fsum / avg as f64, dxf);
    println!("uniform  dx = 1/{n}: {} cells, Cd = {cd_u:.4} ({:.1} s)", s.grid.n(), t.elapsed().as_secs_f64());

    // two levels: coarse dx = 2/n, fine box [-1.5, 3] × [-1.25, 1.25]² around the sphere
    let t = Instant::now();
    let dxc = 2.0 * dxf;
    let base = setup(dxc, nu_f / 2.0, true);
    let g = base.grid;
    let cell = |x: f64, a: usize| ((x - (g.origin[a] - 0.5 * dxc)) / dxc).round() as usize;
    let region = Region { lo: [cell(-1.5, 0), cell(-1.25, 1), cell(-1.25, 2)], hi: [cell(3.0, 0), cell(1.25, 1), cell(1.25, 2)] };
    let mut r = Refined::new(base, &[region], || Box::new(|_| [U, 0.0, 0.0])).expect("levels");
    let csteps = steps / 2;
    let mut fsum = 0.0;
    let avg = csteps / 5;
    for k in 0..csteps {
        r.step();
        if k >= csteps - avg {
            fsum += r.force[0];
        }
    }
    let cd_r = cd(fsum / avg as f64, dxf);
    let (cells, work) = r.cells();
    println!(
        "refined  coarse 1/{} + fine 1/{n} box: {cells} cells ({work} cell updates per coarse step), Cd = {cd_r:.4} ({:.1} s)",
        n / 2,
        t.elapsed().as_secs_f64()
    );
    println!("difference {:+.2} %", (cd_r / cd_u - 1.0) * 100.0);
    // mass: mean density of the coarse level
    let c = &r.levels[0].solver;
    let (rho, _) = c.fields();
    println!("mean density coarse level {:.6}", rho.iter().map(|&v| v as f64).sum::<f64>() / rho.len() as f64);
}
