// SPDX-License-Identifier: AGPL-3.0-or-later
//! The gusts of a wind in the lattice Boltzmann solver.

use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, V3};
use fluidcraft::solver::{Collision, Face, Gusts, Setup, Solver};
use fluidcraft_case::gusts::{Turbulence, Wave};
use std::f64::consts::TAU;

/// The wind along x through a tunnel `dims` cells large with cells of `dx`, open at the end.
fn tunnel(dims: [usize; 3], dx: f64, nu: f64, sides: [Face; 2], speed: f64, precision: Precision) -> Setup {
    Setup {
        grid: Grid::new(dims, [0.0; 3], dx),
        collision: Collision::Trt,
        faces: [[Face::Velocity, Face::Pressure], [sides[0]; 2], [sides[1]; 2]],
        nu,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(move |_| [speed, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision,
    }
}

/// A gust so weak that it changes nothing for itself goes down the tunnel with the wind and dies out by the viscosity
/// alone: across the wind it is a exp(−ν k² x/U) times the cosine and the sine of k (x − U t) + φ, a corkscrew.
#[test]
fn a_gust_goes_down_the_tunnel_with_the_wind() {
    let (u, nu, dx, a) = (0.08, 0.01, 0.5, 1e-4);
    // a turn in 24 cells
    let k = TAU / (24.0 * dx);
    let wave = |a: V3, phase: f64| Wave { a, b: [0.0; 3], k: [k, 0.0, 0.0], phase };
    let gusts = Gusts { waves: vec![wave([0.0, a, 0.0], 0.7), wave([0.0, 0.0, a], 0.7 - 0.25 * TAU)], layers: vec![], carried: [u * dx, 0.0, 0.0] };
    for precision in [Precision::Single, Precision::Double] {
        // with the collision of large eddies, as a wind over land has it; so weak a gust makes no eddy viscosity
        let mut s = Solver::new(Setup { smagorinsky: Some(0.1), ..tunnel([100, 4, 4], dx, nu, [Face::Periodic; 2], u, precision) });
        s.set_equilibrium(|_| (1.0, [u, 0.0, 0.0]));
        s.set_gusts(Some(&gusts));
        // over the wave's own there at a time: how strong it is, and how far ahead of it, in turns
        let steps = 2000;
        for _ in 0..steps {
            s.step();
        }
        let at = |x: usize| -> (f64, f64) {
            let v = s.moments64(s.grid.idx(x, 2, 2)).1;
            let own = k * dx * (x as f64 - u * steps as f64) + 0.7;
            let ahead = (v[2].atan2(v[1]) - own) / TAU;
            (v[1].hypot(v[2]) / (a * (-nu * (k * dx).powi(2) * (x as f64 - 0.5) / u).exp()), ahead - ahead.round())
        };
        for x in [1, 4, 30, 70] {
            let (strong, ahead) = at(x);
            println!("{precision:?}, cell {x}: {strong:.4} of the wave, {ahead:.4} turns ahead");
            assert!((strong - 1.0).abs() < 0.015 && ahead.abs() < 0.005, "cell {x}: {strong} and {ahead}");
        }
    }
}

/// A wind through a window of 30 × 20 cells of 4 m, and its gusts.
fn suburb(precision: Precision) -> (Setup, Gusts) {
    let (dx, speed, u) = (4.0, 8.0, 0.06);
    let dt = u * dx / speed;
    let t = Turbulence { friction: 1.0, along: 2.4, length: 50.0, height: 10.0, roughness: 0.3, largest: 40.0, repeat: 2000.0, across: [-60.0, 60.0] };
    // (a mirror stands on a side of the lattice: the lowest cells are half a cell above the ground)
    let heights: Vec<f64> = (0..20).map(|i| (i as f64 + 0.5) * dx).collect();
    let field = t.on(&heights, dx, 5.0 * dx, 1);
    let to = dt / dx;
    let waves = field.waves.iter().map(|w| Wave { a: w.a.map(|a| a * to), b: w.b.map(|b| b * to), ..*w }).collect();
    let layers = field.layers.iter().map(|f| f.map(|f| f as f32)).collect();
    (tunnel([40, 30, 20], dx, 0.02, [Face::Symmetry; 2], u, precision), Gusts { waves, layers, carried: [speed * dt, 0.0, 0.0] })
}

/// Gusts blow in through every cell of the inlet, the flow through it as a whole is that of the mean wind all the time,
/// and a run that is taken up again has the gusts it would have had.
#[test]
fn the_gusts_change_the_wind_and_not_the_flow_through_the_inlet() {
    let (setup, gusts) = suburb(Precision::Double);
    let mut s = Solver::new(setup);
    s.set_equilibrium(|_| (1.0, [0.06, 0.0, 0.0]));
    s.set_gusts(Some(&gusts));
    let inlet = |s: &Solver| -> Vec<V3> { (0..20).flat_map(|z| (0..30).map(move |y| (y, z))).map(|(y, z)| s.moments64(s.grid.idx(1, y, z)).1).collect() };
    let (mut sum, mut square, mut n) = (0.0, [0.0f64; 3], 0.0);
    let mut kept = None;
    for step in 1..=3000 {
        s.step();
        if step == 2500 {
            kept = Some((s.populations().clone(), s.time));
        }
        if step > 500 && step % 25 == 0 {
            let all = inlet(&s);
            let mean = all.iter().map(|u| u[0]).sum::<f64>() / all.len() as f64;
            sum += mean;
            assert!((mean / 0.06 - 1.0).abs() < 0.02, "step {step}: the flow through the inlet is {mean} instead of 0.06");
            for u in &all {
                for a in 0..3 {
                    square[a] += (u[a] - if a == 0 { 0.06 } else { 0.0 }).powi(2) / all.len() as f64;
                }
            }
            n += 1.0;
        }
    }
    let deviation = square.map(|s| (s / n).sqrt() * 8.0 / 0.06);
    println!("mean flow {:.5}, standard deviations {deviation:.2?} m/s", sum / n);
    // the waves hold 2.0, 1.7 and 1.1 m/s, and one window for five minutes sees somewhat more or less
    assert!(deviation[0] > 1.3 && deviation[0] < 2.6 && deviation[1] > 1.1 && deviation[1] < 2.2 && deviation[2] > 0.6 && deviation[2] < 1.4, "{deviation:?}");

    let mut again = Solver::new(suburb(Precision::Double).0);
    again.set_gusts(Some(&gusts));
    let (f, time) = kept.unwrap();
    again.set_populations(&f, time).unwrap();
    for _ in 0..500 {
        again.step();
    }
    assert_eq!(again.populations(), s.populations());

    // and without them the wind is steady again
    again.set_gusts(None);
    for _ in 0..4000 {
        again.step();
    }
    assert!(inlet(&again).iter().all(|u| (u[0] - 0.06).abs() < 1e-3 * 0.06), "the wind is not steady");
}

#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::gpu::GpuSolver;

    /// The graphics card blows the same gusts as the processor.
    #[test]
    fn the_graphics_card_has_the_same_gusts() {
        let (setup, gusts) = suburb(Precision::Single);
        let mut cpu = Solver::new(setup);
        cpu.set_equilibrium(|_| (1.0, [0.06, 0.0, 0.0]));
        cpu.set_gusts(Some(&gusts));
        // from a time of its own, as when a run is taken up again
        let start = cpu.populations().clone();
        cpu.set_populations(&start, 12_345).unwrap();
        let mut gpu = GpuSolver::new(&cpu).expect("GPU");
        let mut there = Solver::new(suburb(Precision::Single).0);
        for n in [1, 7, 192] {
            for _ in 0..n {
                cpu.step();
            }
            gpu.step_n(n);
            gpu.download(&mut there);
            let apart = |i: usize| {
                let (a, b) = (cpu.moments64(i).1, there.moments64(i).1);
                (0..3).map(|c| (a[c] - b[c]).abs()).fold(0.0, f64::max)
            };
            let worst = (0..cpu.grid.n()).filter(|&i| cpu.flags[i] == 0).map(apart).fold(0.0, f64::max);
            println!("{n} steps on: the wind differs by {:.1e} of its mean at most", worst / 0.06);
            assert!(worst / 0.06 < 2e-5, "{worst}");
        }
    }
}
