// SPDX-License-Identifier: AGPL-3.0-or-later
//! The eddies that are smaller than the cells, where they count the strain by what it has more than its mean in time
//! (`src/solver/eddies.rs`).
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, V3};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{Act, Action, Collision, Face, ForceZone, MovingWalls, Setup, FLUID};
use fluidcraft_case::setup::ZoneShape;

const COLLISIONS: [Collision; 2] = [Collision::Trt, Collision::Cumulant];
/// Two walls and a viscous stream between them: how many cells it is from a wall to the middle, the viscosity, and the speed in the
/// middle. The Reynolds number is 400.
const HALF: f64 = 8.0;
const NU: f64 = 1e-3;
const FAST: f64 = 0.05;
/// How much of its way the mean goes in a step.
const FOLLOWS: f64 = 0.02;

/// The speed of the stream at the height `z`. Its lower wall is at 1.
fn parabola(z: f64) -> f64 {
    let deep = (z - 1.0) / HALF;
    FAST * deep * (2.0 - deep)
}

/// The stream, pushed along as hard as its own friction holds it back, with `start` in the place of it at first.
fn between_walls(collision: Collision, precision: Precision, constant: f64, regions: &[Region], start: impl Fn(V3) -> V3 + Sync) -> Refined {
    let base = Setup {
        grid: Grid::new([12, 10, 2 * HALF as usize + 2], [0.5; 3], 1.0),
        collision,
        faces: [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Wall; 2]],
        nu: NU,
        smagorinsky: Some(constant),
        obstacles: vec![],
        velocity: Box::new(|_| [0.0; 3]),
        ramp_steps: 0,
        incompressible: false,
        sponge: None,
        precision,
    };
    let mut r = Refined::with_moving_walls(base, regions, || Box::new(|_| [0.0; 3]), &MovingWalls::default()).unwrap();
    let act = Act { push: [2.0 * NU * FAST / (HALF * HALF), 0.0, 0.0], ..Act::default() };
    let everywhere = ZoneShape::Box { min: [-1e3; 3], max: [1e3; 3] };
    r.set_equilibrium(|p| (1.0, start(p)));
    r.set_zones(vec![ForceZone { name: "Push".into(), shape: everywhere, action: Action::Law(Box::new(move |_, _| act)), through: false }]);
    r
}

/// How far the fluid of a level is from that of another run, over the speed in the middle of the stream.
fn apart(a: &Refined, b: &Refined, level: usize) -> f64 {
    let (a, b) = (&a.levels[level].solver, &b.levels[level].solver);
    let far = |i: usize| (0..3).map(|k| (a.moments64(i).1[k] - b.moments64(i).1[k]).abs()).fold(0.0, |m: f64, v| if v.is_nan() { v } else { m.max(v) });
    (0..a.grid.n()).filter(|&i| a.flags[i] == FLUID).map(|i| far(i) / FAST).fold(0.0, |m, v| if v.is_nan() { v } else { m.max(v) })
}

/// A stream that is the same all the time has no eddies in it, and the model leaves it alone, also where a box of finer cells
/// stands on a wall. Smagorinsky's holds it back.
#[test]
fn a_steady_stream_is_not_held_back() {
    let on_the_wall = [Region { lo: [3, 3, 1], hi: [9, 7, 8] }];
    for collision in COLLISIONS {
        for regions in [&on_the_wall[..0], &on_the_wall] {
            let run = |constant: f64, follows: Option<f64>| {
                let mut r = between_walls(collision, Precision::Double, constant, regions, |p| [parabola(p[2]), 0.0, 0.0]);
                if let Some(follows) = follows {
                    r.set_shear_improved(follows);
                }
                (0..2000).for_each(|_| r.step());
                r
            };
            let (none, held, free) = (run(1e-9, None), run(0.14, None), run(0.14, Some(FOLLOWS)));
            for l in 0..=regions.len() {
                let what = format!("{collision:?}, level {l} of {}", regions.len());
                let (free_of_it, with_it) = (apart(&free, &none, l), apart(&held, &none, l));
                println!("{what}: {free_of_it:.1e} from the stream without a model, and {with_it:.1e} with Smagorinsky's");
                assert!(free_of_it < 2e-3 && with_it > 1e-2, "{what}: {free_of_it}, and {with_it} with Smagorinsky's model");
            }
            // what the model takes for the mean of the strain is that of the stream, S_xz = ½ ∂u/∂z with the sign of the stress
            if regions.is_empty() {
                let s = &free.levels[0].solver;
                let means = s.steady_strain();
                for i in (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID) {
                    let c = s.grid.coords3(i);
                    let slides = 2.0 * FAST / HALF * (1.0 - (s.grid.center(c[0], c[1], c[2])[2] - 1.0) / HALF);
                    let (mean, right) = (&means[6 * i..6 * i + 6], [0.0, 0.0, 0.0, 0.0, -0.5 * slides, 0.0]);
                    assert!((0..6).all(|k| (mean[k] - right[k]).abs() < 0.01 * FAST / HALF), "{collision:?}, {c:?}: {mean:?} for {right:?}");
                }
            }
        }
    }
}

/// The stream with waves in it, which go across it and come and go.
fn unrest(p: V3) -> V3 {
    let turn = |a: usize, waves: f64, s: f64| (waves * std::f64::consts::TAU * p[a] / [12.0, 10.0, 16.0][a] + s).sin();
    let u = 0.2 * FAST;
    [parabola(p[2]) + u * turn(1, 2.0, 0.3) * turn(2, 1.0, 0.0), u * turn(0, 1.0, 1.1) * turn(2, 2.0, 0.4), u * turn(0, 2.0, 2.0) * turn(1, 1.0, 0.7)]
}

/// As long as the mean has nothing of the flow in it, the model is Smagorinsky's with the constant 0.18.
#[test]
fn with_no_mean_yet_it_is_the_model_of_smagorinsky() {
    let on_the_wall = [Region { lo: [3, 3, 1], hi: [9, 7, 8] }];
    for collision in COLLISIONS {
        let mut plain = between_walls(collision, Precision::Double, 0.18, &on_the_wall, unrest);
        let mut late = between_walls(collision, Precision::Double, 0.18, &on_the_wall, unrest);
        late.set_shear_improved(1e-30);
        for r in [&mut plain, &mut late] {
            (0..100).for_each(|_| r.step());
        }
        for (a, b) in plain.levels.iter().zip(&late.levels) {
            let (a, b) = (&a.solver, &b.solver);
            for i in (0..a.grid.n()).filter(|&i| a.flags[i] == FLUID) {
                let (u, v) = (a.moments64(i).1, b.moments64(i).1);
                assert!((0..3).all(|k| (u[k] - v[k]).abs() < 1e-12), "{collision:?}: {u:?} and {v:?}");
            }
        }
    }
}

/// A run that takes up the state of another, the means with it, goes on as that one does.
#[test]
fn the_means_can_be_taken_up_again() {
    let start = || {
        let mut r = between_walls(Collision::Cumulant, Precision::Single, 0.18, &[], unrest);
        r.set_shear_improved(FOLLOWS);
        r
    };
    let (mut r, mut again, mut forgets) = (start(), start(), start());
    (0..50).for_each(|_| r.step());
    let s = &r.levels[0].solver;
    let means = s.steady_strain();
    assert_eq!(means.len(), 6 * s.grid.n());
    for other in [&mut again, &mut forgets] {
        other.levels[0].solver.set_populations(s.populations(), 50).unwrap();
    }
    again.levels[0].solver.set_steady_strain(&means).unwrap();
    assert!(again.levels[0].solver.set_steady_strain(&means[1..]).unwrap_err().contains("means of the strain"));
    for run in [&mut r, &mut again, &mut forgets] {
        (0..20).for_each(|_| run.step());
    }
    assert_eq!((apart(&r, &again, 0), r.levels[0].solver.steady_strain() == again.levels[0].solver.steady_strain()), (0.0, true));
    assert!(apart(&r, &forgets, 0) > 1e-5, "without the means it goes the same way: {}", apart(&r, &forgets, 0));
}

#[cfg(feature = "gpu")]
mod on_the_card {
    use super::*;
    use fluidcraft::refine::{Adapt, Criterion};
    use fluidcraft::sim::Sim;

    /// The graphics card has the same eddies as the processor, on every level, and takes them along when a box moves.
    #[test]
    fn the_graphics_card_has_the_same_eddies() {
        let boxes = [Region { lo: [2, 2, 1], hi: [8, 7, 8] }, Region { lo: [3, 3, 1], hi: [9, 8, 10] }];
        for collision in COLLISIONS {
            for regions in [&boxes[..0], &boxes[..1], &boxes] {
                let what = format!("{collision:?}, {} levels", 1 + regions.len());
                let run = |precision, gpu| {
                    let mut r = between_walls(collision, precision, 0.14, regions, unrest);
                    r.set_shear_improved(FOLLOWS);
                    let mut sim = Sim::with_levels(r, gpu).expect("a graphics card");
                    assert_eq!(sim.is_gpu(), gpu);
                    sim.advance(40);
                    if !regions.is_empty() {
                        // the first box goes a cell along the stream, and the one in it with it
                        let keep = [([4.0, 2.0, 1.0], [9.0, 7.0, 7.0]), ([5.0, 3.0, 1.0], [8.0, 6.0, 5.0])];
                        let keep = keep[..regions.len()].to_vec();
                        let to = Adapt { criterion: Criterion::Vorticity, threshold: 1e9, u_ref: FAST, max_cells: 0, keep, clear: 2 };
                        assert_eq!(sim.regrid(&to).unwrap().changed, vec![true; regions.len()], "{what}: not all boxes have moved");
                    }
                    sim.advance(40);
                    sim.levels().levels.iter().map(|l| (l.solver.flags.clone(), l.solver.steady_strain(), (0..l.solver.grid.n()).map(|i| l.solver.moments64(i).1).collect::<Vec<_>>())).collect::<Vec<_>>()
                };
                let (cpu, gpu, double) = (run(Precision::Single, false), run(Precision::Single, true), run(Precision::Double, false));
                for (l, ((a, b), c)) in cpu.iter().zip(&gpu).zip(&double).enumerate() {
                    assert_eq!(a.0, b.0, "{what}, level {l}");
                    let fluid = || (0..a.0.len()).filter(|&i| a.0[i] == FLUID);
                    let far = |x: &Vec<V3>, y: &Vec<V3>| fluid().flat_map(|i| (0..3).map(move |k| (i, k))).map(|(i, k)| (x[i][k] - y[i][k]).abs()).fold(0.0f64, |m, v| if v > m || v.is_nan() { v } else { m }) / FAST;
                    let strain = |x: &Vec<f64>, y: &Vec<f64>| fluid().flat_map(|i| 6 * i..6 * i + 6).map(|k| (x[k] - y[k]).abs()).fold(0.0f64, |m, v| if v > m || v.is_nan() { v } else { m }) / (FAST / HALF);
                    let (u, s, own, ours) = (far(&a.2, &b.2), strain(&a.1, &b.1), far(&a.2, &c.2), strain(&a.1, &c.1));
                    println!("{what}, level {l}: the speeds are {u:.1e} apart and the means {s:.1e} (from rounding {own:.1e} and {ours:.1e})");
                    assert!(u < 2e-5 + 4.0 * own && s < 2e-5 + 4.0 * ours, "{what}, level {l}: {u} and {s} apart");
                }
            }
        }
    }
}
