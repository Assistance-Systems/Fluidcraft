// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow over time: its mean in every cell, and how it swings about that (`src/solver/means.rs`).
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, V3};
use fluidcraft::refine::{Adapt, Criterion, Refined, Region};
use fluidcraft::solver::{Act, Action, Collision, Face, ForceZone, Looks, MovingWalls, Setup, Solver, FLUID};
use fluidcraft::tunnel::{MeansFrom, TunnelCase, TunnelOpts};
use fluidcraft_case::setup::ZoneShape;
use std::collections::BTreeMap;

const COLLISIONS: [Collision; 2] = [Collision::Trt, Collision::Cumulant];
/// The speed of the stream between two walls, and the numbers of cells along it, across it and up to its lid.
const FAST: f64 = 0.05;
const ROOM: [usize; 3] = [16, 12, 14];
/// The first look comes after some steps, and the next ones one after the other.
const WHEN: Looks = Looks { from: 30, every: 7 };

/// A stream with waves in it, which go along and across it and wear off.
fn unrest(p: V3) -> V3 {
    let turn = |a: usize, waves: f64, s: f64| (waves * std::f64::consts::TAU * p[a] / ROOM[a] as f64 + s).sin();
    let u = 0.3 * FAST;
    [FAST + u * turn(0, 1.0, 0.3) * turn(2, 1.0, 0.0), u * turn(0, 1.0, 1.1) * turn(1, 2.0, 0.4), u * turn(0, 2.0, 2.0) * turn(1, 1.0, 0.7)]
}

/// The stream from `start` on. In a part of the room something pushes it, if `pushed`.
fn stream(collision: Collision, precision: Precision, regions: &[Region], pushed: bool, start: impl Fn(V3) -> V3 + Sync) -> Refined {
    let base = Setup {
        grid: Grid::new(ROOM, [0.5; 3], 1.0),
        collision,
        faces: [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Symmetry; 2]],
        nu: 2e-3,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(|_| [0.0; 3]),
        ramp_steps: 0,
        incompressible: false,
        sponge: None,
        precision,
    };
    let mut r = Refined::with_moving_walls(base, regions, || Box::new(|_| [0.0; 3]), &MovingWalls::default()).unwrap();
    r.set_equilibrium(|p| (1.0, start(p)));
    if pushed {
        let act = Act { push: [1e-5, 0.0, 4e-6], ..Act::default() };
        let half = ZoneShape::Box { min: [-1.0, -1.0, -1.0], max: [ROOM[0] as f64 / 2.0, 1e3, 1e3] };
        r.set_zones(vec![ForceZone { name: "Push".into(), shape: half, action: Action::Law(Box::new(move |_, _| act)), through: false }]);
    }
    r
}

const BOXES: [Region; 2] = [Region { lo: [3, 2, 2], hi: [11, 9, 9] }, Region { lo: [4, 3, 3], hi: [13, 10, 11] }];

/// The numbers that a cell has at a look: its velocity and its density.
fn now(s: &Solver, cell: usize) -> [f64; 4] {
    let (rho, u) = s.moments64(cell);
    [u[0], u[1], u[2], rho]
}

/// Which two of those go together in each of the products that are kept.
const PAIRS: [(usize, usize); 7] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2), (3, 3)];

fn fluid(s: &Solver) -> impl Iterator<Item = usize> + '_ {
    (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID)
}

/// What a level keeps is the mean and the products of the swings of what its cells had at the looks, on all levels at the same moments.
#[test]
fn they_are_those_of_the_flow_at_the_looks() {
    for (collision, regions) in COLLISIONS.into_iter().flat_map(|c| [&BOXES[..0], &BOXES[..1], &BOXES].map(|b| (c, b))) {
        let mut r = stream(collision, Precision::Single, regions, true, unrest);
        assert_eq!((r.levels[0].solver.looks_at(), r.levels[0].solver.mean(0)), (None, None));
        r.keep_means(WHEN);
        // the values at each look, those of one level after those of the other
        let mut seen: Vec<Vec<Vec<[f64; 4]>>> = vec![];
        for step in 1..=100 {
            r.step();
            assert_eq!(r.levels.iter().all(|l| l.solver.mean(0).is_some()), step >= 30, "after {step} steps");
            if step >= 30 && (step - 30) % 7 == 0 {
                seen.push(r.levels.iter().map(|l| (0..l.solver.grid.n()).map(|i| now(&l.solver, i)).collect()).collect());
            }
        }
        assert_eq!((seen.len() as u64, 30), r.levels[0].solver.looks());
        for (l, level) in r.levels.iter().enumerate() {
            let s = &level.solver;
            let (mut off, mut swings) = (0.0f64, 0.0f64);
            for i in fluid(s) {
                let n = seen.len() as f64;
                let mean: [f64; 4] = std::array::from_fn(|k| seen.iter().map(|x| x[l][i][k]).sum::<f64>() / n);
                let together = PAIRS.map(|(a, b)| seen.iter().map(|x| (x[l][i][a] - mean[a]) * (x[l][i][b] - mean[b])).sum::<f64>() / n);
                let kept = s.mean(i).unwrap();
                let mine = [kept.velocity[0], kept.velocity[1], kept.velocity[2], kept.density];
                let mine_together: Vec<f64> = kept.swings.iter().copied().chain([kept.density_swings]).collect();
                off = (0..4).map(|k| (mine[k] - mean[k]).abs()).fold(off, f64::max);
                off = (0..7).map(|k| (mine_together[k] - together[k]).abs() / FAST).fold(off, f64::max);
                swings = swings.max(together[0].sqrt());
            }
            println!("{collision:?}, level {l} of {}: {off:.1e} off, with swings of {swings:.1e}", regions.len());
            assert!(off < 1e-8 && swings > 0.02 * FAST, "{collision:?}, level {l} of {}: {off} off, with swings of {swings}", regions.len());
        }
    }
}

/// A stream that is the same all the time is its own mean, and does not swing.
#[test]
fn a_steady_stream_is_its_own_mean() {
    let steady = [0.6 * FAST, -0.8 * FAST, 0.0];
    // (the cumulants' own equilibrium has terms of higher order than the start, which stir the stream a little at the edge of a box)
    let mut r = stream(Collision::Trt, Precision::Double, &BOXES[..1], false, |_| steady);
    r.keep_means(Looks { from: 1, every: 1 });
    (0..50).for_each(|_| r.step());
    for s in r.levels.iter().map(|l| &l.solver) {
        assert_eq!(s.looks(), (50, 1));
        for m in fluid(s).map(|i| s.mean(i).unwrap()) {
            assert!((0..3).all(|k| (m.velocity[k] - steady[k]).abs() < 1e-6) && (m.density - 1.0).abs() < 1e-6, "{m:?}");
            assert!(m.swings.iter().chain([&m.density_swings]).all(|v| v.abs() < 1e-11), "{m:?}");
        }
    }
}

/// The box goes two cells along the stream, and the one in it with it.
fn moved(boxes: usize) -> Adapt {
    let keep = [([5.0, 2.0, 2.0], [13.0, 9.0, 9.0]), ([7.0, 3.5, 3.5], [11.0, 7.0, 7.0])];
    Adapt { criterion: Criterion::Vorticity, threshold: 1e9, u_ref: FAST, max_cells: 0, keep: keep[..boxes].to_vec(), clear: 2 }
}

/// Where a box goes, its cells take the means along: those that it had, along its edge too, and what the cell had that they are in now.
#[test]
fn a_box_that_moves_takes_them_along() {
    let mut r = stream(Collision::Trt, Precision::Single, &BOXES[..1], false, unrest);
    r.keep_means(WHEN);
    (0..60).for_each(|_| r.step());
    let of = |r: &Refined, l: usize| {
        let s = &r.levels[l].solver;
        let at = |i: usize| s.grid.coords3(i);
        (0..s.grid.n()).map(|i| (s.grid.center(at(i)[0], at(i)[1], at(i)[2]).map(|x| (4.0 * x).round() as i64), s.mean(i).unwrap())).collect::<BTreeMap<_, _>>()
    };
    let (coarse, fine) = (of(&r, 0), of(&r, 1));
    let covered = r.levels[0].solver.means_so_far().to_vec();
    assert_eq!(r.regrid(&moved(1)).unwrap().changed, [true]);
    let (mut kept, mut new) = (0, 0);
    for (at, mean) in of(&r, 1) {
        match fine.get(&at) {
            Some(was) => {
                kept += 1;
                assert_eq!(*was, mean, "at {at:?}");
            }
            None => {
                new += 1;
                // the middle of the coarse cell round it, in quarters of a cell
                let round = at.map(|x| 4 * x.div_euclid(4) + 2);
                assert_eq!(coarse.get(&round), Some(&mean), "at {at:?} in {round:?}");
            }
        }
    }
    assert!(kept > 500 && new > 100, "{kept} cells kept and {new} new");
    assert_eq!(covered, r.levels[0].solver.means_so_far().to_vec());
    let looks = r.levels[0].solver.looks();
    (0..14).for_each(|_| r.step());
    assert!(r.levels.iter().all(|l| l.solver.looks() == (looks.0 + 2, looks.1)));
}

/// A run that is saved and taken up again goes on with the mean that it had, to the last digit. Where the case now asks for a mean from a
/// later time on it begins anew, and where it asks for none there is none.
#[test]
fn a_saved_run_goes_on_with_its_mean() {
    let tunnel = |means| {
        let ball = fluidcraft::geometry::TriMesh::new(fluidcraft::stl::icosphere([0.0; 3], 0.5, 1));
        TunnelCase::new(ball, &TunnelOpts { cells: 8, nu: 1e-3, flow_throughs: 10.0, means, ..TunnelOpts::default() }, false).unwrap()
    };
    let means = |c: &mut TunnelCase| {
        let s = &c.sim.levels().levels[0].solver;
        (s.looks(), (0..s.grid.n()).map(|i| s.mean(i)).collect::<Vec<_>>())
    };
    let mut whole = tunnel(Some(MeansFrom::Time(0.0)));
    whole.advance(90);
    let saved = fluidcraft::lbm::state_bytes(&mut whole);
    let (before, _) = means(&mut whole);
    whole.advance(90);
    let want = means(&mut whole);
    assert!(before.0 >= 2 && want.0 .0 > before.0 && want.0 .1 == 1, "{before:?} and then {:?}", want.0);
    let go_on = |from| {
        let mut c = tunnel(from);
        fluidcraft::lbm::read_state(&mut c, &fluidcraft_case::checkpoint::Reader::new(saved.clone()).unwrap()).unwrap();
        c.advance(90);
        means(&mut c)
    };
    for from in [MeansFrom::Time(0.0), MeansFrom::Settled] {
        assert!(go_on(Some(from)) == want, "{from:?}");
    }
    let later = 120;
    let ((looks, since), _) = go_on(Some(MeansFrom::Time((later as f64 - 0.5) * whole.dt)));
    assert!(looks < want.0 .0 && since == later, "{looks} looks from step {since} on");
    let none = go_on(None);
    assert!(none.0 == (0, 0) && none.1.iter().all(|m| m.is_none()));
}

#[cfg(feature = "gpu")]
mod on_the_card {
    use super::*;
    use fluidcraft::sim::Sim;
    use fluidcraft::solver::Mean;

    /// The graphics card has the same means as the processor on every level, whatever number of steps it takes at a time, and takes them
    /// along when a box moves.
    #[test]
    fn the_graphics_card_has_the_same_means() {
        for (collision, regions) in COLLISIONS.into_iter().flat_map(|c| [&BOXES[..0], &BOXES[..1], &BOXES].map(|b| (c, b))) {
            let run = |precision, gpu| {
                let mut r = stream(collision, precision, regions, true, unrest);
                r.keep_means(WHEN);
                let mut sim = Sim::with_levels(r, gpu).expect("a graphics card");
                assert_eq!(sim.is_gpu(), gpu);
                for steps in [25, 8, 17] {
                    sim.advance(steps);
                }
                if !regions.is_empty() {
                    assert_eq!(sim.regrid(&moved(regions.len())).unwrap().changed, vec![true; regions.len()], "not all boxes have moved");
                }
                sim.advance(41);
                let of = |s: &Solver| (s.flags.clone(), s.looks(), (0..s.grid.n()).map(|i| s.mean(i).unwrap()).collect::<Vec<Mean>>());
                sim.levels().levels.iter().map(|l| of(&l.solver)).collect::<Vec<_>>()
            };
            let double = run(Precision::Double, false);
            for precision in [Precision::Single, Precision::Double] {
                if precision == Precision::Double && !fluidcraft::preflight::gpu_has_f64() {
                    continue;
                }
                let (cpu, gpu) = (run(precision, false), run(precision, true));
                for (l, ((a, b), c)) in cpu.iter().zip(&gpu).zip(&double).enumerate() {
                    let what = format!("{collision:?}, {precision:?}, level {l} of {}", regions.len());
                    assert_eq!((&a.0, a.1), (&b.0, (9, 30)), "{what}");
                    let far = |x: &Vec<Mean>, y: &Vec<Mean>| {
                        let two = |x: &Mean, y: &Mean| {
                            let u = (0..3).map(|k| (x.velocity[k] - y.velocity[k]).abs() / FAST).chain([(x.density - y.density).abs()]).fold(0.0, f64::max);
                            let together = (0..6).map(|k| (x.swings[k] - y.swings[k]).abs() / (FAST * FAST)).chain([(x.density_swings - y.density_swings).abs() / FAST]).fold(0.0, f64::max);
                            [u, together]
                        };
                        (0..a.0.len()).filter(|&i| a.0[i] == FLUID).map(|i| two(&x[i], &y[i])).fold([0.0f64; 2], |m, v| [m[0].max(v[0]), m[1].max(v[1])])
                    };
                    let (apart, own) = (far(&a.2, &b.2), far(&a.2, &c.2));
                    println!("{what}: the means are {:.1e} apart and the swings {:.1e} (from rounding {:.1e} and {:.1e})", apart[0], apart[1], own[0], own[1]);
                    assert!((0..2).all(|k| apart[k] < 3e-5 + 4.0 * own[k]), "{what}: {apart:?} apart, {own:?} from rounding");
                }
            }
        }
    }
}
