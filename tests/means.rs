// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow over time: its mean in every cell, and how it swings about that (`src/solver/means.rs`).
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, V3};
use fluidcraft::refine::{Adapt, Criterion, Refined, Region};
use fluidcraft::solver::{Collision, Face, Looks, MovingWalls, Setup, Solver, FLUID};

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

fn stream(collision: Collision, precision: Precision, regions: &[Region], start: impl Fn(V3) -> V3 + Sync) -> Refined {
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
        let mut r = stream(collision, Precision::Single, regions, unrest);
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
    let mut r = stream(Collision::Cumulant, Precision::Single, &BOXES[..1], |_| steady);
    r.keep_means(Looks { from: 1, every: 1 });
    (0..50).for_each(|_| r.step());
    for s in r.levels.iter().map(|l| &l.solver) {
        assert_eq!(s.looks(), (50, 1));
        for m in fluid(s).map(|i| s.mean(i).unwrap()) {
            assert!((0..3).all(|k| (m.velocity[k] - steady[k]).abs() < 1e-6) && (m.density - 1.0).abs() < 1e-6, "{m:?}");
            assert!(m.swings.iter().chain([&m.density_swings]).all(|v| v.abs() < 1e-12), "{m:?}");
        }
    }
}

/// The box goes two cells along the stream, and the one in it with it.
fn moved(boxes: usize) -> Adapt {
    let keep = [([5.0, 2.0, 2.0], [13.0, 9.0, 9.0]), ([6.0, 2.5, 2.5], [11.0, 7.0, 7.0])];
    Adapt { criterion: Criterion::Vorticity, threshold: 1e9, u_ref: FAST, max_cells: 0, keep: keep[..boxes].to_vec(), clear: 2 }
}

/// Where a box goes, its cells take the means along: those that it had, and what the cell had that they are in now.
#[test]
fn a_box_that_moves_takes_them_along() {
    let mut r = stream(Collision::Trt, Precision::Single, &BOXES[..1], unrest);
    r.keep_means(WHEN);
    (0..60).for_each(|_| r.step());
    let of = |r: &Refined, l: usize| {
        let s = &r.levels[l].solver;
        fluid(s).map(|i| (s.grid.coords3(i), i)).map(|(c, i)| (s.grid.center(c[0], c[1], c[2]).map(|x| (4.0 * x).round() as i64), s.mean(i).unwrap())).collect::<std::collections::BTreeMap<_, _>>()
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
