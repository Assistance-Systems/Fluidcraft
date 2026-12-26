// SPDX-License-Identifier: AGPL-3.0-or-later
//! Finer boxes that stand on a side of the domain (its ground, a wall, a mirror), against exact solutions and against
//! the same flow on one grid.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Cuboid, Grid, V3};
use fluidcraft::refine::{Adapt, Criterion, Refined, Region};
use fluidcraft::solver::{Act, Action, Collision, Face, ForceZone, Obstacle, Setup, Solver, FLUID};
use fluidcraft_case::setup::ZoneShape;

const COLLISIONS: [Collision; 2] = [Collision::Trt, Collision::Cumulant];
/// The viscosity on the coarsest grid at which a wall lies half a cell out in the cumulant collision too, on the grid
/// that is twice as fine.
const NU: f64 = 0.0625;

/// A domain of `dims` cells of the size 1 whose lowest corner is at the origin.
fn setup(dims: [usize; 3], faces: [[Face; 2]; 3], nu: f64, collision: Collision, velocity: impl Fn(V3) -> V3 + Send + Sync + 'static) -> Setup {
    Setup {
        grid: Grid::new(dims, [0.5; 3], 1.0),
        collision,
        faces,
        nu,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(velocity),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Precision::Double,
    }
}

/// How far the velocity in the fluid cells of level `l` is from `exact` at most.
fn off(r: &Refined, l: usize, exact: &dyn Fn(V3) -> V3) -> f64 {
    let s = &r.levels[l].solver;
    let g = s.grid;
    let one = |i: usize| {
        let c = g.coords3(i);
        let (u, e) = (s.moments64(i).1, exact(g.center(c[0], c[1], c[2])));
        (0..3).map(|a| (u[a] - e[a]).abs()).fold(0.0, f64::max)
    };
    (0..g.n()).filter(|&i| s.flags[i] == FLUID).map(one).fold(0.0, f64::max)
}

/// A flow that shears evenly between a wall and a side that slides stays what it is where a box, and a box in that, stands
/// on the wall, whichever side the wall is on: every difference that couples the levels is exact in it but for the square
/// of the speed.
#[test]
fn an_even_shear_goes_on_through_boxes_on_a_wall() {
    let u = 0.005;
    for collision in COLLISIONS {
        for low in [true, false] {
            // from 0 at the wall's plane, a cell inside, to `u` at the middle of the last cells
            let height = move |p: V3| if low { p[2] - 1.0 } else { 13.0 - p[2] };
            let exact = move |p: V3| [u * height(p) / 12.5, 0.0, 0.0];
            let z = if low { [Face::Wall, Face::Velocity] } else { [Face::Velocity, Face::Wall] };
            let base = setup([20, 12, 14], [[Face::Periodic; 2], [Face::Periodic; 2], z], NU, collision, exact);
            let (first, second) = if low { ([1, 9], [1, 11]) } else { ([5, 13], [6, 16]) };
            let regions = [Region { lo: [4, 2, first[0]], hi: [16, 10, first[1]] }, Region { lo: [4, 4, second[0]], hi: [16, 12, second[1]] }];
            let mut r = Refined::new(base, &regions, || Box::new(exact)).unwrap();
            // the walls of all levels lie in the same plane
            for lv in &r.levels {
                let g = lv.solver.grid;
                let plane = if low { g.origin[2] + 0.5 * g.dx } else { g.origin[2] + (g.dims()[2] as f64 - 1.5) * g.dx };
                assert!((plane - if low { 1.0 } else { 13.0 }).abs() < 1e-12, "{plane}");
            }
            for _ in 0..600 {
                r.step();
            }
            for l in 0..3 {
                let off = off(&r, l, &exact) / u;
                println!("{collision:?}, the wall {}, level {l}: {off:.1e}", if low { "under it" } else { "over it" });
                assert!(off < 2e-4, "{collision:?}, level {l}: {off}");
            }
        }
    }
}

/// The flow a steady push drives between two walls keeps its parabola where a box stands on one of them, on both, and in a
/// corner. With straight lines between the cells of the coarse grid the edges of the box took 4 to 6 % of it.
#[test]
fn a_channel_keeps_its_parabola_through_boxes_on_its_walls() {
    // 12 cells between the planes, and 0.01 in the middle
    let (h, u) = (12.0, 0.01);
    let push = 8.0 * NU * u / (h * h);
    let exact = move |p: V3| [4.0 * u * (p[2] - 1.0) * (13.0 - p[2]) / (h * h), 0.0, 0.0];
    let flat = [Face::Periodic; 2];
    for collision in COLLISIONS {
        // how far it is off in the end, on each grid
        let run = |y: [Face; 2], regions: &[Region]| {
            let base = setup([20, 10, 14], [flat, y, [Face::Wall; 2]], NU, collision, exact);
            let mut r = Refined::new(base, regions, || Box::new(exact)).unwrap();
            let everywhere = ZoneShape::Box { min: [-1e3; 3], max: [1e3; 3] };
            let act = Act { push: [push, 0.0, 0.0], ..Act::default() };
            r.set_zones(vec![ForceZone { name: "Push".into(), shape: everywhere, action: Action::Law(Box::new(move |_, _| act)), through: true }]);
            for _ in 0..2000 {
                r.step();
            }
            (0..r.levels.len()).map(|l| off(&r, l, &exact) / u).collect::<Vec<f64>>()
        };
        let alone = run(flat, &[])[0];
        for (what, y, lo, hi) in [
            ("in the middle", flat, [4, 2, 4], [16, 8, 10]),
            ("on one wall", flat, [4, 2, 1], [16, 8, 8]),
            ("on both", flat, [4, 2, 1], [16, 8, 13]),
            ("on a wall and a mirror", [Face::Symmetry; 2], [4, 0, 6], [16, 7, 13]),
        ] {
            let two = run(y, &[Region { lo, hi }]);
            println!("{collision:?} {what}: {:.1e} on the coarse grid, {:.1e} on the fine one, {alone:.1e} on the coarse grid alone", two[0], two[1]);
            assert!(two[0].max(two[1]) < alone + 3e-4, "{collision:?} {what}: {two:?}, {alone}");
        }
    }
}

/// Vortices between two mirrors die away as they should with a box that stands on one of them. When a tenth of their speed is
/// left it is within 2 %; with straight lines between the cells of the coarse grid it was 10 % off.
#[test]
fn vortices_die_away_beside_a_mirror_as_on_one_grid() {
    let (u, nu, n) = (0.03, 0.02, 32usize);
    let k = std::f64::consts::TAU / n as f64;
    let flow = move |p: V3, t: f64| {
        let u = u * (-2.0 * nu * k * k * t).exp();
        [u * (k * p[0]).sin() * (k * p[2]).cos(), 0.0, -u * (k * p[0]).cos() * (k * p[2]).sin()]
    };
    let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Symmetry; 2]];
    let steps = 1500;
    for collision in COLLISIONS {
        let run = |regions: &[Region]| {
            let base = setup([n, 8, n / 2], faces, nu, collision, move |p| flow(p, 0.0));
            let mut r = Refined::new(base, regions, || Box::new(move |p| flow(p, 0.0))).unwrap();
            // the pressure that goes with them
            r.set_equilibrium(|p| (1.0 + 0.75 * u * u * ((2.0 * k * p[0]).cos() + (2.0 * k * p[2]).cos()), flow(p, 0.0)));
            for _ in 0..steps {
                r.step();
            }
            let left = flow([0.25 * n as f64, 0.0, 0.0], steps as f64)[0];
            (0..r.levels.len()).map(|l| off(&r, l, &|p| flow(p, steps as f64)) / left).fold(0.0, f64::max)
        };
        let one = run(&[]);
        for (what, z) in [("in the middle", [3, 12]), ("on the ground", [0, 8]), ("under the roof", [7, 16]), ("on both", [0, 16])] {
            let two = run(&[Region { lo: [6, 2, z[0]], hi: [26, 6, z[1]] }]);
            println!("{collision:?} {what}: {two:.1e}, on the coarse grid alone {one:.1e}");
            assert!(two < 1e-2, "{collision:?} {what}: {two}, {one}");
        }
    }
}

const U: f64 = 0.05;
/// Of the flow round the block. Slower than this the coarse grid needs no turbulence model.
const RE: f64 = 20.0;

/// The same speed everywhere.
fn even(_: V3) -> V3 {
    [U, 0.0, 0.0]
}

/// The parabola that a flow over a wall has when it does not change on its way, under a roof that holds nothing back.
fn film(p: V3) -> V3 {
    let z = p[2] / 5.0;
    [1.6 * U * z * (2.0 - z), 0.0, 0.0]
}

/// A wind that is `U` at the height of the block and falls off to the ground.
fn wind(p: V3) -> V3 {
    [U * (1.0 + 0.25 * p[2].max(0.02).ln()), 0.0, 0.0]
}

/// A tunnel 12 by 7 by 5 with a block of the size 1 on its ground 3.5 from the inlet, where `air` comes in, in cells of
/// `dx`; the ground's plane is at height 0.
fn block(dx: f64, nu: f64, ground: Face, collision: Collision, air: fn(V3) -> V3) -> Setup {
    let cells = |x: f64| (x / dx).round() as usize;
    let wall = usize::from(ground == Face::Wall);
    let origin = [-4.0 + 0.5 * dx, -3.5 + 0.5 * dx, (0.5 - wall as f64) * dx];
    Setup {
        grid: Grid::new([cells(12.0), cells(7.0), cells(5.0) + wall], origin, dx),
        collision,
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [ground, Face::Symmetry]],
        nu,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Cuboid { lo: [-0.5, -0.5, 0.0], hi: [0.5, 0.5, 1.0] }), measure: true }],
        velocity: Box::new(air),
        ramp_steps: 0,
        incompressible: true,
        // (it would smear the shear of what comes in)
        sponge: None,
        precision: Precision::Single,
    }
}

/// The block's tunnel with cells of 1/6 round it and of 1/3 in the rest, or of 1/12, 1/6 and 1/3.
fn nested(ground: Face, collision: Collision, levels: usize, air: fn(V3) -> V3, re: f64) -> Refined {
    let base = block(1.0 / 3.0, 3.0 * U / re, ground, collision, air);
    let floor = usize::from(ground == Face::Wall);
    // from 1.5 in front of the block to 3.2 behind it and 1.3 to its sides, 2 up; the finer one from 0.8 to 1 and 0.5 to
    // its sides, 1.7 up
    let mut regions = vec![Region { lo: [6, 5, floor], hi: [23, 16, floor + 6] }];
    if levels > 1 {
        regions.push(Region { lo: [4, 5, floor], hi: [21, 17, floor + 10] });
    }
    Refined::new(base, &regions, || Box::new(air)).unwrap()
}

/// A block on the ground, whether that slides along or holds the air, has the drag and the lift in the finer box that it
/// has when the whole tunnel is as fine, with a fraction of the cells. The flow that comes to it is one that the coarse
/// grid has as well as the fine one.
///
/// Over a wall the two-relaxation-time collision is the furthest off, in the lift, as it needs more cells there: on the coarse
/// grid alone the drag is 15 % off that on the fine one.
#[test]
#[cfg_attr(debug_assertions, ignore = "release only: cargo xtask validate lbm-refinement")]
fn a_block_on_the_ground_has_the_forces_of_one_grid() {
    let dx = 1.0 / 6.0;
    let coefficient = |f: f64| f / (0.5 * U * U / (dx * dx));
    let steps = (2.5 * 12.0 / dx / U) as usize;
    for (ground, collision, air, within) in [(Face::Symmetry, Collision::Trt, even as fn(V3) -> V3, 0.01), (Face::Wall, Collision::Cumulant, film, 0.01), (Face::Wall, Collision::Trt, film, 0.03)] {
        let mean = |step: &mut dyn FnMut() -> [f64; 3], steps: usize| {
            let last = steps / 5;
            let mut sum = [0.0; 3];
            for k in 0..steps {
                let f = step();
                if k + last >= steps {
                    (0..3).for_each(|a| sum[a] += f[a] / last as f64);
                }
            }
            sum.map(coefficient)
        };
        let mut s = Solver::new(block(dx, U / dx / RE, ground, collision, air));
        let one = mean(&mut || { s.step(); s.force }, steps);
        let mut r = nested(ground, collision, 1, air, RE);
        let two = mean(&mut || { r.step(); r.force }, steps / 2);
        let cells = r.cells().0;
        println!(
            "{ground:?}, {collision:?}: drag {:.4} and lift {:.4} in the box, {:.4} and {:.4} on one grid ({:+.2} % and {:+.2} %), with {cells} cells for {}",
            two[0], two[2], one[0], one[2], 100.0 * (two[0] / one[0] - 1.0), 100.0 * (two[2] - one[2]) / one[0], s.grid.n()
        );
        assert!((two[0] / one[0] - 1.0).abs() < within && ((two[2] - one[2]) / one[0]).abs() < within, "{ground:?}, {collision:?}: {two:?} {one:?}");
        assert!(3 * cells < s.grid.n(), "{cells} of {}", s.grid.n());
    }
}

/// The boxes that follow the flow stay on the ground, and a wind that the ground holds back all along does not draw them
/// out: they follow the wake of the block.
#[test]
fn boxes_that_follow_the_flow_leave_the_ground_s_own_shear_alone() {
    for ground in [Face::Wall, Face::Symmetry] {
        let mut r = nested(ground, Collision::Trt, 2, wind, 2000.0);
        let steps = (6.0 * 3.0 / U) as usize;
        let keep = r.levels[1..].iter().map(|lv| fluidcraft::refine::grid_bounds(&lv.solver.grid)).collect();
        let a = Adapt { criterion: Criterion::VelocityGradient, threshold: 0.12, u_ref: U, max_cells: 0, keep, clear: 6 };
        for _ in 0..4 {
            for _ in 0..steps / 4 {
                r.step();
            }
            r.regrid(&a).unwrap();
        }
        let floor = usize::from(ground == Face::Wall);
        println!("{ground:?}: {:?} of {:?}, then {:?} of {:?}", r.levels[1].region.unwrap(), r.levels[0].solver.grid.dims(), r.levels[2].region.unwrap(), r.levels[1].solver.grid.dims());
        for lv in &r.levels[1..] {
            assert_eq!(lv.region.unwrap().lo[2], floor, "{ground:?}");
            let g = lv.solver.grid;
            let plane = g.origin[2] + (floor as f64 - 0.5) * g.dx;
            assert!(plane.abs() < 1e-12, "{ground:?}: {plane}");
        }
        // the smallest cells have the block and its wake, not the ground from side to side
        let (inner, d) = (r.levels[2].region.unwrap(), r.levels[1].solver.grid.dims());
        assert!(inner.lo[0] >= 2 && inner.lo[1] >= 8 && inner.hi[1] + 8 <= d[1], "{ground:?}: {inner:?} of {d:?}");
        for _ in 0..30 {
            r.step();
        }
        assert!(r.force.iter().all(|f| f.is_finite()) && r.force[0] > 0.0);
    }
}

/// A box that is too near a side to have room for its ghost layer, and one that leaves the domain, are refused; what stands
/// on the side is not.
#[test]
fn a_box_is_on_a_side_or_clear_of_it() {
    let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Velocity]];
    let fits = |lo: [usize; 3], hi: [usize; 3]| Refined::new(setup([24, 16, 16], faces, 0.05, Collision::Trt, |_| [U, 0.0, 0.0]), &[Region { lo, hi }], || Box::new(|_| [U, 0.0, 0.0])).is_ok();
    assert!(fits([4, 0, 1], [20, 16, 12]) && fits([2, 2, 3], [22, 14, 14]));
    // in the wall, a cell from the wall, from the mirrors, and from where the flow comes in and goes out
    for (lo, hi) in [([4, 4, 0], [20, 12, 12]), ([4, 4, 2], [20, 12, 12]), ([4, 1, 4], [20, 12, 12]), ([4, 4, 4], [20, 15, 12]), ([1, 4, 4], [20, 12, 12]), ([4, 4, 4], [23, 12, 12]), ([4, 4, 4], [20, 12, 15]), ([4, 4, 4], [20, 17, 12])] {
        assert!(!fits(lo, hi), "{lo:?} {hi:?}");
    }
}

/// The graphics card does the same.
#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::sim::Sim;

    #[test]
    fn boxes_on_the_ground_are_the_same_on_the_graphics_card() {
        for ground in [Face::Wall, Face::Symmetry] {
            for collision in COLLISIONS {
                for levels in [1, 2] {
                    let [mut cpu, mut gpu] = [false, true].map(|gpu| {
                        let mut s = Sim::with_levels(nested(ground, collision, levels, wind, RE), gpu).expect("GPU");
                        s.advance(60);
                        s
                    });
                    for (l, (a, b)) in cpu.levels().levels.iter().zip(&gpu.levels().levels).enumerate() {
                        let g = a.solver.grid;
                        let far = |i: usize| {
                            let (a, b) = (a.solver.moments64(i).1, b.solver.moments64(i).1);
                            (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max)
                        };
                        let off = (0..g.n()).filter(|&i| a.solver.flags[i] == FLUID).map(far).fold(0.0, f64::max) / U;
                        println!("{ground:?}, {collision:?}, level {l} of {levels}: {off:.1e}");
                        assert!(off < 2e-4, "{ground:?}, {collision:?}, level {l} of {levels}: {off}");
                    }
                }
            }
        }
    }
}
