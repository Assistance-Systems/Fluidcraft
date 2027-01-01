// SPDX-License-Identifier: AGPL-3.0-or-later
//! Walls that move (`src/solver/walls.rs`) against exact solutions and tabulated ones: a belt over a floor, a cylinder that
//! turns in another, the lid of a cavity; and the same where finer boxes stand on the wall that moves.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Cylinder, Grid, HalfSpace, Shape, Sphere, TriMesh, V3};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{Collision, Face, Motion, MovingSurface, MovingWalls, Obstacle, Setup, Solver, FLUID};

const COLLISIONS: [Collision; 2] = [Collision::Trt, Collision::Cumulant];
/// The viscosity at which a wall half a cell out lies there in the cumulant collision too.
const NU: f64 = 0.125;

/// A domain of `dims` cells of the size 1 whose lowest corner is at the origin, with fluid at rest.
fn setup(dims: [usize; 3], faces: [[Face; 2]; 3], nu: f64, collision: Collision, obstacles: Vec<Obstacle>) -> Setup {
    Setup {
        grid: Grid::new(dims, [0.5; 3], 1.0),
        collision,
        faces,
        nu,
        smagorinsky: None,
        obstacles,
        velocity: Box::new(|_| [0.0; 3]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Precision::Double,
    }
}

fn sliding(slide: V3) -> Motion {
    Motion { slide, ..Default::default() }
}

/// The largest difference of the velocity from `exact` in the fluid cells of `s`.
fn off(s: &Solver, exact: impl Fn(V3) -> V3) -> f64 {
    let g = s.grid;
    let one = |i: usize| {
        let c = g.coords3(i);
        let (u, e) = (s.moments64(i).1, exact(g.center(c[0], c[1], c[2])));
        (0..3).map(|a| (u[a] - e[a]).abs()).fold(0.0, f64::max)
    };
    (0..g.n()).filter(|&i| s.flags[i] == FLUID).map(one).fold(0.0, f64::max)
}

/// A side of the domain that slides takes the fluid with it, evenly less towards the wall at rest across from it, and what a
/// side has of a velocity across itself does nothing.
#[test]
fn a_side_that_slides_shears_the_fluid_evenly() {
    let u = 0.01;
    for collision in COLLISIONS {
        for side in [0, 1] {
            let mut walls = MovingWalls::default();
            walls.sides[2][side] = Some(sliding([u, -0.5 * u, 3.0 * u]));
            let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Wall; 2]];
            let mut s = Solver::with_moving_walls(setup([4, 4, 12], faces, NU, collision, vec![]), &walls);
            for _ in 0..6000 {
                s.step();
            }
            // the walls lie at 1 and at 11
            let share = |p: V3| if side == 1 { (p[2] - 1.0) / 10.0 } else { (11.0 - p[2]) / 10.0 };
            let err = off(&s, |p| [u * share(p), -0.5 * u * share(p), 0.0]);
            println!("belt, {collision:?}, side {side}: off by {:.1e} of its speed", err / u);
            assert!(err < 2e-5 * u, "{collision:?} side {side}: {err:e}");
        }
    }
}

/// The same between two solids whose surfaces lie anywhere between the cells: the profile is as straight, and each is pulled
/// on by the viscosity times the shear, one way and the other.
#[test]
fn a_solid_that_slides_is_held_back_by_what_it_drags() {
    let u = 0.01;
    for (low, high) in [(1.8, 11.3), (1.3, 10.6)] {
        let solids = vec![
            Obstacle { shape: Box::new(HalfSpace { n: [0.0, 0.0, -1.0], d: -low }), measure: false },
            Obstacle { shape: Box::new(HalfSpace { n: [0.0, 0.0, 1.0], d: high }), measure: true },
        ];
        let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Symmetry; 2]];
        let walls = MovingWalls { surfaces: vec![MovingSurface { obstacle: 1, surface: None, motion: sliding([u, 0.0, u]) }], ..Default::default() };
        let mut s = Solver::with_moving_walls(setup([4, 4, 13], faces, NU, Collision::Trt, solids), &walls);
        for _ in 0..6000 {
            s.step();
        }
        let err = off(&s, |p| [u * (p[2] - low) / (high - low), 0.0, 0.0]);
        let pull = -NU * u / (high - low) * 16.0;
        println!("sliding solid from {low} to {high}: off by {:.1e}, pulled by {:.6} of what it should be", err / u, s.force[0] / pull);
        assert!(err < 1e-3 * u, "{low}..{high}: {err:e}");
        assert!((s.force[0] / pull - 1.0).abs() < 1e-3, "{low}..{high}: {} for {pull}", s.force[0]);
    }
}

/// All the space outside a cylinder along z.
struct Around(Cylinder);

impl Shape for Around {
    fn inside(&self, p: V3) -> bool {
        (p[0] - self.0.cx).hypot(p[1] - self.0.cy) > self.0.r
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        // from the inside: the further crossing of the circle
        let (d, m) = ([b[0] - a[0], b[1] - a[1]], [a[0] - self.0.cx, a[1] - self.0.cy]);
        let (qa, qb) = (d[0] * d[0] + d[1] * d[1], m[0] * d[0] + m[1] * d[1]);
        let t = (-qb + (qb * qb - qa * (m[0] * m[0] + m[1] * m[1] - self.0.r * self.0.r)).sqrt()) / qa;
        (0.0..=1.0).contains(&t).then_some(t)
    }
    fn bounds(&self) -> (V3, V3) {
        ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3])
    }
}

/// A cylinder that turns in a wider one drags the fluid round as A r + B/r, and takes the torque 4πμω r₁²r₂²/(r₂² − r₁²)
/// per length (Couette 1890).
#[test]
fn a_cylinder_that_turns_in_another_drags_the_fluid_round() {
    let (r1, r2, middle) = (8.0, 17.0, 20.13);
    for collision in COLLISIONS {
        let omega = 0.02 / r1;
        let inner = Cylinder { cx: middle, cy: middle, r: r1 };
        let solids = vec![
            Obstacle { shape: Box::new(Around(Cylinder { cx: middle, cy: middle, r: r2 })), measure: false },
            Obstacle { shape: Box::new(inner), measure: true },
        ];
        let faces = [[Face::Periodic; 2]; 3];
        let turning = Motion { turn: [0.0, 0.0, omega], about: [middle, middle, 7.0], ..Default::default() };
        let walls = MovingWalls { surfaces: vec![MovingSurface { obstacle: 1, surface: None, motion: turning }], ..Default::default() };
        let mut s = Solver::with_moving_walls(setup([40, 40, 3], faces, NU, collision, solids), &walls);
        s.moment_ref = [middle, middle, 0.0];
        for _ in 0..4000 {
            s.step();
        }
        let (a, b) = (-omega * r1 * r1 / (r2 * r2 - r1 * r1), omega * r1 * r1 * r2 * r2 / (r2 * r2 - r1 * r1));
        let err = off(&s, |p| {
            let (x, y) = (p[0] - middle, p[1] - middle);
            let w = a + b / (x * x + y * y);
            [-w * y, w * x, 0.0]
        });
        let torque = -4.0 * std::f64::consts::PI * NU * b * 3.0;
        println!("cylinder in a cylinder, {collision:?}: off by {:.2e} of the wall's speed, torque {:.4} of what it should be, force {:?}", err / (omega * r1), s.torque[2] / torque, s.force);
        assert!(err < 0.01 * omega * r1, "{collision:?}: {err:e}");
        assert!((s.torque[2] / torque - 1.0).abs() < 0.01, "{collision:?}: {} for {torque}", s.torque[2]);
        // (the axis lies between the cells, as they come)
        assert!(s.force.iter().all(|f| f.abs() < 2e-3 * (torque / r1).abs()), "it is not pushed anywhere: {:?}", s.force);
    }
}

/// The flow a lid drags round in a square cavity at Re 100: the velocity on the line through its middle that Ghia, Ghia &
/// Shin (1982, J. Comput. Phys. 48, 387–411, table I) computed.
#[test]
fn a_lid_stirs_the_cavity_under_it() {
    const GHIA: [(f64, f64); 15] = [
        (0.0547, -0.03717),
        (0.0625, -0.04192),
        (0.0703, -0.04775),
        (0.1016, -0.06434),
        (0.1719, -0.10150),
        (0.2813, -0.15662),
        (0.4531, -0.21090),
        (0.5000, -0.20581),
        (0.6172, -0.13641),
        (0.7344, 0.00332),
        (0.8516, 0.23151),
        (0.9531, 0.68717),
        (0.9609, 0.73722),
        (0.9688, 0.78871),
        (0.9766, 0.84123),
    ];
    let (n, u) = (64usize, 0.1);
    let mut walls = MovingWalls::default();
    walls.sides[2][1] = Some(sliding([u, 0.0, 0.0]));
    let faces = [[Face::Wall; 2], [Face::Periodic; 2], [Face::Wall; 2]];
    let mut s = Solver::with_moving_walls(setup([n + 2, 1, n + 2], faces, u * n as f64 / 100.0, Collision::Trt, vec![]), &walls);
    let mass = |s: &Solver| (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).map(|i| s.moments64(i).0 - 1.0).sum::<f64>();
    let before = mass(&s);
    for _ in 0..16_000 {
        s.step();
    }
    // the cavity goes from 1 to n + 1, and its middle lies between two cells
    let at = |k: usize| 0.5 * (s.moments64(s.grid.idx(n / 2, 0, k)).1[0] + s.moments64(s.grid.idx(n / 2 + 1, 0, k)).1[0]) / u;
    let mut worst: f64 = 0.0;
    for (z, was) in GHIA {
        let x = 0.5 + z * n as f64;
        let k = x.floor() as usize;
        let is = at(k) + (x - k as f64) * (at(k + 1) - at(k));
        worst = worst.max((is - was).abs());
    }
    println!("cavity: at most {worst:.4} of the lid's speed from the table, mass changed by {:.1e}", mass(&s) - before);
    assert!(worst < 0.01, "{worst}");
    assert!((mass(&s) - before).abs() < 1e-9, "the lid neither gives nor takes fluid");
}

/// A stream over a ground that goes along with it stays even, through finer boxes that stand on the ground too; and a belt
/// shears the fluid evenly through boxes that stand on it.
#[test]
fn boxes_stand_on_a_wall_that_moves() {
    let u = 0.005;
    for collision in COLLISIONS {
        let regions = [Region { lo: [4, 2, 1], hi: [16, 10, 9] }, Region { lo: [4, 4, 1], hi: [16, 12, 11] }];
        let grid = Grid::new([20, 12, 14], [0.5; 3], 1.0);
        let base = |faces, velocity: fn(V3) -> V3| Setup { grid, velocity: Box::new(velocity), ..setup([20, 12, 14], faces, NU, collision, vec![]) };
        let mut walls = MovingWalls::default();
        walls.sides[2][0] = Some(sliding([u, 0.0, 0.0]));

        let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]];
        let mut r = Refined::with_moving_walls(base(faces, |_| [0.005, 0.0, 0.0]), &regions, || Box::new(|_| [0.005, 0.0, 0.0]), &walls).unwrap();
        for _ in 0..200 {
            r.step();
        }
        let err = r.levels.iter().map(|l| off(&l.solver, |_| [u, 0.0, 0.0])).fold(0.0, f64::max);
        println!("stream over a ground that goes along, {collision:?}: off by {:.1e} of its speed", err / u);
        // (what a wall's velocity is off in single precision, which it is kept in)
        assert!(err < 1e-7 * u, "{collision:?}: {err:e}");

        let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Wall; 2]];
        let shear = |p: V3| [0.005 * (13.0 - p[2]) / 12.0, 0.0, 0.0];
        let mut r = Refined::with_moving_walls(base(faces, shear), &regions, || Box::new(shear), &walls).unwrap();
        for _ in 0..400 {
            r.step();
        }
        let err = r.levels.iter().map(|l| off(&l.solver, shear)).fold(0.0, f64::max);
        println!("belt with boxes on it, {collision:?}: off by {:.1e} of its speed", err / u);
        assert!(err < 1e-4 * u, "{collision:?}: {err:e}");
    }
}

/// A ball that turns over a floor that slides and turns, as a wheel over a road would, in a stream; the walls come up to
/// their speed over the first 40 steps. With `regions` of finer cells on the floor round the ball.
fn a_ball_over_a_floor(collision: Collision, precision: Precision, regions: &[Region]) -> Refined {
    let u = 0.02;
    let (middle, faces) = ([10.3, 8.1, 5.2], [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]]);
    let ball = Obstacle { shape: Box::new(Sphere { c: middle, r: 2.4 }), measure: true };
    let mut walls = MovingWalls::default();
    walls.sides[2][0] = Some(Motion { slide: [u, 0.0, 0.0], turn: [0.0, 0.0, 0.05 * u], about: [9.0, 7.0, 0.0] });
    walls.surfaces.push(MovingSurface { obstacle: 0, surface: None, motion: Motion { slide: [0.0; 3], turn: [0.1 * u, 0.4 * u, 0.0], about: middle } });
    let stream = move |_: V3| [u, 0.0, 0.0];
    let base = Setup { velocity: Box::new(stream), ramp_steps: 40, incompressible: false, precision, ..setup([24, 16, 14], faces, 0.05, collision, vec![ball]) };
    Refined::with_moving_walls(base, regions, || Box::new(stream), &walls).unwrap()
}

/// Finer cells on the floor round the ball feel the same of it, as far as a ball five cells across can tell.
#[test]
fn a_ball_over_a_floor_is_pushed_as_hard_with_finer_cells_round_it() {
    for collision in COLLISIONS {
        let [one, finer] = [&[][..], &[Region { lo: [4, 2, 1], hi: [18, 14, 11] }]].map(|regions| {
            let mut r = a_ball_over_a_floor(collision, Precision::Single, regions);
            let steps = 300;
            let mut sum = [0.0; 3];
            for k in 0..steps {
                r.step();
                if k >= steps / 2 {
                    (0..3).for_each(|a| sum[a] += r.force[a] * 2.0 / steps as f64);
                }
            }
            // (in units of the finest cells, which are half as large in the box)
            sum.map(|f| f / 4f64.powi(regions.len() as i32))
        });
        println!("a ball over a floor, {collision:?}: force {one:?} on one grid and {finer:?} with a box");
        assert!((0..3).all(|a| (finer[a] - one[a]).abs() < 0.06 * one[0]), "{collision:?}: {one:?} and {finer:?}");
    }
}

/// A wheel along the y axis with the radius `r`, `half` to each side of `middle`.
fn wheel(middle: V3, r: f64, half: f64) -> TriMesh {
    let n = 60;
    let at = |k: usize, side: f64| {
        let (sin, cos) = (std::f64::consts::TAU * (k % n) as f64 / n as f64).sin_cos();
        [middle[0] + r * cos, middle[1] + side * half, middle[2] + r * sin]
    };
    let hub = |side: f64| [middle[0], middle[1] + side * half, middle[2]];
    let tris = (0..n).flat_map(|k| {
        let [a, b, c, d] = [at(k, -1.0), at(k + 1, -1.0), at(k + 1, 1.0), at(k, 1.0)];
        [[a, b, c], [a, c, d], [hub(-1.0), b, a], [hub(1.0), d, c]]
    });
    TriMesh::new(tris.collect())
}

/// Fluid that goes to and fro across a gap one cell wide comes to rest, with next to no viscosity too.
#[test]
fn fluid_in_a_gap_one_cell_wide_comes_to_rest() {
    for collision in COLLISIONS {
        let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Wall; 2]];
        let across = Setup { velocity: Box::new(|_| [0.0, 0.0, 0.02]), smagorinsky: Some(0.14), ..setup([4, 4, 3], faces, 1e-6, collision, vec![]) };
        let mut s = Solver::new(across);
        (0..40).for_each(|_| s.step());
        let left = off(&s, |_| [0.0; 3]) / 0.02;
        println!("across a gap one cell wide, {collision:?}: {left:.1e} of the speed left");
        assert!(left < 1e-4, "{collision:?}: {left:e}");
    }
}

/// A wheel that stands on the road, and one that rolls on it, in a fluid with next to no viscosity, with the law of the wall:
/// in the wedge between the two the walls are less than a cell apart. The air goes round the wheel, a little faster than the
/// stream, wherever the road cuts it.
#[test]
fn a_wheel_stands_and_rolls_on_the_road() {
    let (r, u, dims) = (6.0, 0.05, [50, 24, 22]);
    let run = |sinks: f64, rolls: bool, collision: Collision| {
        let middle = [17.3, 12.0, 1.0 + r - sinks];
        let mut walls = MovingWalls { law: true, ..Default::default() };
        if rolls {
            walls.sides[2][0] = Some(sliding([u, 0.0, 0.0]));
            walls.surfaces.push(MovingSurface { obstacle: 0, surface: None, motion: Motion { slide: [0.0; 3], turn: [0.0, -u / r, 0.0], about: middle } });
        }
        let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]];
        let on = Obstacle { shape: Box::new(wheel(middle, r, 2.75)), measure: true };
        let stream = Setup { velocity: Box::new(move |_| [u, 0.0, 0.0]), smagorinsky: Some(0.14), ..setup(dims, faces, 2.0 * r * u / 1e6, collision, vec![on]) };
        let mut s = Solver::with_moving_walls(stream, &walls);
        let mut most = 0.0f64;
        for k in 1..=300 {
            s.step();
            if k % 20 == 0 {
                let speed = |i: usize| s.moments64(i).1.iter().map(|v| v * v).sum::<f64>().sqrt();
                // (not a number: not less than any)
                most = (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).map(speed).fold(most, |m, v| if v < m { m } else { v });
            }
        }
        most / u
    };
    for (sinks, rolls, collision) in [(0.0, true, Collision::Cumulant), (0.3, false, Collision::Cumulant), (0.7, true, Collision::Trt)] {
        let most = run(sinks, rolls, collision);
        println!("a wheel {sinks} cells into the road, rolls: {rolls}, {collision:?}: at most {most:.2} of the stream's speed");
        assert!(most < 2.3, "{sinks} {rolls} {collision:?}: {most}");
    }
}

/// The graphics card moves the walls as the processor does, while they come up to their speed and after that.
#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::sim::Sim;

    /// Run the ball over the floor in both: the velocities may be `most` of the stream apart, and so may the forces, of the
    /// largest of them.
    fn compare(collision: Collision, precision: Precision, regions: &[Region], most: f64) {
        let what = format!("{collision:?}, {precision:?}, {} levels", 1 + regions.len());
        let [mut cpu, mut gpu] = [false, true].map(|gpu| Sim::with_levels(a_ball_over_a_floor(collision, precision, regions), gpu).expect("a graphics card"));
        assert!(gpu.is_gpu());
        // Against the force at full speed: while the walls come up to it there is next to none, 1/250 of it in the first steps, and
        // single precision rounds as much there as later. A driver that adds in another order (Mesa 26.2) was 1.2e-4 of those
        // first forces off, with the fluid 3e-6 of the stream apart. A ramp that is a step late is 1e-2 off after the next 40.
        let steps = [15, 40, 65];
        let [a, b] = [&mut cpu, &mut gpu].map(|s| steps.map(|n| s.advance(n)));
        let size = a.iter().flatten().fold(0.0f64, |s, f| s.max(f.abs()));
        for (n, (a, b)) in steps.iter().zip(a.iter().zip(&b)) {
            let apart = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
            println!("{what}: over {n} steps the forces are {:.1e} apart", apart / size);
            assert!(apart < most * size, "{what}: {a:?} and {b:?}");
        }
        for (l, (a, b)) in cpu.levels().levels.iter().zip(&gpu.levels().levels).enumerate() {
            let (a, b) = (&a.solver, &b.solver);
            let far = |i: usize| (0..3).map(|k| (a.moments64(i).1[k] - b.moments64(i).1[k]).abs()).fold(0.0, f64::max);
            let apart = (0..a.grid.n()).filter(|&i| a.flags[i] == FLUID).map(far).fold(0.0, f64::max) / 0.02;
            println!("{what}: on level {l} the velocities are {apart:.1e} of the stream apart");
            assert!(apart < most, "{what}, level {l}: {apart:e}");
        }
    }

    #[test]
    fn the_graphics_card_moves_them_as_the_processor_does() {
        let boxes = [Region { lo: [4, 2, 1], hi: [18, 14, 11] }, Region { lo: [6, 6, 1], hi: [24, 20, 18] }];
        for collision in COLLISIONS {
            for regions in [&boxes[..0], &boxes[..1], &boxes] {
                compare(collision, Precision::Single, regions, 1e-4);
                if fluidcraft::preflight::gpu_has_f64() {
                    // (the walls come up to their speed in single precision in both)
                    compare(collision, Precision::Double, regions, 1e-6);
                }
            }
        }
    }
}
