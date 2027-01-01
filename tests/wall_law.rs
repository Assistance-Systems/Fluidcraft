// SPDX-License-Identifier: AGPL-3.0-or-later
//! Walls that take the friction of the law of the wall (`src/solver/wall_law.rs`): streams along walls at every slant, and
//! turbulent channels and pipes.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, Shape, Sphere, TriMesh, V3};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{Act, Action, Collision, Face, ForceZone, MovingWalls, Obstacle, RoughSurface, Setup, Solver, FLUID};
use fluidcraft_case::roughness::WallRoughness;
use fluidcraft_case::setup::ZoneShape;

const COLLISIONS: [Collision; 2] = [Collision::Trt, Collision::Cumulant];

/// The friction velocity of a flow with the speed `u` at the distance `y` from a wall that is as rough as one with grains of
/// sand `sand` high, all of them far larger than ν/u_τ: u⁺ = ln(y/k_s)/κ + 8.5 (Nikuradse 1933).
fn over_sand(u: f64, y: f64, sand: f64) -> f64 {
    u / ((y / sand).ln() / 0.41 + 8.5)
}

/// The same from a smooth wall: Reichardt's law.
fn friction_velocity(u: f64, y: f64, nu: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, u.max((u * nu / y).sqrt() * 1.1));
    for _ in 0..60 {
        let friction = 0.5 * (lo + hi);
        let yp = y * friction / nu;
        let up = (0.41 * yp).ln_1p() / 0.41 + 7.8 * (1.0 - (-yp / 11.0).exp() - yp / 11.0 * (-0.33 * yp).exp());
        if up * friction < u {
            lo = friction;
        } else {
            hi = friction;
        }
    }
    hi
}

/// Solid but for even gaps at a slant along x or y (`axis`), that come back to themselves in a box with the height `every`:
/// the fluid is less than `gap` above the lines z = slope x + low + n every.
#[derive(Clone, Copy)]
struct Gaps {
    axis: usize,
    slope: f64,
    low: f64,
    gap: f64,
    every: f64,
}

impl Gaps {
    /// How far above the line below it a point is.
    fn above(&self, p: V3) -> f64 {
        (p[2] - self.slope * p[self.axis] - self.low).rem_euclid(self.every)
    }
}

impl Shape for Gaps {
    fn inside(&self, p: V3) -> bool {
        self.above(p) >= self.gap
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        let (h, rises) = (self.above(a), b[2] - a[2] - self.slope * (b[self.axis] - a[self.axis]));
        let t = if rises < 0.0 { h / -rises } else { (self.gap - h) / rises };
        (0.0..=1.0).contains(&t).then_some(t)
    }
    fn hit_normal(&self, _: V3, _: V3) -> Option<V3> {
        let long = self.slope.hypot(1.0);
        let mut n = [0.0, 0.0, 1.0 / long];
        n[self.axis] = -self.slope / long;
        Some(n)
    }
    fn bounds(&self) -> (V3, V3) {
        ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3])
    }
}

/// A stream between walls at a slant goes on evenly, whichever way it goes over the steps that the cells make of them, but for
/// what the law's friction slows down beside them. A wall that holds the fluid stops what is there. Where the cells make no
/// steps, the stream gives off the friction of the law.
#[test]
fn a_stream_along_a_wall_at_a_slant_goes_on_as_it_came_in() {
    let (speed, nu) = (0.05, 2e-6);
    let law = friction_velocity(speed, 2.5, nu);
    for collision in COLLISIONS {
        // so far up, on so far along
        for (rise, run, wide, high, gap) in [(0, 1, 16, 16, 9.0), (1, 4, 48, 12, 8.0), (1, 2, 28, 14, 9.0), (1, 1, 18, 18, 11.0), (5, 2, 16, 40, 22.0)] {
            let slope = f64::from(rise) / f64::from(run);
            let (s, c) = slope.atan().sin_cos();
            // the stream's direction along the wall: up the slope, or turned from that
            let flows = |turned: f64, law: bool| {
                let (across, up) = turned.to_radians().sin_cos();
                let along = [up * c, across, up * s];
                let setup = Setup {
                    grid: Grid::new([wide, 4, high], [0.0; 3], 1.0),
                    collision,
                    faces: [[Face::Periodic; 2]; 3],
                    nu,
                    smagorinsky: Some(0.14),
                    obstacles: vec![Obstacle { shape: Box::new(Gaps { axis: 0, slope, low: 1.3, gap, every: high as f64 }), measure: true }],
                    velocity: Box::new(move |_| along.map(|v| v * speed)),
                    ramp_steps: 0,
                    incompressible: false,
                    sponge: None,
                    precision: Precision::Double,
                };
                let mut s = Solver::with_moving_walls(setup, &MovingWalls { law, ..Default::default() });
                let mut force = 0.0;
                for step in 0..200 {
                    s.step();
                    if step >= 150 {
                        force += (0..3).map(|a| s.force[a] * along[a]).sum::<f64>() / 50.0;
                    }
                }
                let off = (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).map(|i| {
                    let u = s.moments64(i).1;
                    (0..3).map(|a| (u[a] - along[a] * speed).abs()).fold(0.0, f64::max) / speed
                });
                (off.fold(0.0, f64::max), force)
            };
            let what = format!("{collision:?}, walls that rise {rise} on {run}");
            for turned in [0.0, 35.0, 60.0, 80.0, 90.0] {
                let (off, force) = flows(turned, true);
                // over the area of both walls
                let friction = (force / (2.0 * 4.0 * wide as f64 / c)).sqrt() / law;
                println!("{what}, a stream turned {turned} degrees: off by {off:.4}, its friction velocity {friction:.4} of the law's");
                assert!(off < 0.06, "{what}, a stream turned {turned} degrees: {off}");
                if rise == 0 {
                    assert!((friction - 1.0).abs() < 0.02, "{what}, a stream turned {turned} degrees: {friction}");
                }
            }
            let (off, _) = flows(0.0, false);
            println!("{what} and hold the fluid: off by {off:.2}");
            assert!(off > 0.3, "{what}: {off}");
        }
    }
}

/// A long block with walls that lean over the ground by `lean` cells a cell upwards, `h` high and with its foot at `x`.
fn a_leaning_block(x: f64, lean: f64, h: f64) -> TriMesh {
    let corners = [[x, 0.5], [x + 6.0, 0.5], [x + 6.0 + lean * h, 0.5 + h], [x - lean * h, 0.5 + h]];
    let at = |k: usize, side: usize| -> V3 { [corners[k % 4][0], [-3.0, 5.0][side], corners[k % 4][1]] };
    let mut tris: Vec<[V3; 3]> = (0..4).flat_map(|k| [[at(k, 0), at(k + 1, 0), at(k + 1, 1)], [at(k, 0), at(k + 1, 1), at(k, 1)]]).collect();
    tris.extend([[at(0, 0), at(2, 0), at(1, 0)], [at(0, 0), at(3, 0), at(2, 0)], [at(0, 1), at(1, 1), at(2, 1)], [at(0, 1), at(2, 1), at(3, 1)]]);
    TriMesh::new(tris)
}

/// A stream against a wall that leans over the ground. In some places the cell at its foot has the ground below it and the wall
/// both before and above it, so there is no wall to go along. The fluid in it must not go into the wall faster and faster.
#[test]
fn what_is_shut_in_at_the_foot_of_a_wall_is_held() {
    let u = 0.05;
    for collision in COLLISIONS {
        let mut most = 0.0f64;
        for (lean, x) in [(0.1, 13.13), (0.15, 13.1), (0.2, 13.23), (0.3, 14.16), (0.3, 14.33)] {
            let on = Obstacle { shape: Box::new(a_leaning_block(x, lean, 6.0)), measure: true };
            let mut s = Solver::with_moving_walls(
                Setup {
                    collision,
                    grid: Grid::new([44, 2, 20], [0.0; 3], 1.0),
                    faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]],
                    nu: 12.0 * u / 1e6,
                    smagorinsky: Some(0.14),
                    obstacles: vec![on],
                    velocity: Box::new(move |_| [u, 0.0, 0.0]),
                    ramp_steps: 0,
                    incompressible: true,
                    sponge: None,
                    precision: Precision::Single,
                },
                &MovingWalls { law: true, ..Default::default() },
            );
            for k in 1..=200 {
                s.step();
                if k % 20 == 0 {
                    let speed = |i: usize| s.moments64(i).1.iter().map(|v| v * v).sum::<f64>().sqrt() / u;
                    // (not a number: not less than any)
                    most = (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).map(speed).fold(most, |m, v| if v < m { m } else { v });
                }
            }
        }
        println!("{collision:?}: round walls that lean over the ground the fluid goes at most at {most:.2} of the stream's speed");
        assert!(most < 3.0, "{collision:?}: {most}");
    }
}

/// Rough walls take more from a stream than smooth ones: sand what Nikuradse measured, and land what its roughness length says,
/// also where the sand it stands for is far higher than a cell.
#[test]
fn a_stream_gives_off_more_to_rough_walls() {
    let (speed, nu, wide) = (0.05, 2e-6, 12);
    let smooth = friction_velocity(speed, 2.5, nu);
    let sand = [0.1, 0.5].map(|k| (WallRoughness::sand_grain(k), over_sand(speed, 2.5, k)));
    // u = u_τ ln(1 + y/z₀)/κ
    let land = [0.05, 0.3].map(|z| (WallRoughness::roughness_length(z), 0.41 * speed / (1.0f64 + 2.5 / z).ln()));
    for collision in COLLISIONS {
        for (roughness, law) in sand.into_iter().chain(land) {
            let setup = Setup {
                grid: Grid::new([wide, 4, 16], [0.0; 3], 1.0),
                collision,
                faces: [[Face::Periodic; 2]; 3],
                nu,
                smagorinsky: Some(0.14),
                obstacles: vec![Obstacle { shape: Box::new(Gaps { axis: 0, slope: 0.0, low: 1.3, gap: 9.0, every: 16.0 }), measure: true }],
                velocity: Box::new(move |_| [speed, 0.0, 0.0]),
                ramp_steps: 0,
                incompressible: false,
                sponge: None,
                precision: Precision::Double,
            };
            let rough = vec![RoughSurface { obstacle: 0, surface: None, roughness }];
            let mut s = Solver::with_moving_walls(setup, &MovingWalls { law: true, rough, ..Default::default() });
            // (soon, before the friction has slowed down what the law looks at)
            (0..20).for_each(|_| s.step());
            let friction = (s.force[0] / (2.0 * 4.0 * wide as f64)).sqrt();
            println!("{collision:?}, {roughness:?}: a friction velocity {:.4} of the law's, and {:.2} of a smooth wall's", friction / law, friction / smooth);
            assert!((friction / law - 1.0).abs() < 0.02 && friction > 1.2 * smooth, "{collision:?}, {roughness:?}: {friction}, the law {law}");
        }
    }
}

/// A stream over a floor goes on as evenly through finer boxes that stand on it as without them, but for the friction, which
/// slows down what is next to the floor.
#[test]
fn a_stream_goes_on_evenly_through_finer_boxes_on_a_wall() {
    let u = 0.05;
    let boxes = [Region { lo: [8, 3, 1], hi: [22, 9, 7] }, Region { lo: [8, 4, 1], hi: [22, 10, 7] }];
    for collision in COLLISIONS {
        for regions in [&boxes[..0], &boxes[..1], &boxes] {
            let base = Setup {
                grid: Grid::new([32, 12, 12], [0.5; 3], 1.0),
                collision,
                faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]],
                nu: 2e-6,
                smagorinsky: Some(0.14),
                obstacles: vec![],
                velocity: Box::new(move |_| [u, 0.0, 0.0]),
                ramp_steps: 0,
                incompressible: false,
                sponge: None,
                precision: Precision::Double,
            };
            let mut r = Refined::with_moving_walls(base, regions, || Box::new(move |_| [u, 0.0, 0.0]), &MovingWalls { law: true, ..Default::default() }).unwrap();
            for _ in 0..600 {
                r.step();
            }
            for (l, level) in r.levels.iter().enumerate() {
                let s = &level.solver;
                let [nx, ny, nz] = s.grid.dims();
                // by layers of cells: the least and the most along the wind, and the most across it, over that of the stream
                let layers: Vec<[f64; 3]> = (0..nz)
                    .map(|z| {
                        let cells = (0..nx * ny).map(|k| s.grid.idx(k % nx, k / nx, z)).filter(|&i| s.flags[i] == FLUID).map(|i| s.moments64(i).1);
                        let all = cells.fold([f64::MAX, 0.0f64, 0.0f64], |[lo, hi, a], v| [lo.min(v[0]), hi.max(v[0]), a.max(v[1].abs()).max(v[2].abs())]);
                        all.map(|v| v / u)
                    })
                    .filter(|l| l[1] > 0.0)
                    .collect();
                let what = format!("{collision:?}, {} levels, level {l}", r.levels.len());
                println!("{what}: {}", layers.iter().take(5).map(|[lo, hi, a]| format!("{lo:.3}-{hi:.3} ({a:.3})")).collect::<Vec<_>>().join("  "));
                for (k, [lo, hi, across]) in layers.into_iter().enumerate() {
                    let least = if k == 0 { 0.85 } else { 0.93 };
                    assert!(lo > least && hi < 1.06 && across < 0.03, "{what}, layer {k}: {lo} to {hi}, {across} across");
                }
            }
        }
    }
}

/// A ball that turns over a floor that slides, as a wheel over a road would, in a stream so fast that the walls take the
/// friction of the law; they come up to their speed over the first 40 steps. Both may be `rough`: the floor, and the ball.
/// Behind it are two boxes with edges anywhere in the cells, whose links go through them; the forces on one of them count.
#[cfg(feature = "gpu")]
fn a_ball_over_a_floor(collision: Collision, precision: Precision, regions: &[Region], rough: Option<[WallRoughness; 2]>) -> Refined {
    use fluidcraft::geometry::Cuboid;
    use fluidcraft::solver::{Motion, MovingSurface};
    let u = 0.02;
    let middle = [10.3, 8.1, 5.2];
    let mut walls = MovingWalls { law: true, ..Default::default() };
    walls.sides[2][0] = Some(Motion { slide: [0.5 * u, 0.0, 0.0], turn: [0.0, 0.0, 0.05 * u], about: [9.0, 7.0, 0.0] });
    walls.surfaces.push(MovingSurface { obstacle: 0, surface: None, motion: Motion { slide: [0.0; 3], turn: [0.1 * u, 0.2 * u, 0.0], about: middle } });
    if let Some([floor, ball]) = rough {
        walls.rough_sides[2][0] = Some(floor);
        walls.rough.push(RoughSurface { obstacle: 0, surface: None, roughness: ball });
    }
    let stream = move |_| [u, 0.0, 0.0];
    let ball = Obstacle { shape: Box::new(Sphere { c: middle, r: 2.4 }), measure: true };
    let of = |lo, hi, measure| Obstacle { shape: Box::new(Cuboid { lo, hi }), measure };
    let base = Setup {
        grid: Grid::new([24, 16, 14], [0.5; 3], 1.0),
        collision,
        faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]],
        nu: 2e-5,
        smagorinsky: Some(0.14),
        obstacles: vec![ball, of([13.2, 5.8, -1.0], [15.0, 8.2, 3.4], true), of([13.3, 9.4, -1.0], [14.9, 11.1, 4.7], false)],
        velocity: Box::new(stream),
        ramp_steps: 40,
        incompressible: false,
        sponge: None,
        precision,
    };
    Refined::with_moving_walls(base, regions, || Box::new(stream), &walls).unwrap()
}

/// How fast the fluid goes along the walls of a ball goes along with a box of finer cells round it that moves: the ball is
/// pushed in the next step as if the box had stayed.
#[test]
fn a_box_that_moves_keeps_how_fast_the_fluid_goes_along_the_walls() {
    let u = 0.03;
    let stream = move |_| [u, 0.0, 0.0];
    let boxes = [Region { lo: [5, 3, 3], hi: [16, 13, 13] }, Region { lo: [6, 4, 3], hi: [22, 13, 14] }];
    let [mut stays, mut moves] = [0, 1].map(|_| {
        let base = Setup {
            grid: Grid::new([28, 16, 16], [0.5; 3], 1.0),
            collision: Collision::Cumulant,
            faces: [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]],
            nu: 1e-6,
            smagorinsky: Some(0.14),
            obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [10.3, 8.1, 7.8], r: 2.4 }), measure: true }],
            velocity: Box::new(stream),
            ramp_steps: 0,
            incompressible: false,
            sponge: None,
            precision: Precision::Single,
        };
        let mut r = Refined::with_moving_walls(base, &boxes[..1], || Box::new(stream), &MovingWalls { law: true, ..Default::default() }).unwrap();
        (0..30).for_each(|_| r.step());
        r
    });
    let speeds = |r: &Refined| r.levels[1].solver.wall_speeds();
    let fastest = speeds(&moves).iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(speeds(&moves).len() > 300 && fastest > u && fastest < 2.0 * u, "{} numbers, {fastest} at most", speeds(&moves).len());
    moves.apply_regrid(&boxes[1..]).unwrap();
    assert_eq!(speeds(&moves), speeds(&stays));
    for r in [&mut stays, &mut moves] {
        r.step();
    }
    assert!((moves.force[0] / stays.force[0] - 1.0).abs() < 1e-3, "{:?} and {:?}", moves.force, stays.force);
}

/// All the space outside a round pipe along x.
#[derive(Clone, Copy)]
struct Pipe {
    middle: [f64; 2],
    r: f64,
}

impl Shape for Pipe {
    fn inside(&self, p: V3) -> bool {
        (p[1] - self.middle[0]).hypot(p[2] - self.middle[1]) > self.r
    }
    fn hit(&self, a: V3, b: V3) -> Option<f64> {
        // from the inside: the further crossing of the circle
        let (d, m) = ([b[1] - a[1], b[2] - a[2]], [a[1] - self.middle[0], a[2] - self.middle[1]]);
        let (qa, qb) = (d[0] * d[0] + d[1] * d[1], m[0] * d[0] + m[1] * d[1]);
        let t = (-qb + (qb * qb - qa * (m[0] * m[0] + m[1] * m[1] - self.r * self.r)).sqrt()) / qa;
        (0.0..=1.0).contains(&t).then_some(t)
    }
    fn hit_normal(&self, a: V3, b: V3) -> Option<V3> {
        let t = self.hit(a, b)?;
        let m = [a[1] + t * (b[1] - a[1]) - self.middle[0], a[2] + t * (b[2] - a[2]) - self.middle[1]];
        Some([0.0, m[0] / self.r, m[1] / self.r])
    }
    fn bounds(&self) -> (V3, V3) {
        ([f64::NEG_INFINITY; 3], [f64::INFINITY; 3])
    }
}

/// The mean speed over u_τ in a smooth pipe with the friction Reynolds number `re` (of its radius): 1/√λ = 1.930 log₁₀(Re √λ)
/// − 0.537, λ = 8 u_τ²/U², Re = 2 re U/u_τ (McKeon, Zagarola & Smits 2005).
fn in_a_smooth_pipe(re: f64) -> f64 {
    8f64.sqrt() * (1.930 * (32f64.sqrt() * re).log10() - 0.537)
}

/// The mean speed over u_τ in a pipe with the radius `r` and grains of sand `sand` high on its wall, all of them far larger than
/// ν/u_τ: 1/√λ = 1.74 + 2 log₁₀(r/k_s) (Nikuradse 1933).
fn in_a_rough_pipe(r: f64, sand: f64) -> f64 {
    8f64.sqrt() * (1.74 + 2.0 * (r / sand).log10())
}

/// A turbulent flow that a push keeps going, against walls that take the law's friction or hold it.
struct Flow {
    /// From a wall to the middle in cells, and that over ν/u_τ.
    half: f64,
    re: f64,
    /// How high the grains of sand on the walls are in cells: 0 for smooth ones.
    sand: f64,
    collision: Collision,
    law: bool,
    /// The flow gets going for the first, and is looked at over the second: in half / u_τ.
    turnovers: [f64; 2],
}

/// What it flows between.
#[derive(Clone, Copy)]
enum Walls {
    /// Two flat walls along the cells, and two at a slant.
    Flat,
    Slanted(Gaps),
    Round(Pipe),
}

/// What came of it.
struct Found {
    /// The mean speed over u_τ: in layers one cell thick from the wall to the middle, and of all the fluid.
    layers: Vec<f64>,
    mean: f64,
    /// What the walls took of what was pushed, and what the law gives for the speed in the third layer.
    taken: f64,
    asked: f64,
    /// The mean density at the end.
    density: f64,
}

/// Eddies of all sizes from `size` down to four cells, as strong in every direction, that repeat over the room `dims`: the wave
/// numbers, the velocities, and where in its turn each of them is. Each direction has the variance 1.
fn eddies(dims: [usize; 3], size: f64) -> Vec<(V3, V3, f64)> {
    let mut state = 1u64;
    let mut random = move || {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / (1u64 << 31) as f64
    };
    let mut waves = vec![];
    while waves.len() < 80 {
        let [k, u] = [0, 1].map(|_| [0, 1, 2].map(|_| 2.0 * random() - 1.0));
        let long = 4.0 * (size / 4.0).powf(random());
        let to = std::f64::consts::TAU / long / k[0].hypot(k[1]).hypot(k[2]);
        // (a whole number of them in the room)
        let k: V3 = std::array::from_fn(|a| (k[a] * to * dims[a] as f64 / std::f64::consts::TAU).round() * std::f64::consts::TAU / dims[a] as f64);
        let across = [k[1] * u[2] - k[2] * u[1], k[2] * u[0] - k[0] * u[2], k[0] * u[1] - k[1] * u[0]];
        let much = across[0].hypot(across[1]).hypot(across[2]);
        if much > 1e-3 {
            waves.push((k, across.map(|c| c * (6.0f64 / 80.0).sqrt() / much), std::f64::consts::TAU * random()));
        }
    }
    waves
}

impl Flow {
    /// Run it from a start with rolls along the stream and eddies: `depth` tells how far from the wall a point is, and `round`
    /// where it is round the stream. The mean speed is to come near `bulk` times u_τ.
    fn run(&self, dims: [usize; 3], faces: [[Face; 2]; 3], walls: Walls, bulk: f64) -> Found {
        let (h, nx) = (self.half, dims[0] as f64);
        // a mean speed of 0.06 cells per step
        let friction = 0.06 / bulk;
        let nu = friction * h / self.re;
        let (wide, sand) = (dims[1] as f64, self.sand);
        // how far from the wall a point is, as a part of `half`, and where it is round the stream (once round: TAU)
        let depth = move |p: V3| match walls {
            Walls::Flat => 1.0 - (p[2] - 1.0 - h).abs() / h,
            Walls::Slanted(g) => 1.0 - (g.above(p) / g.slope.hypot(1.0) - h).abs() / h,
            Walls::Round(r) => 1.0 - (p[1] - r.middle[0]).hypot(p[2] - r.middle[1]) / h,
        };
        let round = move |p: V3| match walls {
            Walls::Flat => std::f64::consts::TAU * p[1] / wide,
            Walls::Slanted(g) => 3.0 * std::f64::consts::TAU * (p[1] + g.slope * p[2]) / (wide + g.slope * g.every),
            Walls::Round(r) => 3.0 * (p[2] - r.middle[1]).atan2(p[1] - r.middle[0]),
        };
        let eddies = eddies(dims, 3.0 * h);
        let velocity = move |p: V3| {
            let deep = depth(p).clamp(0.0, 1.0);
            let y = (deep * h).max(0.5);
            let up = friction * if sand > 0.0 { (y / sand).ln() / 0.41 + 8.5 } else { (y * friction / nu).max(1.0).ln() / 0.41 + 5.2 };
            let roll = friction * deep * (2.0 - deep);
            let turn = |s: f64| (round(p) + s).sin();
            let strong = 3.0 * friction * (4.0 * deep).min(1.0);
            let mut u = [up + roll * turn(0.3), roll * turn(1.1), roll * turn(2.3)];
            for (k, v, s) in &eddies {
                let now = (k[0] * p[0] + k[1] * p[1] + k[2] * p[2] + s).sin();
                u = [0, 1, 2].map(|a| u[a] + strong * now * v[a]);
            }
            u
        };
        let setup = Setup {
            grid: Grid::new(dims, [0.5; 3], 1.0),
            collision: self.collision,
            faces,
            nu,
            smagorinsky: Some(0.14),
            obstacles: match walls {
                Walls::Flat => vec![],
                Walls::Slanted(g) => vec![Obstacle { shape: Box::new(g), measure: true }],
                Walls::Round(p) => vec![Obstacle { shape: Box::new(p), measure: true }],
            },
            velocity: Box::new(velocity),
            ramp_steps: 0,
            incompressible: false,
            sponge: None,
            precision: Precision::Single,
        };
        let mut moving = MovingWalls { law: self.law, ..Default::default() };
        if sand > 0.0 {
            let roughness = WallRoughness::sand_grain(sand);
            moving.rough_sides[2] = [Some(roughness); 2];
            moving.rough.push(RoughSurface { obstacle: 0, surface: None, roughness });
        }
        let mut s = Solver::with_moving_walls(setup, &moving);
        let fluid: Vec<usize> = (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).collect();
        let grid = s.grid;
        let deep = |i: usize| {
            let c = grid.coords3(i);
            depth(grid.center(c[0], c[1], c[2])) * h
        };
        // the push on all the fluid is the friction of all the wall
        let area = nx
            * match walls {
                Walls::Flat => 2.0 * wide,
                Walls::Slanted(g) => 2.0 * wide * g.slope.hypot(1.0),
                Walls::Round(_) => std::f64::consts::TAU * h,
            };
        let push = friction * friction * area / fluid.len() as f64;
        let act = Act { push: [push, 0.0, 0.0], ..Act::default() };
        let everywhere = ZoneShape::Box { min: [-1e3; 3], max: [1e3; 3] };
        let layer: Vec<usize> = fluid.iter().map(|&i| deep(i).max(0.0) as usize).collect();
        s.set_zones(vec![ForceZone { name: "Push".into(), shape: everywhere, action: Action::Law(Box::new(move |_, _| act)), through: false }]);
        let [develop, average] = self.turnovers.map(|t| (t * h / friction) as usize);
        let moments = |s: &Solver| fluid.iter().map(|&i| s.moments64(i)).fold((0.0, 0.0), |(m, j), (rho, u)| (m + rho, j + rho * u[0]));
        let mut sum = vec![[0.0; 2]; h.ceil() as usize + 1];
        let (mut before, mut asked) = (0.0, 0.0);
        for step in 0..develop + average {
            if step == develop {
                before = moments(&s).1;
            }
            s.step();
            if step >= develop && step % 50 == 0 {
                for (&i, &k) in fluid.iter().zip(&layer) {
                    let u = s.moments64(i).1;
                    sum[k][0] += u[0] / friction;
                    sum[k][1] += 1.0;
                    if k == 2 {
                        let along = u[0].hypot(u[1]).hypot(u[2]);
                        let law = if sand > 0.0 { over_sand(along, 2.5, sand) } else { friction_velocity(along, 2.5, nu) };
                        asked += (law / friction).powi(2) * u[0] / along;
                    }
                }
            }
        }
        let (mass, after) = moments(&s);
        let pushed = friction * friction * area;
        let all = sum.iter().fold([0.0; 2], |a, s| [a[0] + s[0], a[1] + s[1]]);
        Found {
            layers: sum.iter().filter(|s| s[1] > 0.0).map(|s| s[0] / s[1]).collect(),
            mean: all[0] / all[1],
            taken: 1.0 - (after - before) / (average as f64 * pushed),
            asked: asked / sum[2][1],
            density: mass / fluid.len() as f64,
        }
    }

    /// Between two flat walls.
    fn in_a_channel(&self, bulk: f64) -> Found {
        let n = self.half as usize;
        self.run([4 * n, 2 * n, 2 * n + 2], [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Wall; 2]], Walls::Flat, bulk)
    }

    /// Between two walls that rise `rise` cells on `run`, across the stream.
    fn between_slanted_walls(&self, rise: usize, run: usize, bulk: f64) -> Found {
        let slope = rise as f64 / run as f64;
        // at least two cells of solid between them
        let high = (((2.0 * self.half + 2.0) * slope.hypot(1.0) / rise as f64).ceil() as usize) * rise;
        let gap = 2.0 * self.half * slope.hypot(1.0);
        let gaps = Gaps { axis: 1, slope, low: 1.3, gap, every: high as f64 };
        self.run([4 * self.half as usize, high * run / rise, high], [[Face::Periodic; 2]; 3], Walls::Slanted(gaps), bulk)
    }

    /// In a round pipe, whose middle lies anywhere between the cells.
    fn in_a_pipe(&self, bulk: f64) -> Found {
        let n = (2.0 * self.half).ceil() as usize + 4;
        let middle = [0.5 * n as f64 + 0.17, 0.5 * n as f64 - 0.31];
        let pipe = Pipe { middle, r: self.half };
        self.run([(5.0 * self.half).round() as usize, n, n], [[Face::Periodic; 2], [Face::Wall; 2], [Face::Wall; 2]], Walls::Round(pipe), bulk)
    }
}

/// A flow between two walls whose eddies are all simulated: its friction Reynolds number, and its mean speed over u_τ (Lee &
/// Moser 2015, table 1).
const SIMULATED: (f64, f64) = (1994.8, 43478.0 / 1994.8);

impl Found {
    /// Its mean speed is within `most` of `bulk` times u_τ, the walls take from it what the law gives for its speed, and no fluid
    /// gets through them.
    fn has_the_friction_of(&self, what: &str, bulk: f64, most: f64) {
        self.say(what, bulk);
        assert!((self.mean / bulk - 1.0).abs() < most, "{what}: a mean speed of {} where {bulk} is right", self.mean);
        assert!((self.taken / self.asked - 1.0).abs() < 0.06, "{what}: the walls take {}, the law gives {}", self.taken, self.asked);
        assert!((self.density - 1.0).abs() < 1e-3, "{what}: a density of {}", self.density);
    }

    fn say(&self, what: &str, bulk: f64) {
        let friction = (bulk / self.mean).powi(2) - 1.0;
        println!(
            "lbm-wall-law {what}: a mean speed of {:.2} u_tau where {bulk:.2} is right ({:+.1} %), the friction {:+.1} %; of what is pushed the walls take {:.3}, the law gives {:.3}",
            self.mean,
            100.0 * (self.mean / bulk - 1.0),
            100.0 * friction,
            self.taken,
            self.asked
        );
        println!("    in layers a cell thick from the wall on: {}", self.layers.iter().map(|u| format!("{u:.2}")).collect::<Vec<_>>().join(" "));
    }
}

fn turbulent(half: f64, re: f64, collision: Collision, law: bool) -> Flow {
    Flow { half, re, sand: 0.0, collision, law, turnovers: [8.0, 10.0] }
}

/// Between two walls 8 cells from the middle, each 250 times as large as the layer in which the fluid sticks to the wall, the
/// flow has the friction of one whose eddies are all simulated. Walls that hold the fluid take much more.
#[test]
#[ignore = "minutes: the standard tier of lbm-wall-law"]
fn a_turbulent_channel_has_the_friction_it_should() {
    let (re, bulk) = SIMULATED;
    for collision in COLLISIONS {
        turbulent(8.0, re, collision, true).in_a_channel(bulk).has_the_friction_of(&format!("{collision:?}, channel"), bulk, 0.06);
        let held = turbulent(8.0, re, collision, false).in_a_channel(bulk);
        held.say(&format!("{collision:?}, channel with walls that hold the fluid"), bulk);
        assert!(held.mean < 0.85 * bulk, "{collision:?}: {}", held.mean);
    }
}

/// So it has between walls at a slant, which are steps in the cells.
#[test]
#[ignore = "a quarter of an hour: the full tier of lbm-wall-law"]
fn walls_at_a_slant_take_what_flat_ones_do() {
    let (re, bulk) = SIMULATED;
    for collision in COLLISIONS {
        turbulent(8.0, re, collision, true).between_slanted_walls(1, 2, bulk).has_the_friction_of(&format!("{collision:?}, walls that rise 1 on 2"), bulk, 0.06);
    }
}

/// And in a round pipe, against measurements.
#[test]
#[ignore = "half an hour: the full tier of lbm-wall-law"]
fn a_turbulent_pipe_has_the_friction_it_should() {
    let re = 2000.0;
    let bulk = in_a_smooth_pipe(re);
    for collision in COLLISIONS {
        turbulent(12.0, re, collision, true).in_a_pipe(bulk).has_the_friction_of(&format!("{collision:?}, pipe"), bulk, 0.06);
    }
}

/// A pipe with sand on its wall, a sixtieth of the radius high, takes more than twice the friction, as measured.
#[test]
#[ignore = "half an hour: the full tier of lbm-wall-law"]
fn a_pipe_with_sand_on_its_wall_takes_what_was_measured() {
    let (r, sand) = (12.0, 0.2);
    let bulk = in_a_rough_pipe(r, sand);
    for collision in COLLISIONS {
        let rough = Flow { sand, ..turbulent(r, 1e4, collision, true) };
        rough.in_a_pipe(bulk).has_the_friction_of(&format!("{collision:?}, pipe with sand on its wall"), bulk, 0.06);
    }
}

/// The graphics card lets the walls slide as the processor does.
#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::refine::{Adapt, Bounds, Criterion};
    use fluidcraft::sim::Sim;

    /// How far apart the velocities of two runs are on their level `l` at the most, as a share of the stream, and where.
    fn apart(a: &mut Sim, b: &mut Sim, l: usize) -> (f64, [usize; 3]) {
        let (a, b) = (&a.levels().levels[l].solver, &b.levels().levels[l].solver);
        let far = |i: usize| (0..3).map(|k| (a.moments64(i).1[k] - b.moments64(i).1[k]).abs() / 0.02).fold(0.0, f64::max);
        let (most, at) = (0..a.grid.n()).filter(|&i| a.flags[i] == FLUID).map(|i| (far(i), i)).fold((0.0, 0), |m, v| if v.0 > m.0 { v } else { m });
        (most, a.grid.coords3(at))
    }

    /// Run the ball over the floor, with two boxes behind it, on both. Rounding alone moves the slow fluid between the boxes and
    /// behind them more and more from step to step: that much apart are the processor's single and double precision, and so may the
    /// card and the processor be. (The card works out the law in single precision in both.) The boxes move before the last steps
    /// where `moves` says what each has to hold from then on.
    fn compare(collision: Collision, regions: &[Region], rough: Option<[WallRoughness; 2]>, moves: Option<&[Bounds]>) {
        let both = [Precision::Single, Precision::Double];
        let run = |precision, gpu| {
            let mut sim = Sim::with_levels(a_ball_over_a_floor(collision, precision, regions, rough), gpu).expect("a graphics card");
            assert_eq!(sim.is_gpu(), gpu);
            let early = [15, 40].map(|steps| sim.advance(steps));
            if let Some(keep) = moves {
                let to = Adapt { criterion: Criterion::Vorticity, threshold: 1e9, u_ref: 0.02, max_cells: 0, keep: keep.to_vec(), clear: 2 };
                assert!(sim.regrid(&to).unwrap().changed.iter().all(|&c| c), "the boxes have not moved");
            }
            let forces = [early[0], early[1], sim.advance(65)];
            (sim, forces)
        };
        let mut cpu = both.map(|precision| run(precision, false));
        let [(single, _), (double, _)] = &mut cpu;
        let rounding: Vec<f64> = (0..=regions.len()).map(|l| apart(single, double, l).0).collect();
        // (with rough walls the single precision that most runs have)
        let asked = |p: Precision| p == Precision::Single || rough.is_none() && fluidcraft::preflight::gpu_has_f64();
        for (precision, (cpu, forces)) in both.into_iter().zip(&mut cpu).filter(|(p, _)| asked(*p)) {
            let what = format!("{collision:?}, {precision:?}, {} levels, rough {rough:?}, moves {}", 1 + regions.len(), moves.is_some());
            let (mut gpu, theirs) = run(precision, true);
            // (against the force at full speed: while the stream and the floor come up to it there is next to none, and rounding is as
            // large there as later, `tests/moving_walls.rs`)
            let size = forces.iter().flatten().fold(0.0f64, |s, f| s.max(f.abs()));
            for (a, b) in forces.iter().zip(&theirs) {
                let off = (0..3).map(|k| (a[k] - b[k]).abs()).fold(0.0, f64::max);
                println!("{what}: the forces are {:.1e} apart", off / size);
                assert!(off < 5e-5 * size, "{what}: {a:?} and {b:?}");
            }
            for (l, own) in rounding.iter().enumerate() {
                let (most, at) = apart(cpu, &mut gpu, l);
                println!("{what}: on level {l} the velocities are {most:.1e} of the stream apart, at {at:?} ({own:.1e} from rounding)");
                assert!(most < 5e-5 + 4.0 * own, "{what}, level {l}: {most:e} of the stream apart at {at:?}");
                // so is the shear, which says where the boxes go: beside a floor that slides it is not that of one that holds the fluid
                let [here, there] = [&mut *cpu, &mut gpu].map(|s| s.levels().indicator(l, Criterion::VelocityGradient, 0.02));
                let most = here.iter().zip(&there).map(|(a, b)| f64::from((a - b).abs())).fold(0.0, f64::max);
                assert!(most < 5e-4 + 40.0 * own, "{what}, level {l}: the shear is {most:e} apart");
            }
        }
    }

    #[test]
    fn the_graphics_card_lets_them_slide_as_the_processor_does() {
        let boxes = [Region { lo: [4, 2, 1], hi: [18, 14, 11] }, Region { lo: [6, 6, 1], hi: [24, 20, 18] }];
        for collision in COLLISIONS {
            for regions in [&boxes[..0], &boxes[..1], &boxes] {
                compare(collision, regions, None, None);
            }
            // the finest box goes further behind the ball, and the one round it with it
            compare(collision, &boxes, None, Some(&[([4.0, 2.0, 1.0], [20.0, 14.0, 11.0]), ([6.5, 4.5, 1.0], [17.5, 12.5, 9.5])]));
            // sand that is low and high over ν/u_τ, pipes as they are sold, and land
            let commercial = WallRoughness::Colebrook { height: 0.2, constant: None };
            for rough in [[WallRoughness::roughness_length(0.05), WallRoughness::sand_grain(0.2)], [WallRoughness::sand_grain(2.0), commercial]] {
                compare(collision, &boxes, Some(rough), None);
            }
        }
    }
}
