// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the fluid carries (`src/solver/carried.rs`): that nothing of it is lost or made, that it goes and spreads as it
//! should, and that warm walls drive the fluid round as in the tabulated solution.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Cuboid, Grid, HalfSpace, Shape, Sphere, TriMesh, V3};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{everywhere, Amount, Behind, Carried, Collision, Course, Face, Looks, Motion, Mouth, MovingSurface, MovingWalls, Obstacle, OfWall, Place, Setup, Solver, Source, FLUID};
use std::sync::Arc;

const COLLISIONS: [Collision; 2] = [Collision::Trt, Collision::Cumulant];
/// The same with the fluid's density taken out of its speed ([`Setup::incompressible`]), as a wind tunnel runs the first.
const FLUIDS: [(Collision, bool); 3] = [(Collision::Trt, false), (Collision::Trt, true), (Collision::Cumulant, false)];

/// A domain of `dims` cells of the size 1 whose lowest corner is at the origin, with fluid that goes with `u` at the start and
/// through the velocity faces.
fn setup(dims: [usize; 3], faces: [[Face; 2]; 3], nu: f64, collision: Collision, u: V3, obstacles: Vec<Obstacle>) -> Setup {
    Setup {
        grid: Grid::new(dims, [0.5; 3], 1.0),
        collision,
        faces,
        nu,
        smagorinsky: None,
        obstacles,
        velocity: Box::new(move |_| u),
        ramp_steps: 0,
        incompressible: false,
        sponge: None,
        precision: Precision::Double,
    }
}

fn solid(shape: impl Shape + 'static) -> Obstacle {
    Obstacle { shape: Box::new(shape), measure: false }
}

/// A block with the six sides x-, x+, y-, y+, z-, z+ as surfaces of their own.
fn block(lo: V3, hi: V3) -> TriMesh {
    let (mut tris, mut sides) = (vec![], vec![]);
    for a in 0..3 {
        for side in 0..2 {
            let corner = |i: usize, j: usize| {
                let mut p = [0.0; 3];
                p[a] = [lo, hi][side][a];
                p[(a + 1) % 3] = [lo, hi][i][(a + 1) % 3];
                p[(a + 2) % 3] = [lo, hi][j][(a + 2) % 3];
                p
            };
            // (counter-clockwise from outside)
            let turn = |t: [V3; 3]| if side == 1 { t } else { [t[0], t[2], t[1]] };
            tris.extend([turn([corner(0, 0), corner(1, 0), corner(1, 1)]), turn([corner(0, 0), corner(1, 1), corner(0, 1)])]);
            sides.extend([(2 * a + side) as u32; 2]);
        }
    }
    TriMesh::new(tris).with_groups(sides, ["x-", "x+", "y-", "y+", "z-", "z+"].map(String::from).to_vec())
}

/// A wall that has `value` itself.
fn at(value: f64) -> Behind {
    Behind { value, resists: 0.0 }
}

/// A source that gives `gives` of the only thing there is, all the time.
fn giving(at: Place, gives: f64) -> Source {
    Source { at, during: [0.0, f64::INFINITY], course: None, fluid: 0.0, has: vec![], gives: vec![gives] }
}

/// Whether a point is in a ball.
fn in_ball(c: V3, r: f64) -> Arc<dyn Fn(V3) -> bool + Send + Sync> {
    Arc::new(move |p: V3| (0..3).map(|a| (p[a] - c[a]).powi(2)).sum::<f64>() < r * r)
}

/// The inside of a ball.
fn ball(c: V3, r: f64) -> Place {
    Place::Volume(in_ball(c, r))
}

/// The middles of the fluid's cells, with what is in them of thing `k`.
fn values(s: &Solver, k: usize) -> Vec<(V3, f64)> {
    let g = s.grid;
    let at = |i: usize| {
        let c = g.coords3(i);
        g.center(c[0], c[1], c[2])
    };
    (0..g.n()).filter(|&i| s.flags[i] == FLUID).map(|i| (at(i), s.amount(k, i))).inspect(|(p, v)| assert!(v.is_finite(), "{v} at {p:?}")).collect()
}

/// How large `v` is, which what is no number is without end (`f64::max` passes that over).
fn size(v: f64) -> f64 {
    if v.is_finite() { v.abs() } else { f64::INFINITY }
}

/// The least and the most there is of thing `k` anywhere.
fn ends(s: &Solver, k: usize) -> (f64, f64) {
    values(s, k).iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), (_, v)| (a.min(*v), b.max(*v)))
}

/// What is the same everywhere stays the same to the last bit, past walls that lie askew, a wall that moves, a ball, and
/// through the sides, with eddies and with the friction of the law of the wall.
#[test]
fn what_is_the_same_everywhere_stays_so() {
    for (collision, incompressible) in FLUIDS {
        for law in [false, true] {
            let (n, d) = ([0.0, 0.6, -0.8], -4.3 * 0.8);
            let solids = vec![solid(HalfSpace { n, d }), solid(Sphere { c: [14.3, 14.1, 12.6], r: 4.2 })];
            let faces = [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Wall; 2]];
            let motion = Motion { slide: [0.05, 0.02, 0.0], ..Default::default() };
            let walls = MovingWalls { surfaces: vec![MovingSurface { obstacle: 1, surface: None, motion }], law, ..Default::default() };
            let what = setup([40, 24, 24], faces, 1e-4, collision, [0.08, 0.0, 0.0], solids);
            let mut s = Solver::with_moving_walls(Setup { smagorinsky: Some(0.14), ramp_steps: 50, incompressible, ..what }, &walls);
            let same = Carried { start: everywhere(0.7), outside: everywhere(0.7), still: 1e-4, ..Default::default() };
            let front = Carried { start: Arc::new(|p| f64::from(p[0] > 20.0)), outside: everywhere(1.0), range: [0.0, 1.0], still: 1e-4, ..Default::default() };
            // (fluid that is let out with as much in it, and fluid that is taken away)
            let source = |c: V3, fluid: f64, has: Option<f64>| Source { at: ball(c, 2.0), during: [0.0, 200.0], course: None, fluid, has: vec![has; 2], gives: vec![] };
            s.set_carried(vec![same, front], vec![source([25.0, 8.0, 12.0], 0.2, Some(0.7)), source([30.0, 16.0, 16.0], -0.1, None)], vec![]);
            (0..300).for_each(|_| s.step());
            assert!(s.whole_amount(0) > 0.0 && ends(&s, 0) == (0.7, 0.7), "{collision:?}, law {law}: {:?}", ends(&s, 0));
            let (least, most) = ends(&s, 1);
            println!("{collision:?}, law {law}: a front between 0 and 1 is between {least:.2e} and 1 + {:.2e}", most - 1.0);
            assert!(least > -1e-3 && most < 1.0 + 1e-3, "{collision:?}, law {law}: {least} to {most}");
        }
    }
}

/// In a closed room that is stirred, all of it is there after as many steps as one likes.
#[test]
fn nothing_is_lost_in_a_closed_room() {
    for (collision, incompressible) in FLUIDS {
        for law in [false, true] {
            let mut walls = MovingWalls { law, ..Default::default() };
            walls.sides[2][1] = Some(Motion { slide: [0.08, 0.03, 0.0], ..Default::default() });
            // the block's sides lie half-way between the cells, where a wall takes and gives no fluid
            let block = Cuboid { lo: [5.0, 6.0, 1.0], hi: [11.0, 12.0, 9.0] };
            let what = setup([22, 22, 22], [[Face::Wall; 2]; 3], 2e-3, collision, [0.0; 3], vec![solid(block)]);
            let mut s = Solver::with_moving_walls(Setup { smagorinsky: Some(0.14), incompressible, ..what }, &walls);
            let cloud = |p: V3| (-(p[0] - 15.0).powi(2) / 8.0 - (p[2] - 14.0).powi(2) / 8.0).exp();
            s.set_carried(vec![Carried { start: Arc::new(cloud), range: [0.0, 1.0], still: 1e-3, ..Default::default() }], vec![], vec![]);
            let had = [s.mass(), s.whole_amount(0)];
            (0..1500).for_each(|_| s.step());
            let lost = [s.mass() / had[0] - 1.0, s.whole_amount(0) / had[1] - 1.0];
            let (least, most) = ends(&s, 0);
            println!("{collision:?}, law {law}: {:.1e} of the fluid lost and {:.1e} of the cloud, which is between {least:.1e} and {most:.3}", lost[0], lost[1]);
            // (the walls that take the friction of the law may lose a little fluid where one that lies along the cells meets another)
            assert!(lost[1].abs() < if law { 1e-3 } else { 1e-11 }, "{collision:?}, law {law}: {lost:?}");
            assert!(least > -1e-4 && most < 1.0, "{least} to {most}");
        }
    }
}

/// Nor is any of it lost where a wall lies askew or bends, and is not midway between the cells.
#[test]
fn nothing_is_lost_in_walls_that_lie_anywhere() {
    for (collision, incompressible) in FLUIDS {
        let mut walls = MovingWalls::default();
        walls.sides[2][1] = Some(Motion { slide: [0.08, 0.03, 0.0], ..Default::default() });
        let solids = vec![solid(HalfSpace { n: [0.0, 0.28, -0.96], d: -2.3 * 0.96 }), solid(Sphere { c: [14.3, 13.1, 15.6], r: 4.2 })];
        let what = setup([24, 24, 24], [[Face::Wall; 2]; 3], 2e-3, collision, [0.0; 3], solids);
        let mut s = Solver::with_moving_walls(Setup { smagorinsky: Some(0.14), incompressible, ..what }, &walls);
        // (a cloud that lies on the ball)
        let cloud = |p: V3| (-(p[0] - 14.0).powi(2) / 8.0 - (p[2] - 21.0).powi(2) / 8.0).exp();
        s.set_carried(vec![Carried { start: Arc::new(cloud), range: [0.0, 1.0], still: 1e-3, ..Default::default() }], vec![], vec![]);
        let had = [s.mass(), s.whole_amount(0)];
        (0..1500).for_each(|_| s.step());
        let lost = [s.mass() / had[0] - 1.0, s.whole_amount(0) / had[1] - 1.0];
        println!("{collision:?}: {:.1e} of the fluid lost and {:.1e} of the cloud", lost[0], lost[1]);
        assert!(lost.iter().all(|l| l.abs() < 1e-11), "{collision:?}: {lost:?}");
    }
}

/// A cloud goes with an even stream, along the cells and across them: its middle is where it should be, and it has spread as
/// much as it should, as much along the stream as across it.
#[test]
fn a_cloud_goes_with_the_stream_and_spreads() {
    for (u, still) in [([0.1, 0.0, 0.0], 0.01), ([0.06, 0.08, 0.0], 0.01), ([0.05, 0.05, 0.05], 0.01), ([0.0; 3], 0.04)] {
        let n = 40;
        let mut s = Solver::new(setup([n; 3], [[Face::Periodic; 2]; 3], 0.05, Collision::Trt, u, vec![]));
        let (size, steps) = (4.0f64, 400);
        // (the domain repeats)
        let from = move |p: V3, middle: V3| -> V3 { std::array::from_fn(|a| (p[a] - middle[a] + 1.5 * n as f64).rem_euclid(n as f64) - 0.5 * n as f64) };
        let cloud = move |p: V3| (-0.5 * from(p, [20.0; 3]).iter().map(|d| d * d).sum::<f64>() / (size * size)).exp();
        s.set_carried(vec![Carried { start: Arc::new(cloud), still, ..Default::default() }], vec![], vec![]);
        let spread = |s: &Solver, middle: V3| -> (f64, V3, V3) {
            let (mut all, mut mean, mut square) = (0.0, [0.0; 3], [0.0; 3]);
            for (p, v) in values(s, 0) {
                let d = from(p, middle);
                all += v;
                (0..3).for_each(|a| {
                    mean[a] += v * d[a];
                    square[a] += v * d[a] * d[a];
                });
            }
            (all, mean.map(|v| v / all), std::array::from_fn(|a| square[a] / all - (mean[a] / all).powi(2)))
        };
        let (had, _, before) = spread(&s, [20.0; 3]);
        (0..steps).for_each(|_| s.step());
        let (has, off, after) = spread(&s, u.map(|v| 20.0 + v * steps as f64));
        let spreads: V3 = std::array::from_fn(|a| (after[a] - before[a]) / (2.0 * steps as f64));
        println!("stream {u:?}, spreading {still}: middle off by {off:.3?}, spread with {spreads:.4?}, {:.1e} lost, least {:.1e}", has / had - 1.0, ends(&s, 0).0);
        assert!((has / had - 1.0).abs() < 1e-12);
        assert!(off.iter().all(|d| d.abs() < 0.1), "{u:?}, {still}: the middle is off by {off:?}");
        assert!(spreads.iter().all(|d| (d / still - 1.0).abs() < 0.05), "{u:?}, {still}: spread with {spreads:?}");
        assert!(ends(&s, 0).0 > -1e-4);
    }
}

/// Round a cloud in clean fluid there is less of it the further out, without an end, and a processor takes a hundred times as long with
/// numbers that are too small for their kind. So there is none of it long before that, and the cloud has lost nothing that counts.
#[test]
fn a_cloud_ends_before_its_numbers_do() {
    for collision in COLLISIONS {
        let mut s = Solver::new(Setup { precision: Precision::Single, ..setup([48; 3], [[Face::Periodic; 2]; 3], 0.02, collision, [0.05, 0.02, 0.0], vec![]) });
        let inside = in_ball([24.0; 3], 4.0);
        let cloud = Carried { start: Arc::new(move |p| f64::from(u8::from(inside(p)))), still: 1e-3, range: [0.0, 1.0], ..Default::default() };
        s.set_carried(vec![cloud], vec![], vec![]);
        let all = |s: &Solver| values(s, 0).iter().map(|v| v.1).sum::<f64>();
        let had = all(&s);
        (0..60).for_each(|_| s.step());
        let least = values(&s, 0).iter().map(|v| v.1.abs()).filter(|v| *v > 0.0).fold(f64::INFINITY, f64::min);
        println!("{collision:?}: the least that a cell has of the cloud is {least:.1e}, and {:.1e} is lost", all(&s) / had - 1.0);
        assert!((0.99e-20..1e-15).contains(&least), "{collision:?}: {least:e}");
        assert!((all(&s) / had - 1.0).abs() < 1e-5);
    }
}

/// Air goes round in a closed room, along the floor, up at one side and down at the other, and takes a layer along that lay on the floor.
/// Nothing stirs it but the cells themselves, so it is where the stream has taken it. The cells on the floor have the most of it: if what
/// an updraught takes out of them had as much as they have in the middle, and not what they have at their top, it would thin out there.
#[test]
fn what_lies_on_the_floor_goes_round_with_the_air() {
    let (n, fast) = (32, 0.05);
    let size = n as f64;
    let turn = std::f64::consts::PI / size;
    let stream = move |p: V3| -> V3 {
        let (x, z) = (turn * p[0], turn * p[2]);
        [fast * x.sin() * z.cos(), 0.0, -fast * x.cos() * z.sin()]
    };
    let layer = |p: V3| (-p[2] / 4.0).exp();
    // (where the air of a place was at the start, a step at a time)
    let steps = (0.6 * size / fast) as usize;
    let came_from = |p: V3| {
        (0..steps).fold(p, |p, _| {
            let half = stream(p);
            let u = stream([p[0] - 0.5 * half[0], 0.0, p[2] - 0.5 * half[2]]);
            [p[0] - u[0], p[1], p[2] - u[2]]
        })
    };
    for collision in COLLISIONS {
        // (a range that every value lies beyond leaves the cells on the floor nothing to go by but their own middle)
        let [off, by_middle] = [[0.0, 1.0], [2.0, -1.0]].map(|range| {
            let faces = [[Face::Symmetry; 2], [Face::Periodic; 2], [Face::Symmetry; 2]];
            let what = setup([n, 1, n], faces, 1e-4, collision, [0.0; 3], vec![]);
            let mut s = Solver::new(Setup { grid: Grid::new([n, 1, n], [0.5; 3], 1.0), velocity: Box::new(stream), ..what });
            s.set_carried(vec![Carried { start: Arc::new(layer), range, ..Default::default() }], vec![], vec![]);
            let had = s.whole_amount(0);
            (0..steps).for_each(|_| s.step());
            let cells = values(&s, 0);
            let off = cells.iter().map(|(p, v)| (v - layer(came_from(*p))).abs()).sum::<f64>() / cells.iter().map(|c| c.1).sum::<f64>();
            let (least, most) = ends(&s, 0);
            println!("{collision:?}, range {range:?}: a layer on the floor is off by {:.1} % after {steps} steps, between {least:.1e} and {most:.3}", 100.0 * off);
            assert!((s.whole_amount(0) / had - 1.0).abs() < 1e-11);
            assert!(least > -1e-9 && most < 1.0, "{collision:?}: {least} to {most}");
            off
        });
        assert!(off < 0.05 && off < 0.6 * by_middle, "{collision:?}: {off} and {by_middle}");
    }
}

/// Heat goes evenly through a fluid at rest between a cold wall and a warm one, wherever between the cells the walls lie, and
/// a wall that lets out so much of it raises the fluid's as fast as it should.
#[test]
fn heat_goes_through_a_layer_at_rest() {
    let still = 0.1;
    for (low, high) in [(1.8, 11.3), (1.3, 10.6), (2.0, 11.0)] {
        let solids = || vec![solid(HalfSpace { n: [0.0, 0.0, -1.0], d: -low }), solid(HalfSpace { n: [0.0, 0.0, 1.0], d: high })];
        let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Symmetry; 2]];
        let mut s = Solver::new(setup([3, 3, 13], faces, 0.1, Collision::Trt, [0.0; 3], solids()));
        let walls = vec![(OfWall::Obstacle(0, None), at(20.0)), (OfWall::Obstacle(1, None), at(30.0))];
        s.set_carried(vec![Carried { still, walls, start: everywhere(20.0), ..Default::default() }], vec![], vec![]);
        (0..6000).for_each(|_| s.step());
        let off = values(&s, 0).iter().map(|(p, v)| (v - 20.0 - 10.0 * (p[2] - low) / (high - low)).abs()).fold(0.0, f64::max);
        println!("between walls at {low} and {high}: off by {off:.1e} of 10 degrees");
        assert!(off < 1e-5, "{low}..{high}: {off}");
        // held at one wall and heated at the other
        let mut s = Solver::new(setup([3, 3, 13], faces, 0.1, Collision::Trt, [0.0; 3], solids()));
        let cold = vec![(OfWall::Obstacle(0, None), at(20.0))];
        s.set_carried(vec![Carried { still, walls: cold.clone(), start: everywhere(20.0), ..Default::default() }], vec![giving(Place::Wall(OfWall::Obstacle(1, None)), 0.02)], vec![]);
        (0..12000).for_each(|_| s.step());
        let off = values(&s, 0).iter().map(|(p, v)| (v - 20.0 - 0.02 / still * (p[2] - low)).abs()).fold(0.0, f64::max);
        println!("  heated at the upper one: off by {off:.1e} of {:.2} degrees", 0.02 / still * (high - low));
        assert!(off < 1e-4, "{low}..{high}: {off}");
        // the upper one has air of 30 degrees behind it, which holds back as much as the layer itself: half of the difference
        let mut s = Solver::new(setup([3, 3, 13], faces, 0.1, Collision::Trt, [0.0; 3], solids()));
        let walls = [cold, vec![(OfWall::Obstacle(1, None), Behind { value: 30.0, resists: (high - low) / still })]].concat();
        s.set_carried(vec![Carried { still, walls, start: everywhere(20.0), ..Default::default() }], vec![], vec![]);
        (0..12000).for_each(|_| s.step());
        let off = values(&s, 0).iter().map(|(p, v)| (v - 20.0 - 5.0 * (p[2] - low) / (high - low)).abs()).fold(0.0, f64::max);
        println!("  through a wall that holds back as much as the layer: off by {off:.1e} of 5 degrees");
        assert!(off < 1e-4, "{low}..{high}: {off}");
    }
}

/// A source lets out what it says while it is on, and what goes in and out through the sides adds up to it.
#[test]
fn a_source_lets_out_what_it_says() {
    let mut s = Solver::new(setup([20; 3], [[Face::Wall; 2]; 3], 0.02, Collision::Trt, [0.0; 3], vec![]));
    let leaves = in_ball([12.0, 9.0, 10.0], 4.0);
    let sources = vec![
        Source { during: [10.5, 90.25], ..giving(ball([10.0; 3], 3.0), 0.25) },
        giving(Place::Wall(OfWall::Side(2, 0)), 0.1 / (18.0 * 18.0)),
        // (each cell of this one gives as much, and less than nothing)
        giving(Place::Each(leaves.clone()), -1e-4),
    ];
    s.set_carried(vec![Carried { still: 0.02, ..Default::default() }], sources, vec![]);
    (0..200).for_each(|_| s.step());
    let cells = values(&s, 0).iter().filter(|(p, _)| leaves(*p)).count() as f64;
    let want = 0.25 * (90.25 - 10.5) + 0.1 * 200.0 - 1e-4 * cells * 200.0;
    assert!((s.whole_amount(0) / want - 1.0).abs() < 1e-9, "{} for {want}", s.whole_amount(0));
    // in a wind: what goes out with it is what is let out, with fluid of its own and without
    for fluid in [0.0, 0.5] {
        let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]];
        let mut s = Solver::new(setup([44, 14, 14], faces, 0.02, Collision::Trt, [0.1, 0.0, 0.0], vec![]));
        let mut source = giving(ball([12.0, 7.0, 7.0], 2.5), 0.5);
        if fluid > 0.0 {
            // (fluid with 1.2 in it: 1 more than what comes with the wind)
            source = Source { fluid, has: vec![Some(1.2)], gives: vec![], ..source };
        }
        s.set_carried(vec![Carried { still: 0.02, outside: everywhere(0.2), start: everywhere(0.2), ..Default::default() }], vec![source], vec![]);
        (0..2500).for_each(|_| s.step());
        let through = |x: usize| -> [f64; 2] {
            let g = s.grid;
            let cells = (0..g.ny * g.nz).map(|k| g.idx(x, k % g.ny, k / g.ny));
            cells.fold([0.0; 2], |sum, i| {
                let ((rho, u), c) = (s.moments64(i), s.amount(0, i));
                [sum[0] + rho * u[0], sum[1] + rho * u[0] * (c - 0.2)]
            })
        };
        let (before, after) = (through(5), through(34));
        println!("in a wind, with {fluid} fluid: {before:.4?} goes by before the source and {after:.4?} after it");
        assert!(before[1].abs() < 1e-3 && (after[1] / 0.5 - 1.0).abs() < 0.01, "{before:?} and {after:?}");
        assert!((after[0] - before[0] - fluid).abs() < 0.01, "{before:?} and {after:?}");
    }
}

/// A wall that gives two things and holds a third gives as much of each as if it gave that alone.
#[test]
fn a_wall_gives_as_much_of_each_thing_as_of_one() {
    let floor = OfWall::Side(2, 0);
    let mut s = Solver::new(setup([14, 12, 10], [[Face::Wall; 2]; 3], 0.02, Collision::Trt, [0.0; 3], vec![]));
    let thing = |walls: Vec<(OfWall, Behind)>| Carried { still: 0.02, walls, ..Default::default() };
    let gives = |k: usize, much: f64| Source { gives: (0..3).map(|i| if i == k { much } else { 0.0 }).collect(), ..giving(Place::Wall(floor), 0.0) };
    s.set_carried(vec![thing(vec![]), thing(vec![]), thing(vec![(floor, at(1.0))])], vec![gives(0, 1e-3), gives(1, -4e-4)], vec![]);
    (0..100).for_each(|_| s.step());
    let area = 12.0 * 10.0;
    for (k, much) in [(0, 1e-3), (1, -4e-4)] {
        let want = much * area * 100.0;
        assert!((s.whole_amount(k) / want - 1.0).abs() < 1e-9, "thing {k}: {} for {want}", s.whole_amount(k));
    }
    // (what the floor holds goes from it into the fluid, and none of it is over 1)
    let held = s.whole_amount(2);
    assert!(held > 0.5 * area && held < area * 8.0, "{held}");
}

/// A block across the whole of a tunnel that draws the fluid in on one side and lets it out on the other: the same even stream before
/// it and behind, with what each side of it has, and no force on the block.
#[test]
fn a_block_that_lets_the_stream_through_feels_nothing() {
    let speed = 0.05;
    for collision in COLLISIONS {
        for (start, end) in [(12.0, 18.0), (12.3, 17.8)] {
            let faces = [[Face::Pressure; 2], [Face::Symmetry; 2], [Face::Symmetry; 2]];
            let through = Obstacle { shape: Box::new(block([start, -3.0, -3.0], [end, 7.0, 7.0])), measure: true };
            let mouth = |surface, flow| Mouth { obstacle: 0, surface: Some(surface), flow };
            let walls = MovingWalls { mouths: vec![mouth(0, -16.0 * speed), mouth(1, 16.0 * speed)], ..Default::default() };
            let mut s = Solver::with_moving_walls(Setup { ramp_steps: 400, ..setup([30, 4, 4], faces, 0.05, collision, [0.0; 3], vec![through]) }, &walls);
            s.set_carried(vec![Carried { still: 0.05, outside: everywhere(0.3), ..Default::default() }], vec![], vec![vec![0.0], vec![1.0]]);
            (0..6000).for_each(|_| s.step());
            let g = s.grid;
            let at = |x: usize| (s.moments64(g.idx(x, 1, 2)).1[0] / speed, s.amount(0, g.idx(x, 1, 2)));
            let (before, after) = (at(6), at(24));
            let feels = s.force[0] / (16.0 * speed * speed);
            println!("{collision:?}, from {start} to {end}: speed and amount {before:.4?} before it and {after:.4?} behind it, the block feels {feels:.4} of the thrust");
            assert!((before.0 - 1.0).abs() < 1e-3 && (after.0 - 1.0).abs() < 1e-3 && (before.1 - 0.3).abs() < 1e-6 && (after.1 - 1.0).abs() < 1e-6);
            assert!(feels.abs() < 0.02, "{feels}");
        }
    }
}

/// Fluid that comes out of a mouth in a wall goes on as a jet: before the mouth goes as much fluid as comes out, with as much
/// momentum, and it has what it was let out with. This one is slow and thick, with a Reynolds number of 48: the still fluid
/// holds back its edge, and its core goes faster for that. On cells half the size both collisions come near the speeds here.
#[test]
fn a_mouth_in_a_wall_blows_a_jet() {
    let speed = 0.06;
    // (a wall that lies along the cells, and one that lies anywhere between them)
    for (collision, end) in [(Collision::Trt, 9.0), (Collision::Trt, 9.3), (Collision::Cumulant, 9.3)] {
        let faces = [[Face::Pressure; 2], [Face::Symmetry; 2], [Face::Symmetry; 2]];
        let nozzle = Obstacle { shape: Box::new(block([4.0, 8.0, 8.0], [end, 16.0, 16.0])), measure: true };
        let what = Setup { ramp_steps: 300, ..setup([36, 24, 24], faces, 0.01, collision, [0.0; 3], vec![nozzle]) };
        let mouth = Mouth { obstacle: 0, surface: Some(1), flow: 64.0 * speed };
        let mut s = Solver::with_moving_walls(what, &MovingWalls { mouths: vec![mouth], ..Default::default() });
        s.set_carried(vec![Carried { still: 0.01, ..Default::default() }], vec![], vec![vec![1.0]]);
        // (until its front has gone by)
        (0..1200).for_each(|_| s.step());
        // (the mean over some time: the sound of its start goes to and fro in the tunnel)
        let (g, times) = (s.grid, 30);
        let (mut along, mut by) = ([(0.0, 0.0); 3], [0.0; 2]);
        for _ in 0..times {
            (0..10).for_each(|_| s.step());
            for (sum, x) in along.iter_mut().zip([9, 12, 16]) {
                let i = g.idx(x, 12, 12);
                *sum = (sum.0 + s.moments64(i).1[0] / speed / f64::from(times), sum.1 + s.amount(0, i) / f64::from(times));
            }
            for (rho, u) in (0..64).map(|k| s.moments64(g.idx(10, 8 + k % 8, 8 + k / 8))) {
                let part = rho * u[0] / (64.0 * speed * f64::from(times));
                by = [by[0] + part, by[1] + part * u[0] / speed];
            }
        }
        println!("{collision:?}, mouth at {end}: speed and amount along the jet {along:.3?}, before the mouth {:.3} of the fluid and {:.3} of its momentum", by[0], by[1]);
        let right = [1.0, 1.026, 1.045];
        assert!(along.iter().zip(right).all(|((u, c), right)| (u - right).abs() < 0.07 && (c - 1.0).abs() < 0.05), "{along:?}");
        assert!(by.iter().all(|v| (v - 1.0).abs() < 0.05), "{by:?}");
    }
}

/// A gas that is lighter than the air rises as fast as the lift says before the air around it holds it back: a layer all over
/// the domain feels nothing else.
#[test]
fn what_is_lighter_is_lifted() {
    let mut s = Solver::new(setup([4; 3], [[Face::Periodic; 2]; 3], 0.02, Collision::Cumulant, [0.0; 3], vec![]));
    s.set_carried(vec![Carried { start: everywhere(0.3), level: 0.1, lifts: [0.0, 1e-5, 4e-5], ..Default::default() }], vec![], vec![]);
    (0..100).for_each(|_| s.step());
    let u = s.moments64(7).1;
    assert!(u[0].abs() < 1e-15 && (u[1] / (100.0 * 0.2 * 1e-5) - 1.0).abs() < 1e-9 && (u[2] / (100.0 * 0.2 * 4e-5) - 1.0).abs() < 1e-9, "{u:?}");
}

/// How long a wave between a gas of the density 1 and one of the density `dens` on top of it takes from one time it is flat to the
/// next, on as many cells as it is long, where the light gas has its own inertia (`own`) or that of the heavy one.
fn half_a_swing(collision: Collision, dens: f64, own: bool) -> f64 {
    let (n, g) = (32, 4e-4);
    let (k, half) = (2.0 * std::f64::consts::PI / n as f64, 0.5 * n as f64);
    let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Symmetry; 2]];
    let mut s = Solver::new(setup([n, 1, n], faces, 1e-3, collision, [0.0; 3], vec![]));
    let start: Amount = Arc::new(move |p| (p[2] - half - 0.08 * half * (k * p[0]).cos() + 0.5).clamp(0.0, 1.0));
    let light = 1.0 - dens;
    s.set_carried(vec![Carried { still: 1e-5, start, range: [0.0, 1.0], lifts: [0.0, 0.0, light * g], lighter: if own { light } else { 0.0 }, ..Default::default() }], vec![], vec![]);
    let high = |s: &Solver| values(s, 0).iter().map(|(p, v)| (1.0 - v) * (k * p[0]).cos()).sum::<f64>();
    let (mut was, mut steps, mut flat) = (high(&s), 0.0, vec![]);
    while flat.len() < 2 {
        s.step();
        steps += 1.0;
        let now = high(&s);
        if was.signum() != now.signum() {
            flat.push(steps - now / (now - was));
        }
        was = now;
    }
    flat[1] - flat[0]
}

/// The lattice's own fluid is as heavy everywhere, and still a light gas gives way as its own weight says. A wave between two gases
/// swings with the square of ω = g k (1 - ρ) / (1 + ρ) times the hyperbolic tangent of half the height of the room over the wave's
/// length by 2 π, so it goes √(2 / (1 + ρ)) times as fast as where the light gas has the inertia of the heavy one.
#[test]
fn a_wave_between_two_gases_swings_by_the_weight_of_both() {
    for collision in COLLISIONS {
        for dens in [0.5, 0.25] {
            let (faster, right) = (half_a_swing(collision, dens, false) / half_a_swing(collision, dens, true), (2.0f64 / (1.0 + dens)).sqrt());
            println!("{collision:?}: a wave under a gas of the density {dens} swings {faster:.3} times as fast by its own inertia, right is {right:.3}");
            assert!((faster / right - 1.0).abs() < 0.03, "{collision:?}: {faster}");
        }
    }
}

/// How fast a ball of a gas of the density `dens` in one of the density 1 starts to rise or sink, as a share of the acceleration of a
/// fall, where it has its own inertia (`own`) or that of what is around it. A quarter of the ball in a corner of mirrors is the whole.
fn starts(collision: Collision, dens: f64, own: bool) -> f64 {
    let (n, r, g, light) = (18, 4.5, 1e-6, 1.0 - dens);
    let mut s = Solver::new(setup([n, n, 2 * n], [[Face::Symmetry; 2]; 3], 1e-3, collision, [0.0; 3], vec![]));
    let inside = in_ball([0.0, 0.0, n as f64], r);
    // (each cell has the share of its 64 parts that are in the ball)
    let start: Amount = Arc::new(move |p| (0..64).filter(|k| inside([p[0] - 0.375 + 0.25 * f64::from(k % 4), p[1] - 0.375 + 0.25 * f64::from(k / 4 % 4), p[2] - 0.375 + 0.25 * f64::from(k / 16)])).count() as f64 / 64.0);
    s.set_carried(vec![Carried { start, range: [0.0, 1.0], lifts: [0.0, 0.0, light * g], lighter: if own { light } else { 0.0 }, ..Default::default() }], vec![], vec![]);
    let speed = |s: &Solver| {
        let of = (0..s.grid.n()).fold([0.0; 2], |sum, i| [sum[0] + s.amount(0, i) * s.moments64(i).1[2], sum[1] + s.amount(0, i)]);
        of[0] / of[1]
    };
    // (the pressure has to find its way round the ball first)
    (0..100).for_each(|_| s.step());
    let first = speed(&s);
    (0..200).for_each(|_| s.step());
    (speed(&s) - first) / 200.0 / g
}

/// A ball that starts to rise takes half its size of the gas around it along, so it gets (1 - ρ) / (ρ + 1/2) times the acceleration
/// of a fall, and (1 - ρ) / (1 + 1/2) with the inertia of that gas.
#[test]
fn a_ball_of_light_gas_starts_to_rise_by_its_own_weight() {
    for collision in COLLISIONS {
        for dens in [0.25, 0.5, 2.0] {
            let (faster, right) = (starts(collision, dens, true) / starts(collision, dens, false), 1.5 / (dens + 0.5));
            println!("{collision:?}: a ball of the density {dens} starts {faster:.3} times as fast by its own inertia, right is {right:.3}");
            assert!((faster / right - 1.0).abs() < 0.06, "{collision:?}: {faster}");
        }
    }
}

/// Light gas on top of heavy gas in a closed room stays at rest, also in a thick fluid and where a box of finer cells ends in it: the
/// slope of the pressure that holds up the one and the other is what the lattice's own fluid feels, and what light gas gets besides.
#[test]
fn light_gas_over_heavy_gas_stays_at_rest() {
    let finer = [Region { lo: [4, 4, 3], hi: [12, 12, 10] }];
    let light = 0.75;
    for (collision, boxes) in COLLISIONS.into_iter().flat_map(|c| [(c, &finer[..0]), (c, &finer[..])]) {
        let faces = [[Face::Periodic; 2], [Face::Wall, Face::Symmetry], [Face::Wall; 2]];
        let mut r = Refined::new(setup([16; 3], faces, 0.1, collision, [0.0; 3], vec![]), boxes, || Box::new(|_| [0.0; 3])).unwrap();
        let start: Amount = Arc::new(|p| (0.4 * (p[2] - 6.0)).clamp(0.0, 1.0));
        r.set_carried(&[Carried { start, range: [0.0, 1.0], lifts: [0.0, 0.0, light * 1e-4], lighter: light, ..Default::default() }], &[], &[]);
        (0..2000).for_each(|_| r.step());
        // (the lift comes at the end of a step, so what is at rest has half of a step's when the step is over)
        let speeds = r.levels.iter().enumerate().flat_map(|(l, level)| {
            let s = &level.solver;
            let half = 0.5 * light * 1e-4 / f64::from(1u32 << l);
            (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).map(move |i| (s.moments64(i).1, half * s.amount(0, i))).map(|(u, half)| size(u[0]).max(size(u[1])).max(size(u[2] - half)))
        });
        let (most, fall) = (speeds.fold(0.0, f64::max), (2.0 * light * 1e-4 * 16.0f64).sqrt());
        println!("{collision:?}, {} boxes: light gas at rest over heavy gas moves with {most:.1e}, and a fall of 16 cells would give {fall:.1e}", boxes.len());
        assert!(most < 1e-3 * fall, "{collision:?}: {most}");
    }
}

/// Unrest in light gas dies out where there is next to no friction, also where a box of finer cells ends in it. The push of light gas's own
/// inertia goes by the pressure round a cell. If the cells on one side of the edge took another than those on the other side end up with, the
/// shortest sound would grow there until the run breaks.
#[test]
fn unrest_in_light_gas_dies_out() {
    let finer = [Region { lo: [4, 4, 3], hi: [12, 12, 10] }];
    // speeds of up to 0.002 cells in a step along each axis, as if by chance
    let unrest = |p: V3| std::array::from_fn(|k| 4e-3 * (((p[0] * 12.9898 + p[1] * 78.233 + p[2] * 37.719 + k as f64 * 11.17).sin() * 43758.5453).rem_euclid(1.0) - 0.5));
    for boxes in [&finer[..0], &finer[..]] {
        let mut r = Refined::new(setup([16; 3], [[Face::Periodic; 2]; 3], 1e-5, Collision::Cumulant, [0.0; 3], vec![]), boxes, || Box::new(|_| [0.0; 3])).unwrap();
        r.set_equilibrium(|p| (1.0, unrest(p)));
        r.set_carried(&[Carried { start: everywhere(1.0), outside: everywhere(1.0), range: [0.0, 1.0], lighter: 0.75, ..Default::default() }], &[], &[]);
        let mut fastest = |steps: usize| {
            (0..steps).for_each(|_| r.step());
            let speeds = r.levels.iter().flat_map(|l| (0..l.solver.grid.n()).filter(|&i| l.solver.flags[i] == FLUID).map(|i| l.solver.moments64(i).1.iter().map(|v| v * v).sum::<f64>().sqrt()));
            speeds.map(size).fold(0.0, f64::max)
        };
        let (was, is) = (fastest(200), fastest(1000));
        println!("{} boxes: unrest in light gas goes from {was:.1e} to {is:.1e} in 1000 steps", boxes.len());
        assert!(is < was, "{} boxes: from {was} to {is}", boxes.len());
    }
}

/// The shortest sound that the cells can have is a speed along an axis that turns from each cell to the next and from each step to the next.
/// Nothing shears in it and nothing goes through the links between the cells, so friction does not know of it, whatever the collision, and
/// walls send it back whole. In light gas, whose own inertia could feed it, it is damped by itself.
#[test]
fn the_shortest_sound_dies_out_in_light_gas() {
    for (collision, ends) in COLLISIONS.into_iter().flat_map(|c| [Face::Periodic, Face::Wall, Face::Symmetry].map(|f| (c, f))) {
        for a in 0..3 {
            let (mut dims, mut faces) = ([4; 3], [[Face::Periodic; 2]; 3]);
            (dims[a], faces[a]) = (12, [ends; 2]);
            let turns = move |p: V3| if p[a] as usize % 2 == 0 { 1.0 } else { -1.0 };
            let left = |light: f64| {
                let mut s = Solver::new(setup(dims, faces, 1e-2, collision, [0.0; 3], vec![]));
                s.set_equilibrium(|p| (1.0, std::array::from_fn(|k| if k == a { 1e-3 * turns(p) } else { 0.0 })));
                s.set_carried(vec![Carried { start: everywhere(1.0), outside: everywhere(1.0), range: [0.0, 1.0], lighter: light, ..Default::default() }], vec![], vec![]);
                (0..100).for_each(|_| s.step());
                let fluid: Vec<usize> = (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).collect();
                let along = |&i: &usize| {
                    let [x, y, z] = s.grid.coords3(i);
                    s.moments64(i).1[a] * turns(s.grid.center(x, y, z))
                };
                fluid.iter().map(along).sum::<f64>() / fluid.len() as f64 / 1e-3
            };
            let (heavy, light) = (left(0.0), left(0.75));
            println!("{collision:?}, {ends:?}, axis {a}: after 100 steps {heavy:.6} of the shortest sound is left, and {light:.6} in light gas");
            assert!((heavy - 1.0).abs() < 1e-9 && size(light) < 0.01, "{collision:?}, {ends:?}, axis {a}: {heavy} and {light}");
        }
    }
}

/// How many times more heat a room full of air lets through from a warm wall to a cold one than air at rest there does, when the
/// flow has come to rest: `n` cells between the two, the floor and the roof insulated. A cube has insulated walls on its two
/// other sides too, and a square room goes on for ever there.
fn nusselt(collision: Collision, n: usize, cube: bool, rayleigh: f64, precision: Precision) -> f64 {
    let (fast, prandtl) = (0.1, 0.71f64);
    let nu = fast * n as f64 * (prandtl / rayleigh).sqrt();
    let still = nu / prandtl;
    let (deep, sides) = if cube { (n + 2, Face::Wall) } else { (1, Face::Periodic) };
    let faces = [[Face::Wall; 2], [sides; 2], [Face::Wall; 2]];
    let mut s = Solver::new(Setup { precision, ..setup([n + 2, deep, n + 2], faces, nu, collision, [0.0; 3], vec![]) });
    let walls = vec![(OfWall::Side(0, 0), at(1.0)), (OfWall::Side(0, 1), at(0.0))];
    // the speed that the difference in heat gives over the height of the room is `fast`
    let lifts = [0.0, 0.0, fast * fast / n as f64];
    s.set_carried(vec![Carried { still, walls, lifts, level: 0.5, start: everywhere(0.5), range: [0.0, 1.0], ..Default::default() }], vec![], vec![]);
    // what goes across the room at the middle, by the stream and by itself
    let across = |s: &Solver| -> f64 {
        let g = s.grid;
        let one = |x: usize, y: usize, z: usize| (s.moments64(g.idx(x, y, z)).1[0], s.amount(0, g.idx(x, y, z)));
        let of = |y: usize, z: usize| {
            let (a, b) = (one(n / 2, y, z), one(n / 2 + 1, y, z));
            0.5 * (a.0 + b.0) * 0.5 * (a.1 + b.1) - still * (b.1 - a.1)
        };
        let rows = if cube { 1..=n } else { 0..=0 };
        let wide = rows.clone().count() as f64;
        rows.map(|y| (1..=n).map(|z| of(y, z)).sum::<f64>()).sum::<f64>() / wide / still
    };
    let turns = (n as f64 / fast) as usize;
    let mut was = 0.0;
    for k in 0..200 {
        (0..turns).for_each(|_| s.step());
        let now = across(&s);
        if k > 20 && (now / was - 1.0).abs() < 1e-5 {
            break;
        }
        was = now;
    }
    was
}

/// Air between a warm wall and a cold one goes round, and takes the heat across that G. de Vahl Davis (1983, Int. J. Numer.
/// Meth. Fluids 3, 249–264) has for a square room: 2.243 and 4.519 times what goes through air at rest at the Rayleigh numbers
/// 10⁴ and 10⁵ (Prandtl number 0.71).
#[test]
fn a_warm_wall_drives_the_air_round() {
    for (collision, n, rayleigh, want) in [(Collision::Trt, 32, 1e4f64, 2.243), (Collision::Trt, 48, 1e5, 4.519), (Collision::Cumulant, 32, 1e4, 2.243)] {
        let is = nusselt(collision, n, false, rayleigh, Precision::Double);
        println!("{collision:?}, Rayleigh number {rayleigh:.0e} on {n} cells: Nusselt number {is:.3} for {want}");
        assert!((is / want - 1.0).abs() < 0.03, "{collision:?}: {is} for {want}");
    }
}

/// The same in a cube, against E. Tric, G. Labrosse & M. Betrouni (2000, Int. J. Heat Mass Transfer 43, 4043–4056): the mean
/// over the warm wall is 1.0700, 2.0542, 4.3371 and 8.6407 at the Rayleigh numbers 10³ to 10⁶.
fn in_a_cube(runs: &[(Collision, usize, f64, f64)]) {
    for &(collision, n, rayleigh, want) in runs {
        let is = nusselt(collision, n, true, rayleigh, Precision::Single);
        println!("lbm-heated-cavity {collision:?}, a cube with {n} cells, Rayleigh number {rayleigh:.0e}: Nusselt number {is:.4} for {want} ({:+.2} %)", 100.0 * (is / want - 1.0));
        assert!((is / want - 1.0).abs() < 0.03, "{collision:?}: {is} for {want}");
    }
}

#[test]
#[ignore = "minutes; `cargo xtask validate lbm-heated-cavity --tier standard` runs it"]
fn a_warm_wall_drives_the_air_round_in_a_cube() {
    in_a_cube(&[(Collision::Trt, 32, 1e4, 2.0542), (Collision::Cumulant, 32, 1e4, 2.0542), (Collision::Trt, 48, 1e5, 4.3371), (Collision::Cumulant, 48, 1e5, 4.3371)]);
}

#[test]
#[ignore = "an hour; `cargo xtask validate lbm-heated-cavity --tier full` runs it"]
fn the_same_with_thin_layers_at_the_walls() {
    in_a_cube(&[(Collision::Trt, 80, 1e6, 8.6407), (Collision::Cumulant, 80, 1e6, 8.6407)]);
}

/// A flow with one box in another round what is on the floor, x and y from one end to the other.
fn boxes(collision: Collision, solids: Vec<Obstacle>, walls: &MovingWalls) -> Refined {
    let faces = [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Wall; 2]];
    let u = [0.08, 0.0, 0.0];
    let base = Setup { smagorinsky: Some(0.14), ramp_steps: 50, ..setup([36, 20, 18], faces, 1e-4, collision, u, solids) };
    let regions = [Region { lo: [10, 4, 1], hi: [26, 16, 12] }, Region { lo: [6, 6, 1], hi: [24, 18, 16] }];
    Refined::with_moving_walls(base, &regions, || Box::new(move |_| u), walls).unwrap()
}

/// What is the same everywhere stays the same to the last bit with finer cells as well, past a block with a mouth that blows
/// and one that draws in, and when the boxes move.
#[test]
fn what_is_the_same_everywhere_stays_so_in_finer_boxes() {
    for collision in COLLISIONS {
        let mouth = |surface, flow| Mouth { obstacle: 0, surface: Some(surface), flow };
        let walls = MovingWalls { mouths: vec![mouth(5, 4.0 * 0.05), mouth(1, -4.0 * 0.03)], ..Default::default() };
        let mut r = boxes(collision, vec![solid(block([15.1, 8.0, 2.2], [17.1, 10.0, 4.2]))], &walls);
        let same = Carried { start: everywhere(0.7), outside: everywhere(0.7), still: 1e-4, lifts: [0.0, 0.0, 1e-5], level: 0.2, ..Default::default() };
        let front = Carried { start: Arc::new(|p| f64::from(p[0] > 14.0)), outside: everywhere(1.0), range: [0.0, 1.0], still: 1e-4, ..Default::default() };
        let source = Source { at: ball([20.0, 10.0, 6.0], 2.0), during: [0.0, 1e9], course: None, fluid: 0.1, has: vec![Some(0.7); 2], gives: vec![] };
        r.set_carried(&[same, front], &[source], &[vec![0.7; 2], vec![0.0; 2]]);
        let look = |r: &Refined, when: &str| {
            let ends = |k| r.levels.iter().map(|l| ends(&l.solver, k)).fold((f64::INFINITY, f64::NEG_INFINITY), |a, b| (a.0.min(b.0), a.1.max(b.1)));
            let (least, most) = ends(1);
            println!("{collision:?}, {when}: a front between 0 and 1 is between {least:.2e} and 1 + {:.2e}", most - 1.0);
            assert!(r.whole_amount(0) > 0.0 && ends(0) == (0.7, 0.7), "{collision:?}, {when}: {:?}", ends(0));
            assert!(least > -1e-3 && most < 1.0 + 1e-3, "{collision:?}, {when}: {least} to {most}");
        };
        (0..60).for_each(|_| r.step());
        look(&r, "in the boxes");
        r.apply_regrid(&[Region { lo: [8, 4, 1], hi: [27, 16, 12] }, Region { lo: [8, 6, 1], hi: [30, 18, 15] }]).unwrap();
        look(&r, "in new boxes");
        (0..60).for_each(|_| r.step());
        look(&r, "a while later");
    }
}

/// A cloud that goes through a box of finer cells comes out of it as large, as wide and as far on as without the box.
#[test]
fn a_cloud_goes_through_a_finer_box() {
    let (u, spread, from) = ([0.08, 0.0, 0.0], 2.5, [12.0, 10.0, 10.0]);
    let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]];
    let cloud = move |p: V3| (-(0..3).map(|a| (p[a] - from[a]).powi(2)).sum::<f64>() / (2.0 * spread * spread)).exp();
    let what = Carried { start: Arc::new(cloud), still: 0.004, ..Default::default() };
    let run = |regions: &[Region]| {
        let mut r = Refined::new(setup([64, 20, 20], faces, 0.01, Collision::Trt, u, vec![]), regions, || Box::new(move |_| u)).unwrap();
        r.set_carried(&[what.clone()], &[], &[]);
        let had = r.whole_amount(0);
        (0..450).for_each(|_| r.step());
        // (it is past the box again, on the coarsest cells)
        let all = values(&r.levels[0].solver, 0);
        let whole: f64 = all.iter().map(|v| v.1).sum();
        let mean = |f: &dyn Fn(V3) -> f64| all.iter().map(|(p, v)| v * f(*p)).sum::<f64>() / whole;
        let middle = mean(&|p| p[0]);
        [r.whole_amount(0) / had, middle, mean(&|p| (p[0] - middle).powi(2)), mean(&|p| (p[1] - 10.0).powi(2)), all.iter().map(|v| v.1).fold(0.0, f64::max)]
    };
    let (plain, boxed) = (run(&[]), run(&[Region { lo: [20, 5, 5], hi: [34, 15, 15] }]));
    // (what the stream and its own spreading make of it)
    let wide = spread * spread + 2.0 * 0.004 * 450.0;
    let right = [1.0, from[0] + u[0] * 450.0, wide, wide, (spread * spread / wide).powf(1.5)];
    println!("whole, middle, width along and across, most: {right:.4?} is right, {plain:.4?} without the box, {boxed:.4?} through it");
    // (some of the gas goes along the edges where two sides of the box meet)
    for (got, lost) in [(plain, 1e-9), (boxed, 3e-3)] {
        assert!((got[0] - 1.0).abs() < lost && (got[1] - right[1]).abs() < 0.1, "{got:?} for {right:?}");
        assert!((got[2] / wide - 1.0).abs() < 0.05 && (got[3] / wide - 1.0).abs() < 0.05 && (got[4] / right[4] - 1.0).abs() < 0.2, "{got:?} for {right:?}");
    }
}

/// What a source lets out in a stream comes out of the boxes round it: how much of `d` there is behind them, with a source in the
/// middle of a channel `wide` cells wide.
fn behind_boxes(wide: usize, regions: &[Region], d: f64) -> f64 {
    let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]];
    let (u, middle) = ([0.1, 0.0, 0.0], wide as f64 / 2.0);
    let mut r = Refined::new(setup([44, wide, wide], faces, 0.02, Collision::Trt, u, vec![]), regions, || Box::new(move |_| u)).unwrap();
    r.set_carried(&[Carried { still: 0.02, ..Default::default() }], &[giving(ball([12.6, middle, middle], 2.5), d)], &[]);
    (0..700).for_each(|_| r.step());
    let (s, g) = (&r.levels[0].solver, r.levels[0].solver.grid);
    let out = (0..g.ny * g.nz).map(|k| g.idx(34, k % g.ny, k / g.ny)).map(|i| s.moments64(i).0 * s.moments64(i).1[0] * s.amount(0, i)).sum();
    println!("{} boxes, {wide} cells wide: {out:.4} comes out of {d}", regions.len());
    out
}

/// A source that lies half in a box lets out what it says, also with gas along the edges where the box's sides meet.
#[test]
fn a_source_half_in_a_finer_box_lets_out_what_it_says() {
    for (wide, region) in [(20, Region { lo: [6, 3, 3], hi: [14, 17, 17] }), (14, Region { lo: [6, 3, 3], hi: [14, 11, 11] })] {
        let out = behind_boxes(wide, &[region], 0.5);
        assert!((out / 0.5 - 1.0).abs() < 0.002, "{out}");
    }
}

/// So does one with one box in another round it.
#[test]
fn a_source_in_two_finer_boxes_lets_out_what_it_says() {
    let out = behind_boxes(20, &[Region { lo: [6, 3, 3], hi: [22, 17, 17] }, Region { lo: [4, 3, 3], hi: [16, 25, 25] }], 0.5);
    assert!((out / 0.5 - 1.0).abs() < 0.002, "{out}");
}

/// A zone whose every cell loses as much, as the leaves of a tree cool the air, loses as much for its size where its cells are
/// finer.
#[test]
fn a_zone_half_in_a_finer_box_takes_as_much_for_its_size() {
    let region = Region { lo: [6, 4, 4], hi: [13, 12, 12] };
    let mut r = Refined::new(setup([16; 3], [[Face::Wall; 2]; 3], 0.05, Collision::Trt, [0.0; 3], vec![]), &[region], || Box::new(|_| [0.0; 3])).unwrap();
    // (6 by 4 by 4 of the large cells, half of them in the box)
    let zone = Place::Each(Arc::new(|p: V3| (4.0..10.0).contains(&p[0]) && (6.0..10.0).contains(&p[1]) && (6.0..10.0).contains(&p[2])));
    r.set_carried(&[Carried { still: 0.05, start: everywhere(1.0), ..Default::default() }], &[giving(zone, -1e-3)], &[]);
    let before = r.whole_amount(0);
    (0..100).for_each(|_| r.step());
    let took = (before - r.whole_amount(0)) / (1e-3 * 96.0 * 100.0);
    println!("a zone half in a finer box takes {took:.5} of what it should");
    assert!((took - 1.0).abs() < 1e-3, "{took}");
}

/// A source whose strength has a course in time lets out as much as the course has over each stretch of it, in large cells and where
/// they are finer.
#[test]
fn a_source_follows_its_course() {
    // (it grows as the square of time, and is at its most at the 100th step)
    let grows: Course = Arc::new(|[from, to]| (to.powi(3) - from.powi(3)) / (3e4 * (to - from)));
    let half_in = Region { lo: [6, 4, 4], hi: [13, 12, 12] };
    for boxes in [&[][..], &[half_in]] {
        let mut r = Refined::new(setup([16; 3], [[Face::Wall; 2]; 3], 0.05, Collision::Trt, [0.0; 3], vec![]), boxes, || Box::new(|_| [0.0; 3])).unwrap();
        let source = Source { course: Some(grows.clone()), ..giving(ball([7.0, 8.0, 8.0], 2.5), 0.2) };
        r.set_carried(&[Carried { still: 0.05, ..Default::default() }], &[source], &[]);
        for (before, steps) in [(0, 30), (30, 100)] {
            (before..steps).for_each(|_| r.step());
            let had = r.whole_amount(0) / (0.2 * (steps as f64).powi(3) / 3e4);
            println!("{} boxes: after {steps} steps there is {had:.5} of what the course has", boxes.len());
            assert!((had - 1.0).abs() < if boxes.is_empty() { 1e-9 } else { 1e-3 }, "{had}");
        }
    }
}

/// What changes evenly from place to place goes with a stream past the sides, the edges and the corners of a finer box as if it
/// were not there.
#[test]
fn an_even_slope_goes_past_a_finer_box() {
    let (slope, u) = ([0.02, -0.01, 0.015], [0.06, 0.03, -0.04]);
    for collision in COLLISIONS {
        let faces = [[Face::Velocity; 2]; 3];
        let region = Region { lo: [7; 3], hi: [13; 3] };
        let mut r = Refined::new(setup([20; 3], faces, 0.05, collision, u, vec![]), &[region], || Box::new(move |_| u)).unwrap();
        let right = move |p: V3, t: f64| 5.0 + (0..3).map(|a| slope[a] * (p[a] - u[a] * t)).sum::<f64>();
        let start: Amount = Arc::new(move |p| right(p, 0.0));
        r.set_carried(&[Carried { still: 0.03, start: start.clone(), outside: start, ..Default::default() }], &[], &[]);
        (0..3).for_each(|_| r.step());
        // (what the sides of the domain make of it has come three cells in)
        let far = |p: &V3| p.iter().all(|x| (4.5..15.5).contains(x));
        let off = r.levels.iter().flat_map(|l| values(&l.solver, 0)).filter(|(p, _)| far(p)).map(|(p, v)| (v - right(p, 3.0)).abs()).fold(0.0, f64::max);
        println!("{collision:?}: a slope of 0.02 a cell is off by {off:.1e}");
        // (what a stream takes along in a step is right to the second order in its speed, and that differs with the step)
        assert!(off < 1e-3 * slope[0], "{collision:?}: {off}");
    }
}

/// Heat goes through a layer at rest as fast in finer cells, from a floor that gives it to a lid with a temperature of its own.
#[test]
fn heat_goes_through_a_layer_with_a_finer_box_on_the_floor() {
    let faces = [[Face::Periodic; 2], [Face::Periodic; 2], [Face::Wall; 2]];
    let regions = [Region { lo: [3, 3, 1], hi: [11, 11, 7] }];
    let (gives, still) = (0.01, 0.05);
    let right = move |z: f64| 20.0 + gives / still * (13.0 - z);
    for collision in COLLISIONS {
        let mut r = Refined::new(setup([14, 14, 14], faces, 0.1, collision, [0.0; 3], vec![]), &regions, || Box::new(|_| [0.0; 3])).unwrap();
        let what = Carried { still, walls: vec![(OfWall::Side(2, 1), at(20.0))], start: Arc::new(move |p| right(p[2])), ..Default::default() };
        r.set_carried(&[what], &[giving(Place::Wall(OfWall::Side(2, 0)), gives)], &[]);
        (0..1000).for_each(|_| r.step());
        let off = |level: usize| values(&r.levels[level].solver, 0).into_iter().map(|(p, v)| (v - right(p[2])).abs()).fold(0.0, f64::max);
        println!("{collision:?}: over a floor that gives heat, half of it in a box, off by {:.1e} and in the box {:.1e} of {:.2} degrees", off(0), off(1), right(1.0) - 20.0);
        // (beside a wall the ghosts of the box have no line to be on, and what the fluid has changes much there)
        assert!(off(0) < 2e-3 * (right(1.0) - 20.0) && off(1) < 1e-2 * (right(1.0) - 20.0), "{collision:?}: {} and {}", off(0), off(1));
    }
}

/// The graphics card carries all of it as the processor does.
#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::refine::{Adapt, Criterion};
    use fluidcraft::sim::Sim;

    /// A warm block on a floor that things go through, both with the law of the wall, in a stream that heat lifts: with a mouth that
    /// blows and one that draws, a ball that lets out more and more smoke with fluid of its own, and a wall that gives some. The heat
    /// may take away some of the fluid's density.
    fn everything(collision: Collision, precision: Precision, regions: &[Region], lighter: f64) -> Refined {
        let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]];
        let u = [0.06, 0.0, 0.0];
        let on = Obstacle { shape: Box::new(block([11.3, 7.0, -2.0], [16.2, 12.4, 6.6])), measure: true };
        let base = Setup { smagorinsky: Some(0.14), ramp_steps: 40, precision, ..setup([36, 20, 18], faces, 1e-5, collision, u, vec![on]) };
        let mouth = |surface, flow| Mouth { obstacle: 0, surface: Some(surface), flow };
        let walls = MovingWalls { law: true, mouths: vec![mouth(5, 0.8), mouth(1, -0.6)], ..Default::default() };
        let mut all = Refined::with_moving_walls(base, regions, || Box::new(move |_| u), &walls).unwrap();
        let through = vec![(OfWall::Obstacle(0, Some(0)), at(1.0)), (OfWall::Side(2, 0), Behind { value: 0.5, resists: 20.0 })];
        let heat = Carried { still: 1e-3, schmidt: 0.85, lifts: [0.0, 0.0, 2e-4], lighter, walls: through, ..Default::default() };
        let smoke = Carried { still: 2e-3, start: Arc::new(|p: V3| 0.1 + 0.05 * (0.4 * p[0]).sin() * (0.3 * p[2]).cos()), outside: everywhere(0.1), ..Default::default() };
        let cloud = Source { fluid: 0.2, has: vec![None, Some(0.9)], gives: vec![0.05, 0.0], during: [12.5, 70.25], course: Some(Arc::new(|[from, to]| 0.005 * (from + to))), at: ball([24.0, 9.0, 5.0], 2.6) };
        let from = Source { gives: vec![0.0, 2e-3], ..giving(Place::Wall(OfWall::Obstacle(0, Some(3))), 0.0) };
        all.set_carried(&[heat, smoke], &[cloud, from], &[vec![0.8, 0.3], vec![0.0, 0.0]]);
        all
    }

    /// How far apart the velocities of two runs are on their level `l`, as a share of the stream: over the cells of fluid, the root
    /// of the mean square and the most at one cell, with the cell it is at; and how far apart what the fluid carries is.
    fn apart(a: &mut Sim, b: &mut Sim, l: usize) -> ([f64; 2], [usize; 3], [f64; 2]) {
        let (a, b) = (&a.levels().levels[l].solver, &b.levels().levels[l].solver);
        let fluid = || (0..a.grid.n()).filter(|&i| a.flags[i] == FLUID);
        let far = |i: usize| (0..3).map(|k| size(a.moments64(i).1[k] - b.moments64(i).1[k]) / 0.06).fold(0.0, f64::max);
        let (sum, cells, most, at) = fluid().map(|i| (far(i), i)).fold((0.0f64, 0usize, 0.0f64, 0), |(s, n, m, j), (v, i)| {
            (s + v * v, n + 1, m.max(v), if v > m { i } else { j })
        });
        let square = (sum / cells as f64).sqrt();
        ([square, most], a.grid.coords3(at), [0, 1].map(|k| fluid().map(|i| size(a.amount(k, i) - b.amount(k, i))).fold(0.0, f64::max)))
    }

    /// Rounding alone moves the slow air behind the block more and more from step to step, where the law of the wall answers to
    /// little: the processor's single and double precision end up as far apart as the card and the processor. So that is what the
    /// card is held against there. Where there are two boxes they go further out before the last steps, while the ball still lets out
    /// smoke. A card's own compiler may add the sums of a collision in another order (Microsoft's does), and in a flow that swings
    /// that tells at one cell long before it tells in the field. So the field is held to the mean over its cells, and one cell by
    /// itself only to a wide bound: a kernel that is wrong is far out over the whole field, and in the forces above. Microsoft's own
    /// driver in a machine without a card is twenty times further out than a card of software at that one cell (5.7e-4 of the
    /// stream) and twenty times the processor's own rounding over the field (8.5e-6 against 4.4e-7, on the finest of three levels),
    /// and no further out in what the fluid carries, where a wrong kernel is out by more than a thousandth everywhere. So the two
    /// bounds below are set by that driver, and a wrong kernel is still two orders of magnitude outside them.
    #[test]
    fn the_graphics_card_carries_it_as_the_processor_does() {
        let boxes = [Region { lo: [9, 4, 1], hi: [27, 16, 10] }, Region { lo: [2, 2, 1], hi: [28, 20, 15] }];
        for (collision, boxes) in COLLISIONS.into_iter().flat_map(|c| [&boxes[..0], &boxes[..1], &boxes].map(|b| (c, b))) {
            let both = [Precision::Single, Precision::Double];
            // (each collision and each sort of boxes with warm air that has its own inertia and with some that has not)
            let lighter = if (boxes.len() + usize::from(collision == Collision::Cumulant)) % 2 == 0 { 0.6 } else { 0.0 };
            let run = |precision, gpu| {
                let mut sim = Sim::with_levels(everything(collision, precision, boxes, lighter), gpu).expect("a graphics card");
                assert_eq!(sim.is_gpu(), gpu);
                let early = [15, 40].map(|steps| sim.advance(steps));
                if boxes.len() == 2 {
                    let keep = vec![([7.0, 3.0, 1.0], [29.0, 17.0, 11.0]), ([9.5, 4.5, 1.0], [25.0, 14.5, 8.5])];
                    let to = Adapt { criterion: Criterion::Vorticity, threshold: 1e9, u_ref: 0.06, max_cells: 0, keep, clear: 2 };
                    assert!(sim.regrid(&to).unwrap().changed.iter().all(|&c| c), "the boxes have not moved");
                }
                let forces = [early[0], early[1], sim.advance(65)];
                (sim, forces)
            };
            let mut cpu = both.map(|precision| run(precision, false));
            let [(single, _), (double, _)] = &mut cpu;
            let rounding: Vec<[f64; 2]> = (0..=boxes.len()).map(|l| apart(single, double, l).0).collect();
            for (precision, (cpu, forces)) in both.into_iter().zip(&mut cpu).filter(|(p, _)| *p == Precision::Single || fluidcraft::preflight::gpu_has_f64()) {
                let what = format!("{collision:?}, {precision:?}, {} levels, {lighter} lighter", 1 + boxes.len());
                let (mut gpu, theirs) = run(precision, true);
                for (a, b) in forces.iter().zip(&theirs) {
                    let (size, off) = (0..3).fold((0.0f64, 0.0f64), |(s, d), k| (s.max(a[k].abs()), d.max((a[k] - b[k]).abs())));
                    println!("{what}: the forces are {:.1e} apart", off / size);
                    assert!(off < 3e-5 * size, "{what}: {a:?} and {b:?}");
                }
                for (l, [own, own_most]) in rounding.iter().enumerate() {
                    let ([square, most], at, has) = apart(cpu, &mut gpu, l);
                    let how = format!("{square:.1e} over the cells and {most:.1e} at one of them, of the stream, at {at:?}");
                    println!("{what}: on level {l} the velocities are {how} (rounding alone {own:.1e} and {own_most:.1e}), and what the fluid has {:.1e} and {:.1e}", has[0], has[1]);
                    assert!(square < 2e-5 + 6.0 * own && most < 3e-3 && has.iter().all(|v| *v < 3e-5), "{what}, level {l}: {how}, and the fluid {has:?}");
                }
            }
        }
    }

    /// The means of all that are the same too, those of what the fluid carries with them.
    #[test]
    fn the_graphics_card_has_the_same_means_of_it() {
        let boxes = [Region { lo: [9, 4, 1], hi: [27, 16, 10] }];
        for (collision, lighter) in COLLISIONS.into_iter().zip([0.6, 0.0]) {
            let run = |gpu| {
                let mut all = everything(collision, Precision::Single, &boxes, lighter);
                all.keep_means(Looks { from: 20, every: 6 });
                let mut sim = Sim::with_levels(all, gpu).expect("a graphics card");
                for steps in [15, 40, 9] {
                    sim.advance(steps);
                }
                sim
            };
            let (mut cpu, mut gpu) = (run(false), run(true));
            for l in 0..2 {
                let (a, b) = (&cpu.levels().levels[l].solver, &gpu.levels().levels[l].solver);
                assert_eq!((a.looks(), b.looks()), ((8, 20), (8, 20)));
                let (mut off, mut most) = ([0.0f64; 4], [0.0f64; 4]);
                for i in (0..a.grid.n()).filter(|&i| a.flags[i] == FLUID) {
                    let of = |s: &Solver| {
                        let (m, has) = (s.mean(i).unwrap(), [0, 1].map(|k| s.mean_amount(k, i).unwrap()));
                        [m.velocity[0], m.swings[0].max(m.swings[1]).sqrt(), has[0][0], has[1][1].sqrt()]
                    };
                    let (x, y) = (of(a), of(b));
                    for k in 0..4 {
                        off[k] = off[k].max(size(x[k] - y[k]));
                        most[k] = most[k].max(size(x[k]));
                    }
                }
                println!("{collision:?}, level {l}: speed, swings, heat and the swings of the smoke are {off:?} apart of {most:?}");
                assert!((0..4).all(|k| off[k] < 1e-3 * most[k] && most[k] > 0.0), "{collision:?}, level {l}: {off:?} of {most:?}");
            }
        }
    }
}
