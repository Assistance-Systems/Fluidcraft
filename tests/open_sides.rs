// SPDX-License-Identifier: AGPL-3.0-or-later
//! Open sides with the air at rest outside (`Solver::calm_outside`): how a draught through them dies out, that a stream along them gets the
//! air it needs through them, and that they do not set the air of a room going.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, V3};
use fluidcraft::solver::{everywhere, Carried, Collision, Face, Pops, Setup, Solver, FLUID};

/// How far it is through the tube, in cells.
const LONG: f64 = 40.0;
/// How fast the air goes through it at the start, and across it.
const START: V3 = [0.03, 0.02, -0.01];
/// How far it is between two open sides with a stream along them, and how long its waves are.
const WIDE: f64 = 20.0;
const WAVE: f64 = 32.0;
/// How fast it goes through them: so slow that ρu²/2 is next to nothing.
const WEAK: f64 = 1e-4;

fn setup(dims: [usize; 3], faces: [[Face; 2]; 3], nu: f64, collision: Collision, precision: Precision, velocity: impl Fn(V3) -> V3 + Send + Sync + 'static) -> Setup {
    Setup {
        grid: Grid::new(dims, [0.5; 3], 1.0),
        collision,
        faces,
        nu,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(velocity),
        ramp_steps: 0,
        incompressible: collision == Collision::Trt,
        sponge: None,
        precision,
    }
}

/// A tube along `axis` that is open at both ends and goes on for ever to the sides.
fn tube(axis: usize, collision: Collision, precision: Precision) -> Solver {
    let mut faces = [[Face::Periodic; 2]; 3];
    faces[axis] = [Face::Pressure; 2];
    let mut dims = [3; 3];
    dims[axis] = LONG as usize + 2;
    let velocity: V3 = std::array::from_fn(|a| START[(a + 3 - axis) % 3]);
    Solver::new(setup(dims, faces, 0.005, collision, precision, move |_| velocity))
}

/// How fast the air in the middle cell goes along the tube and across it.
fn middle(s: &Solver, axis: usize) -> V3 {
    let mut at = [1; 3];
    at[axis] = LONG as usize / 2;
    let (_, u) = s.moments64(s.grid.idx(at[0], at[1], at[2]));
    std::array::from_fn(|a| u[(a + axis) % 3])
}

/// Air that stands still outside has to get its speed at the end where it comes in, which leaves the pressure -u²/2 there, and nothing
/// pushes it. So L du/dt = -u²/2, and the stream dies out as u₀ / (1 + u₀ t / 2L). What comes in has no speed across the tube, so
/// that the stream across is gone when the tube has got new air, after 2L (√e - 1) / u₀.
///
/// Where the air outside goes along with that inside, as in a wind, nothing slows it.
#[test]
fn a_draught_through_still_air_dies_out() {
    for axis in 0..3 {
        for collision in [Collision::Trt, Collision::Cumulant] {
            for precision in [Precision::Single, Precision::Double] {
                let what = format!("along axis {axis}, {collision:?}, {precision:?}");
                let (mut calm, mut wind) = (tube(axis, collision, precision), tube(axis, collision, precision));
                calm.calm_outside();
                for n in 1..=5 {
                    (0..500).for_each(|_| {
                        calm.step();
                        wind.step();
                    });
                    let (u, on) = (middle(&calm, axis), middle(&wind, axis));
                    let exact = START[0] / (1.0 + START[0] * 500.0 * n as f64 / (2.0 * LONG));
                    println!("{what}, step {}: {:.5} for {exact:.5}, across {:.1e} {:.1e}; in a wind {:.5} {:.5} {:.5}", 500 * n, u[0], u[1], u[2], on[0], on[1], on[2]);
                    assert!((u[0] / exact - 1.0).abs() < 5e-3, "{what}: {} for {exact}", u[0]);
                    assert!(n < 4 || u[1].abs().max(u[2].abs()) < 1e-5, "{what}: {u:?} is left across the tube");
                    assert!((on[0] / START[0] - 1.0).abs() < 0.01, "{what}: {on:?} in a wind");
                }
            }
        }
    }
}

/// Air between two open sides that goes out through them and in again, in waves of `WAVE` cells along them, without an eddy:
/// u = ∇(cosh kx cos kz).
fn waves(axis: usize, along: usize, collision: Collision, precision: Precision) -> Solver {
    let mut faces = [[Face::Periodic; 2]; 3];
    faces[axis] = [Face::Pressure; 2];
    let mut dims = [3; 3];
    (dims[axis], dims[along]) = (WIDE as usize + 2, WAVE as usize);
    let k = std::f64::consts::TAU / WAVE;
    let velocity = move |p: V3| {
        let (x, z) = (k * (p[axis] - 1.0 - 0.5 * WIDE), k * (p[along] - 0.5));
        let mut u = [0.0; 3];
        (u[axis], u[along]) = (x.sinh() * z.cos(), -x.cosh() * z.sin());
        u.map(|u| WEAK / (0.5 * k * WIDE).sinh() * u)
    };
    Solver::new(setup(dims, faces, 0.001, collision, precision, velocity))
}

/// How strong the stream through the cells beside the two sides is that goes out as cos kz.
fn through(s: &Solver, axis: usize, along: usize) -> f64 {
    let (g, k) = (s.grid, std::f64::consts::TAU / WAVE);
    let beside = |i: usize| match g.coords3(i)[axis] {
        1 => -1.0,
        x if x == WIDE as usize => 1.0,
        _ => 0.0,
    };
    (0..g.n()).map(|i| beside(i) * s.moments64(i).1[axis] * (k * g.coords3(i)[along] as f64).cos()).sum::<f64>()
}

/// Nothing holds this stream but the little friction in it, since the pressure at both sides is that of the surroundings. In a wind the
/// pressure beside a side falls where the stream along it gets faster, and the stream is gone in no time.
#[test]
fn a_stream_along_an_open_side_takes_in_what_it_needs() {
    for (axis, along) in [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)] {
        for collision in [Collision::Trt, Collision::Cumulant] {
            for precision in [Precision::Single, Precision::Double] {
                let (mut calm, mut wind) = (waves(axis, along, collision, precision), waves(axis, along, collision, precision));
                calm.calm_outside();
                let start = through(&calm, axis, along);
                let mut left = [0.0; 2];
                for n in 1..=4 {
                    (0..50).for_each(|_| {
                        calm.step();
                        wind.step();
                    });
                    left = [&calm, &wind].map(|s| through(s, axis, along) / start);
                    println!("sides across axis {axis}, waves along {along}, {collision:?}, {precision:?}, step {}: {:.3} is left, in a wind {:.3}", 50 * n, left[0], left[1]);
                }
                // (friction takes 2 ν k² of it in a step, as it takes twice that of the energy)
                let k = std::f64::consts::TAU / WAVE;
                assert!((left[0] / (-2.0 * 0.001 * k * k * 200.0).exp() - 1.0).abs() < 0.01, "{collision:?}, {precision:?}: {} is left", left[0]);
                assert!(left[1] < 0.05, "{collision:?}, {precision:?}: {} is left in a wind", left[1]);
            }
        }
    }
}

/// A room that is open all round but for its floor, with air that turns this way and that at the start.
fn room(collision: Collision, precision: Precision) -> Solver {
    let mut faces = [[Face::Pressure; 2]; 3];
    faces[2][0] = Face::Wall;
    let k = std::f64::consts::TAU / 12.0;
    let turns = move |p: V3| {
        let (x, y, z) = (k * p[0], k * p[1], k * p[2]);
        [y.sin() + (0.7 * z).cos(), (1.1 * z).sin() + (0.8 * x).cos(), (0.9 * x).sin() + y.cos()].map(|u| 0.02 * u)
    };
    let nu = if collision == Collision::Trt { 0.01 } else { 1e-3 };
    let mut s = Solver::new(setup([20, 18, 16], faces, nu, collision, precision, turns));
    s.calm_outside();
    s
}

/// The largest speed in the room, and the energy of its air.
fn stirs(s: &Solver) -> (f64, f64) {
    let squares: Vec<f64> = (0..s.grid.n()).filter(|&i| s.flags[i] == FLUID).map(|i| s.moments64(i).1.iter().map(|u| u * u).sum()).collect();
    assert!(squares.iter().all(|u| u.is_finite()));
    (squares.iter().fold(0.0, |a: f64, b| a.max(*b)).sqrt(), 0.5 * squares.iter().sum::<f64>())
}

/// The air of an open room comes to rest when nothing drives it. By what the cells beside them do, the edges where two open sides meet
/// would keep a stream going that comes in along two of them and goes out along the two others.
#[test]
fn the_air_of_an_open_room_comes_to_rest() {
    for collision in [Collision::Trt, Collision::Cumulant] {
        for precision in [Precision::Single, Precision::Double] {
            let mut s = room(collision, precision);
            let (start, first) = stirs(&s);
            let mut before = first;
            for n in 1..=8 {
                (0..500).for_each(|_| s.step());
                let (fast, energy) = stirs(&s);
                println!("{collision:?}, {precision:?}, step {}: at most {fast:.5} of {start:.5}, energy {energy:.2e} of {first:.2e}", 500 * n);
                assert!(energy < before, "{collision:?}, {precision:?}: energy {energy} from {before} at step {}", 500 * n);
                before = energy;
            }
            let (fast, _) = stirs(&s);
            assert!(fast < 2.0 * 18.0 / 4000.0, "{collision:?}, {precision:?}: {fast} is left of {start}");
        }
    }
}

/// The rooms of the tests of unrest: open sides that meet each other, walls, mirrors and sides that go on round.
fn rooms() -> [[[Face; 2]; 3]; 4] {
    use Face::{Periodic, Pressure, Symmetry, Wall};
    [
        [[Pressure; 2]; 3],
        [[Wall, Pressure], [Pressure, Symmetry], [Wall, Pressure]],
        [[Pressure, Symmetry], [Periodic; 2], [Symmetry, Pressure]],
        [[Wall; 2], [Pressure; 2], [Pressure, Wall]],
    ]
}

/// Unrest of every kind that the lattice can hold gets weaker at every step, however open sides, walls, mirrors and sides that go on round
/// meet: Σ f²/w, where f is what a population has more than at rest. (No side makes more of it, and no collision.) As weak as here it
/// is so to the last digits but few, since the fluid's own speed counts for nothing.
#[test]
fn unrest_dies_out_wherever_open_sides_meet_others() {
    for (k, faces) in rooms().into_iter().enumerate() {
        for (collision, smagorinsky) in [(Collision::Trt, None), (Collision::Trt, Some(0.14)), (Collision::Cumulant, None)] {
            let what = format!("room {k}, {collision:?}{}", if smagorinsky.is_some() { " with eddies" } else { "" });
            let mut s = Solver::new(Setup { smagorinsky, ..setup([9, 8, 7], faces, 1e-5, collision, Precision::Double, |_| [0.0; 3]) });
            s.calm_outside();
            // (numbers without any order, but the same ones every time)
            let mut seed = 20261230u64;
            let any = |_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                1e-9 * ((seed >> 33) as f64 / (1u64 << 31) as f64 - 0.5)
            };
            let noise = Pops::Double((0..s.grid.n() * s.lat.q).map(any).collect());
            s.set_populations(&noise, 0).unwrap();
            let unrest = |s: &Solver| -> f64 {
                let Pops::Double(f) = s.populations() else { unreachable!("in double precision") };
                let cells = f.chunks_exact(s.lat.q).zip(&s.flags).filter(|(_, flag)| **flag == FLUID);
                cells.flat_map(|(f, _)| f.iter().zip(s.lat.w64).map(|(f, w)| f * f / w)).sum()
            };
            s.step();
            let first = unrest(&s);
            let mut before = first;
            for n in 2..=3000 {
                s.step();
                let now = unrest(&s);
                assert!(now <= before * (1.0 + 1e-9), "{what}: {now:e} at step {n} from {before:e}");
                before = now;
            }
            println!("{what}: {:.1e} of the unrest is left", before / first);
            assert!(before < 0.9 * first, "{what}: {before:e} is left of {first:e}");
        }
    }
}

/// So it does in light gas, up to a quarter of the density of the surroundings, also while those come in and mix with it. There is next to no
/// friction, and what the gas's own inertia adds to the push of the pressure could drive the shortest sound at the sides and in the corners.
#[test]
fn unrest_in_light_gas_dies_out_at_open_sides() {
    for (k, faces) in rooms().into_iter().enumerate() {
        for (lighter, outside) in [(0.4, 1.0), (0.75, 1.0), (0.75, 0.0)] {
            // speeds of up to 0.002 cells in a step along each axis, as if by chance
            let unrest = |p: V3| std::array::from_fn(|a| 4e-3 * (((p[0] * 12.9898 + p[1] * 78.233 + p[2] * 37.719 + a as f64 * 11.17).sin() * 43758.5453).rem_euclid(1.0) - 0.5));
            let mut s = Solver::new(setup([14, 12, 13], faces, 1e-5, Collision::Cumulant, Precision::Double, unrest));
            s.calm_outside();
            s.set_carried(vec![Carried { start: everywhere(1.0), outside: everywhere(outside), range: [0.0, 1.0], lighter, ..Default::default() }], vec![], vec![]);
            let mut after = |steps: usize| {
                (0..steps).for_each(|_| s.step());
                stirs(&s)
            };
            let (was, first) = after(200);
            let (is, last) = after(2000);
            println!("room {k}, {lighter} lighter, {outside} outside: unrest goes from {was:.1e} to {is:.1e} in 2000 steps, its energy from {first:.1e} to {last:.1e}");
            assert!(is < was && last < 0.8 * first, "room {k}, {lighter} lighter, {outside} outside: from {was} to {is}, energy {first} to {last}");
        }
    }
}

/// The graphics card holds the sides of a room as the processor does, also where warm air rises in it and goes out through them, with the
/// inertia of cold air or its own.
#[cfg(feature = "gpu")]
#[test]
fn the_graphics_card_has_the_same_sides() {
    use fluidcraft::gpu::GpuSolver;
    for (collision, warm) in [(Collision::Trt, None), (Collision::Cumulant, None), (Collision::Trt, Some(0.0)), (Collision::Cumulant, Some(0.6))] {
        let open = || {
            let mut s = room(collision, Precision::Single);
            if let Some(lighter) = warm {
                let start = std::sync::Arc::new(|p: V3| 0.5 + 0.5 * (0.5 * p[0]).sin() * (0.4 * p[1]).cos());
                s.set_carried(vec![Carried { start, outside: everywhere(0.2), range: [0.0, 1.0], lifts: [0.0, 0.0, 2e-4], lighter, ..Default::default() }], vec![], vec![]);
            }
            s
        };
        let (mut cpu, mut there) = (open(), open());
        let mut gpu = GpuSolver::new(&cpu).expect("GPU");
        for n in [1, 9, 190] {
            (0..n).for_each(|_| cpu.step());
            gpu.step_n(n);
            gpu.download(&mut there);
            let apart = |i: usize| {
                let ((r, a), (q, b)) = (cpu.moments64(i), there.moments64(i));
                (0..3).map(|c| (a[c] - b[c]).abs()).fold((r - q).abs(), f64::max)
            };
            let warmer = |i: usize| if warm.is_some() && cpu.flags[i] == FLUID { (cpu.amount(0, i) - there.amount(0, i)).abs() } else { 0.0 };
            let most = |far: &dyn Fn(usize) -> f64| (0..cpu.grid.n()).map(far).fold(0.0, |a: f64, b| if b <= a { a } else { b });
            let (worst, warmth) = (most(&apart), most(&warmer));
            println!("{collision:?}, {warm:?}, {n} steps on: {worst:.1e} apart at most, {warmth:.1e} in warmth");
            assert!(worst < 2e-6 && warmth < 1e-4, "{collision:?}, {warm:?}: {worst}, {warmth} in warmth");
        }
    }
}
