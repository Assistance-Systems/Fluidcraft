// SPDX-License-Identifier: AGPL-3.0-or-later
//! Zones in which something acts on the fluid (`fluidcraft::solver::zones`) against exact solutions
//! of flow through porous media and plants: in time, across a channel, through a filter, into a
//! canopy, and where grids of different spacing meet.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, V3};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{Act, Action, Collision, Face, ForceZone, Setup, Solver};
use fluidcraft_case::setup::ZoneShape;

/// Every way a cell can collide: laminar, with a turbulence model, and the cumulant collision with one.
const COLLISIONS: [(Collision, Option<f64>); 4] = [(Collision::Trt, None), (Collision::Trt, Some(0.17)), (Collision::Cumulant, None), (Collision::Cumulant, Some(0.17))];

fn setup(dims: [usize; 3], faces: [[Face; 2]; 3], nu: f64, (collision, smagorinsky): (Collision, Option<f64>), velocity: impl Fn(V3) -> V3 + Send + Sync + 'static) -> Setup {
    Setup {
        grid: Grid::new(dims, [0.5; 3], 1.0),
        collision,
        faces,
        nu,
        smagorinsky,
        obstacles: vec![],
        velocity: Box::new(velocity),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: Precision::Double,
    }
}

/// A box in which `act` acts everywhere.
fn block(min: V3, max: V3, act: Act) -> ForceZone {
    ForceZone { name: "Zone".into(), shape: ZoneShape::Box { min, max }, action: Action::Law(Box::new(move |_, _| act)), through: true }
}

const ALL: ([f64; 3], [f64; 3]) = ([-1e3; 3], [1e3; 3]);
const PERIODIC: [[Face; 2]; 3] = [[Face::Periodic; 2]; 3];
/// The viscosity at which walls and velocity faces lie exactly half a cell out in the cumulant collision
/// too: 3 ν times the ½ of its odd moments is the 3/16 the laminar collision keeps at every viscosity.
const NU: f64 = 0.125;

/// Fluid at rest that is pushed and held back everywhere gains speed as du/dt = g − D u − E u² says, second
/// order in the time step, and comes to the speed at which the two are equal.
#[test]
fn pushed_fluid_gains_speed_as_the_law_says() {
    let (g, d, e) = (2e-5, 1e-4, 6e-3);
    // u' = g − D u − E u² = E (a − u)(u + b), with a and −b its roots
    let root = (d * d + 4.0 * g * e as f64).sqrt();
    let (a, b) = ((root - d) / (2.0 * e), (root + d) / (2.0 * e));
    let exact = |t: f64| {
        let x = (-e * (a + b) * t).exp();
        a * b * (1.0 - x) / (b + a * x)
    };
    for collision in COLLISIONS {
        for precision in [Precision::Single, Precision::Double] {
            let mut s = Solver::new(Setup { precision, ..setup([3; 3], PERIODIC, 0.01, collision, |_| [0.0; 3]) });
            // along no axis of the lattice
            let n = [0.48, 0.6, 0.64];
            s.set_zones(vec![block(ALL.0, ALL.1, Act { push: n.map(|x| g * x), ..Act::even(d, e) })]);
            s.set_equilibrium(|_| (1.0, [0.0; 3]));
            for t in 1..=4000 {
                s.step();
                if [100, 1000, 4000].contains(&t) {
                    let u = s.moments64(13).1;
                    let want = exact(t as f64);
                    let off = (0..3).map(|k| (u[k] - want * n[k]).powi(2)).sum::<f64>().sqrt();
                    let limit = if precision == Precision::Double { 2e-6 } else { 1e-4 };
                    assert!(off < limit * a, "{collision:?} {precision:?} step {t}: {u:?} is not {want} along {n:?}");
                }
            }
        }
    }
}

/// A medium that holds the flow back more across than along turns a push at an angle: the flow
/// settles where resistance and push are equal along each of its directions.
#[test]
fn an_uneven_medium_turns_the_flow() {
    let (c, s) = (0.8, 0.6);
    let frame = [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]];
    let (d, e) = ([2e-3, 8e-3, 5e-3], [0.05, 0.4, 0.1]);
    let want = [0.04, 0.01, -0.02f64];
    let speed = want.iter().map(|x| x * x).sum::<f64>().sqrt();
    let to_xyz = |v: [f64; 3]| -> V3 { std::array::from_fn(|a| (0..3).map(|k| v[k] * frame[k][a]).sum()) };
    let push = to_xyz(std::array::from_fn(|k| (d[k] + e[k] * speed) * want[k]));
    for collision in COLLISIONS {
        let mut sv = Solver::new(setup([3; 3], PERIODIC, 0.02, collision, |_| [0.0; 3]));
        sv.set_zones(vec![block(ALL.0, ALL.1, Act { push, ..Act::along(frame, d, e) })]);
        for _ in 0..6000 {
            sv.step();
        }
        let (u, want) = (sv.moments64(0).1, to_xyz(want));
        assert!((0..3).all(|k| (u[k] - want[k]).abs() < 1e-7 * speed), "{collision:?}: {u:?}, not {want:?}");
        // and nothing is left of the force on the fluid
        let f = sv.zone_loads()[0].force;
        assert!(f.iter().all(|x| x.abs() < 1e-9), "{collision:?}: {f:?}");
    }
}

/// Largest error of the flow through a channel filled with a porous medium, over the largest speed, with
/// `n` cells across it: Brinkman's equation ν u'' − (ν/K) u + g = 0 between walls H apart gives
/// u = (g K/ν) (1 − cosh(y/√K)/cosh(H/(2√K))).
fn brinkman(n: usize, collision: (Collision, Option<f64>)) -> f64 {
    // H²/K = 25: boundary layers of a fifth of the channel
    let k = (n * n) as f64 / 25.0;
    let top = 0.4 / n as f64;
    let g = top * NU / k;
    let faces = [[Face::Periodic; 2], [Face::Wall; 2], [Face::Periodic; 2]];
    let mut s = Solver::new(setup([1, n + 2, 1], faces, NU, collision, |_| [0.0; 3]));
    s.set_zones(vec![block(ALL.0, ALL.1, Act { push: [g, 0.0, 0.0], ..Act::even(NU / k, 0.0) })]);
    for _ in 0..(12.0 * k / NU) as usize {
        s.step();
    }
    let h = 0.5 * n as f64;
    let exact = |y: f64| top * (1.0 - (y / k.sqrt()).cosh() / (h / k.sqrt()).cosh());
    // the first layer of cells is the wall
    (1..=n).map(|j| (s.moments64(j).1[0] - exact(j as f64 - 0.5 - h)).abs()).fold(0.0, f64::max) / top
}

#[test]
fn a_porous_channel_converges_to_brinkman_s_profile() {
    for collision in [(Collision::Trt, None), (Collision::Cumulant, None)] {
        let e = [8, 16, 32].map(|n| brinkman(n, collision));
        println!("{collision:?}: {e:?}");
        assert!(e[2] < 1e-3, "{collision:?}: {e:?}");
        assert!((0..2).all(|i| (e[i] / e[i + 1]).log2() > 1.8), "{collision:?}: not second order: {e:?}");
    }
}

/// Air of speed U through a filter of thickness L loses L (D U + E U²) of its pressure, however the
/// filter lies on the cells, and the filter takes that force.
#[test]
fn a_filter_takes_its_pressure_drop() {
    let u = 0.05;
    let faces = [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Periodic; 2]];
    for collision in COLLISIONS {
        // the cumulant collision's fluid is denser before the filter than after it, by up to Ma² of what the filter does
        let compressible = collision.0 == Collision::Cumulant;
        let limit = if compressible { 1e-2 } else { 1e-4 };
        // on the cells' faces, between them, and thinner than a cell; and one that takes 40 dynamic pressures in one cell
        let light = (2e-3, 0.09);
        for ((d, e), from, to) in [(light, 20.0, 26.0), (light, 20.3, 24.9), (light, 20.2, 20.7), ((0.5, 10.0), 20.0, 21.0)] {
            if compressible && e > 1.0 {
                continue;
            }
            let mut s = Solver::new(setup([48, 1, 1], faces, 0.05, collision, move |_| [u, 0.0, 0.0]));
            s.set_zones(vec![block([from, -9.0, -9.0], [to, 9.0, 9.0], Act::even(d, e))]);
            for _ in 0..12_000 {
                s.step();
            }
            let p = |i: usize| s.moments64(i).0 / 3.0;
            let drop = p(10) - p(36);
            let through = s.moments64(36).1[0];
            let want = (to - from) * (d * through + e * through * through);
            assert!((drop / want - 1.0).abs() < limit, "{collision:?} {from}..{to}: {drop:.4e}, not {want:.4e}");
            // the force is what the pressure and the momentum of the air lose
            let z = s.zone_loads()[0];
            let flux = |i: usize| {
                let (rho, v) = s.moments64(i);
                rho / 3.0 + if compressible { rho } else { 1.0 } * v[0] * v[0]
            };
            let lost = flux(10) - flux(36);
            assert!((z.force[0] / -lost - 1.0).abs() < 1e-4, "{collision:?} {from}..{to}: force {:?} for a loss of {lost:.4e}", z.force);
            assert!((z.volume - (to - from)).abs() < 1e-6, "{}", z.volume);
            assert!((z.mean_speed() / through - 1.0).abs() < limit);
            // and the power it takes over the flow into it is the pressure drop
            assert!((z.inflow / through - 1.0).abs() < limit && (-z.power / z.inflow / want - 1.0).abs() < limit, "{collision:?} {from}..{to}: {z:?}");
        }
    }
}

/// The flow through a bed larger than the tunnel comes in where the tunnel begins.
#[test]
fn a_bed_that_fills_the_tunnel_has_the_tunnel_s_flow() {
    // a layer of cells is the inlet and one the outlet; walls take one on either side, mirrors none. The
    // corners between the inlet and a wall let in a sixth of a cell's flow less than the inlet's speed
    // says, and the cumulant collision's fluid is up to a hundredth denser at the inlet than at the outlet
    for (side, height, limit) in [(Face::Wall, 8.0, 0.06), (Face::Symmetry, 10.0, 0.01)] {
        let faces = [[Face::Velocity, Face::Pressure], [side; 2], [Face::Periodic; 2]];
        for collision in COLLISIONS {
            let mut s = Solver::new(setup([24, 10, 3], faces, 0.05, collision, |_| [0.02, 0.0, 0.0]));
            s.set_zones(vec![block(ALL.0, ALL.1, Act::even(2e-3, 0.09))]);
            for _ in 0..4000 {
                s.step();
            }
            let z = s.zone_loads()[0];
            assert!((z.volume - 22.0 * height * 3.0).abs() < 1e-6, "{side:?}: {}", z.volume);
            assert!((z.inflow / (0.02 * height * 3.0) - 1.0).abs() < limit, "{side:?} {collision:?}: {z:?}");
            // what comes in goes out through every slice
            assert!((z.velocity[0] / 22.0 / z.inflow - 1.0).abs() < limit, "{side:?} {collision:?}: {z:?}");
        }
    }
}

/// The wind over plants dies away below their tops. With a constant viscosity ν u'' = E u² gives
/// u = 6 ν/(E (y + y₀)²); with an eddy viscosity (C_s Δ)² |u'| it is U exp(−β y) with
/// β = (E/(2 (C_s Δ)²))^⅓ (Inoue 1963 for a constant mixing length).
#[test]
fn wind_dies_away_among_plants() {
    let u = 0.05;
    let n = 60;
    let run = |collision, nu: f64, e: f64, steps: usize, exact: &(dyn Fn(f64) -> f64 + Sync)| {
        // moving walls at the tops (y = 0) and deep below, each with the speed there
        let ends = [exact(0.0), exact(n as f64)];
        let faces = [[Face::Periodic; 2], [Face::Velocity; 2], [Face::Periodic; 2]];
        let mut s = Solver::new(setup([1, n + 2, 1], faces, nu, collision, move |p| [if p[1] < 0.5 * n as f64 { ends[0] } else { ends[1] }, 0.0, 0.0]));
        s.set_zones(vec![block(ALL.0, ALL.1, Act::even(0.0, e))]);
        s.set_equilibrium(|p| (1.0, [exact(p[1] - 1.0), 0.0, 0.0]));
        for _ in 0..steps {
            s.step();
        }
        (1..=n).map(|j| (s.moments64(j).1[0] - exact(j as f64 - 0.5)).abs()).fold(0.0, f64::max) / u
    };
    let e = 0.02;
    let y0 = (6.0 * NU / (e * u) as f64).sqrt();
    for collision in [(Collision::Trt, None), (Collision::Cumulant, None)] {
        let off = run(collision, NU, e, 20_000, &|y| 6.0 * NU / (e * (y + y0) * (y + y0)));
        println!("{collision:?}: laminar {off:.2e}");
        assert!(off < 1e-3, "{collision:?}: {off}");
    }
    let (cs, e) = (0.17, 6e-5);
    let beta = (e / (2.0 * cs * cs) as f64).cbrt();
    for collision in [(Collision::Trt, Some(cs)), (Collision::Cumulant, Some(cs))] {
        let off = run(collision, 1e-6, e, 20_000, &|y| u * (-beta * y).exp());
        println!("{collision:?}: turbulent {off:.2e}");
        assert!(off < 2e-2, "{collision:?}: {off}");
    }
}

/// A zone that lies on two grids of different spacing holds the flow back as on one: a uniform
/// flow through it stays uniform, and a filter takes the same pressure drop.
#[test]
fn a_zone_crosses_the_border_between_grids() {
    let u = 0.05;
    let region = [Region { lo: [8, 3, 3], hi: [18, 7, 7] }];
    for collision in [COLLISIONS[0], COLLISIONS[3]] {
        // pushed as hard as it is held back
        let (d, e) = (4e-3, 0.3);
        let base = setup([24, 10, 10], PERIODIC, 0.02, collision, move |_| [u, 0.0, 0.0]);
        let mut r = Refined::new(base, &region, || Box::new(move |_| [u, 0.0, 0.0])).unwrap();
        r.set_zones(vec![block(ALL.0, ALL.1, Act { push: [(d + e * u) * u, 0.0, 0.0], ..Act::even(d, e) })]);
        for _ in 0..200 {
            r.step();
        }
        for p in [[2.0, 5.0, 5.0], [8.2, 5.0, 5.0], [12.0, 3.6, 5.0], [17.9, 5.0, 6.0]] {
            let v = r.sample_moments(p).1;
            // to the rounding of the law's numbers, which are held in single precision
            assert!((v[0] / u - 1.0).abs() < 1e-7 && v[1].abs().max(v[2].abs()) < 1e-7 * u, "{collision:?} at {p:?}: {v:?}");
        }
        let z = r.zone_loads()[0];
        let volume = 24.0 * 100.0;
        assert!((z.volume - volume).abs() < 1e-3 && z.force[0].abs() < 1e-7 * (d + e * u) * u * volume, "{z:?}");
        // a filter with one end on the fine grid, across all of the coarse one
        let faces = [[Face::Velocity, Face::Pressure], [Face::Periodic; 2], [Face::Periodic; 2]];
        let base = setup([40, 10, 10], faces, 0.05, collision, move |_| [u, 0.0, 0.0]);
        let mut r = Refined::new(base, &region, || Box::new(move |_| [u, 0.0, 0.0])).unwrap();
        r.set_zones(vec![block([15.3, -9.0, -9.0], [22.1, 99.0, 99.0], Act::even(d, 0.1))]);
        for _ in 0..2500 {
            r.step();
        }
        let p = |x: f64| r.sample_moments([x, 5.0, 5.0]).0 / 3.0;
        let (drop, want) = (p(5.0) - p(33.0), 6.8 * (d * u + 0.1 * u * u));
        println!("{collision:?}: over two grids {:.5}", drop / want);
        assert!((drop / want - 1.0).abs() < 1e-2, "{collision:?}: {drop:.4e}, not {want:.4e}");
        let z = r.zone_loads()[0];
        assert!((z.force[0] / (-100.0 * want) - 1.0).abs() < 1e-2 && (z.volume / 680.0 - 1.0).abs() < 1e-6, "{z:?}");
    }
}

/// The same zones on the graphics card.
#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::sim::Sim;
    use fluidcraft::solver::{Disk, Load, ZoneLoad};

    const U: f64 = 0.05;

    /// A tree, a slanted filter and a disk that pushes and turns the flow, all in each other's way, in a stream
    /// on `levels` nested grids.
    fn build(levels: usize, collision: (Collision, Option<f64>), precision: Precision) -> Refined {
        let faces = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Periodic; 2]];
        let base = Setup { precision, incompressible: collision.0 == Collision::Trt, ..setup([28, 16, 16], faces, 0.02, collision, |_| [U, 0.0, 0.0]) };
        let regions = [Region { lo: [8, 4, 4], hi: [20, 12, 12] }, Region { lo: [6, 5, 5], hi: [16, 12, 12] }];
        let mut r = match levels {
            1 => Refined::single(Solver::new(base)),
            n => Refined::new(base, &regions[..n - 1], || Box::new(|_| [U, 0.0, 0.0])).unwrap(),
        };
        let axis = [0.8, 0.6, 0.0];
        let frame = [axis, [-0.6, 0.8, 0.0], [0.0, 0.0, 1.0]];
        let uneven = Act::along(frame, [2e-3, 0.2, 0.05], [0.1, 3.0, 0.7]);
        let law = |shape, act: Act| ForceZone { name: "Zone".into(), shape, action: Action::Law(Box::new(move |p: V3, _| Act { linear: act.linear.map(|d| d * (1.0 + 0.1 * p[1])), ..act })), through: true };
        let slab = |centre| ZoneShape::Cylinder { centre, axis, radius: 4.3, length: 1.7 };
        r.set_zones(vec![
            law(ZoneShape::Sphere { centre: [9.0, 9.0, 8.0], radius: 3.4 }, Act::even(0.0, 0.4)),
            law(slab([13.0, 8.0, 8.0]), uneven),
            ForceZone {
                name: "Disk".into(),
                shape: slab([14.0, 8.0, 8.0]),
                action: Action::Disk(Disk { hub: 0.8, shape: Box::new(|r| (r, 1.0)), load: Load { thrust: 0.05, per_speed: 0.1, torque: 0.03 } }),
                through: true,
            },
        ]);
        r
    }

    /// The flow and what the zones do to it are those of the processor to rounding, on one grid and on two and
    /// three nested ones, for every collision and in both precisions (a card without 64-bit numbers, such as a
    /// Mac's, has the single one), also after a disk's push has changed.
    #[test]
    fn the_graphics_card_gives_the_processor_s_flow() {
        let near = |a: &ZoneLoad, b: &ZoneLoad, limit: f64| {
            // against the force and the flow a zone of this size can have
            let (f, v) = (0.05, U * a.volume.max(1.0));
            (0..3).all(|k| (a.force[k] - b.force[k]).abs() < limit * f && (a.velocity[k] - b.velocity[k]).abs() < limit * v)
                && (a.speed - b.speed).abs() < limit * v
                && (a.volume - b.volume).abs() < 1e-4 * v
                && (a.power - b.power).abs() < limit * f * U
                && a.inflow > 0.5 * U
                && (a.inflow - b.inflow).abs() < limit * v
        };
        for levels in 1..=3 {
            for collision in COLLISIONS {
                for precision in [Precision::Single, Precision::Double] {
                    if precision == Precision::Double && fluidcraft::preflight::gpu_info().is_ok_and(|g| !g.f64) {
                        continue;
                    }
                    let mut run = [false, true].map(|gpu| Sim::with_levels(build(levels, collision, precision), gpu).expect("GPU"));
                    let mut zones = run.each_mut().map(|s| {
                        s.submit(25);
                        let first = s.collect().unwrap().zones;
                        s.set_disk_loads(&[Load::default(), Load::default(), Load { thrust: -0.08, per_speed: 0.0, torque: 0.1 }]);
                        s.submit(10);
                        s.submit(15);
                        s.collect();
                        [first, s.collect().unwrap().zones]
                    });
                    let what = format!("{levels} levels, {collision:?}, {precision:?}");
                    let limit = if precision == Precision::Single { 2e-4 } else { 1e-6 };
                    let [cpu, card] = &mut zones;
                    for (a, b) in cpu.iter().flatten().zip(card.iter().flatten()) {
                        assert!(near(a, b, limit), "{what}: {a:?} on the processor, {b:?} on the card");
                    }
                    assert!(cpu[1].len() == 3 && card[1].len() == 3 && (cpu[0][2].force[0] > 0.0) && (cpu[1][2].force[0] < 0.0), "{what}: {cpu:?}");
                    let [a, b] = &mut run;
                    for (l, (a, b)) in a.levels().levels.iter().zip(&b.levels().levels).enumerate() {
                        let (ua, ub) = (a.solver.fields().1, b.solver.fields().1);
                        let off = ua.iter().zip(&ub).flat_map(|(x, y)| (0..3).map(move |k| (x[k] - y[k]).abs() as f64)).fold(0.0, f64::max) / U;
                        println!("{what}, level {l}: {off:.1e} of the stream");
                        assert!(off < limit, "{what}, level {l}: {off}");
                    }
                }
            }
        }
    }
}
