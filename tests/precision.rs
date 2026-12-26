// SPDX-License-Identifier: AGPL-3.0-or-later
//! Double precision (validation case lbm-double-precision): the same flow as single precision,
//! with the round-off taken out of the way.
use fluidcraft::case::Precision;
use fluidcraft::geometry::{Grid, HalfSpace, Sphere};
use fluidcraft::refine::{Adapt, Criterion, Refined, Region};
use fluidcraft::solver::{Collision, Face, Obstacle, Pops, Setup, Solver, FLUID};

/// Channel flow between two walls `h` cells apart, started from the exact parabola with
/// centre speed `umax`. With TRT at Λ = 3/16 the half-way walls sit exactly mid-link and the
/// parabola is an exact solution of the lattice equations, so what is left after a run is
/// round-off: relative L2 error against the parabola.
fn poiseuille(p: Precision, collision: Collision, umax: f64, steps: usize) -> f64 {
    let (grid, profile, setup) = channel(p, collision, umax);
    let (nx, ny) = (grid.nx, grid.ny);
    let mut s = Solver::new(setup);
    assert_eq!(s.precision(), p);
    for _ in 0..steps {
        s.step();
    }
    let (mut e2, mut n2) = (0.0, 0.0);
    for y in 0..ny {
        let idx = grid.idx(nx / 2, y, 0);
        if s.flags[idx] != FLUID {
            continue;
        }
        let ua = profile(y as f64);
        let un = s.moments64(idx).1[0];
        e2 += (un - ua).powi(2);
        n2 += ua * ua;
    }
    (e2 / n2).sqrt()
}

/// The channel of [`poiseuille`]: grid, exact profile and set-up.
fn channel(p: Precision, collision: Collision, umax: f64) -> (Grid, impl Fn(f64) -> f64 + Copy, Setup) {
    let (h, nu) = (16.0, 0.1);
    let (y0, y1) = (1.0, 17.0);
    let (nx, ny) = (32, 19);
    let grid = Grid::new([nx, ny, 1], [0.0; 3], 1.0);
    let profile = move |y: f64| if y > y0 && y < y1 { 4.0 * umax * (y - y0) * (y1 - y) / (h * h) } else { 0.0 };
    let setup = Setup {
        collision,
        grid,
        faces: [[Face::Velocity, Face::Pressure], [Face::Periodic, Face::Periodic], [Face::Periodic, Face::Periodic]],
        nu,
        smagorinsky: None,
        obstacles: vec![
            Obstacle { shape: Box::new(HalfSpace { n: [0.0, -1.0, 0.0], d: -y0 }), measure: false },
            Obstacle { shape: Box::new(HalfSpace { n: [0.0, 1.0, 0.0], d: y1 }), measure: false },
        ],
        velocity: Box::new(move |p| [profile(p[1]), 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: None,
        precision: p,
    };
    (grid, profile, setup)
}

/// Single and double precision give the same channel flow: the difference is round-off.
#[test]
fn channel_flow_is_the_same_in_both_precisions() {
    let e32 = poiseuille(Precision::Single, Collision::Trt, 0.02, 3000);
    let e64 = poiseuille(Precision::Double, Collision::Trt, 0.02, 3000);
    eprintln!("channel: L2 error single {e32:.6e}, double {e64:.6e}");
    assert!(e64 < 0.02, "double precision error {e64} against the parabola");
    assert!((e32 - e64).abs() < 1e-5, "single {e32} against double {e64}");
}

/// Mass in a fully periodic box stays constant up to round-off. Taylor–Green vortex at
/// u0 = 0.05, 4000 steps: double keeps it to about 1e-15 per step, which is what the extra
/// digits are for (long runs, tight convergence, tiny changes of large values).
fn periodic_mass_drift(p: Precision) -> f64 {
    let n = 32;
    let mut s = Solver::new(Setup {
        collision: Default::default(),
        grid: Grid::new([n, n, 1], [0.0; 3], 1.0),
        faces: [[Face::Periodic; 2]; 3],
        nu: 0.02,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(|_| [0.0; 3]),
        ramp_steps: 0,
        incompressible: false,
        sponge: None,
        precision: p,
    });
    let k = 2.0 * std::f64::consts::PI / n as f64;
    let u0 = 0.05;
    s.set_equilibrium(|x| {
        let (a, b) = (k * x[0], k * x[1]);
        let rho = 1.0 - 3.0 * u0 * u0 / 4.0 * ((2.0 * a).cos() + (2.0 * b).cos());
        (rho, [u0 * a.sin() * b.cos(), -u0 * a.cos() * b.sin(), 0.0])
    });
    let m0 = s.mass();
    for _ in 0..4000 {
        s.step();
    }
    (s.mass() - m0).abs() / m0
}

#[test]
fn double_precision_conserves_mass_to_round_off() {
    let d32 = periodic_mass_drift(Precision::Single);
    let d64 = periodic_mass_drift(Precision::Double);
    eprintln!("mass drift over 4000 steps: single {d32:.3e}, double {d64:.3e}");
    assert!(d64 < 1e-12, "double precision mass drift {d64}");
    assert!(d32 > 100.0 * d64, "single {d32} against double {d64}");
}

/// The cumulant collision on D3Q27 runs in double precision too, and agrees with single
/// precision to single precision's round-off.
#[test]
fn cumulant_runs_in_double_precision() {
    let e32 = poiseuille(Precision::Single, Collision::Cumulant, 0.02, 500);
    let e64 = poiseuille(Precision::Double, Collision::Cumulant, 0.02, 500);
    eprintln!("cumulant: single {e32:.3e}, double {e64:.3e}");
    assert!(e64.is_finite() && (e32 - e64).abs() < 1e-4, "single {e32}, double {e64}");
}

const U: f64 = 0.05;

/// Sphere in a refined box (two levels inside the base grid), in either precision.
fn refined(p: Precision, collision: Collision, nu: f64) -> Refined {
    let dx = 0.25;
    let base = Setup {
        collision,
        grid: Grid::new([36, 24, 24], [-3.0 + 0.5 * dx; 3], dx),
        faces: [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]],
        nu,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: [0.0; 3], r: 0.5 }), measure: true }],
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: Some((3, 0.15)),
        precision: p,
    };
    let regions = [Region { lo: [5, 6, 6], hi: [25, 18, 18] }, Region { lo: [6, 5, 5], hi: [20, 19, 19] }];
    Refined::new(base, &regions, || Box::new(|_| [U, 0.0, 0.0])).expect("levels")
}

/// Refinement levels, their coupling and a regrid in double precision give the single
/// precision flow (the difference is single precision's round-off, far below the
/// discretisation error).
#[test]
fn refined_double_matches_single() {
    let adapt = Adapt {
        criterion: Criterion::Vorticity,
        threshold: 0.05,
        u_ref: U,
        max_cells: 0,
        keep: vec![([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]), ([-0.75, -0.75, -0.75], [0.75, 0.75, 0.75])],
        clear: 5,
    };
    let run = |p: Precision| {
        let mut r = refined(p, Collision::Trt, 0.004);
        let mut changed = false;
        for k in 0..120 {
            r.step();
            if k % 40 == 39 {
                changed |= r.regrid(&adapt).expect("regrid").any();
            }
        }
        assert!(r.levels.iter().all(|l| l.solver.precision() == p));
        (r, changed)
    };
    let ((a, ca), (b, cb)) = (run(Precision::Single), run(Precision::Double));
    assert!(ca && cb, "the boxes should have moved");
    let mut worst: f64 = 0.0;
    for &x in &[-2.0, -0.8, 0.0, 0.8, 1.5, 3.0, 5.0] {
        for &y in &[-1.2, -0.6, 0.0, 0.7] {
            let (ua, ub) = (a.sample_moments([x, y, 0.1]).1, b.sample_moments([x, y, 0.1]).1);
            for k in 0..3 {
                worst = worst.max((ua[k] - ub[k]).abs() / U);
            }
        }
    }
    let df = (a.force[0] - b.force[0]).abs() / b.force[0].abs();
    eprintln!("refined: velocity difference {worst:.2e} of U, drag difference {df:.2e}");
    assert!(worst < 1e-4, "single against double velocity {worst}");
    assert!(df < 1e-3, "single against double drag {df}");
}

/// A double precision state saves and loads without loss, and loads into a single precision
/// solver (rounded) too.
#[test]
fn double_state_round_trips() {
    let mut s = Solver::new(Setup {
        collision: Default::default(),
        grid: Grid::new([8, 6, 4], [0.0; 3], 1.0),
        faces: [[Face::Velocity, Face::Pressure], [Face::Periodic, Face::Periodic], [Face::Periodic, Face::Periodic]],
        nu: 0.05,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(|_| [0.03, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: false,
        sponge: None,
        precision: Precision::Double,
    });
    for _ in 0..20 {
        s.step();
    }
    let b = s.populations().to_le_bytes();
    assert_eq!(b.len(), s.populations().len() * 8);
    let p = Pops::from_le_bytes(&b, s.populations().len()).expect("fits");
    assert_eq!(&p, s.populations());
    let mut t = Solver::new(Setup {
        collision: Default::default(),
        grid: Grid::new([8, 6, 4], [0.0; 3], 1.0),
        faces: [[Face::Velocity, Face::Pressure], [Face::Periodic, Face::Periodic], [Face::Periodic, Face::Periodic]],
        nu: 0.05,
        smagorinsky: None,
        obstacles: vec![],
        velocity: Box::new(|_| [0.03, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: false,
        sponge: None,
        precision: Precision::Single,
    });
    t.set_populations(&p, s.time).expect("same grid");
    let (a, b) = (s.moments64(40), t.moments64(40));
    assert!((a.1[0] - b.1[0]).abs() < 1e-7 && (a.0 - b.0).abs() < 1e-6);
}

#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::sim::Sim;

    /// Largest velocity difference between two solvers on the same grid (lattice units).
    fn max_du(a: &Solver, b: &Solver) -> f64 {
        (0..a.grid.n()).map(|i| (0..3).map(|k| (a.moments64(i).1[k] - b.moments64(i).1[k]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max)
    }

    fn gpu_f64() -> bool {
        let ok = fluidcraft::preflight::gpu_has_f64();
        if !ok {
            eprintln!("skipped: this GPU has no 64-bit floats in shaders");
        }
        ok
    }

    /// The GPU in double precision gives the CPU's double precision result to double
    /// round-off, with TRT and with the cumulant collision: it really computes in f64.
    #[test]
    fn gpu_double_matches_cpu_double() {
        if !gpu_f64() {
            return;
        }
        for collision in [Collision::Trt, Collision::Cumulant] {
            let mut cpu = Solver::new(channel(Precision::Double, collision, 0.02).2);
            for _ in 0..300 {
                cpu.step();
            }
            let mut gpu = Sim::with_backend(Solver::new(channel(Precision::Double, collision, 0.02).2), true).expect("GPU");
            gpu.advance(300);
            let g = gpu.state();
            assert_eq!(g.precision(), Precision::Double);
            let d = max_du(&cpu, g) / 0.02;
            eprintln!("{collision:?}: GPU against CPU in double, max |du| {d:.2e} of u_max");
            assert!(d < 1e-11, "{collision:?}: GPU and CPU double differ by {d}");
            // single precision on the GPU is far further off: the comparison above sees f64
            let mut s32 = Sim::with_backend(Solver::new(channel(Precision::Single, collision, 0.02).2), true).expect("GPU");
            s32.advance(300);
            let d32 = max_du(&cpu, s32.state()) / 0.02;
            eprintln!("{collision:?}: GPU single against CPU double, max |du| {d32:.2e}");
            assert!(d32 > 100.0 * d.max(1e-16), "single {d32} against double {d}");
        }
    }

    /// Refinement levels, their coupling and a regrid on the GPU in double precision give the
    /// CPU's double precision flow. The coupling makes the populations of a cell in three ways: for
    /// the two-relaxation-time collision, for that with a turbulence model, which levels with a low
    /// viscosity have, and for the cumulant collision.
    #[test]
    fn gpu_refined_double_matches_cpu() {
        if !gpu_f64() {
            return;
        }
        for (collision, nu) in [(Collision::Trt, 0.02), (Collision::Trt, 0.004), (Collision::Cumulant, 0.004)] {
            refined_double_on_both(collision, nu);
        }
    }

    fn refined_double_on_both(collision: Collision, nu: f64) {
        let adapt = Adapt {
            criterion: Criterion::Vorticity,
            threshold: 0.05,
            u_ref: U,
            max_cells: 0,
            keep: vec![([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0]), ([-0.75, -0.75, -0.75], [0.75, 0.75, 0.75])],
            clear: 5,
        };
        let mut cpu = refined(Precision::Double, collision, nu);
        let mut gpu = Sim::with_levels(refined(Precision::Double, collision, nu), true).expect("GPU");
        for round in 0..2 {
            for _ in 0..30 {
                cpu.step();
            }
            gpu.advance(30);
            let (rc, rg) = (cpu.regrid(&adapt).expect("CPU regrid"), gpu.regrid(&adapt).expect("GPU regrid"));
            assert_eq!(rc.changed, rg.changed, "round {round}");
        }
        for _ in 0..10 {
            cpu.step();
        }
        gpu.advance(10);
        let g = gpu.levels();
        for (l, (a, b)) in cpu.levels.iter().zip(&g.levels).enumerate() {
            assert_eq!(b.solver.precision(), Precision::Double);
            let d = max_du(&a.solver, &b.solver) / U;
            eprintln!("refined, {collision:?}, nu {nu}, level {l}: GPU against CPU in double, max |du| {d:.2e} of U");
            assert!(d < 1e-9, "{collision:?}, nu {nu}, level {l}: GPU and CPU double differ by {d}");
        }
    }
}
