// SPDX-License-Identifier: AGPL-3.0-or-later
//! Moments of the body force: the lattice solver sums r × f over the wall links, about a
//! reference point, on the CPU, on the GPU and on refined grids alike.
use fluidcraft::geometry::{Grid, Sphere};
use fluidcraft::refine::{Refined, Region};
use fluidcraft::solver::{Face, Obstacle, Setup, Solver};

const U: f64 = 0.05;
const FACES: [[Face; 2]; 3] = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];
/// Centre of the sphere, off the grid's middle and off the cell centres.
const C: [f64; 3] = [0.3, 0.2, -0.1];

/// Sphere of diameter 1 at [`C`] in the box [-3, 6] × [-3, 3]², `dx` cells.
fn setup(dx: f64) -> Setup {
    let dims = [(9.0 / dx).round() as usize, (6.0 / dx).round() as usize, (6.0 / dx).round() as usize];
    Setup {
        collision: Default::default(),
        grid: Grid::new(dims, [-3.0 + 0.5 * dx; 3], dx),
        faces: FACES,
        nu: 0.01,
        smagorinsky: None,
        obstacles: vec![Obstacle { shape: Box::new(Sphere { c: C, r: 0.5 }), measure: true }],
        velocity: Box::new(|_| [U, 0.0, 0.0]),
        ramp_steps: 0,
        incompressible: true,
        sponge: Some((3, 0.15)),
        precision: Default::default(),
    }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

/// Force and moment summed over `steps` steps.
fn run(s: &mut Solver, steps: usize) -> ([f64; 3], [f64; 3]) {
    let (mut f, mut t) = ([0.0; 3], [0.0; 3]);
    for _ in 0..steps {
        s.step();
        for a in 0..3 {
            f[a] += s.force[a];
            t[a] += s.torque[a];
        }
    }
    (f, t)
}

/// The default reference point is the middle of the measured body; a sphere's moment about
/// its own centre is small next to drag times radius (pressure acts through the centre and
/// the shear is symmetric), and moving the point moves the moment by exactly (c − p) × F.
#[test]
fn a_sphere_turns_about_another_point_by_the_lever_of_its_drag() {
    let dx = 0.125;
    let mut a = Solver::new(setup(dx));
    assert!((0..3).all(|k| (a.moment_ref[k] - C[k]).abs() < 1e-12), "default point {:?}", a.moment_ref);
    let p = [-0.4, 0.9, 0.6];
    let mut b = Solver::new(setup(dx));
    b.moment_ref = p;
    let (fa, ta) = run(&mut a, 300);
    let (fb, tb) = run(&mut b, 300);
    assert_eq!(fa, fb, "the point does not change the force");
    let r_cells = 0.5 / dx;
    let own = norm(ta) / (norm(fa) * r_cells);
    println!("moments: |M about centre| / (|F| R) = {own:.2e}, F = {fa:?}");
    assert!(own < 0.02, "a sphere turns about its own centre: {own}");
    // lever arms in cells
    let lever = [0, 1, 2].map(|k| (C[k] - p[k]) / dx);
    let want = [0, 1, 2].map(|k| ta[k] + cross(lever, fa)[k]);
    let err = norm([0, 1, 2].map(|k| tb[k] - want[k])) / norm(want);
    println!("moments: transfer to another point, relative error {err:.2e}");
    assert!(err < 1e-9, "moment about {p:?}: {tb:?}, from the transfer {want:?}");
    assert!(want[2].abs() > 0.3 * norm(fa) * 0.9 / dx, "drag at 0.7 m off in Y turns about Z: {want:?}");
}

/// Two-level grid: the finest level holds the body and its moment, about the same point.
fn refined() -> Refined {
    let base = setup(0.25);
    let mut r = Refined::new(base, &[Region { lo: [6, 6, 6], hi: [26, 18, 18] }], || Box::new(|_| [U, 0.0, 0.0])).expect("levels");
    r.set_moment_ref([-0.4, 0.9, 0.6]);
    r
}

#[test]
fn refined_grids_take_the_moment_on_the_finest_level() {
    let mut r = refined();
    let (mut f, mut t) = ([0.0; 3], [0.0; 3]);
    for _ in 0..40 {
        r.step();
        for a in 0..3 {
            f[a] += r.force[a];
            t[a] += r.torque[a];
        }
    }
    // the sphere is 0.7 m on the −Y side of the point, so its drag (+X) turns it about +Z:
    // M_z = −(y_c − y_p) F_x > 0
    assert!(f[0] > 0.0 && t[2] > 0.0, "force {f:?}, moment {t:?}");
}

#[cfg(feature = "gpu")]
mod gpu {
    use super::*;
    use fluidcraft::sim::Sim;

    fn sums(sim: &mut Sim, steps: usize) -> ([f64; 3], [f64; 3]) {
        sim.submit(steps);
        let (mut f, mut t) = ([0.0; 3], [0.0; 3]);
        while let Some(c) = sim.collect() {
            for a in 0..3 {
                f[a] += c.force[a];
                t[a] += c.torque[a];
            }
        }
        (f, t)
    }

    /// The GPU gives the CPU's moment to single-precision round-off, on one level and on two.
    #[test]
    fn gpu_moment_matches_cpu() {
        let p = [-0.4, 0.9, 0.6];
        let mut cpu = Solver::new(setup(0.25));
        cpu.moment_ref = p;
        let (fc, tc) = run(&mut cpu, 60);
        let mut s = Solver::new(setup(0.25));
        s.moment_ref = p;
        let mut gpu = Sim::with_backend(s, true).expect("GPU");
        let (fg, tg) = sums(&mut gpu, 60);
        let scale = norm(fc) * (1.0 / 0.25);
        let d = norm([0, 1, 2].map(|k| tc[k] - tg[k])) / scale;
        println!("moments gpu: one level, CPU {tc:?} GPU {tg:?}, difference {d:.2e} of |F| L; forces {fc:?} {fg:?}");
        assert!(d < 1e-4, "one level: moment differs by {d}");

        let mut cpu = refined();
        let (mut tc, mut fc) = ([0.0; 3], [0.0; 3]);
        for _ in 0..30 {
            cpu.step();
            for a in 0..3 {
                tc[a] += cpu.torque[a];
                fc[a] += cpu.force[a];
            }
        }
        let mut gpu = Sim::with_levels(refined(), true).expect("GPU");
        let (_, tg) = sums(&mut gpu, 30);
        let d = norm([0, 1, 2].map(|k| tc[k] - tg[k])) / (norm(fc) * 8.0);
        println!("moments gpu: two levels, CPU {tc:?} GPU {tg:?}, difference {d:.2e}");
        assert!(d < 1e-4, "two levels: moment differs by {d}");
    }
}
