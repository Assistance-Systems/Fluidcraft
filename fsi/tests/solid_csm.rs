// SPDX-License-Identifier: AGPL-3.0-or-later
//! Structure-only benchmarks of the finite-element solid: Turek & Hron (2006) CSM1, CSM2 and CSM3
//! (the flag alone under gravity) and the cantilever elastica (Bisshopp & Drucker 1945), on
//! coarse meshes. Reference values: https://wwwold.mathematik.tu-dortmund.de/~featflow/ (CSM tests, finest level).

use fluidcraft_case::fsi::Mapping;
use fluidcraft_case::fsi_solid::{SolidAxis, SolidSide, SolidSpec};
use fluidcraft_fsi::solid::Solid;
use fluidcraft_fsi::StructuralSolver;

fn flag(e: f64) -> Solid {
    // the flag runs from the cylinder's surface to point A: 0.6 - (0.2 + sqrt(0.05^2 - 0.01^2)) = 0.35101 m
    let mut spec = SolidSpec::new([0.0; 3], [0.35101, 0.02, 0.01], [16, 2, 1], 1000.0, e, 0.4);
    spec.plane_strain = Some(SolidAxis::Z);
    spec.gravity = [0.0, -2.0, 0.0];
    Solid::new(&spec).unwrap()
}

fn tip(s: &Solid, d: &[f64]) -> [f64; 3] {
    s.transfer(&[s.monitor_point().unwrap()], Mapping::Rbf).unwrap().displacements(d)[0]
}

fn csm_static(mu: f64) -> [f64; 3] {
    let mut s = flag(2.0 * mu * 1.4);
    s.begin_step(None).unwrap();
    let d = s.solve(&vec![0.0; s.dofs()]).unwrap();
    tip(&s, &d)
}

#[test]
fn csm1_static_tip_displacement() {
    let u = csm_static(0.5e6);
    println!("CSM1 {u:?}");
    assert!((u[0] + 7.18767e-3).abs() < 0.03 * 7.18767e-3 && (u[1] + 66.1023e-3).abs() < 0.02 * 66.1023e-3, "{u:?}");
}

#[test]
fn csm2_static_tip_displacement() {
    let u = csm_static(2.0e6);
    println!("CSM2 {u:?}");
    assert!((u[0] + 0.469e-3).abs() < 0.06 * 0.469e-3 && (u[1] + 16.9739e-3).abs() < 0.02 * 16.9739e-3, "{u:?}");
}

#[test]
fn csm3_flag_released_under_gravity_oscillates_about_the_static_value() {
    // gravity suddenly on: uy(A) swings between about 0 and twice the static value, near 1.1 Hz
    let mut s = flag(1.4e6);
    let dt = 0.01;
    let mut series = vec![];
    for _ in 0..130 {
        s.begin_step(Some(dt)).unwrap();
        let d = s.solve(&vec![0.0; s.dofs()]).unwrap();
        s.end_step().unwrap();
        series.push(tip(&s, &d)[1]);
    }
    let min = series.iter().cloned().fold(f64::INFINITY, f64::min);
    let max = series.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    println!("CSM3 uy(A) from {max:.4e} to {min:.4e}");
    // reference: -63.607e-3 +- 65.160e-3
    assert!((min + 128.8e-3).abs() < 0.1 * 128.8e-3 && max.abs() < 5e-3, "{min} {max}");
    // first return to the start after about one period, 1 / 1.0995 = 0.91 s
    let t_max = series.iter().position(|&x| x == min).unwrap() as f64 * dt;
    assert!(t_max > 0.35 && t_max < 0.6, "the first minimum is half a period (0.45 s) in: {t_max}");
}

#[test]
fn cantilever_elastica_tip() {
    // slender block, load P L^2 / EI = 1: tip y / L = 0.3017, x / L = 0.9436 (Bisshopp & Drucker 1945)
    let mut spec = SolidSpec::new([0.0; 3], [1.0, 0.025, 0.025], [12, 1, 1], 1000.0, 1.0e7, 0.0);
    spec.load_steps = 8;
    let mut s = Solid::new(&spec).unwrap();
    let ei = 1.0e7 * 0.025f64.powi(4) / 12.0;
    let f = s.side_load(SolidSide::XMax, [0.0, ei / (0.025 * 0.025), 0.0]);
    s.begin_step(None).unwrap();
    let d = s.solve(&f).unwrap();
    let u = s.transfer(&[[1.0, 0.0125, 0.0125]], Mapping::Rbf).unwrap().displacements(&d)[0];
    assert!((u[1] - 0.3017).abs() < 0.02 * 0.3017 && (1.0 + u[0] - 0.9436).abs() < 0.01, "{u:?}");
}

fn flag_on(e: f64, ne: [usize; 3]) -> Solid {
    flag_of_length(e, ne, 0.35101)
}

fn flag_of_length(e: f64, ne: [usize; 3], length: f64) -> Solid {
    let mut spec = SolidSpec::new([0.0; 3], [length, 0.02, 0.01], ne, 1000.0, e, 0.4);
    spec.plane_strain = Some(SolidAxis::Z);
    spec.gravity = [0.0, -2.0, 0.0];
    Solid::new(&spec).unwrap()
}

fn static_tip(mu: f64, ne: [usize; 3]) -> [f64; 3] {
    let mut s = flag_on(2.0 * mu * 1.4, ne);
    s.begin_step(None).unwrap();
    let d = s.solve(&vec![0.0; s.dofs()]).unwrap();
    tip(&s, &d)
}

/// CSM1 and CSM2 on three meshes: the tip displacement against the benchmark's finest level (Turek &
/// Hron 2006; FeatFlow tables), whose own levels agree to 1e-4 of each other. 33 s in a release build,
/// so it is run by `cargo xtask validate fsi-turek-hron-csm1 --tier standard` and not by the crate's gate.
#[test]
#[ignore]
fn csm1_and_csm2_converge_with_the_mesh() {
    let meshes = [[16, 2, 1], [32, 4, 1], [64, 8, 1]];
    for (name, mu, rx, ry) in [("CSM1", 0.5e6, -7.18767e-3, -66.1023e-3), ("CSM2", 2.0e6, -0.469e-3, -16.9739e-3)] {
        let mut errs = vec![];
        for ne in meshes {
            let u = static_tip(mu, ne);
            let (ex, ey) = (100.0 * (u[0] / rx - 1.0), 100.0 * (u[1] / ry - 1.0));
            println!("{name} {}x{}: ux {:.5e} ({ex:+.3} %), uy {:.5e} ({ey:+.3} %)", ne[0], ne[1], u[0], u[1]);
            errs.push((ex.abs(), ey.abs()));
        }
        // the middle mesh is much closer than the coarse one, and the finest is within 0.35 % (ux) and 0.2 % (uy) of the
        // benchmark. It does not converge to it exactly: the flag here is a straight-rooted block 0.35101 m long, the
        // benchmark's is clamped on the cylinder's arc (0.35 m long on the centre line, 0.35101 m on its edges), so the
        // tip of this block is a little too soft (+0.26 % in ux and +0.14 % in uy at 64 x 8, +0.43 % and +0.24 % at 128 x 16 in
        // solid_csm_fine.rs; see the README)
        assert!(errs[1].0 < 0.3 * errs[0].0 && errs[1].1 < 0.3 * errs[0].1, "{name}: {errs:?}");
        assert!(errs[2].0 < 0.35 && errs[2].1 < 0.2, "{name}: {errs:?}");
    }
}

/// CSM3, the flag let go under gravity: mean, amplitude and frequency of ux(A) and uy(A), by the benchmark's definitions
/// (mean = (max + min) / 2, amplitude = (max - min) / 2, frequency = 1 / T from the upward crossings of the mean), against
/// Turek & Hron's finest level (ux -14.305 +- 14.305 mm, uy -63.607 +- 65.160 mm, 1.0995 Hz at dt 0.005; 1.0978 Hz at dt 0.01).
fn csm3_statistics(ne: [usize; 3], dt: f64, steps: usize, length: f64) -> ([f64; 4], f64) {
    let mut s = flag_of_length(1.4e6, ne, length);
    let (mut ux, mut uy) = (vec![], vec![]);
    for _ in 0..steps {
        s.begin_step(Some(dt)).unwrap();
        let d = s.solve(&vec![0.0; s.dofs()]).unwrap();
        s.end_step().unwrap();
        let u = tip(&s, &d);
        ux.push(u[0]);
        uy.push(u[1]);
    }
    let stats = |v: &[f64]| {
        let (mx, mn) = v.iter().fold((f64::MIN, f64::MAX), |(a, b), &x| (a.max(x), b.min(x)));
        (0.5 * (mx + mn), 0.5 * (mx - mn))
    };
    let (mx, ax) = stats(&ux);
    let (my, ay) = stats(&uy);
    let cross: Vec<f64> = (1..uy.len()).filter(|&i| uy[i - 1] < my && uy[i] >= my).map(|i| (i as f64 - 1.0 + (my - uy[i - 1]) / (uy[i] - uy[i - 1])) * dt).collect();
    assert!(cross.len() >= 5, "only {} periods", cross.len());
    let f = (cross.len() - 1) as f64 / (cross[cross.len() - 1] - cross[0]);
    println!(
        "CSM3 {}x{} dt {dt} root {length} m: ux(A) {:.3} +- {:.3} mm (ref -14.305 +- 14.305), uy(A) {:.3} +- {:.3} mm (ref -63.607 +- 65.160), f {f:.4} Hz (ref 1.0995 at dt 0.005, 1.0978 at 0.01), {} crossings",
        ne[0],
        ne[1],
        1e3 * mx,
        1e3 * ax,
        1e3 * my,
        1e3 * ay,
        cross.len()
    );
    ([mx, ax, my, ay], f)
}

/// About five periods at the benchmark's time step 0.01 s on the coarse mesh (a minute in release).
#[test]
#[ignore]
fn csm3_mean_amplitude_and_frequency() {
    let ([mx, ax, my, ay], f) = csm3_statistics([16, 2, 1], 0.01, 600, 0.35101);
    assert!((f / 1.0995 - 1.0).abs() < 0.01, "frequency {f}");
    assert!((my / -63.607e-3 - 1.0).abs() < 0.02 && (ay / 65.160e-3 - 1.0).abs() < 0.02, "uy {my} {ay}");
    assert!((mx / -14.305e-3 - 1.0).abs() < 0.02 && (ax / 14.305e-3 - 1.0).abs() < 0.02, "ux {mx} {ax}");
}

/// The finer mesh and the benchmark's finest time step: 32 x 4 elements, dt 0.005, six seconds, for the two straight roots that
/// bracket the benchmark's arc root (0.35 m and 0.35101 m, see the test below for the static case). A longer flag is softer, so
/// its frequency is lower and its displacements larger; the benchmark's frequency and its mean uy must lie between the two.
/// The two runs go on two threads (about five minutes each in release: for a workstation).
#[test]
#[ignore]
fn csm3_on_the_finer_mesh_and_time_step() {
    let (long, short) = std::thread::scope(|sc| {
        let a = sc.spawn(|| csm3_statistics([32, 4, 1], 0.005, 1200, 0.35101));
        let b = sc.spawn(|| csm3_statistics([32, 4, 1], 0.005, 1200, 0.35));
        (a.join().unwrap(), b.join().unwrap())
    });
    let (([mx, ax, my, ay], f), ([mx0, ax0, my0, ay0], f0)) = (long, short);
    println!("bracket (root 0.35101 m | root 0.35 m | benchmark): f {f:.4} | {f0:.4} | 1.0995 Hz");
    println!("  ux mean {:.3} | {:.3} | -14.305 mm, amplitude {:.3} | {:.3} | 14.305 mm", 1e3 * mx, 1e3 * mx0, 1e3 * ax, 1e3 * ax0);
    println!("  uy mean {:.3} | {:.3} | -63.607 mm, amplitude {:.3} | {:.3} | 65.160 mm", 1e3 * my, 1e3 * my0, 1e3 * ay, 1e3 * ay0);
    assert!(f < 1.0995 && 1.0995 < f0, "frequency {f} {f0}");
    for (mx, ax, my, ay) in [(mx, ax, my, ay), (mx0, ax0, my0, ay0)] {
        assert!((my / -63.607e-3 - 1.0).abs() < 0.02 && (ay / 65.160e-3 - 1.0).abs() < 0.02, "uy {my} {ay}");
        assert!((mx / -14.305e-3 - 1.0).abs() < 0.03 && (ax / 14.305e-3 - 1.0).abs() < 0.03, "ux {mx} {ax}");
    }
}

/// The benchmark's flag is clamped on the cylinder's arc, so it is 0.35 m long on its centre line and 0.35101 m on its two
/// edges; a straight-rooted block cannot be both. The benchmark's tip displacement must lie between those of the block of
/// 0.35 m and the block of 0.35101 m (the second is the one the other tests use), which is the size of the difference the
/// refinement study leaves (ux +0.26 %, uy +0.14 % at 64 x 8).
#[test]
#[ignore]
fn the_benchmarks_arc_root_lies_between_the_two_straight_roots() {
    for (name, mu, rx, ry) in [("CSM1", 0.5e6, -7.18767e-3, -66.1023e-3), ("CSM2", 2.0e6, -0.469e-3, -16.9739e-3)] {
        let tip_of = |length: f64| {
            let mut s = flag_of_length(2.0 * mu * 1.4, [64, 8, 1], length);
            s.begin_step(None).unwrap();
            let d = s.solve(&vec![0.0; s.dofs()]).unwrap();
            tip(&s, &d)
        };
        let (short, long) = (tip_of(0.35), tip_of(0.35101));
        println!("{name} 64x8: root at 0.35 m: ux {:.5e} uy {:.5e}; at 0.35101 m: ux {:.5e} uy {:.5e}; benchmark ux {rx:.5e} uy {ry:.5e}", short[0], short[1], long[0], long[1]);
        // displacements are negative: the longer flag bends more, the benchmark lies between
        assert!(short[0] > rx && long[0] < rx && short[1] > ry && long[1] < ry, "{name}: {short:?} {long:?}");
    }
}
