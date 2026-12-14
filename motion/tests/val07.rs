// SPDX-License-Identifier: AGPL-3.0-or-later
//! VAL-07 part 1 (validation/val-07-motion): rigid-body motion against exact solutions.

use fluidcraft_motion::*;
use std::path::PathBuf;

fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../validation/val-07-motion")
}

fn reference(case: &str, q: &str) -> Vec<(f64, f64)> {
    let s = std::fs::read_to_string(dir().join("reference.csv")).unwrap();
    s.lines()
        .skip(1)
        .filter_map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            (f[0] == case && f[2] == q).then(|| (f[1].parse().unwrap(), f[3].parse().unwrap()))
        })
        .collect()
}

fn tol(case: &str, key: &str) -> f64 {
    let t: toml::Table = std::fs::read_to_string(dir().join("tolerances.toml")).unwrap().parse().unwrap();
    t[case][key].as_float().unwrap()
}

#[test]
fn free_fall() {
    let mut b = SixDof::new(1000.0, Mat3::diag(v3(1.0, 1.0, 1.0)), Kinematics { pos: v3(0.0, 0.0, 20.0), vel: v3(2.0, 0.0, 0.0), ..Default::default() });
    let dt = 0.01;
    let mut states = vec![b.committed()];
    for _ in 0..200 {
        states.push(b.advance(dt, |_| NO_LOADS, 1));
    }
    let at = |t: f64| states[(t / dt).round() as usize];
    let (mut ez, mut ev) = (0.0f64, 0.0f64);
    for (t, z) in reference("free_fall", "z") {
        ez = ez.max((at(t).pos.z - z).abs());
    }
    for (t, v) in reference("free_fall", "vz") {
        ev = ev.max((at(t).vel.z - v).abs());
    }
    println!("free_fall: max |z error| = {ez:.2e} m, max |vz error| = {ev:.2e} m/s");
    assert!(ez <= tol("free_fall", "z_abs") && ev <= tol("free_fall", "vz_abs"));
}

fn heave(dt: f64) -> f64 {
    let (m, k, c, z0) = (1000.0, 40000.0, 2000.0, 0.1);
    let g = 9.80665;
    let mut b = SixDof::new(m, Mat3::diag(v3(1.0, 1.0, 1.0)), Kinematics { pos: v3(0.0, 0.0, z0), ..Default::default() })
        .with_dofs(Dofs::heave_only())
        .with_coupling(CouplingSettings { tolerance: 1e-12, max_iterations: 50, ..Default::default() });
    let fluid = |s: &Kinematics| loads(v3(0.0, 0.0, m * g - k * s.pos.z - c * s.vel.z), Vec3::ZERO);
    b.set_initial_loads(fluid(&b.committed()));
    let n = (3.0 / dt).round() as usize;
    let mut states = vec![b.committed()];
    for _ in 0..n {
        let r = coupled_step(&mut b, dt, fluid);
        assert!(r.converged, "coupling did not converge: {r:?}");
        states.push(r.state);
    }
    reference("heave_decay", "z").iter().map(|&(t, z)| (states[(t / dt).round() as usize].pos.z - z).abs()).fold(0.0, f64::max)
}

#[test]
fn heave_decay() {
    let errs: Vec<f64> = [0.02, 0.01, 0.005].iter().map(|&dt| heave(dt)).collect();
    let order = (errs[1] / errs[2]).log2();
    println!("heave_decay: max |z error| = {:.2e}, {:.2e}, {:.2e} m; order {order:.2}", errs[0], errs[1], errs[2]);
    assert!(errs[2] <= tol("heave_decay", "z_max_abs_finest"));
    assert!(order >= tol("heave_decay", "min_order"));
}

#[test]
fn torque_free() {
    let mut b = SixDof::new(1.0, Mat3::diag(v3(1.0, 2.0, 3.0)), Kinematics { omega: v3(0.01, 2.0, 0.01), ..Default::default() }).with_gravity(Vec3::ZERO);
    let (e0, l0) = (b.kinetic_energy(&b.committed()), b.angular_momentum(&b.committed()));
    for _ in 0..1000 {
        b.advance(0.002, |_| NO_LOADS, 1);
    }
    let s = b.committed();
    let de = (b.kinetic_energy(&s) - e0).abs() / e0;
    let dl = (b.angular_momentum(&s) - l0).norm() / l0.norm();
    println!("torque_free: energy change {de:.2e}, angular momentum change {dl:.2e}");
    assert!(de <= tol("torque_free", "energy_rel") && dl <= tol("torque_free", "momentum_rel"));
}
