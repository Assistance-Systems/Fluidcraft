// SPDX-License-Identifier: AGPL-3.0-or-later
//! VAL-16 (validation/val-16-launch): launch calculator checks.

use fluidcraft_motion::launch::{LaunchParams, LaunchPhase, Phase, TrajectoryPoint};
use fluidcraft_motion::STANDARD_GRAVITY;
use std::path::PathBuf;

fn tol(case: &str, key: &str) -> f64 {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../validation/val-16-launch");
    let t: toml::Table = std::fs::read_to_string(dir.join("tolerances.toml")).unwrap().parse().unwrap();
    t[case][key].as_float().unwrap()
}

#[test]
fn val16() {
    let p = LaunchParams::default();
    let r = LaunchPhase::solve(&p).unwrap();
    let b = p.ramp_angle_deg.to_radians();
    let tip = r.trajectory.iter().find(|q| q.phase == Phase::Rotation).unwrap();
    let ev = ((tip.vx * tip.vx + tip.vz * tip.vz).sqrt() - (2.0 * STANDARD_GRAVITY * (b.sin() - p.friction * b.cos()) * p.slide_length).sqrt()).abs();
    println!("skid exit speed error {ev:.2e} m/s");
    assert!(ev <= tol("skid", "exit_speed_abs"));

    let p0 = LaunchParams { friction: 0.0, ..LaunchParams::default() };
    let r0 = LaunchPhase::solve(&p0).unwrap();
    let e = |q: &TrajectoryPoint| 0.5 * p0.mass * (q.vx * q.vx + q.vz * q.vz) + 0.5 * p0.pitch_inertia * q.pitch_rate_deg_s.to_radians().powi(2) + p0.mass * STANDARD_GRAVITY * q.z;
    let e0 = e(&r0.trajectory[0]);
    let de = r0.trajectory.iter().map(|q| (e(q) - e0).abs() / e0).fold(0.0, f64::max);
    println!("energy change (frictionless) {de:.2e}");
    assert!(de <= tol("energy", "rel_change_max"));

    let ff: Vec<_> = r.trajectory.iter().filter(|q| q.phase == Phase::FreeFall).collect();
    let (a, z) = (ff[1], ff[ff.len() - 1]);
    let eaz = ((z.vz - a.vz) / (z.t - a.t) + STANDARD_GRAVITY).abs();
    let evx = (z.vx - a.vx).abs();
    println!("free fall: vertical acc error {eaz:.2e}, vx change {evx:.2e}");
    assert!(eaz <= tol("free_fall", "vertical_acc_abs") && evx <= tol("free_fall", "horizontal_speed_abs"));

    let c = LaunchPhase::solve(&LaunchParams { dt: Some(2e-4), ..LaunchParams::default() }).unwrap();
    let (dp, ds) = ((c.pitch_deg - r.pitch_deg).abs(), (c.speed - r.speed).abs());
    println!("step convergence: pitch {dp:.2e} deg, speed {ds:.2e} m/s");
    assert!(dp <= tol("convergence", "pitch_deg_abs") && ds <= tol("convergence", "speed_abs"));
    println!("hand-off: {:.2} m/s, pitch {:.1} deg, pitch rate {:.1} deg/s, t = {:.3} s", r.speed, r.pitch_deg, r.pitch_rate_deg_s, r.time);
}
