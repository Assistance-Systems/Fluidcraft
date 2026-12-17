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
