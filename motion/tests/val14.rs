// SPDX-License-Identifier: AGPL-3.0-or-later
//! VAL-14 (validation/val-14-floating): box barge hydrostatics.

use fluidcraft_motion::body::HullSurface;
use fluidcraft_motion::hydrostatics::{equilibrium, gz_curve, mass_check, ExpectedFloating, MassCheckTolerance, SEA_WATER};
use fluidcraft_motion::{v3, BodySpec};
use std::path::PathBuf;

fn dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../validation/val-14-floating")
}

fn refv(q: &str, heel: f64) -> f64 {
    let s = std::fs::read_to_string(dir().join("reference.csv")).unwrap();
    s.lines().skip(1).map(|l| l.split(',').collect::<Vec<_>>()).find(|f| f[0] == q && f[1].parse::<f64>().unwrap() == heel).map(|f| f[2].parse().unwrap()).unwrap()
}

fn tol(k: &str, f: &str) -> f64 {
    let t: toml::Table = std::fs::read_to_string(dir().join("tolerances.toml")).unwrap().parse().unwrap();
    t[k][f].as_float().unwrap()
}

#[test]
fn val14() {
    let hull = HullSurface::cuboid(v3(-4.0, -1.0, 0.0), v3(4.0, 1.0, 2.0));
    let (m, cg) = (8000.0, v3(0.0, 0.0, 0.6));
    let eq = equilibrium(&hull, cg, m, SEA_WATER);
    let ed = (eq.draft - refv("draft", 0.0)).abs();
    println!("draft {:.6} m, error {ed:.2e}", eq.draft);
    assert!(ed <= tol("draft", "abs"));
    for (phi, gz) in gz_curve(&hull, cg, m, SEA_WATER, &[2.0, 5.0, 10.0]) {
        let e = (gz - refv("gz", phi)).abs();
        println!("GZ({phi}°) = {gz:.6} m, error {e:.2e}");
        assert!(e <= tol("gz", "abs"));
    }
    let spec = BodySpec { name: "Barge".into(), mass: m, cg, ..Default::default() };
    let r = mass_check(&spec, &hull, SEA_WATER, &ExpectedFloating::default(), MassCheckTolerance::default());
    let eg = (r.gm.value - refv("gm", 0.0)).abs();
    println!("GM {:.6} m, error {eg:.2e}; self-righting: {}", r.gm.value, r.vanishing_angle_deg.is_none());
    assert!(eg <= tol("gm", "abs") && r.issues.is_empty());
    let tr = equilibrium(&hull, v3(0.05, 0.0, 0.6), m, SEA_WATER).trim_deg;
    let et = (tr - refv("trim_deg_xg0.05", 0.0)).abs() / refv("trim_deg_xg0.05", 0.0);
    println!("trim {tr:.6}°, relative error {et:.2e}");
    assert!(et <= tol("trim", "rel"));
}
