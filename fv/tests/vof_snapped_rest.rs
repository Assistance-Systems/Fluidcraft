// SPDX-License-Identifier: AGPL-3.0-or-later
//! Still water around a snapped body that pierces the surface (a 2D cylinder, the waterline
//! through its centre): the snapped cut cells at the waterline must stay at rest, as the
//! castellated cells do, also with non-orthogonal correctors. A hull in a towing tank has the
//! same cells along its waterline; before the correction skipped the faces at the surface, the
//! sphere drove air at 1.3 m/s.
//!
//! `cargo test -p fluidcraft-fv --release --test vof_snapped_rest -- --nocapture` prints the numbers.

#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::octree::{generate, FreeSurfaceBand, OctreeSpec, Surface};
use std::f64::consts::PI;

type V3 = [f64; 3];

fn cylinder(n: usize, r: f64, c: [f64; 2]) -> Vec<[V3; 3]> {
    (0..n)
        .flat_map(|k| {
            let p = |k: usize, z: f64| {
                let a = 2.0 * PI * k as f64 / n as f64;
                [c[0] + r * a.cos(), c[1] + r * a.sin(), z]
            };
            [[p(k, -1.0), p(k + 1, -1.0), p(k + 1, 1.0)], [p(k, -1.0), p(k + 1, 1.0), p(k, 1.0)]]
        })
        .collect()
}

/// Largest speed (and where) over `steps` steps of `dt` in a closed 1 x 0.6 m tank with calm
/// water at y = 0.3 and a cylinder of radius 0.1 m centred on the surface.
fn rest(snapped: bool, steps: usize, dt: f64) -> (f64, V3) {
    let t = 0.01;
    let tris = cylinder(128, 0.1, [0.5, 0.3]);
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [1.0, 0.6, t], 0.6 / 8.0);
    spec.two_d = true;
    spec.buffer_layers = 3;
    spec.surfaces.push(Surface { name: "body".into(), triangles: tris.clone(), size: Some(0.2 / 16.0), remove_inside: true });
    let mut mesh = generate(&spec).unwrap().mesh;
    if snapped {
        let rep = fluidcraft_mesh::snap::snap(&mut mesh, &[("body", &tris)], 3);
        println!("{rep:?}");
    }
    let names: Vec<String> = mesh.patches().iter().map(|p| p.name.clone()).collect();
    let bcs: Vec<(&str, FreeSurfaceBc)> = names
        .iter()
        .map(|n| {
            let bc = if n == "domain/z-" || n == "domain/z+" { FreeSurfaceBc::Empty } else { FreeSurfaceBc::Wall([0.0; 3]) };
            (n.as_str(), bc)
        })
        .collect();
    let settings = Settings { non_orth_correctors: 1, ..Settings::default() };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_calm_water(0.3);
    let mut umax = 0.0f64;
    for _ in 0..steps {
        umax = umax.max(s.step(dt).max_speed);
    }
    let cc = s.m.mesh.cell_centres();
    let (mut best, mut at) = (0.0, [0.0; 3]);
    for c in 0..s.m.n_cells() {
        let v = (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
        if v > best {
            best = v;
            at = cc[c];
        }
    }
    println!("snapped {snapped}: max |u| over the run {umax:.3e} m/s, at the end {best:.3e} m/s at {at:?}");
    (umax, at)
}

#[test]
fn still_water_around_a_snapped_body() {
    let (castellated, _) = rest(false, 50, 1e-3);
    let (snapped, _) = rest(true, 50, 1e-3);
    assert!(castellated < 1e-6, "castellated: spurious currents {castellated} m/s");
    assert!(snapped < 1e-6, "snapped: spurious currents {snapped} m/s");
}

fn sphere(n: usize, r: f64, c: V3) -> Vec<[V3; 3]> {
    let p = |i: usize, j: usize| {
        let (th, ph) = (PI * i as f64 / n as f64, 2.0 * PI * j as f64 / (2 * n) as f64);
        [c[0] + r * th.sin() * ph.cos(), c[1] + r * th.sin() * ph.sin(), c[2] + r * th.cos()]
    };
    let mut t = Vec::new();
    for i in 0..n {
        for j in 0..2 * n {
            let (a, b, cc, d) = (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1));
            if i > 0 {
                t.push([a, b, d]);
            }
            if i + 1 < n {
                t.push([b, cc, d]);
            }
        }
    }
    t
}

/// The same in 3D: a sphere of radius 0.1 m centred on the surface (z up), tank 0.6 m wide.
fn rest_3d(snapped: bool, level: f64, band: bool, steps: usize, dt: f64) -> f64 {
    let tris = sphere(48, 0.1, [0.3, 0.3, 0.3]);
    let mut spec = OctreeSpec::new([0.0, 0.0, 0.0], [0.6, 0.6, 0.6], 0.6 / 6.0);
    spec.buffer_layers = 2;
    spec.surfaces.push(Surface { name: "body".into(), triangles: tris.clone(), size: Some(0.2 / 10.0), remove_inside: true });
    if band {
        // the towing-tank band: cells twice as wide as tall at the surface
        spec.band = Some(FreeSurfaceBand { z: level, half_thickness: 0.05, dz: 0.0125, dx: 0.025, horizontal: None, wave_height: 0.0 });
    }
    let mut mesh = generate(&spec).unwrap().mesh;
    if snapped {
        let rep = fluidcraft_mesh::snap::snap(&mut mesh, &[("body", &tris)], 3);
        println!("{rep:?}");
    }
    let names: Vec<String> = mesh.patches().iter().map(|p| p.name.clone()).collect();
    let bcs: Vec<(&str, FreeSurfaceBc)> = names.iter().map(|n| (n.as_str(), FreeSurfaceBc::Wall([0.0; 3]))).collect();
    let settings = Settings { gravity: [0.0, 0.0, -9.81], non_orth_correctors: 1, ..Settings::default() };
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, settings).unwrap();
    s.set_calm_water(level);
    let mut umax = 0.0f64;
    for _ in 0..steps {
        umax = umax.max(s.step(dt).max_speed);
    }
    let cc = s.m.mesh.cell_centres();
    let (mut best, mut at, mut ci) = (0.0, [0.0; 3], 0);
    for c in 0..s.m.n_cells() {
        let v = (0..3).map(|i| s.u[i].cells[c].powi(2)).sum::<f64>().sqrt();
        if v > best {
            best = v;
            at = cc[c];
            ci = c;
        }
    }
    println!(
        "3D snapped {snapped}, level {level}, band {band}: {} cells, max |u| over the run {umax:.3e} m/s, at the end {best:.3e} m/s at {at:?} (α {:.3}, {} faces)",
        s.m.n_cells(),
        s.alpha.cells[ci],
        s.m.mesh.cell_faces(ci).len()
    );
    umax
}

#[test]
fn still_water_around_a_snapped_sphere() {
    for (level, band) in [(0.3, false), (0.3043, false), (0.3043, true)] {
        let castellated = rest_3d(false, level, band, 20, 1e-3);
        let snapped = rest_3d(true, level, band, 20, 1e-3);
        assert!(castellated < 1e-6, "castellated, level {level}: spurious currents {castellated} m/s");
        assert!(snapped < 1e-6, "snapped, level {level}: spurious currents {snapped} m/s");
    }
}
