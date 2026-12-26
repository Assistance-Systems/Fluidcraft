// SPDX-License-Identifier: AGPL-3.0-or-later
//! A sliding mesh on a small case: circular Couette flow between a turning inner cylinder
//! (r = 1, Ω = 1) and a resting outer one (r = 2), the inner half of the gap meshed on its own
//! and turning with the cylinder, joined to the outer half by a sliding interface at r = 1.5.
//! The exact solution, u_θ = A r + B / r, is steady in the resting frame: the mesh turns
//! underneath it, and it must stay. Every step: the space conservation law in every cell (the
//! faces sweep nothing net), continuity, the cells' total volume; at the end the velocity.
#![allow(clippy::needless_range_loop)]

use fluidcraft_fv::interface::{region_of, SlidingMesh};
use fluidcraft_fv::ops::{self, TimeScheme};
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::interface::{flow_across, InterfaceSpec};
use fluidcraft_mesh::{PatchKind, PolyMesh};

/// Two rings about z, one cell thick: r 1 to 1.5 in `n1` × `t1` cells (across × round) and
/// r 1.5 to 2 in `n2` × `t2` cells, touching at r = 1.5 without sharing points.
fn rings(n1: usize, t1: usize, n2: usize, t2: usize) -> PolyMesh {
    let mut points = Vec::new();
    let mut cells = Vec::new();
    let mut first_outer = 0;
    for (k, (nr, nt, r0)) in [(n1, t1, 1.0), (n2, t2, 1.5)].into_iter().enumerate() {
        let base = points.len();
        if k == 1 {
            first_outer = base;
        }
        let id = |i: usize, j: usize, z: usize| base + i + (nr + 1) * (j % nt + nt * z);
        for z in 0..2 {
            for j in 0..nt {
                for i in 0..=nr {
                    let (r, t) = (r0 + 0.5 * i as f64 / nr as f64, 2.0 * std::f64::consts::PI * j as f64 / nt as f64);
                    points.push([r * t.cos(), r * t.sin(), 0.1 * z as f64]);
                }
            }
        }
        for j in 0..nt {
            for i in 0..nr {
                let c = [id(i, j, 0), id(i + 1, j, 0), id(i + 1, j + 1, 0), id(i, j + 1, 0), id(i, j, 1), id(i + 1, j, 1), id(i + 1, j + 1, 1), id(i, j + 1, 1)];
                cells.push(hex_faces(&c));
            }
        }
    }
    let specs = [
        PatchSpec::new("inner", PatchKind::Wall),
        PatchSpec::new("rotor_out", PatchKind::Patch),
        PatchSpec::new("stator_in", PatchKind::Patch),
        PatchSpec::new("outer", PatchKind::Wall),
        PatchSpec::new("frontAndBack", PatchKind::Empty),
    ];
    build(points, &cells, &specs, |f, p| {
        let r = |q: &[f64; 3]| (q[0] * q[0] + q[1] * q[1]).sqrt();
        let at = |v: f64| p.iter().all(|q| (r(q) - v).abs() < 1e-9);
        if p.iter().all(|q| q[2] == p[0][2]) {
            4
        } else if at(1.0) {
            0
        } else if at(2.0) {
            3
        } else if f[0] < first_outer {
            1
        } else {
            2
        }
    })
    .unwrap()
}

/// Net flux out of every cell, relative to the flux through its faces.
fn imbalance(m: &FvMesh, flux: &[f64]) -> f64 {
    let div = ops::divergence(m, flux);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut through = vec![0.0; m.n_cells()];
    for f in 0..m.mesh.n_faces() {
        through[own[f]] += flux[f].abs();
        if f < m.n_internal() {
            through[nb[f]] += flux[f].abs();
        }
    }
    (0..m.n_cells()).map(|c| div[c].abs() / through[c].max(1e-300)).fold(0.0, f64::max)
}

#[test]
fn couette_flow_stays_put_while_the_mesh_slides_under_it() {
    let base = rings(4, 96, 4, 80);
    let zone = region_of(&base, "inner");
    assert_eq!(zone.len(), 4 * 96);
    let omega = 1.0;
    let spec = InterfaceSpec { name: "gap".into(), side_a: vec!["rotor_out".into()], side_b: vec!["stator_in".into()] };
    let (mut sliding, glued) = SlidingMesh::new(base, &zone, [0.0; 3], [0.0, 0.0, 1.0], omega, vec![spec]).unwrap();
    assert!((sliding.reports()[0].min_cover - 1.0).abs() < 1e-9, "{:?}", sliding.reports()[0].min_cover);
    let bcs = [("inner", FlowBc::MovingWall), ("outer", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(glued), &bcs, Settings { nu: 0.1, alpha_u: 0.9, ..Default::default() }).unwrap();
    let (r1, r2) = (1.0f64, 2.0f64);
    let (a, b) = (-omega * r1 * r1 / (r2 * r2 - r1 * r1), omega * r1 * r1 * r2 * r2 / (r2 * r2 - r1 * r1));
    let exact = move |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let ut = a * r + b / r;
        [-ut * x[1] / r, ut * x[0] / r, 0.0]
    };
    s.set_velocity(exact);
    let dt = 0.05;
    s.start_transient(dt, TimeScheme::Euler);
    let volume: f64 = s.m.mesh.cell_volumes().iter().sum();
    for step in 0..6 {
        s.begin_step();
        sliding.advance(&mut s).unwrap();
        // the space conservation law: no cell changes its volume, so no cell's faces sweep any
        let gcl = {
            let mm = s.motion.as_ref().unwrap();
            let div = ops::divergence(&s.m, &mm.mesh_flux);
            let vol = s.m.mesh.cell_volumes();
            (0..s.m.n_cells()).map(|c| div[c].abs() * dt / vol[c]).fold(0.0, f64::max)
        };
        assert!(gcl < 1e-12, "step {step}: a cell's faces sweep {gcl} of its volume");
        let total: f64 = s.m.mesh.cell_volumes().iter().sum();
        assert!((total / volume - 1.0).abs() < 1e-12, "step {step}: volume {total} against {volume}");
        let mut last = None;
        for _ in 0..40 {
            let r = s.iterate();
            last = Some(r);
            if r.below(s.dims, 1e-9) {
                break;
            }
        }
        assert!(last.unwrap().below(s.dims, 1e-6), "step {step}: {last:?}");
        s.end_step();
        let worst = imbalance(&s.m, &s.flux);
        assert!(worst < 1e-8, "step {step}: a cell's net flux is {worst} of its through-flow");
        // nothing flows across the interface on balance
        let across = flow_across(&sliding.reports()[0], &s.flux);
        assert!(across.abs() < 1e-9, "step {step}: {across} across the interface");
    }
    // the zone turned by 0.3 rad (8 of its cells, 7 of the outer ring's), the flow stayed
    assert!((sliding.angle() - 0.3).abs() < 1e-12);
    let cc = s.m.mesh.cell_centres();
    let mut err: f64 = 0.0;
    for c in 0..s.m.n_cells() {
        let e = exact(cc[c]);
        err = err.max((s.u[0].cells[c] - e[0]).abs().max((s.u[1].cells[c] - e[1]).abs()));
    }
    // (the mesh's own error: 0.015 for the steady flow on the same mesh at rest)
    assert!(err < 0.02, "largest velocity error {err}");
}

/// The same flow after the inner half of the gap has turned by 0.3 rad in steps of `dt` (BDF2),
/// on `k` times 2 + 2 cells across the gap and 48 and 40 round it: the L2 error of the velocity,
/// m/s.
fn error_after_sliding(k: usize, dt: f64) -> f64 {
    let base = rings(2 * k, 48 * k, 2 * k, 40 * k);
    let zone = region_of(&base, "inner");
    let spec = InterfaceSpec { name: "gap".into(), side_a: vec!["rotor_out".into()], side_b: vec!["stator_in".into()] };
    let (mut sliding, glued) = SlidingMesh::new(base, &zone, [0.0; 3], [0.0, 0.0, 1.0], 1.0, vec![spec]).unwrap();
    let bcs = [("inner", FlowBc::MovingWall), ("outer", FlowBc::Wall([0.0; 3]))];
    let mut s = Simple::new(FvMesh::new(glued), &bcs, Settings { nu: 0.1, alpha_u: 0.9, ..Default::default() }).unwrap();
    // u_θ = −r/3 + 4/(3r)
    let exact = |x: [f64; 3]| {
        let r = x[0].hypot(x[1]);
        let ut = -r / 3.0 + 4.0 / (3.0 * r);
        [-ut * x[1] / r, ut * x[0] / r, 0.0]
    };
    s.set_velocity(exact);
    s.start_transient(dt, TimeScheme::Bdf2);
    let steps = (0.3 / dt).round() as usize;
    for step in 0..steps {
        s.begin_step();
        sliding.advance(&mut s).unwrap();
        let settled = (0..80).any(|_| s.iterate().below(s.dims, 1e-9));
        assert!(settled || s.iterate().below(s.dims, 1e-6), "step {step} did not settle");
        s.end_step();
    }
    assert!((sliding.angle() - 0.3).abs() < 1e-12);
    let (cc, vol) = (s.m.mesh.cell_centres(), s.m.mesh.cell_volumes());
    let e2: f64 = (0..s.m.n_cells())
        .map(|c| {
            let e = exact(cc[c]);
            vol[c] * ((s.u[0].cells[c] - e[0]).powi(2) + (s.u[1].cells[c] - e[1]).powi(2))
        })
        .sum();
    (e2 / s.m.mesh.volume()).sqrt()
}

/// The error under a sliding mesh falls with the square of the cells and of the time step (BDF2),
/// halved together. The cells that turn carry the velocity's components through directions that
/// change, so the time step counts although the flow is steady.
#[test]
fn the_error_under_a_sliding_mesh_falls_with_the_cells_and_the_time_step() {
    let e = [(1, 0.1), (2, 0.05), (4, 0.025)].map(|(k, dt)| error_after_sliding(k, dt));
    let p = [(e[0] / e[1]).log2(), (e[1] / e[2]).log2()];
    println!("L2 errors {:.3e}, {:.3e}, {:.3e} m/s, orders {p:.2?}", e[0], e[1], e[2]);
    assert!(p.iter().all(|p| *p > 1.8), "orders {p:.2?} ({e:?})");
}
