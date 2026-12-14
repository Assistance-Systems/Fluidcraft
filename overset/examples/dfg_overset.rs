// SPDX-License-Identifier: AGPL-3.0-or-later
//! DFG benchmark 2D-1 (Schäfer & Turek 1996), cylinder at Re = 20, on overset meshes: a
//! uniform Cartesian background channel and an O-grid around the cylinder.
//!
//! `cargo run --release -p fluidcraft-overset --example dfg_overset [h_bg] [n_theta]`
//! (defaults 0.005 and 160). Prints C_D, C_L and Δp against the benchmark ranges.

use fluidcraft_fv::simple::{FlowBc, Settings as FlowSettings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{shapes, Assembly, Component, Composite, Rigid, Settings};
use std::sync::Arc;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let h: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(0.005);
    let n_theta: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(160);
    let r = run(h, n_theta);
    println!("{r}");
}

pub struct DfgResult {
    pub cd: f64,
    pub cl: f64,
    pub dp: f64,
    pub cells: usize,
    pub iterations: usize,
    pub seconds: f64,
}

impl std::fmt::Display for DfgResult {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "cells {}, iterations {}, {:.0} s: C_D = {:.4} (ref 5.57-5.59), C_L = {:.4} (ref 0.0104-0.0110), dp = {:.4} (ref 0.1172-0.1176)",
            self.cells, self.iterations, self.seconds, self.cd, self.cl, self.dp
        )
    }
}

pub fn run(h: f64, n_theta: usize) -> DfgResult {
    let t0 = Instant::now();
    let (l, hgt, d, t) = (2.2, 0.41, 0.1, 0.01);
    let (um, nu) = (0.3, 1e-3);
    let nx = (l / h).round() as usize;
    let ny = (hgt / h).round() as usize;
    let bg = BlockMesh::new_2d(nx, ny, [0.0, 0.0], [l, hgt], t)
        .side(0, "inlet", PatchKind::Patch)
        .side(1, "outlet", PatchKind::Patch)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "walls", PatchKind::Wall)
        .build()
        .unwrap();
    // Ring out to r = D: radial cells graded from about half the tangential size at the wall
    // to the background cell size at the outer edge.
    let r_out = 0.1;
    let dr_wall = 2.0 * std::f64::consts::PI * 0.05 / n_theta as f64 * 0.5;
    let n_r = ((r_out - 0.05) / (0.5 * (dr_wall + h))).round().max(4.0) as usize;
    let grading = h / dr_wall;
    let ring = shapes::ring_2d(0.05, r_out, n_theta, n_r, grading, t).unwrap();
    let c =
        Composite::new(vec![Component::background("Channel", bg), Component::body("Cylinder", ring, &["overset"], &["wall"]).placed(Rigid::translation([0.2, 0.2, 0.0]))]).unwrap();
    let a = Arc::new(Assembly::new(&c, Settings::default()));
    for f in &a.issues {
        eprintln!("{f}");
    }
    for (k, v) in a.describe() {
        eprintln!("{k}: {v}");
    }
    let bcs = [
        ("inlet", FlowBc::inlet(move |x| [4.0 * um * x[1] * (hgt - x[1]) / (hgt * hgt), 0.0, 0.0])),
        ("outlet", FlowBc::Outlet(0.0)),
        ("walls", FlowBc::Wall([0.0; 3])),
        ("wall", FlowBc::Wall([0.0; 3])),
        ("overset", FlowBc::Overset),
    ];
    let mut s = Simple::new(FvMesh::new(c.mesh.clone()), &bcs, FlowSettings { nu, alpha_u: 0.9, ..Default::default() }).unwrap();
    s.set_velocity(|x| [4.0 * um * x[1] * (hgt - x[1]) / (hgt * hgt), 0.0, 0.0]);
    s.set_constraint(a.clone());
    let (it, res) = s.solve(1e-7, 20000, |i, r| {
        if i % 200 == 0 {
            eprintln!("{i}: {r:?}");
        }
    });
    eprintln!("{it}: {res:?}");
    let f = s.force(&["wall"]);
    let ubar = 2.0 * um / 3.0;
    let cd = 2.0 * f[0] / (ubar * ubar * d * t);
    let cl = 2.0 * f[1] / (ubar * ubar * d * t);
    // Pressure difference between the front and back of the cylinder, interpolated from the
    // containing cells (kinematic pressure; ρ = 1 in the benchmark).
    let p_at = |x: [f64; 3]| {
        let cell = a.locate(&c, x).expect("point outside");
        s.p.cells[cell]
    };
    let dp = p_at([0.15, 0.2, 0.005]) - p_at([0.25, 0.2, 0.005]);
    DfgResult { cd, cl, dp, cells: c.mesh.n_cells(), iterations: it, seconds: t0.elapsed().as_secs_f64() }
}
