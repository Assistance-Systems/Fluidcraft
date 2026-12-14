// SPDX-License-Identifier: AGPL-3.0-or-later
//! VAL-07 part 2: a cylinder oscillating in line, x = A (1 − cos(2π t / T)), in fluid at rest
//! (it starts from rest; KC = 2π A / D = π, Re = A ω D / ν = 31),
//! computed twice: on an overset body mesh moving over a fixed background, and on one
//! body-fitted mesh that moves as a whole with the cylinder (whole-domain motion, the M2
//! production path). The in-line force histories must agree (peak within 3 %).
//!
//! `cargo run --release -p fluidcraft-overset --example oscillating_cylinder -- [n_theta] [steps per period] [periods]`

use fluidcraft_case::{MeshUpdate, Transform};
use fluidcraft_fv::ops::TimeScheme;
use fluidcraft_fv::simple::{FlowBc, Settings as FlowSettings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_overset::{shapes, Component, Composite, MovingOverset, Rigid, Settings};
use std::f64::consts::PI;
use std::time::Instant;

pub const D: f64 = 0.1;
pub const A: f64 = 0.05;
pub const PERIOD: f64 = 1.0;
pub const NU: f64 = 1e-3;
pub const T: f64 = 0.01;
/// Outer radius of the body-fitted domain and half width of the background box.
const R_FAR: f64 = 1.0;
/// Outer radius of the overset body mesh.
const R_BODY: f64 = 0.15;

pub fn x_body(t: f64) -> f64 {
    A * (1.0 - (2.0 * PI * t / PERIOD).cos())
}

/// Radial layers of a ring from r_in to r_out whose cells start at `dr0` and grow by `q`.
fn layers(r_in: f64, r_out: f64, dr0: f64, q: f64) -> (usize, f64) {
    let (mut r, mut dr, mut n) = (r_in, dr0, 0);
    while r < r_out {
        r += dr;
        dr *= q;
        n += 1;
    }
    let last = dr / q;
    (n, last / dr0)
}

pub struct History {
    pub t: Vec<f64>,
    pub fx: Vec<f64>,
    pub cells: usize,
    pub seconds: f64,
}

fn settings() -> FlowSettings {
    FlowSettings { nu: NU, alpha_u: 0.9, ..Default::default() }
}

/// The overset meshes: body ring to R_BODY (patches "overset", "wall") on a uniform
/// background box (patch "far").
pub fn overset_meshes(n_theta: usize) -> Composite {
    let dr0 = 2.0 * PI * D / 2.0 / n_theta as f64 * 0.5;
    let (n_r, grading) = layers(D / 2.0, R_BODY, dr0, 1.12);
    let h = dr0 * grading; // background cells match the ring's outer cells
    let n = (2.0 * R_FAR / h).round() as usize;
    let bg = BlockMesh::new_2d(n, n, [-R_FAR, -R_FAR], [R_FAR, R_FAR], T)
        .side(0, "far", PatchKind::Patch)
        .side(1, "far", PatchKind::Patch)
        .side(2, "far", PatchKind::Patch)
        .side(3, "far", PatchKind::Patch)
        .build()
        .unwrap();
    let ring = shapes::ring_2d(D / 2.0, R_BODY, n_theta, n_r, grading, T).unwrap();
    Composite::new(vec![Component::background("Fluid", bg), Component::body("Cylinder", ring, &["overset"], &["wall"])]).unwrap()
}

/// The overset run: body ring to R_BODY on a uniform background box.
pub fn overset(n_theta: usize, steps: usize, periods: f64) -> History {
    let t0 = Instant::now();
    let c = overset_meshes(n_theta);
    let mut ov = MovingOverset::new(c, Settings::default());
    let bcs = [("far", FlowBc::inlet(|_| [0.0; 3])), ("wall", FlowBc::MovingWall), ("overset", FlowBc::Overset)];
    let mut s = Simple::new(FvMesh::new(ov.composite.mesh.clone()), &bcs, settings()).unwrap();
    ov.attach(&mut s);
    let cells = s.m.n_cells();
    let fx = run(&mut s, steps, periods, |s, t| {
        ov.place(s, 1, Rigid::translation([x_body(t), 0.0, 0.0]));
    });
    History { t: fx.0, fx: fx.1, cells, seconds: t0.elapsed().as_secs_f64() }
}

/// The whole-domain run: one ring from the wall to R_FAR, moved rigidly with the cylinder.
pub fn whole_domain(n_theta: usize, steps: usize, periods: f64) -> History {
    let t0 = Instant::now();
    let dr0 = 2.0 * PI * D / 2.0 / n_theta as f64 * 0.5;
    let (n_r, grading) = layers(D / 2.0, R_FAR, dr0, 1.12);
    let ring = shapes::ring_2d(D / 2.0, R_FAR, n_theta, n_r, grading, T).unwrap();
    let bcs = [("overset", FlowBc::inlet(|_| [0.0; 3])), ("wall", FlowBc::MovingWall)];
    let mut s = Simple::new(FvMesh::new(ring), &bcs, settings()).unwrap();
    let cells = s.m.n_cells();
    let fx = run(&mut s, steps, periods, |s, t| {
        s.apply(&MeshUpdate::Rigid { zone: 0, transform: Transform { rotation: [1.0, 0.0, 0.0, 0.0], translation: [x_body(t), 0.0, 0.0] } });
    });
    History { t: fx.0, fx: fx.1, cells, seconds: t0.elapsed().as_secs_f64() }
}

fn run(s: &mut Simple, steps: usize, periods: f64, mut place: impl FnMut(&mut Simple, f64)) -> (Vec<f64>, Vec<f64>) {
    let dt = PERIOD / steps as f64;
    s.start_transient(dt, TimeScheme::Bdf2);
    let (mut ts, mut fs) = (Vec::new(), Vec::new());
    let n = (periods * steps as f64).round() as usize;
    for k in 1..=n {
        let t = k as f64 * dt;
        s.begin_step();
        place(s, t);
        for _ in 0..30 {
            let r = s.iterate();
            if r.u.iter().take(2).all(|&x| x < 1e-6) && r.p < 1e-6 {
                break;
            }
        }
        s.end_step();
        ts.push(t);
        fs.push(s.force(&["wall"])[0] / T);
    }
    (ts, fs)
}

/// Peak |F_x| over the last period, and the RMS difference of the two histories relative to it.
pub fn compare(a: &History, b: &History, steps: usize) -> (f64, f64, f64) {
    let last = |h: &History| h.fx[h.fx.len().saturating_sub(steps)..].iter().fold(0.0f64, |m, f| m.max(f.abs()));
    let (pa, pb) = (last(a), last(b));
    let n = a.fx.len().min(b.fx.len());
    let rms = (a.fx[..n].iter().zip(&b.fx[..n]).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / n as f64).sqrt();
    (pa, pb, rms / pb.max(1e-300))
}

#[allow(dead_code)]
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n_theta = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(64);
    let steps = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(40);
    let periods = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(2.0);
    let w = whole_domain(n_theta, steps, periods);
    eprintln!("whole domain: {} cells, {:.0} s", w.cells, w.seconds);
    let o = overset(n_theta, steps, periods);
    eprintln!("overset: {} cells, {:.0} s", o.cells, o.seconds);
    println!("t,fx_whole_domain,fx_overset");
    for i in 0..o.t.len().min(w.t.len()) {
        println!("{:.4},{:.6e},{:.6e}", o.t[i], w.fx[i], o.fx[i]);
    }
    let (po, pw, rms) = compare(&o, &w, steps);
    eprintln!(
        "peak |F_x| (per unit length, kinematic): overset {po:.5e}, whole domain {pw:.5e}, difference {:+.2} %; RMS difference {:.2} % of the peak",
        100.0 * (po / pw - 1.0),
        100.0 * rms
    );
}
