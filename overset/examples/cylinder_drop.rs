// SPDX-License-Identifier: AGPL-3.0-or-later
//! Overset against whole-domain motion on a free fall into water (validation case
//! `overset-vs-wdm-drop`): a 2D cylinder (D = 0.1 m, half the density of water) starts at 1 m/s
//! a fifth of its radius above calm water and falls into it under gravity, its motion computed
//! from the fluid force (6-DOF, heave only, through `step_coupled`). Computed twice:
//!
//! * **overset** (MOT-06): a body mesh around the cylinder moves over a fixed background box;
//! * **whole domain** (MOT-04): one body-fitted ring mesh out to the far field moves with it.
//!
//! Both rings start at the same wall cell and grow by 10 % per layer, so the cells near the
//! body are nearly the same. The force and motion histories must agree.
//!
//! `cargo run --release -p fluidcraft-overset --example cylinder_drop -- [n_theta] [t_end]`

use fluidcraft_case::motion::MotionModel;
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_case::RigidBodyState;
use fluidcraft_fv::vof::inter::Settings as VofSettings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_motion::{v3, CouplingSettings, Dofs, Kinematics, Mat3, SixDof};
use fluidcraft_overset::{shapes, Component, Composite, FreeSurfaceBand, MovingOverset, Settings};
use std::f64::consts::PI;
use std::time::Instant;

pub const R: f64 = 0.05;
/// Outer radius of the overset body mesh.
pub const R_BODY: f64 = 0.2;
/// Half width of the background box and outer radius of the whole-domain ring.
pub const R_FAR: f64 = 0.6;
pub const T: f64 = 0.01;
/// Calm water level: the cylinder (centre at the origin) starts a fifth of its radius above it,
/// so the start (fluid at rest, body at V0) happens in air in both runs and the entry itself is
/// smooth.
pub const LEVEL: f64 = -1.2 * R;
pub const V0: f64 = 1.0;
pub const DENSITY_RATIO: f64 = 0.5;
pub const G: f64 = 9.81;
/// Forces are compared from half the time to the water contact on (t = 0.2 R / V0): the start
/// itself (fluid at rest, body at V0) gives each mesh its own short spike in air.
pub const COMPARE_FROM: f64 = 0.1 * R / V0;

pub struct History {
    pub t: Vec<f64>,
    /// Centre height, m.
    pub y: Vec<f64>,
    /// Vertical speed (up positive), m/s.
    pub v: Vec<f64>,
    /// Vertical fluid force per metre of cylinder, N/m.
    pub fy: Vec<f64>,
    pub cells: usize,
    pub seconds: f64,
    pub mass_error: f64,
    /// Water the overset hand-over correction put back, relative to the water volume.
    pub correction: f64,
}

/// Radial cell size at the wall and the ring's layers out to `r_out`, growing by `q`.
fn layers(r_out: f64, dr0: f64, q: f64) -> (usize, f64) {
    let (mut r, mut dr, mut n) = (R, dr0, 0);
    while r < r_out {
        r += dr;
        dr *= q;
        n += 1;
    }
    (n, dr / q / dr0)
}

fn dr0(n_theta: usize) -> f64 {
    2.0 * PI * R / n_theta as f64 * 0.5
}

fn vof_settings() -> VofSettings {
    VofSettings { gravity: [0.0, -G, 0.0], non_orth_correctors: 1, ..Default::default() }
}

fn far() -> FreeSurfaceBc {
    FreeSurfaceBc::HydrostaticOutlet { pressure: 0.0, level: LEVEL }
}

fn mass() -> f64 {
    DENSITY_RATIO * 998.2 * PI * R * R * T
}

fn drop(run: &mut FreeSurfaceRun, t_end: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let m = mass();
    let start = Kinematics { vel: v3(0.0, -V0, 0.0), ..RigidBodyState::default().into() };
    let mut body =
        SixDof::new(m, Mat3::diag(v3(m, m, m)), start).with_gravity(v3(0.0, -G, 0.0)).with_dofs(Dofs { sway: true, ..Dofs::NONE }).with_coupling(CouplingSettings::default());
    let (mut ts, mut ys, mut vs, mut fs) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut dt: f64 = 1e-5;
    while run.solver.time < t_end - 1e-12 {
        dt = run.solver.stable_dt(0.4, 0.25, (dt * 1.2).min(t_end - run.solver.time).max(1e-9));
        // as in a user's run (with 1e-7 the force zigzags by a few per cent from step to step)
        step_coupled(run, &mut [&mut body as &mut dyn MotionModel], dt, 20, 1e-9).unwrap();
        let k = body.committed();
        ts.push(run.solver.time);
        ys.push(k.pos.y);
        vs.push(k.vel.y);
        fs.push(run.body_loads()[0].force[1] / T);
    }
    (ts, ys, vs, fs)
}

fn control() -> TimeStepControl {
    TimeStepControl { max_courant: 0.4, max_interface_courant: 0.25, max_dt: 1.0, max_growth: 1.2, max_alpha_substeps: 1 }
}

/// The overset run: body ring to R_BODY over a uniform background box whose cells match the
/// ring's outer cells.
pub fn overset(n_theta: usize, t_end: f64) -> History {
    let t0 = Instant::now();
    let (n_r, grading) = layers(R_BODY, dr0(n_theta), 1.1);
    let h = dr0(n_theta) * grading;
    let n = (2.0 * R_FAR / h).round() as usize;
    let mut bg = BlockMesh::new_2d(n, n, [-R_FAR, -R_FAR], [R_FAR, R_FAR], T);
    for s in 0..4 {
        bg = bg.side(s, "far", PatchKind::Patch);
    }
    let ring = shapes::ring_2d(R, R_BODY, n_theta, n_r, grading, T).unwrap();
    let c = Composite::new(vec![Component::background("Tank", bg.build().unwrap()), Component::body("Cylinder", ring, &["overset"], &["wall"])]).unwrap();
    let settings = Settings { free_surface: Some(FreeSurfaceBand::new([0.0, 1.0, 0.0], LEVEL, 2.0 * R)), ..Default::default() };
    let ov = MovingOverset::new(c, settings);
    for f in &ov.assembly.issues {
        eprintln!("preflight: {} {}", f.message, f.fix);
    }
    let bcs = [("far", far()), ("overset", FreeSurfaceBc::Overset), ("wall", FreeSurfaceBc::Wall([0.0; 3]))];
    let mut s = TwoPhase::new(FvMesh::new(ov.composite.mesh.clone()), &bcs, vof_settings()).unwrap();
    s.set_constraint(ov.assembly.clone());
    s.set_calm_water(LEVEL);
    let cells = s.m.n_cells();
    let mut run = FreeSurfaceRun::new(s, control()).with_overset_motion(Box::new(ov), RigidBodyState::default(), vec!["wall".into()]);
    let (t, y, v, fy) = drop(&mut run, t_end);
    let correction = run.solver.overset_volume_correction / run.solver.water_volume();
    History { t, y, v, fy, cells, seconds: t0.elapsed().as_secs_f64(), mass_error: run.solver.mass_error(), correction }
}

/// The whole-domain run: one ring from the wall to R_FAR, moved rigidly with the cylinder, with
/// the same wall cell and growth as the overset body mesh.
pub fn whole_domain(n_theta: usize, t_end: f64) -> History {
    let t0 = Instant::now();
    let (n_r, grading) = layers(R_FAR, dr0(n_theta), 1.1);
    let ring = shapes::ring_2d(R, R_FAR, n_theta, n_r, grading, T).unwrap();
    let bcs = [("overset", far()), ("wall", FreeSurfaceBc::Wall([0.0; 3]))];
    let mut s = TwoPhase::new(FvMesh::new(ring), &bcs, vof_settings()).unwrap();
    s.set_calm_water(LEVEL);
    let cells = s.m.n_cells();
    let mut run = FreeSurfaceRun::new(s, control()).with_whole_domain_motion(RigidBodyState::default(), vec!["wall".into()]);
    let (t, y, v, fy) = drop(&mut run, t_end);
    History { t, y, v, fy, cells, seconds: t0.elapsed().as_secs_f64(), mass_error: run.solver.mass_error(), correction: 0.0 }
}

/// History `b` at the times of `a` (linear interpolation).
fn at(b: &[f64], tb: &[f64], t: f64) -> f64 {
    let k = tb.partition_point(|&x| x < t).clamp(1, tb.len() - 1);
    let w = ((t - tb[k - 1]) / (tb[k] - tb[k - 1])).clamp(0.0, 1.0);
    b[k - 1] + w * (b[k] - b[k - 1])
}

/// Differences of `a` from `b` from [`COMPARE_FROM`] on: peak force (relative), RMS force
/// difference relative to the peak, largest speed difference relative to V0, largest position
/// difference relative to the distance `b` fell.
pub fn compare(a: &History, b: &History) -> (f64, f64, f64, f64) {
    let from = |h: &History| h.t.partition_point(|&t| t < COMPARE_FROM);
    let peak = |h: &History| h.fy[from(h)..].iter().fold(0.0f64, |m, f| m.max(f.abs()));
    let (pa, pb) = (peak(a), peak(b));
    let k = from(a);
    let n = (a.t.len() - k) as f64;
    let rms = (a.t[k..].iter().zip(&a.fy[k..]).map(|(&t, f)| (f - at(&b.fy, &b.t, t)).powi(2)).sum::<f64>() / n).sqrt() / pb;
    let dv = a.t.iter().zip(&a.v).map(|(&t, v)| (v - at(&b.v, &b.t, t)).abs()).fold(0.0, f64::max) / V0;
    let fell = -b.y.last().unwrap();
    let dy = a.t.iter().zip(&a.y).map(|(&t, y)| (y - at(&b.y, &b.t, t)).abs()).fold(0.0, f64::max) / fell;
    (pa / pb - 1.0, rms, dv, dy)
}

#[allow(dead_code)]
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n_theta = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(64);
    let t_end = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(0.1);
    let w = whole_domain(n_theta, t_end);
    eprintln!("whole domain: {} cells, {:.0} s, mass error {:.1e}", w.cells, w.seconds, w.mass_error);
    let o = overset(n_theta, t_end);
    eprintln!("overset: {} cells, {:.0} s, mass error {:.1e}, hand-over correction {:.1e}", o.cells, o.seconds, o.mass_error, o.correction);
    println!("t,y_whole_domain,v_whole_domain,fy_whole_domain,y_overset,v_overset,fy_overset");
    for (i, &t) in o.t.iter().enumerate() {
        println!("{t:.5},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}", at(&w.y, &w.t, t), at(&w.v, &w.t, t), at(&w.fy, &w.t, t), o.y[i], o.v[i], o.fy[i]);
    }
    let (dp, rms, dv, dy) = compare(&o, &w);
    eprintln!(
        "peak force {:+.2} %, RMS force difference {:.2} % of the peak, speed within {:.2} % of V0, position within {:.2} % of the fall",
        100.0 * dp,
        100.0 * rms,
        100.0 * dv,
        100.0 * dy
    );
}
