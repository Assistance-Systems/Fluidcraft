// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mooring lines on a body that moves with a free-surface flow, through the solver contract
//! (`step_coupled` with the implicit fluid–body coupling and its Aitken relaxation): the lines'
//! loads at the trial motion are added to the fluid's at every coupling iteration
//! ([`Moored`]). The body is a tank of sloshing water on rails, the whole mesh moving with it,
//! as in the restart tests.
//!
//! * a rope that pulls nothing (slack) leaves the run bit for bit as it is without one: every
//!   field, flux and mesh point, and the body's motion;
//! * a rope that pulls with a steady force moves the body as the same force added to its weight
//!   does, through the water's response: the line's force enters every coupling iteration once,
//!   with its sign, and nothing else changes;
//! * a spring holds the tank about its rest position, and its tension is the spring's at the
//!   tank's position.
//!
//! `cargo test -p fluidcraft-fv --profile fast --test mooring` (3 s; 15 s in the debug profile)

use fluidcraft_case::motion::{MotionModel, RigidBodyState};
use fluidcraft_case::solver::{step_coupled, Solver};
use fluidcraft_fv::vof::inter::Settings;
use fluidcraft_fv::vof::{FreeSurfaceBc, FreeSurfaceRun, TimeStepControl, TwoPhase};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;
use fluidcraft_motion::mooring::{Line, LineKind, Moored, MooringSystem};
use fluidcraft_motion::{v3, CouplingSettings, Dofs, Kinematics, Mat3, SixDof, Vec3};

/// The tank's own mass, kg.
const MASS: f64 = 5.0;
/// Steps of each run.
const STEPS: usize = 15;

/// A 0.4 m × 0.2 m tank, open at the top, with a block of water in its left corner that falls.
fn tank() -> TwoPhase {
    let mesh = BlockMesh::new_2d(24, 12, [0.0, 0.0], [0.4, 0.2], 0.4 / 24.0)
        .side(0, "walls", PatchKind::Wall)
        .side(1, "walls", PatchKind::Wall)
        .side(2, "walls", PatchKind::Wall)
        .side(3, "atmosphere", PatchKind::Patch)
        .build()
        .unwrap();
    let bcs = [("walls", FreeSurfaceBc::Wall([0.0; 3])), ("atmosphere", FreeSurfaceBc::Atmosphere(0.0))];
    let mut s = TwoPhase::new(FvMesh::new(mesh), &bcs, Settings::default()).unwrap();
    s.set_water(|x| x[0] < 0.12 && x[1] < 0.14);
    s
}

/// The tank free to surge, moving at 2 cm/s, with `gravity` on its own mass only (the water's
/// is the flow's).
fn moving(gravity: Vec3) -> (FreeSurfaceRun, SixDof) {
    let run = FreeSurfaceRun::new(tank(), TimeStepControl::default()).with_whole_domain_motion(RigidBodyState::default(), vec!["walls".into()]);
    let start = Kinematics { vel: v3(0.02, 0.0, 0.0), ..RigidBodyState::default().into() };
    let body =
        SixDof::new(MASS, Mat3::diag(v3(MASS, MASS, MASS)), start).with_gravity(gravity).with_dofs(Dofs { surge: true, ..Dofs::NONE }).with_coupling(CouplingSettings::default());
    (run, body)
}

/// A spring from an anchor `reach` m out along x, level with the tank's reference point (its
/// CG, at the origin of its coordinates), to that point: rest length `rest`, stiffness `k`.
fn spring(reach: f64, rest: f64, k: f64, tension_only: bool) -> MooringSystem {
    let line =
        Line { name: "Rope".into(), anchor: v3(reach, 0.0, 0.0), fairlead: Vec3::ZERO, kind: LineKind::Spring { stiffness: k, rest, damping: 0.0, tension_only }, mbl: None };
    MooringSystem::new(vec![line], Vec3::ZERO, v3(0.0, 1.0, 0.0))
}

fn step(run: &mut FreeSurfaceRun, body: &mut dyn MotionModel) {
    let dt = run.max_dt().unwrap();
    step_coupled(run, &mut [body], dt, 6, 1e-9).unwrap();
}

/// Everything a run is: time, fields, fluxes, mesh points and the body's motion.
fn state(run: &FreeSurfaceRun, body: &SixDof) -> Vec<f64> {
    let s = &run.solver;
    let mut v = vec![s.time, run.dt.value, s.mass_error()];
    v.extend(&s.alpha.cells);
    v.extend(&s.p_rgh.cells);
    for u in &s.u {
        v.extend(&u.cells);
    }
    v.extend(&s.flux);
    v.extend(s.m.mesh.points().iter().flatten());
    let k = body.committed();
    v.extend([k.pos.x, k.vel.x, k.acc.x]);
    v
}

fn first_difference(a: &[f64], b: &[f64]) -> Option<(usize, f64, f64)> {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).enumerate().find(|(_, (x, y))| x.to_bits() != y.to_bits()).map(|(i, (x, y))| (i, *x, *y))
}

#[test]
fn a_rope_that_pulls_nothing_leaves_the_run_bit_for_bit() {
    let (mut a, mut body_a) = moving(Vec3::ZERO);
    let (mut b, mut body_b) = moving(Vec3::ZERO);
    // 20 m of rope to an anchor 10 m away: slack throughout
    let mut lines = spring(10.0, 20.0, 1.0e3, true);
    lines.start(&mut body_b);
    for _ in 0..STEPS {
        step(&mut a, &mut body_a);
        step(&mut b, &mut Moored { body: &mut body_b, mooring: &mut lines });
    }
    let (sa, sb) = (state(&a, &body_a), state(&b, &body_b));
    assert!(first_difference(&sa, &sb).is_none(), "first difference (index, without, with the rope) {:?}", first_difference(&sa, &sb));
    assert!(lines.states()[0].slack && lines.states()[0].tension == 0.0, "{:?}", lines.states());
    assert!(body_a.committed().pos.x.abs() > 1e-5, "the tank moved");
}

#[test]
fn a_steady_pull_moves_the_body_as_the_same_force_on_its_mass_does() {
    // a rope of no rest length to an anchor 10 km away, so soft that it pulls with 2 N however
    // the tank moves (to 1e-7 N): as a body gravity of 2 N / 5 kg along x
    let (f0, reach) = (2.0, 1.0e4);
    let (mut free, mut body_free) = moving(Vec3::ZERO);
    let (mut roped, mut body_roped) = moving(Vec3::ZERO);
    let (mut pushed, mut body_pushed) = moving(v3(f0 / MASS, 0.0, 0.0));
    let mut lines = spring(reach, 0.0, f0 / reach, true);
    lines.start(&mut body_roped);
    for _ in 0..STEPS {
        step(&mut free, &mut body_free);
        step(&mut roped, &mut Moored { body: &mut body_roped, mooring: &mut lines });
        step(&mut pushed, &mut body_pushed);
    }
    let x = [&body_free, &body_roped, &body_pushed].map(|b| b.committed().pos.x);
    let pulled = x[1] - x[0];
    println!(
        "after {:.4} s: free {:.6e} m, roped {:.6e} m, pushed {:.6e} m: the rope moved the tank {pulled:.3e} m, {:.1e} of that from the push",
        roped.solver.time,
        x[0],
        x[1],
        x[2],
        (x[1] - x[2]) / pulled
    );
    assert!(pulled > 1e-5, "the rope pulled the tank towards its anchor: {x:?}");
    assert!((x[1] - x[2]).abs() <= 1e-6 * pulled, "{x:?}");
    // the record: the rope's tension is the spring's at the committed position
    let s = lines.states()[0];
    assert_eq!(s.fairlead.x, x[1]);
    assert!((s.tension - f0 / reach * (reach - x[1])).abs() < 1e-12, "{s:?}");
}

#[test]
fn a_spring_holds_the_tank_about_its_rest_position() {
    // the tank let go 1 cm from where its spring (pushing and pulling, 50 N/m) is at rest: it
    // swings back through it, and the free tank drifts on
    let (mut free, mut body_free) = moving(Vec3::ZERO);
    let (mut held, mut body_held) = moving(Vec3::ZERO);
    let mut lines = spring(1.0, 1.01, 50.0, false);
    lines.start(&mut body_held);
    let a0 = body_held.committed().acc.x;
    // a 1 cm compression pushes with 0.5 N on the 5 kg tank at the start: 0.1 m/s²
    assert!((a0 + 0.1).abs() < 1e-12, "{a0}");
    let mut lowest_speed = f64::INFINITY;
    for _ in 0..4 * STEPS {
        step(&mut free, &mut body_free);
        step(&mut held, &mut Moored { body: &mut body_held, mooring: &mut lines });
        lowest_speed = lowest_speed.min(body_held.committed().vel.x);
        let k = body_held.committed();
        let s = lines.states()[0];
        assert!((s.tension - 50.0 * ((1.0 - k.pos.x) - 1.01)).abs() < 1e-12, "{s:?}");
        assert!(s.force.x < 0.0, "pushes the tank back towards x < 0 while compressed: {s:?}");
    }
    assert!(lowest_speed < body_free.committed().vel.x, "the spring slowed the tank down: {lowest_speed} vs {}", body_free.committed().vel.x);
}
