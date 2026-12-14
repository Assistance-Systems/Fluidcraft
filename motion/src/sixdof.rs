// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-MOT-02: the 6-DOF integrator and the [`MotionModel`] contract.
//!
//! Translation uses the trapezoidal Newmark scheme (β = 1/4, γ = 1/2): second order, no
//! numerical damping, and exact for constant acceleration (free fall in vacuum is reproduced to
//! round-off). Rotation uses the same trapezoidal rule on the angular velocity with Euler's
//! equations in the world frame, I_w α = M − ω × (I_w ω), and the orientation is advanced with
//! the quaternion exponential of the mid-step rotation, so it stays a unit quaternion.
//!
//! The coupling with a flow solver follows `predict → correct(loads) … → commit` (or
//! `rollback` when the time step is rejected). `correct` can be called as many times as the
//! outer iterations need; each call recomputes the step from the committed state, so the result
//! only depends on the last loads given (sources: Newmark 1959; Hughes, *The Finite Element
//! Method*, 2000, ch. 9; Goldstein, *Classical Mechanics*, ch. 5).

use crate::body::{BodySpec, Dofs, HullSurface};
use crate::contract::{BodyLoads, CheckpointError, Checkpointable, MotionModel, Reader, RigidBodyState, Writer};
use crate::coupling::{AitkenCoupler, CouplingMode, CouplingSettings};
use crate::math::{Mat3, Quat, Vec3};
use crate::state::{loads_array, loads_from_array, Kinematics, NO_LOADS};
use serde::{Deserialize, Serialize};

/// Free 6-DOF body (fluid loads + gravity), with optional locked motions and, for implicit
/// coupling, Aitken relaxation of the loads inside [`MotionModel::correct`].
#[derive(Clone, Debug)]
pub struct SixDof {
    pub mass: f64,
    /// Inertia about the CG in body axes [kg·m²].
    pub inertia_body: Mat3,
    pub dofs: Dofs,
    /// Gravity [m/s²], world frame; default (0, 0, −9.80665).
    pub gravity: Vec3,
    pub release_time: f64,
    /// Relaxes the loads between outer iterations (None: loads are used as given).
    pub coupler: Option<AitkenCoupler>,
    time: f64,
    committed: Kinematics,
    loads_n: BodyLoads,
    trial: Kinematics,
    trial_loads: BodyLoads,
    dt: f64,
    in_step: bool,
}

pub const STANDARD_GRAVITY: f64 = 9.80665;

impl SixDof {
    pub fn new(mass: f64, inertia_body: Mat3, initial: Kinematics) -> SixDof {
        let mut s = SixDof {
            mass,
            inertia_body,
            dofs: Dofs::ALL,
            gravity: Vec3 { x: 0.0, y: 0.0, z: -STANDARD_GRAVITY },
            release_time: 0.0,
            coupler: None,
            time: 0.0,
            committed: initial,
            loads_n: NO_LOADS,
            trial: initial,
            trial_loads: NO_LOADS,
            dt: 0.0,
            in_step: false,
        };
        s.set_initial_loads(NO_LOADS);
        s
    }

    /// From a body object; fails when the inertia cannot be resolved.
    pub fn from_spec(spec: &BodySpec, hull: Option<&HullSurface>) -> Result<SixDof, String> {
        let i = spec.resolved_inertia(hull)?.value;
        let mut s = SixDof::new(spec.mass, i, spec.initial_state());
        s.release_time = spec.release_time;
        Ok(s.with_dofs(spec.dofs))
    }

    pub fn with_dofs(mut self, dofs: Dofs) -> SixDof {
        self.dofs = dofs;
        let (tm, rm) = (dofs.translation_mask(), dofs.rotation_mask());
        self.committed.vel = self.committed.vel.mul_elem(tm);
        self.committed.omega = self.committed.omega.mul_elem(rm);
        self.set_initial_loads(self.loads_n);
        self
    }

    pub fn with_gravity(mut self, g: Vec3) -> SixDof {
        self.gravity = g;
        self.set_initial_loads(self.loads_n);
        self
    }

    /// Switch on Aitken relaxation of the loads (implicit coupling). With
    /// [`CouplingMode::Explicit`] the loads pass through unchanged.
    pub fn with_coupling(mut self, settings: CouplingSettings) -> SixDof {
        let ev = self.inertia_body.sym_eigenvalues();
        self.coupler = (settings.mode == CouplingMode::Implicit).then(|| AitkenCoupler::new(settings, self.mass, (ev[0] + ev[1] + ev[2]) / 3.0));
        self
    }

    /// Loads at the initial time (e.g. from an initial flow solution), so the first predictor
    /// and the trapezoidal rule start from consistent accelerations.
    pub fn set_initial_loads(&mut self, loads: BodyLoads) {
        let s = self.committed;
        let (a, al) = if self.held(self.time) { (Vec3::ZERO, Vec3::ZERO) } else { self.accelerations(&loads, s.quat, s.omega) };
        self.loads_n = loads;
        self.committed.acc = a;
        self.committed.alpha = al;
        self.trial = self.committed;
    }

    fn held(&self, t: f64) -> bool {
        t < self.release_time
    }

    /// Time of the committed state [s].
    pub fn time(&self) -> f64 {
        self.time
    }
    /// Committed state.
    pub fn committed(&self) -> Kinematics {
        self.committed
    }
    /// Trial state (equal to the committed one outside a step).
    pub fn kinematics(&self) -> Kinematics {
        self.trial
    }

    /// World-frame inertia for an orientation.
    pub fn inertia_world(&self, q: Quat) -> Mat3 {
        let r = q.to_mat3();
        r.mul_mat(&self.inertia_body).mul_mat(&r.transpose())
    }

    /// Accelerations from loads, with gravity added and locked motions removed.
    fn accelerations(&self, loads: &BodyLoads, q: Quat, omega: Vec3) -> (Vec3, Vec3) {
        let a = (Vec3::from(loads.force) / self.mass + self.gravity).mul_elem(self.dofs.translation_mask());
        let iw = self.inertia_world(q);
        let rhs = Vec3::from(loads.moment) - omega.cross(iw.mul_vec(omega));
        (a, solve_free(&iw, rhs, self.dofs.rotation_mask()))
    }

    fn step_with(&self, loads: &BodyLoads, dt: f64) -> Kinematics {
        let s0 = self.committed;
        let t1 = self.time + dt;
        if self.held(t1) {
            return Kinematics { acc: Vec3::ZERO, alpha: Vec3::ZERO, ..s0 };
        }
        // released inside this step: start from rest accelerations
        let (a0, al0) = if self.held(self.time) { (Vec3::ZERO, Vec3::ZERO) } else { (s0.acc, s0.alpha) };
        let (a1, _) = self.accelerations(loads, s0.quat, s0.omega);
        let vel = s0.vel + (a0 + a1) * (0.5 * dt);
        let pos = s0.pos + s0.vel * dt + (a0 + a1) * (0.25 * dt * dt);
        // rotation: fixed point on ω1 (implicit trapezoid); converges in a few sweeps for
        // |ω| dt ≪ 1
        let mut omega = s0.omega + al0 * dt;
        let mut alpha = al0;
        for _ in 0..20 {
            let quat = Quat::from_rotation_vector((s0.omega + omega) * (0.5 * dt)).mul(s0.quat).normalized();
            alpha = self.accelerations(loads, quat, omega).1;
            let next = s0.omega + (al0 + alpha) * (0.5 * dt);
            let change = (next - omega).norm();
            omega = next;
            if change <= 1e-14 * (1.0 + omega.norm()) {
                break;
            }
        }
        let quat = Quat::from_rotation_vector((s0.omega + omega) * (0.5 * dt)).mul(s0.quat).normalized();
        Kinematics { pos, quat, vel, omega, acc: a1, alpha }
    }

    /// Kinetic energy [J].
    pub fn kinetic_energy(&self, s: &Kinematics) -> f64 {
        0.5 * self.mass * s.vel.norm2() + 0.5 * s.omega.dot(self.inertia_world(s.quat).mul_vec(s.omega))
    }

    /// Angular momentum about the CG [kg·m²/s], world frame.
    pub fn angular_momentum(&self, s: &Kinematics) -> Vec3 {
        self.inertia_world(s.quat).mul_vec(s.omega)
    }

    /// Advance one step with loads that depend on the state, iterating `iters` times. Handy
    /// for analytic load models and tests.
    pub fn advance(&mut self, dt: f64, mut loads: impl FnMut(&Kinematics) -> BodyLoads, iters: usize) -> Kinematics {
        self.predict(dt);
        for _ in 0..iters.max(1) {
            let l = loads(&self.trial);
            self.correct(&l);
        }
        self.commit();
        self.committed
    }

    /// Outer-iteration statistics of the current step (iterations, scaled residual, converged).
    pub fn coupling_status(&self) -> Option<(usize, f64, bool)> {
        self.coupler.as_ref().map(|c| (c.iteration, c.residual, c.converged))
    }
}

/// Solve I α = rhs for the free rotation components only (locked ones are zero).
fn solve_free(i: &Mat3, rhs: Vec3, mask: Vec3) -> Vec3 {
    let free: Vec<usize> = (0..3).filter(|&k| mask[k] != 0.0).collect();
    let mut out = Vec3::ZERO;
    match free.len() {
        0 => {}
        1 => {
            let k = free[0];
            out[k] = rhs[k] / i.0[k][k];
        }
        2 => {
            let (a, b) = (free[0], free[1]);
            let (m00, m01, m10, m11) = (i.0[a][a], i.0[a][b], i.0[b][a], i.0[b][b]);
            let d = m00 * m11 - m01 * m10;
            out[a] = (m11 * rhs[a] - m01 * rhs[b]) / d;
            out[b] = (-m10 * rhs[a] + m00 * rhs[b]) / d;
        }
        _ => out = i.inverse().map(|inv| inv.mul_vec(rhs)).unwrap_or(Vec3::ZERO),
    }
    out
}

impl MotionModel for SixDof {
    fn predict(&mut self, dt: f64) -> RigidBodyState {
        self.dt = dt;
        self.in_step = true;
        self.trial_loads = self.loads_n;
        if let Some(c) = self.coupler.as_mut() {
            c.begin_step();
        }
        self.trial = self.step_with(&self.loads_n, dt);
        self.trial.into()
    }
    fn correct(&mut self, loads: &BodyLoads) -> RigidBodyState {
        assert!(self.in_step, "correct() called outside a time step; call predict(dt) first");
        let l = match self.coupler.as_mut() {
            Some(c) => c.relax(loads).0,
            None => *loads,
        };
        self.trial = self.step_with(&l, self.dt);
        self.trial_loads = l;
        self.trial.into()
    }
    fn commit(&mut self) {
        if self.in_step {
            self.committed = self.trial;
            self.loads_n = self.trial_loads;
            self.time += self.dt;
            self.in_step = false;
        }
    }
    fn rollback(&mut self) {
        self.trial = self.committed;
        self.in_step = false;
    }
    fn state(&self) -> RigidBodyState {
        self.trial.into()
    }
}

impl Checkpointable for SixDof {
    fn save(&self, w: &mut Writer) {
        w.f64("time", self.time);
        RigidBodyState::from(self.committed).save(w);
        w.f64s("loads", &loads_array(&self.loads_n));
        if let Some(c) = &self.coupler {
            w.object("coupler", c);
        }
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.time = r.f64("time")?;
        let mut s = RigidBodyState::default();
        s.load(r)?;
        self.committed = s.into();
        let mut l = [0.0; 6];
        r.f64s_into("loads", &mut l)?;
        self.loads_n = loads_from_array(l);
        if let Some(c) = self.coupler.as_mut() {
            r.scope("coupler", |r| c.load(r))?;
        }
        self.trial = self.committed;
        self.in_step = false;
        Ok(())
    }
}

/// One row of a prescribed-motion table.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MotionRow {
    pub t: f64,
    /// CG position [m].
    pub pos: Vec3,
    /// Roll, pitch, yaw [deg].
    pub orientation_deg: Vec3,
}

/// Motion that is given, not computed (e.g. the wedge at constant speed in validation L1).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Prescribed {
    /// Constant velocity and angular velocity from the initial pose.
    ConstantVelocity { velocity: Vec3, angular_velocity_deg: Vec3 },
    /// Table of poses, interpolated linearly in position and by slerp in orientation;
    /// velocities and accelerations by central differences of the interpolant.
    Table { rows: Vec<MotionRow> },
}

/// A body moving along a prescribed path. Loads are recorded but do not change the motion.
#[derive(Clone, Debug)]
pub struct PrescribedBody {
    pub motion: Prescribed,
    initial: Kinematics,
    time: f64,
    trial: Kinematics,
    dt: f64,
    pub last_loads: BodyLoads,
}

fn slerp(a: Quat, b: Quat, s: f64) -> Quat {
    let mut d = a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z;
    let b = if d < 0.0 {
        d = -d;
        Quat { w: -b.w, x: -b.x, y: -b.y, z: -b.z }
    } else {
        b
    };
    if d > 0.9995 {
        return Quat { w: a.w + s * (b.w - a.w), x: a.x + s * (b.x - a.x), y: a.y + s * (b.y - a.y), z: a.z + s * (b.z - a.z) }.normalized();
    }
    let th = d.acos();
    let (wa, wb) = (((1.0 - s) * th).sin() / th.sin(), (s * th).sin() / th.sin());
    Quat { w: wa * a.w + wb * b.w, x: wa * a.x + wb * b.x, y: wa * a.y + wb * b.y, z: wa * a.z + wb * b.z }
}

impl PrescribedBody {
    /// `initial` is the pose at t = 0 (used by [`Prescribed::ConstantVelocity`]).
    pub fn new(motion: Prescribed, initial: Kinematics) -> PrescribedBody {
        let mut p = PrescribedBody { motion, initial, time: 0.0, trial: initial, dt: 0.0, last_loads: NO_LOADS };
        p.trial = p.at(0.0);
        p
    }

    pub fn time(&self) -> f64 {
        self.time
    }

    fn pose(&self, t: f64) -> (Vec3, Quat) {
        let d = std::f64::consts::PI / 180.0;
        match &self.motion {
            Prescribed::ConstantVelocity { velocity, angular_velocity_deg } => {
                (self.initial.pos + *velocity * t, Quat::from_rotation_vector(*angular_velocity_deg * (d * t)).mul(self.initial.quat).normalized())
            }
            Prescribed::Table { rows } => {
                let q = |r: &MotionRow| Quat::from_euler(r.orientation_deg.x * d, r.orientation_deg.y * d, r.orientation_deg.z * d);
                match rows.len() {
                    0 => (self.initial.pos, self.initial.quat),
                    1 => (rows[0].pos, q(&rows[0])),
                    _ => {
                        let i = rows.partition_point(|r| r.t <= t).clamp(1, rows.len() - 1);
                        let (a, b) = (&rows[i - 1], &rows[i]);
                        let s = ((t - a.t) / (b.t - a.t)).clamp(0.0, 1.0);
                        (a.pos + (b.pos - a.pos) * s, slerp(q(a), q(b), s))
                    }
                }
            }
        }
    }

    /// Full state at time t (velocities by central differences, exact for constant velocity).
    pub fn at(&self, t: f64) -> Kinematics {
        let h = 1e-5;
        let (p0, q0) = self.pose(t - h);
        let (p1, q1) = self.pose(t);
        let (p2, q2) = self.pose(t + h);
        let rv = |qa: Quat, qb: Quat| {
            let dq = qb.mul(qa.conj());
            let dq = if dq.w < 0.0 { Quat { w: -dq.w, x: -dq.x, y: -dq.y, z: -dq.z } } else { dq };
            let s = Vec3 { x: dq.x, y: dq.y, z: dq.z };
            if s.norm() < 1e-300 {
                Vec3::ZERO
            } else {
                s.normalized() * dq.angle()
            }
        };
        let (w01, w12) = (rv(q0, q1) / h, rv(q1, q2) / h);
        Kinematics { pos: p1, quat: q1, vel: (p2 - p0) / (2.0 * h), omega: (w01 + w12) * 0.5, acc: (p2 - p1 * 2.0 + p0) / (h * h), alpha: (w12 - w01) / h }
    }
}

impl MotionModel for PrescribedBody {
    fn predict(&mut self, dt: f64) -> RigidBodyState {
        self.dt = dt;
        self.trial = self.at(self.time + dt);
        self.trial.into()
    }
    fn correct(&mut self, loads: &BodyLoads) -> RigidBodyState {
        self.last_loads = *loads;
        self.trial.into()
    }
    fn commit(&mut self) {
        self.time += self.dt;
        self.dt = 0.0;
    }
    fn rollback(&mut self) {
        self.dt = 0.0;
        self.trial = self.at(self.time);
    }
    fn state(&self) -> RigidBodyState {
        self.trial.into()
    }
}

impl Checkpointable for PrescribedBody {
    fn save(&self, w: &mut Writer) {
        w.f64("time", self.time);
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.time = r.f64("time")?;
        self.dt = 0.0;
        self.trial = self.at(self.time);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;
    use crate::state::loads;

    fn body() -> SixDof {
        SixDof::new(2.0, Mat3::diag(v3(1.0, 2.0, 3.0)), Kinematics { pos: v3(0.0, 0.0, 10.0), vel: v3(1.0, 0.0, 0.5), ..Default::default() })
    }

    #[test]
    fn free_fall_in_vacuum_is_exact() {
        let mut b = body();
        let dt = 0.013;
        for _ in 0..200 {
            b.advance(dt, |_| NO_LOADS, 1);
        }
        let s = b.committed();
        let t = b.time();
        let g = STANDARD_GRAVITY;
        assert!((s.pos.z - (10.0 + 0.5 * t - 0.5 * g * t * t)).abs() < 1e-10, "{}", s.pos.z);
        assert!((s.pos.x - t).abs() < 1e-11);
        assert!((s.vel.z - (0.5 - g * t)).abs() < 1e-11);
        assert!((s.acc.z + g).abs() < 1e-14);
    }

    #[test]
    fn rollback_and_repeated_correct() {
        let mut b = body();
        let s0 = b.committed();
        b.predict(0.1);
        let l = loads(v3(0.0, 0.0, 30.0), v3(0.0, 1.0, 0.0));
        let once = b.correct(&l);
        b.correct(&NO_LOADS);
        let twice = b.correct(&l);
        assert_eq!(once, twice, "without relaxation, correct must depend only on the last loads");
        b.rollback();
        assert_eq!(b.committed(), s0);
        assert_eq!(b.kinematics(), s0);
        assert_eq!(b.time(), 0.0);
    }

    #[test]
    fn torque_free_rotation_conserves_energy_and_momentum_second_order() {
        // asymmetric top spinning near the intermediate axis: the hardest case (tennis racket)
        let run = |dt: f64| {
            let mut b = SixDof::new(1.0, Mat3::diag(v3(1.0, 2.0, 3.0)), Kinematics { omega: v3(0.01, 2.0, 0.01), ..Default::default() }).with_gravity(Vec3::ZERO);
            let (e0, l0) = (b.kinetic_energy(&b.committed()), b.angular_momentum(&b.committed()));
            let n = (2.0 / dt).round() as usize;
            for _ in 0..n {
                b.advance(dt, |_| NO_LOADS, 1);
            }
            let s = b.committed();
            ((b.kinetic_energy(&s) - e0).abs() / e0, (b.angular_momentum(&s) - l0).norm() / l0.norm(), s)
        };
        let (e1, l1, s1) = run(0.004);
        let (e2, l2, s2) = run(0.002);
        assert!(e1 < 1e-4 && l1 < 1e-4, "{e1} {l1}");
        assert!(e2 < e1 && l2 < l1);
        let (_, _, sref) = run(0.0005);
        let err = |s: Kinematics| (s.omega - sref.omega).norm();
        let order = (err(s1) / err(s2)).log2();
        assert!(order > 1.8, "order {order}");
    }

    #[test]
    fn locked_dofs_stay_locked() {
        let mut b = body().with_dofs(Dofs::planar_xz());
        let l = loads(v3(1.0, 5.0, 3.0), v3(2.0, 1.0, 4.0));
        for _ in 0..50 {
            b.advance(0.01, |_| l, 1);
        }
        let s = b.committed();
        assert_eq!(s.pos.y, 0.0);
        assert_eq!(s.omega.x, 0.0);
        assert_eq!(s.omega.z, 0.0);
        let (r, _, y) = s.euler();
        assert!(r.abs() < 1e-14 && y.abs() < 1e-14);
        assert!(s.omega.y > 0.0);
    }

    #[test]
    fn held_until_release() {
        let mut b = body();
        b.release_time = 0.5;
        b.set_initial_loads(NO_LOADS);
        let z0 = b.committed().pos.z;
        for _ in 0..4 {
            b.advance(0.1, |_| NO_LOADS, 1);
        }
        assert_eq!(b.committed().pos.z, z0);
        for _ in 0..3 {
            b.advance(0.1, |_| NO_LOADS, 1);
        }
        assert!(b.committed().pos.z < z0);
    }

    #[test]
    fn checkpoint_round_trip() {
        let mk = || body().with_coupling(CouplingSettings::default());
        let mut b = mk();
        b.advance(0.05, |_| loads(v3(0.0, 0.0, 3.0), v3(0.1, 0.2, 0.3)), 3);
        let mut w = Writer::new();
        b.save(&mut w);
        let mut c = mk();
        c.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
        assert_eq!(b.committed(), c.committed());
        assert_eq!(b.time(), c.time());
        let l = loads(v3(0.0, 1.0, 0.0), Vec3::ZERO);
        assert_eq!(b.advance(0.05, |_| l, 3), c.advance(0.05, |_| l, 3));
    }

    #[test]
    fn prescribed_constant_velocity_wedge() {
        let init = Kinematics { pos: v3(0.0, 0.0, 0.1), ..Default::default() };
        let mut p = PrescribedBody::new(Prescribed::ConstantVelocity { velocity: v3(0.0, 0.0, -6.15), angular_velocity_deg: Vec3::ZERO }, init);
        for _ in 0..10 {
            p.predict(0.001);
            p.correct(&NO_LOADS);
            p.commit();
        }
        let s = Kinematics::from(p.state());
        assert!((s.pos.z - (0.1 - 6.15 * 0.01)).abs() < 1e-12);
        assert!((s.vel.z + 6.15).abs() < 1e-8);
    }

    #[test]
    fn prescribed_table_interpolates() {
        let rows = vec![MotionRow { t: 0.0, pos: Vec3::ZERO, orientation_deg: Vec3::ZERO }, MotionRow { t: 1.0, pos: v3(2.0, 0.0, 0.0), orientation_deg: v3(0.0, 30.0, 0.0) }];
        let p = PrescribedBody::new(Prescribed::Table { rows }, Kinematics::default());
        let s = p.at(0.5);
        assert!((s.pos.x - 1.0).abs() < 1e-12);
        assert!((s.euler().1.to_degrees() - 15.0).abs() < 1e-9);
        assert!((s.vel.x - 2.0).abs() < 1e-6);
        assert!((s.omega.y.to_degrees() - 30.0).abs() < 1e-4);
    }
}
