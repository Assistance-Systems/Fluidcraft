// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rigid bodies and how they move the mesh. The motion stream (`fluidcraft-motion`) implements
//! [`MotionModel`] (6-DOF, launch rail, prescribed) and [`MeshMotion`]; solvers only see
//! [`RigidBodyState`]s and return [`BodyLoads`](crate::BodyLoads).
//!
//! Conventions: positions in metres in the global (earth-fixed, z up) frame; `pos` is the
//! centre of gravity; `quat` = (w, x, y, z) rotates body-frame vectors into the global frame;
//! `omega` and `alpha` are in the global frame.

use crate::checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
use crate::solver::BodyLoads;
use serde::{Deserialize, Serialize};

pub type V3 = [f64; 3];
pub type Quat = [f64; 4];

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RigidBodyState {
    pub pos: V3,
    pub quat: Quat,
    pub vel: V3,
    pub omega: V3,
    pub acc: V3,
    pub alpha: V3,
}

impl Default for RigidBodyState {
    fn default() -> Self {
        RigidBodyState { pos: [0.0; 3], quat: [1.0, 0.0, 0.0, 0.0], vel: [0.0; 3], omega: [0.0; 3], acc: [0.0; 3], alpha: [0.0; 3] }
    }
}

impl RigidBodyState {
    /// Global velocity of the body point at global position `p` (v + ω × r).
    pub fn point_velocity(&self, p: V3) -> V3 {
        let r = sub(p, self.pos);
        add(self.vel, cross(self.omega, r))
    }

    /// Global acceleration of the body point at `p` (a + α × r + ω × (ω × r)).
    pub fn point_acceleration(&self, p: V3) -> V3 {
        let r = sub(p, self.pos);
        add(add(self.acc, cross(self.alpha, r)), cross(self.omega, cross(self.omega, r)))
    }
}

impl Checkpointable for RigidBodyState {
    fn save(&self, w: &mut Writer) {
        w.f64s("pos", &self.pos);
        w.f64s("quat", &self.quat);
        w.f64s("vel", &self.vel);
        w.f64s("omega", &self.omega);
        w.f64s("acc", &self.acc);
        w.f64s("alpha", &self.alpha);
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        r.f64s_into("pos", &mut self.pos)?;
        r.f64s_into("quat", &mut self.quat)?;
        r.f64s_into("vel", &mut self.vel)?;
        r.f64s_into("omega", &mut self.omega)?;
        r.f64s_into("acc", &mut self.acc)?;
        r.f64s_into("alpha", &mut self.alpha)
    }
}

/// x' = R x + t.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Transform {
    pub rotation: Quat,
    pub translation: V3,
}

impl Default for Transform {
    fn default() -> Self {
        Transform { rotation: [1.0, 0.0, 0.0, 0.0], translation: [0.0; 3] }
    }
}

impl Transform {
    pub fn apply(&self, p: V3) -> V3 {
        add(rotate(self.rotation, p), self.translation)
    }

    /// The transform that carries points fixed to a body from pose `from` to pose `to`.
    pub fn between(from: &RigidBodyState, to: &RigidBodyState) -> Transform {
        let r = qmul(to.quat, qconj(from.quat));
        Transform { rotation: r, translation: sub(to.pos, rotate(r, from.pos)) }
    }
}

/// A body's equations of motion over one time step with implicit (sub-iterated) coupling:
/// `predict` once, then `correct` with the fluid loads each outer iteration until converged,
/// then `commit`; `rollback` returns to the start of the step (e.g. when Δt is cut).
pub trait MotionModel: Checkpointable {
    fn predict(&mut self, dt: f64) -> RigidBodyState;
    fn correct(&mut self, loads: &BodyLoads) -> RigidBodyState;
    fn commit(&mut self);
    fn rollback(&mut self);
    /// The current (possibly uncommitted) state.
    fn state(&self) -> RigidBodyState;
}

/// What moving bodies do to the mesh this step.
#[derive(Clone, Debug, PartialEq)]
pub enum MeshUpdate {
    /// The mesh stays put.
    None,
    /// Zone `zone` (or the whole domain) moves rigidly: no point moves relative to another,
    /// so geometry is transformed, not recomputed.
    Rigid { zone: usize, transform: Transform },
    /// Points of zone `zone` move by these displacements (deforming mesh only).
    Deform { zone: usize, displacement: Vec<V3> },
}

/// Turns body states into mesh updates (whole-domain rigid motion, overset component motion,
/// morphing).
pub trait MeshMotion {
    fn apply(&mut self, states: &[RigidBodyState]) -> Vec<MeshUpdate>;
}

// Small vector and quaternion helpers, so contracts need no maths crate.

pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub fn qmul(a: Quat, b: Quat) -> Quat {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}

pub fn qconj(q: Quat) -> Quat {
    [q[0], -q[1], -q[2], -q[3]]
}

/// Unit quaternion for a rotation of `angle` radians about `axis`.
pub fn quat_axis_angle(axis: V3, angle: f64) -> Quat {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let (s, c) = (angle / 2.0).sin_cos();
    [c, s * axis[0] / n, s * axis[1] / n, s * axis[2] / n]
}

pub fn rotate(q: Quat, v: V3) -> V3 {
    let p = qmul(qmul(q, [0.0, v[0], v[1], v[2]]), qconj(q));
    [p[1], p[2], p[3]]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: V3, b: V3) -> bool {
        (0..3).all(|i| (a[i] - b[i]).abs() < 1e-12)
    }

    #[test]
    fn kinematics() {
        let s = RigidBodyState { pos: [1.0, 0.0, 0.0], omega: [0.0, 0.0, 2.0], vel: [0.0, 0.0, -3.0], ..Default::default() };
        // point 1 m along x from the CG, spinning at 2 rad/s about z
        assert!(close(s.point_velocity([2.0, 0.0, 0.0]), [0.0, 2.0, -3.0]));
        assert!(close(s.point_acceleration([2.0, 0.0, 0.0]), [-4.0, 0.0, 0.0]), "centripetal");
    }

    #[test]
    fn transforms() {
        let a = RigidBodyState { pos: [1.0, 2.0, 3.0], ..Default::default() };
        let b = RigidBodyState { pos: [1.0, 2.0, 0.0], quat: quat_axis_angle([0.0, 1.0, 0.0], std::f64::consts::FRAC_PI_2), ..Default::default() };
        let t = Transform::between(&a, &b);
        assert!(close(t.apply(a.pos), b.pos), "the CG goes to the new CG");
        // a point 1 m ahead (+x) of the CG ends up 1 m below it after pitching 90° about +y
        assert!(close(t.apply([2.0, 2.0, 3.0]), [1.0, 2.0, -1.0]));
        let mut w = Writer::new();
        b.save(&mut w);
        let mut c = RigidBodyState::default();
        c.load(&mut Reader::new(w.finish()).unwrap()).unwrap();
        assert_eq!(b, c);
    }
}
