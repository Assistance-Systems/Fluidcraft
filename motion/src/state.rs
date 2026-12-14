// SPDX-License-Identifier: AGPL-3.0-or-later
//! Body kinematics. The contract type [`RigidBodyState`] (from `fluidcraft-case`) uses plain
//! arrays; [`Kinematics`] is the same state with this crate's vector types, used internally.

use crate::contract::{BodyLoads, RigidBodyState};
use crate::math::{Quat, Vec3};

/// Same content as [`RigidBodyState`]: CG position, orientation (body → world), velocity,
/// angular velocity, acceleration and angular acceleration, all in the world frame.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Kinematics {
    pub pos: Vec3,
    pub quat: Quat,
    pub vel: Vec3,
    pub omega: Vec3,
    pub acc: Vec3,
    pub alpha: Vec3,
}

impl From<RigidBodyState> for Kinematics {
    fn from(s: RigidBodyState) -> Kinematics {
        Kinematics { pos: s.pos.into(), quat: s.quat.into(), vel: s.vel.into(), omega: s.omega.into(), acc: s.acc.into(), alpha: s.alpha.into() }
    }
}

impl From<Kinematics> for RigidBodyState {
    fn from(k: Kinematics) -> RigidBodyState {
        RigidBodyState { pos: k.pos.into(), quat: k.quat.into(), vel: k.vel.into(), omega: k.omega.into(), acc: k.acc.into(), alpha: k.alpha.into() }
    }
}

impl Kinematics {
    /// World position of a body point given relative to the CG in body axes.
    pub fn point_world(&self, r_body: Vec3) -> Vec3 {
        self.pos + self.quat.rotate(r_body)
    }
    /// Velocity of a body point (r relative to the CG, body axes), world frame.
    pub fn point_velocity(&self, r_body: Vec3) -> Vec3 {
        self.vel + self.omega.cross(self.quat.rotate(r_body))
    }
    /// Acceleration of a body point: a_cg + α × r + ω × (ω × r), world frame.
    pub fn point_acceleration(&self, r_body: Vec3) -> Vec3 {
        let r = self.quat.rotate(r_body);
        self.acc + self.alpha.cross(r) + self.omega.cross(self.omega.cross(r))
    }
    /// (roll, pitch, yaw) [rad], z-y'-x'' convention.
    pub fn euler(&self) -> (f64, f64, f64) {
        self.quat.to_euler()
    }
}

/// Loads with this crate's vector types.
pub fn loads(force: Vec3, moment: Vec3) -> BodyLoads {
    BodyLoads { force: force.into(), moment: moment.into() }
}

pub const NO_LOADS: BodyLoads = BodyLoads { force: [0.0; 3], moment: [0.0; 3] };

pub(crate) fn loads_array(l: &BodyLoads) -> [f64; 6] {
    [l.force[0], l.force[1], l.force[2], l.moment[0], l.moment[1], l.moment[2]]
}

pub(crate) fn loads_from_array(a: [f64; 6]) -> BodyLoads {
    BodyLoads { force: [a[0], a[1], a[2]], moment: [a[3], a[4], a[5]] }
}
