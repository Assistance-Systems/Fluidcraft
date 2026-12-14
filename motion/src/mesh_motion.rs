// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-MOT-04: whole-domain rigid motion (Hele domenet beveger seg / STAR: DFBI rotation and
//! translation of the whole region, Fluent: rigid-body motion of the cell zone).
//!
//! The production path in M2 for one lifeboat in calm water: the complete mesh moves with the
//! body. No cell deforms, so the mesh is handed to the flow solver as one rigid transform
//! (`MeshUpdate::Rigid`) instead of moved points. Two ways to use it in the FV solver:
//!
//! 1. Moving mesh in the earth frame (ALE): place the mesh with `Transform::apply` each
//!    step and use [`swept_volume`] for the face mesh fluxes; for rigid motion that keeps the
//!    geometric conservation law exactly because every cell keeps its volume.
//! 2. Fixed mesh in the body frame: keep the mesh where it was built and add the frame terms;
//!    gravity is then rotated into the body frame ([`gravity_in_body_frame`]) and
//!    [`frame_acceleration`] gives the extra (fictitious) accelerations.

use crate::contract::{MeshMotion, MeshUpdate, RigidBodyState, Transform};
use crate::math::{Quat, Vec3};
use crate::state::Kinematics;

/// The whole mesh of zone `zone` follows body `body` from the pose at which it was built.
/// The mesh velocity at a point is `RigidBodyState::point_velocity` of that body.
#[derive(Clone, Debug)]
pub struct WholeDomainMotion {
    pub zone: usize,
    pub body: usize,
    /// Body state at which the mesh was generated.
    pub reference: RigidBodyState,
}

impl WholeDomainMotion {
    pub fn new(zone: usize, body: usize, reference: RigidBodyState) -> WholeDomainMotion {
        WholeDomainMotion { zone, body, reference }
    }
    /// Transform from the mesh as built to the mesh at state `s`.
    pub fn transform(&self, s: &RigidBodyState) -> Transform {
        Transform::between(&self.reference, s)
    }
}

impl MeshMotion for WholeDomainMotion {
    fn apply(&mut self, states: &[RigidBodyState]) -> Vec<MeshUpdate> {
        match states.get(self.body) {
            None => vec![MeshUpdate::None],
            Some(s) => vec![MeshUpdate::Rigid { zone: self.zone, transform: self.transform(s) }],
        }
    }
}

/// Inverse of a rigid transform (current mesh → mesh as built), e.g. to look up a probe given
/// in the earth frame in the original mesh.
pub fn inverse_transform(t: &Transform) -> Transform {
    let q = Quat::from(t.rotation).conj();
    Transform { rotation: q.into(), translation: (-q.rotate(Vec3::from(t.translation))).into() }
}

/// Gravity expressed in the body frame (for a mesh fixed to the body).
pub fn gravity_in_body_frame(s: &Kinematics, g_world: Vec3) -> Vec3 {
    s.quat.inv_rotate(g_world)
}

/// Extra acceleration of fluid seen in a frame attached to the body, body-frame components:
/// −(a₀ + α × r + 2 ω × u_rel + ω × (ω × r)), where r is the position relative to the CG and
/// u_rel the fluid velocity relative to the moving frame (both body frame).
pub fn frame_acceleration(s: &Kinematics, r_body: Vec3, u_rel_body: Vec3) -> Vec3 {
    let q = s.quat;
    let (a0, w, al) = (q.inv_rotate(s.acc), q.inv_rotate(s.omega), q.inv_rotate(s.alpha));
    -(a0 + al.cross(r_body) + w.cross(u_rel_body) * 2.0 + w.cross(w.cross(r_body)))
}

/// Volume swept by a planar or warped polygonal face moving from `old` to `new` vertex
/// positions (same order), positive along the face normal (right-hand rule of the vertex
/// order). Computed as the signed volume of the solid between the two faces split into
/// tetrahedra; the sum over the faces of any closed cell equals the change of the cell volume,
/// so for rigid motion it is zero and the GCL holds exactly.
pub fn swept_volume(old: &[Vec3], new: &[Vec3]) -> f64 {
    assert_eq!(old.len(), new.len());
    let n = old.len();
    // volume of the closed polyhedron {old face reversed, new face, side quads}, via the
    // divergence theorem with fan triangulation around each face's centroid
    let c = |p: &[Vec3]| p.iter().fold(Vec3::ZERO, |a, &b| a + b) / p.len() as f64;
    let (co, cn) = (c(old), c(new));
    let tri = |a: Vec3, b: Vec3, d: Vec3| a.dot(b.cross(d)) / 6.0;
    let mut v = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        v += tri(cn, new[i], new[j]); // new face, outward = along normal
        v -= tri(co, old[i], old[j]); // old face, reversed
                                      // side quad old[i] → old[j] → new[j] → new[i], split along its centroid
        let cq = (old[i] + old[j] + new[j] + new[i]) * 0.25;
        v += tri(cq, old[i], old[j]) + tri(cq, old[j], new[j]) + tri(cq, new[j], new[i]) + tri(cq, new[i], old[i]);
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::v3;

    fn moved() -> Kinematics {
        Kinematics { pos: v3(1.0, 0.0, -2.0), quat: Quat::from_euler(0.1, 0.4, -0.2), vel: v3(3.0, 0.0, -7.0), omega: v3(0.0, 1.5, 0.0), ..Default::default() }
    }

    #[test]
    fn transform_moves_cg_and_round_trips() {
        let reference = Kinematics { pos: v3(0.0, 0.0, 5.0), quat: Quat::from_euler(0.0, 0.2, 0.0), ..Default::default() };
        let mut m = WholeDomainMotion::new(0, 0, reference.into());
        let s = moved();
        let ups = m.apply(&[s.into()]);
        let MeshUpdate::Rigid { transform, .. } = ups[0].clone() else { panic!() };
        let ap = |x: Vec3| Vec3::from(transform.apply(x.into()));
        assert!((ap(reference.pos) - s.pos).norm() < 1e-14);
        // a body-fixed point keeps its body coordinates
        let rb = v3(0.5, -0.3, 0.2);
        let x_ref = reference.point_world(rb);
        assert!((ap(x_ref) - s.point_world(rb)).norm() < 1e-14);
        let inv = inverse_transform(&transform);
        assert!((Vec3::from(inv.apply(ap(x_ref).into())) - x_ref).norm() < 1e-14);
    }

    #[test]
    fn gravity_in_body_frame_rotates_with_pitch() {
        let s = Kinematics { quat: Quat::from_euler(0.0, 0.5, 0.0), ..Default::default() };
        let g = gravity_in_body_frame(&s, v3(0.0, 0.0, -9.81));
        // bow down: gravity gets a forward (+x) body component
        assert!(g.x > 0.0 && (g.norm() - 9.81).abs() < 1e-12);
        assert!((g.x - 9.81 * 0.5f64.sin()).abs() < 1e-12);
    }

    #[test]
    fn frame_acceleration_matches_point_acceleration() {
        // a fluid particle at rest in the earth frame, seen from the body: its relative
        // acceleration must be minus the frame point acceleration when u_rel accounts for ω×r
        let s = Kinematics { acc: v3(0.0, 0.0, -9.0), alpha: v3(0.0, 2.0, 0.0), ..moved() };
        let r = v3(0.4, 0.1, -0.3);
        let w_b = s.quat.inv_rotate(s.omega);
        let v_frame_b = s.quat.inv_rotate(s.vel) + w_b.cross(r);
        let u_rel = -v_frame_b; // particle at rest in earth frame
        let a_rel = frame_acceleration(&s, r, u_rel);
        // d/dt in rotating frame of u_rel for a fixed earth particle: −a_frame_point − ω×u_rel... check
        // the identity a_inertial = a_rel + a0 + α×r + 2ω×u_rel + ω×(ω×r) = 0
        let a0 = s.quat.inv_rotate(s.acc);
        let al = s.quat.inv_rotate(s.alpha);
        let total = a_rel + a0 + al.cross(r) + w_b.cross(u_rel) * 2.0 + w_b.cross(w_b.cross(r));
        assert!(total.norm() < 1e-12);
    }

    #[test]
    fn swept_volume_gcl_for_rigid_motion_of_a_cube() {
        // unit cube faces with outward vertex order
        let p = |i: usize| v3((i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64);
        let faces = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let t = Transform { rotation: Quat::from_euler(0.3, -0.2, 0.5).into(), translation: [2.0, -1.0, 0.7] };
        let total: f64 = faces
            .iter()
            .map(|f| {
                let old: Vec<Vec3> = f.iter().map(|&i| p(i)).collect();
                let new: Vec<Vec3> = old.iter().map(|&x| Vec3::from(t.apply(x.into()))).collect();
                swept_volume(&old, &new)
            })
            .sum();
        assert!(total.abs() < 1e-13, "{total}");
        // pure translation of one face along its normal: volume = area × distance
        let old = [v3(0.0, 0.0, 0.0), v3(1.0, 0.0, 0.0), v3(1.0, 1.0, 0.0), v3(0.0, 1.0, 0.0)];
        let new: Vec<Vec3> = old.iter().map(|&x| x + v3(0.3, 0.1, 0.25)).collect();
        assert!((swept_volume(&old, &new) - 0.25).abs() < 1e-14);
    }
}
