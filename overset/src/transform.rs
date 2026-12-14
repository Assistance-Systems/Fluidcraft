// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rigid placement of a mesh: `x = R x_ref + t`.

use fluidcraft_mesh::geom::{add, cross, dot, norm, scale, sub, V3};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rigid {
    /// Rotation matrix (rows).
    pub rot: [[f64; 3]; 3],
    pub trans: V3,
}

impl Default for Rigid {
    fn default() -> Self {
        Rigid::IDENTITY
    }
}

impl Rigid {
    pub const IDENTITY: Rigid = Rigid { rot: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], trans: [0.0; 3] };

    pub fn translation(t: V3) -> Rigid {
        Rigid { trans: t, ..Rigid::IDENTITY }
    }

    /// Rotation by `angle` (radians, right-handed) about `axis` through `pivot`.
    pub fn rotation(axis: V3, angle: f64, pivot: V3) -> Rigid {
        let k = scale(axis, 1.0 / norm(axis));
        let (s, c) = angle.sin_cos();
        let mut rot = [[0.0; 3]; 3];
        for (i, row) in rot.iter_mut().enumerate() {
            for (j, r) in row.iter_mut().enumerate() {
                let e = |a: usize, b: usize| if a == b { 1.0 } else { 0.0 };
                // Rodrigues: R = c I + s [k]× + (1 − c) k kᵀ
                let kx = match (i, j) {
                    (0, 1) => -k[2],
                    (0, 2) => k[1],
                    (1, 0) => k[2],
                    (1, 2) => -k[0],
                    (2, 0) => -k[1],
                    (2, 1) => k[0],
                    _ => 0.0,
                };
                *r = c * e(i, j) + s * kx + (1.0 - c) * k[i] * k[j];
            }
        }
        let r = Rigid { rot, trans: [0.0; 3] };
        // x = R (x_ref − pivot) + pivot
        Rigid { trans: sub(pivot, r.rotate(pivot)), ..r }
    }

    pub fn rotate(&self, v: V3) -> V3 {
        [dot(self.rot[0], v), dot(self.rot[1], v), dot(self.rot[2], v)]
    }

    pub fn apply(&self, p: V3) -> V3 {
        add(self.rotate(p), self.trans)
    }

    /// The inverse placement (`x_ref = Rᵀ (x − t)`).
    pub fn inverse(&self) -> Rigid {
        let r = self.rot;
        let rt = [[r[0][0], r[1][0], r[2][0]], [r[0][1], r[1][1], r[2][1]], [r[0][2], r[1][2], r[2][2]]];
        let inv = Rigid { rot: rt, trans: [0.0; 3] };
        Rigid { trans: scale(inv.rotate(self.trans), -1.0), ..inv }
    }

    /// Apply `self` first, then `other`.
    pub fn then(&self, other: &Rigid) -> Rigid {
        let mut rot = [[0.0; 3]; 3];
        for (i, row) in rot.iter_mut().enumerate() {
            for (j, r) in row.iter_mut().enumerate() {
                *r = (0..3).map(|k| other.rot[i][k] * self.rot[k][j]).sum();
            }
        }
        Rigid { rot, trans: other.apply(self.trans) }
    }

    /// Does the rotation keep the z axis (a valid motion for a 2D case in the xy plane)?
    pub fn keeps_z(&self) -> bool {
        let z = self.rotate([0.0, 0.0, 1.0]);
        norm(cross(z, [0.0, 0.0, 1.0])) < 1e-12 && z[2] > 0.0 && self.trans[2].abs() < 1e-12
    }
}
