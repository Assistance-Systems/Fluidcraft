// SPDX-License-Identifier: AGPL-3.0-or-later
//! Body meshes for tests and examples.

use fluidcraft_mesh::block::hex_faces;
use fluidcraft_mesh::build::{build, PatchSpec};
use fluidcraft_mesh::{MeshError, PatchKind, PolyMesh, V3};

/// A 2D O-grid ring around a circular cylinder (one cell thick in z), centred at the origin.
///
/// * `r_in`, `r_out` – cylinder radius and outer radius of the ring;
/// * `n_theta` cells around, `n_r` cells across; `grading` is the ratio of the outermost to the
///   innermost radial cell size (> 1 clusters cells at the wall).
///
/// Patches: `wall` (the cylinder, kind Wall), `overset` (the outer edge) and `frontAndBack`
/// (Empty).
pub fn ring_2d(r_in: f64, r_out: f64, n_theta: usize, n_r: usize, grading: f64, thickness: f64) -> Result<PolyMesh, MeshError> {
    if !(r_in > 0.0 && r_out > r_in && n_theta >= 3 && n_r >= 1) {
        return Err(MeshError::Topology("ring: need 0 < r_in < r_out, n_theta ≥ 3, n_r ≥ 1".into()));
    }
    let q = if n_r > 1 { grading.powf(1.0 / (n_r - 1) as f64) } else { 1.0 };
    let sizes: Vec<f64> = (0..n_r).map(|i| q.powi(i as i32)).collect();
    let total: f64 = sizes.iter().sum();
    let mut radii = vec![r_in];
    for s in &sizes {
        radii.push(radii.last().unwrap() + s / total * (r_out - r_in));
    }
    radii[n_r] = r_out;
    let pid = |i: usize, j: usize, k: usize| (i % n_theta) + n_theta * (j + (n_r + 1) * k);
    let mut points: Vec<V3> = Vec::with_capacity(2 * n_theta * (n_r + 1));
    for k in 0..2 {
        for r in &radii {
            for i in 0..n_theta {
                let t = 2.0 * std::f64::consts::PI * i as f64 / n_theta as f64;
                points.push([r * t.cos(), r * t.sin(), k as f64 * thickness]);
            }
        }
    }
    let mut cells = Vec::with_capacity(n_theta * n_r);
    for j in 0..n_r {
        for i in 0..n_theta {
            cells.push(hex_faces(&[
                pid(i, j, 0),
                pid(i + 1, j, 0),
                pid(i + 1, j + 1, 0),
                pid(i, j + 1, 0),
                pid(i, j, 1),
                pid(i + 1, j, 1),
                pid(i + 1, j + 1, 1),
                pid(i, j + 1, 1),
            ]));
        }
    }
    let patches = [PatchSpec::new("wall", PatchKind::Wall), PatchSpec::new("overset", PatchKind::Patch), PatchSpec::new("frontAndBack", PatchKind::Empty)];
    let r_mid = 0.5 * (r_in + radii[1]);
    build(points, &cells, &patches, |_, fp| {
        let z0 = fp.iter().all(|p| p[2].abs() < 1e-12 * thickness.max(1.0));
        let z1 = fp.iter().all(|p| (p[2] - thickness).abs() < 1e-12 * thickness.max(1.0));
        if z0 || z1 {
            2
        } else if fp.iter().all(|p| (p[0] * p[0] + p[1] * p[1]).sqrt() < r_mid) {
            0
        } else {
            1
        }
    })
}
