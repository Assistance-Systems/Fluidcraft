// SPDX-License-Identifier: AGPL-3.0-or-later
//! Conditioning of the weighted gradient stencil, evaluated only on request.
use super::{face_d, factors, FaceD};
use crate::{FvMesh, ScalarField};
use fluidcraft_mesh::geom::{dot, norm, scale, sub};

/// Per cell, d² / (tr(P A) tr(P A⁻¹)) for the actual normal equations A.
/// P projects onto the d active directions orthogonal to empty-patch normals.
/// This reciprocal trace condition score is one for an isotropic stencil and
/// tends to zero for nearly dependent directions. It measures angular coverage,
/// not absolute sensitivity to short distances. Zero also denotes an invalid
/// stencil, no active directions or a fit rejected by the solver.
pub fn reciprocal(m: &FvMesh, phi: &ScalarField) -> Vec<f64> {
    let fac = factors(m, phi);
    let mut result = vec![0.0; m.n_cells()];
    'cell: for (c, score) in result.iter_mut().enumerate() {
        let det = fac.det[c];
        if !det.is_finite() || det <= 0.0 {
            continue;
        }
        let faces = m.mesh.cell_faces(c);
        let mut basis = [[0.0; 3]; 3];
        let mut rank = 0;
        for &f in faces {
            if let FaceD::Empty(mut v, _) = face_d(m, &fac.empty, c, f) {
                for &n in &basis[..rank] {
                    v = sub(v, scale(n, dot(n, v)));
                }
                let len = norm(v);
                if !len.is_finite() {
                    continue 'cell;
                }
                if len > 1e-10 {
                    basis[rank] = scale(v, 1.0 / len);
                    rank += 1;
                    if rank == 3 {
                        continue 'cell;
                    }
                }
            }
        }
        let mut trace = 0.0;
        for &f in faces {
            if let FaceD::To(d) = face_d(m, &fac.empty, c, f) {
                let mut v = d;
                for &n in &basis[..rank] {
                    v = sub(v, scale(n, dot(n, v)));
                }
                trace += dot(v, v) / dot(d, d);
            }
        }
        let a = &fac.inv[c];
        let mut adj_trace = a[0][0] + a[1][1] + a[2][2];
        for &n in &basis[..rank] {
            adj_trace -= dot(n, [dot(a[0], n), dot(a[1], n), dot(a[2], n)]);
        }
        let d = (3 - rank) as f64;
        let q = d * d * det / (trace * adj_trace);
        if q.is_finite() && q > 0.0 {
            *score = q.min(1.0);
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{grad::least_squares, Bc, V3};
    use fluidcraft_mesh::block::BlockMesh;

    #[test]
    fn thin_orthogonal_cells_are_well_conditioned() {
        let m = FvMesh::new(
            BlockMesh::new([2, 2, 2], [0.; 3], [1., 1., 1e-5])
                .build()
                .unwrap(),
        );
        let phi = ScalarField::uniform(&m, "p", 0., Bc::Fixed);
        assert!(reciprocal(&m, &phi).iter().all(|q| (1. - q).abs() < 1e-12));
    }

    #[test]
    fn tilted_stencil_amplifies_boundary_noise_in_the_active_plane() {
        let mut mesh = BlockMesh::new_2d(1, 1, [0.; 2], [1.; 2], 0.1)
            .build()
            .unwrap();
        let pts = mesh
            .points()
            .iter()
            .map(|p| [p[0] + 10. * p[1], p[1], p[2]])
            .collect();
        mesh.set_points(pts);
        let m = FvMesh::new(mesh);
        let mut phi = ScalarField::uniform(&m, "p", 0., Bc::Fixed);
        let linear = |p: V3| p[0] + 2. * p[1];
        phi.cells[0] = linear(m.mesh.cell_centres()[0]);
        phi.fix_all(&m, linear);
        assert!((reciprocal(&m, &phi)[0] - 1. / 101.).abs() < 1e-12);
        let exact = [1., 2., 0.];
        assert!(norm(sub(least_squares(&m, &phi)[0], exact)) < 1e-10);
        let eps = 1e-5;
        phi.set_patch(&m, "xmax", |p| linear(p) + eps);
        phi.set_patch(&m, "xmin", |p| linear(p) - eps);
        let error = norm(sub(least_squares(&m, &phi)[0], exact));
        assert!((error / (2. * eps) - 101_f64.sqrt()).abs() < 1e-6);
    }

    #[test]
    fn rejected_and_fully_constrained_stencils_score_zero() {
        let make = || FvMesh::new(BlockMesh::new([1; 3], [0.; 3], [1.; 3]).build().unwrap());
        let mut m = make();
        let phi = ScalarField::uniform(&m, "p", 0., Bc::Fixed);
        m.delta.fill([1., 0., 0.]);
        assert_eq!(reciprocal(&m, &phi), vec![0.]);
        let m = make();
        let phi = ScalarField::uniform(&m, "p", 0., Bc::Empty);
        assert_eq!(reciprocal(&m, &phi), vec![0.]);
    }
}
