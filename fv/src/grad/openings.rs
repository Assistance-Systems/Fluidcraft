// SPDX-License-Identifier: AGPL-3.0-or-later
//! What leaves through an opening: how much of its slope along the opening a cell's value takes with it.
//!
//! Where an opening gives no value, the value on it is that of the cell, taken along the opening to the middle of the face by the slope of the cell
//! ([`ScalarField::update_boundary`](crate::ScalarField::update_boundary)). On a box that is no way at all. On a tetrahedron or a prism the middle of
//! the face lies to the side, and where the cell is stretched along the opening it is nearer to the cells beside it than to its own. What the slope
//! takes there is then mostly theirs.
//!
//! The fluid leaves the cell with that value. The less of it is the cell's own, the less its velocity has to do with what leaves it, and where little is left
//! the two come loose from each other: a cell that goes faster sends out no more for it, and goes faster still. In a stream at 3 m/s through a duct of
//! boxes, each cut into six tetrahedra, a little noise grew by these factors in every iteration at a relaxation of 0.6 (the boxes' length along the
//! opening one way, along the stream, and along the opening the other way; what is the cell's own away from the sides of the duct; the factors with the
//! cuts of neighbours alike, and in turn):
//!
//! | boxes | its own | with the whole slope | with this rule |
//! |---|---|---|---|
//! | 1 × 1 × 1 | 0.88 | 0.89, 0.90 | 0.89, 0.90 |
//! | 2 × 1 × 1 | 0.58 | 1.08, 1.14 | 0.91, 0.91 |
//! | 3 × 1 × 1 | 0.42 | 1.14, 1.10 | 0.92, 0.93 |
//! | 5 × 1 × 1 | 0.29 | 1.18, 1.16 | 0.94, 0.97 |
//! | 10 × 1 × 1 | 0.22 | 1.21, 1.20 | 0.94, 0.98 |
//! | 1 × 1 × 5 | 0.29 | 1.27, 1.16 | 0.93, 0.96 |
//! | 3 × 1 × 3 | 0.71 | 1.00, 1.06 | 0.92, 0.96 |
//!
//! A duct whose boxes are twice as long across the stream as along it in its middle, and shorter towards its sides, came to more than 10 000 m/s in 91
//! iterations, and in time it was lost in 8 steps.
//!
//! So the value keeps as much of the slope along the opening as leaves the cell [`OWN`] of its own in it ([`kept_along`]). It goes by the mesh alone: the value
//! of the velocity on an opening is a part of how the pressure and the velocity answer each other, and what is asked there must not hang on the
//! flow (see [`super::kept_slopes`]). With 0.75 noise still grew on flat cells with their cuts in turn, by 1.03 on boxes of 2 × 1 × 2, and with 0.8 it
//! stood still. The cell's own value and nothing more holds too, and costs more: a developed flow between two plates, with its exact velocity let in, was off
//! by this in the last cells before the outlet, as a part of its mean speed (boxes as in the table, eight of them each way):
//!
//! | boxes | the whole slope | with this rule | the cell's own value |
//! |---|---|---|---|
//! | 1 × 1 × 1 | 0.018 | 0.018 | 0.031 |
//! | 2 × 1 × 1 | 0.019 | 0.025 | 0.033 |
//! | 5 × 1 × 1 | lost | 0.032 | 0.036 |
//! | 3 × 1 × 3 | 0.034 | 0.029 | 0.037 |

use super::walls::Side;
use super::{apply, by_faces, empty_patches, face_d, factored, FaceD};
use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm, scale, sub};

/// How much of the value that leaves a cell through an opening is the cell's own at least.
const OWN: f64 = 0.85;

/// How much of its slope along the opening the value of a cell takes with it, for each face of the boundary: 1 on all but the faces of openings (`sides`,
/// one for each patch) where it would leave less than [`OWN`] of the cell's own value. `None` where there are none of those.
///
/// The value on the face counts in the slope too, so with the share k of the slope the value of a neighbour counts `k / (1 − k b)` times what it counts in
/// the slope alone, where b is what the value on the face counts. Where the value on another face of the boundary is the cell's own, it takes nothing from
/// it; the mesh does not say, and each such face counts the way that leaves the cell with less (see [`super::overreaching_cells`]).
pub(crate) fn kept_along(m: &FvMesh, sides: &[Side]) -> Option<Vec<f64>> {
    let (empty, ni) = (empty_patches(m), m.n_internal());
    let faces: Vec<usize> = m.mesh.patches().iter().zip(sides).filter(|(_, s)| **s == Side::Open).flat_map(|(p, _)| p.faces()).collect();
    let kept = crate::team::map(faces.len(), crate::par::MIN_LEN, |i| keeps(m, &empty, faces[i]));
    if kept.iter().all(|k| *k == 1.0) {
        return None;
    }
    let mut all = vec![1.0; m.mesh.n_faces() - ni];
    faces.iter().zip(kept).for_each(|(f, k)| all[f - ni] = k);
    Some(all)
}

/// How much the value of the cell behind the face `b` of an opening keeps of its slope along it.
fn keeps(m: &FvMesh, empty: &[bool], b: usize) -> f64 {
    let (c, d, s) = (m.mesh.owner()[b], m.delta[b], m.mesh.face_areas()[b]);
    let n = scale(s, 1.0 / norm(s));
    let along = sub(d, scale(n, dot(d, n)));
    if dot(along, along) < 1e-12 * dot(d, d) {
        return 1.0;
    }
    let Some(counts) = counts(m, empty, c, along) else { return 1.0 };
    let itself: f64 = counts.iter().filter(|(j, _)| *j == b).map(|(_, s)| s).sum();
    let others: f64 = counts.iter().filter(|(j, _)| *j != b).map(|&(j, s)| if j < m.n_internal() { s } else { s.max(0.0) }).sum();
    // (the whole slope: the neighbours count 1/(1 − b) times, or without end)
    let whole = if itself < 1.0 { others / (1.0 - itself) } else { f64::INFINITY };
    if others <= 0.0 || whole <= 1.0 - OWN {
        return 1.0;
    }
    let most = (1.0 - OWN) / others;
    most / (1.0 + most * itself)
}

/// How many times over the value behind each face of the cell `c` counts in what the slope of the cell ([`super::least_squares`]) adds on the way `x` from
/// its centre. `None` where the cell has no such slope.
fn counts(m: &FvMesh, empty: &[bool], c: usize, x: V3) -> Option<Vec<(usize, f64)>> {
    if let Some(k) = m.crushed().holds(c).then(|| by_faces(m, empty, c)).flatten() {
        return Some(k.faces.iter().map(|&(j, _, v)| (j, dot(v, x))).collect());
    }
    let (inv, det) = factored(m, empty, c)?;
    let q = apply(&inv, det, x);
    let of = |&j: &usize| match face_d(m, empty, c, j) {
        FaceD::To(d) => Some((j, dot(d, q) / dot(d, d))),
        FaceD::Empty(..) => None,
    };
    Some(m.mesh.cell_faces(c).iter().filter_map(of).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bc, ScalarField};
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    /// A duct along y of boxes with the sides `long`, each in `shape`, open at its far end.
    fn duct(long: V3, shape: CellShape) -> FvMesh {
        let mesh = BlockMesh::new([4, 4, 4], [0.0; 3], long.map(|l| 4.0 * l)).shape(shape).build().unwrap();
        let mut m = FvMesh::new(mesh);
        let sides = m.mesh.patches().iter().map(|p| if p.name == "ymax" { Side::Open } else { Side::Closed }).collect();
        m.tell_sides(sides);
        m
    }

    /// The least that a cell sends out through the opening of its own value, where the value there and the slope of the cell have found each other.
    fn sends(m: &FvMesh) -> f64 {
        let open = m.mesh.patch("ymax").unwrap().faces();
        let own = |b: usize| {
            let c = m.mesh.owner()[b];
            let mut phi = ScalarField::carried(m, "phi", 0.0, Bc::ZeroGradient);
            phi.cells[c] = 1.0;
            for _ in 0..60 {
                let g = crate::grad::least_squares(m, &phi);
                phi.update_boundary(m, Some(&g));
            }
            phi.boundary[b - m.n_internal()]
        };
        open.step_by(5).map(own).fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn a_cell_sends_out_mostly_its_own() {
        for (long, without) in [([1.0; 3], 0.82), ([2.0, 1.0, 1.0], 0.45), ([5.0, 1.0, 1.0], 0.08), ([1.0, 1.0, 10.0], 0.04), ([1.0, 5.0, 1.0], 1.0)] {
            let mut m = duct(long, CellShape::Tet);
            let least = sends(&m);
            m.tell_sides(vec![Side::Closed; m.mesh.patches().len()]);
            let whole = sends(&m);
            assert!(least > OWN - 1e-9 && (whole - without).abs() < 0.01, "{long:?}: {least} of its own, with the whole slope {whole}");
        }
    }

    #[test]
    fn nothing_is_kept_back_where_the_way_out_is_straight() {
        for long in [[1.0; 3], [10.0, 1.0, 1.0], [1.0, 1.0, 10.0]] {
            assert!(duct(long, CellShape::Hex).kept_along_openings().is_none(), "{long:?}");
        }
        // what the flow does not carry, as the pressure, is as it was
        let m = duct([5.0, 1.0, 1.0], CellShape::Tet);
        let mut p = ScalarField::uniform(&m, "p", 0.0, Bc::ZeroGradient);
        p.cells.iter_mut().zip(m.mesh.cell_centres()).for_each(|(p, x)| *p = 2.0 * x[0] - x[2]);
        let g = vec![[2.0, 0.0, -1.0]; m.n_cells()];
        p.update_boundary(&m, Some(&g));
        for b in m.mesh.patch("ymax").unwrap().faces() {
            let x = m.mesh.face_centres()[b];
            assert!((p.boundary[b - m.n_internal()] - (2.0 * x[0] - x[2])).abs() < 1e-9);
        }
        let kept = m.kept_along_openings().unwrap();
        assert!(kept.iter().all(|k| (0.0..=1.0).contains(k)) && kept.iter().any(|k| *k < 0.5), "{kept:?}");
    }
}
