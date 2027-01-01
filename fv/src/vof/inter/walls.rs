// SPDX-License-Identifier: AGPL-3.0-or-later
//! The cells beside walls, planes of symmetry and inlets: how fast they go across such a face.
//!
//! The correctors of [`TwoPhase::step`] rebuild the velocity of a cell from the forces on its faces, by a least-squares fit. On a
//! face whose flux is given there is none to be had: no pressure is solved for beyond it, and the fit counted it as a face
//! without a force. That is right where a jet meets a wall head on, and wrong wherever the wall turns the flow: in a vortex
//! round a shaft, in a bend or round a hull the wall presses as hard as the water beside it needs to go round. The cell got
//! about half of the force across the wall, drifted off it from step to step, and took the slower or faster fluid of its
//! neighbours for its own. In a vortex that should stand still the ring of cells at the shaft lost 30 % of its speed in a twentieth of a
//! second, on finer cells too.
//!
//! The fluxes know better. The one through the wall is given, those through the other faces have the whole
//! force in them, and together they leave no choice for how fast the cell goes across the wall. So the part of the velocity
//! across such faces is taken from the fit of the fluxes, and the rest, along the wall, from the forces as before. In still water
//! both are nothing. In front of a jet both are the mean of what comes down and of what the wall lets through.
//!
//! In a cell with several such faces the parts across all of them are taken: all three in a corner. Two faces of a wall that bends
//! by a few degrees inside one cell do not make a corner; how much of what is common to them counts falls smoothly with the angle
//! ([`ONE_WALL`]).

use super::{face_sums, TwoPhase};
use crate::field::Bc;
use crate::grad::solve3;
use crate::V3;
use fluidcraft_mesh::geom::norm;
use rayon::prelude::*;

/// Two faces of a wall at the angle δ to each other share the direction halfway between them (weight 1 + cos δ), and have the one square to
/// that, along the wall, with the weight 1 − cos δ. At this weight (8°) half of the velocity in that direction comes from the fluxes.
pub(crate) const ONE_WALL: f64 = 0.01;

/// Where the faces of a cell close a direction by less than this share of what they close in all, the cell is too thin to say how fast it
/// goes there: in 64-bit numbers, and in a graphics card's 32-bit ones.
pub(crate) const TOO_THIN: [f64; 2] = [1e-12, 1e-6];

/// The velocity that the fluxes of a cell say, `t` v = `b` ([`face_sums`]), by elimination from the largest pivot on. (In a thin cell
/// that leans the inverse by cofactors, [`solve3`], loses twice as many digits, and 32-bit numbers have none left then.) `None` in a cell
/// that is `too_thin`.
fn fit(mut t: [[f64; 3]; 3], mut b: V3, too_thin: f64) -> Option<V3> {
    let least = too_thin * (t[0][0] + t[1][1] + t[2][2]);
    let mut order = [0, 1, 2];
    for k in 0..3 {
        for i in k + 1..3 {
            if t[order[i]][order[i]] > t[order[k]][order[k]] {
                order.swap(i, k);
            }
        }
        let p = order[k];
        if t[p][p] <= least {
            return None;
        }
        for &r in &order[k + 1..] {
            let share = t[r][p] / t[p][p];
            for &q in &order[k + 1..] {
                t[r][q] -= share * t[p][q];
            }
            b[r] -= share * b[p];
        }
    }
    let mut v = [0.0; 3];
    for k in (0..3).rev() {
        let p = order[k];
        v[p] = order[k + 1..].iter().fold(b[p], |left, &q| left - t[p][q] * v[q]) / t[p][p];
    }
    Some(v)
}

impl TwoPhase {
    /// The cells beside faces whose flux is given (all but those that give the pressure, or are the front and back of a flat mesh),
    /// each once and in order.
    pub(super) fn beside_given_fluxes(&self) -> Vec<usize> {
        let m = &self.m;
        let own = m.mesh.owner();
        let mut cells: Vec<usize> = (m.n_internal()..m.mesh.n_faces()).filter(|&f| self.flux_is_given(f)).map(|f| own[f]).collect();
        cells.sort_unstable();
        cells.dedup();
        cells
    }

    /// Whether the flux through the boundary face `f` is given, and not found with the pressure.
    fn flux_is_given(&self, f: usize) -> bool {
        !matches!(*self.p_rgh.bc_of(&self.m, f), Bc::Fixed | Bc::Empty)
    }

    /// The velocities of the cells `beside` walls, planes of symmetry and inlets with the part across those faces from the
    /// fluxes (see [`self`]), but for the cells that are `held`.
    pub(super) fn led_by_the_fluxes(&self, beside: &[usize], held: Option<&[bool]>) -> Vec<(usize, V3)> {
        let m = &self.m;
        let (sf, ni) = (m.mesh.face_areas(), m.n_internal());
        beside
            .par_iter()
            .filter(|&&c| held.is_none_or(|h| !h[c]))
            .map(|&c| {
                let (t, b) = face_sums(m, sf, &self.flux, c);
                let u = [0, 1, 2].map(|i| self.u[i].cells[c]);
                // (a cell too thin for the fit goes as the forces have it)
                let Some(through) = fit(t, b, TOO_THIN[0]) else { return (c, u) };
                let off = [0, 1, 2].map(|i| through[i] - u[i]);
                // Σ n nᵀ over the faces whose flux is given, and what they see of the difference
                let mut across = [[0.0; 3]; 3];
                for &f in m.mesh.cell_faces(c) {
                    if f >= ni && self.flux_is_given(f) {
                        let a = norm(sf[f]);
                        for i in 0..3 {
                            for j in 0..3 {
                                across[i][j] += sf[f][i] * sf[f][j] / (a * a);
                            }
                        }
                    }
                }
                let seen = [0, 1, 2].map(|i| across[i][0] * off[0] + across[i][1] * off[1] + across[i][2] * off[2]);
                for (i, row) in across.iter_mut().enumerate() {
                    row[i] += ONE_WALL;
                }
                // one wall, or walls square to each other, count in full
                let more = solve3(across, seen);
                (c, [0, 1, 2].map(|i| u[i] + (1.0 + ONE_WALL) * more[i]))
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::geom::{cross, dot};

    /// A slab a hundred thousand times as wide as it is thick, that lies askew and whose sides lean: the speed across it comes out
    /// to the last digits, and the speed along it to those that so thin sides can tell.
    #[test]
    fn a_thin_cell_that_leans_knows_its_speed_across_the_wall() {
        let unit = |v: V3| v.map(|x| x / norm(v));
        let n = unit([0.3, 0.5, 0.81]);
        let along = unit(cross(n, [0.0, 0.0, 1.0]));
        let (a, b) = (along, cross(n, along));
        let thin = 1e-5;
        // the edge that goes through the slab leans by 45 degrees
        let through = [0, 1, 2].map(|i| thin * (n[i] + a[i]));
        let (mut t, mut r) = ([[0.0; 3]; 3], [0.0; 3]);
        let u = [0.7, -0.2, 0.4];
        for (x, y) in [(a, b), (b, through), (through, a)] {
            let s = cross(x, y);
            // (the opposite face adds as much again)
            for i in 0..3 {
                for j in 0..3 {
                    t[i][j] += 2.0 * s[i] * s[j] / norm(s);
                }
                r[i] += 2.0 * s[i] * dot(s, u) / norm(s);
            }
        }
        let v = fit(t, r, TOO_THIN[0]).unwrap();
        let off = [0, 1, 2].map(|i| v[i] - u[i]);
        assert!(dot(off, n).abs() < 1e-14, "{:e} across the slab", dot(off, n));
        assert!(norm(off) < 1e-9, "{:e} in all", norm(off));
        assert!(fit(t, r, 1e-4).is_none());
    }
}
