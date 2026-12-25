// SPDX-License-Identifier: AGPL-3.0-or-later
//! Face fluxes made divergence free on the cells solved now. The α transport needs that to stay bounded (a jump
//! of Δv over a cell of size h would put α up to 1 + Δv Δt / h). Only the fluxes are corrected, by a potential φ
//! that is 0 in held cells and where the pressure is fixed, with the weight 1/ρ (the air gives way).
//!
//! With held cells (overset) it also makes the hand-over conservative: each connected
//! group of held cells (the cut-out and interpolated cells under a body mesh, the outer
//! fringe of the body mesh) holds a fixed volume of fluid, so the net flux from the solved
//! cells into it, relative to the moving faces, must be zero. Interpolated pressures do not
//! give that by themselves; the water the difference carries into the hand-over would be
//! lost (the free surface sinks). One constant potential per group, on top of φ = 0, is
//! chosen so that every group's net flux vanishes.

use super::TwoPhase;
use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::solve::{self, Controls};
use crate::{ops, par, FvMesh};

/// What a potential was found for: the flux (1, 2 … as they came) and the pass, or 0 and the group.
type For = (usize, usize);
/// The potentials that made the fluxes of a step divergence free.
pub(super) type Found = Vec<(For, Vec<f64>)>;

/// What makes fluxes divergence free on the cells solved now, with the densities they have now.
pub(super) struct Projection {
    /// 1/ρ on the faces.
    ease: Vec<f64>,
    frozen: Option<Vec<bool>>,
    groups: Vec<Option<usize>>,
    /// The flux that a potential of 1 on one group makes, for each group. It is the same for every flux of a step.
    answers: Vec<Vec<f64>>,
    fluxes: usize,
    /// The potentials found, and those of the try before: when a step is done again for a new place of the body,
    /// it starts from them.
    pub found: Found,
    before: Found,
}

impl TwoPhase {
    /// `before` are the potentials found when this step was tried for another place of the body.
    pub(super) fn projection(&self, before: Found) -> Projection {
        let m = &self.m;
        let inv_rho: Vec<f64> = self.rho.iter().map(|r| 1.0 / r).collect();
        let mut ease = ops::interpolate(m, &inv_rho);
        for f in m.n_internal()..m.mesh.n_faces() {
            ease[f] = inv_rho[m.mesh.owner()[f]];
        }
        let frozen = self.constraint.as_ref().map(|c| c.frozen().to_vec());
        let groups = frozen.as_ref().map(|fr| frozen_groups(m, fr)).unwrap_or_default();
        Projection { ease, frozen, groups, answers: Vec::new(), fluxes: 0, found: Found::new(), before }
    }
}

impl Projection {
    /// What may be left of a flux that should be nothing, as a share of the flux through all faces.
    const REST: f64 = 1e-12;

    /// Does nothing to a flux that is divergence free already.
    pub fn apply(&mut self, s: &TwoPhase, flux: &mut [f64]) {
        let m = &s.m;
        let rest = Self::REST * (flux.iter().map(|f| f.abs()).sum::<f64>() + 1e-300);
        let zero = vec![0.0; flux.len()];
        self.fluxes += 1;
        // The answers of the groups are known to fewer digits than the flux needs. The next pass takes what they leave.
        for pass in 0..3 {
            let mut div = ops::divergence(m, flux);
            if let Some(fr) = &self.frozen {
                div.iter_mut().zip(fr).filter(|(_, held)| **held).for_each(|(d, _)| *d = 0.0);
            }
            let closed = |q: &[f64]| q.iter().all(|q| q.abs() < rest);
            let left: f64 = div.iter().map(|d| d.abs()).sum();
            if left < rest && closed(&hand_over_flux(m, &self.groups, flux, &s.mesh_flux)) {
                break;
            }
            if left >= rest {
                let mut phi = no_potential(&s.p_rgh);
                let mut a = ops::laplacian(m, &self.ease, &phi, None);
                a.source.iter_mut().zip(&div).for_each(|(b, d)| *b -= d);
                match &self.frozen {
                    Some(fr) => a.freeze(m, fr, &phi.cells),
                    None if !s.pressure_fixed => a.diag[0] *= 2.0,
                    None => {}
                }
                self.solve((self.fluxes, pass), a, m, &mut phi, 0.5 * rest);
                let made = ops::laplacian_flux(m, &self.ease, &phi, None);
                flux.iter_mut().zip(&made).for_each(|(x, d)| *x -= d);
            }
            let q = hand_over_flux(m, &self.groups, flux, &s.mesh_flux);
            if !closed(&q) {
                // The combination of the groups' potentials that cancels the imbalance:
                // q_h − Σ_g c_g Q_h(answer_g) = 0 (no mesh flux in the answers).
                self.ask_the_groups(m, &s.p_rgh);
                let r: Vec<Vec<f64>> = self.answers.iter().map(|x| hand_over_flux(m, &self.groups, x, &zero)).collect();
                let mat = (0..r.len()).map(|h| r.iter().map(|q| q[h]).collect()).collect();
                for (c, made) in solve_small(mat, q).iter().zip(&self.answers) {
                    flux.iter_mut().zip(made).for_each(|(x, d)| *x -= c * d);
                }
            }
        }
        for &k in &s.overset_patches {
            for f in m.mesh.patches()[k].faces() {
                flux[f] = s.mesh_flux[f];
            }
        }
    }

    /// `like` has the boundary conditions of the potentials.
    fn ask_the_groups(&mut self, m: &FvMesh, like: &ScalarField) {
        if !self.answers.is_empty() {
            return;
        }
        for g in 0..self.groups.iter().copied().flatten().max().map_or(0, |g| g + 1) {
            let mut psi = no_potential(like);
            psi.cells.iter_mut().zip(&self.groups).filter(|(_, k)| **k == Some(g)).for_each(|(x, _)| *x = 1.0);
            let mut a = ops::laplacian(m, &self.ease, &psi, None);
            a.source.fill(0.0);
            let held = self.frozen.as_deref().unwrap_or(&[]);
            a.freeze(m, held, &psi.cells);
            let seam: f64 = a.source.iter().zip(held).filter(|(_, held)| !**held).map(|(b, _)| b.abs()).sum();
            self.solve((0, g), a, m, &mut psi, 1e-10 * seam);
            self.answers.push(ops::laplacian_flux(m, &self.ease, &psi, None));
        }
    }

    /// Solve `a` for the potential `phi`, which has its values in the held cells. `rest` is what may be left of
    /// the equations, all cells together.
    fn solve(&mut self, what: For, mut a: LduMatrix, m: &FvMesh, phi: &mut ScalarField, rest: f64) {
        if let Some((_, b)) = self.before.iter().find(|b| b.0 == what) {
            let held = self.frozen.as_deref();
            par::update(&mut phi.cells, |c, x| if held.is_some_and(|h| h[c]) { x } else { b[c] });
        }
        a.source = a.residual(m, &phi.cells);
        let left: f64 = a.source.iter().map(|b| b.abs()).sum();
        if left > rest {
            let mut change = vec![0.0; phi.cells.len()];
            solve::pcg(&a, m, &mut change, &Controls { tolerance: (rest / left).max(1e-14), rel_tol: 0.0, max_iter: 5000 });
            phi.cells.iter_mut().zip(&change).for_each(|(x, d)| *x += d);
        }
        phi.update_boundary(m, None);
        self.found.push((what, phi.cells.clone()));
    }
}

/// A potential of 0 everywhere with the boundary conditions of `like`.
fn no_potential(like: &ScalarField) -> ScalarField {
    let mut phi = like.clone();
    phi.cells.fill(0.0);
    phi.boundary.fill(0.0);
    phi
}

/// Connected groups of held cells (through internal faces), `None` for solved cells.
fn frozen_groups(m: &FvMesh, frozen: &[bool]) -> Vec<Option<usize>> {
    let n = frozen.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let mut touches = vec![false; n];
    for f in 0..m.n_internal() {
        let (o, k) = (own[f], nb[f]);
        match (frozen[o], frozen[k]) {
            (true, true) => {
                adj[o].push(k);
                adj[k].push(o);
            }
            (true, false) => touches[o] = true,
            (false, true) => touches[k] = true,
            _ => {}
        }
    }
    let mut group = vec![None; n];
    let mut next = 0;
    for start in 0..n {
        if !frozen[start] || group[start].is_some() {
            continue;
        }
        let mut stack = vec![start];
        let mut members = vec![start];
        group[start] = Some(next);
        while let Some(c) = stack.pop() {
            for &k in &adj[c] {
                if group[k].is_none() {
                    group[k] = Some(next);
                    stack.push(k);
                    members.push(k);
                }
            }
        }
        // a group no solved cell touches takes no part
        if members.iter().any(|&c| touches[c]) {
            next += 1;
        } else {
            for c in members {
                group[c] = None;
            }
        }
    }
    group
}

/// Net flux, relative to the moving faces, from the solved cells into each group of held cells.
fn hand_over_flux(
    m: &FvMesh,
    groups: &[Option<usize>],
    flux: &[f64],
    mesh_flux: &[f64],
) -> Vec<f64> {
    let ng = groups.iter().copied().flatten().max().map_or(0, |g| g + 1);
    let mut q = vec![0.0; ng];
    if ng == 0 {
        return q;
    }
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    for f in 0..m.n_internal() {
        let rel = flux[f] - mesh_flux.get(f).copied().unwrap_or(0.0);
        match (groups[own[f]], groups[nb[f]]) {
            (None, Some(g)) => q[g] += rel,
            (Some(g), None) => q[g] -= rel,
            _ => {}
        }
    }
    q
}

/// Solve a small dense system by Gaussian elimination with partial pivoting; a direction
/// without a pivot (a singular system, e.g. no fixed pressure anywhere) gets 0.
fn solve_small(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    let scale = a
        .iter()
        .flatten()
        .fold(0.0f64, |m, x| m.max(x.abs()))
        .max(1e-300);
    let mut piv = vec![usize::MAX; n];
    let mut row = 0;
    for col in 0..n {
        let Some(p) = (row..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs())) else {
            break;
        };
        if a[p][col].abs() < 1e-10 * scale {
            continue;
        }
        a.swap(row, p);
        b.swap(row, p);
        for i in 0..n {
            if i != row {
                let f = a[i][col] / a[row][col];
                if f != 0.0 {
                    for j in col..n {
                        a[i][j] -= f * a[row][j];
                    }
                    b[i] -= f * b[row];
                }
            }
        }
        piv[col] = row;
        row += 1;
    }
    (0..n)
        .map(|col| {
            if piv[col] == usize::MAX {
                0.0
            } else {
                b[piv[col]] / a[piv[col]][col]
            }
        })
        .collect()
}
