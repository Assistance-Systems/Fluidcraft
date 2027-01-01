// SPDX-License-Identifier: AGPL-3.0-or-later
//! The friction inside thick phases, taken to its end within the time step.
//!
//! The correctors of [`TwoFluid::step`] bring friction one cell further each, and in the long steps of a thick liquid they
//! leave much of it out ([`crate::thick`]): bubbles in glycerol rose 35 % too short a way in their first second. Where
//! it counts ([`TwoFluid::thick`]) the step ends with [`TwoFluid::finish_friction`], as with a free surface
//! (`vof::inter::friction` says why it is done this way):
//!
//! 1. what the friction and the convection of the last corrector's velocities still change in them, all of it: the momentum
//!    equations of the thick phase with their whole matrix. Drag ties the other phase to it, and in each cell that phase follows as
//!    far as the drag takes it (the 2×2 system of the correctors), so one equation for each component does for both. Where both
//!    phases are thick the second one's friction follows in the same way.
//! 2. what those changes have of a source is taken out of them and of the fluxes, by a potential ψ whose force moves the
//!    phases as they answer a force that is the same everywhere, by the same equations. ψ is added to the pressure.
//!
//! While the pressure is made, it answers 1 + λ times too strongly to what the mean of two cells' velocities has of a source though the
//! flux through the face between them has none ([`crate::thick`] says what λ is). In thin cells that grew from step to step.
//! So the neighbours' share of the velocities on a face, and on an outlet, comes from the fluxes themselves ([`TwoFluid::neighbours_keep`]).
//!
//! A slip plane takes part too. The correctors have one diagonal for the three components of a phase's velocity, and what the plane
//! has of friction for the one along its normal they give back to the others with the velocity of before ([`super::operator_conditions`]).
//! Here each component has its own.

use super::{neighbours_give, Operator, PatchBc, TwoFluid, PRESSURE};
use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::solve::{self, Controls};
use crate::thick::{thick_from, FRICTION_LEFT_OUT};
use crate::{grad, par, FvMesh, V3};
use fluidcraft_case::eulerian::Pair;
use fluidcraft_mesh::geom::dot;

/// How far the momentum equations of the changes are solved.
const TOLERANCE: Controls = Controls { tolerance: 1e-12, rel_tol: 1e-4, max_iter: 1000 };

/// What a corrector has made, for the end of the step, by phase (the continuous one first).
pub(super) struct Made {
    /// The momentum operators, per unit mass.
    pub ops: [Operator; 2],
    /// Drag and added mass: how much of the other phase's velocity a cell's equation has, m³/s.
    pub tie: [Vec<f64>; 2],
    /// The fractions the equations were divided by.
    pub alpha: [Vec<f64>; 2],
    pub rho: [Vec<f64>; 2],
    /// How the velocities answered the pressure's force in the corrector.
    pub answered: [Vec<f64>; 2],
    /// The velocities the corrector began with.
    pub before: [[Vec<f64>; 3]; 2],
    /// The dispersed phase's fraction on the faces.
    pub alpha_f: Vec<f64>,
    /// What [`TwoFluid::neighbours_keep`] gave it.
    pub kept: Vec<[f64; 2]>,
}

/// Which of the phases of `pair` (continuous, dispersed) are so thick that a step of `dt` leaves out too much of their friction, with
/// [`TwoFluid::thick_rule`] and the `volumes` of the phases (dispersed, continuous). A phase that fills no more of the domain than the
/// correctors may leave out of the friction does not count.
pub(crate) fn thick_phases(pair: &Pair, dt: f64, thick_from: f64, (d, c): (f64, f64)) -> [bool; 2] {
    [(pair.mu_c / pair.rho_c, c), (pair.mu_d / pair.rho_d, d)].map(|(nu, volume)| nu * dt > thick_from && volume > FRICTION_LEFT_OUT * (c + d))
}

/// Whether face `f` lies on a boundary that holds the pressure.
fn outlet(m: &FvMesh, bcs: &[PatchBc], f: usize) -> bool {
    let ni = m.n_internal();
    f >= ni && matches!(bcs[m.face_patch[f - ni]], PatchBc::Outlet { .. })
}

impl TwoFluid {
    /// How many correctors bring friction further in a step, and the kinematic viscosity times the time step, m², over which they
    /// leave out too much of it.
    pub(crate) fn thick_rule(&self) -> (usize, f64) {
        let passes = self.settings.correctors.max(1);
        if self.thick_from.0 == passes {
            return self.thick_from;
        }
        let ni = self.m.n_internal();
        let late = |f: usize| f >= ni && self.bcs[self.m.face_patch[f - ni]] == PatchBc::Slip;
        (passes, thick_from(&self.m, passes, &late))
    }

    /// Which of the phases (continuous, dispersed) are thick in a step of `dt` (see [`thick_phases`]).
    pub(super) fn thick(&mut self, dt: f64) -> [bool; 2] {
        self.thick_from = self.thick_rule();
        thick_phases(&self.settings.pair, dt, self.thick_from.1, self.volumes())
    }

    /// What the volume through every face between two cells is off the mean of theirs, and the slip through it off the mean of theirs; through an
    /// outlet, off those of its cell.
    pub(super) fn off_the_mean(&self) -> Vec<[f64; 2]> {
        let m = &self.m;
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let sf = m.mesh.face_areas();
        par::map(m.mesh.n_faces(), |f| {
            let has = |c: usize| {
                let [uc, ud] = [self.uc_at(c), self.ud_at(c)].map(|u| dot(u, sf[f]));
                [(1.0 - self.alpha[c]) * uc + self.alpha[c] * ud, ud - uc]
            };
            let mean = if f < ni {
                let (a, b, w) = (has(own[f]), has(nb[f]), m.weight[f]);
                [0, 1].map(|j: usize| w * a[j] + (1.0 - w) * b[j])
            } else if outlet(m, &self.bcs, f) {
                has(own[f])
            } else {
                return [0.0; 2];
            };
            [self.flux[f] - mean[0], self.phi_d[f] - self.phi_c[f] - mean[1]]
        })
    }

    /// Of what the fluxes were `off` the mean of the cells, the share that is their neighbours' by the momentum operators `ops` and
    /// the `tie` between the phases: the volume and the slip through every face.
    pub(super) fn neighbours_keep(&self, ops: [&Operator; 2], tie: &[Vec<f64>; 2], alpha_f: &[f64], off: &[[f64; 2]]) -> Vec<[f64; 2]> {
        let m = &self.m;
        let (own, nb, ni) = (m.mesh.owner(), m.mesh.neighbour(), m.n_internal());
        let sf = m.mesh.face_areas();
        // what the neighbours give each phase in a cell, and what a plane gives back that the component does not feel
        let near: [Vec<f64>; 2] = ops.map(|o| {
            par::map(m.n_cells(), |c| {
                let all: f64 = m.mesh.cell_faces(c).iter().filter(|f| **f < ni).map(|&f| if own[f] == c { o.upper[f] } else { o.lower[f] }).sum();
                (-all).max(0.0)
            })
        });
        // the share of each phase's velocity towards face `f` that comes from the neighbours of each phase
        let shares = |f: usize, c: usize| {
            let given = [0, 1].map(|k: usize| {
                let back = ops[k].spare.as_ref().map_or(0.0, |s| (0..3).map(|i| s[i][c] * sf[f][i] * sf[f][i]).sum::<f64>() / dot(sf[f], sf[f]));
                near[k][c] + back
            });
            let (e, b) = ([ops[0].e[c], ops[1].e[c]], [tie[0][c], tie[1][c]]);
            let det = b[0] * e[1] + e[0] * b[1] + e[0] * e[1];
            [[(e[1] + b[1]) * given[0] / det, b[0] * given[1] / det], [b[1] * given[0] / det, (e[0] + b[0]) * given[1] / det]]
        };
        par::map(m.mesh.n_faces(), |f| {
            if f >= ni && !outlet(m, &self.bcs, f) {
                return [0.0; 2];
            }
            let a = shares(f, own[f]);
            let (b, w) = if f < ni { (shares(f, nb[f]), m.weight[f]) } else { (a, 1.0) };
            let [volume, slip] = off[f];
            let af = alpha_f[f];
            let phase = [volume - af * slip, volume + (1.0 - af) * slip];
            let [c, d] = [0, 1].map(|k: usize| (0..2).map(|l| (w * a[k][l] + (1.0 - w) * b[k][l]) * phase[l]).sum::<f64>());
            [(1.0 - af) * c + af * d, d - c]
        })
    }

    /// The end of a step of `dt` in which the phases of `thick` are thick (see [`self`]).
    pub(super) fn finish_friction(&mut self, dt: f64, made: &Made, thick: [bool; 2]) {
        let m = &self.m;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let (sf, vol) = (m.mesh.face_areas(), m.mesh.cell_volumes());
        let (n, ni, nf) = (m.n_cells(), m.n_internal(), m.mesh.n_faces());
        let ops = &made.ops;
        let own_diag = |k: usize, i: usize, c: usize| ops[k].e[c] - ops[k].spare.as_ref().map_or(0.0, |s| s[i][c]);
        let whole = |k: usize, i: usize, c: usize| own_diag(k, i, c) + made.tie[k][c];
        // What component `i` of both phases gains when their equations are given `push`, friction as far as it goes. The first
        // thick phase goes with the other one following it cell by cell; what a second one's neighbours then have, it takes along
        // in the same way.
        let answer = |i: usize, push: [Vec<f64>; 2]| -> [Vec<f64>; 2] {
            let mut out: [Vec<f64>; 2] = [0, 1].map(|k: usize| if thick[k] && !(k == 1 && thick[0]) { vec![0.0; n] } else { par::map(n, |c| push[k][c] / whole(k, i, c)) });
            for k in (0..2).filter(|&k| thick[k]) {
                let l = 1 - k;
                let rest = if k == 1 && thick[0] { neighbours_give(m, &ops[k], &out[k]) } else { par::map(n, |c| push[k][c] + made.tie[k][c] / whole(l, i, c) * push[l][c]) };
                // (times the phase's fraction: friction then takes from one cell what it gives the other, also where the phase ends)
                let part = &made.alpha[k];
                let a = LduMatrix {
                    diag: par::map(n, |c| part[c] * (own_diag(k, i, c) + made.tie[k][c] * own_diag(l, i, c) / whole(l, i, c))),
                    upper: par::map(ni, |f| part[own[f]] * ops[k].upper[f]),
                    lower: par::map(ni, |f| part[nb[f]] * ops[k].lower[f]),
                    source: par::map(n, |c| part[c] * rest[c]),
                };
                let mut x = vec![0.0; n];
                solve::bicgstab(&a, m, &mut x, &TOLERANCE);
                par::update(&mut out[k], |c, v| v + x[c]);
                par::update(&mut out[l], |c, v| v + made.tie[l][c] / whole(l, i, c) * x[c]);
            }
            out
        };
        // 1. the changes of the velocities
        let gain: [[Vec<f64>; 2]; 3] = [0, 1, 2].map(|i: usize| {
            let left = [&self.uc[i].cells, &self.ud[i].cells];
            let late = [0, 1].map(|k: usize| {
                let since: Vec<f64> = par::map(n, |c| left[k][c] - made.before[k][i][c]);
                let mut push = neighbours_give(m, &ops[k], &since);
                if let Some(s) = &ops[k].spare {
                    par::update(&mut push, |c, x| x + s[i][c] * since[c]);
                }
                push
            });
            answer(i, late)
        });
        // and the answer to a force that is the same everywhere: no cell moves less easily than with its neighbours held still
        let each = if ops.iter().any(|o| o.spare.is_some()) { 3 } else { 1 };
        let w: Vec<[Vec<f64>; 2]> = (0..each)
            .map(|i| {
                let mut w = answer(i, [0, 1].map(|k: usize| par::map(n, |c| vol[c] / made.rho[k][c])));
                for (w, alone) in w.iter_mut().zip(&made.answered) {
                    par::update(w, |c, x| x.max(alone[c]));
                }
                w
            })
            .collect();
        // 2. the volume that the changes take through the faces, and the potential that takes its sources out. The two phases go
        // through a face as in the correctors: the mean volume of the two cells, and the mean slip by the face's own fraction.
        let lerp = |t: f64, a: f64, b: f64| t * a + (1.0 - t) * b;
        let mixed = |c: usize, uc: f64, ud: f64| (1.0 - self.alpha[c]) * uc + self.alpha[c] * ud;
        let through = |f: usize, k: usize, c: usize| (0..3).map(|i| gain[i][k][c] * sf[f][i]).sum::<f64>();
        let ease = |f: usize, k: usize, c: usize| match each {
            1 => w[0][k][c],
            _ => (0..3).map(|i| w[i][k][c] * sf[f][i] * sf[f][i]).sum::<f64>() / dot(sf[f], sf[f]),
        };
        let coef: Vec<f64> = par::map(nf, |f| dot(sf[f], sf[f]) / crate::ops::diffusion_ds(m.delta[f], sf[f]));
        let outlet = |f: usize| outlet(m, &self.bcs, f);
        // (volume and slip through every face, and how easily the potential moves each)
        let faces: Vec<[f64; 4]> = par::map(nf, |f| {
            let p = own[f];
            let cell = |c: usize| {
                let (v, e) = ([through(f, 0, c), through(f, 1, c)], [ease(f, 0, c), ease(f, 1, c)]);
                [mixed(c, v[0], v[1]), v[1] - v[0], mixed(c, e[0], e[1]), e[1] - e[0]]
            };
            let [v, s, d, d_slip] = if f < ni {
                let (a, b, t) = (cell(p), cell(nb[f]), m.weight[f]);
                [0, 1, 2, 3].map(|j| lerp(t, a[j], b[j]))
            } else if outlet(f) {
                cell(p)
            } else {
                return [0.0; 4];
            };
            let [volume, slip] = made.kept[f];
            [v - volume, s - slip, d, d_slip]
        });
        let mut psi = ScalarField { cells: vec![0.0; n], boundary: vec![0.0; nf - ni], ..self.p.clone() };
        let mut a = LduMatrix::zeros(m);
        for f in 0..nf {
            let p = own[f];
            let [volume, _, d, _] = faces[f];
            let gamma = d * coef[f];
            a.diag[p] += gamma;
            a.source[p] -= volume;
            if f < ni {
                let q = nb[f];
                a.diag[q] += gamma;
                a.source[q] += volume;
                a.upper[f] -= gamma;
                a.lower[f] -= gamma;
            }
        }
        if let Some(gas) = self.gas.as_ref().filter(|g| g.p_used.len() == n) {
            // a gas gives way to the pressure
            par::update(&mut a.diag, |c, x| x + gas.compress[c] * vol[c] / dt);
        }
        if !self.fixed_pressure {
            a.diag[self.held_cell()] *= 2.0;
        }
        solve::pcg(&a, m, &mut psi.cells, &PRESSURE);
        for f in (0..nf).filter(|&f| f < ni || outlet(f)) {
            let [volume, slip, d, d_slip] = faces[f];
            let af = made.alpha_f[f];
            let dp = (if f < ni { psi.cells[nb[f]] } else { 0.0 } - psi.cells[own[f]]) * coef[f];
            self.phi_c[f] += volume - af * slip - (d - af * d_slip) * dp;
            self.phi_d[f] += volume + (1.0 - af) * slip - (d + (1.0 - af) * d_slip) * dp;
            self.flux[f] = (1.0 - af) * self.phi_c[f] + af * self.phi_d[f];
        }
        // on a boundary that lets nothing more through, the potential that holds back what the changes have towards it
        for f in (ni..nf).filter(|&f| !outlet(f)) {
            let p = own[f];
            let empty = self.bcs[m.face_patch[f - ni]] == PatchBc::Empty;
            let push = if empty { 0.0 } else { mixed(p, through(f, 0, p), through(f, 1, p)) / (mixed(p, ease(f, 0, p), ease(f, 1, p)) * coef[f]) };
            psi.boundary[f - ni] = psi.cells[p] + push;
        }
        let net: Vec<V3> = grad::least_squares(m, &psi);
        for i in 0..3 {
            let w = &w[i.min(each - 1)];
            par::update(&mut self.uc[i].cells, |c, x| x + gain[i][0][c] - w[0][c] * net[c][i]);
            par::update(&mut self.ud[i].cells, |c, x| x + gain[i][1][c] - w[1][c] * net[c][i]);
        }
        for u in self.uc.iter_mut().chain(self.ud.iter_mut()) {
            u.update_boundary(m, None);
        }
        par::update(&mut self.p.cells, |c, p| p + psi.cells[c]);
        par::update(&mut self.p.boundary, |b, p| p + psi.boundary[b]);
    }
}
