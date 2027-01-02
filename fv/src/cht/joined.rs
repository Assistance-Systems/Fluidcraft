// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid's temperature and the solids' as one system, in a steady run.
//!
//! Solved in turns, each with the other held ([`Cht::solve_solids`]), a solid that makes heat is slow to get
//! warm. With the fluid's wall cells held it rises only to what drives its heat Q through the first half cells,
//! Q/ΣUA above them, and then those cells are held there. So a turn goes the share h/U of the way, with h the heat
//! transfer coefficient of the whole boundary layer and U the conductance of half a cell, and the thinnest cells
//! count the most. A chip under a heat sink in a wind came e times closer in some 40 iterations. The processor
//! in a box of electronics, where the wall layers are squeezed thin in every corner, took 540, and was about two
//! thirds of the way where its run ended.
//!
//! In one system the heat finds its way through solid and boundary layer at once. Each pair of faces carries the same
//! Q = U A (T_s − T_f) as in turns, now with both temperatures unknown, so what they settle at is the same.
//! Touching solids are in it too ([`super::contact`]), and a thin wall, whose own heat balance gives its
//! temperature, goes in as the outside that the fluid sees through it. [`solve::coupled`] solves it.
//!
//! Where the temperature moves the flow, by buoyancy or by the density of a gas, the solids go only the share
//! [`PACE`] of the way in an iteration. In fluid that has not begun to move, nothing but conduction takes the heat
//! away, and a plate that ends 37 K over the air would begin at hundreds.
//!
//! A run in time keeps the turns: what a solid stores in a time step holds it far tighter than its surroundings do,
//! and the iterations within the step close the rest.

use super::{Cht, ThinWall};
use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::simple::Simple;
use crate::solve::{self, Controls, Link, Part, SolveInfo};
use crate::{ops, FvMesh, V3};

/// What the solve may leave out of balance, as a share of the heat that passes. The solids' temperature is the last to
/// come, and a residual that is small beside what the wind carries through all the cells can still be all of the heat
/// they make. With ten times as much a chip in a gas that its heat thins settled 0.3 % short of its answer.
const ENOUGH: f64 = 0.001;

/// The share of the way to their temperature that the solids go in an iteration where the temperature moves the flow. A
/// plate in still air takes as many iterations as it does in turns, one in water half as many. At twice the pace the
/// flow takes as long, and swings more.
const PACE: f64 = 0.05;

/// The solids' share of the system in the iteration under way.
pub(super) struct Joined {
    /// The heat balance of each solid's cells over the fluid's ρ c_p, m³·K/s.
    balances: Vec<LduMatrix>,
    links: Vec<Link>,
}

impl Cht {
    /// Whether the solids are solved as one system with the fluid's temperature ([the module](self)).
    pub(crate) fn joins(&self, flow: &Simple) -> bool {
        let touching = !self.thin_walls.is_empty() || self.interfaces.iter().any(|i| !i.overlap.pairs.is_empty());
        touching && self.time.is_none() && !flow.freeze.energy && flow.constraint.is_none() && flow.phase_change.is_none()
    }

    /// Put the solids and the thin walls into the fluid's energy equation `a` (of the temperature `t` with the
    /// gradient `g`, and the faces' diffusivities `gamma`), in place of the temperatures they gave the fluid's walls.
    /// [`Cht::solve_joined`] solves it.
    pub(crate) fn join(&mut self, a: &mut LduMatrix, m: &FvMesh, gamma: &[f64], t: &ScalarField, g: &[V3]) {
        let per = 1.0 / self.rho_cp;
        let own = m.mesh.owner();
        // takes out what the walls `faces` had put in; gives the cell of each, the conductance of its half cell, and the
        // change of the temperature from the cell's centre to the point under the face's
        let take_out = |a: &mut LduMatrix, faces: &[usize]| -> Vec<(usize, f64, f64)> {
            let (under, h) = self.fluid_side(m, t, g, gamma, faces);
            let one = |((&f, under), h): ((&usize, f64), f64)| {
                let c = own[f];
                let (coefficient, source) = ops::from_given(m, gamma[f], t, Some(g), f);
                a.diag[c] -= coefficient;
                a.source[c] -= source;
                (c, h, under - t.cells[c])
            };
            faces.iter().zip(under).zip(h).map(one).collect()
        };
        let grads: Vec<Vec<V3>> = self.solids.iter().map(|s| s.gradient()).collect();
        let mut first = vec![m.n_cells()];
        let mut balances: Vec<LduMatrix> = vec![];
        for (s, g) in self.solids.iter().zip(&grads) {
            let mut b = s.assemble_apart(g);
            for v in [&mut b.diag, &mut b.upper, &mut b.lower, &mut b.source] {
                v.iter_mut().for_each(|x| *x *= per);
            }
            first.push(first[first.len() - 1] + s.m.n_cells());
            balances.push(b);
        }
        let mut links: Vec<Link> = vec![];
        for it in &self.interfaces {
            let k = it.solid;
            let (s, b) = (&self.solids[k], &mut balances[k]);
            let walls = take_out(a, &it.fluid_faces);
            for &(i, j, area) in &it.overlap.pairs {
                let (c, hf, beside) = walls[i];
                let f = it.solid_faces[j];
                let hs = s.wall_conductance(f);
                if hf <= 0.0 || hs <= 0.0 {
                    continue;
                }
                // Q = U A (T_s + s_s − T_f − s_f) into the fluid, with s the change from a cell's centre to the
                // point under the face's
                let u = per * area / (1.0 / hf + 1.0 / hs);
                let (r, q) = (s.m.mesh.owner()[f], u * (s.shift(f, &grads[k]) - beside));
                a.diag[c] += u;
                a.source[c] += q;
                b.diag[r] += u;
                b.source[r] -= q;
                links.push((c as u32, (first[k] + r) as u32, u));
            }
        }
        for c in self.contacts.iter().filter(|c| c.resistance.is_finite()) {
            let [p, q] = c.solids;
            let row = |k: usize, f: usize| (self.solids[k].m.mesh.owner()[f], self.solids[k].shift(f, &grads[k]));
            for (fp, fq, ua) in c.pairs() {
                let ((rp, sp), (rq, sq)) = (row(p, fp), row(q, fq));
                let u = per * ua;
                balances[p].diag[rp] += u;
                balances[p].source[rp] -= u * (sp - sq);
                balances[q].diag[rq] += u;
                balances[q].source[rq] += u * (sp - sq);
                links.push(((first[p] + rp) as u32, (first[q] + rq) as u32, u));
            }
        }
        for w in &self.thin_walls {
            for ((c, h, beside), area) in take_out(a, &w.faces).into_iter().zip(&w.areas) {
                let (u, to, q) = w.passes(h);
                a.diag[c] += per * area * u;
                a.source[c] += per * area * (u * (to - beside) + q);
            }
        }
        self.joined = Some(Joined { balances, links });
    }

    /// Solve the fluid's energy equation `a` with the solids in it ([`Cht::join`]): the fluid's temperature into `x`, the
    /// solids' into their cells. `moves`: the temperature moves the flow. The residual is the fluid's, with the solids
    /// held, as it is where they are solved in turns.
    pub(crate) fn solve_joined(&mut self, a: &mut LduMatrix, m: &FvMesh, x: &mut [f64], c: &Controls, moves: bool) -> SolveInfo {
        let Some(Joined { mut balances, links }) = self.joined.take() else { return solve::bicgstab(a, m, x, c) };
        let n = x.len();
        let mut all = x.to_vec();
        self.solids.iter().for_each(|s| all.extend_from_slice(&s.t.cells));
        // the sum of the residuals of one part, from its first row on, with the others held, and what it is measured against
        let alone = |a: &mut LduMatrix, m: &FvMesh, from: usize, all: &[f64]| {
            let (rows, source) = (from..from + a.diag.len(), a.source.clone());
            for &(p, q, u) in &links {
                for (row, other) in [(p as usize, q), (q as usize, p)] {
                    if rows.contains(&row) {
                        a.source[row - from] += u * all[other as usize];
                    }
                }
            }
            let left: f64 = a.residual(m, &all[rows.clone()]).iter().map(|r| r.abs()).sum();
            let norm = a.norm_factor(m, &all[rows]);
            a.source = source;
            (left / norm, norm)
        };
        let (before, norm) = alone(a, m, 0, &all);
        if moves && self.solids.is_empty() {
            // (thin walls are in the fluid's own equation, which is solved as it is)
            self.found = true;
            return SolveInfo { initial_residual: before, ..solve::bicgstab(a, m, x, c) };
        }
        let mut from = n;
        for (b, s) in balances.iter_mut().zip(self.solids.iter_mut()) {
            s.residual = alone(b, &s.m, from, &all).0;
            from += s.m.n_cells();
        }
        // what the solids make and are given, or what goes through their walls, W
        let made: f64 = self.solids.iter().map(|s| (s.heat_generated() + s.heat_given()).abs()).sum();
        let heat = self.interfaces.iter().map(|i| i.heat_flow().abs()).sum::<f64>().max(made);
        let enough = if heat > 0.0 { ENOUGH * heat / (self.rho_cp * norm) } else { f64::INFINITY };
        let parts: Vec<Part> = std::iter::once((&*a, m)).chain(balances.iter().zip(&self.solids).map(|(b, s)| (b, &s.m))).collect();
        // Where only a share of what is found is kept, the solve goes on from where it got to in the iteration before.
        // From the temperatures of now it would stop as far from the answer each time, and the solids would settle there.
        let mut to = std::mem::take(&mut self.aim);
        if !moves || to.len() != all.len() {
            to.clone_from(&all);
        }
        let mut info = solve::coupled(&parts, &links, &mut to, norm, c, enough);
        if moves {
            all[n..].iter_mut().zip(&to[n..]).for_each(|(t, to)| *t += PACE * (to - *t));
            for &(f, s, u) in links.iter().filter(|l| (l.0 as usize) < n) {
                a.source[f as usize] += u * all[s as usize];
            }
            info = solve::bicgstab(a, m, x, c);
            self.aim = to;
        } else {
            x.copy_from_slice(&to[..n]);
            all = to;
        }
        let mut rest = &all[n..];
        for s in self.solids.iter_mut() {
            let (own, others) = rest.split_at(s.t.cells.len());
            s.t.cells.copy_from_slice(own);
            rest = others;
        }
        self.found = true;
        SolveInfo { initial_residual: before, ..info }
    }
}

impl ThinWall {
    /// What a face passes the fluid by the wall's own heat balance, u (T_o − T) + q (W/m²), where T is the fluid's temperature
    /// behind a half cell of conductance `h`: as (u, T_o, q).
    fn passes(&self, h: f64) -> (f64, f64, f64) {
        let half = 2.0 * self.conductivity / self.thickness;
        let inner = if h > 0.0 { 1.0 / (1.0 / h + 1.0 / half) } else { 0.0 };
        let (outer, to, given) = self.outside();
        if inner + outer <= 0.0 {
            return (0.0, to, 0.0);
        }
        let share = inner / (inner + outer);
        (share * outer, to, share * (self.source * self.thickness + given))
    }
}
