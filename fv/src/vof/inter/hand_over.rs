// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where the held cells of an overset case take their pressure from.
//!
//! p_rgh jumps at the surface and p has a kink there, so neither is interpolated as it is. A receptor and its
//! donors are read as cells of still water with one level: what a cell's p_rgh is above the value it has there
//! is interpolated, and the receptor's own still-water value is added back. Water at rest is then at rest in
//! both meshes, whatever the donors' weights are.
//!
//! All of it is linear in the pressure while the water stays where it is, so [`HandOver`] is made once in a time
//! step, after the water has moved. The pressure equation then solves the meshes as one with it
//! ([`crate::solve::joined`]).

use super::{height_axis, surface_level, TwoPhase};
use crate::constraint::CellConstraint;
use fluidcraft_mesh::geom::{dot, norm};
use rayon::prelude::*;
use std::ops::Range;

/// The pressure of the held cells from that of their donors, for the water where it is now.
pub(crate) struct HandOver {
    /// Donors come before the cells that take from them.
    cells: Vec<Receptor>,
    /// How many of `cells` follow the solved ones. The others take from each other in a ring and keep what
    /// they have until the end of the solve.
    following: usize,
    donors: Vec<(usize, f64)>,
}

struct Receptor {
    cell: usize,
    /// Where its donors are in [`HandOver::donors`].
    donors: Range<usize>,
    /// Its value in still water above the mean of theirs.
    still: f64,
}

/// A held cell, its donors with their weights, and what it stands above them in still water.
type Row = (usize, Vec<(usize, f64)>, f64);

impl HandOver {
    /// `rows` in any order, `n` the cells of the mesh.
    fn new(mut rows: Vec<Row>, n: usize) -> HandOver {
        let mut to_come = vec![false; n];
        rows.iter().for_each(|r| to_come[r.0] = true);
        let mut out = HandOver { cells: Vec::with_capacity(rows.len()), following: 0, donors: Vec::new() };
        loop {
            let (ready, rest): (Vec<_>, Vec<_>) = rows.into_iter().partition(|(_, donors, _)| donors.iter().all(|(d, _)| !to_come[*d]));
            let stuck = ready.is_empty();
            for (cell, donors, still) in if stuck { &rest } else { &ready } {
                to_come[*cell] = false;
                let start = out.donors.len();
                out.donors.extend(donors);
                out.cells.push(Receptor { cell: *cell, donors: start..out.donors.len(), still: *still });
            }
            if stuck {
                return out;
            }
            out.following = out.cells.len();
            rows = rest;
        }
    }

    fn mean(&self, r: &Receptor, p: &[f64]) -> f64 {
        self.donors[r.donors.clone()].iter().map(|(d, w)| w * p[*d]).sum()
    }

    /// The held cells of the pressure `p`.
    pub fn set(&self, p: &mut [f64]) {
        self.cells.iter().for_each(|r| p[r.cell] = self.mean(r, p) + r.still);
    }

    /// The held cells of a change `p` of the pressure.
    pub fn follow(&self, p: &mut [f64]) {
        self.cells[..self.following].iter().for_each(|r| p[r.cell] = self.mean(r, p));
    }
}

impl TwoPhase {
    /// How the held cells of `c` take their pressure for the water where it is now; `None` where `c` does not tell
    /// its donors.
    pub(super) fn hand_over(&self, c: &dyn CellConstraint) -> Option<HandOver> {
        let mut found: Vec<(usize, Vec<(usize, f64)>)> = Vec::new();
        if !c.visit_stencils(&mut |r, donors| found.push((r, donors.to_vec()))) {
            return None;
        }
        let columns = if self.level_gravity() { Vec::new() } else { self.columns() };
        let rows = found
            .into_par_iter()
            .with_min_len(8)
            .map(|(r, donors)| {
                let group: Vec<usize> = donors.iter().map(|d| d.0).chain([r]).collect();
                let mean = |still: &dyn Fn(usize) -> f64| donors.iter().map(|(d, w)| w * still(*d)).sum::<f64>();
                let above = if self.level_gravity() {
                    self.stencil_level(&group).map_or(0.0, |l| {
                        let still = |k: usize| self.level_potential(k, dot(self.m.mesh.cell_centres()[k], height_axis(self.settings.gravity)), l);
                        still(r) - mean(&still)
                    })
                } else {
                    let level = |k: usize| columns[k].0 + columns[k].2 * (columns[k].1 - columns[k].0);
                    let l = surface_level(&columns, group.iter().copied()).unwrap_or_else(|| level(r));
                    let air = level(r) > l;
                    self.still_column(columns[r], l, air) - mean(&|d| self.still_column(columns[d], l, l > level(d)))
                };
                (r, donors, above)
            })
            .collect();
        Some(HandOver::new(rows, self.m.n_cells()))
    }

    /// p_rgh of a cell read as a column of still water (its lowest and highest point and α, as [`TwoPhase::columns`]
    /// has them) that belongs to a surface at the height `l`, above the pressure there: p(l') + ρ_w g l' −
    /// g lo (ρ_w − ρ_a)(1 − α) with l' = lo + α (hi − lo), its own level. Between the two levels is `air` or water, and
    /// in a cell of one fluid that fluid.
    fn still_column(&self, (lo, hi, a): (f64, f64, f64), l: f64, air: bool) -> f64 {
        let ph = self.settings.phases;
        let g = norm(self.settings.gravity);
        let own = lo + a * (hi - lo);
        let between = match a {
            a if a >= 1.0 - 1e-6 => ph.rho_water,
            a if a <= 1e-6 || air => ph.rho_air,
            _ => ph.rho_water,
        };
        g * (ph.rho_water * own - lo * (ph.rho_water - ph.rho_air) * (1.0 - a) + between * (l - own))
    }
}
