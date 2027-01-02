// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow over time: what the velocity and the pressure are in the mean in every cell, how far they swing about it, and the same for what
//! the fluid carries.
//!
//! A run on the lattice shows the eddies come and go, and a picture of it is one moment. What somebody who stands on a square meets over
//! minutes, what holds a wall in the wind and what a measurement tells is the mean, and how far the flow swings about it.
//!
//! Every so many steps the run looks at the flow. With the look that has the number n each value x goes into its mean x̄, and what two of
//! them are off their means into a sum M (Welford 1962; West 1979 for a pair):
//!
//! ```text
//!     δ = x − x̄,   x̄ ← x̄ + δ/n,   M ← M + (n − 1)/n · δ_x δ_y
//! ```
//!
//! M/n is how the two swing together. Small swings about a fast stream keep their digits that way, which a sum of squares would lose.
//!
//! The mean goes over the steps from the first look on, and all levels of a grid look at the same moments. A velocity and a density have the
//! same size on every level, so a cell of a finer box that has moved takes over what the cell had that it is in.
//!
//! * B. P. Welford (1962), Note on a method for calculating corrected sums of squares and products. *Technometrics* 4, 419–420.
//! * D. H. D. West (1979), Updating mean and variance estimates: an improved method. *Commun. ACM* 22, 532–535.

use super::{is_solid, Solver};
use crate::geometry::V3;
use crate::refine::Refined;
use rayon::prelude::*;

/// The numbers that a cell has of the flow alone: the means of the velocity along x, y and z and of the density over 1, and the sums of
/// [`PAIRS`]. After them come two for each thing that the fluid carries: its mean, and the sum of the squares of what it is off that.
pub(crate) const OF_THE_FLOW: usize = 11;

/// Which two of the first four go together into each of the seven sums: xx, yy, zz, xy, xz and yz of the velocity, and the density with
/// itself.
pub(crate) const PAIRS: [(usize, usize); 7] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2), (3, 3)];

/// When a run looks at the flow.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Looks {
    /// After which step of the coarsest grid it does so first.
    pub from: usize,
    /// How many steps there are from one look to the next. 0: it never does.
    pub every: usize,
}

impl Looks {
    /// Whether there is one after `step` steps.
    pub fn after(&self, step: usize) -> bool {
        self.every > 0 && step >= self.from && (step - self.from).is_multiple_of(self.every)
    }
}

/// The means in the cells of one grid.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Means {
    /// When there is a look at the flow. The steps are those of the coarsest grid of the run.
    pub when: Looks,
    /// How many looks are in them, and after which step the first of those was.
    pub looks: u64,
    pub since: usize,
    /// Whether the cells that a chunk brings back from the graphics card have theirs with them ([`crate::sim::Sim::tell_means`]).
    pub told: bool,
    /// How many numbers a cell has.
    pub each: usize,
    /// Those of one cell after the other. Empty: the grid keeps no means.
    pub sums: Vec<f32>,
}

/// What the flow of a cell is in the mean, and how it swings about that, in lattice units.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Mean {
    pub velocity: [f64; 3],
    pub density: f64,
    /// The mean of the products of what the velocity is off its mean along two axes: xx, yy, zz, xy, xz and yz.
    pub swings: [f64; 6],
    /// The mean square of what the density is off its mean.
    pub density_swings: f64,
}

/// A field of the flow over time: what the velocity and the pressure are in the mean, or how they swing about it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OverTime {
    Velocity,
    Pressure,
    /// How far the velocity swings about its mean along x, y and z (root mean square).
    VelocitySwing,
    /// How the swings along two axes go together: the mean of u'v', u'w' and v'w'.
    Stress,
    /// The energy of the swings, ½ (u'u' + v'v' + w'w').
    Energy,
    /// How far the pressure swings about its mean (root mean square).
    PressureSwing,
}

impl OverTime {
    pub const ALL: [OverTime; 6] = [OverTime::Velocity, OverTime::Pressure, OverTime::VelocitySwing, OverTime::Stress, OverTime::Energy, OverTime::PressureSwing];

    /// What it is called, as in the finite volumes (`fluidcraft_fv::stats`), and its unit.
    pub fn name(self) -> (&'static str, &'static str) {
        match self {
            OverTime::Velocity => ("Mean velocity", "m/s"),
            OverTime::Pressure => ("Mean pressure", "Pa"),
            OverTime::VelocitySwing => ("Velocity RMS", "m/s"),
            OverTime::Stress => ("Reynolds shear stresses (u'v', u'w', v'w')", "m²/s²"),
            OverTime::Energy => ("Resolved turbulent kinetic energy", "m²/s²"),
            OverTime::PressureSwing => ("Pressure RMS", "Pa"),
        }
    }

    /// Whether it has a value for each axis. Otherwise it has one, the first of [`OverTime::of`].
    pub fn is_vector(self) -> bool {
        matches!(self, OverTime::Velocity | OverTime::VelocitySwing | OverTime::Stress)
    }

    /// That of a cell with the mean `m`, whose velocities are in 1/`to_speed` m/s, in a fluid of the density `rho`, kg/m³.
    pub fn of(self, m: &Mean, to_speed: f64, rho: f64) -> [f64; 3] {
        let (square, pressure) = (to_speed * to_speed, rho * to_speed * to_speed / 3.0);
        let one = |v: f64| [v, 0.0, 0.0];
        match self {
            OverTime::Velocity => m.velocity.map(|u| u * to_speed),
            OverTime::Pressure => one((m.density - 1.0) * pressure),
            OverTime::VelocitySwing => [0, 1, 2].map(|k| m.swings[k].max(0.0).sqrt() * to_speed),
            OverTime::Stress => [3, 4, 5].map(|k| m.swings[k] * square),
            OverTime::Energy => one(0.5 * (m.swings[0] + m.swings[1] + m.swings[2]) * square),
            OverTime::PressureSwing => one(m.density_swings.max(0.0).sqrt() * pressure),
        }
    }
}

impl Refined {
    /// Keep the means of the flow on all levels, with a look at it `when` it is time to.
    pub fn keep_means(&mut self, when: Looks) {
        self.levels.iter_mut().for_each(|l| l.solver.keep_means(when));
    }

    /// After a step of the coarsest grid: look at the flow, if it is time to.
    pub(crate) fn look(&mut self) {
        let (step, when) = (self.levels[0].solver.time, self.levels[0].solver.means.when);
        if when.after(step) {
            self.levels.iter_mut().for_each(|l| l.solver.look(step));
        }
    }
}

impl Solver {
    /// Begin the means of the flow, with a look at it `when` it is time to; none where that is never.
    pub fn keep_means(&mut self, when: Looks) {
        let each = if when.every > 0 { OF_THE_FLOW + 2 * self.cargo.what.len() } else { 0 };
        self.means = Means { when, each, sums: vec![0.0; each * self.grid.n()], ..Means::default() };
    }

    /// When there is a look at the flow for its means. `None`: they are not kept.
    pub fn looks_at(&self) -> Option<Looks> {
        Some(self.means.when).filter(|when| when.every > 0)
    }

    /// The first look comes after the step `from`, in a run that has had none.
    pub(crate) fn look_from(&mut self, from: usize) {
        self.means.when.from = from;
    }

    /// How many looks at the flow are in the means, and after which step the first of them was.
    pub fn looks(&self) -> (u64, usize) {
        (self.means.looks, self.means.since)
    }

    /// Put the flow as it is after the step `step` into the means.
    pub fn look(&mut self, step: usize) {
        let mut m = std::mem::take(&mut self.means);
        if !m.sums.is_empty() {
            m.counted(step);
            let share = 1.0 / m.looks as f64;
            let things = self.cargo.what.len();
            m.sums.par_chunks_mut(m.each).enumerate().filter(|(cell, _)| !is_solid(self.flags[*cell])).for_each(|(cell, sums)| {
                let (rho, u) = self.moments64(cell);
                let (flow, carried) = sums.split_at_mut(OF_THE_FLOW);
                let now = [u[0], u[1], u[2], rho - 1.0];
                let off: [f64; 4] = std::array::from_fn(|k| now[k] - f64::from(flow[k]));
                for (mean, off) in flow.iter_mut().zip(off) {
                    *mean += (share * off) as f32;
                }
                for (sum, (a, b)) in flow[4..].iter_mut().zip(PAIRS) {
                    *sum += ((1.0 - share) * off[a] * off[b]) as f32;
                }
                for (k, own) in (0..things).zip(carried.chunks_exact_mut(2)) {
                    let off = self.amount(k, cell) - f64::from(own[0]);
                    own[0] += (share * off) as f32;
                    own[1] += ((1.0 - share) * off * off) as f32;
                }
            });
        }
        self.means = m;
    }

    /// The flow of a cell in the mean, once there has been a look at it.
    pub fn mean(&self, cell: usize) -> Option<Mean> {
        let m = &self.means;
        let of = m.sums.get(m.each * cell..m.each * (cell + 1)).filter(|_| m.looks > 0 && m.each > 0)?;
        let sum = |k: usize| f64::from(of[4 + k]) / m.looks as f64;
        Some(Mean { velocity: [0, 1, 2].map(|k| f64::from(of[k])), density: 1.0 + f64::from(of[3]), swings: std::array::from_fn(sum), density_swings: sum(6) })
    }

    /// What a cell has in the mean of the thing with the number `k` that the fluid carries, and the mean square of what it is off that.
    pub fn mean_amount(&self, k: usize, cell: usize) -> Option<[f64; 2]> {
        let m = &self.means;
        let at = m.each * cell + OF_THE_FLOW + 2 * k;
        let of = m.sums.get(at..at + 2).filter(|_| m.looks > 0 && OF_THE_FLOW + 2 * k < m.each)?;
        Some([f64::from(of[0]), f64::from(of[1]) / m.looks as f64])
    }

    /// Go on with the means of the `old` cells on a level that is made anew, `was` the number that a cell had there. One that is new has
    /// those of the cell of its `parent` that it is `within`.
    pub(crate) fn keep_old_means(&mut self, old: &Solver, parent: &Solver, was: impl Fn(usize) -> Option<usize> + Sync, within: impl Fn(usize) -> usize + Sync) {
        let Means { when, looks, since, told, each, .. } = old.means;
        if old.means.sums.is_empty() {
            return;
        }
        let mut sums = vec![0.0; each * self.grid.n()];
        sums.par_chunks_mut(each).enumerate().for_each(|(i, out)| {
            let (of, k) = was(i).map_or_else(|| (parent, within(i)), |k| (old, k));
            out.copy_from_slice(&of.means.sums[each * k..each * (k + 1)]);
        });
        self.means = Means { when, looks, since, told, each, sums };
    }

    /// Take over what the graphics card tells of the means of `cells` after so many `looks`: the numbers of one after those of the other.
    #[cfg(feature = "gpu")]
    pub(crate) fn told_means(&mut self, cells: &[u32], looks: u64, numbers: &[f32]) {
        let m = &mut self.means;
        m.looks = looks;
        for (cell, of) in cells.iter().zip(numbers.chunks_exact(m.each.max(1))) {
            m.sums[m.each * *cell as usize..][..m.each].copy_from_slice(of);
        }
    }

    /// A field of the flow over time at the point `p`, as [`OverTime::of`] has it. None before the first look.
    pub fn sample_mean(&self, field: OverTime, p: V3, to_speed: f64, rho: f64) -> Option<[f64; 3]> {
        self.mean(0)?;
        // (as in what is read of the flow itself, the wall's own cells stand still, and have no pressure)
        let pressure = matches!(field, OverTime::Pressure | OverTime::PressureSwing);
        self.sample(p, |cell| if is_solid(self.flags[cell]) { (!pressure).then_some([0.0; 3]) } else { self.mean(cell).map(|m| field.of(&m, to_speed, rho)) })
    }

    /// How much there is in the mean of the thing with the number `k` that the fluid carries at the point `p`. None before the first look.
    pub fn sample_mean_amount(&self, k: usize, p: V3) -> Option<f64> {
        let has = |cell: usize| self.mean_amount(k, cell).filter(|_| !is_solid(self.flags[cell]));
        self.sample(p, |cell| has(cell).map(|m| [m[0]])).map(|v| v[0])
    }

    /// The numbers of the means, those of one cell after the other, for a run that goes on from here with [`Solver::looks`].
    pub fn means_so_far(&self) -> &[f32] {
        &self.means.sums
    }

    /// Go on from what a run had after `looks` looks, the first of them `since` a step. Means of other things than the fluid carries now
    /// begin again.
    pub fn go_on_with_means(&mut self, (looks, since): (u64, usize), sums: Vec<f32>) {
        let m = &mut self.means;
        if m.when.every > 0 && sums.len() == m.sums.len() {
            (m.when.from, m.looks, m.since, m.sums) = (since, looks, since, sums);
        }
    }
}

impl Means {
    /// There is one more look, after the step `step`.
    pub fn counted(&mut self, step: usize) {
        self.looks += 1;
        if self.looks == 1 {
            self.since = step;
        }
    }
}
