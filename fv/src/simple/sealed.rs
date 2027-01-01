// SPDX-License-Identifier: AGPL-3.0-or-later
//! A fluid whose density follows its temperature or its composition, in a part of the mesh that nothing lets out.
//!
//! What is warmed takes more room, and where there is an opening it goes out there. In a closed box it cannot. The density that the law gives at a fixed
//! pressure then asks for less mass in the box than there is, and the pressure equation has no answer: it holds the level of the pressure in
//! one cell, and through that cell went all that was too much. Helium let go under air in a closed box of 0.2 m had a jet of 5.8 m/s in the corner where
//! that cell is, in a fluid that hardly moves there, for the rounds of a time step also asked for a little more or less mass each time (`tests/sealed_box.rs`).
//!
//! In such a box the pressure rises until the mass has room. That is the same share more density in every cell, and the share follows from the mass: what
//! the box had at the start of the step, what comes in and what is let go in it. So the density of every closed part is brought to that
//! level before the pressure is solved for, in every round. What comes in through a side with a given speed has the density that the law gives it.
//!
//! What the rise of the pressure warms the gas by is not in the temperature's equation: it warms as at a pressure that stays.
//!
//! Only for a run in time. A steady run has no mass to start from, and its density is that of the law.

use super::Simple;
use crate::field::Bc;
use crate::ops;

impl Simple {
    /// Bring the density of every part of the mesh that nothing lets out to the level at which the part has the mass that it must have at the end of
    /// the time step.
    pub(crate) fn keep_the_mass(&mut self) {
        let Some((dt, scheme)) = self.transient.as_ref().map(|t| (t.dt, t.scheme)) else { return };
        // (the cells of an overset mesh and of one that moves are not all of the box, or not as large as they were)
        if self.freeze.flow || self.motion.is_some() || self.constraint.is_some() {
            return;
        }
        let (m, bcs, outflows) = (&self.m, &self.p.bcs, &self.outlets.outflows);
        // (a gas that the pressure presses together has its mass in the pressure equation, and two fluids that keep their volume need none)
        let Some(d) = self.density.as_mut().filter(|d| d.compressible.is_none() && d.volume.is_none()) else { return };
        let Some(old) = d.old.as_ref() else { return };
        let (ni, own, parts, vol) = (m.n_internal(), m.mesh.owner(), m.parts(), m.mesh.cell_volumes());
        let mut open = vec![false; parts.iter().max().map_or(0, |p| p + 1)];
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if bcs[k] == Bc::Fixed || outflows.iter().any(|s| s.patch == k) {
                patch.faces().for_each(|f| open[parts[own[f]]] = true);
            }
        }
        if open.iter().all(|o| *o) {
            return;
        }
        // what the level counts for, and what has to come of it, as mass over time
        let mut sums = vec![[0.0f64; 2]; open.len()];
        let (c0, c1, c2) = if d.euler { (1.0, 1.0, 0.0) } else { ops::ddt_coefficients(scheme, d.old_old.is_some()) };
        for (c, part) in parts.iter().enumerate() {
            let before = c1 * old[c] - d.old_old.as_ref().map_or(0.0, |o| c2 * o[c]);
            let [counts, comes] = &mut sums[*part];
            *counts += vol[c] * c0 * d.cells[c] / dt;
            *comes += vol[c] * (before / dt + d.mass_source[c]);
        }
        let comes_in = |f: usize| self.flux[f] < 0.0;
        for f in ni..m.mesh.n_faces() {
            let [counts, comes] = &mut sums[parts[own[f]]];
            let through = d.faces[f] * self.flux[f];
            if comes_in(f) {
                *comes -= through;
            } else {
                *counts += through;
            }
        }
        let level = |part: usize| match sums[part] {
            [counts, comes] if !open[part] && counts > 0.0 && comes > 0.0 => comes / counts,
            _ => 1.0,
        };
        let levels: Vec<f64> = (0..open.len()).map(level).collect();
        d.cells.iter_mut().zip(parts).for_each(|(r, part)| *r *= levels[*part]);
        for f in (ni..m.mesh.n_faces()).filter(|f| !comes_in(*f)) {
            d.boundary[f - ni] *= levels[parts[own[f]]];
        }
        d.faces = ops::interpolate(m, &d.cells);
        d.faces[ni..].copy_from_slice(&d.boundary);
    }
}
