// SPDX-License-Identifier: AGPL-3.0-or-later
//! The eddies that are smaller than the cells, and what they add to the viscosity of the fluid.
//!
//! Smagorinsky (1963) lets them mix the more the faster the fluid of one cell slides past that of the next,
//!
//! ```text
//!     ν_t = (C Δ)² |S|,   |S| = √(2 S:S).
//! ```
//!
//! That is so among eddies. But a stream slides too where it bends round a nose, is squeezed between two houses or thins out
//! at a wall, and there are no eddies in it that would slow it down. The shear-improved model (Lévêque, Toschi, Shao &
//! Bertoglio 2007) counts the strain only by how much more it is than its own mean in time in that place:
//!
//! ```text
//!     ν_t = (C Δ)² max(|S| − |⟨S⟩|, 0),
//! ```
//!
//! with the C = 0.18 of turbulence that is alike everywhere, and no other number to choose. The mean follows the flow,
//! ⟨S⟩ ← ⟨S⟩ + c (S − ⟨S⟩) in every step, so that it has the slow swings of the whole flow in it and not those of its eddies
//! (Cahuzac, Boudet, Borgnat & Lévêque 2010): c = 2π f Δt/√3 where all that swings faster than f is an eddy.
//!
//! # In a cell
//!
//! The stress Π that comes into a cell says how large the strain is, |S| = 3 |Π| / (√2 ρ τ). τ = 3 (ν + ν_t) + ½ has the
//! eddies in it, so
//!
//! ```text
//!     τ = ½ (b + √(b² + K |Π|)),   b = τ₀ − 3 C² |⟨S⟩|,   K = 18 √2 C²/ρ,
//! ```
//!
//! and no less than the τ₀ of the fluid itself. The collision leaves Π' = (1 − 1/τ) Π of the stress, and from that
//!
//! ```text
//!     τ = ½ (1 + b − √((1 − b)² − K |Π'|)).
//! ```
//!
//! Before the mean has any of the flow in it, this is Smagorinsky's model.
//!
//! * J. Smagorinsky (1963), General circulation experiments with the primitive equations. *Mon. Weather Rev.* 91, 99–164.
//! * E. Lévêque, F. Toschi, L. Shao & J.-P. Bertoglio (2007), Shear-improved Smagorinsky model for large-eddy simulation of
//!   wall-bounded turbulent flows. *J. Fluid Mech.* 570, 491–502.
//! * A. Cahuzac, J. Boudet, P. Borgnat & E. Lévêque (2010), Smoothing algorithms for mean-flow extraction in large-eddy
//!   simulation of complex turbulent flows. *Phys. Fluids* 22, 125104.

use super::Solver;
use crate::refine::Refined;
use rayon::prelude::*;

/// The constant of the model where the strain counts by what it has more than its mean.
pub(crate) const SHEAR_IMPROVED: f64 = 0.18;

/// The mean of the strain in each cell of a grid.
#[derive(Clone, Debug, Default)]
pub(crate) struct Steady {
    /// Its parts xx, yy, zz, xy, xz and yz in the grid's lattice units, with the sign of the stress. Empty: Smagorinsky's model.
    pub strain: Vec<[f32; 6]>,
    /// How much of the way from the mean to the strain the mean goes in a step.
    pub follows: f64,
}

impl Steady {
    /// |⟨S⟩| in a cell.
    pub fn size(&self, cell: usize) -> f64 {
        self.strain.get(cell).map_or(0.0, size)
    }
}

/// |S| = √(2 S:S) of the parts of a strain.
#[inline(always)]
pub(crate) fn size(s: &[f32; 6]) -> f64 {
    let s = s.map(f64::from);
    (2.0 * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) + 4.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5])).sqrt()
}

/// A strain of the size `size`, for a cell of which only that is asked.
pub(crate) fn sized(size: f64) -> [f32; 6] {
    [0.0, 0.0, 0.0, (0.5 * size) as f32, 0.0, 0.0]
}

/// τ in a cell with the density `rho` that the stress `p` comes into, whose size is `large`, where the fluid itself has `tau0`, C² is `cs2` and
/// the strain has the mean `mean`. The mean goes the part `follows` of its way.
#[inline(always)]
pub(super) fn relaxes(tau0: f64, cs2: f64, rho: f64, large: f64, p: [f64; 6], mean: &mut [f32; 6], follows: f64) -> f64 {
    let b = tau0 - 3.0 * cs2 * size(mean);
    let tau = tau0.max(0.5 * (b + (b * b + 18.0 * std::f64::consts::SQRT_2 * cs2 * large / rho).sqrt()));
    let strain = 1.5 / (rho * tau);
    for (m, p) in mean.iter_mut().zip(p) {
        *m += (follows * (strain * p - f64::from(*m))) as f32;
    }
    tau
}

impl Refined {
    /// [`Solver::set_shear_improved`] on all levels, by a step of the coarsest one.
    pub fn set_shear_improved(&mut self, follows: f64) {
        for (l, level) in self.levels.iter_mut().enumerate() {
            level.solver.set_shear_improved(follows / f64::from(1u32 << l));
        }
    }
}

impl Solver {
    /// Count the strain by what it has more than its mean in time, which goes the part `follows` of its way in each step. Only where there is
    /// a turbulence model.
    pub fn set_shear_improved(&mut self, follows: f64) {
        if self.relax.les && follows > 0.0 {
            self.relax.cs2 = SHEAR_IMPROVED * SHEAR_IMPROVED;
            self.steady = Steady { strain: vec![[0.0; 6]; self.grid.n()], follows };
        }
    }

    /// Go on with the means of the `old` cells on a level that is made anew, `was` the number that a cell had there. One that is new has that
    /// of the cell of its `parent` that it is `within`, whose steps take twice as long.
    pub(crate) fn keep_steady(&mut self, old: &Solver, parent: &Solver, was: impl Fn(usize) -> Option<usize> + Sync, within: impl Fn(usize) -> usize + Sync) {
        if old.steady.strain.is_empty() {
            return;
        }
        let mean = |i: usize| was(i).map_or_else(|| parent.steady.strain[within(i)].map(|v| 0.5 * v), |k| old.steady.strain[k]);
        self.steady = Steady { follows: old.steady.follows, strain: (0..self.grid.n()).into_par_iter().map(mean).collect() };
    }

    /// The means of the strain, those of one cell after the other: what a run goes on from. Empty: it has none.
    pub fn steady_strain(&self) -> Vec<f64> {
        self.steady.strain.iter().flatten().map(|v| f64::from(*v)).collect()
    }

    /// Go on from what [`Solver::steady_strain`] gave.
    pub fn set_steady_strain(&mut self, all: &[f64]) -> Result<(), String> {
        if all.len() != 6 * self.steady.strain.len() {
            return Err(format!("the saved state has {} means of the strain, and this lattice {}", all.len(), 6 * self.steady.strain.len()));
        }
        for (mean, v) in self.steady.strain.iter_mut().zip(all.chunks_exact(6)) {
            *mean = std::array::from_fn(|k| v[k] as f32);
        }
        Ok(())
    }
}
