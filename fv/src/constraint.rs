// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cells whose values are set from outside the equation being solved.
//!
//! Overset meshes are the main user: fringe cells take their values by interpolation from a
//! donor cell on another mesh, and hole cells (inside a body or covered by a finer mesh) are not
//! solved at all. The solver keeps those cells at their current values while it solves
//! ([`LduMatrix::freeze`](crate::LduMatrix::freeze)), then asks the constraint to refresh them
//! after each outer iteration. That lags the interpolation by one outer iteration. A constraint
//! may instead solve the system itself with the donor weights as implicit matrix rows
//! ([`CellConstraint::solve`]), which removes the lag.

use crate::solve::{Controls, SolveInfo};
use crate::{FvMesh, LduMatrix, V3};

/// Callback over (receptor, donors with weights).
pub type StencilVisitor<'a> = dyn FnMut(usize, &[(usize, f64)]) + 'a;

/// Cells that the solver must not solve for, and how to refresh them.
pub trait CellConstraint: Send + Sync {
    /// One flag per cell: `true` means the solver holds the cell at its current value.
    fn frozen(&self) -> &[bool];
    /// Refresh the frozen cells of a cell field from the other cells (e.g. overset
    /// interpolation from donor cells).
    fn update(&self, phi: &mut [f64]);
    /// Should this cell count in residuals, continuity and forces? (`false` for holes and
    /// fringes.)
    fn active(&self, c: usize) -> bool {
        !self.frozen()[c]
    }
    /// Solve `a x = source` with the constrained cells coupled implicitly, or `None` to let the
    /// solver freeze them and lag the update (the default).
    fn solve(&self, _a: &LduMatrix, _m: &FvMesh, _x: &mut [f64], _c: &Controls) -> Option<SolveInfo> {
        None
    }
    /// Weight of each cell in volume integrals, so overlapping meshes count each point once
    /// (1 where this cell owns the point, 0 elsewhere); `None` = every cell counts fully.
    fn coverage(&self) -> Option<&[f64]> {
        None
    }
    /// Like [`CellConstraint::update`] without new extrema (for bounded fields such as a phase
    /// fraction).
    fn update_bounded(&self, phi: &mut [f64]) {
        self.update(phi);
    }
    /// What each cell is, for viewers and colour scales (solved, interpolated, cut out, no
    /// donor). The default calls every held cell interpolated.
    fn cell_types(&self) -> Vec<fluidcraft_case::field::CellType> {
        use fluidcraft_case::field::CellType;
        self.frozen().iter().map(|&f| if f { CellType::Fringe } else { CellType::Active }).collect()
    }
    /// Every receptor with its donors and weights, for solvers that need their own
    /// interpolation (the free-surface pressure). Returns `false` if there are none to give
    /// (the solver then falls back to [`CellConstraint::update`]).
    fn visit_stencils(&self, _f: &mut StencilVisitor) -> bool {
        false
    }
}

/// What a [`BodyMeshMotion`] does to the mesh in one outer iteration.
pub struct MeshMove {
    /// New positions of all mesh points.
    pub points: Vec<V3>,
    /// The constraint for the new positions (re-assembled interpolation).
    pub constraint: std::sync::Arc<dyn CellConstraint>,
    /// Cells that came out of a solid and are solved from now on: they need values.
    pub uncovered: Vec<usize>,
    /// Cells whose values were meaningful at the start of the step (solved, interpolated or
    /// filled); the uncovered cells are filled from these.
    pub known: Vec<bool>,
}

/// Moves part of the mesh with bodies and redoes the constraint (an overset body mesh). The
/// solver drops its own reference to the old constraint before [`BodyMeshMotion::update`], so
/// the implementation can rebuild it in place.
pub trait BodyMeshMotion: Send {
    /// Start of a time step: positions and cell kinds now are the reference for every outer
    /// iteration of the step.
    fn begin_step(&mut self);
    /// Place the bodies at `bodies` (body states of the run engine).
    fn update(&mut self, bodies: &[fluidcraft_case::RigidBodyState]) -> MeshMove;
}
