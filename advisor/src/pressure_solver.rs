// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rule for the pressure linear solver (`bp.mesh.pressure_solver`): DIC forced on a mesh of
//! a hundred thousand cells or more is slow (its iterations grow with the mesh); AMG forced on a
//! very small mesh (a few thousand cells) costs about as much in setup as it saves.

use crate::{Facts, SolverKind};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The finite-volume solver's pressure solver choice and the size of its mesh.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PressureSolverFacts {
    /// DIC or AMG picked by the user (automatic leaves no facts).
    pub forced: ForcedSolver,
    /// The cells of the mesh, when they are known (a generated or block mesh).
    pub cells: Option<usize>,
}

/// A pressure solver the user picked.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ForcedSolver {
    Dic,
    Amg,
}

/// Cells from which a forced DIC solver is slow.
pub const DIC_SLOW_CELLS: usize = 100_000;
/// Cells below which a forced AMG solver spends more on its setup than it saves.
pub const AMG_SMALL_CELLS: usize = 4_000;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.pressure_solver else { return };
    let Some(n) = x.cells else { return };
    if f.solver != SolverKind::Fv {
        return;
    }
    let node = NodePath::new(&["solvers", "solver"]);
    let fix = |label: &str, i: Issue| i.fix(label, "value.reset", json!({"node": "solvers/solver", "field": "linear_solver"}));
    match x.forced {
        ForcedSolver::Dic if n >= DIC_SLOW_CELLS => v.push(fix(
            "Let FluidCraft choose the pressure solver",
            Issue::warning(
                node,
                format!(
                    "the pressure solver is set to DIC on a mesh of {n} cells: DIC needs more iterations the finer the mesh, so each pressure solve is slow here, and the run may take many times longer than with algebraic multigrid"
                ),
            )
            .rule("bp.mesh.pressure_solver")
            .hint("set the pressure solver back to Automatic, which takes AMG (algebraic multigrid) on meshes this large"),
        )),
        ForcedSolver::Amg if n < AMG_SMALL_CELLS => v.push(fix(
            "Let FluidCraft choose the pressure solver",
            Issue::info(
                node,
                format!("the pressure solver is set to AMG on a mesh of only {n} cells: building the multigrid levels costs about as much as the solves save on a mesh this small, so DIC is as fast; this does no harm"),
            )
            .rule("bp.mesh.pressure_solver"),
        )),
        _ => {}
    }
}
