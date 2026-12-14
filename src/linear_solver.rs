// SPDX-License-Identifier: AGPL-3.0-or-later
//! The finite-volume solver's pressure linear solver ("Pressure solver"; STAR-CCM+: algebraic
//! multigrid (AMG) linear solver, Fluent: AMG solver for the pressure equation) and the
//! settings of its multigrid cycle.
//!
//! Automatic is DIC (diagonal incomplete Cholesky preconditioned conjugate gradients) on small
//! meshes and AMG from [`AmgOptions::auto_min_cells`] cells up, where the work of the DIC
//! solver grows faster than the mesh does. The choice lives in the case ([`LinearSolver`]); a
//! run applies it on its own thread.

use serde::{Deserialize, Serialize};

/// Which solver the pressure equation uses.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum LinearSolver {
    /// AMG on large meshes, DIC on small ones.
    #[default]
    Auto,
    /// Conjugate gradients with a diagonal incomplete Cholesky preconditioner.
    Dic,
    /// Conjugate gradients with an algebraic multigrid preconditioner.
    Amg,
}

impl LinearSolver {
    /// Plain name for a panel or a message.
    pub fn label(self) -> &'static str {
        match self {
            LinearSolver::Auto => "Automatic",
            LinearSolver::Dic => "DIC (incomplete Cholesky)",
            LinearSolver::Amg => "AMG (algebraic multigrid)",
        }
    }

    /// The short name: "automatic", "dic" or "amg" (what `value.set` takes).
    pub fn id(self) -> &'static str {
        match self {
            LinearSolver::Auto => "auto",
            LinearSolver::Dic => "dic",
            LinearSolver::Amg => "amg",
        }
    }

    /// Read a name as typed: "auto", "automatic", "dic", "amg", "multigrid", "algebraic multigrid".
    pub fn parse(t: &str) -> Option<LinearSolver> {
        let t = t.trim().to_ascii_lowercase();
        match t.as_str() {
            "auto" | "automatic" => Some(LinearSolver::Auto),
            "dic" | "cholesky" | "incomplete cholesky" => Some(LinearSolver::Dic),
            "amg" | "multigrid" | "algebraic multigrid" => Some(LinearSolver::Amg),
            _ if t.starts_with("dic ") => Some(LinearSolver::Dic),
            _ if t.starts_with("amg ") => Some(LinearSolver::Amg),
            _ => None,
        }
    }
}

/// The multigrid cycle: V visits each coarser level once, W twice (stronger, the default), F in
/// between.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum AmgCycle {
    V,
    #[default]
    W,
    F,
}

impl AmgCycle {
    pub const ALL: [AmgCycle; 3] = [AmgCycle::V, AmgCycle::W, AmgCycle::F];

    pub fn label(self) -> &'static str {
        match self {
            AmgCycle::V => "V",
            AmgCycle::W => "W",
            AmgCycle::F => "F",
        }
    }

    pub fn parse(t: &str) -> Option<AmgCycle> {
        match t.trim().to_ascii_lowercase().trim_end_matches(" cycle").trim_end_matches("-cycle") {
            "v" => Some(AmgCycle::V),
            "w" => Some(AmgCycle::W),
            "f" => Some(AmgCycle::F),
            _ => None,
        }
    }
}

/// The multigrid settings of the pressure solver (STAR-CCM+ and Fluent: the AMG cycle type and
/// the pre- and post-sweeps).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct AmgOptions {
    pub cycle: AmgCycle,
    /// Smoothing sweeps before the coarse-grid correction (at least 1).
    pub pre_sweeps: usize,
    /// Smoothing sweeps after it (at least 1).
    pub post_sweeps: usize,
    /// With the automatic solver, AMG takes meshes of at least this many cells.
    pub auto_min_cells: usize,
}

impl Default for AmgOptions {
    fn default() -> Self {
        AmgOptions { cycle: AmgCycle::W, pre_sweeps: 1, post_sweeps: 1, auto_min_cells: 200_000 }
    }
}

impl AmgOptions {
    /// True for the defaults (a case file then leaves them out).
    pub fn is_default(&self) -> bool {
        *self == AmgOptions::default()
    }

    /// The solver this choice gives on a mesh of `cells` cells: what a run does, and why.
    pub fn resolve(&self, choice: LinearSolver, cells: usize) -> LinearSolver {
        match choice {
            LinearSolver::Auto if cells >= self.auto_min_cells => LinearSolver::Amg,
            LinearSolver::Auto => LinearSolver::Dic,
            c => c,
        }
    }
}

impl std::fmt::Display for LinearSolver {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.id())
    }
}

/// The cells of the case's finite-volume mesh when they are known without meshing: those of
/// the generated mesh, or of a block mesh. `None` for a mesh not generated yet.
pub fn mesh_cells(case: &crate::case::Case) -> Option<usize> {
    use crate::case::{MeshKind, PolySource};
    let m = case.active_mesh()?;
    match (&m.generated, &m.kind) {
        (Some(g), _) => Some(g.cells),
        (None, MeshKind::Polyhedral { source: PolySource::Block { cells } }) => Some(cells.iter().product()),
        _ => None,
    }
}

/// The pressure solver as an explainable value: what the case picks, and why. The value is
/// the solver a run uses (DIC or AMG) when the mesh size is known, else [`LinearSolver::Auto`].
pub fn resolved(case: &crate::case::Case) -> fluidcraft_case::Resolved<LinearSolver> {
    use fluidcraft_case::{Input, Resolved};
    let s = &case.solver;
    if s.linear_solver != LinearSolver::Auto {
        return Resolved::user(s.linear_solver);
    }
    let min = s.amg.auto_min_cells;
    let cells = mesh_cells(case);
    let inputs = |n: usize| vec![Input::new("cells", n), Input::new("AMG from", format!("{min} cells"))];
    match cells {
        Some(n) if n >= min => Resolved::auto(
            LinearSolver::Amg,
            "solver.linear_solver.amg",
            format!("AMG because the mesh has {n} cells, at least {min}: multigrid needs about the same few iterations however fine the mesh, where DIC needs more the more cells there are"),
            inputs(n),
        ),
        Some(n) => Resolved::auto(
            LinearSolver::Dic,
            "solver.linear_solver.dic",
            format!("DIC because the mesh has {n} cells, fewer than {min}: on a mesh this size DIC is as fast and the multigrid setup would cost more than it saves"),
            inputs(n),
        ),
        None => Resolved::auto(
            LinearSolver::Auto,
            "solver.linear_solver.auto",
            format!("AMG from {min} cells and DIC below, decided when the run starts from the mesh's cell count (the mesh is not generated yet)"),
            vec![Input::new("AMG from", format!("{min} cells"))],
        ),
    }
}

/// "Pressure solver = AMG is automatic: …" for the case.
pub fn explain(case: &crate::case::Case) -> String {
    let r = resolved(case);
    let mut s = r.explain("Pressure solver");
    if let (false, Some(n)) = (r.is_auto(), mesh_cells(case)) {
        let min = case.solver.amg.auto_min_cells;
        s.push_str(&format!(" Automatic would use {} for this mesh ({n} cells; AMG from {min}).", case.solver.amg.resolve(LinearSolver::Auto, n).id().to_ascii_uppercase()));
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_parse_and_automatic_follows_the_mesh_size() {
        assert_eq!(LinearSolver::parse(" AMG "), Some(LinearSolver::Amg));
        assert_eq!(LinearSolver::parse("Algebraic multigrid"), Some(LinearSolver::Amg));
        assert_eq!(LinearSolver::parse("DIC (incomplete Cholesky)"), Some(LinearSolver::Dic));
        assert_eq!(LinearSolver::parse("automatic"), Some(LinearSolver::Auto));
        assert_eq!(LinearSolver::parse("gmres"), None);
        assert_eq!(AmgCycle::parse("W-cycle"), Some(AmgCycle::W));
        assert_eq!(AmgCycle::parse("x"), None);
        let o = AmgOptions::default();
        assert_eq!(o.resolve(LinearSolver::Auto, 199_999), LinearSolver::Dic);
        assert_eq!(o.resolve(LinearSolver::Auto, 200_000), LinearSolver::Amg);
        assert_eq!(o.resolve(LinearSolver::Dic, 10_000_000), LinearSolver::Dic);
        assert_eq!(o.resolve(LinearSolver::Amg, 10), LinearSolver::Amg);
    }
}
