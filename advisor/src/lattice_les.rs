// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rule for a lattice grid that cannot resolve the Reynolds number
//! (`bp.mesh.lattice_under_resolved`): where the lattice switches Smagorinsky LES on to stay
//! stable (the case's `derived.les`), its forces are qualitative, as VALIDATION.md says. Where its
//! walls take the friction of the law of the wall as well (`derived.wall_law`) they are a first
//! estimate, and the rule says how good.

use crate::{Facts, SolverKind};
use fluidcraft_case::{Issue, NodePath};
use serde_json::json;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Lbm {
        return;
    }
    let Some((l, re)) = f.lattice.as_ref().and_then(|l| Some((l, l.les_at_reynolds?))) else { return };
    let (known, more) = if l.wall_law {
        // validation/lbm-wall-law and validation/lbm-ahmed; the sphere is in docs/models/lattice-wall-law.md
        ("on, and its walls take the friction of the law of the wall (in FluidCraft's validation that friction is right within 10 % between walls and in pipes, and a car-like body on 32 cells had a drag coefficient of 0.29 against 0.30 measured, and a lift coefficient of 0.20 against 0.35)",
        "let it see more of the eddies behind it, and where the flow leaves a round body: on 16 it stays on too long (a sphere at Re 10^6 had a drag coefficient of 0.05 against 0.1 to 0.2 measured)")
    } else {
        // VALIDATION.md, Known limitations: a sphere at Re 1000 on 16 cells per diameter, against
        // about 0.44 from standard correlations
        ("on to stay stable (in FluidCraft's validation a sphere at Re 1000 on 16 cells per diameter had a drag coefficient of 0.75 against about 0.44, 70 % high)",
        "bring the grid nearer the Reynolds number, but the lattice solver's turbulent results are not validated at any resolution yet, so more cells alone do not make the forces numbers to use")
    };
    let message = format!(
        "Good for pictures and flow patterns, but forces from this quick solver are indicative, not validated: {} cells across the body cannot resolve Reynolds number {}, so the lattice switches Smagorinsky LES {known}",
        l.cells_across,
        reynolds(re)
    );
    // The Draft level (16 cells across) is the default, exploratory run: a tip, so a new case is
    // not flagged for being what the program offered. A finer grid is a choice made for numbers,
    // and there the forces being indicative stays a warning.
    let node = NodePath::new(&["meshes", &l.mesh]);
    let issue = if l.cells_across <= DRAFT_CELLS { Issue::info(node, message) } else { Issue::warning(node, message) };
    v.push(
        issue
            .rule("bp.mesh.lattice_under_resolved")
            .hint(format!(
                "More cells across the body where memory allows (the Final level has 48: case.level) {more}. The finite-volume RANS solver is validated on turbulent flat-plate friction and a backward-facing step, not on the forces of a bluff body (its steady sphere drag at Re 6.7e5 to 1.1e6 came out 10 to 30 % above published values): compare any result with a reference."
            ))
            .fix("Switch to the finite-volume solver", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}})),
    );
}

/// Cells across the body at the Draft fidelity level, the default of a new case.
const DRAFT_CELLS: usize = 16;

fn reynolds(re: f64) -> String {
    if re >= 1e4 {
        let mut e = re.log10().floor() as i32;
        let mut m = re / 10f64.powi(e);
        // 99 800 is 1.0·10^5, not 10.0·10^4
        if m >= 9.95 {
            (e, m) = (e + 1, 1.0);
        }
        format!("{m:.1}·10^{e}")
    } else {
        format!("{re:.0}")
    }
}
