// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rule for a lattice grid that cannot resolve the Reynolds number
//! (`bp.mesh.lattice_under_resolved`): where the lattice switches Smagorinsky LES on to stay
//! stable (the case's `derived.les`), its forces are qualitative, as VALIDATION.md says.

use crate::{Facts, SolverKind};
use fluidcraft_case::{Issue, NodePath};

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Lbm {
        return;
    }
    let Some((l, re)) = f.lattice.as_ref().and_then(|l| Some((l, l.les_at_reynolds?))) else { return };
    // VALIDATION.md, Known limitations: a sphere at Re 1000 on 16 cells per diameter, against
    // about 0.44 from standard correlations
    v.push(
        Issue::warning(
            NodePath::new(&["meshes", &l.mesh]),
            format!(
                "{} cells across the body cannot resolve Reynolds number {}: the lattice switches Smagorinsky LES on to stay stable, so forces are indicative only (in FluidCraft's validation a sphere at Re 1000 on 16 cells per diameter had a drag coefficient of 0.75 against about 0.44, 70 % high)",
                l.cells_across,
                reynolds(re)
            ),
        )
        .rule("bp.mesh.lattice_under_resolved")
        .hint(
            "More cells across the body where memory allows (the Final level has 48: case.level) bring the grid nearer the Reynolds number, but the lattice solver's turbulent results are not validated at any resolution yet, so more cells alone do not make the forces numbers to use. The finite-volume RANS solver is validated on turbulent flat-plate friction and a backward-facing step, not on the forces of a bluff body (its steady sphere drag at Re 6.7e5 to 1.1e6 came out 10 to 30 % above published values): compare any result with a reference.",
        ),
    );
}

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
