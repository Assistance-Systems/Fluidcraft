// SPDX-License-Identifier: AGPL-3.0-or-later
//! One tip for the models a case has turned on that VALIDATION.md lists as "not validated
//! yet" (`bp.physics.unvalidated_models`): they run, but no published reference has been matched
//! yet, and the program says so once, in one line, instead of one warning per model.

use crate::Facts;
use fluidcraft_case::{Issue, NodePath};

/// A model family and what VALIDATION.md says of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Validation {
    /// Every reference case of the family is listed "Not validated yet" there, none validated or partial.
    NotValidatedYet,
}

/// Model families whose validation status is "not validated yet" in VALIDATION.md (section "New
/// physics models: cases set up, not run yet": every row of the family says so). A family is
/// listed only when all its rows say so; a family with a validated or partial row (LES, DES,
/// DEM, fluid–structure interaction, the Eulerian model) is left out.
pub const FAMILIES: &[(&str, &str, Validation)] = &[
    ("radiation", "thermal radiation", Validation::NotValidatedYet),
    ("porous", "porous zones and nets", Validation::NotValidatedYet),
    ("conjugate_heat", "conjugate heat transfer (solids)", Validation::NotValidatedYet),
    ("particles", "Lagrangian particles", Validation::NotValidatedYet),
    ("acoustics", "far-field noise", Validation::NotValidatedYet),
    ("disks", "propeller disks and fans", Validation::NotValidatedYet),
    ("cavitation", "cavitation", Validation::NotValidatedYet),
];

/// The families the case has turned on, as the labels of [`FAMILIES`].
fn in_use(f: &Facts) -> Vec<&'static str> {
    let on = |key: &str| match key {
        "radiation" => f.radiation.as_ref().is_some_and(|r| r.radiation.is_some()),
        "porous" => !f.porous.is_empty(),
        "conjugate_heat" => !f.solids.is_empty(),
        "particles" => f.particles.is_some(),
        "acoustics" => f.acoustics.is_some(),
        "disks" => !f.disks.is_empty(),
        "cavitation" => f.cavitation.is_some(),
        _ => false,
    };
    FAMILIES.iter().filter(|(key, _, status)| *status == Validation::NotValidatedYet && on(key)).map(|(_, label, _)| *label).collect()
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let used = in_use(f);
    if used.is_empty() {
        return;
    }
    v.push(
        Issue::info(NodePath::from("physics"), format!("These models run but are not validated yet: {}. See VALIDATION.md.", used.join(", ")))
            .rule("bp.physics.unvalidated_models")
            .hint("Not validated yet means no published reference has been matched within a stated tolerance: the model runs and passes its own tests, but compare its results with a reference or a measurement before relying on them."),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn families_come_from_validation_md() {
        // every family's label is a model the table of VALIDATION.md names
        let doc = include_str!("../../VALIDATION.md");
        assert!(doc.contains("| Radiation") && doc.contains("| Porous zone") && doc.contains("| Conjugate heat transfer") && doc.contains("| Lagrangian particles"));
        assert!(doc.contains("| Far-field noise") && doc.contains("| Propeller disk") && doc.contains("| Cavitation"));
        assert_eq!(FAMILIES.len(), 7);
    }
}
