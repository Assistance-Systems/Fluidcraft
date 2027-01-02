// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice from a measured mesh. A small last-layer thickness ratio and a small
//! volume ratio need not occur at the same face, so keep the findings separate.
//! On an automated mesh both are tips: such meshes have them at edges and in the
//! thin layers at the walls of nearly every part, and run to a settled answer.

use crate::{Facts, FvSource, SolverKind};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};

/// Keep missing checks distinct from measured zeroes in older case files.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct MeshQualityFacts {
    pub invalid_cells: Option<usize>,
    pub invalid_internal_faces: Option<usize>,
    pub invalid_boundary_faces: Option<usize>,
    pub min_volume: Option<f64>,
    pub negative_volumes: Option<usize>,
    pub max_non_orthogonality: Option<f64>,
    pub min_volume_change: Option<f64>,
    /// Distinct smaller cells, even when a cell has several larger neighbours.
    pub volume_jump_cells: Option<usize>,
    /// Minimum last prism thickness over the height of the cell above it.
    pub last_layer: Option<f64>,
    /// Only available on an automated mesh made from the part.
    pub adaptive_quality: Option<bool>,
}

impl MeshQualityFacts {
    fn geometry_faults(&self) -> Vec<String> {
        let mut faults = Vec::new();
        let plural = |n| if n == 1 { "" } else { "s" };
        if let Some(n) = self.invalid_cells.filter(|&n| n > 0) {
            faults.push(format!("{n} invalid cell{}", plural(n)));
        } else if let Some(n) = self.negative_volumes.filter(|&n| n > 0) {
            faults.push(format!("{n} cell{} with non-positive volume", plural(n)));
        } else if let Some(v) = self.min_volume.filter(|&v| v <= 0.0 || !v.is_finite()) {
            faults.push(format!("minimum volume {v:.3e} m³"));
        }
        if let Some(n) = self.invalid_internal_faces.filter(|&n| n > 0) {
            faults.push(format!("{n} invalid internal face{}", plural(n)));
        } else if self.invalid_internal_faces.is_none() {
            // Old checks kept the largest angle but no signed face counts.
            if let Some(a) = self.max_non_orthogonality.filter(|&a| a >= 90.0) {
                faults.push(format!("internal non-orthogonality {a:.1}°"));
            }
        }
        if let Some(n) = self.invalid_boundary_faces.filter(|&n| n > 0) {
            faults.push(format!("{n} invalid boundary face{}", plural(n)));
        }
        faults
    }

    fn volume_jump(&self) -> Option<f64> {
        self.min_volume_change.filter(|&r| r > 0.0 && r <= 0.01)
    }

    fn thin_last_layer(&self) -> Option<f64> {
        self.last_layer.filter(|r| (0.0..0.2).contains(r))
    }

    /// The session only needs to verify the mesh is current if a rule can fire.
    pub fn needs_attention(&self) -> bool {
        self.volume_jump().is_some() || self.thin_last_layer().is_some() || !self.geometry_faults().is_empty()
    }
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let (SolverKind::Fv, Some(m), Some(q)) = (f.solver, &f.fv_mesh, &f.mesh_quality) else { return };
    let node = NodePath::new(&["meshes", &m.mesh]);
    let faults = q.geometry_faults();
    if !faults.is_empty() {
        let hint = match m.source {
            FvSource::File => "Check cell closure and face orientation in the source mesher. Repair the affected elements, import the mesh again and run Check mesh before solving.",
            _ => "Inspect the affected region for collapsed cells, narrow gaps and reversed faces. Repair the geometry or refine locally, regenerate and run Check mesh before solving.",
        };
        let message = format!("mesh \"{}\" fails the geometry check ({})", m.mesh, faults.join(", "));
        v.push(Issue::warning(node, message).rule("bp.mesh.invalid_geometry").hint(hint));
        // Ratios involving invalid geometry can be meaningless. Check them after repair.
        return;
    }

    if let Some(r) = q.volume_jump() {
        let mut message = format!("mesh \"{}\" has a minimum neighbour volume ratio of {r:.4e}", m.mesh);
        if r.recip().is_finite() {
            message.push_str(&format!(" (about {:.0} to 1)", r.recip()));
        }
        if let Some(n) = q.volume_jump_cells.filter(|&n| n > 0) {
            let cells = if n == 1 { "cell" } else { "cells" };
            message.push_str(&format!(". {n} smaller {cells} at or below 0.01"));
        }
        let action = match m.source {
            FvSource::File => "Grade the sizes on the coarse side in the source mesher, then import and check the new mesh.",
            FvSource::Block => "Check the block dimensions and cell counts. Use an automated mesh if a local size transition is needed.",
            FvSource::Automated if q.adaptive_quality == Some(false) => "Try Adaptive mesh quality or refine the coarse side locally. Regenerate and compare the ratio, skewness and wall coverage.",
            _ => "Refine the coarse side locally and grade the change in cell size. Regenerate and compare the ratio and skewness.",
        };
        let hint = format!("Use Check mesh to locate the worst Volume change. {action}");
        let automated = matches!(m.source, FvSource::Automated);
        let issue = if automated { Issue::info(node.clone(), message) } else { Issue::warning(node.clone(), message) };
        let mut issue = issue.rule("bp.mesh.volume_change").hint(hint);
        if automated && q.adaptive_quality == Some(false) {
            // An explicit, undoable settings change. Regeneration remains a
            // separate decision and the stored report immediately goes stale.
            issue = issue.fix("Enable Adaptive mesh quality", "value.set", serde_json::json!({
                "node": node.0, "field": "adaptive_quality", "value": true
            }));
        }
        v.push(issue);
    }

    if let (FvSource::Automated, Some(r)) = (m.source, q.thin_last_layer()) {
        let message = format!("mesh \"{}\": at worst the last prism layer is {r:.3} times as thick as the next cell, below 0.2", m.mesh);
        let hint = "Most trimmed meshes have such a step. A larger prism ratio (up to 1.5) makes it smaller and keeps the target y+; smaller cells do not. The Advancing layers mesher has cells only two to three times as high as the last layer there. Runs at Draft, Standard and Final show how much the mesh matters to your answer.";
        v.push(Issue::info(node, message).rule("bp.mesh.layer_transition").hint(hint));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, FvMesh};
    use fluidcraft_case::Severity;

    fn findings(source: FvSource, q: MeshQualityFacts) -> Vec<Issue> {
        let f = Facts {
            solver: SolverKind::Fv,
            fv_mesh: Some(FvMesh { mesh: "Body".into(), source, automated_alternative: None, layers: None, thin: None }),
            mesh_quality: Some(q),
            ..Default::default()
        };
        advise(&f).into_iter().filter(|i| matches!(i.rule.as_str(), "bp.mesh.invalid_geometry" | "bp.mesh.volume_change" | "bp.mesh.layer_transition")).collect()
    }

    #[test]
    fn measured_jump_is_independent_of_layer_thickness_and_legacy_bad_cell_count() {
        let mut q = MeshQualityFacts { min_volume_change: Some(0.00622), volume_jump_cells: Some(72), adaptive_quality: Some(false), ..Default::default() };
        let issues = findings(FvSource::Automated, q.clone());
        assert_eq!(issues.len(), 1);
        let i = &issues[0];
        assert_eq!(i.rule, "bp.mesh.volume_change");
        assert_eq!(i.severity, Severity::Info, "a run copes with it on an automated mesh");
        let fix = i.fix.as_ref().unwrap();
        assert_eq!(fix.command, "value.set");
        assert_eq!(fix.params, serde_json::json!({"node": "meshes/Body", "field": "adaptive_quality", "value": true}));
        assert!(i.hint.as_deref().unwrap().contains("Adaptive mesh quality"));
        assert!(i.message.contains("161 to 1") && i.message.contains("72 smaller cells"));
        q.adaptive_quality = Some(true);
        q.last_layer = Some(0.1);
        let issues = findings(FvSource::Automated, q);
        assert_eq!(issues.len(), 2);
        assert!(issues[0].fix.is_none());
        assert!(!issues[0].hint.as_deref().unwrap().contains("Adaptive mesh quality"));
        assert_eq!(issues[1].rule, "bp.mesh.layer_transition");
        assert_eq!(issues[1].severity, Severity::Info);
        assert!(issues[1].hint.as_deref().unwrap().contains("target y+"));
    }

    #[test]
    fn thresholds_and_missing_checks_match_the_mesh_report() {
        let mut q = MeshQualityFacts::default();
        assert!(!q.needs_attention());
        q.min_volume_change = Some(0.01001);
        q.last_layer = Some(0.2);
        assert!(findings(FvSource::Automated, q.clone()).is_empty());
        q.min_volume_change = Some(0.01);
        let issues = findings(FvSource::File, q);
        assert_eq!(issues.len(), 1);
        assert_eq!(issues[0].severity, Severity::Warning, "whoever made the file can even it out");
        assert!(issues[0].hint.as_deref().unwrap().contains("source mesher"));
        assert!(issues[0].fix.is_none());
        assert!(!issues[0].message.contains("smaller cells"));
    }

    #[test]
    fn invalid_geometry_takes_priority_even_in_old_reports() {
        for q in [
            MeshQualityFacts { invalid_cells: Some(1), ..Default::default() },
            MeshQualityFacts { invalid_boundary_faces: Some(2), ..Default::default() },
            MeshQualityFacts { invalid_internal_faces: Some(3), ..Default::default() },
            MeshQualityFacts { max_non_orthogonality: Some(175.0), ..Default::default() },
            MeshQualityFacts { min_volume: Some(0.0), ..Default::default() },
        ] {
            assert!(q.needs_attention());
            let issues = findings(FvSource::File, MeshQualityFacts { min_volume_change: Some(0.001), ..q });
            assert_eq!(issues.len(), 1);
            assert_eq!(issues[0].rule, "bp.mesh.invalid_geometry");
            assert_eq!(issues[0].severity, Severity::Warning);
            assert!(issues[0].fix.is_none() && issues[0].hint.as_deref().unwrap().contains("source mesher"));
        }
    }
}
