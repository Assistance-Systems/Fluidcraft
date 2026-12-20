// SPDX-License-Identifier: AGPL-3.0-or-later
//! Opt-in trimmed wall refinement. Relaxation changes the wall that the
//! layer builder sees, so assess the complete stack before accepting a run.
use super::{
    mesh_error, trimmed, AutoMesh, LayerReport, LayerSpec, MeshPlan, OctreeSpec, PolyMesh,
    Progress, TrimmedStage,
};
use fluidcraft_mesh::{
    layers::{add_layers_at_features, add_layers_preserving_first},
    octree,
    quality::audit,
    MeshError,
};

#[derive(Debug, Clone, Copy)]
pub struct Adaptation {
    pub split_wall_cells: usize,
    pub relaxation_passes: usize,
    pub attempts: usize,
}

pub(super) fn check_geometry(stage: &str, mesh: &PolyMesh) -> Result<(), String> {
    let a = audit::inspect(mesh);
    if !a.valid() {
        return Err(format!(
            "{stage} left {} invalid cells, {} invalid internal faces and {} invalid boundary faces",
            a.invalid_cells.len(), a.invalid_internal.len(), a.invalid_boundary.len()
        ));
    }
    Ok(())
}

/// A folded stack on a merged corner can still stand on the original
/// snapped faces. Never substitute fewer layers or accept a bare wall.
pub(super) fn grow(
    merged: &PolyMesh,
    snapped: Option<&PolyMesh>,
    spec: &LayerSpec,
    feature_retry: bool,
    progress: &Progress,
) -> Result<((PolyMesh, LayerReport), bool), String> {
    let mut reason = String::new();
    // Merging can leave every face unchanged. Do not repeat an identical
    // layer search on the same geometry in that case.
    for (mesh, retry) in std::iter::once((merged, false)).chain(snapped.map(|m| (m, true))) {
        progress.check().map_err(mesh_error)?;
        let expected: usize = spec
            .patches
            .iter()
            .filter_map(|p| mesh.patch(p))
            .map(|p| p.len)
            .sum();
        if expected == 0
            || spec
                .patches
                .iter()
                .any(|p| mesh.patch(p).is_none_or(|p| p.len == 0))
        {
            return Err("a requested wall has no faces, reduce the surface cell size".into());
        }
        let builder = if feature_retry {
            add_layers_at_features
        } else {
            add_layers_preserving_first
        };
        match builder(mesh, spec, progress) {
            Ok((m, mut r))
                if r.unlayered_faces == 0
                    && r.layers == spec.layers
                    && r.prism_cells == expected * spec.layers =>
            {
                // Coverage alone does not establish that the neighbouring
                // centre lies on the core side of each outer cap.
                r.handoff =
                    fluidcraft_mesh::optimise::transition::handoff::measure(&m, &spec.patches, &r);
                if r.handoff.is_some() {
                    return Ok(((m, r), retry));
                }
                reason =
                    "could not trace complete prisms with positive cap and core heights".into();
            }
            Ok((_, r)) => {
                reason = format!("{} prism cells on {expected} wall faces with {} requested layers, {} faces uncovered",
                    r.prism_cells, spec.layers, r.unlayered_faces);
            }
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled.to_string()),
            Err(e) => reason = e.to_string(),
        }
    }
    Err(reason)
}

pub(super) fn accept(candidate: &AutoMesh) -> Result<(), String> {
    let a = audit::inspect(&candidate.mesh);
    let q = &candidate.quality;
    if !a.valid() {
        return Err(format!(
            "{} invalid cells and {} invalid faces",
            a.invalid_cells.len(),
            a.invalid_internal.len() + a.invalid_boundary.len()
        ));
    }
    if a.severe_boundary != 0
        || a.stretched_cells != 0
        || !a.jumps.is_empty()
        || !(q.max_non_orthogonality < 60.0 && q.max_skewness < 0.5)
    {
        return Err(format!(
            "max angle {:.2}°, skewness {:.5}, {} boundary faces over 70°, {} stretched cells, {} cells at volume jumps",
            q.max_non_orthogonality, q.max_skewness, a.severe_boundary, a.stretched_cells, a.worst_jumps().count()
        ));
    }
    Ok(())
}

/// Snapping changes coordinates only. Keep the pre-merge topology that
/// the layer fallback already needs, so a rejected trial can reuse it.
#[derive(Default)]
pub(super) struct Trial {
    pub feature_retry: bool,
    pub exact_diagonal: bool,
    pub snapped: Option<PolyMesh>,
}

pub(super) fn generate(
    plan: &MeshPlan,
    spec: &OctreeSpec,
    progress: &Progress,
    observe: &mut impl FnMut(TrimmedStage, &PolyMesh),
) -> Result<AutoMesh, String> {
    let mut reasons = Vec::new();
    // Refined wall owners gave better skew with a shorter slide. Otherwise
    // start with the usual 60. Save coordinates, not another full mesh.
    let (out, split) = octree::generate_wall_resolved(spec, progress).map_err(mesh_error)?;
    let points = out.mesh.points().to_vec();
    let mut next = Some(out);
    let passes = if split == 0 {
        [60, 45, 30]
    } else {
        [45, 30, 60]
    };
    let mut skew_retry = false;
    for (i, usual) in passes.into_iter().enumerate() {
        // More tangential smoothing can pull the wall polygons out of
        // shape. Try a short slide and bounded corner offsets only after
        // a complete but skewed first candidate. Keep the three-try cap.
        let feature_retry = i == 1 && skew_retry;
        let relax = if feature_retry { 5 } else { usual };
        progress.check().map_err(mesh_error)?;
        let tree = match next.take() {
            Some(m) => m,
            None => {
                octree::generate_wall_resolved(spec, progress)
                    .map_err(mesh_error)?
                    .0
            }
        };
        let mut trial = Trial {
            feature_retry,
            exact_diagonal: false,
            snapped: None,
        };
        let sizes = tree.sizes.clone();
        let warnings = tree.warnings.clone();
        let attempt = trimmed(plan, tree, relax, &mut trial, progress, observe).and_then(|m| {
            skew_retry = m.layers.prism_cells > 0 && m.quality.max_skewness >= 0.5;
            accept(&m)?;
            Ok(m)
        });
        progress.check().map_err(mesh_error)?;
        match attempt {
            Ok(mut m) => {
                m.adaptation = Some(Adaptation {
                    split_wall_cells: split,
                    relaxation_passes: relax,
                    attempts: i + 1,
                });
                return Ok(m);
            }
            Err(reason) => {
                reasons.push(format!("{relax} passes ({reason})"));
                // Failure before the merge leaves no fallback topology.
                // The next iteration then reconstructs the tree normally.
                if i + 1 < passes.len() {
                    if let Some(mut mesh) = trial.snapped {
                        mesh.set_points(points.clone());
                        next = Some(octree::OctreeMesh {
                            mesh,
                            sizes,
                            warnings,
                        });
                    }
                }
            }
        }
    }
    // One topology retry, only for recognised geometry. Unlike the
    // octree this grid is assembled with all its wall layers in place.
    if super::clearance::eligible(plan) {
        let result = super::clearance::generate(plan, progress);
        progress.check().map_err(mesh_error)?;
        match result {
            Ok(mut m) => {
                if let Some(info) = &mut m.adaptation {
                    info.attempts += passes.len();
                }
                observe(
                    TrimmedStage::Layers {
                        from_snapped: false,
                    },
                    &m.mesh,
                );
                return Ok(m);
            }
            Err(e) => reasons.push(format!("panel clearance ({e})")),
        }
    } else if super::diagonal::eligible(spec) {
        let result = super::diagonal::retry(plan, spec, progress, observe, passes.len());
        progress.check().map_err(mesh_error)?;
        match result.and_then(|m| {
            accept(&m)?;
            Ok(m)
        }) {
            Ok(m) => return Ok(m),
            Err(e) => reasons.push(format!("diagonal ({e})")),
        }
    }
    Err(format!("Adaptive mesh quality rejected every attempt. {}. Refine the wall locally or review the requested stack thickness.", reasons.join(", ")))
}
