// SPDX-License-Identifier: AGPL-3.0-or-later
//! Opt-in trimmed wall refinement. Relaxation changes the wall that the
//! layer builder sees, so assess the complete stack before accepting a run.
use super::{
    mesh_error, trimmed, AutoMesh, LayerReport, LayerSpec, MeshPlan, OctreeSpec, PolyMesh,
    Progress, TrimmedStage,
};
use fluidcraft_mesh::{layers::add_layers_preserving_first, octree, quality::audit, MeshError};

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
    snapped: &PolyMesh,
    spec: &LayerSpec,
    progress: &Progress,
) -> Result<((PolyMesh, LayerReport), bool), String> {
    let mut reason = String::new();
    for (mesh, retry) in [(merged, false), (snapped, true)] {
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
        match add_layers_preserving_first(mesh, spec, progress) {
            Ok((m, r))
                if r.unlayered_faces == 0
                    && r.layers == spec.layers
                    && r.prism_cells == expected * spec.layers =>
            {
                return Ok(((m, r), retry));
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

fn accept(candidate: &AutoMesh) -> Result<(), String> {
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

pub(super) fn generate(
    plan: &MeshPlan,
    spec: &OctreeSpec,
    progress: &Progress,
    observe: &mut impl FnMut(TrimmedStage, &PolyMesh),
) -> Result<AutoMesh, String> {
    let mut reasons = Vec::new();
    // Refined wall owners gave better skew with a shorter slide. Otherwise
    // start with the usual 60. Rebuild on rejection to avoid retaining an
    // extra full octree mesh throughout snapping and layer growth.
    let (out, split) = octree::generate_wall_resolved(spec, progress).map_err(mesh_error)?;
    let mut first = Some(out);
    let passes = if split == 0 {
        [60, 45, 30]
    } else {
        [45, 30, 60]
    };
    for (i, relax) in passes.into_iter().enumerate() {
        progress.check().map_err(mesh_error)?;
        let tree = match first.take() {
            Some(m) => m,
            None => {
                octree::generate_wall_resolved(spec, progress)
                    .map_err(mesh_error)?
                    .0
            }
        };
        let attempt = trimmed(plan, tree, relax, progress, observe).and_then(|m| {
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
            Err(reason) => reasons.push(format!("{relax} passes ({reason})")),
        }
    }
    Err(format!("Adaptive mesh quality rejected every attempt. {}. Refine the wall locally or review the requested stack thickness.", reasons.join(", ")))
}
