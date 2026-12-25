// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mesh of a plan by the advancing layer mesher ([`fluidcraft_mesh::advancing`]): the plan's
//! surface sizes and prism layers handed over, and what it could not do put into words.
//!
//! It needs a surface with an inside. Where the parts have none that is clear (a surface with holes,
//! parts that run through each other or touch along a line) the plan goes to the polyhedral mesher,
//! which needs less of them, with a warning that says why.

use super::{cell_limit, cells_per_cube, cube_limit, generate_cut, m, mesh_error, summary, AutoMesh, MeshPlan};
use crate::V3;
use fluidcraft_case::setup::Mesher;
use fluidcraft_mesh::advancing::{Skin, Stack};
use fluidcraft_mesh::octree::OctreeSpec;
use fluidcraft_mesh::progress::{Progress, Stage};
use fluidcraft_mesh::snap::SnapReport;
use fluidcraft_mesh::MeshError;

pub fn generate(plan: &MeshPlan, spec: &OctreeSpec, progress: &Progress) -> Result<AutoMesh, String> {
    let mesher = plan.controls.mesher;
    let spec = &{
        let mut s = spec.clone();
        s.max_cells = s.max_cells.min(cube_limit(mesher));
        s.cells_per_cube = cells_per_cube(mesher);
        s
    };
    let skins = skins(plan);
    let stack = Stack { layers: plan.prism_layers.value, first: plan.first_layer.value, ratio: plan.prism_ratio.value };
    let (mesh, layers) = match fluidcraft_mesh::advancing::generate(&skins, spec, &stack, progress) {
        Ok(made) => made,
        Err(MeshError::Topology(why)) if !too_many(&why) => {
            // the other way takes surfaces this one does not
            let mut other = plan.clone();
            other.controls.mesher = Mesher::Polyhedral;
            let mut made = generate_cut(&other, spec, progress)?;
            made.warnings.insert(0, format!("the advancing layer mesher could not be used ({why}), so the mesh was made by the polyhedral mesher: its cells do not follow sharp edges"));
            return Ok(made);
        }
        Err(e) => return Err(mesh_error(e)),
    };
    progress.check().map_err(mesh_error)?;
    progress.at(Stage::Check, 0.5);
    let mut warnings = plan.warnings();
    let quality = summary(&mesh);
    if quality.cells > cell_limit(mesher) * 2 {
        return Err(format!("the mesh has {} cells, more than this mesher's limit: a larger base size or surface size keeps it under", quality.cells));
    }
    if quality.bad_cells > 0 {
        warnings.push(format!("{} cells have a face above 70° non-orthogonality or no volume", quality.bad_cells));
    }
    if let Some(q) = quality.detail.as_ref().filter(|q| !q.ok()) {
        warnings.push(format!("the mesh has cells that are not closed (the faces of a cell leave a gap of up to {:.0e} of their area): the solver cannot use it; try the other mesher or another base size", q.max_open_ratio));
    }
    let stacks = layers.prism_cells / layers.layers.max(1);
    if layers.thin_faces * 10 > stacks && stacks > 0 {
        warnings.push(format!(
            "the prism layers are under half their planned thickness of {} on {} of {stacks} wall faces ({:.0}%): another wall stands close ahead of them there, or the surface folds inwards; fewer layers or a thinner first layer fit",
            m(layers.thickness),
            layers.thin_faces,
            100.0 * layers.thin_faces as f64 / stacks as f64
        ));
    }
    progress.at(Stage::Check, 1.0);
    Ok(AutoMesh { mesh, quality, snap: SnapReport::default(), layers, adaptation: None, warnings })
}

/// A mesh with too many cells is refused, not made another way.
fn too_many(why: &str) -> bool {
    why.contains("limit") || why.contains("more than")
}

/// The plan's surfaces with the cell size on each of their triangles.
fn skins(plan: &MeshPlan) -> Vec<Skin> {
    let local = plan.local_refinement();
    plan.parts
        .iter()
        .enumerate()
        .map(|(i, (name, tris))| {
            let own = plan.surfaces.get(i);
            let mut sizes = vec![own.map_or(plan.surface_size.value, |s| s.size); tris.len()];
            for (size, finer) in &local[i] {
                for &t in finer {
                    sizes[t] = sizes[t].min(*size);
                }
            }
            let triangles: Vec<[V3; 3]> = tris.clone();
            Skin { name: name.clone(), triangles, sizes, layers: own.is_none_or(|s| s.layers) }
        })
        .collect()
}
