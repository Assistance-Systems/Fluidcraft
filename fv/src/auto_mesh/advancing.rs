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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::auto_mesh::{generate as mesh, plan_with, Flow};
    use fluidcraft_case::setup::{AutoMeshControls, Domain, SurfaceControl, SurfaceLayers};

    const FLOW: Flow = Flow { speed: 10.0, nu: 1.5e-5, y_plus: 30.0, resolve_wall: false, inviscid: false };

    /// The faces of a block, by twos: x-, x+, y-, y+, z-, z+.
    fn faces(lo: V3, hi: V3) -> Vec<[V3; 3]> {
        let c = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] });
        [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]].iter().flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]]).collect()
    }

    fn made(parts: &[(String, Vec<[V3; 3]>)], surfaces: Vec<SurfaceControl>, layers: usize) -> (MeshPlan, AutoMesh) {
        let controls = AutoMeshControls { mesher: Mesher::AdvancingLayers, surfaces, ..Default::default() };
        let p = plan_with(parts, &Domain::automatic(), 0.25, layers, &controls, FLOW).unwrap();
        let a = mesh(&p).unwrap();
        (p, a)
    }

    #[test]
    fn a_block_with_named_sides_gets_whole_layers_and_keeps_its_sides() {
        let all = faces([0.0; 3], [1.0, 0.4, 0.4]);
        let parts = [("Block/Top".to_string(), all[10..].to_vec()), ("Block/Sides".to_string(), all[..10].to_vec())];
        let (p, a) = made(&parts, vec![], 0);
        assert!(a.warnings.is_empty() && a.quality.bad_cells == 0, "{:?} {:?}", a.warnings, a.quality);
        assert_eq!((a.layers.layers, a.layers.unlayered_faces, a.layers.thinned_points), (p.prism_layers.value, 0, 0), "{:?}", a.layers);
        let area = |n: &str| a.mesh.patch(n).unwrap().faces().map(|f| fluidcraft_mesh::geom::norm(a.mesh.face_areas()[f])).sum::<f64>();
        assert!((area("Block/Top") - 0.4).abs() < 1e-9 && (area("Block/Sides") - 1.52).abs() < 1e-9, "{} {}", area("Block/Top"), area("Block/Sides"));
        // every side of the domain is there under its own name
        assert!(fluidcraft_case::setup::DOMAIN_SURFACES.iter().all(|s| a.mesh.patch(s).is_some_and(|p| p.len > 0)));
    }

    #[test]
    fn a_part_with_its_layers_off_gets_none() {
        let parts = [("A/surface".to_string(), faces([0.0; 3], [1.0, 0.4, 0.4])), ("B/surface".to_string(), faces([1.4, 0.0, 0.0], [2.0, 0.4, 0.4]))];
        let off = SurfaceControl { name: "B".into(), surfaces: vec!["B/*".into()], size: None, prism_layers: SurfaceLayers::Off };
        let (p, a) = made(&parts, vec![off], 4);
        let (wa, wb) = (a.mesh.patch("A/surface").unwrap().len, a.mesh.patch("B/surface").unwrap().len);
        assert!(wa > 0 && wb > 0 && a.quality.bad_cells == 0, "{:?}", a.quality);
        // B's cells are the core's own: as thick as its surface cells, where A's are layers
        let near = |n: &str| { let w = a.mesh.patch(n).unwrap(); w.faces().map(|f| a.mesh.cell_volumes()[a.mesh.owner()[f]] / fluidcraft_mesh::geom::norm(a.mesh.face_areas()[f])).sum::<f64>() / w.len as f64 };
        assert!((near("A/surface") / p.first_layer.value - 1.0).abs() < 0.3 && near("B/surface") > 3.0 * p.first_layer.value, "{} {} {}", near("A/surface"), near("B/surface"), p.first_layer.value);
        assert_eq!(a.layers.prism_cells, 4 * wa, "{:?}", a.layers);
    }

    #[test]
    fn a_surface_with_a_hole_goes_to_the_polyhedral_mesher_with_a_warning() {
        let mut t = faces([0.0; 3], [1.0, 0.4, 0.4]);
        t.pop();
        let (_, a) = made(&[("Part/surface".to_string(), t)], vec![], 2);
        assert!(a.warnings[0].contains("advancing layer mesher could not be used") && a.quality.cells > 0, "{:?}", a.warnings);
    }
}
