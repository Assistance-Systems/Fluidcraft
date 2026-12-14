// SPDX-License-Identifier: AGPL-3.0-or-later
//! What the latest run shows about the rough walls, for the advisor's
//! `bp.mesh.roughness_first_cell`: how far the centres of the cells next to each rough wall lie
//! from it (the run's wall distance in the cells its mesh patches belong to).

use crate::session::Session;
use fluidcraft_advisor::{FirstCells, RoughnessFacts};
use fluidcraft_post::data::ZoneMesh;

/// Fill in [`fluidcraft_advisor::RoughWall::first_cells`] for the rough walls of the first
/// region (the one the finite-volume solver runs) from the session's latest run. Call it only
/// when that run belongs to the setup as it is.
pub(super) fn first_cells(s: &Session, f: &mut RoughnessFacts) {
    let Some(region) = s.case.setup.regions.get(0).map(|r| r.name.clone()) else {
        return;
    };
    let Some(run) = s.run.as_ref() else { return };
    run.progress(|p| {
        let Some(set) = p.fields.as_ref() else { return };
        let Some(z) = set.zones.first() else { return };
        let (ZoneMesh::Poly(m), Some(d)) = (&z.mesh, z.field("Wall distance")) else {
            return;
        };
        let owner = m.owner();
        for w in f.walls.iter_mut().filter(|w| w.region == region) {
            // a patch carries the boundary's name or one of its surfaces (fv/src/solver.rs)
            let cells: Vec<f64> = m
                .patches()
                .iter()
                .filter(|p| p.name == w.boundary || w.surfaces.contains(&p.name))
                .flat_map(|p| p.faces())
                .filter_map(|face| owner.get(face).and_then(|c| d.values.get(*c)).copied())
                .collect();
            w.first_cells = FirstCells::of(&cells, w.roughness.sand_grain_height());
        }
    });
}
