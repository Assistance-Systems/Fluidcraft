// SPDX-License-Identifier: AGPL-3.0-or-later
//! Parts that are thin for their length and have too few cells across, for `bp.mesh.thin_part`.

use fluidcraft::case::Case;
use fluidcraft_advisor::ThinParts;
use fluidcraft_case::rotation::rotating_zones;
use fluidcraft_case::setup::{part_length, AutoMeshControls, MeshLevel};
use fluidcraft_fv::auto_mesh::thin::{Thin, TOO_FEW};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};

/// The automatic cell size on the parts of `case`, m, from the base size `base`: finer on parts that are thin for their
/// length.
pub(super) fn surface_size(case: &Case, base: f64) -> f64 {
    let thin = crate::session::case_part_geometry(case).and_then(|part| {
        let length = part_length([0, 1, 2].map(|a| part.hi[a] - part.lo[a]));
        Thin::new(part.thin()?, length)
    });
    thin.map_or(base / 16.0, |t| t.surface_size(base))
}

/// The parts of `case`, where they are thin for their length and the cells that `controls` and the base size
/// `base_size` (0: automatic) give them are too large for that. None in a case made for how hot a part gets.
pub(super) fn parts(case: &Case, base_size: f64, controls: &AutoMeshControls) -> Option<ThinParts> {
    if case.fluid_inside() || case.meshes_from_sea_plan() || super::for_its_temperature(case) {
        return None;
    }
    let part = crate::session::case_part_geometry(case)?;
    let length = part_length([0, 1, 2].map(|a| part.hi[a] - part.lo[a]));
    let thin = Thin::new(part.thin()?, length)?;
    let base = if base_size > 0.0 { base_size } else { controls.level.base_size(length) };
    let usual = controls.surface_size.map_or(thin.surface_size(base), |s| s.metres(base));
    // on average, where some of the surfaces have a size of their own
    let own: Vec<f64> = part.groups.iter().map(|g| controls.size_on(g).map_or(usual, |s| s.metres(base))).collect();
    let stream = stream(case);
    let (mut area, mut sizes, mut shown) = (0.0, 0.0, 0.0);
    for (t, g) in part.tris.iter().zip(&part.tri_group) {
        let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
        let a = norm(n);
        area += a;
        sizes += a * own.get(*g as usize).unwrap_or(&usual);
        shown += stream.map_or(0.0, |w| dot(n, w).abs());
    }
    let across = thin.thickness * area / sizes;
    let draft = controls.level == MeshLevel::Draft && controls.surface_size.is_none() && base_size <= 0.0;
    (across < TOO_FEW).then_some(ThinParts { thickness: thin.thickness, across, needs: thin.needs, draft, facing: stream.map(|_| shown / area) })
}

/// The way the flow goes that meets the parts. None where they turn or move in it: a propeller's blades face its axis, and still
/// cut the air with their edges.
pub(super) fn stream(case: &Case) -> Option<[f64; 3]> {
    let r = case.setup.regions.get(0)?;
    if !rotating_zones(r).is_empty() || case.setup.moving_bodies() {
        return None;
    }
    r.main_inlet().and_then(|b| b.inflow_direction()).or_else(|| r.boundaries.iter().find_map(|b| b.given_direction()))
}
