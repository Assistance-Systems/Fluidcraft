// SPDX-License-Identifier: AGPL-3.0-or-later
//! A lifeboat drop on overset meshes: the sea (background) and the hull zone (body mesh) are
//! meshed from the sea plan, joined into one overset composite, and the hull zone follows the
//! boat while the sea stays put. This is what `body_mesh_motion = overset` runs; the
//! alternative, whole-domain motion, turns the whole sea with the boat.

use fluidcraft_case::motion::RigidBodyState;
use fluidcraft_case::setup::{SeaMesh, SeaPose, Setup};
use fluidcraft_fv::sea_mesh::{background, hull_for_sea, hull_in_pose, hull_zone, mesh_in_pose};
use fluidcraft_fv::vof::case::{free_surface_run_overset, CaseNames, OversetParts};
use fluidcraft_fv::vof::run::FreeSurfaceRun;
use fluidcraft_mesh::octree::generate;
use fluidcraft_mesh::{PolyMesh, V3};
use fluidcraft_motion::setup::StartPose;
use fluidcraft_overset::{rename_patches, Component, Composite, FreeSurfaceBand, MovingOverset, Settings, Severity};

/// Patch-name prefix of the hull zone's outer sides (its overset boundary).
pub const OVERSET_PREFIX: &str = "overset/";

/// The meshes of an overset drop, before the solver is built.
pub struct OversetSea {
    pub motion: MovingOverset,
    /// Hand-over patches of the hull zone.
    pub patches: Vec<String>,
    /// Pose of the boat in which the hull zone stands: the start of the run.
    pub reference: RigidBodyState,
    /// Preflight warnings of the assembly (errors stop the build).
    pub warnings: Vec<String>,
}

impl OversetSea {
    /// The meshes for the Studio mesh scene, cells coloured by their overset kind.
    pub fn view(&self) -> crate::overset_view::OversetView {
        crate::overset_view::OversetView::new(&self.motion.composite, &self.motion.assembly)
    }
}

/// The hull zone's octree sides become its overset boundary.
fn hand_over_names(mesh: &PolyMesh) -> Result<(PolyMesh, Vec<String>), String> {
    let rename = |n: &str| n.strip_prefix("domain/").map_or(n.to_string(), |s| format!("{OVERSET_PREFIX}{s}"));
    let m = rename_patches(mesh, rename).map_err(|e| e.to_string())?;
    let patches = m.patches().iter().filter(|p| p.name.starts_with(OVERSET_PREFIX) && p.len > 0).map(|p| p.name.clone()).collect();
    Ok((m, patches))
}

/// Mesh the sea and the hull zone for `hull` (triangles in metres, as drawn: CG at the body's
/// `cg`) and assemble them with the boat where it starts: the sea is refined round it there, and
/// the hull zone, meshed in the pose the plan draws it in, is put there. `hull_name` is the
/// hull's surface name (its wall boundary lists it); `level` the calm-water level.
pub fn mesh(sea: &SeaMesh, hull: &[[V3; 3]], hull_name: &str, start: &StartPose, level: f64) -> Result<OversetSea, String> {
    let drawn = match sea.pose.value {
        SeaPose::HandOff => start.state,
        SeaPose::Drawn => start.reference,
    };
    let bg = generate(&background(sea, &hull_in_pose(hull, &start.reference, &start.state))).map_err(|e| format!("meshing the sea: {e}"))?;
    let hz = generate(&hull_zone(sea, &hull_for_sea(sea, hull, &start.reference, &start.state), hull_name)).map_err(|e| format!("meshing the hull zone: {e}"))?;

    let (mut hz, patches) = hand_over_names(&hz.mesh)?;
    mesh_in_pose(&mut hz, &drawn, &start.state);
    let refs: Vec<&str> = patches.iter().map(String::as_str).collect();
    let composite = Composite::new(vec![Component::background("Sea", bg.mesh), Component::body("Hull zone", hz, &refs, &[hull_name])]).map_err(|e| e.to_string())?;
    let settings = Settings { free_surface: Some(FreeSurfaceBand::from_sea_mesh(sea, level)), ..Default::default() };
    let motion = MovingOverset::new(composite, settings).with_body(1, 0, start.state);
    let (errors, warnings): (Vec<_>, Vec<_>) = motion.assembly.issues.iter().partition(|f| f.severity == Severity::Error);
    if let Some(e) = errors.first() {
        return Err(format!("overset: {} {}", e.message, e.fix));
    }
    let warnings = warnings.iter().map(|f| format!("overset: {} {}", f.message, f.fix)).collect();
    Ok(OversetSea { motion, patches, reference: start.state, warnings })
}

/// The free-surface run on the overset meshes; the hull zone follows body 0 from `start`. The
/// names say, among other things, why the run is laminar although the physics has a turbulence
/// model ([`CaseNames::turbulence_note`]).
#[allow(clippy::result_large_err)]
pub fn run(setup: &Setup, region: &str, sea: OversetSea, start: &StartPose) -> Result<(FreeSurfaceRun, CaseNames), fluidcraft_case::solver::SolverError> {
    let mesh = sea.motion.composite.mesh.clone();
    let parts = OversetParts { patches: sea.patches, constraint: sea.motion.assembly.clone(), motion: Box::new(sea.motion), pose: start.state };
    free_surface_run_overset(setup, region, mesh, parts)
}
