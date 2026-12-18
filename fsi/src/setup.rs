// SPDX-License-Identifier: AGPL-3.0-or-later
//! Builds the coupled solver from the case: the structural model of the case's FSI coupling,
//! and the finite-volume flow solver with it.

use crate::beam::Beam;
use crate::flow::FsiSolver;
use crate::modal::Modal;
use crate::mount::SpringMount;
use crate::protocol::ExternalStructure;
use crate::solid::Solid;
use crate::structure::StructuralSolver;
use fluidcraft_case::fsi::{FsiCoupling, Structure};
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::setup::{Phases, Setup, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::PolyMesh;
use std::path::Path;

/// The structural model of `c`. A mode file's relative path is taken from `dir`; an external
/// solver is connected (or started) and greeted.
pub fn make_structure(c: &FsiCoupling, dir: &Path) -> Result<Box<dyn StructuralSolver>, String> {
    Ok(match &c.structure {
        Structure::Beam(b) => Box::new(Beam::new(b)?),
        Structure::Modal(m) => Box::new(Modal::new(m, dir)?),
        Structure::SpringMount(m) => Box::new(SpringMount::new(m)?),
        Structure::Solid(s) => Box::new(Solid::new(s)?),
        Structure::External(e) => Box::new(ExternalStructure::open(e, &c.name)?),
    })
}

/// The flow solver for region `region` of `setup` on `mesh`, coupled to the case's structure
/// (its first FSI coupling; the set-up checks allow one). Relative paths are taken from `dir`.
pub fn build(setup: &Setup, region: &str, mesh: PolyMesh, dir: &Path) -> Result<FsiSolver, SolverError> {
    let c = setup.fsi.iter().next().ok_or_else(|| SolverError::new("the case has no FSI coupling"))?;
    // the case's own checks first, so the run stops where the set-up check points
    if let Some(i) = fluidcraft_case::fsi::issues(setup).into_iter().find(|i| i.is_error()) {
        return Err(SolverError { node: Some(i.node.clone()), hint: i.hint.clone(), ..SolverError::new(i.message) });
    }
    let node = NodePath::new(&["fsi", &c.name]);
    let reg = setup.regions.by_name(region).ok_or_else(|| SolverError::new(format!("there is no region called {region}")))?;
    let phys = setup.physics.by_name(&reg.physics).ok_or_else(|| SolverError::new(format!("region {region} uses physics {}, which does not exist", reg.physics)))?;
    let rho = match &phys.phases {
        Phases::Single { material } => setup.materials.by_name(material).map(|m| m.density),
        _ => None,
    }
    .ok_or_else(|| SolverError { node: Some(node.clone()), ..SolverError::new("FSI runs with a single fluid of known density") })?;
    let transient = phys.time == Time::Transient;
    let fv = FvSolver::new(setup, region, mesh)?;
    let structure = make_structure(c, dir).map_err(|e| SolverError {
        node: Some(node.clone()),
        hint: Some("check the structure's settings; an external structural solver must be running and speak the FSI protocol, version 1 (docs/models/fsi.md)".into()),
        ..SolverError::new(format!("FSI \"{}\": {e}", c.name))
    })?;
    FsiSolver::new(fv, c, structure, transient, rho)
}
