// SPDX-License-Identifier: AGPL-3.0-or-later
//! Radiation from the case: the energy's radiation settings and the boundaries' emissivities
//! and radiation temperatures, as the finite-volume solver builds them
//! ([`crate::solver::FvSolver`]).
#![allow(clippy::result_large_err)]

use super::{s2s, Medium, Model, Radiation, Surface};
use crate::simple::Simple;
use crate::PatchKind;
use fluidcraft_case::radiation::RadiationModel;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Material, ThermalBc};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::NodePath;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// What a case boundary does with radiation.
pub fn surface_of(b: &Boundary, initial_temperature: f64) -> Option<Surface> {
    let r = b.radiation.unwrap_or_default();
    Some(match b.kind {
        BoundaryKind::Wall { .. } => Surface::Wall { emissivity: r.emissivity() },
        BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. } | BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } | BoundaryKind::TotalPressureInlet { .. } => {
            let own = match b.thermal {
                Some(ThermalBc::Temperature { value }) => Some(value),
                _ => None,
            };
            Surface::Open { temperature: r.temperature.or(own).unwrap_or(initial_temperature) }
        }
        BoundaryKind::Symmetry => Surface::Symmetry,
        _ => return None,
    })
}

/// Switch on the radiation of physics `phys` (fluid `mat`) on `flow`, whose temperature is
/// already a scalar, with the case boundary of every mesh patch in `boundaries`. Nothing
/// happens when the physics has no radiation.
pub fn attach(flow: &mut Simple, phys: &Continuum, mat: &Material, boundaries: &[(String, Boundary)], pnode: &str) -> Result<(), SolverError> {
    let Some(e) = &phys.energy else { return Ok(()) };
    let Some(r) = &e.radiation else { return Ok(()) };
    let enode = format!("{pnode}/energy");
    if let Some(p) = r.problem() {
        return Err(err(p, &enode, "fix the radiation settings of the physics' heat"));
    }
    let t = flow.scalar_index("T").ok_or_else(|| err("radiation needs the temperature, and the energy equation is not on", &enode, "switch heat on"))?;
    let th = mat.thermal.ok_or_else(|| err(format!("material {} has no heat properties", mat.name), &enode, "give the material its heat properties"))?;
    let rho_cp = mat.density * th.specific_heat;
    let mut surfaces = Vec::with_capacity(flow.m.mesh.patches().len());
    for p in flow.m.mesh.patches() {
        if p.kind == PatchKind::Empty {
            surfaces.push(Surface::Empty);
            continue;
        }
        let b = boundaries.iter().find(|(name, _)| *name == p.name).map(|x| &x.1).ok_or_else(|| {
            err(format!("mesh surface {} has no boundary for radiation (overset meshes do not carry radiation yet)", p.name), &enode, "switch radiation off for overset runs")
        })?;
        let s = surface_of(b, e.initial_temperature)
            .ok_or_else(|| err(format!("boundary {} does not take radiation", b.name), &enode, "use a wall, an inlet, an outlet or a symmetry plane"))?;
        if let Some(p) = b.radiation.and_then(|x| x.problem()) {
            return Err(err(p, &enode, "fix the boundary's radiation"));
        }
        surfaces.push(s);
    }
    let medium = Medium { absorption: r.absorption, scattering: r.scattering, refractive_index: r.refractive_index };
    let model = match r.model {
        RadiationModel::P1 => Model::P1,
        RadiationModel::DiscreteOrdinates => Model::DiscreteOrdinates { order: r.order as usize },
        RadiationModel::SurfaceToSurface => Model::SurfaceToSurface { rays: s2s::RAYS },
    };
    let medium = if matches!(model, Model::SurfaceToSurface { .. }) { Medium::TRANSPARENT } else { medium };
    let rad = Radiation::new(&flow.m, model, medium, surfaces, e.initial_temperature).map_err(|x| err(x, &enode, "check the radiation settings"))?;
    flow.set_radiation(t, rad, rho_cp, r.every() as usize).map_err(|x| err(x, &enode, "check the radiation settings"))
}
