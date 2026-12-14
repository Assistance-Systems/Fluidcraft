// SPDX-License-Identifier: AGPL-3.0-or-later
//! Phase change from the case: a fluid material's melting and solidification as the
//! finite-volume solver builds it ([`crate::solver::FvSolver`]), its fields for scenes and what a
//! run reports at the end.
#![allow(clippy::result_large_err)]

use super::Properties;
use crate::simple::Simple;
use fluidcraft_case::checkpoint::{CheckpointError, Reader};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::setup::{Continuum, Material, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::NodePath;

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError {
        node: Some(NodePath(node.into())),
        hint: Some(hint.into()),
        ..SolverError::new(message)
    }
}

/// Let material `mat` of physics `phys` melt and solidify on `flow`, whose temperature is
/// already a scalar. Nothing happens when the material has no phase change. An error when the
/// run cannot take it: no heat, a steady run, an overset mesh (`overset`).
pub fn attach(
    flow: &mut Simple,
    phys: &Continuum,
    mat: &Material,
    overset: bool,
    pnode: &str,
) -> Result<(), SolverError> {
    let Some(pc) = mat.phase_change else {
        return Ok(());
    };
    let mnode = format!("materials/{}", mat.name);
    if let Some(p) = pc.problem() {
        return Err(err(
            format!("phase change of {}: {p}", mat.name),
            &mnode,
            "fix the material's phase change (material.phase_change)",
        ));
    }
    if phys.energy.is_none() {
        return Err(err(
            format!(
                "material {} melts and solidifies, which needs the temperature",
                mat.name
            ),
            pnode,
            "switch heat on (energy.set)",
        ));
    }
    if phys.time != Time::Transient {
        return Err(err(format!("material {} melts and solidifies: the front moves in time, so the run must be transient", mat.name), pnode, "make the physics transient"));
    }
    if overset {
        return Err(err(
            "melting and solidification do not run on overset (moving) meshes yet",
            pnode,
            "use one fixed mesh, or switch the phase change off",
        ));
    }
    let th = mat.thermal.ok_or_else(|| {
        err(
            format!("material {} has no heat properties", mat.name),
            &mnode,
            "give the material its specific heat, conductivity and expansion",
        )
    })?;
    let t = flow.scalar_index("T").ok_or_else(|| {
        err(
            "phase change needs the temperature, and the energy equation is not on",
            pnode,
            "switch heat on",
        )
    })?;
    let props = Properties::new(&pc, mat.density, &th)
        .map_err(|e| err(e, &mnode, "fix the material's phase change"))?;
    flow.set_phase_change(t, props)
        .map_err(|e| err(e, &mnode, "fix the material's phase change"))
}

/// The liquid and solid fractions for scenes.
pub fn fields(flow: &Simple, cells: &mut Vec<(FieldInfo, Vec<f64>)>) {
    let Some(pc) = &flow.phase_change else { return };
    let info = |name: &str| FieldInfo {
        name: name.into(),
        unit: String::new(),
        components: 1,
    };
    let beta = pc.liquid_fraction();
    let solid = beta.iter().map(|b| 1.0 - b).collect();
    cells.push((info("Liquid fraction"), beta));
    cells.push((info("Solid fraction"), solid));
}

/// The liquid or solid fraction ("Liquid fraction", "Solid fraction") in cell `c`.
pub fn cell_value(flow: &Simple, name: &str, c: usize) -> Option<f64> {
    let b = flow
        .phase_change
        .as_ref()?
        .liquid_fraction()
        .get(c)
        .copied()?;
    match name {
        "Liquid fraction" => Some(b),
        "Solid fraction" => Some(1.0 - b),
        _ => None,
    }
}

/// Read the liquid fraction from a checkpoint (after the temperature).
pub fn load(flow: &mut Simple, r: &Reader) -> Result<(), CheckpointError> {
    let Some(pc) = flow.phase_change.as_deref_mut() else {
        return Ok(());
    };
    pc.load(r, &flow.scalars[pc.scalar].field.cells)
}

/// What the run says at the end: the liquid volume now and at the start, and the mass that
/// melted or froze, ρ_l ΔV (`rho` the liquid's density, kg/m³).
pub fn report_lines(flow: &Simple, rho: f64) -> Vec<String> {
    let Some(pc) = &flow.phase_change else {
        return vec![];
    };
    let m = &flow.m;
    let total: f64 = m.mesh.cell_volumes().iter().sum();
    let now = pc.liquid_volume(m);
    let change = now - pc.start_liquid;
    let share = |v: f64| 100.0 * v / total.max(1e-300);
    let mut v = vec![format!(
        "Phase change: liquid volume {now:.4e} m³ ({:.1} % of the region), {:.4e} m³ ({:.1} %) at the start",
        share(now),
        pc.start_liquid,
        share(pc.start_liquid)
    )];
    let what = if change >= 0.0 { "melted" } else { "froze" };
    v.push(format!(
        "Phase change: {:.4e} kg {what} (liquid volume {change:+.4e} m³ at {rho} kg/m³)",
        (rho * change).abs()
    ));
    if pc.last_inner.0 >= super::MAX_INNER && pc.last_inner.1 > super::BETA_TOLERANCE {
        v.push(format!(
            "Phase change: the liquid fraction was still changing by {:.1e} after {} inner iterations in the last outer iteration; a smaller time step converges it",
            pc.last_inner.1,
            pc.last_inner.0
        ));
    }
    v
}
