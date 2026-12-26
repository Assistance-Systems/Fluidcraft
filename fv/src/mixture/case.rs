// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mixture model of a case's physics in the finite-volume solver: what
//! [`crate::solver::FvSolver`] builds from [`fluidcraft_case::mixture::Mixture`], and what it
//! shows and reports of it.
//!
//! * The dispersed volume fraction ("Dispersed volume fraction") as a scalar of the flow that
//!   the model solves itself, starting from the physics' fraction and its start regions; inlets
//!   bring their fraction (the starting one unless the boundary gives another), outlets let
//!   their backflow fraction in, degassing boundaries let the dispersed phase out.
//! * Variable density from the fraction, with the continuous fluid's density as the reference,
//!   and the mixture viscosity.
//! * Injections: a zone's volume flow spread over its cells by volume, a boundary's over the
//!   cells next to its faces by area.
//! * Fields (the fraction, the slip, the dispersed phase's velocity, the mixture's density and
//!   viscosity), the end-of-run balance of the dispersed phase and its mean fraction (the
//!   holdup), and warnings.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use super::{DriftFlux, Feed, PatchRole, FRACTION};
use crate::density::{Law, VariableDensity, ViscosityLaw};
use crate::scalar::{ScalarBc, ScalarSpec};
use crate::simple::Simple;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::mixture::{DispersedBc, InjectionPlace};
use fluidcraft_case::multiphase::StartRegion;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Continuum, Material, Setup, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{dot, norm};

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// Build the mixture model of physics `phys` into `flow`, after the other scalars and the gas
/// mixture (`boundaries`: the case boundary of every mesh patch; `mat`: the continuous fluid).
/// `overset`: the run is on overset meshes. Does nothing without a mixture model.
pub fn build(flow: &mut Simple, setup: &Setup, phys: &Continuum, mat: &Material, boundaries: &[(String, Boundary)], pnode: &str, overset: bool) -> Result<(), SolverError> {
    let Some(mx) = &phys.mixture else { return Ok(()) };
    let node = format!("{pnode}/mixture");
    if let Some(p) = mx.problem() {
        return Err(err(p, &node, "fix the mixture model's settings (mixture.set)"));
    }
    if phys.species.is_some() {
        return Err(err("gas mixtures and the mixture model together are not available yet", &node, "remove the gases (species.set with null) or the mixture model"));
    }
    if phys.energy.is_some() {
        return Err(err("heat is not carried with the mixture model yet", &node, "switch heat off (energy.set with null)"));
    }
    if !phys.density.is_constant() {
        return Err(err("the mixture model sets the density itself: the density model must be constant", &node, "set the density model constant (density.set)"));
    }
    if overset {
        return Err(err("the mixture model does not work on overset meshes yet", &node, "run on one mesh, or switch the mixture model off"));
    }
    if mat.non_newtonian.is_some() {
        return Err(err(format!("{} is a non-Newtonian fluid; the mixture model's viscosity is for a Newtonian one", mat.name), &node, "pick a Newtonian continuous fluid"));
    }
    // the automatic Richardson–Zaki exponent from this run's terminal Reynolds number
    let mut mx = mx.clone();
    let first = mx.slip(setup, phys).map_err(|e| err(e, &node, "check the dispersed phase and the fluid"))?;
    mx.refresh(Some(&first));
    let slip = mx.slip(setup, phys).map_err(|e| err(e, &node, "check the dispersed phase and the fluid"))?;
    // the volume fraction, solved by the model itself
    let mut spec = ScalarSpec::passive(FRACTION, 0.0, mx.initial);
    spec.turbulent_number = mx.turbulent_schmidt;
    let mut backflow = Vec::new();
    for (patch, b) in boundaries {
        match (&b.kind, b.dispersed) {
            (BoundaryKind::Inlet { .. }, Some(DispersedBc::Fraction { value })) => spec = spec.bc(patch, ScalarBc::Value(value)),
            (BoundaryKind::Outlet { .. }, d) => {
                let v = match d {
                    Some(DispersedBc::Fraction { value }) => value,
                    _ => mx.initial,
                };
                backflow.push((patch.clone(), v));
            }
            _ => {}
        }
    }
    let i = flow.add_scalar(spec).map_err(|e| err(e, &node, "check the boundaries"))?;
    flow.scalars[i].solved_elsewhere = true;
    for (patch, v) in backflow {
        flow.set_scalar_backflow(i, &patch, v).map_err(|e| err(e, &node, "check the boundaries"))?;
    }
    // where it starts at another fraction, a later region over an earlier one
    let up = crate::vof::inter::up_axis(phys.gravity.unwrap_or([0.0; 3]));
    if !mx.start.is_empty() {
        let cc = flow.m.mesh.cell_centres().to_vec();
        let t = &mut flow.scalars[i].field;
        for st in &mx.start {
            for (c, x) in cc.iter().enumerate() {
                let inside = match st.region {
                    StartRegion::Layer { from, to } => (from..=to).contains(&dot(up, *x)),
                    StartRegion::Box { min, max } => (0..3).all(|k| (min[k]..=max[k]).contains(&x[k])),
                };
                if inside {
                    t.cells[c] = st.fraction;
                }
            }
        }
        t.update_boundary(&flow.m, None);
    }
    // what each mesh patch does with the dispersed phase
    let roles: Vec<PatchRole> = flow
        .m
        .mesh
        .patches()
        .iter()
        .map(|p| {
            if p.kind == fluidcraft_mesh::PatchKind::Empty {
                return PatchRole::Empty;
            }
            match boundaries.iter().find(|(n, _)| *n == p.name).map(|(_, b)| b) {
                Some(b) => match (&b.kind, b.dispersed) {
                    (BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. }, _) => PatchRole::Open,
                    (BoundaryKind::Wall { .. } | BoundaryKind::Symmetry, Some(DispersedBc::Degassing)) => PatchRole::Degassing,
                    _ => PatchRole::Closed,
                },
                None => PatchRole::Closed,
            }
        })
        .collect();
    // the injections and their cells
    let mut feeds = Vec::new();
    let vol = flow.m.mesh.cell_volumes().to_vec();
    for inj in &mx.injections {
        let inode = format!("{node}/{}", inj.name);
        let cells: Vec<(usize, f64)> = match &inj.place {
            InjectionPlace::Zone { shape } => {
                let cells = crate::sources::cells_in(&flow.m, shape);
                let total: f64 = cells.iter().map(|&c| vol[c]).sum();
                if cells.is_empty() || total <= 0.0 {
                    return Err(err(format!("injection {} holds no cell centre", inj.name), &inode, "make its zone larger or refine the mesh in it"));
                }
                cells.iter().map(|&c| (c, vol[c] / total)).collect()
            }
            InjectionPlace::Boundary { boundary } => {
                let (own, sf) = (flow.m.mesh.owner(), flow.m.mesh.face_areas());
                let mut cells: Vec<(usize, f64)> = Vec::new();
                for (patch, _) in boundaries.iter().filter(|(_, b)| &b.name == boundary) {
                    if let Some(p) = flow.m.mesh.patch(patch) {
                        cells.extend(p.faces().map(|f| (own[f], norm(sf[f]))));
                    }
                }
                let total: f64 = cells.iter().map(|c| c.1).sum();
                if cells.is_empty() || total <= 0.0 {
                    return Err(err(
                        format!("injection {} comes through boundary \"{boundary}\", which has no faces in this region", inj.name),
                        &inode,
                        "pick a boundary of the region",
                    ));
                }
                cells.into_iter().map(|(c, a)| (c, a / total)).collect()
            }
        };
        feeds.push(Feed { injection: inj.clone(), cells, volume_flow: inj.rate.volume_flow(slip.rho_d) });
    }
    // the density and viscosity follow the fraction
    let mut d = VariableDensity::new(&flow.m, Law::Mixture { fraction: i, slip }, ViscosityLaw::Mixture, mat.density, phys.gravity);
    d.relax = if phys.time == Time::Transient { 1.0 } else { crate::species::STEADY_DENSITY_RELAX };
    d.euler = true;
    flow.enable_variable_density(d).map_err(|e| err(e, &node, "check the dispersed phase and its starting fraction"))?;
    let mut x = DriftFlux::new(&flow.m, slip, i, &mx.dispersed.label());
    x.gravity = phys.gravity.unwrap_or([0.0; 3]);
    x.acceleration = mx.acceleration;
    x.schmidt = mx.turbulent_schmidt;
    x.roles = roles;
    x.feeds = feeds;
    x.settle();
    x.start_balance(flow);
    x.initial_volume = x.volume(flow);
    flow.mixture = Some(x);
    hydrostatic_start(flow);
    Ok(())
}

/// Start the pressure from the hydrostatic balance of the starting density: the solution of
/// ∇·(∇p − b) = 0 with the face buoyancy b_f = (r_f − 1) g·S_f, the pressure equation of a
/// fluid at rest. A layered start (a sediment bed, a suspension under clear water) then begins
/// in balance instead of sloshing until the pressure has found it, which would smear the
/// layers it moves.
pub fn hydrostatic_start(flow: &mut Simple) {
    let Some(b) = flow.density.as_ref().and_then(|d| d.face_buoyancy(&flow.m)) else { return };
    let m = &flow.m;
    let ni = m.n_internal();
    let ones = vec![1.0; m.mesh.n_faces()];
    let mut a = crate::ops::laplacian(m, &ones, &flow.p, None);
    // the buoyancy through the inner faces and where the pressure is given, as the pressure
    // equation takes it
    let faces: Vec<f64> = (0..m.mesh.n_faces()).map(|f| if f < ni || matches!(flow.p.bc_of(m, f), crate::field::Bc::Fixed) { b[f] } else { 0.0 }).collect();
    let div = crate::ops::divergence(m, &faces);
    for (s, d) in a.source.iter_mut().zip(&div) {
        *s -= d;
    }
    if !flow.p.bcs.contains(&crate::field::Bc::Fixed) {
        // pin the level in the first cell, as the solver does
        a.source[0] += a.diag[0] * flow.p.cells[0];
        a.diag[0] *= 2.0;
    }
    let ctl = crate::solve::Controls { tolerance: 1e-15, rel_tol: 0.0, max_iter: 20 * m.n_cells().max(50) };
    let mut p = flow.p.cells.clone();
    crate::solve::pcg(&a, m, &mut p, &ctl);
    flow.p.cells = p;
    let g = crate::grad::least_squares(&flow.m, &flow.p);
    flow.p.update_boundary(&flow.m, Some(&g));
}

/// The mixture model's fields of `flow` (none without it).
pub fn fields(flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
    flow.mixture.as_ref().map_or_else(Vec::new, |x| x.fields(flow))
}

/// Write the mixture model's state.
pub fn save(flow: &Simple, w: &mut Writer) {
    if let Some(x) = &flow.mixture {
        x.save(flow, w);
    }
}

/// Read what [`save`] wrote.
pub fn load(flow: &mut Simple, r: &mut Reader) -> Result<(), CheckpointError> {
    let Some(mut x) = flow.mixture.take() else { return Ok(()) };
    let res = x.load(flow, r);
    flow.mixture = Some(x);
    res
}

/// The dispersed phase's balance and mean fraction, for the end of a run.
pub fn report_lines(flow: &Simple) -> Vec<String> {
    let Some(x) = &flow.mixture else { return vec![] };
    let rho = x.slip.rho_d;
    let total: f64 = flow.m.mesh.cell_volumes().iter().sum();
    let held = x.volume(flow);
    let holdup = held / total.max(1e-300);
    let kg = |v: f64| format!("{:.4e} kg", v * rho);
    let mut lines = Vec::new();
    if flow.transient.is_some() {
        let b = x.balance();
        let error = held - x.initial_volume - b.into_domain() + b.out_of_domain();
        lines.push(format!(
            "{} since the start: in {} (inlets {}, injections {}), out {} (outlets {}, degassing {}); held {} (at the start {}); balance error {}",
            x.label,
            kg(b.into_domain()),
            kg(b.inlets),
            kg(b.injected),
            kg(b.out_of_domain()),
            kg(b.outlets),
            kg(b.degassing),
            kg(held),
            kg(x.initial_volume),
            kg(error),
        ));
    } else {
        let b = x.rates;
        let kgs = |v: f64| format!("{:.4e} kg/s", v * rho);
        lines.push(format!(
            "{}: in {} (inlets {}, injections {}), out {} (outlets {}, degassing {}); held {}",
            x.label,
            kgs(b.into_domain()),
            kgs(b.inlets),
            kgs(b.injected),
            kgs(b.out_of_domain()),
            kgs(b.outlets),
            kgs(b.degassing),
            kg(held),
        ));
    }
    lines.push(format!("{}: mean volume fraction (holdup) {:.4} % of the domain, {:.4e} m³", x.label, 100.0 * holdup, held));
    lines
}

/// What the model noticed: a time step far above the dispersed phase's own, a fraction above
/// the packing limit.
pub fn warnings(flow: &Simple) -> Vec<String> {
    let Some(x) = &flow.mixture else { return vec![] };
    let mut w = Vec::new();
    if x.cut {
        w.push(format!(
            "{}: the time step is more than {} times what the dispersed phase's slip and flow allow in one explicit step; its fraction was advanced with the largest step it allows, so shorten the time step",
            x.label,
            super::MAX_SUBSTEPS
        ));
    }
    let a = &flow.scalars[x.scalar].field.cells;
    let top = a.iter().copied().fold(0.0, f64::max);
    if top > x.slip.packing * 1.01 {
        w.push(format!("{}: the volume fraction reached {top:.3}, above the packing limit {}", x.label, x.slip.packing));
    }
    w
}
