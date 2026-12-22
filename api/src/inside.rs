// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid inside the parts (a pipe, a valve, a duct, a tank). `region.set` with the domain
//! `{"fluid": "inside"}` puts it there and back around them, and does what the switch needs besides
//! ([`before`], [`after`]): lids on the openings of the parts, the finite-volume solver, and the
//! reports that fit. `region.inside` lists the openings the flow goes through.

use crate::commands::{bad, cmd, keep_stl_part, ApiError, CommandSpec, NoParams};
use crate::session::Session;
use fluidcraft::case::{Edit, RansModel, SolverMethod, TimeScheme};
use fluidcraft::surfaceops::SurfaceOp;
use fluidcraft_case::setup::{BoundaryKind, SetupEdit};
use serde_json::{json, Value};
use std::path::Path;

pub fn commands() -> Vec<CommandSpec> {
    vec![cmd(
        "region.inside",
        true,
        "The fluid inside the case's parts, when its region's domain says it is there (region.set, domain {\"fluid\": \"inside\"}): the openings the flow comes in and goes out through, each with its boundary, its middle (m), the normal out of the fluid, its area (m²) and its hydraulic diameter (m), and the fluid's volume, its wall area and its mean hydraulic diameter 4 V / A.",
        |s, _: NoParams| Ok(describe(s).into()),
    )]
}

/// The openings and the size of the fluid inside the parts.
pub fn describe(s: &Session) -> Value {
    let made = match s.case.inside() {
        None => return json!({"inside": false, "note": "the fluid is around the parts (region.set with domain {\"fluid\": \"inside\"} puts it inside them)"}),
        Some(Err(e)) => return json!({"inside": true, "error": e}),
        Some(Ok(made)) => made,
    };
    let region = s.case.setup.regions.get(0);
    let openings: Vec<Value> = made
        .openings()
        .into_iter()
        .map(|o| {
            let b = region.and_then(|r| r.boundary_for(&o.name));
            json!({
                "surface": o.name, "boundary": b.map(|b| b.name.as_str()), "type": b.map(|b| b.kind.type_of()),
                "centre_m": o.centre, "normal_out": o.normal, "area_m2": o.area, "hydraulic_diameter_m": o.diameter,
            })
        })
        .collect();
    let wall = made.wall_area();
    json!({
        "inside": true,
        "openings": openings,
        "volumes": made.volumes.len(),
        "bodies": made.bodies(),
        "volume_m3": made.volume,
        "wall_area_m2": wall,
        "hydraulic_diameter_m": (wall > 0.0).then(|| 4.0 * made.volume / wall),
    })
}

/// Before `e` changes the setup: when it moves the fluid of the case's region inside the parts, what
/// that needs is done first, and told. `None` for a change that leaves the fluid on its side.
pub(crate) fn before(s: &mut Session, e: &SetupEdit) -> Result<Option<Vec<String>>, ApiError> {
    let SetupEdit::SetRegion { name, domain: Some(domain), .. } = e else { return Ok(None) };
    let Some(region) = s.case.setup.regions.get(0).filter(|r| r.name == *name) else { return Ok(None) };
    if region.domain.is_inside() == domain.is_inside() {
        return Ok(None);
    }
    if !domain.is_inside() {
        return Ok(Some(vec![]));
    }
    if region.sea_mesh.is_some() {
        return Err(bad(format!("region \"{name}\" is a sea, which lies around the hull: its fluid cannot be inside the parts")));
    }
    let (case, part) = (s.case.clone(), s.part.clone());
    enter(s).map(Some).inspect_err(|_| (s.case, s.part) = (case, part))
}

fn enter(s: &mut Session) -> Result<Vec<String>, ApiError> {
    let mut told: Vec<String> = keep_stl_part(s)?.into_iter().collect();
    // lids on the openings of the parts that have some
    let mut parts = s.case.tunnel.parts.clone();
    let mut closed = vec![];
    for p in parts.iter_mut() {
        if fluidcraft::inside::wants_lids(p, Path::new(".")).map_err(bad)? {
            p.surface_ops.push(SurfaceOp::CloseOpenings { name: SurfaceOp::OPENING.into() });
            let lids = p.whole(Path::new(".")).map_err(bad)?.openings();
            closed.push(match lids.len() {
                0 => format!("the hollow of part \"{}\" is the fluid", p.name),
                n => format!("{n} opening{} of part \"{}\" got a lid ({})", if n == 1 { "" } else { "s" }, p.name, lids.join(", ")),
            });
        }
    }
    if !closed.is_empty() {
        crate::commands::set_parts_pub(s, parts)?;
        told.extend(closed);
    }
    if matches!(s.case.solver.method, SolverMethod::Lbm { .. }) {
        let method = SolverMethod::FvRans { time: TimeScheme::default(), turbulence: RansModel::default() };
        s.case.apply(Edit::SetSolver { method }).map_err(bad)?;
        told.push("the solver is the finite-volume solver now: the lattice Boltzmann solver runs the flow around the parts only".into());
    }
    Ok(told)
}

/// After the fluid moved: the setup follows, with the reports that fit where it is now, and `out`
/// says what was done (`told`) and what the fluid is.
pub(crate) fn after(s: &mut Session, mut told: Vec<String>, out: &mut Value) {
    s.case.sync_setup_parts();
    told.extend(s.case.fit_reports());
    if s.case.fluid_inside() {
        let ways = |f: fn(&BoundaryKind) -> bool| s.case.setup.regions.get(0).is_some_and(|r| r.boundaries.iter().any(|b| f(&b.kind)));
        if !ways(|k| matches!(k, BoundaryKind::Inlet { .. })) && !ways(|k| matches!(k, BoundaryKind::Outlet { .. })) {
            told.push("no surface of the parts is an opening: all of them are walls".into());
        }
        out["inside"] = describe(s);
    }
    if !told.is_empty() {
        out["notes"] = json!(told);
    }
}
