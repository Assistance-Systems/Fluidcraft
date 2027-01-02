// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid inside the parts (a pipe, a valve, a duct, a tank). `region.set` with the domain
//! `{"fluid": "inside"}` puts it there and back around them, and does what the switch needs besides
//! ([`before`], [`after`]): lids on the openings of the parts, the finite-volume solver, and the
//! reports that fit. `region.inside` lists the openings the flow goes through.

use crate::changes::with_unit;
use crate::commands::{bad, cmd, keep_stl_part, within, ApiError, CommandSpec, NoParams};
use crate::session::Session;
use fluidcraft::case::{Case, Edit, MeshKind, PolySource, RansModel, SolverMethod, TimeScheme};
use fluidcraft::inside::{Inside, Role};
use fluidcraft::surfaceops::SurfaceOp;
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::setup::{BoundaryKind, Change, Region, SetupEdit};
use fluidcraft_fv::auto_mesh::inside::{Bound, Fluid, Side};
use serde_json::{json, Value};
use std::path::Path;

pub fn commands() -> Vec<CommandSpec> {
    vec![cmd(
        "region.inside",
        true,
        "The fluid inside the case's parts, when its region's domain says it is there (region.set, domain {\"fluid\": \"inside\"}): the openings the flow comes in and goes out through, each with its boundary, its middle (m), the normal out of the fluid, its area (m²) and its hydraulic diameter (m); what each inlet brings, as a mean speed, a volume and a mass a second; and the fluid's volume, its wall area and its mean hydraulic diameter 4 V / A.",
        |s, _: NoParams| Ok(describe(&s.case).into()),
    )]
}

/// What surface `name` of the fluid is to its mesh, by the boundary `region` gives it.
fn bound(region: &Region, name: &str) -> Bound {
    if region.joins(name) {
        return Bound::Opening;
    }
    match region.boundary_for(name).map(|b| &b.kind) {
        None | Some(BoundaryKind::Wall { slip: false }) => Bound::Wall,
        Some(BoundaryKind::Wall { slip: true } | BoundaryKind::Symmetry) => Bound::Slip,
        Some(_) => Bound::Opening,
    }
}

/// What surface `k` of the fluid inside the parts is to its mesh.
fn bound_of(region: &Region, made: &Inside, k: usize) -> Bound {
    match made.pieces[k].role {
        Role::Outside | Role::Joint => Bound::Hidden,
        Role::Wall | Role::Opening => bound(region, &made.pieces[k].name),
    }
}

/// How wide the passages of the fluid inside the parts are, and how fast it flows there.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Passages {
    /// The volume of the fluid, m³.
    pub volume: f64,
    /// The area of the walls the flow sticks to, or without any of those it slips along, m².
    pub walls: f64,
    /// Their mean hydraulic diameter 4 V / A, m (without walls, the edge of a cube of that volume).
    pub diameter: f64,
    /// The mean speed (m/s) at the openings where the flow is fastest, by what the inlets let in, and
    /// the hydraulic diameter of those openings (m). `None` when nothing says how much comes in.
    pub fastest: Option<(f64, f64)>,
}

/// The passages of the fluid inside the case's parts (`made`), in its region.
pub(crate) fn passages(case: &Case, region: &Region, made: &Inside) -> Passages {
    let area = |of: Bound| -> f64 { (0..made.pieces.len()).filter(|&k| bound_of(region, made, k) == of).map(|k| made.pieces[k].area).sum() };
    let walls = [area(Bound::Wall), area(Bound::Slip)].into_iter().find(|a| *a > 0.0);
    let diameter = walls.map_or(made.volume.cbrt(), |a| 4.0 * made.volume / a);
    Passages { volume: made.volume, walls: walls.unwrap_or(0.0), diameter, fastest: fastest(case, region, made) }
}

/// [`Passages`] of the case's first region, when its fluid is inside the parts and can be made.
pub(crate) fn passages_of(case: &Case) -> Option<Passages> {
    Some(passages(case, case.setup.regions.get(0)?, case.inside()?.ok()?.as_ref()))
}

/// The fluid inside the case's parts (`made`) as the automated mesh takes it: each surface with what
/// its boundary in `region` makes of it, and how wide the passages are.
pub(crate) fn fluid(case: &Case, region: &Region, made: &Inside) -> Fluid {
    let mut order: Vec<(usize, Bound)> = (0..made.pieces.len()).map(|k| (k, bound_of(region, made, k))).collect();
    // the walls first, then the planes the flow slides along, then the openings; those of one name
    // stay together
    let place = |k: usize| made.pieces.iter().enumerate().filter(|(_, p)| p.name == made.pieces[k].name).map(|(i, _)| order[i].1).map(|b| [Bound::Slip, Bound::Opening].iter().position(|x| *x == b).map_or(0, |i| i + 1)).max();
    let places: Vec<Option<usize>> = (0..order.len()).map(place).collect();
    order.sort_by_key(|&(k, _)| places[k]);
    let to: std::collections::HashMap<usize, usize> = order.iter().enumerate().map(|(new, &(old, _))| (old, new)).collect();
    let moved = |v: &[Vec<usize>]| v.iter().map(|g| g.iter().map(|k| to[k]).collect()).collect();
    let sides: Vec<Side> = order.iter().map(|&(k, bound)| Side { name: made.pieces[k].name.clone(), tris: made.pieces[k].tris.clone(), bound }).collect();
    let p = passages(case, region, made);
    Fluid { volumes: moved(&made.volumes), solids: moved(&made.solids), sides, volume: p.volume, diameter: p.diameter, throat: p.fastest.map_or(p.diameter, |f| f.1) }
}

/// [`Passages::fastest`].
fn fastest(case: &Case, region: &Region, made: &Inside) -> Option<(f64, f64)> {
    let density = case.setup.physics.by_name(&region.physics).and_then(|p| match &p.phases {
        fluidcraft_case::setup::Phases::Single { material } | fluidcraft_case::setup::Phases::FreeSurface { liquid: material, .. } => case.setup.material(material),
    }).map_or(1.0, |m| m.density);
    let openings: Vec<usize> = (0..made.pieces.len()).filter(|&k| bound_of(region, made, k) == Bound::Opening).collect();
    // the speed and the width of each, those that a pressure drives apart with their area
    let mut through: Vec<(f64, f64)> = vec![];
    let mut driven: Vec<(f64, f64, f64)> = vec![];
    let (mut flow, mut out) = (0.0, (0.0, 0.0));
    let leaves_at = region.boundaries.iter().filter_map(|b| if let BoundaryKind::Outlet { pressure } = b.kind { Some(pressure) } else { None }).reduce(f64::min).unwrap_or(0.0);
    for b in region.boundaries.iter() {
        // the area and the rim of the openings the boundary has
        let of_it = openings.iter().map(|&k| &made.pieces[k]).filter(|p| region.boundary_for(&p.name).is_some_and(|x| x.name == b.name));
        let (area, rim) = of_it.fold((0.0, 0.0), |a, p| (a.0 + p.area, a.1 + p.rim));
        if area <= 0.0 || rim <= 0.0 {
            continue;
        }
        let speed = match b.kind {
            BoundaryKind::Inlet { speed, .. } => b.mass_flow.map_or(speed, |m| m / density / area),
            BoundaryKind::MassFlowInlet { mass_flow_rate, .. } => mass_flow_rate / density / area,
            BoundaryKind::VolumeFlowInlet { volume_flow_rate, .. } => volume_flow_rate / area,
            BoundaryKind::TotalPressureInlet { total_pressure, .. } => {
                driven.push((fluidcraft_case::regime::speed_of_a_drop(total_pressure - leaves_at, density), 4.0 * area / rim, area));
                continue;
            }
            BoundaryKind::Outlet { .. } | BoundaryKind::Outflow { .. } => {
                out = (out.0 + area, out.1 + rim);
                continue;
            }
            _ => continue,
        };
        flow += speed.abs() * area;
        through.push((speed.abs(), 4.0 * area / rim));
    }
    // a pressure gives its speed where the way is narrowest, and no more than that flows through the wider openings
    let (most, at_most): (f64, f64) = (driven.iter().map(|d| d.0 * d.2).sum(), driven.iter().fold(0.0, |v, d| v.max(d.0)));
    let share = if out.0 > 0.0 && most > at_most * out.0 { at_most * out.0 / most } else { 1.0 };
    through.extend(driven.iter().map(|d| (share * d.0, d.1)));
    flow += share * most;
    if out.0 > 0.0 {
        through.push((flow / out.0, 4.0 * out.0 / out.1));
    }
    through.into_iter().filter(|f| f.0 > 0.0).max_by(|a, b| a.0.total_cmp(&b.0))
}

/// The surfaces around the material of the parts that conduct heat, by name, when the fluid is
/// inside the parts (`None`: it is not).
#[allow(clippy::type_complexity)]
pub(crate) fn materials(case: &Case) -> Option<Result<Vec<(String, Vec<[[f64; 3]; 3]>)>, String>> {
    let conducts = |name: &str| case.setup.solids.iter().any(|s| s.part_name() == Some(name));
    case.fluid_inside().then(|| {
        let made = case.tunnel.parts.iter().filter(|p| conducts(&p.name)).map(|p| fluidcraft::inside::material(p, Path::new(".")));
        Ok(made.collect::<Result<Vec<_>, _>>()?.concat())
    })
}

/// The openings and the size of the fluid inside the parts.
pub fn describe(case: &Case) -> Value {
    let made = match case.inside() {
        None => return json!({"inside": false, "note": "the fluid is around the parts (region.set with domain {\"fluid\": \"inside\"} puts it inside them)"}),
        Some(Err(e)) => return json!({"inside": true, "error": e}),
        Some(Ok(made)) => made,
    };
    let region = case.setup.regions.get(0);
    let through = |name: &str| region.is_some_and(|r| bound(r, name) == Bound::Opening);
    let openings: Vec<Value> = made
        .openings_of(|p| p.role == Role::Opening || p.role == Role::Wall && through(&p.name))
        .into_iter()
        .map(|o| {
            let b = region.and_then(|r| r.boundary_for(&o.name));
            json!({
                "surface": o.name, "boundary": b.map(|b| b.name.as_str()), "type": b.map(|b| b.kind.type_of()),
                "centre_m": o.centre, "normal_out": o.normal, "area_m2": o.area, "hydraulic_diameter_m": o.diameter,
            })
        })
        .collect();
    let passages = region.map(|r| passages(case, r, &made));
    let inlets: Vec<Value> = region
        .into_iter()
        .flat_map(|r| r.boundaries.iter())
        .filter_map(|b| {
            let f = case.inflow(b)?;
            Some(json!({"boundary": b.name, "speed_m_s": f.speed, "volume_flow_m3_s": f.volume, "mass_flow_kg_s": f.mass, "area_m2": f.area}))
        })
        .collect();
    json!({
        "inside": true,
        "openings": openings,
        "inlets": inlets,
        "volumes": made.volumes.len(),
        "bodies": made.bodies(),
        "volume_m3": made.volume,
        "wall_area_m2": passages.map(|p| p.walls),
        "hydraulic_diameter_m": passages.map(|p| p.diameter),
    })
}

/// The kind of inlet that brings the flow a ready-made start asks for (its `flow` or `mass_flow`), as `boundary.set` takes
/// it; None where it asks for a speed.
pub(crate) fn flow_asked_for(i: &fluidcraft::model::InternalFlow) -> Result<Option<Value>, ApiError> {
    within("flow", i.flow, 1e-12, 1e6)?;
    within("mass_flow", i.mass_flow, 1e-12, 1e9)?;
    Ok(match (i.speed, i.flow, i.mass_flow) {
        (_, None, None) => None,
        (None, Some(q), None) => Some(json!({"type": "volume_flow_inlet", "volume_flow_rate": q})),
        (None, None, Some(m)) => Some(json!({"type": "mass_flow_inlet", "mass_flow_rate": m})),
        _ => return Err(bad("give one of speed, flow and mass_flow: each of them says how much comes in")),
    })
}

/// Have the inlet of a new case be of `kind` ([`flow_asked_for`]). A note where it cannot, and else on the speed that the
/// flow comes to, which says whether it was meant for so narrow a pipe.
pub(crate) fn bring(s: &mut Session, kind: Value) -> Option<String> {
    let Some((region, name)) = s.case.tunnel_inlet().map(|(r, b)| (r.to_string(), b.to_string())) else {
        return Some("no inlet has the flow you gave: the part has no opening that it could come in through".into());
    };
    if let Err(e) = crate::commands::run_inside(s, "boundary.set", json!({"region": region, "name": name, "kind": kind})) {
        return Some(format!("inlet \"{name}\" does not have the flow you gave: {}", e.message));
    }
    let (_, f) = s.case.speed_by_flow()?;
    Some(format!("the flow comes in at {} on average, through {}", with_unit(f.speed, "m/s"), with_unit(f.area, "m²")))
}

/// Where the fluid comes in and where it goes out, in words.
fn in_and_out(case: &Case) -> Option<String> {
    let (made, region) = (case.inside()?.ok()?, case.setup.regions.get(0)?);
    let ways = |of: fn(&BoundaryKind) -> bool| -> Option<String> {
        let names: Vec<String> = made.openings().into_iter().filter(|o| region.boundary_for(&o.name).is_some_and(|b| of(&b.kind))).map(|o| o.name).collect();
        (!names.is_empty()).then(|| crate::meshstudy::and(&names))
    };
    let (from, to) = (ways(BoundaryKind::lets_flow_in)?, ways(|k| matches!(k, BoundaryKind::Outlet { .. } | BoundaryKind::Outflow { .. }))?);
    Some(format!("the fluid comes in through {from} and leaves through {to}"))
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
    // what an automated mesh has only around the parts
    for m in s.case.meshes.0.iter_mut() {
        let MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } = &mut m.kind else { continue };
        if !controls.mesher.is_default() || controls.adaptive_quality {
            (controls.mesher, controls.adaptive_quality) = Default::default();
            told.push(format!("mesh \"{}\" is made of trimmed hexahedra now, without adaptive quality: the inside of the parts is meshed in no other way so far", m.name));
        }
    }
    Ok(told)
}

/// The opening `surface` has another type now: a boundary of its alone that is still called "Inlet" or "Outlet" and is neither
/// of the kind gets a name that fits, that of the other where it is free and else the opening's. Returns its node and what
/// was done.
pub(crate) fn named_as_it_is(case: &mut Case, region: &str, surface: &str) -> Option<(NodePath, Change)> {
    use fluidcraft::model::{INLET, OUTLET};
    let r = case.setup.regions.get(0).filter(|r| r.name == region && r.domain.is_inside())?;
    let b = r.boundaries.iter().find(|b| b.surfaces.as_slice() == [surface])?;
    let (comes_in, goes_out) = (b.kind.lets_flow_in(), matches!(b.kind, BoundaryKind::Outlet { .. } | BoundaryKind::Outflow { .. }));
    if !(b.name == INLET && !comes_in || b.name == OUTLET && !goes_out) {
        return None;
    }
    let free = |n: &&str| r.boundaries.find(n).is_none();
    let label = fluidcraft_case::setup::surface_label(surface);
    let other = [(comes_in, INLET), (goes_out, OUTLET)].into_iter().find(|x| x.0).map(|x| x.1);
    let (was, new) = (b.name.clone(), other.filter(free).or(Some(label.as_str()).filter(free))?.to_string());
    let node = crate::setupedit::rename_in_case(case, fluidcraft_case::setup::SetupKind::Boundary, &was, Some(region), &new).ok()?;
    let word = crate::nodeactions::boundary_type(case.setup.regions.by_name(region)?.boundaries.by_name(&new)?).word.to_lowercase();
    Some((node, Change { field: "Name".into(), value: new, reason: format!("\"{was}\" is {} now", a(&word)) }))
}

/// "an outlet", "a wall".
fn a(word: &str) -> String {
    format!("{} {word}", if word.starts_with(['a', 'e', 'i', 'o', 'u']) { "an" } else { "a" })
}

/// After the fluid moved: the setup follows, with the reports that fit where it is now, and `out` says what the fluid is.
/// Returns what was done, which begins with `told`.
pub(crate) fn after(s: &mut Session, mut told: Vec<String>, out: &mut Value) -> Vec<String> {
    s.case.sync_setup_parts();
    if s.case.fluid_inside() {
        let ways = |f: fn(&BoundaryKind) -> bool| s.case.setup.regions.get(0).is_some_and(|r| r.boundaries.iter().any(|b| f(&b.kind)));
        if !ways(BoundaryKind::lets_flow_in) && !ways(|k| matches!(k, BoundaryKind::Outlet { .. })) {
            told.push("no surface of the parts is an opening: all of them are walls".into());
        }
        told.extend(in_and_out(&s.case));
        out["inside"] = describe(&s.case);
    }
    told
}
