// SPDX-License-Identifier: AGPL-3.0-or-later
//! Build the free-surface solver from a case ([`Setup`]): phases from the materials,
//! boundaries by name (a mesh patch takes the case boundary that lists it among its surfaces,
//! or has its name; a part's surface that no boundary takes is a no-slip wall), damping zones from the boundaries that carry one, calm-water start, and
//! the first body as the whole-domain motion. Preflight issues get the case's node paths and
//! one-click fixes as commands of the shared command layer.

// SolverError carries the issue list a user sees; it is built once per run, so its size does not matter
#![allow(clippy::result_large_err)]
use super::help;
use super::inter::{DampingZone, FreeSurfaceBc, Phases, Settings, TwoPhase};
use super::run::{FreeSurfaceRun, TimeStepControl};
use super::waves::{ForcingTarget, ForcingZone};
use crate::turbulence::Inflow;
use crate::{FvMesh, V3};
use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::setup::WaveStart;
use fluidcraft_case::setup::{
    BodyMotion, Boundary, BoundaryKind, InletTurbulence, Initial, Phases as CasePhases, Setup,
};
use fluidcraft_case::setup::{Continuum, Multiphase as CaseMultiphase, StartRegion};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::turbulence_options::free_surface_turbulence_supported;
use fluidcraft_case::{Issue, NodePath};
use fluidcraft_mesh::geom::{add, cross, dot, norm, scale};
use fluidcraft_mesh::{PatchKind, PolyMesh};
use fluidcraft_waves::{Ramp, WaveField};
use serde_json::json;
use std::sync::Arc;

/// Where the case put each part of the solver, for preflight node paths and fixes.
#[derive(Clone, Debug, Default)]
pub struct CaseNames {
    pub region: String,
    pub physics: String,
    /// (mesh patch, case boundary) for every patch; a part's surface that no boundary takes
    /// has the no-slip wall named after it ([`Boundary::default_wall`]).
    pub boundary_of_patch: Vec<(String, String)>,
    /// Case boundary of each damping zone, in the order they were added.
    pub damping_boundary: Vec<String>,
    /// Calm-water level of the start, if the case starts from calm water.
    pub calm_level: Option<f64>,
    /// The waves of the run, and why their theory was chosen (automatic theory).
    pub waves: Option<Arc<WaveField>>,
    pub wave_note: Option<String>,
    /// Cavitation: the model, the cavitation number and where the reference values came from.
    pub cavitation_note: Option<String>,
    /// Why the run is laminar although the physics has a turbulence model (an overset sea, a
    /// mesh without a no-slip wall); none when the run has the model or the physics is laminar.
    pub turbulence_note: Option<String>,
    /// Open boundaries above the water that go with a free body, and so have the calm sea's air outside.
    pub carried_tops: Vec<String>,
}

impl CaseNames {
    fn boundary(&self, patch: &str) -> Option<&str> {
        self.boundary_of_patch
            .iter()
            .find(|(p, _)| p == patch)
            .map(|(_, b)| b.as_str())
    }
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError {
        node: Some(NodePath(node.into())),
        hint: Some(hint.into()),
        ..SolverError::new(message)
    }
}

/// Area-weighted centre and outward unit normal of a patch.
fn patch_plane(m: &FvMesh, patch: &str) -> Option<(V3, V3)> {
    let p = m.mesh.patches().iter().find(|p| p.name == patch)?;
    let (sf, fc) = (m.mesh.face_areas(), m.mesh.face_centres());
    let (mut c, mut s, mut a) = ([0.0; 3], [0.0; 3], 0.0);
    for f in p.faces() {
        let af = norm(sf[f]);
        c = add(c, scale(fc[f], af));
        s = add(s, sf[f]);
        a += af;
    }
    let n = norm(s);
    (a > 0.0 && n > 0.0).then(|| (scale(c, 1.0 / a), scale(s, 1.0 / n)))
}

/// An overset body mesh for [`free_surface_run_overset`]: the composite's hand-over patches,
/// the assembly, and the motion that moves the body mesh with the first body.
pub struct OversetParts {
    /// Patches on the outer edge of the body mesh (no case boundary: they hand over).
    pub patches: Vec<String>,
    pub constraint: std::sync::Arc<dyn crate::constraint::CellConstraint>,
    pub motion: Box<dyn crate::constraint::BodyMeshMotion>,
    /// State of the body at the start.
    pub pose: RigidBodyState,
}

/// The free-surface run for region `region` of `setup` on `mesh`.
pub fn free_surface_run(
    setup: &Setup,
    region: &str,
    mesh: PolyMesh,
) -> Result<(FreeSurfaceRun, CaseNames), SolverError> {
    build(setup, region, mesh, None, None)
}

/// As [`free_surface_run`], on a mesh made with the first body in pose `drawn`, for a run that starts with
/// the body, and the mesh round it, in pose `start` ([`TwoPhase::place`]). A launch leaves a boat in the air
/// with its bow down; left where it was drawn, the whole mesh would go there within the first time step,
/// through water that stands still. The boundaries are set on the mesh as drawn (a slip wall has to be normal
/// to x, y or z), the start values, the damping zones and the waves where the mesh starts.
pub fn free_surface_run_started(setup: &Setup, region: &str, mesh: PolyMesh, drawn: &RigidBodyState, start: &RigidBodyState) -> Result<(FreeSurfaceRun, CaseNames), SolverError> {
    let place = ((drawn.pos, drawn.quat) != (start.pos, start.quat)).then(|| Transform::between(drawn, start));
    let (mut run, names) = build(setup, region, mesh, None, place)?;
    run.set_motion_reference(*start);
    Ok((run, names))
}

/// As [`free_surface_run`], on an overset composite mesh whose body mesh follows the first body
/// (instead of the whole domain moving with it). The interpolation is set before the start
/// values, so the calm-water start already balances across the hand-over.
pub fn free_surface_run_overset(
    setup: &Setup,
    region: &str,
    mesh: PolyMesh,
    overset: OversetParts,
) -> Result<(FreeSurfaceRun, CaseNames), SolverError> {
    build(setup, region, mesh, Some(overset), None)
}

fn build(setup: &Setup, region: &str, mesh: PolyMesh, overset: Option<OversetParts>, place: Option<Transform>) -> Result<(FreeSurfaceRun, CaseNames), SolverError> {
    let reg = setup
        .regions
        .by_name(region)
        .ok_or_else(|| SolverError::new(format!("there is no region called {region}")))?;
    let node = format!("regions/{region}");
    let phys = setup.physics.by_name(&reg.physics).ok_or_else(|| {
        err(
            format!("region {region} uses physics {}, which does not exist", reg.physics),
            &node,
            "pick a physics for the region",
        )
    })?;
    let pnode = format!("physics/{}", phys.name);
    let (liquid, gas) = match &phys.phases {
        CasePhases::FreeSurface { liquid, gas, .. } => (liquid, gas),
        CasePhases::Single { .. } => {
            return Err(err(
                "this physics has one fluid; the free-surface solver needs a liquid and a gas",
                &pnode,
                "set the phases to free surface (water and air)",
            ))
        }
    };
    // the check the case makes (`physics.free_surface_turbulence`), for a case that skips it
    if !free_surface_turbulence_supported(phys.turbulence) {
        return Err(err(
            format!("the free-surface solver runs {}, not {}", fluidcraft_case::turbulence_options::FREE_SURFACE_MODELS, phys.turbulence.label()),
            &pnode,
            "choose laminar flow or k-ω SST",
        ));
    }
    let mat = |name: &str| {
        setup.material(name).ok_or_else(|| {
            err(
                format!("unknown material {name}"),
                &pnode,
                "add the material or pick a built-in one",
            )
        })
    };
    let (w, a) = (mat(liquid)?, mat(gas)?);
    // the liquid's kinematic viscosity: the turbulence is solved with it (`TwoPhase::enable_turbulence`)
    let nu = w.viscosity / w.density;
    let phases = Phases {
        rho_water: w.density,
        rho_air: a.density,
        mu_water: w.viscosity,
        mu_air: a.viscosity,
    };
    let gravity = phys.gravity.unwrap_or([0.0; 3]);
    let cavitation = phys.cavitation.as_ref();
    // more fluids: the liquid, the fluids in between and the gas, checked against the case
    let fluids = match &phys.multiphase {
        Some(mp) => {
            let f = multiphase_fluids(setup, phys, mp, liquid, gas, overset.is_some())?;
            Some(f)
        }
        None => None,
    };
    let mut names = CaseNames {
        region: region.to_string(),
        physics: phys.name.clone(),
        ..Default::default()
    };
    // Waves: still water level from the calm-water start, depth from the case or the mesh.
    if let Some(w) = &phys.waves {
        let wnode = format!("{pnode}/waves");
        let g = norm(gravity);
        if g == 0.0 {
            return Err(err("waves need gravity", &pnode, "switch gravity on"));
        }
        let up = scale(gravity, -1.0 / g);
        let Initial::CalmWater { level } = phys.initial else {
            return Err(err("waves need a still water level", &pnode, "start from calm water"));
        };
        let bottom = mesh
            .points()
            .iter()
            .map(|p| p[0] * up[0] + p[1] * up[1] + p[2] * up[2])
            .fold(f64::INFINITY, f64::min);
        let depth = w.depth.unwrap_or(level - bottom);
        if depth.is_nan() || depth <= 0.0 {
            return Err(err(
                format!("the still water level ({level} m) is not above the bottom of the domain"),
                &wnode,
                "raise the calm-water level or give the depth",
            ));
        }
        let (wave, note) = w
            .wave
            .build(depth, g)
            .map_err(|e| err(e, &wnode, "lower the wave height or change the period"))?;
        let field = WaveField::new(wave, level, up, w.heading, w.origin, Ramp { duration: w.ramp.value })
            .map_err(|e| err(e, &wnode, "point the heading along the water surface"))?;
        names.waves = Some(Arc::new(field));
        names.wave_note = note;
    }
    // mesh interfaces are glued into internal faces, those around a sliding zone again every
    // time step (`super::sliding`)
    let (mesh, sliding) = join(reg, phys, &node, mesh, overset.is_some())?;
    let mut bcs: Vec<(String, FreeSurfaceBc)> = Vec::new();
    let mut damped: Vec<(String, String, f64, f64)> = Vec::new();
    // the still water level where the whole mesh goes with a free body
    let carried_level = match phys.initial {
        Initial::CalmWater { level } if norm(gravity) > 0.0 && overset.is_none() => {
            setup.bodies.iter().next().filter(|b| matches!(b.motion, BodyMotion::Free { .. })).map(|_| level)
        }
        _ => None,
    };
    // each velocity inlet's turbulence (k-ω SST) and the fastest inlet's speed, for the model
    let mut inlet_turbulence: Vec<(String, Inflow)> = Vec::new();
    let mut inlet_speed: f64 = 0.0;
    // each velocity inlet with its velocity, and the first of them that lets the liquid in up to a level
    let mut inflows: Vec<(String, V3)> = Vec::new();
    let mut levelled: Option<String> = None;
    // a part's surface or a side of the domain that no boundary takes is a no-slip wall, as the
    // case check says
    let part_surfaces: Vec<String> = setup.surfaces();
    for patch in mesh.patches() {
        if patch.kind == PatchKind::Empty {
            continue;
        }
        if overset.as_ref().is_some_and(|o| o.patches.contains(&patch.name)) {
            names.boundary_of_patch.push((patch.name.clone(), "overset".into()));
            bcs.push((patch.name.clone(), FreeSurfaceBc::Overset));
            continue;
        }
        let default_wall = part_surfaces
            .contains(&patch.name)
            .then(|| Boundary::default_wall(&patch.name));
        let b = reg
            .boundaries
            .iter()
            .find(|b| b.name == patch.name || b.surfaces.contains(&patch.name))
            .or(default_wall.as_ref())
            .ok_or_else(|| {
                err(
                    format!("mesh surface {} has no boundary condition", patch.name),
                    &format!("{node}/boundaries"),
                    "add a boundary that lists this surface",
                )
            })?;
        let bnode = format!("{node}/{}", b.name);
        let bc = match &b.kind {
            BoundaryKind::Inlet { speed, direction, given } => {
                // given normal to the boundary: into the domain along the faces' mean normal
                let e = if *given == fluidcraft_case::setup::InletGiven::Normal {
                    crate::solver::inward_normals(&mesh, patch).1
                } else {
                    fluidcraft_case::setup::unit(*direction)
                };
                let Some(e) = e else {
                    return Err(err(
                        "the inlet direction is zero",
                        &bnode,
                        "give the inlet a flow direction",
                    ));
                };
                // the inlet's own turbulence, or the automatic one (1 % and ν_t/ν = 10)
                let t = b.turbulence.clone().unwrap_or_else(|| InletTurbulence::auto(*speed, nu));
                let (k, omega) = t.k_omega(speed.abs().max(1e-6), nu);
                inlet_turbulence.push((patch.name.clone(), Inflow { k, omega }));
                inlet_speed = inlet_speed.max(speed.abs());
                let velocity = e.map(|d| d * speed);
                inflows.push((patch.name.clone(), velocity));
                match b.water_level.filter(|_| cavitation.is_none()) {
                    // liquid up to the level and gas above: a stream of both, as in a towing tank
                    Some(level) => {
                        levelled = levelled.or_else(|| Some(patch.name.clone()));
                        FreeSurfaceBc::InletLevel { velocity, level }
                    }
                    // Water flows in (the usual free-surface inlet: a pipe or a channel inflow).
                    None => FreeSurfaceBc::Inlet { velocity, alpha: 1.0 },
                }
            }
            // An open top that goes with a body: the air stands still in the room, not on the mesh (else it
            // blows through the domain as the mesh sinks), and where the mesh tilts a corner into the sea,
            // the sea's own pressure is outside.
            BoundaryKind::Outlet { pressure } => match carried_level.filter(|&l| lowest(&mesh, patch, gravity) > l) {
                Some(level) => {
                    names.carried_tops.push(patch.name.clone());
                    FreeSurfaceBc::HydrostaticOutlet { pressure: *pressure, level }
                }
                None => FreeSurfaceBc::Atmosphere(*pressure),
            },
            BoundaryKind::Wall { slip: false } => FreeSurfaceBc::Wall([0.0; 3]),
            BoundaryKind::Wall { slip: true } | BoundaryKind::Symmetry => FreeSurfaceBc::Slip,
            BoundaryKind::CalmSea { .. } if cavitation.is_some() => {
                return Err(err(
                    format!("boundary {}: a cavitating flow has no free surface to open onto", b.name),
                    &bnode,
                    "make it an outlet",
                ))
            }
            BoundaryKind::CalmSea { level, pressure } => FreeSurfaceBc::HydrostaticOutlet {
                pressure: *pressure,
                level: *level,
            },
            BoundaryKind::WaveInlet => match &names.waves {
                Some(w) => FreeSurfaceBc::Wave(w.clone()),
                None => {
                    return Err(err(
                        format!("boundary {} is a wave inlet, but the physics has no waves", b.name),
                        &bnode,
                        "add waves to the physics",
                    ))
                }
            },
            BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } | BoundaryKind::TotalPressureInlet { .. } => {
                return Err(err(
                    format!("boundary {}: mass-flow, volume-flow and total-pressure inlets are not available with a free surface yet", b.name),
                    &bnode,
                    "use a velocity inlet with a free surface",
                ))
            }
            BoundaryKind::FreeStream { .. } => {
                return Err(err(
                    format!("boundary {}: a free stream needs the density-based solver for compressible flow", b.name),
                    &bnode,
                    "use an inlet, an outlet or a calm sea with a free surface",
                ))
            }
            BoundaryKind::Outflow { .. } => {
                return Err(err(
                    format!("boundary {}: a flow-split outlet is for single-phase flow", b.name),
                    &bnode,
                    "use an outlet or a calm sea with a free surface",
                ))
            }
        };
        if let Some(d) = &b.damping {
            damped.push((patch.name.clone(), b.name.clone(), d.length.value, d.strength.value));
        }
        names.boundary_of_patch.push((patch.name.clone(), b.name.clone()));
        bcs.push((patch.name.clone(), bc));
    }
    let settings = Settings {
        phases,
        gravity,
        // the mass transfer's continuity error is taken out of the momentum equation in the
        // backward Euler form (see `TwoPhase::step`)
        time_scheme: if cavitation.is_some() || phys.evaporation.is_some() {
            crate::ops::TimeScheme::Euler
        } else {
            Settings::default().time_scheme
        },
        // the transposed part of the viscous stress at the interface (off unless the case asks)
        full_viscous_stress: phys.full_viscous_stress,
        ..Default::default()
    };
    // more fluids: the level-surface gravity term knows one liquid under one gas
    let settings = Settings {
        level_gravity: fluids.is_none(),
        ..settings
    };
    let refs: Vec<(&str, FreeSurfaceBc)> = bcs.iter().map(|(n, b)| (n.as_str(), b.clone())).collect();
    let mut s =
        TwoPhase::new(FvMesh::new(mesh), &refs, settings).map_err(|e| err(e, &node, "check the mesh patches"))?;
    if let Some(place) = &place {
        s.place(place);
    }
    for (patch, boundary, length, strength) in damped {
        let (c, n) = patch_plane(&s.m, &patch).ok_or_else(|| {
            err(
                format!("boundary {boundary} has no faces"),
                &format!("{node}/{boundary}"),
                "check the surfaces",
            )
        })?;
        // With waves, zones force towards the waves (at a wave inlet) or towards calm water
        // (elsewhere): that also keeps the mean level, which plain damping does not.
        let wave_inlet = bcs
            .iter()
            .any(|(p, b)| *p == patch && matches!(b, FreeSurfaceBc::Wave(_)));
        let calm = match &phys.initial {
            Initial::CalmWater { level } => Some(*level),
            _ => None,
        };
        match (&names.waves, calm) {
            (Some(w), _) if wave_inlet => s.add_forcing_zone(ForcingZone {
                start: add(c, scale(n, -length)),
                direction: n,
                length,
                strength,
                target: ForcingTarget::Wave(w.clone()),
            }),
            (Some(_), Some(level)) => s.add_forcing_zone(ForcingZone {
                start: add(c, scale(n, -length)),
                direction: n,
                length,
                strength,
                target: ForcingTarget::Calm { level },
            }),
            _ => {
                s.add_damping_zone(DampingZone {
                    start: add(c, scale(n, -length)),
                    direction: n,
                    length,
                    strength,
                });
                names.damping_boundary.push(boundary);
            }
        }
    }
    // The stream the run is in passes the damping zones as it is: pulled to rest there, the water would pile up
    // in front of them.
    let still = match reg.initial.as_ref().unwrap_or(&phys.initial) {
        Initial::CalmWater { level } => Some(*level),
        _ => None,
    };
    let stream = stream(&s, &inflows, still);
    if let Some((_, velocity)) = &stream {
        s.set_damping_target(*velocity);
    }
    if let Some(o) = &overset {
        s.set_constraint(o.constraint.clone());
    }
    if let Some(cv) = cavitation {
        let cnode = format!("{pnode}/cavitation");
        let pv = cv.vapour_pressure.value;
        if pv.is_nan() || pv <= 0.0 {
            return Err(err(
                format!("the vapour pressure of {liquid} is not known"),
                &cnode,
                "give the liquid material a vapour pressure, or set it in the cavitation settings",
            ));
        }
        if matches!(phys.initial, Initial::CalmWater { .. }) {
            return Err(err(
                "a cavitating run starts full of liquid, not from calm water",
                &pnode,
                "start from a uniform velocity",
            ));
        }
        let speed = cv.reference_speed.value;
        let (length, from_mesh) = match cv.reference_length.value {
            l if l > 0.0 => (l, false),
            _ => (super::cavitation::part_size(&s.m, &part_surfaces), true),
        };
        let mut c = super::cavitation::Cavitation::new(
            super::cavitation::model_of(&cv.model),
            pv,
            cv.reference_pressure,
            speed,
            length,
            s.m.n_cells(),
        );
        c.min_pressure_difference = (1e-6 * cv.reference_pressure).max(1e-3);
        let sigma = (speed > 0.0).then(|| c.cavitation_number(0.0, w.density));
        names.cavitation_note = Some(format!(
            "cavitation ({}): vapour pressure {pv:.0} Pa, reference pressure {:.0} Pa{}{}",
            cv.model.label(),
            cv.reference_pressure,
            match sigma {
                Some(sg) => format!(", cavitation number σ = {sg:.3} at {speed} m/s"),
                None => ", cavitation number not known (no reference speed)".into(),
            },
            if from_mesh && cv.model.needs_time_scale() {
                format!(", reference length {length:.4} m from the parts' size")
            } else {
                String::new()
            }
        ));
        s.cavitation = Some(c);
        s.liquid_outside = true;
    }
    if let (Some(fluids), Some(mp)) = (fluids, &phys.multiphase) {
        start_multiphase(&mut s, phys, mp, fluids, &bcs)?;
    }
    // the region's own start, else its physics'
    match reg.initial.as_ref().unwrap_or(&phys.initial) {
        Initial::CalmWater { level } => {
            match (&names.waves, phys.waves.as_ref().map(|w| w.start)) {
                (Some(w), Some(WaveStart::Waves)) => s.set_wave(w),
                // placed with the other fluids
                _ if s.multiphase.is_some() => {}
                _ => s.set_calm_water(*level),
            }
            // Water and air that come in at a level start as the stream they are part of. Started at rest, the
            // inlet raises a long wave that runs to and fro through the region for minutes.
            if let Some((_, velocity)) = stream.filter(|(inlet, _)| names.waves.is_none() && levelled.as_ref() == Some(inlet)) {
                s.set_velocity(move |_| velocity);
            }
            names.calm_level = Some(*level);
        }
        start => {
            if s.cavitation.is_some() {
                // full of liquid
                s.set_water(|_| true);
            }
            match start {
                Initial::Field { velocity } => {
                    let f = fluidcraft_case::initial::StartField::new(velocity).map_err(|e| err(e, &pnode, fluidcraft_case::initial::HINT))?;
                    s.set_velocity(move |x| f.at(x));
                }
                // uniform, or the first inlet's flow everywhere (at rest without one)
                _ => {
                    let v = match start {
                        Initial::Uniform { velocity } => *velocity,
                        _ => fluidcraft_case::initial::from_inlets(reg).unwrap_or([0.0; 3]),
                    };
                    s.set_velocity(move |_| v);
                }
            }
        }
    }
    // physics zones (porous media, nets, vegetation, propeller disks, fans) in the fluids as they
    // start
    let zone_fluids: Vec<super::zones::ZoneFluid> = match &s.multiphase {
        Some(mp) => mp.fluids.iter().map(|f| super::zones::ZoneFluid { name: f.name.clone(), rho: f.rho, mu: f.mu }).collect(),
        None => vec![
            super::zones::ZoneFluid { name: liquid.clone(), rho: w.density, mu: w.viscosity },
            super::zones::ZoneFluid { name: gas.clone(), rho: a.density, mu: a.viscosity },
        ],
    };
    s.zones = super::zones::build(&s, reg, zone_fluids, &node)?;
    // rotating zones (frozen-rotor frames, the sliding zone's rotor) and the walls that turn,
    // with the fluids as they start
    let moving = setup
        .bodies
        .iter()
        .next()
        .is_some_and(|b| matches!(b.motion, BodyMotion::Free { .. }));
    s.rotation = super::rotation::build(&mut s, reg, sliding.as_ref(), &node, moving)?;
    // the physics' turbulence model, with the start values and the wall velocities in place
    // (laminar physics goes on as it was)
    // surface tension, with the contact angle of each wall
    if let Some(st) = &phys.surface_tension {
        s.surface_tension = Some(surface_tension(&s, st, reg, &names, &bcs, liquid, gas, &pnode)?);
    }
    // heat: the energy equation of the two fluids, with evaporation and condensation
    if let Some(e) = &phys.energy {
        let h = heat(&s, phys, e, reg, &names, &bcs, (&w, &a), overset.is_some(), &pnode)?;
        s.heat = Some(h);
        let alpha = s.alpha.cells.clone();
        if let Some(h) = s.heat.as_mut() {
            h.reset_monitor(&s.m, &alpha);
        }
    }
    // turbulence: scale-resolving models, RANS models the physics asks for, damping, statistics
    names.turbulence_note = match turbulence_guard(&s, phys, overset.is_some()) {
        Some(note) => Some(note),
        None => super::scale_case::attach(&mut s, reg, phys, &bcs, &inlet_turbulence, nu, &pnode)?,
    };
    // the curvature correction of SST and Spalart–Allmaras, with the frames of the frozen rotors
    let n = s.m.n_cells();
    if let Some(t) = s.turbulence.as_mut() {
        let zones = s.rotation.iter().flat_map(|r| &r.zones);
        let frames = zones.filter(|z| z.treatment == super::rotation::Treatment::FrozenRotor).map(|z| (z.spin.vector(), &z.cells[..]));
        crate::turbulence::curvature::switch_on(t, n, phys.curvature_correction.as_ref(), frames);
    }
    // the turbulence that plants make and break up
    if let Some(z) = s.zones.as_mut() {
        z.join_turbulence(s.turbulence.as_mut());
    }
    let patches = s.m.mesh.patches().len();
    let mut run = FreeSurfaceRun::new(s, TimeStepControl::default());
    run.sliding = sliding.map(|z| super::sliding::VofSliding::new(z, patches));
    run.physics_node = pnode.clone();
    if let Some(body) = setup.bodies.iter().next() {
        let patches: Vec<String> = run
            .solver
            .m
            .mesh
            .patches()
            .iter()
            .filter(|p| body.surfaces.contains(&p.name))
            .map(|p| p.name.clone())
            .collect();
        match (&body.motion, overset) {
            (BodyMotion::Free { .. }, Some(o)) => run = run.with_overset_motion(o.motion, o.pose, patches),
            (BodyMotion::Free { .. }, None) => {
                let reference = RigidBodyState {
                    pos: body.cg,
                    vel: body.initial_velocity,
                    ..Default::default()
                };
                run = run.with_whole_domain_motion(reference, patches);
            }
            (BodyMotion::Fixed, _) => run.body_patches = patches,
        }
    }
    Ok((run, names))
}

/// Water that covers the whole mesh, and inlets and outlets that do not go with the water the run starts from, on the mesh as it is.
/// The check before a run knows the sides of a box only (`boundary.inlet_water_everywhere` and `boundary.outlet_drains` there), not the surfaces of a mesh from a file.
fn levels(s: &TwoPhase, names: &CaseNames) -> Vec<Issue> {
    let patch = |k: usize| s.m.mesh.patches()[k].name.as_str();
    let issue = |k: usize, rule: &str, text: String, hint: &str| {
        let b = names.boundary(patch(k)).unwrap_or(patch(k));
        Issue::warning(NodePath::new(&["regions", &names.region, b]), text).rule(rule).hint(hint)
    };
    let mut out = vec![];
    for &(k, level) in s.inlet_levels() {
        let (lo, hi) = help::heights(s, k);
        if level <= lo || level >= hi {
            let (side, what) = if level <= lo { ("below", "air") } else { ("above", "water") };
            let text = format!("The water level at inlet '{}' ({level} m) is {side} the whole inlet ({lo:.3} to {hi:.3} m), so only {what} comes in.", patch(k));
            out.push(issue(k, "vof.inlet.level_outside", text, "Give the height of the water surface where the stream comes in."));
        }
    }
    let Some(level) = names.calm_level.filter(|_| names.waves.is_none()) else { return out };
    // water up to the top of the mesh: a level of the wrong sign, or in the wrong place
    let top = s.m.mesh.points().iter().map(|&x| s.height(x)).fold(f64::NEG_INFINITY, f64::max);
    if level >= top && s.cavitation.is_none() && s.multiphase.is_none() {
        let text = format!("The calm water at {level} m covers the whole mesh, whose top is at {top:.3} m: there is no air in it, and no free surface.");
        out.push(Issue::warning(NodePath::new(&["regions", &names.region]), text).rule("vof.water.no_surface").hint("Give the level where the surface of the water is."));
    }
    // the surface crosses this side: 1 % of its height is under water, and 1 % is not
    let crossed = |k: usize| {
        let (lo, hi) = help::heights(s, k);
        level > lo + 0.01 * (hi - lo) && level < hi - 0.01 * (hi - lo)
    };
    for k in s.whole_inlets().filter(|&k| crossed(k)) {
        let text = format!("Water comes in over the whole height of inlet '{}', also above the calm water at {level} m, and fills the air there.", patch(k));
        let hint = "Give the inlet a water level for a stream of water with air above it. Leave it if the water is meant to pour in.";
        out.push(issue(k, "boundary.inlet_water_everywhere", text, hint).fix(
            format!("Let water in up to {level} m and air above"),
            "boundary.water_level",
            json!({"region": names.region, "name": names.boundary(patch(k)).unwrap_or(patch(k)), "level": level}),
        ));
    }
    for &(k, pressure, _) in s.atmosphere.iter().filter(|(k, _, sea)| sea.is_none() && crossed(*k)) {
        let text = format!("The calm water at {level} m runs out through '{}': the pressure there is the same from top to bottom, so nothing holds the water back.", patch(k));
        let hint = "Make it a calm sea, which has the pressure of still water outside; a stream passes through it. Leave it if the water is meant to run out.";
        out.push(issue(k, "boundary.outlet_drains", text, hint).fix(
            format!("Make it a calm sea at {level} m"),
            "boundary.set",
            json!({"region": names.region, "name": names.boundary(patch(k)).unwrap_or(patch(k)), "kind": {"type": "calm_sea", "level": level, "pressure": pressure}}),
        ));
    }
    out
}

/// The stream that runs through the whole region: the first inlet of `inlets` (patch, velocity) that fills at
/// least half of the cross-section it looks into, such as the inflow end of a towing tank. A nozzle in the wall
/// of a basin is none, and neither is an inlet that pours down or wells up. The cross-section is that of the box
/// round the mesh, from its bottom up to the water level `still` where the run starts from calm water.
fn stream(s: &TwoPhase, inlets: &[(String, V3)], still: Option<f64>) -> Option<(String, V3)> {
    let mesh = &s.m.mesh;
    let g = norm(s.settings.gravity);
    let up = if g > 0.0 { scale(s.settings.gravity, -1.0 / g) } else { [0.0, 0.0, 1.0] };
    let extent = |d: V3| mesh.points().iter().map(|&x| dot(x, d)).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(x), hi.max(x)));
    let (bottom, top) = extent(up);
    let top = still.map_or(top, |level| level.min(top));
    let covers = |(patch, velocity): &&(String, V3)| {
        let speed = norm(*velocity);
        let Some(p) = mesh.patches().iter().find(|p| p.name == *patch).filter(|_| speed > 0.0 && top > bottom) else { return false };
        let e = scale(*velocity, 1.0 / speed);
        if dot(e, up).abs() > 0.5 {
            return false;
        }
        let across = cross(up, e);
        let (left, right) = extent(scale(across, 1.0 / norm(across)));
        // the inlet's area across the flow, as far as it lies below the water level
        let below = |f: usize| {
            let (lo, hi) = mesh.face(f).iter().map(|&i| dot(mesh.points()[i], up)).fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| (lo.min(h), hi.max(h)));
            if hi - lo > 1e-12 {
                ((top - lo) / (hi - lo)).clamp(0.0, 1.0)
            } else {
                f64::from(lo < top)
            }
        };
        let area: f64 = p.faces().map(|f| (-dot(mesh.face_areas()[f], e)).max(0.0) * below(f)).sum();
        area >= 0.5 * (right - left) * (top - bottom)
    };
    inlets.iter().find(covers).cloned()
}

/// The height of the lowest point of `patch`, against gravity.
fn lowest(mesh: &PolyMesh, patch: &fluidcraft_mesh::Patch, gravity: [f64; 3]) -> f64 {
    let up = scale(gravity, -1.0 / norm(gravity));
    let points = patch.faces().flat_map(|f| mesh.face(f)).map(|&p| mesh.points()[p]);
    points.map(|x| x[0] * up[0] + x[1] * up[1] + x[2] * up[2]).fold(f64::INFINITY, f64::min)
}

/// Why a run of physics `phys` stays laminar although the physics has a turbulence model: on an
/// overset sea (the wall distance is not measured across the meshes) and on a mesh without a
/// no-slip wall (the wall distance is not defined). `None` when the model can run (see
/// [`super::scale_case::attach`], which switches it on).
fn turbulence_guard(s: &TwoPhase, phys: &Continuum, overset: bool) -> Option<String> {
    if !fluidcraft_case::free_surface_turbulence::takes(phys.turbulence) {
        return None;
    }
    let label = phys.turbulence.label();
    if overset {
        return Some(format!(
            "{label} is on in the physics, but the run is laminar: on an overset sea the wall distance is not measured across the meshes yet (set the physics laminar to leave this note out)"
        ));
    }
    if !s.has_wall() {
        return Some(format!(
            "{label} is on in the physics, but the run is laminar: the mesh has no no-slip wall to measure the wall distance from (give a surface a no-slip wall boundary, or set the physics laminar to leave this note out)"
        ));
    }
    None
}

/// Glue the mesh interfaces of region `reg` (physics `phys`, node `node`) into `mesh` and set
/// up its sliding zone, if it has one ([`crate::interface::case::join_region`]; `overset`: the
/// run has an overset body mesh). Periodic pairs and mixing planes are refused: the free-surface
/// solver does not take them yet. A region without interfaces or a sliding zone keeps its mesh.
fn join(
    reg: &fluidcraft_case::setup::Region,
    phys: &Continuum,
    node: &str,
    mesh: PolyMesh,
    overset: bool,
) -> Result<(PolyMesh, Option<crate::interface::case::SlidingZone>), SolverError> {
    if let Some(p) = reg.periodic.iter().next() {
        return Err(err(
            format!("region {} has periodic pairs, which the free-surface solver does not join yet", reg.name),
            &format!("{node}/periodic/{}", p.name),
            "mesh the whole domain and delete the periodic pairs (setup.delete)",
        ));
    }
    if let Some(i) = reg.interfaces.iter().find(|i| !i.is_glued()) {
        return Err(err(
            format!("interface {} is a mixing plane, which the free-surface solver does not take yet", i.name),
            &format!("{node}/interfaces/{}", i.name),
            "glue the interface (interface.set); a frozen rotor or a sliding mesh works across a glued interface",
        ));
    }
    if reg.interfaces.is_empty() && !reg.zones.iter().any(crate::interface::case::slides) {
        return Ok((mesh, None));
    }
    let (joined, sliding) = crate::interface::case::join_region(reg, phys, node, mesh, overset)?;
    Ok((joined.mesh, sliding))
}

/// The heat of run `s` from the physics' energy `e` (and its evaporation, if any): each fluid's
/// heat properties from its material, each patch's condition from its case boundary (walls
/// adiabatic unless given a temperature or a heat flux; inlets bring fluid at their temperature,
/// the initial one unless given; openings take back what flows in at theirs). Errors say what
/// the case must change (see `fluidcraft_case::evaporation::free_surface_heat_issues`).
#[allow(clippy::too_many_arguments)]
fn heat(
    s: &TwoPhase,
    phys: &Continuum,
    e: &fluidcraft_case::setup::Energy,
    reg: &fluidcraft_case::setup::Region,
    names: &CaseNames,
    bcs: &[(String, FreeSurfaceBc)],
    (liquid, gas): (&fluidcraft_case::setup::Material, &fluidcraft_case::setup::Material),
    overset: bool,
    pnode: &str,
) -> Result<super::heat::VofHeat, SolverError> {
    use super::heat::{FluidHeat, HeatBc, VofHeat};
    use fluidcraft_case::setup::ThermalBc;
    let enode = format!("{pnode}/energy");
    let not_yet = |what: &str| {
        err(
            format!("heat with a free surface works with two fluids; {what} is not available with it yet"),
            &enode,
            "switch heat off for this run",
        )
    };
    if phys.multiphase.is_some() {
        return Err(not_yet("more than two fluids"));
    }
    if phys.cavitation.is_some() {
        return Err(not_yet("cavitation"));
    }
    if phys.waves.is_some() {
        return Err(not_yet("waves"));
    }
    if overset {
        return Err(not_yet("an overset hull zone"));
    }
    if e.radiation.is_some() {
        return Err(not_yet("thermal radiation"));
    }
    let props = |m: &fluidcraft_case::setup::Material| {
        let th = m.thermal.ok_or_else(|| {
            err(
                format!("material {} has no heat properties (specific heat, conductivity, thermal expansion)", m.name),
                &enode,
                "give the material its heat properties, or use one that has them (air, water, sea water, water and steam at 100 °C)",
            )
        })?;
        Ok::<_, SolverError>(FluidHeat { rho: m.density, cp: th.specific_heat, k: th.conductivity, beta: th.expansion })
    };
    let (fl, fg) = (props(liquid)?, props(gas)?);
    let t0 = e.initial_temperature;
    let mut hbcs = Vec::new();
    for patch in s.m.mesh.patches() {
        let bc = bcs.iter().find(|(n, _)| *n == patch.name).map(|(_, b)| b);
        let thermal = names
            .boundary(&patch.name)
            .and_then(|bn| reg.boundaries.iter().find(|b| b.name == bn))
            .and_then(|b| b.thermal);
        let given = match thermal {
            Some(ThermalBc::Temperature { value }) => value,
            _ => t0,
        };
        hbcs.push(match bc {
            None | Some(FreeSurfaceBc::Empty) => HeatBc::Adiabatic,
            Some(FreeSurfaceBc::Wall(_)) | Some(FreeSurfaceBc::Slip) => match thermal {
                Some(ThermalBc::Temperature { value }) => HeatBc::Temperature(value),
                Some(ThermalBc::HeatFlux { value }) => HeatBc::HeatFlux(value),
                Some(ThermalBc::Convection { .. }) => return Err(not_yet("convection to the surroundings")),
                Some(ThermalBc::Adiabatic) | None => HeatBc::Adiabatic,
            },
            Some(FreeSurfaceBc::Inlet { .. }) | Some(FreeSurfaceBc::InletLevel { .. }) => HeatBc::Temperature(given),
            Some(FreeSurfaceBc::Atmosphere(_)) | Some(FreeSurfaceBc::HydrostaticOutlet { .. }) => HeatBc::Opening(given),
            Some(FreeSurfaceBc::Wave(_)) => return Err(not_yet("waves")),
            Some(FreeSurfaceBc::Overset) => return Err(not_yet("an overset hull zone")),
        });
    }
    // evaporation and condensation: the stored heat is measured from the saturation temperature
    let lee = match &phys.evaporation {
        Some(ev) => Some(lee(ev, s.m.n_cells(), (&fl, &fg), super::run::min_cell_size(s), pnode)?),
        None => None,
    };
    let reference = lee.as_ref().map_or(t0, |l| l.t_sat);
    let mut h = VofHeat::new(&s.m, fl, fg, hbcs, t0, reference).map_err(|m| err(m, &enode, "check the materials' heat properties"))?;
    h.turbulent_prandtl = e.turbulent_prandtl;
    // viscosity, conductivity and specific heat that follow the temperature (the densities stay constant)
    h.laws = super::laws::PhaseLaws::new(liquid, gas, reference);
    h.buoyancy = e.buoyancy.then(|| e.reference());
    h.lee = lee;
    Ok(h)
}

/// The solver's Lee model from the physics' evaporation settings `ev`, for a mesh of `cells`
/// cells whose smallest is `cell` m across: automatic coefficients follow
/// `fluidcraft_case::evaporation::mesh_coefficient` with the fluids' heat properties.
fn lee(
    ev: &fluidcraft_case::evaporation::Evaporation,
    cells: usize,
    (liquid, gas): (&super::heat::FluidHeat, &super::heat::FluidHeat),
    cell: f64,
    pnode: &str,
) -> Result<super::lee::Lee, SolverError> {
    use super::lee::{Lee, Saturation};
    use fluidcraft_case::evaporation::{mesh_coefficient, SaturationLaw};
    let enode = format!("{pnode}/evaporation");
    if let Some(p) = ev.problem() {
        return Err(err(p, &enode, "fix the evaporation settings"));
    }
    let (ts, lh) = (ev.saturation_temperature.value, ev.latent_heat.value);
    if ts <= 0.0 || lh <= 0.0 {
        return Err(err(
            "the saturation temperature or the latent heat of the liquid is not known",
            &enode,
            "set them in the evaporation settings (water and steam have them automatically)",
        ));
    }
    let p_ref = ev.reference_pressure;
    let saturation = match &ev.saturation_law {
        SaturationLaw::Constant => Saturation::Constant(ts),
        SaturationLaw::ClausiusClapeyron { gas_constant } => Saturation::ClausiusClapeyron { t_ref: ts, p_ref, gas_constant: *gas_constant, latent_heat: lh },
        SaturationLaw::Table { points } => Saturation::Table(points.iter().map(|p| (p[0].ln(), p[1])).collect()),
    };
    let k = liquid.k.max(gas.k);
    let (auto_e, auto_c) = (ev.evaporation_coefficient.is_auto(), ev.condensation_coefficient.is_auto());
    let r_e = if auto_e { mesh_coefficient(k, ts, liquid.rho, lh, cell) } else { ev.evaporation_coefficient.value };
    let r_c = if auto_c { mesh_coefficient(k, ts, gas.rho, lh, cell) } else { ev.condensation_coefficient.value };
    let mut l = Lee::new(saturation, p_ref, lh, r_e, r_c, cells).map_err(|m| err(m, &enode, "fix the evaporation settings"))?;
    if auto_e || auto_c {
        l.note = Some(format!(
            "{} automatic for the smallest cell, {cell:.3e} m: 10 k T_sat/(ρ L Δx²), at least 100 1/s",
            match (auto_e, auto_c) {
                (true, true) => "both coefficients",
                (true, false) => "the evaporation coefficient",
                _ => "the condensation coefficient",
            }
        ));
    }
    Ok(l)
}

/// The surface tension of run `s` from the physics' settings `st`: σ, and the contact angle of
/// each patch from its case boundary in region `reg` (walls, slip or not: theirs, 90° unless
/// set; symmetry planes 90°; open boundaries none). Errors say what the case must change.
#[allow(clippy::too_many_arguments)]
fn surface_tension(
    s: &TwoPhase,
    st: &fluidcraft_case::surface_tension::SurfaceTension,
    reg: &fluidcraft_case::setup::Region,
    names: &CaseNames,
    bcs: &[(String, FreeSurfaceBc)],
    liquid: &str,
    gas: &str,
    pnode: &str,
) -> Result<super::surface_tension::SurfaceTension, SolverError> {
    let snode = format!("{pnode}/surface_tension");
    if s.multiphase.is_some() {
        return Err(err("surface tension works on one liquid under one gas for now", &snode, "switch surface tension off, or more fluids"));
    }
    let sigma = st.coefficient.value;
    if !(sigma.is_finite() && sigma > 0.0) {
        return Err(err(
            format!("the surface tension of {liquid} against {gas} is not known"),
            &snode,
            "set the surface tension coefficient (N/m); water against air is 0.0728 N/m",
        ));
    }
    let mut t = super::surface_tension::SurfaceTension::new(sigma, &s.m);
    for (k, patch) in s.m.mesh.patches().iter().enumerate() {
        let Some((_, bc)) = bcs.iter().find(|(p, _)| *p == patch.name) else { continue };
        let boundary = names.boundary(&patch.name).and_then(|b| reg.boundaries.iter().find(|x| x.name == b));
        let theta = match bc {
            FreeSurfaceBc::Wall(_) | FreeSurfaceBc::Slip => {
                let deg = boundary.and_then(|b| b.contact_angle).unwrap_or(fluidcraft_case::surface_tension::DEFAULT_CONTACT_ANGLE);
                Some(deg.to_radians())
            }
            _ => None,
        };
        t.set_angle(k, theta);
    }
    Ok(t)
}

/// The fluids of a physics with more fluids ([`super::multi`]), in the solver's order: the
/// liquid, the fluids in between, the gas. Errors say what the case must change.
fn multiphase_fluids(
    setup: &Setup,
    phys: &Continuum,
    mp: &CaseMultiphase,
    liquid: &str,
    gas: &str,
    overset: bool,
) -> Result<Vec<super::multi::Fluid>, SolverError> {
    let pnode = format!("physics/{}", phys.name);
    let mnode = format!("{pnode}/multiphase");
    if let Some(p) = mp.problem() {
        return Err(err(p, &mnode, "correct the fluids or where they start"));
    }
    let conflict = if phys.cavitation.is_some() {
        Some("cavitation")
    } else if phys.waves.is_some() {
        Some("waves")
    } else if phys.energy.is_some() {
        Some("heat")
    } else if overset {
        Some("an overset body mesh")
    } else if setup
        .bodies
        .iter()
        .any(|b| matches!(b.motion, BodyMotion::Free { .. }))
    {
        Some("a body free to move")
    } else {
        None
    };
    if let Some(what) = conflict {
        return Err(err(
            format!("more fluids do not go with {what} yet"),
            &mnode,
            "switch the other model off, or more fluids",
        ));
    }
    let mut fluids = Vec::new();
    for name in mp.all(liquid, gas) {
        let m = setup.material(&name).ok_or_else(|| {
            err(
                format!("unknown material {name}"),
                &mnode,
                "add the material or pick a built-in one",
            )
        })?;
        fluids.push(super::multi::Fluid {
            name,
            rho: m.density,
            mu: m.viscosity,
        });
    }
    let (rl, rg) = (fluids[0].rho, fluids[fluids.len() - 1].rho);
    if let Some(f) = fluids.iter().find(|f| f.rho > rl || f.rho < rg) {
        return Err(err(
            format!(
                "{} ({} kg/m³) is not between the gas {gas} ({rg} kg/m³) and the liquid {liquid} ({rl} kg/m³)",
                f.name, f.rho
            ),
            &mnode,
            "make the heaviest fluid the liquid of the phases and the lightest the gas",
        ));
    }
    Ok(fluids)
}

/// Put the fluids of a physics with more fluids into the run: the liquid flows in at the inlets
/// (and below the level of a calm sea), starts below the calm-water level, the other starts go
/// over it in order, and the run starts at rest under their hydrostatic pressure.
fn start_multiphase(
    s: &mut TwoPhase,
    phys: &Continuum,
    mp: &CaseMultiphase,
    fluids: Vec<super::multi::Fluid>,
    bcs: &[(String, FreeSurfaceBc)],
) -> Result<(), SolverError> {
    use super::multi::{Multiphase, Region};
    let mnode = format!("physics/{}/multiphase", phys.name);
    let mut m = Multiphase::new(&s.m, &s.alpha, fluids)
        .map_err(|e| err(e, &mnode, "check the fluids' densities and viscosities"))?;
    let g = norm(s.settings.gravity);
    let up = if g > 0.0 {
        scale(s.settings.gravity, -1.0 / g)
    } else {
        [0.0, 0.0, 1.0]
    };
    for (patch, bc) in bcs {
        match bc {
            FreeSurfaceBc::Inlet { .. } => m.set_inflow(&s.m, patch, 0),
            FreeSurfaceBc::HydrostaticOutlet { level, .. } | FreeSurfaceBc::InletLevel { level, .. } => {
                m.set_inflow_below(&s.m, patch, 0, up, *level)
            }
            _ => {}
        }
    }
    if let Initial::CalmWater { level } = phys.initial {
        let below = Region::Layer {
            up,
            from: f64::NEG_INFINITY,
            to: level,
        };
        m.place(&s.m, 0, &below);
    }
    for st in &mp.start {
        let k = m.index(&st.material).ok_or_else(|| {
            let what = format!("{} is not one of the fluids", st.material);
            err(what, &mnode, "start one of the fluids")
        })?;
        let region = match st.region {
            StartRegion::Layer { from, to } => Region::Layer { up, from, to },
            StartRegion::Box { min, max } => Region::Box { min, max },
        };
        m.place(&s.m, k, &region);
    }
    s.multiphase = Some(m);
    s.start_multiphase();
    Ok(())
}

/// Preflight of a free-surface run built from a case: [`help::check`] with the issues moved
/// to the case's boundary nodes and the one-click fixes of the command layer attached.
pub fn check(run: &FreeSurfaceRun, names: &CaseNames) -> Vec<Issue> {
    let s = &run.solver;
    let mut out = help::check(s, Some(run.dt.value), &names.physics);
    // An open top meets the water only where the mesh tilts: no wave comes or goes there, and its level is right.
    out.retain(|i| !i.node.0.strip_prefix("boundaries/").is_some_and(|p| names.carried_tops.iter().any(|t| t == p)));
    out.extend(levels(s, names));
    let r = &names.region;
    for issue in out.iter_mut() {
        let patch = issue.node.0.strip_prefix("boundaries/").map(str::to_string);
        let zone = issue
            .node
            .0
            .strip_prefix("physics/damping zone ")
            .and_then(|k| k.parse::<usize>().ok())
            .and_then(|k| names.damping_boundary.get(k - 1).cloned());
        match issue.rule.as_str() {
            "vof.outlet.no_damping" => {
                if let Some(b) = patch.as_deref().and_then(|p| names.boundary(p)) {
                    issue.node = NodePath::new(&["regions", r, b]);
                    issue.fix = Some(fluidcraft_case::Fix {
                        label: "Add a damping zone (one wavelength)".into(),
                        command: "boundary.set".into(),
                        params: json!({ "region": r, "name": b, "damping": true }),
                    });
                }
            }
            "vof.outlet.level_outside" => {
                if let Some(b) = patch.as_deref().and_then(|p| names.boundary(p)) {
                    issue.node = NodePath::new(&["regions", r, b]);
                    if let Some(level) = names.calm_level {
                        let pressure = s
                            .atmosphere
                            .iter()
                            .find(|(k, _, _)| s.m.mesh.patches()[*k].name == patch.as_deref().unwrap_or(""))
                            .map_or(0.0, |a| a.1);
                        issue.fix = Some(fluidcraft_case::Fix {
                            label: format!("Use the calm-water level of the start ({level} m)"),
                            command: "boundary.set".into(),
                            params: json!({ "region": r, "name": b, "kind": { "type": "calm_sea", "level": level, "pressure": pressure } }),
                        });
                    }
                }
            }
            "vof.damping.too_short" | "vof.damping.no_strength" => {
                if let Some(b) = zone {
                    let field = if issue.rule == "vof.damping.too_short" {
                        "length"
                    } else {
                        "strength"
                    };
                    issue.node = NodePath::new(&["regions", r, &b, "damping"]);
                    issue.fix = Some(fluidcraft_case::Fix {
                        label: format!("Reset the damping {field} to the automatic value"),
                        command: "value.reset".into(),
                        params: json!({ "node": format!("regions/{r}/{b}/damping"), "field": field }),
                    });
                }
            }
            _ => {}
        }
    }
    // One issue per rule and node: a boundary over four sides warns once.
    let mut seen = std::collections::HashSet::new();
    out.retain(|i| seen.insert((i.rule.clone(), i.node.0.clone())));
    out
}
