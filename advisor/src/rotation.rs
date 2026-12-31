// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating machinery: rotating zones (a frozen rotor, solved in a moving reference frame, or a
//! sliding mesh, whose rotor turns through time) and the walls that turn with them. The facts
//! come from the setup alone, and the end of the run from its stopping criteria. What needs the
//! mesh (a wall at rest inside a zone that is not a surface of revolution, a turning wall partly
//! outside its zone, a sliding interface that is not a surface of revolution about the axis) the
//! finite-volume solver checks when the run starts and lists with the run's warnings or stops
//! with; a zone without an axis is the set-up check's (`zone.invalid`), and so is a sliding mesh
//! without an interface around it or in a steady run (`zone.sliding_mesh`).
//!
//! In a free-surface run a frozen rotor carries the surface in its zone with the flow relative
//! to the rotor, so it holds steady only a surface round about the axis
//! (`bp.physics.frozen_rotor_free_surface`); a surface that runs through a sliding interface is
//! smeared there (`bp.physics.sliding_free_surface`), and so is one crossed too fast
//! (`bp.time.sliding_courant`). The still water level against the zone comes from the setup;
//! what the latest run found, from its notes ([`RotationFacts::with_notes`]).

use crate::{Facts, FvSource, SolverKind};
use fluidcraft_case::rotation::{degrees_per_step, RotatingMode, Spin, WallMotion, SLIDING_DEGREES_PER_STEP, SLIDING_DEGREES_PER_STEP_RANGE, SLIDING_SETTLING_REVOLUTIONS};
use fluidcraft_case::rotation::{NOTE_SLIDING_COURANT, NOTE_SURFACE_AT_FROZEN, NOTE_SURFACE_AT_SLIDING};
use fluidcraft_case::setup::{unit, BoundaryKind, Initial, Setup, Time, ZoneShape};
use fluidcraft_case::units::written;
use fluidcraft_case::zones::{PhysicsZone, Rotating, ZoneModel};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The rotating zones of a setup and the walls that move.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RotationFacts {
    /// Every rotating zone, region by region.
    pub zones: Vec<RotorFacts>,
    /// Every wall with a motion (its own, or a zone's), as (region, boundary, motion).
    #[serde(default)]
    pub moving_walls: Vec<(String, String, WallMotion)>,
    /// When the stopping criteria end a run through time, s of simulated time (the earliest
    /// physical time, or the steps at the physics' time step), when they say; filled in by the
    /// command layer, which knows the stopping criteria ([`RotationFacts::ending`]).
    #[serde(default)]
    pub end_time: Option<f64>,
}

/// A rotating zone, how its region runs, and the region's walls.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RotorFacts {
    /// The region (tree node `regions/<region>/zones/<zone>`).
    pub region: String,
    /// The zone as set: its shape and its rotation.
    pub zone: PhysicsZone,
    /// The region's physics runs through time.
    pub transient: bool,
    /// The region's walls that turn with the zone: with it, or on their own at its rotation.
    pub turning: Vec<String>,
    /// The region's no-slip walls that stand still.
    pub still: Vec<String>,
    /// The region's physics (tree node `physics/<name>`).
    #[serde(default)]
    pub physics: String,
    /// The time step the user set for the region's physics, s (None: automatic, which turns a
    /// sliding rotor 1° per step).
    #[serde(default)]
    pub user_dt: Option<f64>,
    /// The region's physics resolves eddies (LES or DES): its time step follows the Courant
    /// number too.
    #[serde(default)]
    pub scale_resolving: bool,
    /// When the time statistics start, s, where the case gives it and the run gathers them (None:
    /// chosen by the solver, or no statistics).
    #[serde(default)]
    pub statistics_start: Option<f64>,
    /// The region's glued mesh interfaces (a sliding rotor slides along them).
    #[serde(default)]
    pub interfaces: Vec<String>,
    /// The region's mixing planes ([`crate::MixingFacts`]): with one, a steady frozen rotor no
    /// longer depends on the rotor's position.
    #[serde(default)]
    pub mixing_planes: Vec<String>,
    /// The zone against the free surface of the region's physics (None: no free surface).
    #[serde(default)]
    pub surface: Option<RotorSurface>,
    /// What the latest run of the setup found at the zone, in its notes' words: the free surface
    /// reaching a frozen rotor or the sliding interfaces, the Courant number at them
    /// ([`RotationFacts::with_notes`]).
    #[serde(default)]
    pub run_notes: Vec<String>,
}

/// A rotating zone against the free surface, along the upward direction (against gravity; z
/// without it).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RotorSurface {
    /// The zone's lowest and highest point, m.
    pub bottom: f64,
    pub top: f64,
    /// The still water level, m: the calm water the region starts from (its own start, else its
    /// physics'), else a calm-sea boundary's level (None: neither, the surface's place is not
    /// known before the run).
    pub level: Option<f64>,
}

impl RotorSurface {
    /// Zone shape `shape` against the free surface of physics `p` in region `r`.
    pub fn of(shape: &ZoneShape, p: &fluidcraft_case::setup::Continuum, r: &fluidcraft_case::setup::Region) -> RotorSurface {
        let up = p.gravity.and_then(|g| unit(g.map(|x| -x))).unwrap_or([0.0, 0.0, 1.0]);
        let (bottom, top) = shape.extent(up);
        // the region's own start, else its physics', as the free-surface run starts
        let level = match r.initial.as_ref().unwrap_or(&p.initial) {
            Initial::CalmWater { level } => Some(*level),
            _ => r.boundaries.iter().find_map(|b| match b.kind {
                BoundaryKind::CalmSea { level, .. } => Some(level),
                _ => None,
            }),
        };
        RotorSurface { bottom, top, level }
    }

    /// The still water level when it runs through the zone.
    pub fn crossing(&self) -> Option<f64> {
        self.level.filter(|l| self.bottom < *l && *l < self.top)
    }
}

impl RotationFacts {
    /// The rotating zones and moving walls of `setup`; None without any.
    pub fn of(setup: &Setup) -> Option<RotationFacts> {
        let mut f = RotationFacts::default();
        for r in setup.regions.iter() {
            let phys = setup.physics.by_name(&r.physics);
            let transient = phys.is_some_and(|p| p.time == Time::Transient);
            let user_dt = phys.filter(|p| p.time_step.locked && p.time_step.value > 0.0).map(|p| p.time_step.value);
            let scale_resolving = phys.is_some_and(|p| p.turbulence.is_scale_resolving());
            let statistics_start = phys.and_then(|p| p.scale_resolving.as_ref()).filter(|s| s.statistics_on(scale_resolving)).and_then(|s| s.statistics_start());
            let walls: Vec<_> = r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Wall { slip: false })).collect();
            f.moving_walls.extend(r.boundaries.iter().filter_map(|b| Some((r.name.clone(), b.name.clone(), b.motion.clone()?))));
            for z in r.zones.iter() {
                let ZoneModel::Rotating(m) = &z.model else { continue };
                let spin = m.spin(&z.shape);
                let turns = |motion: &WallMotion| match motion {
                    WallMotion::Slides { .. } => false,
                    WallMotion::WithZone { zone } => *zone == z.name,
                    WallMotion::Rotating { rpm, origin, axis } => spin.zip(Spin::from_rpm(*rpm, *origin, *axis)).is_some_and(|(s, w)| s.same_as(&w, 1e-6)),
                };
                f.zones.push(RotorFacts {
                    region: r.name.clone(),
                    zone: z.clone(),
                    transient,
                    turning: walls.iter().filter(|b| b.motion.as_ref().is_some_and(&turns)).map(|b| b.name.clone()).collect(),
                    still: walls.iter().filter(|b| b.motion.is_none()).map(|b| b.name.clone()).collect(),
                    physics: r.physics.clone(),
                    user_dt,
                    scale_resolving,
                    statistics_start,
                    interfaces: r.interfaces.iter().filter(|i| i.is_glued()).map(|i| i.name.clone()).collect(),
                    mixing_planes: r.interfaces.iter().filter(|i| !i.is_glued()).map(|i| i.name.clone()).collect(),
                    surface: phys.filter(|p| p.free_surface()).map(|p| RotorSurface::of(&z.shape, p, r)),
                    run_notes: vec![],
                });
            }
        }
        (!f.zones.is_empty() || !f.moving_walls.is_empty()).then_some(f)
    }

    /// These facts with the run ending at `end_time` (s of simulated time; None: the stopping
    /// criteria do not say).
    pub fn ending(mut self, end_time: Option<f64>) -> RotationFacts {
        self.end_time = end_time.filter(|t| t.is_finite() && *t > 0.0);
        self
    }

    /// These facts with what the latest run's notes `notes` found at each zone: the free surface
    /// reaching a frozen rotor ([`NOTE_SURFACE_AT_FROZEN`]) or a sliding zone's interfaces
    /// ([`NOTE_SURFACE_AT_SLIDING`]), and the Courant number there ([`NOTE_SLIDING_COURANT`]),
    /// each followed by the zone's name and " at t = " or " reached ".
    pub fn with_notes(mut self, notes: &[String]) -> RotationFacts {
        for z in self.zones.iter_mut() {
            let name = z.zone.name.as_str();
            let at = |n: &&String| {
                [NOTE_SURFACE_AT_FROZEN, NOTE_SURFACE_AT_SLIDING, NOTE_SLIDING_COURANT]
                    .iter()
                    .any(|p| n.strip_prefix(p).and_then(|rest| rest.strip_prefix(name)).is_some_and(|rest| rest.starts_with(" at t = ") || rest.starts_with(" reached ")))
            };
            z.run_notes = notes.iter().filter(at).cloned().collect();
        }
        self
    }
}

/// The rotating-machinery rules' findings.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(rot) = &f.rotation else { return };
    // only the pressure-based finite-volume solver turns zones, and walls with them
    let density_based = f.stream.as_ref().is_some_and(|s| s.mach.is_some());
    if f.solver == SolverKind::Lbm || density_based {
        not_turned(f.solver == SolverKind::Lbm, rot, v);
        return;
    }
    for z in &rot.zones {
        let ZoneModel::Rotating(m) = &z.zone.model else { continue };
        let node = NodePath::new(&["regions", &z.region, "zones", &z.zone.name]);
        axis_length(z, m, &node, v);
        // a zone without an axis is the set-up check's
        let Some(spin) = m.spin(&z.zone.shape) else { continue };
        shape(z, &spin, &node, v);
        walls(z, &node, v);
        unsteady(f, z, m, &node, v);
        sliding(f, rot, z, m, &node, v);
        free_surface(z, m, &node, v);
    }
}

/// What a solver without rotating zones leaves at rest: the lattice Boltzmann method (fix: the finite-volume method), which
/// slides a wall and turns it about an axis of its own, and the density-based solver, whose zones alone are told here: it
/// slides a wall, and the case check says where one would turn (`boundary.motion_not_run`).
fn not_turned(lbm: bool, rot: &RotationFacts, v: &mut Vec<Issue>) {
    let rotors = rot.zones.as_slice();
    let walls: Vec<_> = rot.moving_walls.iter().filter(|(_, _, m)| lbm && matches!(m, WallMotion::WithZone { .. })).collect();
    let mut what: Vec<String> = rotors.iter().map(|z| format!("zone \"{}\"", z.zone.name)).collect();
    what.extend(walls.iter().map(|(_, b, _)| format!("wall \"{b}\"")));
    let node = match (rotors.first(), walls.first()) {
        (Some(z), _) => NodePath::new(&["regions", &z.region, "zones", &z.zone.name]),
        (None, Some((r, b, _))) => NodePath::new(&["regions", r, b]),
        (None, None) => return,
    };
    let solver = if lbm { "the lattice Boltzmann method has no rotating zones" } else { "the density-based solver turns nothing" };
    let i = Issue::warning(node, format!("{solver}: it leaves {} at rest; the pressure-based finite-volume solver turns them", what.join(" and ")))
        .rule("bp.physics.rotation_solver");
    v.push(if lbm {
        i.fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "steady"}}))
    } else {
        i.hint("run the rotor single-phase on the pressure-based finite-volume solver, or leave the rotation out")
    });
}

/// An axis of the zone's own given at another length than one.
fn axis_length(z: &RotorFacts, m: &Rotating, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(a) = m.axis else { return };
    let n = dot(a, a).sqrt();
    if !(n.is_finite() && n > 0.0) || (n - 1.0).abs() <= 1e-6 {
        return;
    }
    let one = a.map(|x| x / n);
    v.push(
        Issue::info(
            node.clone(),
            format!(
                "zone \"{}\": the rotation axis ({}) is {} long; FluidCraft takes its direction only and turns the zone at {} rpm about it",
                z.zone.name,
                vec3(a),
                num(n),
                num(m.rpm)
            ),
        )
        .rule("bp.physics.rotation_axis")
        .fix(
            format!("Make the axis ({})", vec3(one)),
            "zone.set",
            set_zone(z, |zone| {
                if let ZoneModel::Rotating(r) = &mut zone.model {
                    r.axis = Some(one);
                }
            }),
        ),
    );
}

/// The zone's surface should be a surface of revolution about the axis.
fn shape(z: &RotorFacts, spin: &Spin, node: &NodePath, v: &mut Vec<Issue>) {
    let name = &z.zone.name;
    let tell = |text: String, label: &str, params: serde_json::Value| Issue::warning(node.clone(), text).rule("bp.physics.rotating_zone_shape").fix(label, "zone.set", params);
    match &z.zone.shape {
        ZoneShape::Box { .. } | ZoneShape::TurnedBox { .. } => {
            let c = enclosing_cylinder(spin, &z.zone.shape.corners());
            v.push(tell(
                format!("zone \"{name}\" is a box: as the rotor turned, its corners would sweep through the stator; a rotating zone is round about its axis"),
                "Make it a cylinder about the axis",
                set_zone(z, |zone| zone.shape = c),
            ));
        }
        ZoneShape::Sphere { centre, radius } => {
            let off = spin.radius(*centre);
            if off > 1e-3 * radius {
                let on = foot(spin, *centre);
                v.push(tell(
                    format!("zone \"{name}\" is a sphere whose centre is {} off the rotation axis: as the rotor turned, it would sweep through the stator", written(off, "m", num)),
                    "Centre it on the axis",
                    set_zone(z, |zone| zone.shape = ZoneShape::Sphere { centre: on, radius: *radius }),
                ));
            }
        }
        ZoneShape::Cylinder { centre, axis, radius, .. } => {
            let Some(a) = unit(*axis) else { return };
            let tilt = dot(a, spin.axis).abs().min(1.0).acos().to_degrees();
            let off = spin.radius(*centre);
            let (tilted, shifted) = (tilt > 0.1, off > 1e-3 * radius);
            let how = match (tilted, shifted) {
                (false, false) => return,
                (true, true) => format!("is tilted {tilt:.1}° from the rotation axis and {} off it", written(off, "m", num)),
                (true, false) => format!("is tilted {tilt:.1}° from the rotation axis"),
                (false, true) => format!("runs {} off the rotation axis", written(off, "m", num)),
            };
            v.push(tell(
                format!("zone \"{name}\": the cylinder's axis {how}, so as the rotor turned, the cylinder would sweep through the stator"),
                "Turn about the cylinder's axis",
                set_zone(z, |zone| {
                    if let ZoneModel::Rotating(r) = &mut zone.model {
                        r.axis = None;
                        r.origin = None;
                    }
                }),
            ));
        }
    }
}

/// A rotating zone needs the rotor's walls turning in it.
fn walls(z: &RotorFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if !z.turning.is_empty() {
        return;
    }
    let i = Issue::warning(
        node.clone(),
        format!("nothing turns with zone \"{}\": with its walls at rest the zone moves no fluid; a rotor's blades and hub turn with its zone", z.zone.name),
    )
    .rule("bp.boundary.rotor_walls_still");
    v.push(match z.still.as_slice() {
        [one] => i.fix(format!("Turn \"{one}\" with the zone"), "boundary.motion", json!({"region": z.region, "name": one, "motion": {"type": "with_zone", "zone": z.zone.name}})),
        _ => i.hint("give the rotor's walls (blades, hub) the wall motion \"turns with zone\""),
    });
}

/// A frozen rotor holds the blades in one position: through time, or where rotor and stator
/// interact so that the steady run does not settle.
fn unsteady(f: &Facts, z: &RotorFacts, m: &Rotating, node: &NodePath, v: &mut Vec<Issue>) {
    if m.mode != RotatingMode::FrozenRotor {
        return;
    }
    let name = &z.zone.name;
    if z.transient {
        let i = Issue::info(
                node.clone(),
                format!("zone \"{name}\" is a frozen rotor in a run through time: its blades stay where they stand, so the run shows no blades passing the stator"),
            )
            .rule("bp.physics.frozen_rotor_unsteady")
            .hint("a sliding mesh turns the rotor past the stator every time step: it needs the rotor meshed apart, inside a surface of revolution about the axis, and joined to the stator by a mesh interface");
        // with an interface in the region, the rotor can slide on it
        v.push(if z.interfaces.is_empty() { i } else { i.fix("Slide the rotor (sliding mesh)", "zone.set", set_mode(z, RotatingMode::SlidingMesh)) });
        return;
    }
    let Some(r) = f.run.as_ref().filter(|r| r.steady && r.finished && r.failed.is_none()) else { return };
    // beside a mixing plane the rows' interaction is averaged out: the plane's rule speaks
    if !z.mixing_planes.is_empty() {
        return;
    }
    if let Some(s) = r.settled.iter().find(|s| s.swings()) {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "{} keeps swinging by {:.0} % with zone \"{name}\" a frozen rotor: rotor and stator probably interact unsteadily, and a frozen rotor gives the flow for one rotor position only",
                    s.report,
                    100.0 * s.spread
                ),
            )
            .rule("bp.physics.frozen_rotor_unsteady")
            .hint("compare runs with the rotor turned by part of a blade pitch, or follow the blades through time with a sliding mesh (a run through time, its rotor meshed apart and joined to the stator by a mesh interface)"),
        );
    }
}

/// A sliding mesh: a mesh with a seam for the rotor to slide along, the time step, how many
/// revolutions the run gets before it stops and before its statistics start, and the frozen
/// rotor to start it from. A steady sliding mesh and one without an interface are the set-up
/// check's (`zone.sliding_mesh`).
fn sliding(f: &Facts, rot: &RotationFacts, z: &RotorFacts, m: &Rotating, node: &NodePath, v: &mut Vec<Issue>) {
    if m.mode != RotatingMode::SlidingMesh {
        return;
    }
    let name = &z.zone.name;
    // a block or automated mesh is made in one piece: no seam about the axis to slide along
    if let Some(mesh) = f.fv_mesh.as_ref().filter(|m| m.source != FvSource::File) {
        let what = if mesh.source == FvSource::Block { "block" } else { "automated" };
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "zone \"{name}\" slides, but the {what} mesh \"{}\" is made in one piece: a sliding mesh needs the rotor meshed apart, inside a surface of revolution about the axis (a cylinder, a disc, a cone), and joined to the stator there by a mesh interface",
                    mesh.mesh
                ),
            )
            .rule("bp.mesh.sliding_interface")
            .hint("import a mesh made elsewhere (Gmsh .msh or an OpenFOAM polyMesh) with the rotor's surroundings as a part of their own, or keep this mesh and use the frozen rotor")
            .fix("Use the frozen rotor", "zone.set", set_mode(z, RotatingMode::FrozenRotor)),
        );
    }
    let rpm = m.rpm.abs();
    if !z.transient || !(rpm.is_finite() && rpm > 0.0) {
        return;
    }
    let physics = format!("physics/{}", z.physics);
    // the time step: 0.5° to 2° of turn per step (ITTC 2014)
    if let Some(dt) = z.user_dt {
        let deg = degrees_per_step(m.rpm, dt);
        let (low, high) = SLIDING_DEGREES_PER_STEP_RANGE;
        let per_turn = (360.0 / deg).round();
        let reset = json!({"node": physics, "field": "time_step"});
        let auto = format!("Use the automatic time step ({}° per step)", num(SLIDING_DEGREES_PER_STEP));
        if deg > high {
            v.push(
                Issue::warning(
                    physics.as_str(),
                    format!(
                        "zone \"{name}\" turns {}° per time step ({per_turn} steps per revolution): the blades jump past the stator's cells, and their wakes and the pressure they carry across the interface are smeared or lost; {}° to {}° per step is recommended",
                        num(deg),
                        num(low),
                        num(high)
                    ),
                )
                .rule("bp.time.sliding_step")
                .fix(auto, "value.reset", reset),
            );
        } else if deg < low && !z.scale_resolving && z.surface.is_none() {
            v.push(
                Issue::info(
                    physics.as_str(),
                    format!(
                        "zone \"{name}\" turns {}° per time step ({per_turn} steps per revolution): {}° to {}° per step is usually enough, so the run takes {} times the steps of the automatic {}°",
                        num(deg),
                        num(low),
                        num(high),
                        num(SLIDING_DEGREES_PER_STEP / deg),
                        num(SLIDING_DEGREES_PER_STEP)
                    ),
                )
                .rule("bp.time.sliding_step")
                .hint("keep the short step if something else in the flow needs it (a free surface, a fast inflow on a fine mesh)")
                .fix(auto, "value.reset", reset),
            );
        }
    }
    // revolutions before the run stops, and before its statistics start
    let revolutions = |t: f64| t * rpm / 60.0;
    let settled = SLIDING_SETTLING_REVOLUTIONS * 60.0 / rpm;
    if let Some(end) = rot.end_time.filter(|t| revolutions(*t) < SLIDING_SETTLING_REVOLUTIONS) {
        v.push(
            Issue::warning(
                "stopping",
                format!(
                    "the run stops after {} revolutions of zone \"{name}\": a sliding mesh takes several revolutions before its flow repeats from one revolution to the next, and torque and forces before then still carry the start-up",
                    num(revolutions(end))
                ),
            )
            .rule("bp.run.sliding_revolutions")
            .hint(format!(
                "let it run at least {} revolutions ({} s of simulated time) under Stopping criteria, more from rest; it is periodic when the torque changes by less than a few per cent from one revolution to the next",
                num(SLIDING_SETTLING_REVOLUTIONS),
                num(up(settled))
            )),
        );
    } else if let Some(start) = z.statistics_start.filter(|t| revolutions(*t) < SLIDING_SETTLING_REVOLUTIONS) {
        v.push(
            Issue::info(
                physics.as_str(),
                format!(
                    "the time statistics start after {} revolutions of zone \"{name}\": they average the start-up in, before the flow repeats from one revolution to the next",
                    num(revolutions(start))
                ),
            )
            .rule("bp.run.sliding_revolutions")
            .fix(
                format!("Start them after {} revolutions", num(SLIDING_SETTLING_REVOLUTIONS)),
                "scale_resolving.set",
                json!({"physics": z.physics, "statistics_start": up(settled)}),
            ),
        );
    }
    // started from rest, before any run of this setup: a frozen rotor first
    if f.run.is_none() {
        v.push(
            Issue::info(
                node.clone(),
                format!("zone \"{name}\" slides from the initial condition: started from a converged frozen-rotor run of the same case, a sliding mesh reaches its periodic state in fewer revolutions"),
            )
            .rule("bp.physics.sliding_start")
            .hint("run the case first with the zone a frozen rotor and the physics steady; then set the zone back to sliding mesh and the physics to transient, and continue from that run's restart file (run.resume with its run)"),
        );
    }
}

/// A rotating zone in a free-surface run: a frozen rotor that the surface crosses holds it steady
/// in the rotor's frame; a surface through a sliding zone's interface is smeared there, and so
/// is one that crosses the interface's cells in less than a time step. The still water level
/// says where the surface starts; the latest run's notes, where it went.
fn free_surface(z: &RotorFacts, m: &Rotating, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(s) = &z.surface else { return };
    let name = &z.zone.name;
    let found = |prefix: &str| z.run_notes.iter().find(|n| n.starts_with(prefix));
    let place = |level: f64| {
        format!("the still water level ({}) runs through zone \"{name}\" (from {} to {} up)", written(level, "m", num), written(s.bottom, "m", num), written(s.top, "m", num))
    };
    match m.mode {
        RotatingMode::FrozenRotor if m.rpm.is_finite() && m.rpm != 0.0 => {
            let text = match (s.crossing(), found(NOTE_SURFACE_AT_FROZEN)) {
                (Some(level), _) => format!(
                    "{}, a frozen rotor: it carries the free surface in its zone with the flow relative to the rotor, so it holds steady only a surface round about the axis (a closed tank turning as a whole, the central vortex of an unbaffled tank); a surface the blades disturb as they pass is frozen to the rotor",
                    place(level)
                ),
                (None, Some(n)) => format!("the latest run found: {n}"),
                (None, None) => return,
            };
            let i = Issue::warning(node.clone(), text).rule("bp.physics.frozen_rotor_free_surface");
            // with an interface in the region, the rotor can slide on it
            v.push(if z.transient && !z.interfaces.is_empty() {
                i.fix("Slide the rotor (sliding mesh)", "zone.set", set_mode(z, RotatingMode::SlidingMesh))
            } else {
                i.hint("keep the zone below the surface, only just enclosing the rotor; or turn the rotor with a sliding mesh: the rotor meshed apart, inside a surface of revolution about the axis, joined to the tank by a mesh interface")
            });
        }
        RotatingMode::SlidingMesh => {
            let text = match (s.crossing(), found(NOTE_SURFACE_AT_SLIDING)) {
                (Some(level), _) => Some(format!(
                    "{}, a sliding mesh: the free surface runs through its sliding interface, whose pieces are new every time step and cut the cells beside it into slivers, and is smeared there (mass stays conserved and the fraction bounded)",
                    place(level)
                )),
                (None, Some(n)) => Some(format!("the latest run found: {n}")),
                (None, None) => None,
            };
            if let Some(text) = text {
                v.push(
                    Issue::warning(node.clone(), text)
                        .rule("bp.physics.sliding_free_surface")
                        .hint("mesh the rotor's zone to only just enclose the rotor and keep its interface clear of the surface and of the vortex the rotor makes: below it, or above it for a rotor in the gas"),
                );
            }
            if let Some(n) = found(NOTE_SLIDING_COURANT) {
                let i = Issue::warning(node.clone(), format!("the latest run found: {n}")).rule("bp.time.sliding_courant");
                v.push(match z.user_dt {
                    Some(_) => i.fix(
                        "Use the automatic time step (Courant number 0.5, 1° per step)",
                        "value.reset",
                        json!({"node": format!("physics/{}", z.physics), "field": "time_step"}),
                    ),
                    None => i.hint("lower the target Courant number of the time stepping (physics > Time stepping), or give the interface's cells more thickness across it"),
                });
            }
        }
        _ => {}
    }
}

/// The `zone.set` parameters for zone `z` solved as `mode`.
fn set_mode(z: &RotorFacts, mode: RotatingMode) -> serde_json::Value {
    set_zone(z, |zone| {
        if let ZoneModel::Rotating(r) = &mut zone.model {
            r.mode = mode;
        }
    })
}

/// The `zone.set` parameters for zone `z` changed by `change`.
fn set_zone(z: &RotorFacts, change: impl FnOnce(&mut PhysicsZone)) -> serde_json::Value {
    let mut zone = z.zone.clone();
    change(&mut zone);
    let mut j = serde_json::to_value(&zone).unwrap_or_default();
    if let Some(o) = j.as_object_mut() {
        o.remove("provenance");
    }
    json!({"region": z.region, "zone": j})
}

/// The cylinder about `spin`'s axis around the box with these corners (radius and length
/// rounded up to three digits).
fn enclosing_cylinder(spin: &Spin, corners: &[[f64; 3]]) -> ZoneShape {
    let (mut lo, mut hi, mut radius) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
    for &p in corners {
        let along = dot(sub(p, spin.origin), spin.axis);
        lo = lo.min(along);
        hi = hi.max(along);
        radius = radius.max(spin.radius(p));
    }
    let mid = 0.5 * (lo + hi);
    let centre = [0, 1, 2].map(|k| spin.origin[k] + spin.axis[k] * mid);
    ZoneShape::Cylinder { centre, axis: spin.axis, radius: up(radius), length: up(hi - lo) }
}

/// The point of `spin`'s axis nearest `p`.
fn foot(spin: &Spin, p: [f64; 3]) -> [f64; 3] {
    let along = dot(sub(p, spin.origin), spin.axis);
    [0, 1, 2].map(|k| spin.origin[k] + spin.axis[k] * along)
}

/// `x` rounded up to three significant digits.
fn up(x: f64) -> f64 {
    if !(x.is_finite() && x > 0.0) {
        return x;
    }
    let step = 10f64.powf(x.log10().floor() - 2.0);
    (x / step - 1e-9).ceil() * step
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// A number to three decimals, without trailing zeros.
fn num(x: f64) -> String {
    let r = (x * 1000.0).round() / 1000.0;
    format!("{}", if r == 0.0 { 0.0 } else { r })
}

fn vec3(a: [f64; 3]) -> String {
    format!("{}, {}, {}", num(a[0]), num(a[1]), num(a[2]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Physics, RunFacts, Settling, Severity};
    use fluidcraft_case::periodic::MeshInterface;
    use fluidcraft_case::setup::{Turbulence, WallTreatment};
    use serde_json::Value;

    const MINE: [&str; 12] = [
        "bp.physics.rotating_zone_shape",
        "bp.boundary.rotor_walls_still",
        "bp.physics.frozen_rotor_unsteady",
        "bp.physics.rotation_axis",
        "bp.physics.rotation_solver",
        "bp.mesh.sliding_interface",
        "bp.time.sliding_step",
        "bp.run.sliding_revolutions",
        "bp.physics.sliding_start",
        "bp.physics.frozen_rotor_free_surface",
        "bp.physics.sliding_free_surface",
        "bp.time.sliding_courant",
    ];

    fn cylinder() -> Value {
        json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": 0.5, "length": 0.2})
    }

    /// A stirred tank: zone Rotor with `shape` and `model`, the blades moving by `blades`, the
    /// tank's walls at rest.
    fn tank(shape: Value, model: Value, blades: Value, time: &str) -> Setup {
        serde_json::from_value(json!({
            "materials": [{"name": "Water", "density": 998.0, "viscosity": 1e-3}],
            "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Water"}, "time": time,
                         "turbulence": "k_omega_sst", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Tank", "physics": "Flow",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Blades", "surfaces": ["blades"], "type": "wall", "motion": blades},
                            {"name": "Tank walls", "surfaces": ["tank"], "type": "wall"}],
                         "zones": [{"name": "Rotor", "shape": shape, "model": model}]}]
        }))
        .unwrap()
    }

    fn rotor(extra: Value) -> Value {
        let mut m = json!({"type": "rotating", "rpm": 120.0});
        for (k, v) in extra.as_object().unwrap() {
            m[k] = v.clone();
        }
        m
    }

    fn with_zone() -> Value {
        json!({"type": "with_zone", "zone": "Rotor"})
    }

    fn facts(s: &Setup) -> Facts {
        let p = s.physics.get(0).unwrap();
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: p.name.clone(),
                time: p.time,
                turbulence: Turbulence::KOmegaSst,
                wall_treatment: WallTreatment::AllYPlus,
                free_surface: false,
                moving_body: false,
            }),
            rotation: RotationFacts::of(s),
            ..Default::default()
        }
    }

    /// The findings of the rotating-machinery rules, each checked to be in the catalog.
    fn mine(f: &Facts) -> Vec<Issue> {
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| MINE.contains(&i.rule.as_str())).collect();
        assert!(v.iter().all(|i| rule(&i.rule).is_some()));
        v
    }

    /// The zone a `zone.set` fix sets.
    fn fixed_zone(i: &Issue) -> PhysicsZone {
        let fix = i.fix.as_ref().unwrap();
        assert_eq!(fix.command, "zone.set");
        assert_eq!(fix.params["region"], "Tank");
        serde_json::from_value(fix.params["zone"].clone()).unwrap()
    }

    #[test]
    fn a_rotor_turning_in_a_round_zone_follows_best_practice() {
        let s = tank(cylinder(), rotor(json!({})), with_zone(), "steady");
        let f = facts(&s);
        let r = f.rotation.as_ref().unwrap();
        assert_eq!(r.zones[0].turning, ["Blades"]);
        assert_eq!(r.zones[0].still, ["Tank walls"]);
        assert!(!r.zones[0].transient);
        assert_eq!(r.moving_walls, [("Tank".to_string(), "Blades".to_string(), WallMotion::WithZone { zone: "Rotor".into() })]);
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
        // a wall turning on its own at the zone's rotation turns with it; a sphere about a point
        // of the axis is round about it
        let shaft = json!({"type": "rotating", "rpm": 120.0, "origin": [0.0, 0.0, 3.0], "axis": [0.0, 0.0, 2.0]});
        let s = tank(json!({"type": "sphere", "centre": [0.0, 0.0, 0.1], "radius": 0.6}), rotor(json!({"origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]})), shaft, "steady");
        assert_eq!(RotationFacts::of(&s).unwrap().zones[0].turning, ["Blades"]);
        assert!(mine(&facts(&s)).is_empty(), "{:?}", mine(&facts(&s)));
        // no zone and no moving wall: nothing to know
        let mut s = tank(cylinder(), rotor(json!({})), Value::Null, "steady");
        s.regions.0[0].zones.0.clear();
        assert!(RotationFacts::of(&s).is_none());
    }

    #[test]
    fn a_zone_that_is_not_round_about_its_axis_is_made_so() {
        // a box about the z axis: the cylinder around it
        let s = tank(
            json!({"type": "box", "min": [-0.5, -0.5, -0.1], "max": [0.5, 0.5, 0.1]}),
            rotor(json!({"axis": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0]})),
            with_zone(),
            "steady",
        );
        let v = mine(&facts(&s));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.rotating_zone_shape", Severity::Warning));
        let ZoneShape::Cylinder { centre, axis, radius, length } = fixed_zone(&v[0]).shape else { panic!() };
        assert_eq!((centre, axis), ([0.0; 3], [0.0, 0.0, 1.0]));
        assert!((radius - 0.708).abs() < 1e-12 && radius >= 0.5_f64.sqrt(), "{radius}");
        assert!((length - 0.2).abs() < 1e-12, "{length}");
        // a sphere off the axis: centred on it
        let s =
            tank(json!({"type": "sphere", "centre": [0.2, 0.0, 0.3], "radius": 1.0}), rotor(json!({"axis": [0.0, 0.0, 1.0], "origin": [0.0, 0.0, 0.0]})), with_zone(), "steady");
        let v = mine(&facts(&s));
        assert!(v[0].message.contains("0.2 m off"), "{}", v[0].message);
        assert_eq!(fixed_zone(&v[0]).shape, ZoneShape::Sphere { centre: [0.0, 0.0, 0.3], radius: 1.0 });
        // a cylinder tilted from the zone's own axis: back to the cylinder's
        let s = tank(cylinder(), rotor(json!({"axis": [0.0, 0.1, 1.0]})), with_zone(), "steady");
        let v: Vec<Issue> = mine(&facts(&s)).into_iter().filter(|i| i.rule == "bp.physics.rotating_zone_shape").collect();
        assert!(v[0].message.contains("tilted 5.7°"), "{}", v[0].message);
        let ZoneModel::Rotating(m) = fixed_zone(&v[0]).model else { panic!() };
        assert_eq!((m.axis, m.origin, m.rpm), (None, None, 120.0));
        // and one beside it
        let s = tank(cylinder(), rotor(json!({"origin": [0.0, 0.25, 0.0]})), with_zone(), "steady");
        assert!(mine(&facts(&s))[0].message.contains("runs 0.25 m off"), "{:?}", mine(&facts(&s)));
    }

    #[test]
    fn a_zone_with_nothing_turning_in_it_is_flagged() {
        let mut s = tank(cylinder(), rotor(json!({})), Value::Null, "steady");
        let v = mine(&facts(&s));
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.boundary.rotor_walls_still", Severity::Warning));
        // two walls at rest: which is the rotor's is the user's call
        assert!(v[0].fix.is_none() && v[0].hint.is_some());
        // one: it turns with the zone
        s.regions.0[0].boundaries.0.pop();
        let v = mine(&facts(&s));
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!(fix.command, "boundary.motion");
        assert_eq!(fix.params, json!({"region": "Tank", "name": "Blades", "motion": {"type": "with_zone", "zone": "Rotor"}}));
        // a wall turning at another rate does not turn with the zone
        let other = json!({"type": "rotating", "rpm": 60.0, "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]});
        let s = tank(cylinder(), rotor(json!({})), other, "steady");
        assert!(RotationFacts::of(&s).unwrap().zones[0].turning.is_empty());
    }

    #[test]
    fn a_frozen_rotor_through_time_or_in_a_swinging_steady_run_is_flagged() {
        let s = tank(cylinder(), rotor(json!({})), with_zone(), "transient");
        let v = mine(&facts(&s));
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.frozen_rotor_unsteady", Severity::Info));
        assert!(v[0].hint.as_ref().unwrap().contains("sliding"));
        // steady, with the torque swinging by 20 % at the end
        let s = tank(cylinder(), rotor(json!({})), with_zone(), "steady");
        let mut f = facts(&s);
        let swing = Settling { report: "Torque".into(), mean: 2.0, spread: 0.2, drift: 0.01, scale: None, of_largest: None, change: None, over: None, rest: None };
        f.run = Some(RunFacts { finished: true, steady: true, steps: 1000, settled: vec![swing], ..Default::default() });
        let v = mine(&f);
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.frozen_rotor_unsteady", Severity::Warning));
        assert!(v[0].message.starts_with("Torque keeps swinging by 20 %"), "{}", v[0].message);
        // a settled run is fine
        f.run.as_mut().unwrap().settled[0].spread = 0.001;
        assert!(mine(&f).is_empty());
        // a sliding mesh is not a frozen rotor
        let s = tank(cylinder(), rotor(json!({"mode": "sliding_mesh"})), with_zone(), "transient");
        assert!(mine(&facts(&s)).iter().all(|i| i.rule != "bp.physics.frozen_rotor_unsteady"));
        // with an interface in the region, the frozen rotor through time can slide on it
        let mut s = tank(cylinder(), rotor(json!({})), with_zone(), "transient");
        s.regions.0[0].interfaces.0.push(MeshInterface::new("Slide", &["Rotor/outside"], &["Tank/inside"]));
        let v = mine(&facts(&s));
        assert_eq!(v.len(), 1, "{v:?}");
        let ZoneModel::Rotating(m) = fixed_zone(&v[0]).model else { panic!() };
        assert_eq!((m.mode, m.rpm), (RotatingMode::SlidingMesh, 120.0));
        assert!(v[0].fix.as_ref().unwrap().label.contains("sliding mesh"));
    }

    /// The tank with zone Rotor a sliding mesh through time, the physics' time step set to `dt`
    /// (None: automatic), after a run of the setup (so the frozen-rotor start is not asked for).
    fn sliding(dt: Option<f64>) -> (Setup, Facts) {
        let mut s = tank(cylinder(), rotor(json!({"mode": "sliding_mesh"})), with_zone(), "transient");
        s.regions.0[0].interfaces.0.push(MeshInterface::new("Slide", &["Rotor/outside"], &["Tank/inside"]));
        if let Some(dt) = dt {
            s.physics.0[0].time_step.set(dt);
        }
        let mut f = facts(&s);
        f.run = Some(RunFacts { finished: true, steps: 1000, ..Default::default() });
        (s, f)
    }

    #[test]
    fn a_sliding_rotor_turning_too_far_or_too_little_per_step_is_flagged() {
        // automatic: 1° per step, nothing to say
        let (s, f) = sliding(None);
        let r = f.rotation.as_ref().unwrap();
        assert_eq!((r.zones[0].physics.as_str(), r.zones[0].user_dt, r.zones[0].interfaces.as_slice()), ("Flow", None, &["Slide".to_string()][..]));
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
        assert_eq!(RotationFacts::of(&s).unwrap().end_time, None);
        // 5 ms at 120 rpm: 3.6° per step, back to the automatic step
        let (_, f) = sliding(Some(0.005));
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity, v[0].node.0.as_str()), ("bp.time.sliding_step", Severity::Warning, "physics/Flow"));
        assert!(v[0].message.starts_with("zone \"Rotor\" turns 3.6° per time step (100 steps per revolution)"), "{}", v[0].message);
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params), ("value.reset", &json!({"node": "physics/Flow", "field": "time_step"})));
        assert!(fix.label.contains("1° per step"), "{}", fix.label);
        // 0.5 ms: 0.36° per step, more steps than needed
        let (_, f) = sliding(Some(0.0005));
        let v = mine(&f);
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.time.sliding_step", Severity::Info));
        assert!(v[0].message.contains("0.36° per time step (1000 steps per revolution)") && v[0].message.contains("2.778 times"), "{}", v[0].message);
        // an LES may need its short Courant step
        let (_, mut f) = sliding(Some(0.0005));
        f.rotation.as_mut().unwrap().zones[0].scale_resolving = true;
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
        // within 0.5° to 2°: fine
        let (_, f) = sliding(Some(0.002));
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
    }

    #[test]
    fn a_sliding_run_needs_revolutions_before_it_stops_and_before_its_statistics() {
        // stopping after 1 s at 120 rpm: 2 revolutions
        let (_, mut f) = sliding(None);
        let r = f.rotation.take().unwrap().ending(Some(1.0));
        f.rotation = Some(r);
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity, v[0].node.0.as_str()), ("bp.run.sliding_revolutions", Severity::Warning, "stopping"));
        assert!(v[0].message.starts_with("the run stops after 2 revolutions of zone \"Rotor\""), "{}", v[0].message);
        assert!(v[0].hint.as_ref().unwrap().contains("at least 5 revolutions (2.5 s"), "{:?}", v[0].hint);
        // 10 s: 20 revolutions
        f.rotation.as_mut().unwrap().end_time = Some(10.0);
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
        // statistics from 1 s: after 2 revolutions, started after 5 instead
        let (mut s, _) = sliding(None);
        let mut sr = fluidcraft_case::scale_resolving::ScaleResolving { statistics: fluidcraft_case::scale_resolving::Statistics::On, ..Default::default() };
        sr.statistics_start.set(1.0);
        s.physics.0[0].scale_resolving = Some(sr);
        let mut f = facts(&s);
        f.run = Some(RunFacts::default());
        assert_eq!(f.rotation.as_ref().unwrap().zones[0].statistics_start, Some(1.0));
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity, v[0].node.0.as_str()), ("bp.run.sliding_revolutions", Severity::Info, "physics/Flow"));
        let fix = v[0].fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params), ("scale_resolving.set", &json!({"physics": "Flow", "statistics_start": 2.5})));
        // statistics off: nothing to start
        s.physics.0[0].scale_resolving.as_mut().unwrap().statistics = fluidcraft_case::scale_resolving::Statistics::Off;
        assert_eq!(RotationFacts::of(&s).unwrap().zones[0].statistics_start, None);
    }

    #[test]
    fn a_sliding_mesh_needs_a_mesh_with_a_seam_and_is_best_started_from_a_frozen_rotor() {
        // the automated mesh is made in one piece: use the frozen rotor, or import a mesh
        let (_, mut f) = sliding(None);
        f.fv_mesh = Some(crate::FvMesh { mesh: "Automated mesh".into(), source: FvSource::Automated, automated_alternative: None, layers: None, thin: None });
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.mesh.sliding_interface", Severity::Warning));
        assert!(v[0].message.contains("the automated mesh \"Automated mesh\" is made in one piece"), "{}", v[0].message);
        assert!(v[0].hint.as_ref().unwrap().contains("import a mesh"));
        let ZoneModel::Rotating(m) = fixed_zone(&v[0]).model else { panic!() };
        assert_eq!(m.mode, RotatingMode::FrozenRotor);
        // an imported mesh can have one (the solver checks its shape when the run starts)
        f.fv_mesh.as_mut().unwrap().source = FvSource::File;
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
        // before any run of the setup: start it from a frozen rotor
        f.run = None;
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.sliding_start", Severity::Info));
        assert!(v[0].hint.as_ref().unwrap().contains("run.resume"), "{:?}", v[0].hint);
        // a steady sliding mesh is the set-up check's
        let mut s = tank(cylinder(), rotor(json!({"mode": "sliding_mesh"})), with_zone(), "steady");
        s.physics.0[0].time_step.set(0.1);
        assert!(mine(&facts(&s)).is_empty(), "{:?}", mine(&facts(&s)));
    }

    #[test]
    fn an_axis_of_another_length_is_made_unit() {
        let s = tank(cylinder(), rotor(json!({"axis": [0.0, 0.0, 2.0]})), with_zone(), "steady");
        let v = mine(&facts(&s));
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.rotation_axis", Severity::Info));
        assert!(v[0].message.contains("(0, 0, 2) is 2 long") && v[0].message.contains("120 rpm"), "{}", v[0].message);
        let ZoneModel::Rotating(m) = fixed_zone(&v[0]).model else { panic!() };
        assert_eq!(m.axis, Some([0.0, 0.0, 1.0]));
    }

    #[test]
    fn solvers_that_turn_nothing_say_so() {
        let s = tank(cylinder(), rotor(json!({})), with_zone(), "steady");
        let mut f = facts(&s);
        f.solver = SolverKind::Lbm;
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(v[0].rule, "bp.physics.rotation_solver");
        assert!(v[0].message.starts_with("the lattice Boltzmann method has no rotating zones: it leaves zone \"Rotor\" and wall \"Blades\" at rest"), "{}", v[0].message);
        assert_eq!(v[0].fix.as_ref().unwrap().command, "solver.set");
        // walls that move by themselves it has: a wheel and the ground under it
        let alone = |motion: serde_json::Value, solver: SolverKind| {
            let mut s = tank(cylinder(), rotor(json!({})), motion, "steady");
            s.regions.0[0].zones.0.clear();
            let mut f = facts(&s);
            f.solver = solver;
            f
        };
        let (wheel, ground) = (json!({"type": "rotating", "rpm": 60.0, "origin": [0, 0, 0], "axis": [0, 0, 1]}), json!({"type": "slides", "velocity": [1.0, 0.0, 0.0]}));
        for motion in [&wheel, &ground] {
            assert!(mine(&alone(motion.clone(), SolverKind::Lbm)).is_empty());
        }
        // the density-based solver turns no zones, with a hint to the pressure-based one (of a wall that turns the case check says so)
        let mut f = facts(&s);
        f.stream = Some(crate::StreamFacts {
            physics: "Flow".into(),
            fluid: "Air".into(),
            speed: 600.0,
            density: 1.2,
            mach: Some(2.0),
            reflecting_sides: vec![],
            free_stream: None,
            constant_viscosity: None,
            laminar_flux: None,
        });
        let v = mine(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.starts_with("the density-based solver turns nothing: it leaves zone \"Rotor\" at rest; ") && v[0].fix.is_none(), "{v:?}");
        // a wall alone: the solver slides it, or the case check says that it does not turn it
        f.rotation.as_mut().unwrap().zones.clear();
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
        // the free-surface solver turns zones and walls
        let mut f = facts(&s);
        f.physics.as_mut().unwrap().free_surface = true;
        assert!(mine(&f).is_empty(), "{:?}", mine(&f));
    }

    /// The tank as a free-surface run through time, calm water at `level` m (z up), zone Rotor
    /// turning as `mode`, with an interface to slide along when `interface`.
    fn sea_tank(level: f64, mode: &str, interface: bool) -> Setup {
        let mut s = tank(cylinder(), rotor(json!({"mode": mode})), with_zone(), "transient");
        s.physics.0[0] = serde_json::from_value(json!({"name": "Flow", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                                                       "turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": level}}))
        .unwrap();
        if interface {
            s.regions.0[0].interfaces.0.push(MeshInterface::new("Slide", &["Rotor/outside"], &["Tank/inside"]));
        }
        s
    }

    /// The free-surface findings of the rotating-machinery rules.
    fn surface_rules(f: &Facts) -> Vec<Issue> {
        mine(f).into_iter().filter(|i| i.rule.ends_with("free_surface") || i.rule == "bp.time.sliding_courant").collect()
    }

    #[test]
    fn a_frozen_rotor_across_the_free_surface_is_flagged_and_slides_where_it_can() {
        // the zone, a cylinder about z of length 0.2 at the origin, runs from -0.1 m to 0.1 m up
        let s = sea_tank(0.05, "frozen_rotor", false);
        let mut f = facts(&s);
        f.physics.as_mut().unwrap().free_surface = true;
        let z = &f.rotation.as_ref().unwrap().zones[0];
        assert_eq!(z.surface, Some(RotorSurface { bottom: -0.1, top: 0.1, level: Some(0.05) }));
        let v = surface_rules(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.frozen_rotor_free_surface", Severity::Warning));
        assert!(v[0].message.starts_with("the still water level (0.05 m) runs through zone \"Rotor\" (from -0.1 m to 0.1 m up), a frozen rotor"), "{}", v[0].message);
        assert!(v[0].fix.is_none() && v[0].hint.as_ref().unwrap().contains("sliding mesh"), "{:?}", v[0]);
        // with an interface in the region, the rotor can slide on it
        let mut f = facts(&sea_tank(0.05, "frozen_rotor", true));
        f.physics.as_mut().unwrap().free_surface = true;
        let v = surface_rules(&f);
        let ZoneModel::Rotating(m) = fixed_zone(&v[0]).model else { panic!() };
        assert_eq!(m.mode, RotatingMode::SlidingMesh);
        // deep below the surface: nothing to say, until a run finds the surface reached it
        let mut f = facts(&sea_tank(0.5, "frozen_rotor", false));
        assert!(surface_rules(&f).is_empty(), "{:?}", surface_rules(&f));
        let note = format!("{NOTE_SURFACE_AT_FROZEN}Rotor at t = 1.2000 s: a frozen rotor holds the surface as if all the fluid in the zone turned with it");
        let other = format!("{NOTE_SURFACE_AT_FROZEN}Rotor 2 at t = 1.2000 s: …");
        f.rotation = f.rotation.take().map(|r| r.with_notes(&[other.clone()]));
        assert!(surface_rules(&f).is_empty(), "{:?}", surface_rules(&f));
        f.rotation = f.rotation.take().map(|r| r.with_notes(&["something else".into(), note.clone()]));
        let v = surface_rules(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(v[0].message, format!("the latest run found: {note}"));
        // a rotor at rest holds nothing
        let mut s = sea_tank(0.05, "frozen_rotor", false);
        s.regions.0[0].zones.0[0].model = serde_json::from_value(rotor(json!({"rpm": 0.0}))).unwrap();
        assert!(surface_rules(&facts(&s)).is_empty());
        // one fluid: no surface
        assert_eq!(RotationFacts::of(&tank(cylinder(), rotor(json!({})), with_zone(), "transient")).unwrap().zones[0].surface, None);
    }

    #[test]
    fn a_sliding_zone_across_the_free_surface_or_crossed_too_fast_is_flagged() {
        let mut f = facts(&sea_tank(0.0, "sliding_mesh", true));
        f.run = Some(RunFacts { finished: true, steps: 100, ..Default::default() });
        let v = surface_rules(&f);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.sliding_free_surface", Severity::Warning));
        assert!(v[0].message.contains("a sliding mesh: the free surface runs through its sliding interface"), "{}", v[0].message);
        assert!(v[0].hint.as_ref().unwrap().contains("only just enclose the rotor"), "{:?}", v[0].hint);
        // a tilted cylinder reaches higher: its ends' rims
        let mut s = sea_tank(0.3, "sliding_mesh", true);
        s.regions.0[0].zones.0[0].shape =
            serde_json::from_value(json!({"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.5, "length": 0.2})).unwrap();
        let z = RotationFacts::of(&s).unwrap().zones.remove(0);
        assert_eq!(z.surface, Some(RotorSurface { bottom: -0.5, top: 0.5, level: Some(0.3) }));
        // below the surface, a run that found the Courant number too high at the interface
        let (_, mut f) = sliding(None);
        let mut s = sea_tank(1.0, "sliding_mesh", true);
        s.physics.0[0].time_step.set(0.002);
        f.rotation = RotationFacts::of(&s).map(|r| {
            r.with_notes(&[
                format!("{NOTE_SLIDING_COURANT}Rotor reached 1.35 at t = 0.1000 s: the fluids crossed more than a cell in a step there"),
                format!("{NOTE_SURFACE_AT_SLIDING}Rotor at t = 0.2000 s: it is smeared where it passes through them"),
            ])
        });
        let v = surface_rules(&f);
        assert_eq!(v.iter().map(|i| i.rule.as_str()).collect::<Vec<_>>(), ["bp.physics.sliding_free_surface", "bp.time.sliding_courant"], "{v:?}");
        assert!(v[0].message.starts_with("the latest run found: the free surface reached the sliding interfaces of zone Rotor"), "{}", v[0].message);
        let fix = v[1].fix.as_ref().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params), ("value.reset", &json!({"node": "physics/Flow", "field": "time_step"})));
        // a short step set by hand is no matter with a free surface: its Courant number may need it
        let mut s = sea_tank(1.0, "sliding_mesh", true);
        s.physics.0[0].time_step.set(0.0001);
        let mut f = facts(&s);
        f.run = Some(RunFacts { finished: true, steps: 100, ..Default::default() });
        assert!(mine(&f).iter().all(|i| i.rule != "bp.time.sliding_step"), "{:?}", mine(&f));
    }
}
