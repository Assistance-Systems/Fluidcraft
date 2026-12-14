// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating parts: walls that turn, and how a rotating zone around a rotor is solved.
//!
//! A rotor (impeller, propeller, fan, stirrer) is set up as a rotating zone around it, a
//! [`crate::zones::Rotating`] physics zone, whose walls (blades, hub) move with the zone
//! ([`WallMotion::WithZone`]). A wall can also turn on its own, without a zone
//! ([`WallMotion::Rotating`]): a shaft, a rotating cylinder or disk, the inner cylinder of a
//! Taylor–Couette cell. A wall that turns on its own must be a surface of revolution about its
//! axis, so that it slides along itself; a wall that is not (a blade) moves through the fluid,
//! which a fixed mesh can only follow with a rotating zone around it.
//!
//! Direction: a rotation rate is right-handed about its axis. With the right thumb along the
//! axis, the fingers curl the way the part turns; looking from the tip of the axis back towards
//! its origin, the part turns anticlockwise. A negative rate turns the other way.
//!
//! STAR-CCM+ calls a wall that turns a wall with "Tangential velocity specification: local
//! rotation rate" (or one that moves with a region's "Motion"); Fluent a "Moving wall,
//! rotational" (absolute, or "relative to adjacent cell zone").
//!
//! A rotating zone solved as a sliding mesh ([`RotatingMode::SlidingMesh`]) turns its cells
//! every time step: it needs transient physics and a mesh interface between the rotor's cells and
//! the stator's ([`sliding_issues`], rule `zone.sliding_mesh`), and its time step is automatic,
//! the rotor turning [`SLIDING_DEGREES_PER_STEP`] per step ([`refresh_time_step`]).

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved, Source};
use crate::setup::{BodyMotion, BoundaryKind, Continuum, Region, Setup, Time};
use crate::zones::{PhysicsZone, Rotating, ZoneModel};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// How a rotating zone is solved.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RotatingMode {
    /// The mesh stays where it is and the flow in the zone is solved as seen from the rotor
    /// (a moving reference frame): one rotor position, steady ("Moving reference frame" in
    /// STAR-CCM+, "Frame motion" / MRF in Fluent, "frozen rotor").
    #[default]
    FrozenRotor,
    /// The zone's cells turn with the rotor every time step and slide along the stator through
    /// a mesh interface: the blades pass the stator, transient ("Rigid body motion" in
    /// STAR-CCM+, "Mesh motion" / sliding mesh in Fluent). The rotor is meshed apart from the
    /// stator, inside a surface of revolution about the axis, and joined to it by the interface.
    SlidingMesh,
}

impl RotatingMode {
    pub const ALL: [RotatingMode; 2] = [RotatingMode::FrozenRotor, RotatingMode::SlidingMesh];

    /// The name in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            RotatingMode::FrozenRotor => "frozen_rotor",
            RotatingMode::SlidingMesh => "sliding_mesh",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            RotatingMode::FrozenRotor => "Frozen rotor (steady, rotating frame)",
            RotatingMode::SlidingMesh => "Sliding mesh (transient, the rotor turns)",
        }
    }
}

/// How a no-slip wall moves (none: it stands still).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum WallMotion {
    /// Slides along itself at `velocity` (m/s, X/Y/Z): a moving belt, the lid of a cavity, a
    /// moving ground. Only the part along the wall counts: each face drops the part of the
    /// velocity normal to it ("Wall > Tangential velocity: Vector" in STAR-CCM+, "Moving wall,
    /// translational" in Fluent).
    Slides { velocity: [f64; 3] },
    /// Turns at `rpm` (right-handed about `axis`) about the axis through `origin` (m): a shaft,
    /// a rotating cylinder or disk. The wall must be a surface of revolution about the axis.
    Rotating { rpm: f64, origin: [f64; 3], axis: [f64; 3] },
    /// Turns with the rotating zone `zone` of the same region: the blades and hub of a rotor
    /// inside its rotating frame ("relative to adjacent cell zone").
    WithZone { zone: String },
}

impl WallMotion {
    /// What is wrong with the motion's own settings, if anything.
    pub fn problem(&self) -> Option<String> {
        match self {
            WallMotion::Slides { velocity } if !velocity.iter().all(|x| x.is_finite()) => Some("the wall velocity must be numbers (m/s)".into()),
            WallMotion::Slides { .. } => None,
            WallMotion::Rotating { rpm, origin, axis } => {
                if !rpm.is_finite() {
                    Some("the rotation rate must be a number (rpm)".into())
                } else if !origin.iter().all(|x| x.is_finite()) {
                    Some("the axis origin must be a point".into())
                } else if crate::setup::unit(*axis).is_none() {
                    Some("the rotation axis must not be zero".into())
                } else {
                    None
                }
            }
            WallMotion::WithZone { zone } if zone.trim().is_empty() => Some("name the rotating zone the wall turns with".into()),
            WallMotion::WithZone { .. } => None,
        }
    }

    /// In plain words: "turns at 100 rpm" or "turns with zone Rotor".
    pub fn describe(&self) -> String {
        match self {
            WallMotion::Slides { velocity } => format!("slides at ({}, {}, {}) m/s", velocity[0], velocity[1], velocity[2]),
            WallMotion::Rotating { rpm, .. } => format!("turns at {rpm} rpm"),
            WallMotion::WithZone { zone } => format!("turns with zone {zone}"),
        }
    }
}

/// A steady rotation: angular velocity `omega` (rad/s, right-handed) about the unit vector
/// `axis` through `origin`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spin {
    pub origin: [f64; 3],
    pub axis: [f64; 3],
    pub omega: f64,
}

impl Spin {
    /// From a rate in rpm; None for a zero or non-finite axis.
    pub fn from_rpm(rpm: f64, origin: [f64; 3], axis: [f64; 3]) -> Option<Spin> {
        let axis = crate::setup::unit(axis)?;
        (rpm.is_finite() && origin.iter().all(|x| x.is_finite())).then_some(Spin { origin, axis, omega: rpm * std::f64::consts::TAU / 60.0 })
    }

    /// The angular velocity vector Ω = ω a, rad/s.
    pub fn vector(&self) -> [f64; 3] {
        self.axis.map(|a| a * self.omega)
    }

    /// Revolutions per minute.
    pub fn rpm(&self) -> f64 {
        self.omega * 60.0 / std::f64::consts::TAU
    }

    /// The velocity of the point `x` turning with this rotation, Ω × (x − origin), m/s.
    pub fn velocity(&self, x: [f64; 3]) -> [f64; 3] {
        let w = self.vector();
        let r = [x[0] - self.origin[0], x[1] - self.origin[1], x[2] - self.origin[2]];
        [w[1] * r[2] - w[2] * r[1], w[2] * r[0] - w[0] * r[2], w[0] * r[1] - w[1] * r[0]]
    }

    /// Distance of `x` from the axis, m.
    pub fn radius(&self, x: [f64; 3]) -> f64 {
        let r = [x[0] - self.origin[0], x[1] - self.origin[1], x[2] - self.origin[2]];
        let along = r[0] * self.axis[0] + r[1] * self.axis[1] + r[2] * self.axis[2];
        (r[0] * r[0] + r[1] * r[1] + r[2] * r[2] - along * along).max(0.0).sqrt()
    }

    /// The same rotation: rates within `tol` (relative) and the same axis line.
    pub fn same_as(&self, o: &Spin, tol: f64) -> bool {
        let scale = self.omega.abs().max(o.omega.abs()).max(1e-300);
        let parallel = self.axis.iter().zip(&o.axis).map(|(a, b)| a * b).sum::<f64>();
        // the same rotation about an axis given the other way round is the opposite rate
        let w = if parallel < 0.0 { -o.omega } else { o.omega };
        let off = self.radius(o.origin);
        (self.omega - w).abs() <= tol * scale && parallel.abs() >= 1.0 - tol && off <= tol.max(1e-9)
    }
}

impl Rotating {
    /// The zone's rotation, with the axis its own or the zone's cylinder's (None without one).
    pub fn spin(&self, shape: &crate::setup::ZoneShape) -> Option<Spin> {
        let (origin, axis) = self.axis_of(shape)?;
        Spin::from_rpm(self.rpm, origin, axis)
    }
}

/// The velocity of the free stream of region `r`: its inlet's speed along its direction, m/s
/// (the first inlet that has a direction; None without one). A moving ground slides at it.
pub fn free_stream_velocity(r: &Region) -> Option<[f64; 3]> {
    r.boundaries.iter().find_map(|b| match b.kind {
        BoundaryKind::Inlet { speed, .. } => b.inflow_direction().map(|d| d.map(|x| x * speed)),
        _ => None,
    })
}

/// The boundary of region `r` that is the −Z face of the domain alone (the ground of a wind
/// tunnel once "Tunnel sides" is split per surface), if there is one.
pub fn ground_boundary(r: &Region) -> Option<&crate::setup::Boundary> {
    r.boundaries.iter().find(|b| matches!(b.surfaces.as_slice(), [s] if s == "domain/z-"))
}

/// The rotation of a wall that moves by `m` in region `r`: its own, or that of the rotating zone
/// it turns with.
pub fn spin_of(m: &WallMotion, r: &Region) -> Result<Spin, String> {
    match m {
        WallMotion::Slides { .. } => Err("a sliding wall does not turn".into()),
        WallMotion::Rotating { rpm, origin, axis } => Spin::from_rpm(*rpm, *origin, *axis).ok_or_else(|| m.problem().unwrap_or_else(|| "the rotation is not valid".into())),
        WallMotion::WithZone { zone } => {
            let z = r.zones.by_name(zone).ok_or_else(|| no_zone(r, zone))?;
            let ZoneModel::Rotating(rot) = &z.model else {
                return Err(format!("zone \"{zone}\" is a {}, not a rotating frame: a wall can only turn with a rotating zone", z.model.label().to_lowercase()));
            };
            rot.spin(&z.shape).ok_or_else(|| format!("zone \"{zone}\" has no rotation axis: give it one, or make it a cylinder"))
        }
    }
}

/// The rotating zones of region `r`.
pub fn rotating_zones(r: &Region) -> Vec<&str> {
    r.zones.iter().filter(|z| matches!(z.model, ZoneModel::Rotating(_))).map(|z| z.name.as_str()).collect()
}

fn no_zone(r: &Region, zone: &str) -> String {
    match rotating_zones(r).as_slice() {
        [] => format!("region \"{}\" has no rotating zone \"{zone}\": add one around the rotor (a rotating frame)", r.name),
        names => format!("region \"{}\" has no rotating zone \"{zone}\"; its rotating zones: {}", r.name, names.join(", ")),
    }
}

/// What is wrong with giving boundary `name` of region `r` the motion `m` (the check of
/// `boundary.motion`).
pub fn motion_problem(r: &Region, name: &str, m: &WallMotion) -> Option<String> {
    let b = r.boundaries.by_name(name)?;
    if !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
        return Some(format!("boundary \"{name}\" is not a no-slip wall: only walls turn (a slip wall has no friction to pass its motion on)"));
    }
    if let Some(p) = m.problem() {
        return Some(p);
    }
    match m {
        WallMotion::Slides { .. } => None,
        _ => spin_of(m, r).err(),
    }
}

/// The setup issues of region `r`'s rotating walls and zones (rules `boundary.motion_kind`,
/// `boundary.motion_invalid`, `boundary.motion_zone` and `zone.sliding_mesh`). `node` is the
/// region's node.
pub fn issues(r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    for b in r.boundaries.iter() {
        let Some(m) = &b.motion else { continue };
        let bn = node.child(&b.name);
        let remove = json!({"region": r.name, "name": b.name, "motion": null});
        if !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
            let what = if matches!(b.kind, BoundaryKind::Wall { slip: true }) { "a slip wall has no friction, so its motion does nothing" } else { "only no-slip walls turn" };
            v.push(Issue::error(bn, format!("boundary \"{}\" {}, but {what}", b.name, m.describe())).rule("boundary.motion_kind").fix(
                "Remove the wall motion",
                "boundary.motion",
                remove,
            ));
            continue;
        }
        if let Some(p) = m.problem() {
            v.push(Issue::error(bn, format!("boundary \"{}\": {p}", b.name)).rule("boundary.motion_invalid"));
            continue;
        }
        if matches!(m, WallMotion::Slides { .. }) {
            continue;
        }
        if let Err(e) = spin_of(m, r) {
            let mut i = Issue::error(bn, format!("boundary \"{}\": {e}", b.name)).rule("boundary.motion_zone");
            if let [only] = rotating_zones(r).as_slice() {
                i = i.fix(format!("Turn with zone \"{only}\""), "boundary.motion", json!({"region": r.name, "name": b.name, "motion": {"type": "with_zone", "zone": only}}));
            }
            v.push(i);
        }
    }
    v
}

/// Degrees a sliding mesh's rotor turns in one automatic time step: the middle of the 0.5° to
/// 2° per time step that the ITTC's guidelines ask of a turning propeller (ITTC, Recommended
/// Procedures and Guidelines 7.5-03-03-01, "Practical Guidelines for Ship Self-Propulsion CFD",
/// 2014).
pub const SLIDING_DEGREES_PER_STEP: f64 = 1.0;

/// The degrees per time step the ITTC's guidelines ask of a turning rotor: at least 0.5°, at
/// most 2° (ITTC 7.5-03-03-01, 2014).
pub const SLIDING_DEGREES_PER_STEP_RANGE: (f64, f64) = (0.5, 2.0);

/// Revolutions a sliding mesh's rotor turns before its flow is taken to repeat from one
/// revolution to the next (and automatic time statistics start): FluidCraft's lower bound for a
/// run started from a frozen rotor. Started from rest, laminar flow in stirred tanks took about
/// 15 (Re = 40) to 35 (Re = 1200) revolutions to become periodic (A. Bakker, R. D. LaRoche,
/// M.-H. Wang and R. V. Calabrese, "Sliding mesh simulation of laminar flow in stirred reactors",
/// Chemical Engineering Research and Design 75(A1), 42–44, 1997).
pub const SLIDING_SETTLING_REVOLUTIONS: f64 = 5.0;

/// The rule of the automatic time step of a sliding mesh.
pub const SLIDING_TIME_STEP_RULE: &str = "dt.sliding";

/// How a free-surface run's notes start when the free surface reached a frozen-rotor zone that
/// it did not cross at the start; the zone's name follows, then " at t = ". The advisor reads
/// these notes (`fluidcraft_advisor::RotationFacts::with_notes`).
pub const NOTE_SURFACE_AT_FROZEN: &str = "the free surface reached frozen-rotor zone ";

/// How a free-surface run's notes start when the free surface reached a sliding zone's
/// interfaces; the zone's name follows, then " at t = ".
pub const NOTE_SURFACE_AT_SLIDING: &str = "the free surface reached the sliding interfaces of zone ";

/// How a free-surface run's notes start when the Courant number at a sliding zone's interfaces
/// rose above 1; the zone's name follows, then " reached ".
pub const NOTE_SLIDING_COURANT: &str = "the Courant number at the sliding interfaces of zone ";

/// What to do when a sliding zone has no interface around it.
pub const SLIDING_INTERFACE_HINT: &str = "mesh the rotor's surroundings as a part of its own, inside a surface of revolution about the axis (a cylinder in the gap between the blade tips and the stator, closed by discs), and join it to the stator with a mesh interface (interface.add) that has that part's outer surfaces on one side and the stator's matching surfaces on the other; or use the frozen rotor";

/// The time step (s) in which a rotor at `rpm` turns by [`SLIDING_DEGREES_PER_STEP`]:
/// 1/(6 |rpm|) for one degree. Infinite for a rotor at rest.
pub fn sliding_time_step(rpm: f64) -> f64 {
    SLIDING_DEGREES_PER_STEP / (6.0 * rpm.abs())
}

/// Degrees a rotor at `rpm` turns in a time step of `dt` seconds: 6 |rpm| Δt.
pub fn degrees_per_step(rpm: f64, dt: f64) -> f64 {
    6.0 * rpm.abs() * dt
}

/// The zones of region `r` solved as sliding meshes, with their rotation.
pub fn sliding_zones(r: &Region) -> Vec<(&PhysicsZone, &Rotating)> {
    r.zones
        .iter()
        .filter_map(|z| match &z.model {
            ZoneModel::Rotating(m) if m.mode == RotatingMode::SlidingMesh => Some((z, m)),
            _ => None,
        })
        .collect()
}

/// The rate (|rpm|) of the fastest sliding rotor in the regions of physics `physics`; None
/// without one.
pub fn fastest_sliding_rpm(setup: &Setup, physics: &str) -> Option<f64> {
    setup.regions.iter().filter(|r| r.physics == physics).flat_map(sliding_zones).map(|(_, m)| m.rpm.abs()).filter(|w| w.is_finite()).reduce(f64::max)
}

/// Zone `z` as a frozen rotor, for a fix that goes back to it (`zone.set`).
fn as_frozen(z: &PhysicsZone) -> serde_json::Value {
    let mut frozen = serde_json::to_value(z).unwrap_or_default();
    if let Some(o) = frozen.as_object_mut() {
        o.remove("provenance");
    }
    frozen["model"]["mode"] = json!(RotatingMode::FrozenRotor.id());
    frozen
}

/// The part surfaces of `setup` that nothing in region `r` takes (no boundary, periodic pair or
/// interface): the walls by default, among them the two sides of an interface not made yet.
fn free_surfaces(setup: &Setup, r: &Region) -> Vec<String> {
    let taken = |s: &String| {
        r.boundaries.iter().any(|b| b.name == *s || b.surfaces.contains(s))
            || r.periodic.iter().any(|p| p.side_a.contains(s) || p.side_b.contains(s))
            || r.interfaces.iter().any(|i| i.side_a.contains(s) || i.side_b.contains(s))
    };
    setup.surfaces().into_iter().filter(|s| !s.starts_with("domain/") && !taken(s)).collect()
}

/// The setup issues of region `r`'s sliding meshes (rule `zone.sliding_mesh`): a sliding zone
/// needs transient physics and a mesh interface around it, one per region, without frozen-rotor
/// zones, periodic pairs or radiation next to it. `node` is the region's node. Whether an
/// interface really lies around the zone needs the mesh: the run checks that.
pub fn sliding_issues(setup: &Setup, r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let phys = setup.physics.by_name(&r.physics);
    for (k, (z, _)) in sliding_zones(r).into_iter().enumerate() {
        let zn = node.child("zones").child(&z.name);
        let frozen = |i: Issue| i.rule("zone.sliding_mesh").fix("Use the frozen rotor (moving reference frame)", "zone.set", json!({"region": r.name, "zone": as_frozen(z)}));
        if let Some(c) = phys.filter(|c| c.time != Time::Transient) {
            v.push(
                Issue::error(zn, format!("zone \"{}\" is a sliding mesh, which turns the rotor's cells in time, but physics \"{}\" is steady", z.name, c.name))
                    .rule("zone.sliding_mesh")
                    .fix("Make the physics transient", "physics.set", json!({"name": c.name, "time": "transient"}))
                    .hint("or set the zone's rotor motion to frozen rotor for a steady run"),
            );
            continue;
        }
        if k > 0 {
            v.push(frozen(Issue::error(zn, format!("zone \"{}\" is a second sliding mesh in region \"{}\": one per region for now", z.name, r.name))));
            continue;
        }
        if let Some(f) = r.zones.iter().find(|f| matches!(&f.model, ZoneModel::Rotating(m) if m.mode == RotatingMode::FrozenRotor)) {
            v.push(frozen(Issue::error(
                zn.clone(),
                format!("zone \"{}\" is a sliding mesh and zone \"{}\" a frozen rotor in the same region: the two do not mix yet", z.name, f.name),
            )));
        }
        if !r.periodic.is_empty() {
            v.push(frozen(
                Issue::error(zn.clone(), format!("region \"{}\" has periodic pairs, which do not work with a sliding mesh yet", r.name))
                    .hint("mesh the whole circumference and remove the pairs, or use the frozen rotor"),
            ));
        }
        if phys.and_then(|c| c.energy.as_ref()).is_some_and(|e| e.radiation.is_some()) {
            v.push(frozen(Issue::error(zn.clone(), "thermal radiation does not work with a sliding mesh yet").hint("switch the radiation off, or use the frozen rotor")));
        }
        if r.interfaces.is_empty() {
            let i = Issue::error(
                zn,
                format!(
                    "zone \"{}\" is a sliding mesh, which slides along a mesh interface between the rotor's cells and the stator's, and region \"{}\" has none",
                    z.name, r.name
                ),
            )
            .rule("zone.sliding_mesh")
            .hint(SLIDING_INTERFACE_HINT);
            // two surfaces nothing takes are most likely the two sides of the interface
            v.push(match free_surfaces(setup, r).as_slice() {
                [a, b] => i.fix(
                    format!("Join \"{a}\" and \"{b}\" by an interface"),
                    "interface.add",
                    json!({"region": r.name, "interface": {"name": r.interfaces.unique_name("Sliding interface"), "side_a": [a], "side_b": [b]}}),
                ),
                _ => i.fix("Use the frozen rotor (moving reference frame)", "zone.set", json!({"region": r.name, "zone": as_frozen(z)})),
            });
        }
    }
    v
}

/// The setup issues of region `r`'s rotating zones in a free-surface physics (rule
/// `zone.rotating_moving_mesh`): the free-surface solver turns frozen rotors and sliding meshes,
/// but not on a mesh that moves with a body (the first body, free to move), as the run would say
/// when it starts. `node` is the region's node.
pub fn free_surface_issues(setup: &Setup, r: &Region, node: &NodePath) -> Vec<Issue> {
    if !setup.physics.by_name(&r.physics).is_some_and(|c| c.free_surface()) {
        return vec![];
    }
    let Some(body) = setup.bodies.iter().next().filter(|b| matches!(b.motion, BodyMotion::Free { .. })) else { return vec![] };
    let mut fixed = serde_json::to_value(body).unwrap_or_default();
    if let Some(o) = fixed.as_object_mut() {
        o.remove("provenance");
    }
    fixed["motion"] = json!({"type": "fixed"});
    r.zones
        .iter()
        .filter(|z| matches!(z.model, ZoneModel::Rotating(_)))
        .map(|z| {
            Issue::error(
                node.child("zones").child(&z.name),
                format!(
                    "zone \"{}\" turns in a free-surface run whose mesh moves with body \"{}\": the free-surface solver does not turn zones on a moving mesh yet",
                    z.name, body.name
                ),
            )
            .rule("zone.rotating_moving_mesh")
            .fix(format!("Hold body \"{}\" fixed", body.name), "body.set", json!({"body": fixed.clone()}))
            .hint("or model the rotor as a propeller disk (a zone with the actuator_disk model), which works on a moving mesh")
        })
        .collect()
}

/// Bring the automatic time step of physics with a sliding mesh up to date: the fastest sliding
/// rotor of its regions turns [`SLIDING_DEGREES_PER_STEP`] per step (rule
/// [`SLIDING_TIME_STEP_RULE`]). An LES or DES leaves it to the solver, which takes the smaller
/// of this and its Courant step. A time step you set stays; physics without a sliding mesh keep
/// theirs, unless it came from this rule, which then goes back to the solver's choice.
pub fn refresh_time_step(setup: &mut Setup) {
    let fastest: Vec<Option<f64>> = setup.physics.0.iter().map(|c| fastest_sliding_rpm(setup, &c.name)).collect();
    for (c, rpm) in setup.physics.0.iter_mut().zip(fastest) {
        let ours = matches!(&c.time_step.source, Source::Auto { rule, .. } if rule == SLIDING_TIME_STEP_RULE);
        match rpm {
            Some(rpm) if rpm > 0.0 && c.time == Time::Transient && !c.turbulence.is_scale_resolving() => {
                c.time_step.refresh(Resolved::auto(
                    sliding_time_step(rpm),
                    SLIDING_TIME_STEP_RULE,
                    "Δt = 1/(6 rpm): the fastest sliding rotor turns 1° per time step (0.5° to 2° recommended, ITTC 2014)",
                    vec![Input::new("rotation rate", format!("{rpm} rpm"))],
                ));
            }
            _ if ours && !c.time_step.locked => c.time_step = Continuum::auto_time_step(),
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Boundary, ZoneShape};
    use crate::zones::PhysicsZone;

    fn region() -> Region {
        serde_json::from_value(json!({
            "name": "Tank", "physics": "Water",
            "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
            "boundaries": [
                {"name": "Blades", "surfaces": ["Rotor/blades"], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor"}},
                {"name": "Shaft", "surfaces": ["Rotor/shaft"], "type": "wall", "motion": {"type": "rotating", "rpm": 60.0, "origin": [0, 0, 0], "axis": [0, 0, 2]}},
                {"name": "Outlet", "surfaces": ["domain/x+"], "type": "outlet", "pressure": 0.0}],
            "zones": [{"name": "Rotor", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.5, "length": 0.2},
                       "model": {"type": "rotating", "rpm": 120.0}}]
        }))
        .unwrap()
    }

    #[test]
    fn wall_motion_round_trips_and_old_boundaries_load() {
        let r = region();
        let b = r.boundaries.by_name("Blades").unwrap();
        assert_eq!(b.motion, Some(WallMotion::WithZone { zone: "Rotor".into() }));
        let j = serde_json::to_value(b).unwrap();
        assert_eq!(j["motion"]["type"], "with_zone");
        assert_eq!(serde_json::from_value::<Boundary>(j).unwrap(), *b);
        // a boundary without motion writes none
        let j = serde_json::to_value(r.boundaries.by_name("Outlet").unwrap()).unwrap();
        assert!(j.get("motion").is_none());
        // a rotating zone from before the mode existed is a frozen rotor
        let ZoneModel::Rotating(rot) = &r.zones.by_name("Rotor").unwrap().model else { panic!() };
        assert_eq!(rot.mode, RotatingMode::FrozenRotor);
    }

    #[test]
    fn spins_come_from_the_wall_or_its_zone() {
        let r = region();
        let s = spin_of(&r.boundaries.by_name("Blades").unwrap().motion.clone().unwrap(), &r).unwrap();
        assert!((s.omega - 4.0 * std::f64::consts::PI).abs() < 1e-12);
        assert_eq!(s.axis, [0.0, 0.0, 1.0]);
        // Ω × r: a point on +x turns towards +y about +z
        let u = s.velocity([1.0, 0.0, 5.0]);
        assert!((u[1] - s.omega).abs() < 1e-12 && u[0].abs() < 1e-12 && u[2].abs() < 1e-12);
        assert!((s.radius([3.0, 4.0, 7.0]) - 5.0).abs() < 1e-12);
        let shaft = spin_of(&r.boundaries.by_name("Shaft").unwrap().motion.clone().unwrap(), &r).unwrap();
        assert!((shaft.rpm() - 60.0).abs() < 1e-9);
        assert!(!shaft.same_as(&s, 1e-6));
        let flipped = Spin { axis: [0.0, 0.0, -1.0], omega: -s.omega, ..s };
        assert!(s.same_as(&flipped, 1e-9));
        assert!(issues(&r, &NodePath::new(&["regions", "Tank"])).is_empty());
    }

    #[test]
    fn problems_are_found_with_fixes() {
        let mut r = region();
        let node = NodePath::new(&["regions", "Tank"]);
        r.boundaries.0[0].motion = Some(WallMotion::WithZone { zone: "Nope".into() });
        r.boundaries.0[2].motion = Some(WallMotion::Rotating { rpm: 10.0, origin: [0.0; 3], axis: [0.0, 0.0, 1.0] });
        let v = issues(&r, &node);
        let zone = v.iter().find(|i| i.rule == "boundary.motion_zone").unwrap();
        assert!(zone.message.contains("Rotor"), "{}", zone.message);
        assert_eq!(zone.fix.as_ref().unwrap().params["motion"]["zone"], "Rotor");
        assert!(v.iter().any(|i| i.rule == "boundary.motion_kind"));
        assert!(motion_problem(&r, "Outlet", &WallMotion::WithZone { zone: "Rotor".into() }).unwrap().contains("not a no-slip wall"));
        assert!(motion_problem(&r, "Blades", &WallMotion::Rotating { rpm: 1.0, origin: [0.0; 3], axis: [0.0; 3] }).is_some());
        assert!(motion_problem(&r, "Blades", &WallMotion::WithZone { zone: "Rotor".into() }).is_none());
        // a sliding mesh is no problem for the region's own check (the case's check has it)
        let mut r = region();
        r.zones.0[0].model = ZoneModel::Rotating(Rotating { rpm: 1.0, origin: None, axis: None, mode: RotatingMode::SlidingMesh });
        assert!(issues(&r, &node).iter().all(|i| i.rule != "zone.sliding_mesh"));
    }

    /// A stirred tank: the impeller's part (its blades and the cylinder around them) and the
    /// tank's, physics `time`, the zone solved as `mode`.
    fn tank(time: &str, mode: &str) -> Setup {
        let mut s: Setup = serde_json::from_value(json!({
            "parts": [{"name": "Impeller", "file": "impeller.msh", "scale": 1.0, "surfaces": ["blades", "outer"]},
                      {"name": "Tank", "file": "tank.msh", "scale": 1.0, "surfaces": ["walls", "inner"]}],
            "materials": [{"name": "Water", "density": 998.0, "viscosity": 1e-3}],
            "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": time,
                         "turbulence": "k_omega_sst", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Tank", "physics": "Water",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Blades", "surfaces": ["Impeller/blades"], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor"}},
                            {"name": "Walls", "surfaces": ["Tank/walls", "domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-", "domain/z+"], "type": "wall"}],
                         "zones": [{"name": "Rotor", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.1, "length": 0.1},
                                    "model": {"type": "rotating", "rpm": 300.0, "mode": mode}}]}]
        }))
        .unwrap();
        s.refresh_auto();
        s
    }

    #[test]
    fn a_sliding_mesh_needs_transient_physics_and_an_interface_with_fixes() {
        use crate::setup::SetupEdit;
        let node = NodePath::new(&["regions", "Tank"]);
        let sliding = |s: &Setup| sliding_issues(s, &s.regions.0[0], &node).into_iter().filter(|i| i.rule == "zone.sliding_mesh").collect::<Vec<Issue>>();
        // steady: the fix makes the physics transient
        let s = tank("steady", "sliding_mesh");
        let v = sliding(&s);
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.contains("steady"), "{}", v[0].message);
        assert_eq!(v[0].fix.as_ref().unwrap().params["time"], "transient");
        // transient without an interface: the fix joins the two surfaces nothing takes
        let mut s = tank("transient", "sliding_mesh");
        let v = sliding(&s);
        assert_eq!(v.len(), 1, "{v:?}");
        assert!(v[0].message.contains("interface") && v[0].hint.as_deref().is_some_and(|h| h.contains("interface.add")), "{v:?}");
        let fix = v[0].fix.clone().unwrap();
        assert_eq!(fix.command, "interface.add");
        let mut params = fix.params.clone();
        params["command"] = json!(fix.command);
        s.apply(serde_json::from_value::<SetupEdit>(params).unwrap()).unwrap();
        let i = &s.regions.0[0].interfaces.0[0];
        assert_eq!((i.side_a.as_slice(), i.side_b.as_slice()), (&["Impeller/outer".to_string()][..], &["Tank/inner".to_string()][..]));
        assert!(sliding(&s).is_empty(), "{:?}", sliding(&s));
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        // without two free surfaces to join, the fix goes back to the frozen rotor
        let mut s = tank("transient", "sliding_mesh");
        s.regions.0[0].boundaries.0[1].surfaces.push("Tank/inner".into());
        let v = sliding(&s);
        let fixed: PhysicsZone = serde_json::from_value(v[0].fix.as_ref().unwrap().params["zone"].clone()).unwrap();
        let ZoneModel::Rotating(rot) = fixed.model else { panic!() };
        assert_eq!(rot.mode, RotatingMode::FrozenRotor);
        assert!(matches!(fixed.shape, ZoneShape::Cylinder { .. }));
        // a frozen rotor needs none of it
        assert!(sliding(&tank("steady", "frozen_rotor")).is_empty());
    }

    #[test]
    fn fsi_is_refused_beside_a_sliding_mesh() {
        let with_fsi = |mode: &str| {
            let mut s = tank("transient", mode);
            let c: crate::fsi::FsiCoupling = serde_json::from_value(json!({
                "name": "Blades", "surfaces": ["Impeller/blades"],
                "structure": {"model": "spring_mount", "mass": 2.0, "stiffness": [0.0, 100.0, 0.0]}
            }))
            .unwrap();
            s.fsi.add(c);
            crate::fsi::issues(&s).into_iter().filter(|i| i.rule == "fsi.sliding_mesh").count()
        };
        assert_eq!(with_fsi("sliding_mesh"), 1);
        assert_eq!(with_fsi("frozen_rotor"), 0);
    }

    #[test]
    fn the_automatic_time_step_turns_a_sliding_rotor_one_degree() {
        let mut s = tank("transient", "sliding_mesh");
        let dt = &s.physics.0[0].time_step;
        assert!(dt.is_auto() && (dt.value - 1.0 / 1800.0).abs() < 1e-15, "{dt:?}");
        assert!((degrees_per_step(300.0, dt.value) - 1.0).abs() < 1e-12);
        assert!(dt.explain("time step").contains("1°"), "{}", dt.explain("time step"));
        // a time step you set stays
        s.physics.0[0].time_step.set(1e-3);
        s.refresh_auto();
        assert_eq!(s.physics.0[0].time_step.value, 1e-3);
        // back to the frozen rotor: the solver chooses again
        let mut s = tank("transient", "sliding_mesh");
        let ZoneModel::Rotating(m) = &mut s.regions.0[0].zones.0[0].model else { panic!() };
        m.mode = RotatingMode::FrozenRotor;
        s.refresh_auto();
        assert_eq!(s.physics.0[0].time_step, Continuum::auto_time_step());
        // a frozen rotor's time step is left alone
        assert_eq!(tank("transient", "frozen_rotor").physics.0[0].time_step, Continuum::auto_time_step());
    }

    #[test]
    fn a_rotating_zone_on_a_mesh_that_moves_with_a_body_is_refused_with_a_fix_in_a_free_surface() {
        let mut s: Setup = serde_json::from_value(json!({
            "physics": [{"name": "Sea", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                         "turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.0}}],
            "regions": [region()],
            "bodies": [{"name": "Hull", "surfaces": ["Rotor/blades"], "mass": 10.0, "cg": [0.0, 0.0, 0.0], "inertia": [1.0, 1.0, 1.0],
                        "motion": {"type": "free", "dofs": [false, false, true, false, true, false]}}]
        }))
        .unwrap();
        s.regions.0[0].physics = "Sea".into();
        let found = |s: &Setup| s.issues().into_iter().filter(|i| i.rule == "zone.rotating_moving_mesh").collect::<Vec<_>>();
        let v = found(&s);
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!(v[0].node.0, "regions/Tank/zones/Rotor");
        let fix = v[0].fix.clone().unwrap();
        assert_eq!((fix.command.as_str(), &fix.params["body"]["motion"]), ("body.set", &json!({"type": "fixed"})));
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        s.apply(serde_json::from_value(p).unwrap()).unwrap();
        assert!(found(&s).is_empty());
        // one fluid: the single-phase solver's business
        s.bodies.0[0].motion = BodyMotion::Free { dofs: [true; 6] };
        assert_eq!(found(&s).len(), 1);
        s.physics.0[0].phases = serde_json::from_value(json!({"type": "single", "material": "Water"})).unwrap();
        assert!(found(&s).is_empty());
    }

    #[test]
    fn a_wall_that_slides_is_checked_like_one_that_turns() {
        let mut r = region();
        let node = NodePath::new(&["regions", "Tank"]);
        let slide = WallMotion::Slides { velocity: [1.0, 0.0, 0.0] };
        // old and new motions read back as written
        let j = serde_json::to_value(&slide).unwrap();
        assert_eq!(j, json!({"type": "slides", "velocity": [1.0, 0.0, 0.0]}));
        assert_eq!(serde_json::from_value::<WallMotion>(j).unwrap(), slide);
        assert_eq!(slide.describe(), "slides at (1, 0, 0) m/s");
        assert!(motion_problem(&r, "Blades", &slide).is_none());
        assert!(motion_problem(&r, "Blades", &WallMotion::Slides { velocity: [f64::NAN, 0.0, 0.0] }).unwrap().contains("numbers"));
        assert!(motion_problem(&r, "Outlet", &slide).unwrap().contains("not a no-slip wall"));
        assert!(spin_of(&slide, &r).is_err(), "a sliding wall does not turn");
        // no issue for a no-slip wall that slides, and one with a fix for a slip wall
        r.boundaries.0[0].motion = Some(slide.clone());
        assert!(issues(&r, &node).is_empty(), "{:?}", issues(&r, &node));
        r.boundaries.0[2].motion = Some(slide);
        assert!(issues(&r, &node).iter().any(|i| i.rule == "boundary.motion_kind"));
    }
}
