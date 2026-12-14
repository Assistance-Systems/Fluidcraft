// SPDX-License-Identifier: AGPL-3.0-or-later
//! Periodic pairs and mesh interfaces: surfaces of a region that are joined to each other
//! instead of carrying a boundary condition.
//!
//! A **periodic pair** makes two surfaces one: what leaves the region through one side comes
//! back in through the other ("Periodic interface" in STAR-CCM+, "Periodic boundary
//! condition" in Fluent). Side B is side A shifted (a translation: channels, pipes, tube banks,
//! periodic hills) or turned about an axis (a rotation: one blade passage of a fan, a sector of
//! a swirler). The shift or the angle is found from the mesh when it is not given. The two
//! sides must be meshed alike: every face of one side lands on a face of the other.
//!
//! A translational pair can **drive** the flow ([`FlowDrive`]): a uniform pressure gradient
//! along the period holds a bulk velocity or a mass flow, or is given ("Fully developed flow" /
//! "Specified mass flow rate or pressure gradient" of Fluent's periodic flows). Without a drive,
//! and without an inlet, nothing moves the fluid.
//!
//! A **mesh interface** joins two surfaces that touch but whose faces do not match: parts
//! meshed apart, a refined block next to a coarse one, a rotating zone meshed on its own ("Mesh
//! interface" / "Non-conformal interface" in Fluent, "Interface" in STAR-CCM+). The overlaps of
//! the two sides' faces become internal faces, so whatever leaves one side enters the other.
//!
//! Both live in their region ([`crate::setup::Region::periodic`],
//! [`crate::setup::Region::interfaces`]), name surfaces as boundaries do ("<part>/<surface>" or a
//! domain side such as "domain/x-"), and are edited with the commands `periodic.add`,
//! `periodic.set`, `interface.add`, `interface.set` and `setup.delete` (kinds `periodic` and
//! `interface`). Their surfaces take no boundary and are not walls. The finite-volume
//! pressure-based solver joins them (`fluidcraft_fv::periodic`, `fluidcraft_fv::interface`).

use crate::issue::{Issue, NodePath};
use crate::provenance::Provenance;
use crate::setup::Region;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::HashSet;

/// Two surfaces of a region joined as one, side B being side A shifted or turned.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PeriodicPair {
    pub name: String,
    /// Surfaces of side A: "<part>/<surface>" or a domain side ("domain/x-").
    pub side_a: Vec<String>,
    /// Surfaces of side B.
    pub side_b: Vec<String>,
    /// How side A is moved onto side B.
    #[serde(default)]
    pub transform: PeriodicTransform,
    /// Hold the flow through the pair (fully developed flow). None: nothing drives it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drive: Option<FlowDrive>,
    #[serde(default)]
    pub provenance: Provenance,
}

/// How side A of a periodic pair is moved onto side B.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PeriodicTransform {
    /// Side B is side A shifted ("Translational periodic").
    Translation {
        /// The shift from side A to side B, m. None: found from the mesh (from the centre of
        /// side A to the centre of side B).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        offset: Option<[f64; 3]>,
    },
    /// Side B is side A turned about an axis ("Rotational periodic").
    Rotation {
        /// Direction of the axis.
        axis: [f64; 3],
        /// A point on the axis, m.
        #[serde(default)]
        origin: [f64; 3],
        /// The angle from side A to side B, degrees, right-handed about the axis. None: found
        /// from the mesh.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        angle: Option<f64>,
    },
}

impl Default for PeriodicTransform {
    fn default() -> Self {
        PeriodicTransform::Translation { offset: None }
    }
}

/// What holds the flow through a translational periodic pair.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum FlowDrive {
    /// Hold the mean velocity through the pair, m/s, from side A to side B ("Bulk velocity").
    BulkVelocity { velocity: f64 },
    /// Hold the mass flow through the pair, kg/s, from side A to side B.
    MassFlow { mass_flow: f64 },
    /// A fixed pressure drop along the period, Pa per metre, from side A to side B.
    PressureDrop { per_metre: f64 },
}

impl FlowDrive {
    /// The name in case files and commands.
    pub fn id(&self) -> &'static str {
        match self {
            FlowDrive::BulkVelocity { .. } => "bulk_velocity",
            FlowDrive::MassFlow { .. } => "mass_flow",
            FlowDrive::PressureDrop { .. } => "pressure_drop",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            FlowDrive::BulkVelocity { .. } => "Bulk velocity",
            FlowDrive::MassFlow { .. } => "Mass flow",
            FlowDrive::PressureDrop { .. } => "Pressure drop",
        }
    }

    /// The value and its unit.
    pub fn value(&self) -> (f64, &'static str) {
        match *self {
            FlowDrive::BulkVelocity { velocity } => (velocity, "m/s"),
            FlowDrive::MassFlow { mass_flow } => (mass_flow, "kg/s"),
            FlowDrive::PressureDrop { per_metre } => (per_metre, "Pa/m"),
        }
    }

    pub fn problem(&self) -> Option<String> {
        let (v, _) = self.value();
        if !v.is_finite() {
            return Some(format!("the {} must be a number", self.label().to_lowercase()));
        }
        if v == 0.0 && !matches!(self, FlowDrive::PressureDrop { .. }) {
            return Some(format!("a {} of zero holds the fluid at rest: give the flow to hold, or remove the drive", self.label().to_lowercase()));
        }
        None
    }
}

impl PeriodicPair {
    /// A translational pair with its shift found from the mesh, driven by nothing.
    pub fn translation(name: &str, side_a: &[&str], side_b: &[&str]) -> PeriodicPair {
        PeriodicPair {
            name: name.into(),
            side_a: side_a.iter().map(|s| s.to_string()).collect(),
            side_b: side_b.iter().map(|s| s.to_string()).collect(),
            transform: PeriodicTransform::default(),
            drive: None,
            provenance: Provenance::User,
        }
    }

    pub fn is_rotational(&self) -> bool {
        matches!(self.transform, PeriodicTransform::Rotation { .. })
    }

    /// What is wrong with the pair's own settings, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.side_a.is_empty() || self.side_b.is_empty() {
            return Some("both sides need surfaces: pick the surfaces of side A and of side B".into());
        }
        if let Some(s) = self.side_a.iter().find(|s| self.side_b.contains(s)) {
            return Some(format!("surface \"{s}\" is on both sides: each side needs surfaces of its own"));
        }
        match &self.transform {
            PeriodicTransform::Translation { offset: Some(o) } if !(o.iter().all(|x| x.is_finite()) && o.iter().any(|x| *x != 0.0)) => {
                return Some("the shift from side A to side B must not be zero (leave it out to find it from the mesh)".into());
            }
            PeriodicTransform::Rotation { axis, origin, angle } => {
                if crate::setup::unit(*axis).is_none() {
                    return Some("the rotation axis must not be zero".into());
                }
                if !origin.iter().all(|x| x.is_finite()) {
                    return Some("the axis origin must be a point".into());
                }
                if angle.is_some_and(|a| !(a.is_finite() && a != 0.0 && a.abs() <= 180.0)) {
                    return Some("the angle from side A to side B must be between −180° and 180°, and not zero (leave it out to find it from the mesh)".into());
                }
            }
            _ => {}
        }
        if let Some(d) = &self.drive {
            if self.is_rotational() {
                return Some("a rotational pair has no direction along the period to drive the flow in: drive a translational pair, or remove the drive".into());
            }
            if let Some(p) = d.problem() {
                return Some(p);
            }
        }
        None
    }
}

/// Two surfaces of a region that touch but whose faces do not match, joined face piece by
/// face piece.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MeshInterface {
    pub name: String,
    /// Surfaces of side A: "<part>/<surface>".
    pub side_a: Vec<String>,
    /// Surfaces of side B.
    pub side_b: Vec<String>,
    /// How the two sides are joined: glued face piece by face piece (the default), or a mixing
    /// plane that passes circumferential averages ([`crate::mixing`]).
    #[serde(default, skip_serializing_if = "crate::mixing::InterfaceKind::is_glued")]
    pub kind: crate::mixing::InterfaceKind,
    #[serde(default)]
    pub provenance: Provenance,
}

impl MeshInterface {
    pub fn new(name: &str, side_a: &[&str], side_b: &[&str]) -> MeshInterface {
        MeshInterface {
            name: name.into(),
            side_a: side_a.iter().map(|s| s.to_string()).collect(),
            side_b: side_b.iter().map(|s| s.to_string()).collect(),
            kind: Default::default(),
            provenance: Provenance::User,
        }
    }

    /// Whether the two sides are glued into internal faces (not a mixing plane).
    pub fn is_glued(&self) -> bool {
        self.kind.is_glued()
    }

    pub fn problem(&self) -> Option<String> {
        if self.side_a.is_empty() || self.side_b.is_empty() {
            return Some("both sides need surfaces: pick the surfaces of side A and of side B".into());
        }
        if let Some(s) = self.side_a.iter().find(|s| self.side_b.contains(s)) {
            return Some(format!("surface \"{s}\" is on both sides: each side needs surfaces of its own"));
        }
        self.kind.mixing_plane().and_then(crate::mixing::MixingPlane::problem)
    }
}

crate::objects::named!(PeriodicPair, MeshInterface);

impl crate::setup::Provenanced for PeriodicPair {
    fn provenance(&self) -> &Provenance {
        &self.provenance
    }
    fn provenance_mut(&mut self) -> &mut Provenance {
        &mut self.provenance
    }
}

impl crate::setup::Provenanced for MeshInterface {
    fn provenance(&self) -> &Provenance {
        &self.provenance
    }
    fn provenance_mut(&mut self) -> &mut Provenance {
        &mut self.provenance
    }
}

/// The case check of region `r`'s periodic pairs and interfaces (`node`: the region's node):
/// their settings, that their surfaces exist (`surfaces`: all surfaces of the case) and that
/// no surface is used twice (`used`: the surfaces the boundaries take; the pairs' and
/// interfaces' are added, so they are not taken for walls).
pub(crate) fn issues(r: &Region, node: &NodePath, surfaces: &[String], used: &mut HashSet<String>, v: &mut Vec<Issue>) {
    let delete = |kind: &str, name: &str| json!({"kind": kind, "name": name, "region": r.name});
    let mut check = |kind: &str, what: &str, name: &str, sides: [&Vec<String>; 2], problem: Option<String>, v: &mut Vec<Issue>| {
        let n = node.child(if kind == "periodic" { "periodic" } else { "interfaces" }).child(name);
        if let Some(p) = problem {
            v.push(Issue::error(n.clone(), format!("{what} \"{name}\": {p}")).rule(format!("{kind}.invalid")));
        }
        for s in sides.into_iter().flatten() {
            if !surfaces.contains(s) {
                v.push(Issue::error(n.clone(), format!("{what} \"{name}\" names surface \"{s}\", which no part has")).rule(format!("{kind}.surface_missing")).fix(
                    format!("Delete the {what}"),
                    "setup.delete",
                    delete(kind, name),
                ));
            }
            if !used.insert(s.clone()) {
                v.push(
                    Issue::error(n.clone(), format!("surface \"{s}\" is used twice (in {what} \"{name}\" and in a boundary, pair or interface); each surface can be in only one"))
                        .rule(format!("{kind}.surface_twice")),
                );
            }
        }
    };
    for p in r.periodic.iter() {
        check("periodic", "periodic pair", &p.name, [&p.side_a, &p.side_b], p.problem(), v);
    }
    for i in r.interfaces.iter() {
        check("interface", "interface", &i.name, [&i.side_a, &i.side_b], i.problem(), v);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_and_interfaces_round_trip_through_json() {
        let mut p = PeriodicPair::translation("Channel", &["domain/x-"], &["domain/x+"]);
        p.drive = Some(FlowDrive::BulkVelocity { velocity: 1.5 });
        let j = serde_json::to_value(&p).unwrap();
        assert_eq!(j["transform"]["type"], "translation");
        assert_eq!(j["drive"]["type"], "bulk_velocity");
        assert_eq!(serde_json::from_value::<PeriodicPair>(j).unwrap(), p);
        // the transform defaults to a translation found from the mesh
        let q: PeriodicPair = serde_json::from_value(json!({"name": "Sector", "side_a": ["Fan/left"], "side_b": ["Fan/right"]})).unwrap();
        assert_eq!(q.transform, PeriodicTransform::Translation { offset: None });
        assert!(q.problem().is_none());
        let r: PeriodicPair = serde_json::from_value(json!({
            "name": "Sector", "side_a": ["Fan/left"], "side_b": ["Fan/right"],
            "transform": {"type": "rotation", "axis": [0, 0, 1]}
        }))
        .unwrap();
        assert!(r.is_rotational() && r.problem().is_none());
        let i: MeshInterface = serde_json::from_value(json!({"name": "Gap", "side_a": ["Rotor/outer"], "side_b": ["Stator/inner"]})).unwrap();
        assert_eq!(i, MeshInterface::new("Gap", &["Rotor/outer"], &["Stator/inner"]));
    }

    #[test]
    fn problems_are_found() {
        let mut p = PeriodicPair::translation("P", &["a"], &[]);
        assert!(p.problem().unwrap().contains("both sides"));
        p.side_b = vec!["a".into()];
        assert!(p.problem().unwrap().contains("on both sides"));
        p.side_b = vec!["b".into()];
        p.transform = PeriodicTransform::Rotation { axis: [0.0; 3], origin: [0.0; 3], angle: None };
        assert!(p.problem().unwrap().contains("axis"));
        p.transform = PeriodicTransform::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: Some(400.0) };
        assert!(p.problem().unwrap().contains("180"));
        p.transform = PeriodicTransform::Rotation { axis: [0.0, 0.0, 1.0], origin: [0.0; 3], angle: Some(30.0) };
        p.drive = Some(FlowDrive::MassFlow { mass_flow: 1.0 });
        assert!(p.problem().unwrap().contains("rotational"));
        p.transform = PeriodicTransform::Translation { offset: Some([0.0; 3]) };
        assert!(p.problem().unwrap().contains("zero"));
        p.transform = PeriodicTransform::default();
        p.drive = Some(FlowDrive::BulkVelocity { velocity: 0.0 });
        assert!(p.problem().unwrap().contains("at rest"));
        p.drive = Some(FlowDrive::PressureDrop { per_metre: 12.0 });
        assert!(p.problem().is_none());
    }

    #[test]
    fn commands_add_check_rename_and_delete_pairs_and_interfaces() {
        use crate::setup::{material, templates::wind_tunnel, SetupEdit};
        let air = material("Air").unwrap();
        let mut s = wind_tunnel("box.stl".into(), 1.0, 10.0, air.clone());
        let old = s.clone();
        let sides = |s: &mut crate::setup::Setup, surfaces: &[&str]| {
            let surfaces = Some(surfaces.iter().map(|x| x.to_string()).collect());
            s.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Tunnel sides".into(), kind: None, surfaces, damping: None }).unwrap();
        };
        // the tunnel's y sides become one periodic pair
        sides(&mut s, &["domain/z-", "domain/z+"]);
        let done = s.apply(SetupEdit::AddPeriodic { region: "Tunnel".into(), pair: PeriodicPair::translation("Span", &["domain/y-"], &["domain/y+"]) }).unwrap();
        assert_eq!(done.node.0, "regions/Tunnel/periodic/Span");
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        // a surface in a boundary and in a pair
        let mut p = PeriodicPair::translation("Span", &["domain/y-"], &["domain/z+"]);
        s.apply(SetupEdit::SetPeriodic { region: "Tunnel".into(), pair: p.clone() }).unwrap();
        assert!(s.issues().iter().any(|i| i.rule == "periodic.surface_twice"), "{:?}", s.issues());
        // settings the pair cannot have
        p.side_b = vec!["domain/y+".into()];
        p.transform = PeriodicTransform::Rotation { axis: [0.0; 3], origin: [0.0; 3], angle: None };
        s.apply(SetupEdit::SetPeriodic { region: "Tunnel".into(), pair: p.clone() }).unwrap();
        let i = s.issues().into_iter().find(|i| i.rule == "periodic.invalid").expect("a zero axis is caught");
        assert_eq!(i.node.0, "regions/Tunnel/periodic/Span");
        // a surface no part has: the fix deletes the pair
        p.transform = PeriodicTransform::default();
        p.side_b = vec!["Wing/tip".into()];
        s.apply(SetupEdit::SetPeriodic { region: "Tunnel".into(), pair: p }).unwrap();
        let fix = s.issues().into_iter().find(|i| i.rule == "periodic.surface_missing").and_then(|i| i.fix).expect("a fix");
        let mut params = fix.params.clone();
        params["command"] = json!(fix.command);
        s.apply(serde_json::from_value(params).unwrap()).unwrap();
        assert!(s.regions.0[0].periodic.is_empty());
        // the part's surface, joined to a domain side by an interface, is no wall by default
        s.apply(SetupEdit::Delete { kind: crate::setup::SetupKind::Boundary, name: "Part surface".into(), region: Some("Tunnel".into()) }).unwrap();
        sides(&mut s, &["domain/y-", "domain/y+", "domain/z-"]);
        assert!(s.issues().iter().any(|i| i.rule == "boundary.default_wall"));
        s.apply(SetupEdit::AddInterface { region: "Tunnel".into(), interface: MeshInterface::new("Gap", &["Part/surface"], &["domain/z+"]) }).unwrap();
        assert!(s.issues().iter().all(|i| i.rule != "boundary.default_wall" && !i.is_error()), "{:?}", s.issues());
        // the template's new inputs keep what you joined
        let fresh = wind_tunnel("box.stl".into(), 1.0, 20.0, air);
        s.rebuild_from(&old, &fresh);
        assert_eq!(s.regions.0[0].interfaces.0[0].name, "Gap");
        s.apply(SetupEdit::Delete { kind: crate::setup::SetupKind::Interface, name: "Gap".into(), region: Some("Tunnel".into()) }).unwrap();
        assert!(s.regions.0[0].interfaces.is_empty());
    }
}
