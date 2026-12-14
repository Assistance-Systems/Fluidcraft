// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mixing planes: the steady interface between a blade row that turns and one that stands still
//! ("Mixing plane interface" in STAR-CCM+, "Mixing plane model" in Fluent).
//!
//! A frozen rotor ([`crate::rotation::RotatingMode::FrozenRotor`]) solves the flow for one
//! position of the rotor against the stator; a sliding mesh turns the rotor through time and
//! costs a transient run of many revolutions. The mixing plane is the steady middle way of
//! turbomachinery CFD (Denton 1992): at the interface between two rows the flow is averaged
//! around the circumference in bands across the passage, and each row sees the other's averaged
//! profiles. The wakes and the pressure field of the blades are averaged out at the plane, so
//! the rows do not interact through time, and the result approximates the time-averaged flow of
//! the stage (ANSYS Fluent 12.0 Theory Guide, 2009, section 2.3.2). The rows may have different
//! blade counts and be meshed as sectors of different pitch.
//!
//! A mixing plane is a mesh interface ([`MeshInterface`]) of kind
//! [`InterfaceKind::MixingPlane`]; the default kind, [`InterfaceKind::Glued`], joins the two
//! sides face piece by face piece as before, and case files from before the kind existed load as
//! glued interfaces. The two sides of a mixing plane stay boundaries of the mesh:
//!
//! * the **upstream** side is an outlet whose static pressure, band by band, is the downstream
//!   side's, averaged by area;
//! * the **downstream** side is an inlet that takes, band by band, the upstream side's mass flow
//!   (so mass is conserved across the plane at every iteration), its flow direction and swirl
//!   (angular momentum r u_θ), turbulence, temperature and scalars, averaged by mass flow
//!   ([`MixingAveraging::Mass`], the default; by area with [`MixingAveraging::Area`]).
//!
//! The bands follow the plane: radial bands on a disc normal to the axis (an axial machine), axial
//! bands on a cylinder about it (a radial machine), bands along the cone in between. Their number
//! is automatic: about one band per face across the passage, at least [`MIN_BANDS`]
//! (`fluidcraft_fv::mixing`). The axis is the rotating zone's next to the plane. The upstream
//! side is found from the region's inlets and outlets unless given.
//!
//! What the setup check stops ([`issues`]): a mixing plane needs a rotating zone in its region
//! (rule `interface.mixing_plane_rotor`), steady physics (`interface.mixing_plane_steady`), and
//! glued interfaces for a sliding mesh (`interface.mixing_plane_sliding`); a density that varies
//! is refused too (`interface.mixing_plane_density`).
//!
//! Sources: J. D. Denton, "The calculation of three-dimensional viscous flow through multistage
//! turbomachines", ASME Journal of Turbomachinery 114(1), 18–26, 1992 (the mixing plane between
//! blade rows). ANSYS Fluent 12.0 Theory Guide, section 2.3.2, "The Mixing Plane Model", ANSYS
//! Inc., 2009 (upstream pressure outlet and downstream inlet, area and mass averaging, a mass-flow
//! inlet that conserves mass at every iteration, under-relaxation of the profiles). Ansys Fluent
//! User's Guide, Release 2024 R2, section 14.3, "Blade Row Interaction Modeling" (as many bands
//! as the surface mesh resolves across the passage; bands with too few faces are merged).
#![allow(clippy::result_large_err)]

use crate::issue::{Issue, NodePath};
use crate::rotation::RotatingMode;
use crate::setup::{Region, Setup, Time};
use crate::zones::ZoneModel;
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The fewest bands the automatic count gives, and below which the advisor warns: a profile
/// across the passage needs about ten points to show the hub and tip regions apart from the
/// middle (FluidCraft's choice).
pub const MIN_BANDS: u32 = 10;

/// The most bands a mixing plane takes.
pub const MAX_BANDS: u32 = 400;

/// How the two sides of a mesh interface are joined.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InterfaceKind {
    /// Face piece by face piece: every overlap of a face of one side with a face of the other
    /// becomes an internal face, so all that leaves one side enters the other where it leaves
    /// (an in-place, non-conformal interface; the default).
    #[default]
    Glued,
    /// A mixing plane between a rotating row and a stationary one: the sides stay apart, and
    /// each gets the other's flow averaged around the circumference in bands (steady runs).
    MixingPlane(MixingPlane),
}

impl InterfaceKind {
    pub fn is_glued(&self) -> bool {
        matches!(self, InterfaceKind::Glued)
    }

    /// The mixing plane's settings, if it is one.
    pub fn mixing_plane(&self) -> Option<&MixingPlane> {
        match self {
            InterfaceKind::MixingPlane(m) => Some(m),
            InterfaceKind::Glued => None,
        }
    }

    /// The name in case files and commands.
    pub fn id(&self) -> &'static str {
        match self {
            InterfaceKind::Glued => "glued",
            InterfaceKind::MixingPlane(_) => "mixing_plane",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            InterfaceKind::Glued => "Glued (faces joined; steady or transient)",
            InterfaceKind::MixingPlane(_) => "Mixing plane (averaged around the circumference; steady)",
        }
    }
}

/// The settings of a mixing plane.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MixingPlane {
    /// Bands across the passage (radial on a disc, axial on a cylinder). None: automatic, about
    /// one band per face across the passage and at least 10.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bands: Option<u32>,
    /// How each band's values are averaged around the circumference.
    #[serde(default)]
    pub averaging: MixingAveraging,
    /// The side the flow comes from (None: found from the region's inlets and outlets).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub upstream: Option<InterfaceSide>,
}

impl MixingPlane {
    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        match self.bands {
            Some(0) => Some("a mixing plane needs at least one band across the passage (leave it out for the automatic count)".into()),
            Some(n) if n > MAX_BANDS => Some(format!("{n} bands is more than the {MAX_BANDS} a mixing plane takes: leave it out for about one band per face across the passage")),
            _ => None,
        }
    }

    /// In plain words: "20 bands, mass-averaged, side A upstream".
    pub fn describe(&self) -> String {
        let bands = self.bands.map_or("automatic bands".to_string(), |n| format!("{n} band{}", if n == 1 { "" } else { "s" }));
        let up = match self.upstream {
            None => "upstream side from the inlets".to_string(),
            Some(s) => format!("{} upstream", s.label().to_lowercase()),
        };
        format!("{bands}, {}, {up}", self.averaging.short())
    }
}

/// How a mixing plane averages each band around the circumference.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MixingAveraging {
    /// Pressure by area; velocity, swirl, turbulence, temperature and scalars by mass flow, so
    /// that the band's fluxes of angular momentum, heat and scalars cross the plane unchanged
    /// (the default).
    #[default]
    Mass,
    /// Everything by area: the plain mean over the band's faces. Steadier where the flow turns
    /// back near the plane; the fluxes of what is carried are then not exactly conserved.
    Area,
}

impl MixingAveraging {
    pub const ALL: [MixingAveraging; 2] = [MixingAveraging::Mass, MixingAveraging::Area];

    /// The name in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            MixingAveraging::Mass => "mass",
            MixingAveraging::Area => "area",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            MixingAveraging::Mass => "By mass flow (pressure by area)",
            MixingAveraging::Area => "By area",
        }
    }

    fn short(self) -> &'static str {
        match self {
            MixingAveraging::Mass => "mass-averaged",
            MixingAveraging::Area => "area-averaged",
        }
    }
}

/// One side of a mesh interface.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InterfaceSide {
    SideA,
    SideB,
}

impl InterfaceSide {
    /// The name in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            InterfaceSide::SideA => "side_a",
            InterfaceSide::SideB => "side_b",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            InterfaceSide::SideA => "Side A",
            InterfaceSide::SideB => "Side B",
        }
    }
}

/// The mixing planes of region `r`, by name.
pub fn mixing_planes(r: &Region) -> Vec<(&crate::periodic::MeshInterface, &MixingPlane)> {
    r.interfaces.iter().filter_map(|i| i.kind.mixing_plane().map(|m| (i, m))).collect()
}

/// The `interface.mixing_plane` parameters that glue interface `name` of region `region` again.
fn glue_fix(region: &str, name: &str) -> serde_json::Value {
    json!({"region": region, "name": name, "mixing_plane": null})
}

/// The setup issues of region `r`'s mixing planes (`node`: the region's node): a rotating zone
/// in the region (`interface.mixing_plane_rotor`), steady physics
/// (`interface.mixing_plane_steady`), no sliding mesh beside it
/// (`interface.mixing_plane_sliding`) and a constant density (`interface.mixing_plane_density`),
/// each with a fix. The settings themselves are the interface's own check (`interface.invalid`).
pub fn issues(setup: &Setup, r: &Region, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    let planes = mixing_planes(r);
    if planes.is_empty() {
        return v;
    }
    let phys = setup.physics.by_name(&r.physics);
    let rotating: Vec<&str> = r.zones.iter().filter(|z| matches!(z.model, ZoneModel::Rotating(_))).map(|z| z.name.as_str()).collect();
    let sliding = r.zones.iter().find(|z| matches!(&z.model, ZoneModel::Rotating(m) if m.mode == RotatingMode::SlidingMesh));
    for (i, _) in planes {
        let n = node.child("interfaces").child(&i.name);
        let glue = |issue: Issue| issue.fix("Glue the interface (faces joined)", "interface.mixing_plane", glue_fix(&r.name, &i.name));
        if let Some(z) = sliding {
            let mut frozen = serde_json::to_value(z).unwrap_or_default();
            if let Some(o) = frozen.as_object_mut() {
                o.remove("provenance");
            }
            frozen["model"]["mode"] = json!(RotatingMode::FrozenRotor.id());
            v.push(
                Issue::error(
                    n.clone(),
                    format!(
                        "interface \"{}\" is a mixing plane, and zone \"{}\" a sliding mesh, which slides along glued interfaces and resolves the rotor–stator interaction a mixing plane averages out",
                        i.name, z.name
                    ),
                )
                .rule("interface.mixing_plane_sliding")
                .fix("Use the frozen rotor with the mixing plane (steady)", "zone.set", json!({"region": r.name, "zone": frozen}))
                .hint("or glue the interface (interface.mixing_plane with mixing_plane null) for the sliding mesh"),
            );
            continue;
        }
        if rotating.is_empty() {
            v.push(
                glue(Issue::error(
                    n.clone(),
                    format!("interface \"{}\" is a mixing plane, which joins a rotating row to a stationary one, and region \"{}\" has no rotating zone", i.name, r.name),
                ))
                .rule("interface.mixing_plane_rotor")
                .hint("add a rotating zone around the rotor (zone.add, a rotating frame): the mixing plane takes its axis from it"),
            );
        }
        if let Some(c) = phys.filter(|c| c.time == Time::Transient) {
            let i = Issue::error(n.clone(), format!("interface \"{}\" is a mixing plane, which is steady, and physics \"{}\" runs through time", i.name, c.name))
                .rule("interface.mixing_plane_steady");
            v.push(if c.turbulence.is_scale_resolving() {
                glue(i).hint("an LES or DES resolves the eddies in time: glue the interface and turn the rotor with a sliding mesh")
            } else {
                i.fix("Make the physics steady", "physics.set", json!({"name": c.name, "time": "steady"}))
                    .hint("or glue the interface and turn the rotor with a sliding mesh to follow the rotor–stator interaction in time")
            });
        }
        if let Some(c) = phys.filter(|c| c.density.is_variable() || !c.equation_of_state.is_constant_density()) {
            v.push(
                glue(Issue::error(
                    n.clone(),
                    format!("interface \"{}\" is a mixing plane, which passes a constant density's flow, and the density of physics \"{}\" varies", i.name, c.name),
                ))
                .rule("interface.mixing_plane_density")
                .hint("set the density constant (or Boussinesq) for the mixing plane"),
            );
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::periodic::MeshInterface;
    use crate::setup::SetupEdit;

    /// A pump stage: the impeller's part (blades and the ring around them) and the diffuser's,
    /// physics `time`, the zone "Impeller" solved as `mode`, the interface "Stage" between them.
    fn stage(time: &str, mode: &str) -> Setup {
        let mut s: Setup = serde_json::from_value(json!({
            "parts": [{"name": "Impeller", "file": "impeller.msh", "scale": 1.0, "surfaces": ["blades", "inlet", "outer"]},
                      {"name": "Diffuser", "file": "diffuser.msh", "scale": 1.0, "surfaces": ["vanes", "inner", "outlet"]}],
            "materials": [{"name": "Water", "density": 998.0, "viscosity": 1e-3}],
            "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": time,
                         "turbulence": "k_omega_sst", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Pump", "physics": "Water",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Blades", "surfaces": ["Impeller/blades"], "type": "wall", "motion": {"type": "with_zone", "zone": "Impeller"}},
                            {"name": "Inlet", "surfaces": ["Impeller/inlet"], "type": "inlet", "speed": 2.0, "direction": [0.0, 0.0, 1.0]},
                            {"name": "Outlet", "surfaces": ["Diffuser/outlet"], "type": "outlet", "pressure": 0.0},
                            {"name": "Walls", "surfaces": ["Diffuser/vanes", "domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-", "domain/z+"], "type": "wall"}],
                         "interfaces": [{"name": "Stage", "side_a": ["Impeller/outer"], "side_b": ["Diffuser/inner"]}],
                         "zones": [{"name": "Impeller", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.1, "length": 0.1},
                                    "model": {"type": "rotating", "rpm": 1450.0, "mode": mode}}]}]
        }))
        .unwrap();
        s.refresh_auto();
        s
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues().into_iter().filter(|i| i.rule.starts_with("interface.mixing_plane")).map(|i| i.rule).collect()
    }

    /// Run issue `i`'s fix on `s`.
    fn apply_fix(s: &mut Setup, i: &Issue) {
        let fix = i.fix.clone().expect("a fix");
        let mut params = fix.params.clone();
        params["command"] = json!(fix.command);
        s.apply(serde_json::from_value::<SetupEdit>(params).unwrap()).unwrap();
    }

    #[test]
    fn old_interfaces_are_glued_and_a_mixing_plane_round_trips() {
        let i: MeshInterface = serde_json::from_value(json!({"name": "Gap", "side_a": ["Rotor/outer"], "side_b": ["Stator/inner"]})).unwrap();
        assert!(i.kind.is_glued());
        // a glued interface writes no kind, so old files and new ones look alike
        let j = serde_json::to_value(&i).unwrap();
        assert!(j.get("kind").is_none(), "{j}");
        let mut m = i.clone();
        m.kind = InterfaceKind::MixingPlane(MixingPlane { bands: Some(24), averaging: MixingAveraging::Area, upstream: Some(InterfaceSide::SideB) });
        let j = serde_json::to_value(&m).unwrap();
        assert_eq!(j["kind"]["type"], "mixing_plane");
        assert_eq!(j["kind"]["bands"], 24);
        assert_eq!(j["kind"]["averaging"], "area");
        assert_eq!(j["kind"]["upstream"], "side_b");
        assert_eq!(serde_json::from_value::<MeshInterface>(j).unwrap(), m);
        // the defaults: automatic bands, mass-averaged, the upstream side from the inlets
        let d: MeshInterface = serde_json::from_value(json!({"name": "Gap", "side_a": ["a"], "side_b": ["b"], "kind": {"type": "mixing_plane"}})).unwrap();
        assert_eq!(d.kind, InterfaceKind::MixingPlane(MixingPlane::default()));
        assert_eq!(MixingPlane::default().describe(), "automatic bands, mass-averaged, upstream side from the inlets");
        assert!(d.problem().is_none());
        let mut bad = d.clone();
        bad.kind = InterfaceKind::MixingPlane(MixingPlane { bands: Some(0), ..Default::default() });
        assert!(bad.problem().unwrap().contains("at least one band"), "{:?}", bad.problem());
    }

    #[test]
    fn the_command_makes_a_mixing_plane_and_glues_it_again() {
        let mut s = stage("steady", "frozen_rotor");
        assert!(rules(&s).is_empty());
        let e: SetupEdit = serde_json::from_value(json!({"command": "interface.mixing_plane", "region": "Pump", "name": "Stage", "mixing_plane": {"bands": 16}})).unwrap();
        assert_eq!(e.id(), "interface.mixing_plane");
        let done = s.apply(e).unwrap();
        assert_eq!(done.node.0, "regions/Pump/interfaces/Stage");
        let i = &s.regions.0[0].interfaces.0[0];
        assert_eq!(i.kind.mixing_plane().and_then(|m| m.bands), Some(16));
        // a steady frozen rotor with a mixing plane is the usual set-up: nothing to say
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        // null glues it again
        s.apply(serde_json::from_value(json!({"command": "interface.mixing_plane", "region": "Pump", "name": "Stage", "mixing_plane": null})).unwrap()).unwrap();
        assert!(s.regions.0[0].interfaces.0[0].kind.is_glued());
        // an interface that is not there
        let e: SetupEdit = serde_json::from_value(json!({"command": "interface.mixing_plane", "region": "Pump", "name": "Nope", "mixing_plane": {}})).unwrap();
        assert!(s.apply(e).is_err());
    }

    #[test]
    fn a_mixing_plane_needs_a_steady_run_a_rotor_and_no_sliding_mesh_with_fixes() {
        let mixing = |s: &mut Setup| {
            s.regions.0[0].interfaces.0[0].kind = InterfaceKind::MixingPlane(MixingPlane::default());
        };
        // transient: the fix makes the physics steady
        let mut s = stage("transient", "frozen_rotor");
        mixing(&mut s);
        let i = s.issues().into_iter().find(|i| i.rule == "interface.mixing_plane_steady").expect("transient is refused");
        assert_eq!(i.node.0, "regions/Pump/interfaces/Stage");
        apply_fix(&mut s, &i);
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // a sliding mesh slides along glued interfaces: the fix goes back to the frozen rotor
        let mut s = stage("transient", "sliding_mesh");
        mixing(&mut s);
        let i = s.issues().into_iter().find(|i| i.rule == "interface.mixing_plane_sliding").expect("a sliding mesh is refused");
        assert!(i.hint.as_deref().is_some_and(|h| h.contains("glue")), "{:?}", i.hint);
        apply_fix(&mut s, &i);
        let ZoneModel::Rotating(m) = &s.regions.0[0].zones.0[0].model else { panic!() };
        assert_eq!(m.mode, RotatingMode::FrozenRotor);
        // (and then the transient physics, as above)
        assert_eq!(rules(&s), vec!["interface.mixing_plane_steady".to_string()]);
        // no rotating zone: the fix glues the interface
        let mut s = stage("steady", "frozen_rotor");
        mixing(&mut s);
        s.regions.0[0].zones.0.clear();
        s.regions.0[0].boundaries.0[0].motion = None;
        let i = s.issues().into_iter().find(|i| i.rule == "interface.mixing_plane_rotor").expect("a rotor is needed");
        apply_fix(&mut s, &i);
        assert!(s.regions.0[0].interfaces.0[0].kind.is_glued());
        assert!(rules(&s).is_empty());
        // a glued interface in a transient run is no mixing plane's business
        assert!(rules(&stage("transient", "sliding_mesh")).is_empty());
    }
}
