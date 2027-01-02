// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mooring lines and other couplings that hold a moving body in place ("Catenary coupling" and
//! "Linear spring coupling" of a DFBI body in STAR-CCM+, external forces on a six-DOF body in
//! Fluent): each line runs from an anchor fixed in the world to a fairlead on the body, and
//! pulls the body with its tension every coupling iteration of a run.
//!
//! A line is one of:
//! * **catenary**: a heavy, elastic line (chain, wire, rope) hanging from the fairlead down to
//!   an anchor on the seabed, part of it resting there; quasi-static (the tension follows the
//!   fairlead's position at once). Needs its weight in water (or its diameter and density) and
//!   its axial stiffness EA. The seabed is level at the anchor's height.
//! * **spring**: a linear spring and damper between the fairlead and the anchor point (a fender,
//!   a model-test spring, a soft hawser); with "tension only" it is a rope that goes slack.
//! * **taut**: a straight, weightless elastic line (a taut-leg polyester line, a tether), slack
//!   below its unstretched length.
//! * **dynamic** (lumped mass): the line cut into segments with point masses at the nodes, each
//!   segment an axial spring and damper that carries tension only, with drag and added mass on
//!   the water's motion (Morison), the seabed under the line and optional clump weights and
//!   buoys; it has its own motion, so it holds inertia, drag and snap loads the quasi-static
//!   catenary leaves out. Starts from the equilibrium of the catenary of the same line. Its
//!   settings are in [`DynamicSettings`].
//!
//! The anchor is in world coordinates, the fairlead in the body's geometry coordinates (the
//! frame of its centre of gravity). The lines live in their body ([`crate::setup::Body`]'s
//! `mooring`) and are edited with `body.mooring_add`, `body.mooring_set` and
//! `body.mooring_remove`; [`issues`] checks them, each issue with a fix where a command can put
//! it right. The equations and the run are in `fluidcraft-motion` (`mooring`).

use crate::issue::{Issue, NodePath};
use crate::objects::{Named, ObjectList};
use crate::setup::{Body, Initial, Phases, Setup, STANDARD_GRAVITY};
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Sea water, kg/m³, when the case has no water of its own.
pub const SEA_WATER_DENSITY: f64 = 1025.0;
/// Weight in water of a new catenary line, N/m: the chain of the OC4 DeepCwind semi-submersible,
/// 108.63 kg/m in water (Robertson et al. 2014, *Definition of the Semisubmersible Floating
/// System for Phase II of OC4*, NREL/TP-5000-60601, table 5-1), times standard gravity.
pub const CHAIN_WEIGHT: f64 = 1065.3;
/// Axial stiffness EA of a new catenary line, N: the same chain's 753.6 MN.
pub const CHAIN_EA: f64 = 7.536e8;

/// Standard gravity, m/s².
const G0: f64 = 9.80665;

/// What kind of line or coupling.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum LineType {
    /// A heavy elastic line hanging as a catenary to an anchor on the seabed (quasi-static).
    #[default]
    Catenary,
    /// A linear spring and damper between the fairlead and a fixed point.
    Spring,
    /// A straight, weightless elastic line, slack below its unstretched length.
    Taut,
    /// A lumped-mass line with its own motion: inertia, drag, seabed contact, clump weights.
    Dynamic,
}

impl LineType {
    pub const ALL: [LineType; 4] = [LineType::Catenary, LineType::Spring, LineType::Taut, LineType::Dynamic];

    /// The word in the interface.
    pub fn label(self) -> &'static str {
        match self {
            LineType::Catenary => "Catenary line",
            LineType::Spring => "Spring",
            LineType::Taut => "Taut line",
            LineType::Dynamic => "Dynamic line (lumped mass)",
        }
    }

    /// The key in case files and commands.
    pub fn key(self) -> &'static str {
        match self {
            LineType::Catenary => "catenary",
            LineType::Spring => "spring",
            LineType::Taut => "taut",
            LineType::Dynamic => "dynamic",
        }
    }
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_false(b: &bool) -> bool {
    !*b
}

fn is_true(b: &bool) -> bool {
    *b
}

fn yes() -> bool {
    true
}

/// A clump weight or a buoy on a dynamic line: a point mass with a displaced volume at a
/// distance along the line. The node nearest to it carries it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Clump {
    pub name: String,
    /// Distance along the line from the anchor (unstretched), m.
    pub distance: f64,
    /// Mass in air, kg.
    pub mass: f64,
    /// Displaced volume, m³: 0 for a dense clump weight (its buoyancy is then left out), large
    /// for a buoy. The net weight in water is (mass − ρ volume) g, negative for a buoy.
    #[serde(default)]
    pub volume: f64,
}

crate::objects::named!(Clump);

/// The settings of a dynamic (lumped-mass) line; `None` values are chosen by the rules of
/// [`MooringLine::resolve_dynamic`], which say where each comes from. SI units.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DynamicSettings {
    /// Segments the line is cut into. None: one per 40 m, at least 20 and at most 100 (the OC4
    /// DeepCwind chains take 20, chosen from a convergence study: Wendt et al. 2016).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub segments: Option<usize>,
    /// Mass per metre in air, kg/m. None: from `diameter` and `density` as a solid rod, else
    /// from the weight in water assuming steel (7850 kg/m³).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_per_length: Option<f64>,
    /// Drag coefficients on the velocity relative to the water, normal and along the line, on
    /// the line's `diameter`. None: studless chain on its nominal diameter, DNV-OS-E301: 2.4 and
    /// 1.15.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drag_normal: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub drag_tangential: Option<f64>,
    /// Added-mass coefficients, normal and along the line. None: 1.0 (a circular cylinder across
    /// the flow) and 0 (a slender body along it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub added_mass_normal: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub added_mass_tangential: Option<f64>,
    /// Internal damping of the segments as a share of their critical damping. None: 0.05 (5 %,
    /// as in Wendt et al. 2016).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping_ratio: Option<f64>,
    /// Internal damping BA, N·s (force = BA × strain rate); instead of `damping_ratio`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub internal_damping: Option<f64>,
    /// Seabed stiffness, N/m per m² of the line's projected area and per m of depth. None: 3e6.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seabed_stiffness: Option<f64>,
    /// Seabed damping as a share of the critical damping of a node on it. None: 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seabed_damping: Option<f64>,
    /// Speed below which seabed friction grows linearly with it, m/s. None: 0.01.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slip_speed: Option<f64>,
    /// A uniform current the line sits in, m/s (world axes), added to the waves' motion.
    #[serde(default, skip_serializing_if = "is_zero_vec")]
    pub current: [f64; 3],
    /// Settle the start onto the line's own equilibrium before the flow starts, so a run starts
    /// without a snap.
    #[serde(default = "yes", skip_serializing_if = "is_true")]
    pub settle: bool,
    /// Clump weights and buoys.
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub clumps: ObjectList<Clump>,
}

fn is_zero_vec(v: &[f64; 3]) -> bool {
    v.iter().all(|c| *c == 0.0)
}

impl Default for DynamicSettings {
    fn default() -> DynamicSettings {
        DynamicSettings {
            segments: None,
            mass_per_length: None,
            drag_normal: None,
            drag_tangential: None,
            added_mass_normal: None,
            added_mass_tangential: None,
            damping_ratio: None,
            internal_damping: None,
            seabed_stiffness: None,
            seabed_damping: None,
            slip_speed: None,
            current: [0.0; 3],
            settle: true,
            clumps: ObjectList::default(),
        }
    }
}

impl DynamicSettings {
    pub fn is_default(&self) -> bool {
        *self == DynamicSettings::default()
    }
}

/// Density of steel assumed where a line's mass is not given, kg/m³.
pub const STEEL_DENSITY: f64 = 7850.0;
/// Drag coefficients of studless chain on its nominal diameter, DNV-OS-E301 (normal 2.4,
/// along the chain 1.15).
pub const CHAIN_DRAG: [f64; 2] = [2.4, 1.15];
/// Nominal diameter of the OC4 DeepCwind chain, m (Robertson et al. 2014, table 5-1).
pub const CHAIN_DIAMETER: f64 = 0.0766;

/// A dynamic line's numbers as the run uses them, each with where it came from.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct DynamicResolved {
    pub segments: usize,
    pub mass_per_length: f64,
    pub weight: f64,
    pub diameter: f64,
    pub drag_normal: f64,
    pub drag_tangential: f64,
    pub added_mass_normal: f64,
    pub added_mass_tangential: f64,
    /// BA, N·s.
    pub internal_damping: f64,
    pub damping_ratio: f64,
    pub seabed_stiffness: f64,
    pub seabed_damping: f64,
    pub slip_speed: f64,
    /// (name, where it came from) for the values chosen automatically.
    pub sources: Vec<(String, String)>,
}

impl DynamicResolved {
    /// The length of a segment, m.
    pub fn segment_length(&self, length: f64) -> f64 {
        length / self.segments as f64
    }

    /// The largest explicit substep of the line's time stepping, s: 1.2 / (ω_max (1 + 2 ζ)) with
    /// the highest axial frequency ω_max = 2 c / l of a chain of masses and springs, c = √(EA/μ).
    pub fn stable_step(&self, length: f64, ea: f64) -> f64 {
        let l0 = self.segment_length(length);
        let c = (ea / self.mass_per_length.max(1e-12)).sqrt();
        0.6 * l0 / c.max(1e-12) / (1.0 + 2.0 * self.damping_ratio.min(5.0))
    }
}

/// One mooring line or spring coupling of a body. SI units.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MooringLine {
    pub name: String,
    /// catenary, spring or taut.
    #[serde(rename = "type", default)]
    pub kind: LineType,
    /// Where the line is fixed, in world coordinates, m. A catenary's anchor lies on the seabed.
    pub anchor: [f64; 3],
    /// Where the line holds the body, in the body's geometry coordinates (those of its centre
    /// of gravity), m.
    pub fairlead: [f64; 3],
    /// Unstretched length (catenary and taut lines) or rest length (spring), m.
    pub length: f64,
    /// Weight per metre in water (its weight less its buoyancy), N/m; or give `diameter` and
    /// `density`. Catenary lines.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weight: Option<f64>,
    /// Diameter of the line's volume (for its buoyancy), m; with `density`, instead of `weight`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diameter: Option<f64>,
    /// Density of the line's material, kg/m³ (steel 7850); with `diameter`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density: Option<f64>,
    /// Axial stiffness EA (Young's modulus times the cross-section), N. Catenary and taut lines.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub ea: f64,
    /// Spring stiffness, N/m. Springs.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub stiffness: f64,
    /// Damping along the line, N·s/m: a spring's damper, or a taut line's as it stretches.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub damping: f64,
    /// Minimum breaking load, N: the run reports the largest tension as a share of it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mbl: Option<f64>,
    /// A spring that only pulls, like a rope: slack (no force) when shorter than its rest length.
    #[serde(default, skip_serializing_if = "is_false")]
    pub tension_only: bool,
    /// Friction coefficient of the part of a catenary resting on the seabed (0: none).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub seabed_friction: f64,
    /// The settings of a dynamic line (segments, drag, added mass, seabed, clump weights).
    #[serde(default, skip_serializing_if = "DynamicSettings::is_default")]
    pub dynamic: DynamicSettings,
}

crate::objects::named!(MooringLine);

impl MooringLine {
    /// A catenary line with these ends, length, weight in water and EA.
    pub fn catenary(name: &str, anchor: [f64; 3], fairlead: [f64; 3], length: f64, weight: f64, ea: f64) -> MooringLine {
        MooringLine {
            name: name.into(),
            kind: LineType::Catenary,
            anchor,
            fairlead,
            length,
            weight: Some(weight),
            diameter: None,
            density: None,
            ea,
            stiffness: 0.0,
            damping: 0.0,
            mbl: None,
            tension_only: false,
            seabed_friction: 0.0,
            dynamic: DynamicSettings::default(),
        }
    }

    /// A dynamic (lumped-mass) line with these ends, length, weight in water, EA and (nominal)
    /// diameter; the rest is chosen by [`MooringLine::resolve_dynamic`].
    pub fn dynamic(name: &str, anchor: [f64; 3], fairlead: [f64; 3], length: f64, weight: f64, ea: f64, diameter: f64) -> MooringLine {
        MooringLine { kind: LineType::Dynamic, diameter: Some(diameter), ..MooringLine::catenary(name, anchor, fairlead, length, weight, ea) }
    }

    /// The dynamic line's numbers with the rules for the ones not given. Err says what is missing.
    pub fn resolve_dynamic(&self, sea: &Sea) -> Result<DynamicResolved, String> {
        let d = &self.dynamic;
        let what = format!("mooring line \"{}\"", self.name);
        let g = sea.g();
        let mut sources = vec![];
        let weight = self.weight_in_water(sea.density, g).ok_or_else(|| format!("{what}: give its weight in water per metre (N/m), or its diameter and density"))?;
        let segments = d.segments.unwrap_or_else(|| {
            sources.push((
                "segments".into(),
                format!("one per 40 m of the {:.0} m line, at least 20 and at most 100 (20 for the OC4 DeepCwind chains: Wendt et al. 2016)", self.length),
            ));
            ((self.length / 40.0).ceil() as usize).clamp(20, 100)
        });
        let mass_per_length = match (d.mass_per_length, self.diameter.zip(self.density)) {
            (Some(m), _) => m,
            (None, Some((dia, rho))) => {
                sources.push(("mass per length".into(), format!("a solid rod of {dia} m and {rho} kg/m³")));
                rho * std::f64::consts::PI * dia * dia / 4.0
            }
            (None, None) => {
                sources
                    .push(("mass per length".into(), format!("the weight in water, {weight:.0} N/m, for a steel line ({STEEL_DENSITY} kg/m³): w/g × ρ_steel/(ρ_steel − ρ_water)")));
                (weight / g).abs() * STEEL_DENSITY / (STEEL_DENSITY - sea.density)
            }
        };
        let diameter = match self.diameter {
            Some(x) => x,
            None => {
                sources.push(("diameter".into(), "a solid steel rod of the line's mass".into()));
                (4.0 * mass_per_length / (std::f64::consts::PI * STEEL_DENSITY)).sqrt()
            }
        };
        let mut pick = |v: Option<f64>, default: f64, name: &str, from: &str| match v {
            Some(x) => x,
            None => {
                sources.push((name.to_string(), from.to_string()));
                default
            }
        };
        let drag_normal = pick(d.drag_normal, CHAIN_DRAG[0], "normal drag coefficient", "studless chain on its nominal diameter (DNV-OS-E301)");
        let drag_tangential = pick(d.drag_tangential, CHAIN_DRAG[1], "tangential drag coefficient", "studless chain on its nominal diameter (DNV-OS-E301)");
        let added_mass_normal = pick(d.added_mass_normal, 1.0, "normal added-mass coefficient", "a circular cylinder across the flow (Faltinsen 1990, ch. 3)");
        let added_mass_tangential = pick(d.added_mass_tangential, 0.0, "tangential added-mass coefficient", "a slender body along the flow (Faltinsen 1990, ch. 3)");
        let damping_ratio = pick(d.damping_ratio, 0.05, "internal damping", "5 % of critical (Wendt et al. 2016)");
        let seabed_stiffness = pick(d.seabed_stiffness, 3.0e6, "seabed stiffness", "3e6 N/m per m² and per m of depth: a chain sinks a few millimetres");
        let seabed_damping = pick(d.seabed_damping, 1.0, "seabed damping", "critical damping of a node on the seabed");
        let slip_speed = pick(d.slip_speed, 0.01, "friction slip speed", "friction is linear in the speed below 1 cm/s");
        // BA: given, or from the ratio of the segment's critical damping
        let area = std::f64::consts::PI * diameter * diameter / 4.0;
        let mu_axial = mass_per_length + sea.density * area * added_mass_tangential;
        let l0 = self.length / segments as f64;
        let internal_damping = d.internal_damping.unwrap_or(damping_ratio * l0 * (2.0 * self.ea * mu_axial).sqrt());
        Ok(DynamicResolved {
            segments,
            mass_per_length,
            weight,
            diameter,
            drag_normal,
            drag_tangential,
            added_mass_normal,
            added_mass_tangential,
            internal_damping,
            damping_ratio,
            seabed_stiffness,
            seabed_damping,
            slip_speed,
            sources,
        })
    }

    /// A linear spring of stiffness `k` (N/m) and rest length `rest` (m).
    pub fn spring(name: &str, anchor: [f64; 3], fairlead: [f64; 3], rest: f64, k: f64) -> MooringLine {
        MooringLine { kind: LineType::Spring, length: rest, weight: None, ea: 0.0, stiffness: k, ..MooringLine::catenary(name, anchor, fairlead, rest, 0.0, 0.0) }
    }

    /// A taut elastic line of unstretched length `length` and axial stiffness `ea`.
    pub fn taut(name: &str, anchor: [f64; 3], fairlead: [f64; 3], length: f64, ea: f64) -> MooringLine {
        MooringLine { kind: LineType::Taut, weight: None, ..MooringLine::catenary(name, anchor, fairlead, length, 0.0, ea) }
    }

    /// Weight per metre in water, N/m: `weight`, or (ρ_line − ρ_water) g π d²/4 from the
    /// diameter and density. None when neither is given.
    pub fn weight_in_water(&self, water_density: f64, g: f64) -> Option<f64> {
        self.weight.or_else(|| {
            let (d, rho) = (self.diameter?, self.density?);
            Some((rho - water_density) * g * std::f64::consts::PI * d * d / 4.0)
        })
    }

    /// The numbers that make no sense whatever the case (NaN, infinite): a command that gives
    /// one is refused.
    pub fn problem(&self) -> Option<String> {
        let d = &self.dynamic;
        let mut all = vec![self.length, self.ea, self.stiffness, self.damping, self.seabed_friction];
        all.extend(d.current);
        all.extend(
            [
                d.mass_per_length,
                d.drag_normal,
                d.drag_tangential,
                d.added_mass_normal,
                d.added_mass_tangential,
                d.damping_ratio,
                d.internal_damping,
                d.seabed_stiffness,
                d.seabed_damping,
                d.slip_speed,
            ]
            .into_iter()
            .flatten(),
        );
        all.extend(d.clumps.iter().flat_map(|c| [c.distance, c.mass, c.volume]));
        all.extend(self.anchor);
        all.extend(self.fairlead);
        all.extend([self.weight, self.diameter, self.density, self.mbl].into_iter().flatten());
        if all.iter().any(|x| !x.is_finite()) {
            return Some(format!("mooring line \"{}\": every number must be finite", self.name));
        }
        if self.name.trim().is_empty() || self.name.contains('/') {
            return Some("a mooring line needs a name without \"/\"".into());
        }
        None
    }
}

/// The calm water, its density and gravity the lines of a setup work in: from the first
/// free-surface physics (its liquid's density and its calm water level), else sea water at
/// z = 0; gravity from the physics with gravity, else none.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sea {
    /// Water density, kg/m³.
    pub density: f64,
    /// Gravity vector, m/s² (None: the physics has no gravity).
    pub gravity: Option<[f64; 3]>,
    /// Height of the calm water along "up" (against gravity), m; None without a free surface.
    pub level: Option<f64>,
}

impl Sea {
    pub fn of(s: &Setup) -> Sea {
        let fs = s.physics.iter().find(|c| c.free_surface());
        let phys = fs.or_else(|| s.physics.iter().find(|c| c.gravity.is_some())).or(s.physics.get(0));
        let density = fs
            .and_then(|c| match &c.phases {
                Phases::FreeSurface { liquid, .. } => s.material(liquid).map(|m| m.density),
                Phases::Single { .. } => None,
            })
            .unwrap_or(SEA_WATER_DENSITY);
        let level = fs.map(|c| match c.initial {
            Initial::CalmWater { level } => level,
            _ => 0.0,
        });
        Sea { density, gravity: phys.and_then(|c| c.gravity), level }
    }

    /// The size of gravity, m/s² (standard gravity without one).
    pub fn g(&self) -> f64 {
        self.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()).filter(|g| *g > 0.0).unwrap_or(G0)
    }

    /// The unit vector up (against gravity); +z without gravity.
    pub fn up(&self) -> [f64; 3] {
        match self.gravity {
            Some(g) if norm(g) > 0.0 => g.map(|c| -c / norm(g)),
            _ => [0.0, 0.0, 1.0],
        }
    }

    /// Height of a point along "up", m.
    pub fn height(&self, p: [f64; 3]) -> f64 {
        dot(p, self.up())
    }
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn find_body<'a>(s: &'a mut Setup, body: &str) -> Result<&'a mut Body, String> {
    let i = s.bodies.find(body).ok_or_else(|| format!("no body named \"{body}\""))?;
    Ok(s.bodies.get_mut(i).expect("found"))
}

/// `body.mooring_add`: add a line to a body (renamed if its name is taken).
pub fn add(s: &mut Setup, body: &str, line: MooringLine) -> Result<NodePath, String> {
    if let Some(p) = line.problem() {
        return Err(p);
    }
    let b = find_body(s, body)?;
    let i = b.mooring.add(line);
    b.provenance.touch();
    Ok(NodePath::new(&["bodies", body, "mooring", b.mooring.get(i).expect("added").name()]))
}

/// `body.mooring_set`: replace a body's line of the same name.
pub fn set(s: &mut Setup, body: &str, line: MooringLine) -> Result<NodePath, String> {
    if let Some(p) = line.problem() {
        return Err(p);
    }
    let b = find_body(s, body)?;
    let i = b.mooring.find(&line.name).ok_or_else(|| format!("body \"{body}\" has no mooring line named \"{}\"", line.name))?;
    let name = line.name.clone();
    *b.mooring.get_mut(i).expect("found") = line;
    b.provenance.touch();
    Ok(NodePath::new(&["bodies", body, "mooring", &name]))
}

/// `body.mooring_remove`: remove a body's line.
pub fn remove(s: &mut Setup, body: &str, name: &str) -> Result<NodePath, String> {
    let b = find_body(s, body)?;
    let i = b.mooring.find(name).ok_or_else(|| format!("body \"{body}\" has no mooring line named \"{name}\""))?;
    b.mooring.remove(i);
    b.provenance.touch();
    Ok(NodePath::new(&["bodies", body]))
}

/// A new line for the "New mooring line" menu: from below the body's centre of gravity, four
/// water depths out along x to the seabed, as a catenary of chain ([`CHAIN_WEIGHT`], [`CHAIN_EA`]),
/// a taut line or a spring.
pub fn new_line(s: &Setup, body: &Body, kind: LineType) -> MooringLine {
    let sea = Sea::of(s);
    let up = sea.up();
    let level = sea.level.unwrap_or(0.0);
    let cg = body.cg;
    // the fairlead at the CG, the anchor 50 m below the water and 4 depths away along x
    let depth = 50.0f64.max(2.0 * (level - sea.height(cg)).abs());
    let down = depth + sea.height(cg) - level;
    let along = [1.0, 0.0, 0.0];
    let anchor = [0, 1, 2].map(|k| cg[k] - up[k] * down + along[k] * 4.0 * depth);
    let name = body.mooring.unique_name(match kind {
        LineType::Spring => "Spring",
        LineType::Taut => "Taut line",
        LineType::Dynamic => "Dynamic line",
        LineType::Catenary => "Line",
    });
    let reach = norm(sub(anchor, cg));
    match kind {
        // the chain of the OC4 DeepCwind semi-submersible (Robertson et al. 2014, NREL/TP-5000-60601,
        // table 5-1): 108.63 kg/m in water (1065 N/m), EA 753.6 MN; a little longer than the
        // distance, so part of it lies on the seabed
        LineType::Catenary => MooringLine::catenary(&name, anchor, cg, 1.12 * reach, CHAIN_WEIGHT, CHAIN_EA),
        LineType::Taut => MooringLine::taut(&name, anchor, cg, 0.99 * reach, 1.0e8),
        // the same chain as a lumped-mass line on its nominal diameter
        LineType::Dynamic => MooringLine::dynamic(&name, anchor, cg, 1.12 * reach, CHAIN_WEIGHT, CHAIN_EA, CHAIN_DIAMETER),
        LineType::Spring => MooringLine::spring(&name, anchor, cg, reach, 1.0e4),
    }
}

/// Problems with the mooring lines of a setup: numbers out of range, a catenary without
/// gravity or weight, an anchor above the water, a line too short to hang as a catenary,
/// anchor and fairlead swapped, lines on a body that does not move.
pub fn issues(s: &Setup) -> Vec<Issue> {
    let mut v = vec![];
    let sea = Sea::of(s);
    let free_surface = s.physics.iter().any(|c| c.free_surface());
    for b in s.bodies.iter().filter(|b| !b.mooring.is_empty()) {
        let bn = NodePath::new(&["bodies", &b.name]);
        if !b.free() {
            let mut nb = b.clone();
            nb.motion = crate::setup::BodyMotion::Free { dofs: [true; 6] };
            v.push(Issue::warning(bn.clone(), format!("body \"{}\" has mooring lines but does not move: the lines hold nothing", b.name)).rule("mooring.body_fixed").fix(
                "Make the body free to move",
                "body.set",
                json!({"body": nb}),
            ));
        } else if !free_surface {
            v.push(
                Issue::warning(
                    bn.clone(),
                    format!(
                        "body \"{}\" has mooring lines, but the case has no free surface: bodies move with the free-surface (VOF) solver only, so the lines are not used",
                        b.name
                    ),
                )
                .rule("mooring.no_free_surface"),
            );
        }
        for l in b.mooring.iter() {
            v.extend(line_issues(s, b, l, &sea));
        }
    }
    v
}

fn set_fix(i: Issue, label: impl Into<String>, body: &str, line: MooringLine) -> Issue {
    i.fix(label, "body.mooring_set", json!({"body": body, "line": line}))
}

fn line_issues(s: &Setup, b: &Body, l: &MooringLine, sea: &Sea) -> Vec<Issue> {
    let mut v = vec![];
    let node = NodePath::new(&["bodies", &b.name, "mooring", &l.name]);
    let what = format!("{} \"{}\"", l.kind.label().to_lowercase(), l.name);
    if let Some(p) = l.problem() {
        v.push(Issue::error(node.clone(), p).rule("mooring.numbers"));
        return v;
    }
    let dynamic = l.kind == LineType::Dynamic;
    let catenary = l.kind == LineType::Catenary || dynamic;
    if l.length <= 0.0 && !(l.kind == LineType::Spring && l.length == 0.0) {
        v.push(Issue::error(node.clone(), format!("{what}: its length must be above zero (it is {})", In(l.length, "m"))).rule("mooring.length"));
    }
    match l.kind {
        LineType::Catenary | LineType::Taut | LineType::Dynamic if l.ea <= 0.0 => {
            v.push(
                Issue::error(node.clone(), format!("{what}: its axial stiffness EA must be above zero (it is {}); EA is Young's modulus times the cross-section: 7.536e8 N for the 0.0766 m chain of the OC4 DeepCwind platform", In(l.ea, "N")))
                    .rule("mooring.stiffness"),
            );
        }
        LineType::Spring if l.stiffness <= 0.0 => {
            v.push(Issue::error(node.clone(), format!("{what}: its stiffness must be above zero (it is {} N/m)", l.stiffness)).rule("mooring.stiffness"));
        }
        _ => {}
    }
    if l.damping < 0.0 {
        let mut nl = l.clone();
        nl.damping = 0.0;
        v.push(set_fix(Issue::error(node.clone(), format!("{what}: its damping cannot be negative")).rule("mooring.damping"), "No damping", &b.name, nl));
    }
    if let Some(m) = l.mbl.filter(|m| *m <= 0.0) {
        let mut nl = l.clone();
        nl.mbl = None;
        v.push(set_fix(
            Issue::error(node.clone(), format!("{what}: its minimum breaking load must be above zero (it is {m})", m = In(m, "N"))).rule("mooring.mbl"),
            "Leave the breaking load out",
            &b.name,
            nl,
        ));
    }
    if l.seabed_friction < 0.0 {
        let mut nl = l.clone();
        nl.seabed_friction = 0.0;
        v.push(set_fix(Issue::error(node.clone(), format!("{what}: its seabed friction cannot be negative")).rule("mooring.friction"), "No seabed friction", &b.name, nl));
    }
    if catenary {
        // its weight in water
        match l.weight_in_water(sea.density, sea.g()) {
            None => v.push(
                Issue::error(node.clone(), format!("{what}: give its weight in water per metre (N/m), or its diameter and density"))
                    .rule("mooring.weight")
                    .hint("the 0.0766 m chain of the OC4 DeepCwind platform weighs 1065 N/m in water (108.63 kg/m; Robertson et al. 2014)"),
            ),
            Some(w) if w <= 0.0 => {
                let msg = if l.weight.is_none() {
                    format!(
                        "{what}: with a density of {} kg/m³ it is not heavier than the water ({:.0} kg/m³), so it floats: a catenary needs a line that sinks",
                        l.density.unwrap_or(0.0),
                        sea.density
                    )
                } else {
                    format!("{what}: its weight in water must be above zero (it is {w} N/m): a catenary needs a line that sinks")
                };
                v.push(Issue::error(node.clone(), msg).rule("mooring.weight"));
            }
            _ => {}
        }
        if sea.gravity.is_none() {
            let fix = s.physics.iter().find(|c| c.free_surface()).or(s.physics.get(0)).map(|c| c.name.clone());
            let mut i = Issue::error(node.clone(), format!("{what}: a catenary hangs by its weight, but the physics has no gravity")).rule("mooring.gravity");
            if let Some(p) = fix {
                i = i.fix("Switch gravity on", "physics.set", json!({"name": p, "gravity": STANDARD_GRAVITY}));
            }
            v.push(i);
        }
    }
    // the ends as the run starts (a body without a launch starts where it is drawn)
    let fairlead_world = if b.launch.is_none() { Some(l.fairlead) } else { None };
    if let (Some(level), LineType::Catenary | LineType::Taut) = (sea.level, l.kind) {
        if sea.height(l.anchor) > level {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!("{what}: its anchor is {:.2} above the calm water; an anchor of a mooring line lies on the seabed", In(sea.height(l.anchor) - level, "m")),
                )
                .rule("mooring.anchor_above_water")
                .at(l.anchor),
            );
        }
    }
    // anchor and fairlead swapped: the "fairlead" far from the body and the anchor at it
    let to_cg = |p: [f64; 3]| norm(sub(p, b.cg));
    let (fa, an) = (to_cg(l.fairlead), to_cg(l.anchor));
    if fa > 3.0 * an.max(1e-9) && fa > 1.0 {
        let mut nl = l.clone();
        std::mem::swap(&mut nl.anchor, &mut nl.fairlead);
        v.push(
            set_fix(
                Issue::warning(
                    node.clone(),
                    format!("{what}: its fairlead is {fa:.1} from the body's centre of gravity and its anchor only {an:.1}: are they swapped? The fairlead is the point on the body, the anchor the fixed point", fa = In(fa, "m"), an = In(an, "m")),
                ),
                "Swap anchor and fairlead",
                &b.name,
                nl,
            )
            .rule("mooring.swapped")
            .at(l.fairlead),
        );
    }
    if dynamic {
        v.extend(dynamic_issues(s, b, l, sea, &node, &what));
    }
    let Some(f) = fairlead_world else { return v };
    let d = sub(f, l.anchor);
    let dist = norm(d);
    let rise = sea.height(f) - sea.height(l.anchor);
    if catenary && rise <= 0.0 && sea.gravity.is_some() {
        v.push(
            Issue::error(
                node.clone(),
                format!("{what}: the fairlead is not above the anchor (it is {:.2} below): a catenary hangs from the fairlead down to its anchor on the seabed", In(-rise, "m")),
            )
            .rule("mooring.fairlead_below")
            .at(f),
        );
    } else if dynamic && dist >= l.length && l.length > 0.0 {
        v.push(
            Issue::info(
                node.clone(),
                format!(
                    "{what} is {:.2} long and its ends are {dist:.2} apart: it starts pulled straight and stretched by {:.2} %, like a taut leg",
                    In(l.length, "m"),
                    100.0 * (dist / l.length - 1.0),
                    dist = In(dist, "m")
                ),
            )
            .rule("mooring.taut"),
        );
    } else if catenary && dist >= l.length && l.length > 0.0 {
        // too short to hang: it starts stretched
        let strain = dist / l.length - 1.0;
        let mut nl = l.clone();
        nl.kind = LineType::Taut;
        v.push(
            set_fix(
                Issue::warning(
                    node.clone(),
                    format!(
                        "{what} is {:.2} long but its ends are {dist:.2} apart: it starts pulled straight and stretched by {:.2} % (about {:.0}), so it is a taut line, not a hanging catenary",
                        In(l.length, "m"),
                        100.0 * strain,
                        In(l.ea * strain / 1e3, "kN"),
                        dist = In(dist, "m")
                    ),
                ),
                "Make it a taut line",
                &b.name,
                nl,
            )
            .rule("mooring.taut")
            .hint(format!("or lengthen it to more than {dist:.1} so it hangs as a catenary", dist = In(dist, "m"))),
        );
    } else if catenary && rise > 0.0 {
        let horizontal = (dist * dist - rise * rise).max(0.0).sqrt();
        if horizontal + rise < 0.98 * l.length {
            v.push(
                Issue::info(
                    node.clone(),
                    format!(
                        "{what} is {:.1} long, more than its anchor's distance plus the depth ({:.1}): part of it lies in a heap on the seabed, and it holds the body only by the weight of the part that hangs",
                        In(l.length, "m"),
                        In(horizontal + rise, "m")
                    ),
                )
                .rule("mooring.slack"),
            );
        }
    }
    if l.kind == LineType::Taut && dist < l.length {
        v.push(
            Issue::info(
                node.clone(),
                format!(
                    "{what} starts slack: its ends are {dist:.2} apart, less than its {:.2} length, so it pulls only once the body has moved that far",
                    In(l.length, "m"),
                    dist = In(dist, "m")
                ),
            )
            .rule("mooring.taut_slack"),
        );
    }
    v
}

/// Problems with a dynamic line's own settings.
fn dynamic_issues(s: &Setup, b: &Body, l: &MooringLine, sea: &Sea, node: &NodePath, what: &str) -> Vec<Issue> {
    let mut v = vec![];
    let d = &l.dynamic;
    let fix_auto = |i: Issue, label: &str, f: &dyn Fn(&mut MooringLine)| {
        let mut nl = l.clone();
        f(&mut nl);
        set_fix(i, label, &b.name, nl)
    };
    if let Some(n) = d.segments.filter(|n| *n < 2) {
        v.push(fix_auto(
            Issue::error(node.clone(), format!("{what}: a dynamic line needs at least 2 segments (it has {n})")).rule("mooring.dynamic_segments"),
            "Choose the number of segments automatically",
            &|x| x.dynamic.segments = None,
        ));
    }
    for (name, val) in [
        ("drag_normal", d.drag_normal),
        ("drag_tangential", d.drag_tangential),
        ("added_mass_normal", d.added_mass_normal),
        ("added_mass_tangential", d.added_mass_tangential),
        ("damping_ratio", d.damping_ratio),
        ("internal_damping", d.internal_damping),
        ("seabed_stiffness", d.seabed_stiffness),
        ("seabed_damping", d.seabed_damping),
    ] {
        if let Some(x) = val.filter(|x| *x < 0.0) {
            v.push(Issue::error(node.clone(), format!("{what}: {} cannot be negative (it is {x})", name.replace('_', " "))).rule("mooring.dynamic_coefficient").fix(
                "Choose it automatically",
                "body.mooring_set",
                {
                    let mut nl = l.clone();
                    match name {
                        "drag_normal" => nl.dynamic.drag_normal = None,
                        "drag_tangential" => nl.dynamic.drag_tangential = None,
                        "added_mass_normal" => nl.dynamic.added_mass_normal = None,
                        "added_mass_tangential" => nl.dynamic.added_mass_tangential = None,
                        "damping_ratio" => nl.dynamic.damping_ratio = None,
                        "internal_damping" => nl.dynamic.internal_damping = None,
                        "seabed_stiffness" => nl.dynamic.seabed_stiffness = None,
                        _ => nl.dynamic.seabed_damping = None,
                    }
                    json!({"body": b.name, "line": nl})
                },
            ));
        }
    }
    if let Some(x) = d.mass_per_length.filter(|x| *x <= 0.0) {
        v.push(fix_auto(
            Issue::error(node.clone(), format!("{what}: its mass per metre must be above zero (it is {x} kg/m)")).rule("mooring.dynamic_mass"),
            "Choose it automatically",
            &|x| x.dynamic.mass_per_length = None,
        ));
    }
    for c in d.clumps.iter() {
        if !(c.distance > 0.0 && c.distance < l.length) {
            let mut nl = l.clone();
            if let Some(k) = nl.dynamic.clumps.find(&c.name).and_then(|i| nl.dynamic.clumps.get_mut(i)) {
                k.distance = c.distance.clamp(0.05 * l.length, 0.95 * l.length);
            }
            v.push(set_fix(
                Issue::error(
                    node.clone(),
                    format!("{what}: its clump \"{}\" is {} along a line of {}: it must lie between the anchor and the fairlead", c.name, In(c.distance, "m"), In(l.length, "m")),
                )
                .rule("mooring.dynamic_clump"),
                "Move it inside the line",
                &b.name,
                nl,
            ));
        }
        if c.mass < 0.0 || c.volume < 0.0 {
            v.push(Issue::error(node.clone(), format!("{what}: the mass and the volume of its clump \"{}\" cannot be negative", c.name)).rule("mooring.dynamic_clump"));
        }
    }
    let Ok(r) = l.resolve_dynamic(sea) else { return v };
    let l0 = r.segment_length(l.length);
    if d.segments.is_some() && r.segments < 10 && r.segments >= 2 {
        v.push(fix_auto(
            Issue::warning(
                node.clone(),
                format!(
                    "{what} has only {} segments: too few to follow its shape and its waves; the OC4 DeepCwind chains use 20, chosen from a convergence study (Wendt et al. 2016)",
                    r.segments
                ),
            )
            .rule("mooring.dynamic_segments"),
            "Choose the number of segments automatically",
            &|x| x.dynamic.segments = None,
        ));
    }
    if r.diameter > 0.0 && l0 < 5.0 * r.diameter {
        let n = ((l.length / (5.0 * r.diameter)).floor() as usize).max(2);
        v.push(fix_auto(
            Issue::warning(
                node.clone(),
                format!(
                    "{what}: a segment is {l0:.2} long, less than 5 diameters ({:.2}): the drag and added mass of a node stand for a piece of line too short for a cylinder",
                    In(5.0 * r.diameter, "m"),
                    l0 = In(l0, "m")
                ),
            )
            .rule("mooring.dynamic_short_segment"),
            &format!("Use {n} segments"),
            &|x| x.dynamic.segments = Some(n),
        ));
    }
    // the explicit substeps: a time step far above the segment's stable step takes many of them
    let dt_user = s.physics.iter().find(|c| c.free_surface()).filter(|c| c.time_step.locked && c.time_step.value > 0.0).map(|c| c.time_step.value);
    if let (Some(dt), true) = (dt_user, l.ea > 0.0) {
        let h = r.stable_step(l.length, l.ea);
        let n = (dt / h).ceil();
        if n > 200.0 {
            // 100 sub-steps a time step: the stable step goes with the segment length, so with 1/N
            let target = ((r.segments as f64 * 100.0 * h / dt).floor() as usize).clamp(10, r.segments);
            v.push(fix_auto(
                Issue::warning(node.clone(), format!("{what}: its segments are {l0:.2} long, so the line's own explicit time step is {h:.1e} s and each time step of {dt:.1e} s takes {n:.0} sub-steps of it: the run slows down; fewer, longer segments cost less", l0 = In(l0, "m"))).rule("mooring.dynamic_substeps"),
                &format!("Use {target} segments"),
                &|x| x.dynamic.segments = Some(target),
            ));
        }
    }
    v
}

/// `body.mooring_clump_add`: add a clump weight or buoy to a dynamic line of a body (renamed if
/// its name is taken).
pub fn add_clump(s: &mut Setup, body: &str, line: &str, clump: Clump) -> Result<NodePath, String> {
    if !(clump.distance.is_finite() && clump.mass.is_finite() && clump.volume.is_finite()) || clump.name.trim().is_empty() || clump.name.contains('/') {
        return Err("a clump needs a name without \"/\" and finite numbers".into());
    }
    let b = find_body(s, body)?;
    let i = b.mooring.find(line).ok_or_else(|| format!("body \"{body}\" has no mooring line named \"{line}\""))?;
    let l = b.mooring.get_mut(i).expect("found");
    if l.kind != LineType::Dynamic {
        return Err(format!(
            "mooring line \"{line}\" is a {}: clump weights and buoys belong to dynamic lines (make it dynamic with body.mooring_make_dynamic)",
            l.kind.label().to_lowercase()
        ));
    }
    let j = l.dynamic.clumps.add(clump);
    let name = l.dynamic.clumps.get(j).expect("added").name.clone();
    b.provenance.touch();
    Ok(NodePath::new(&["bodies", body, "mooring", line, &name]))
}

/// `body.mooring_clump_remove`: remove a clump from a dynamic line.
pub fn remove_clump(s: &mut Setup, body: &str, line: &str, name: &str) -> Result<NodePath, String> {
    let b = find_body(s, body)?;
    let i = b.mooring.find(line).ok_or_else(|| format!("body \"{body}\" has no mooring line named \"{line}\""))?;
    let l = b.mooring.get_mut(i).expect("found");
    let j = l.dynamic.clumps.find(name).ok_or_else(|| format!("line \"{line}\" has no clump named \"{name}\""))?;
    l.dynamic.clumps.remove(j);
    b.provenance.touch();
    Ok(NodePath::new(&["bodies", body, "mooring", line]))
}

/// `body.mooring_make_dynamic`: change a catenary or taut line of a body to a dynamic one,
/// keeping its ends, length, weight, EA and breaking load; optionally with `segments`.
pub fn make_dynamic(s: &mut Setup, body: &str, line: &str, segments: Option<usize>) -> Result<NodePath, String> {
    let b = find_body(s, body)?;
    let i = b.mooring.find(line).ok_or_else(|| format!("body \"{body}\" has no mooring line named \"{line}\""))?;
    let l = b.mooring.get_mut(i).expect("found");
    if l.kind == LineType::Spring {
        return Err(format!("mooring line \"{line}\" is a spring: a dynamic line is a line with mass; add one with body.mooring_add"));
    }
    l.kind = LineType::Dynamic;
    l.dynamic.segments = segments.or(l.dynamic.segments);
    if l.diameter.is_none() {
        l.diameter = Some(CHAIN_DIAMETER);
    }
    b.provenance.touch();
    Ok(NodePath::new(&["bodies", body, "mooring", line]))
}

/// The bodies' lines, flattened: (body, line), for lists and reports.
pub fn all(s: &Setup) -> Vec<(&Body, &MooringLine)> {
    s.bodies.iter().flat_map(|b| b.mooring.iter().map(move |l| (b, l))).collect()
}

/// True when any body of the setup has a mooring line.
pub fn any(s: &Setup) -> bool {
    s.bodies.iter().any(|b| !b.mooring.is_empty())
}

/// The empty list, for serde defaults of [`Body::mooring`].
pub fn none() -> ObjectList<MooringLine> {
    ObjectList::default()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Body, BodyMotion, SetupEdit};
    use crate::Provenance;

    fn moored() -> Setup {
        let mut s = crate::setup::templates::free_fall_lifeboat(&crate::setup::templates::Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [4.0, 0.0, 1.2],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 32.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: None,
        });
        // a floating buoy without a launch
        s.bodies.0.clear();
        s.bodies.add(Body {
            name: "Buoy".into(),
            surfaces: vec![],
            mass: 2.0e4,
            cg: [0.0, 0.0, -0.5],
            inertia: [1e5, 1e5, 1e5],
            motion: BodyMotion::Free { dofs: [true; 6] },
            initial_velocity: [0.0; 3],
            launch: None,
            mooring: ObjectList::default(),
            provenance: Provenance::default(),
        });
        s
    }

    fn rules(s: &Setup) -> Vec<String> {
        issues(s).into_iter().map(|i| i.rule).collect()
    }

    fn apply_fix(s: &mut Setup, rule: &str) {
        let i = issues(s).into_iter().find(|i| i.rule == rule).unwrap_or_else(|| panic!("no {rule}"));
        let f = i.fix.unwrap_or_else(|| panic!("{rule} has no fix"));
        let mut p = f.params.clone();
        p["command"] = f.command.clone().into();
        s.apply(serde_json::from_value(p).unwrap()).unwrap();
    }

    #[test]
    fn old_case_files_load_and_lines_round_trip() {
        // a body without mooring reads as before and writes no mooring key
        let mut s = moored();
        let toml = toml::to_string(&s).unwrap();
        assert!(!toml.contains("mooring"), "{toml}");
        let back: Setup = toml::from_str(&toml).unwrap();
        assert_eq!(back, s);
        // with a line: the commands add, change and remove it, with stable ids
        let line = MooringLine::catenary("Line 1", [-200.0, 0.0, -50.0], [0.0, 0.0, -0.5], 210.0, 1065.0, 5.8e8);
        let e: SetupEdit = serde_json::from_value(json!({"command": "body.mooring_add", "body": "Buoy", "line": line})).unwrap();
        assert_eq!(e.id(), "body.mooring_add");
        let d = s.apply(e).unwrap();
        assert_eq!(d.node.0, "bodies/Buoy/mooring/Line 1");
        let toml = toml::to_string(&s).unwrap();
        let back: Setup = toml::from_str(&toml).unwrap();
        assert_eq!(back, s, "{toml}");
        // the same name again is renamed
        s.apply(SetupEdit::AddMooring { body: "Buoy".into(), line: line.clone() }).unwrap();
        assert!(s.bodies.by_name("Buoy").unwrap().mooring.find("Line 1 2").is_some());
        let mut changed = line.clone();
        changed.length = 220.0;
        let e: SetupEdit = serde_json::from_value(json!({"command": "body.mooring_set", "body": "Buoy", "line": changed})).unwrap();
        assert_eq!(e.id(), "body.mooring_set");
        s.apply(e).unwrap();
        assert_eq!(s.bodies.by_name("Buoy").unwrap().mooring.by_name("Line 1").unwrap().length, 220.0);
        let e: SetupEdit = serde_json::from_value(json!({"command": "body.mooring_remove", "body": "Buoy", "name": "Line 1 2"})).unwrap();
        assert_eq!(e.id(), "body.mooring_remove");
        s.apply(e).unwrap();
        assert_eq!(s.bodies.by_name("Buoy").unwrap().mooring.len(), 1);
        assert!(s.apply(SetupEdit::RemoveMooring { body: "Buoy".into(), name: "nope".into() }).is_err());
        assert!(s.apply(SetupEdit::SetMooring { body: "Nobody".into(), line }).is_err());
        let mut bad = changed.clone();
        bad.length = f64::NAN;
        assert!(s.apply(SetupEdit::SetMooring { body: "Buoy".into(), line: bad }).is_err());
    }

    #[test]
    fn a_good_catenary_has_no_issues() {
        let mut s = moored();
        let l = MooringLine::catenary("Line 1", [-200.0, 0.0, -50.0], [0.0, 0.0, -0.5], 210.0, 1065.0, 5.8e8);
        add(&mut s, "Buoy", l).unwrap();
        let v = issues(&s);
        assert!(v.is_empty(), "{v:?}");
        // the default new line too
        let b = s.bodies.by_name("Buoy").unwrap().clone();
        for k in LineType::ALL {
            let n = new_line(&s, &b, k);
            assert_eq!(n.kind, k);
            let mut t = s.clone();
            add(&mut t, "Buoy", n.clone()).unwrap();
            let v: Vec<Issue> = issues(&t).into_iter().filter(|i| i.node.0.ends_with(&n.name) && i.severity != crate::Severity::Info).collect();
            assert!(v.is_empty(), "{k:?}: {v:?}");
        }
    }

    #[test]
    fn checks_find_the_usual_mistakes_and_their_fixes_clear_them() {
        let mut s = moored();
        let good = MooringLine::catenary("L", [-200.0, 0.0, -50.0], [0.0, 0.0, -0.5], 210.0, 1065.0, 5.8e8);
        // too short to hang: taut
        let mut short = good.clone();
        short.length = 150.0;
        add(&mut s, "Buoy", short).unwrap();
        assert!(rules(&s).contains(&"mooring.taut".to_string()));
        apply_fix(&mut s, "mooring.taut");
        assert_eq!(s.bodies.by_name("Buoy").unwrap().mooring.by_name("L").unwrap().kind, LineType::Taut);
        assert!(!rules(&s).contains(&"mooring.taut".to_string()));
        remove(&mut s, "Buoy", "L").unwrap();
        // swapped ends
        let mut swapped = good.clone();
        std::mem::swap(&mut swapped.anchor, &mut swapped.fairlead);
        add(&mut s, "Buoy", swapped).unwrap();
        assert!(rules(&s).contains(&"mooring.swapped".to_string()));
        apply_fix(&mut s, "mooring.swapped");
        assert!(rules(&s).is_empty(), "{:?}", issues(&s));
        // no weight, a floating line, no stiffness
        let mut w = good.clone();
        w.weight = None;
        set(&mut s, "Buoy", w.clone()).unwrap();
        assert!(rules(&s).contains(&"mooring.weight".to_string()));
        w.diameter = Some(0.1);
        w.density = Some(900.0);
        set(&mut s, "Buoy", w.clone()).unwrap();
        assert!(issues(&s).iter().any(|i| i.rule == "mooring.weight" && i.message.contains("floats")));
        w.density = Some(7850.0);
        set(&mut s, "Buoy", w.clone()).unwrap();
        assert!(rules(&s).is_empty(), "{:?}", issues(&s));
        let mut e = good.clone();
        e.ea = 0.0;
        set(&mut s, "Buoy", e).unwrap();
        assert!(rules(&s).contains(&"mooring.stiffness".to_string()));
        set(&mut s, "Buoy", good.clone()).unwrap();
        // no gravity: the fix switches it on
        let p = s.physics.0[0].name.clone();
        s.apply(SetupEdit::SetPhysics {
            name: p,
            time: None,
            turbulence: None,
            wall_treatment: None,
            gravity: None,
            gravity_off: true,
            phases: None,
            initial: None,
            equation_of_state: None,
            reference_pressure: None,
        })
        .unwrap();
        if s.physics.0[0].gravity.is_none() {
            assert!(rules(&s).contains(&"mooring.gravity".to_string()));
            apply_fix(&mut s, "mooring.gravity");
            assert!(!rules(&s).contains(&"mooring.gravity".to_string()));
        }
        // a fixed body: its lines hold nothing
        let mut b = s.bodies.by_name("Buoy").unwrap().clone();
        b.motion = BodyMotion::Fixed;
        s.apply(SetupEdit::SetBody { body: b }).unwrap();
        assert!(rules(&s).contains(&"mooring.body_fixed".to_string()));
        apply_fix(&mut s, "mooring.body_fixed");
        assert!(!rules(&s).contains(&"mooring.body_fixed".to_string()));
        // an anchor above the water, a fairlead below the anchor
        let mut up = good.clone();
        up.anchor = [-200.0, 0.0, 5.0];
        set(&mut s, "Buoy", up).unwrap();
        let r = rules(&s);
        assert!(r.contains(&"mooring.anchor_above_water".to_string()) && r.contains(&"mooring.fairlead_below".to_string()), "{r:?}");
        // weight from diameter and density, in the case's water
        let sea = Sea::of(&s);
        let mut dd = good;
        dd.weight = None;
        dd.diameter = Some(0.1);
        dd.density = Some(7850.0);
        let w = dd.weight_in_water(sea.density, sea.g()).unwrap();
        assert!((w - (7850.0 - sea.density) * sea.g() * std::f64::consts::PI * 0.01 / 4.0).abs() < 1e-9);
    }

    #[test]
    fn dynamic_lines_round_trip_take_clumps_and_say_where_their_numbers_come_from() {
        let mut s = moored();
        let mut l = MooringLine::dynamic("Dyn", [-200.0, 0.0, -50.0], [0.0, 0.0, -0.5], 230.0, 1065.3, 7.536e8, 0.0766);
        l.mbl = Some(6.0e6);
        add(&mut s, "Buoy", l.clone()).unwrap();
        assert!(issues(&s).is_empty(), "{:?}", issues(&s));
        // a file written without the dynamic settings reads as before; with them it round-trips
        let toml = toml::to_string(&s).unwrap();
        assert!(!toml.contains("segments"), "{toml}");
        let e: SetupEdit =
            serde_json::from_value(json!({"command": "body.mooring_clump_add", "body": "Buoy", "line": "Dyn", "clump": {"name": "Clump", "distance": 100.0, "mass": 5000.0}}))
                .unwrap();
        assert_eq!(e.id(), "body.mooring_clump_add");
        s.apply(e).unwrap();
        let toml = toml::to_string(&s).unwrap();
        assert_eq!(toml::from_str::<Setup>(&toml).unwrap(), s, "{toml}");
        assert!(s
            .apply(SetupEdit::AddMooringClump { body: "Buoy".into(), line: "Nope".into(), clump: Clump { name: "x".into(), distance: 1.0, mass: 1.0, volume: 0.0 } })
            .is_err());
        // the numbers: weight 1065.3 N/m → mass per length of a steel line, 20 segments for 230 m
        let r = s.bodies.by_name("Buoy").unwrap().mooring.by_name("Dyn").unwrap().resolve_dynamic(&Sea::of(&s)).unwrap();
        assert_eq!(r.segments, 20);
        assert_eq!((r.drag_normal, r.drag_tangential, r.added_mass_normal), (2.4, 1.15, 1.0));
        assert!((r.mass_per_length - 1065.3 / 9.80665 * 7850.0 / (7850.0 - 1025.0)).abs() < 0.2, "{}", r.mass_per_length);
        assert!(r.sources.iter().any(|(n, w)| n == "segments" && w.contains("Wendt")));
        assert!(r.internal_damping > 0.0 && r.stable_step(230.0, 7.536e8) > 1e-4);
        s.apply(SetupEdit::RemoveMooringClump { body: "Buoy".into(), line: "Dyn".into(), name: "Clump".into() }).unwrap();
        assert!(s.bodies.by_name("Buoy").unwrap().mooring.by_name("Dyn").unwrap().dynamic.clumps.is_empty());
        // a catenary becomes dynamic, a spring cannot
        let cat = MooringLine::catenary("Cat", [200.0, 0.0, -50.0], [0.0, 0.0, -0.5], 230.0, 1065.0, 7.536e8);
        add(&mut s, "Buoy", cat).unwrap();
        s.apply(SetupEdit::MakeMooringDynamic { body: "Buoy".into(), line: "Cat".into(), segments: Some(30) }).unwrap();
        let k = s.bodies.by_name("Buoy").unwrap().mooring.by_name("Cat").unwrap().clone();
        assert_eq!((k.kind, k.dynamic.segments), (LineType::Dynamic, Some(30)));
    }

    #[test]
    fn dynamic_line_checks_find_the_usual_mistakes() {
        let mut s = moored();
        let good = MooringLine::dynamic("D", [-200.0, 0.0, -50.0], [0.0, 0.0, -0.5], 230.0, 1065.3, 7.536e8, 0.0766);
        add(&mut s, "Buoy", good.clone()).unwrap();
        // too few segments
        let mut few = good.clone();
        few.dynamic.segments = Some(4);
        set(&mut s, "Buoy", few).unwrap();
        assert!(rules(&s).contains(&"mooring.dynamic_segments".to_string()));
        apply_fix(&mut s, "mooring.dynamic_segments");
        assert!(rules(&s).is_empty(), "{:?}", issues(&s));
        // a segment shorter than 5 diameters: 230 m in 800 segments
        let mut many = good.clone();
        many.dynamic.segments = Some(800);
        set(&mut s, "Buoy", many).unwrap();
        assert!(rules(&s).contains(&"mooring.dynamic_short_segment".to_string()));
        apply_fix(&mut s, "mooring.dynamic_short_segment");
        assert!(!rules(&s).contains(&"mooring.dynamic_short_segment".to_string()), "{:?}", issues(&s));
        // a clump beyond the line's end
        set(&mut s, "Buoy", good.clone()).unwrap();
        add_clump(&mut s, "Buoy", "D", Clump { name: "C".into(), distance: 400.0, mass: 100.0, volume: 0.0 }).unwrap();
        assert!(rules(&s).contains(&"mooring.dynamic_clump".to_string()));
        apply_fix(&mut s, "mooring.dynamic_clump");
        assert!(rules(&s).is_empty(), "{:?}", issues(&s));
        // a time step far above the segments' own: many sub-steps
        let p = s.physics.0[0].name.clone();
        s.physics.get_mut(0).unwrap().time_step.set(1.0);
        assert!(s.physics.0[0].free_surface());
        let _ = p;
        let v = rules(&s);
        assert!(v.contains(&"mooring.dynamic_substeps".to_string()), "{v:?}");
        apply_fix(&mut s, "mooring.dynamic_substeps");
        assert!(!rules(&s).contains(&"mooring.dynamic_substeps".to_string()), "{:?}", issues(&s));
    }
}
