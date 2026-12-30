// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solids that conduct heat and exchange it with the fluid: conjugate heat transfer ("Solid"
//! regions with a "Solid" continuum and "Contact interfaces" in STAR-CCM+, solid cell zones and
//! "Coupled" two-sided walls in Fluent, "chtMultiRegion" cases elsewhere).
//!
//! A [`Solid`] is either
//!
//! * the inside of a closed part ([`SolidShape::Part`]): FluidCraft meshes the part's inside for
//!   heat conduction, and wherever the part's surface is a wall of the fluid the two exchange
//!   heat through the fluid–solid interface, found from the shared surfaces with no setting; or
//! * a thin wall on wall surfaces ([`SolidShape::ThinWall`], "shell conduction", "baffle
//!   thickness"): a wall of a given thickness with heat conduction through it (not along it),
//!   between the fluid and an outside condition, with no mesh of its own.
//!
//! Each solid has a material ([`SolidProperties`], from the built-in library [`library`] or your
//! own values), an optional heat source ([`HeatSource`]: W/m³ or a total in W, an electronic
//! part, a heating element), a starting temperature, and conditions on the surfaces that do not
//! touch the fluid ([`SolidBoundary`]: a temperature, a heat flux, convection to surroundings at
//! h and T∞, or adiabatic).
//!
//! Solids that touch each other pass heat where they do, found from their surfaces with no setting:
//! as if they were one piece, or through the joint a [`SolidContact`] gives the two (a contact
//! resistance, a thin layer, no heat at all). What touches neither the fluid nor another solid has
//! the solid's condition for the outside ([`Solid::outside`]).
//!
//! Temperatures are in kelvin, heat fluxes in W/m², heat transfer coefficients in W/(m²·K).

use crate::issue::{Issue, NodePath};
use crate::objects::named;
use crate::provenance::Provenance;
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Phases, Provenanced, Setup, Time};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Heat properties of a solid material, near room temperature.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolidProperties {
    /// kg/m³
    pub density: f64,
    /// J/(kg·K)
    pub specific_heat: f64,
    /// Thermal conductivity, W/(m·K).
    pub conductivity: f64,
    /// Different conductivities along x, y and z, W/(m·K) (laminates, layered composites,
    /// circuit boards; "Orthotropic" in STAR-CCM+ and Fluent). None: `conductivity` in every
    /// direction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub orthotropic: Option<[f64; 3]>,
}

impl SolidProperties {
    pub const fn new(density: f64, specific_heat: f64, conductivity: f64) -> SolidProperties {
        SolidProperties {
            density,
            specific_heat,
            conductivity,
            orthotropic: None,
        }
    }

    /// Conductivity along x, y and z, W/(m·K).
    pub fn conductivity_xyz(&self) -> [f64; 3] {
        self.orthotropic.unwrap_or([self.conductivity; 3])
    }

    /// The largest of the conductivities, W/(m·K).
    pub fn max_conductivity(&self) -> f64 {
        self.conductivity_xyz().into_iter().fold(0.0, f64::max)
    }

    /// Thermal diffusivity k/(ρ c_p), m²/s (with the largest conductivity).
    pub fn diffusivity(&self) -> f64 {
        self.max_conductivity() / (self.density * self.specific_heat)
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x > 0.0;
        if !ok(self.density) {
            return Some("the density must be above zero (kg/m³)".into());
        }
        if !ok(self.specific_heat) {
            return Some("the specific heat must be above zero (J/(kg·K))".into());
        }
        if !ok(self.conductivity) || self.orthotropic.is_some_and(|k| !k.iter().all(|&x| ok(x))) {
            return Some("the thermal conductivity must be above zero (W/(m·K))".into());
        }
        None
    }
}

/// One built-in solid material.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LibraryMaterial {
    pub name: &'static str,
    pub properties: SolidProperties,
    /// Where the values come from.
    pub source: &'static str,
}

/// The built-in solid materials, at about 300 K. Metals from Incropera & DeWitt, *Fundamentals
/// of Heat and Mass Transfer*, Table A.1 (pure aluminium, pure copper, AISI 1010 carbon steel,
/// AISI 304 stainless steel); concrete (stone mix) and plate glass (soda lime) from their
/// Table A.3; rigid PVC as typical values within the ranges of the NETZSCH polymer database for
/// unplasticised PVC (density 1.38–1.55 g/cm³, c_p 0.84–1.17 J/(g·K), k 0.13–0.29 W/(m·K)).
pub fn library() -> &'static [LibraryMaterial] {
    &LIBRARY
}

const INCROPERA_A1: &str =
    "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, Table A.1, 300 K";
const INCROPERA_A3: &str =
    "Incropera & DeWitt, Fundamentals of Heat and Mass Transfer, Table A.3, 300 K";

static LIBRARY: [LibraryMaterial; 7] = [
    LibraryMaterial {
        name: "Aluminium",
        properties: SolidProperties::new(2702.0, 903.0, 237.0),
        source: INCROPERA_A1,
    },
    LibraryMaterial {
        name: "Copper",
        properties: SolidProperties::new(8933.0, 385.0, 401.0),
        source: INCROPERA_A1,
    },
    LibraryMaterial {
        name: "Steel",
        properties: SolidProperties::new(7832.0, 434.0, 63.9),
        source: INCROPERA_A1,
    },
    LibraryMaterial {
        name: "Stainless steel",
        properties: SolidProperties::new(7900.0, 477.0, 14.9),
        source: INCROPERA_A1,
    },
    LibraryMaterial {
        name: "Concrete",
        properties: SolidProperties::new(2300.0, 880.0, 1.4),
        source: INCROPERA_A3,
    },
    LibraryMaterial {
        name: "Glass",
        properties: SolidProperties::new(2500.0, 750.0, 1.4),
        source: INCROPERA_A3,
    },
    LibraryMaterial {
        name: "PVC",
        properties: SolidProperties::new(1400.0, 1000.0, 0.16),
        source: "typical rigid PVC, within the NETZSCH polymer database ranges for PVC-U",
    },
];

/// A built-in solid material by name (case and the spellings "aluminum", "stainless" do not
/// matter).
pub fn library_material(name: &str) -> Option<&'static LibraryMaterial> {
    let n = name.trim().to_ascii_lowercase();
    let n = match n.as_str() {
        "aluminum" => "aluminium".to_string(),
        "stainless" | "inox" => "stainless steel".to_string(),
        "carbon steel" => "steel".to_string(),
        _ => n,
    };
    library().iter().find(|m| m.name.to_ascii_lowercase() == n)
}

/// Heat made inside a solid (electronics, a heating element, a battery cell): "Energy source"
/// in STAR-CCM+, "Source terms: energy" in Fluent.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum HeatSource {
    /// Heat per unit volume, W/m³, the same everywhere in the solid.
    PerVolume { value: f64 },
    /// Heat of the whole solid, W, spread evenly over its volume (a thin wall: its area).
    Total { value: f64 },
}

impl HeatSource {
    /// W/m³ for a solid of `volume` m³.
    pub fn per_volume(&self, volume: f64) -> f64 {
        match *self {
            HeatSource::PerVolume { value } => value,
            HeatSource::Total { value } => value / volume.max(1e-300),
        }
    }

    pub fn value(&self) -> f64 {
        match *self {
            HeatSource::PerVolume { value } | HeatSource::Total { value } => value,
        }
    }
}

/// What a surface of a solid that does not touch the fluid does with heat (and the outside of
/// a thin wall).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolidBc {
    /// Given temperature, K ("Temperature" / "Fixed temperature").
    Temperature { value: f64 },
    /// Given heat flux into the solid, W/m² (a heater pad; negative takes heat out).
    HeatFlux { value: f64 },
    /// Convection to surroundings at `ambient` (K) with heat transfer coefficient
    /// `coefficient` (W/(m²·K)): "Convection" in STAR-CCM+ and Fluent. Natural convection in
    /// air is about 2 to 25 W/(m²·K), forced convection in air 25 to 250 (Incropera & DeWitt,
    /// Table 1.1).
    Convection { coefficient: f64, ambient: f64 },
    /// No heat through it.
    Adiabatic,
}

impl SolidBc {
    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        match *self {
            SolidBc::Temperature { value } if !(value.is_finite() && value > 0.0) => {
                Some("temperatures are in kelvin and must be above zero (20 °C is 293.15 K)".into())
            }
            SolidBc::HeatFlux { value } if !value.is_finite() => {
                Some("the heat flux must be a number (W/m²)".into())
            }
            SolidBc::Convection {
                coefficient,
                ambient,
            } => {
                if !(coefficient.is_finite() && coefficient >= 0.0) {
                    Some("the heat transfer coefficient must be zero or more (W/(m²·K))".into())
                } else if !(ambient.is_finite() && ambient > 0.0) {
                    Some("the ambient temperature is in kelvin and must be above zero".into())
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    /// Whether heat can leave the solid through it in a steady state whatever the solid's
    /// temperature (a temperature or convection with h > 0).
    pub fn lets_heat_out(&self) -> bool {
        match *self {
            SolidBc::Temperature { .. } => true,
            SolidBc::Convection { coefficient, .. } => coefficient > 0.0,
            SolidBc::HeatFlux { .. } | SolidBc::Adiabatic => false,
        }
    }
}

/// A condition on surfaces of a solid part that do not exchange heat with the fluid.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolidBoundary {
    /// Surfaces of the solid's part, "<part>/<surface>". A listed surface is not coupled to
    /// the fluid or another solid, even where one touches it.
    pub surfaces: Vec<String>,
    #[serde(flatten)]
    pub condition: SolidBc,
}

/// How two solids that touch pass heat to each other.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Joint {
    /// As if they were one piece (welded, soldered, cast together); what solids that touch have
    /// until they are given something else.
    Perfect,
    /// A thermal resistance over a unit area, m²·K/W: most measured joints have 5e-6 to 5e-4
    /// (Çengel, *Heat Transfer: A Practical Approach*, §3-2).
    Resistance { value: f64 },
    /// A layer too thin to mesh, by its thickness (m) and its thermal conductivity (W/(m·K)):
    /// thermal paste, glue, a pad, a narrow gap of air. Its resistance is thickness over
    /// conductivity.
    Layer { thickness: f64, conductivity: f64 },
    /// No heat crosses.
    Insulated,
}

impl Joint {
    /// Its thermal resistance over a unit area, m²·K/W; infinite when no heat crosses.
    pub fn resistance(&self) -> f64 {
        match *self {
            Joint::Perfect => 0.0,
            Joint::Resistance { value } => value,
            Joint::Layer { thickness, conductivity } => thickness / conductivity,
            Joint::Insulated => f64::INFINITY,
        }
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        match *self {
            Joint::Resistance { value } if !(value.is_finite() && value >= 0.0) => Some("the contact resistance must be zero or more (m²·K/W)".into()),
            Joint::Layer { thickness, .. } if !(thickness.is_finite() && thickness >= 0.0) => Some("the thickness of the layer between them must be zero or more (m)".into()),
            Joint::Layer { conductivity, .. } if !(conductivity.is_finite() && conductivity > 0.0) => Some("the conductivity of the layer between them must be above zero (W/(m·K))".into()),
            _ => None,
        }
    }
}

/// The joint between two solids that touch.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolidContact {
    /// The names of the two solids, in either order.
    pub solids: [String; 2],
    #[serde(flatten)]
    pub joint: Joint,
}

impl SolidContact {
    /// Whether it is the joint of solids `a` and `b`.
    pub fn is_of(&self, a: &str, b: &str) -> bool {
        let [x, y] = &self.solids;
        (x == a && y == b) || (x == b && y == a)
    }

    /// Whether it is a joint of solid `name`.
    pub fn has(&self, name: &str) -> bool {
        self.solids.iter().any(|s| s == name)
    }
}

/// The joint `setup` gives solids `a` and `b` where they touch, if it gives them one.
pub fn joint(setup: &Setup, a: &str, b: &str) -> Option<Joint> {
    setup.solid_contacts.iter().find(|c| c.is_of(a, b)).map(|c| c.joint)
}

/// What a solid is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolidShape {
    /// The inside of a closed part: meshed for conduction, coupled to the fluid where the
    /// part's surfaces are walls of the fluid.
    Part { part: String },
    /// A thin wall on wall surfaces of the fluid ("Shell" in STAR-CCM+, "Shell conduction" or
    /// "wall thickness" in Fluent): heat goes through its thickness (m), from the fluid to the
    /// `outside` condition, not along it.
    ThinWall {
        surfaces: Vec<String>,
        thickness: f64,
        outside: SolidBc,
    },
}

/// A solid that conducts heat.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Solid {
    pub name: String,
    pub shape: SolidShape,
    /// Name of the material: a built-in one ([`library`]) or your own.
    pub material: String,
    /// The material's properties: from the library for a built-in material (automatic, with
    /// the table they come from), or your values, which are then locked. Left out: the
    /// library's (aluminium's for a material it does not have, until you give your own).
    #[serde(default = "unknown_material")]
    pub properties: Resolved<SolidProperties>,
    /// Heat made inside the solid; None: none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat_source: Option<HeatSource>,
    /// Temperature at the start, K; None: the physics' initial temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_temperature: Option<f64>,
    /// Conditions on surfaces that do not touch the fluid (a part only). Every other surface
    /// of the part exchanges heat with the fluid.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub boundaries: Vec<SolidBoundary>,
    /// The condition where a part's surfaces touch neither the fluid nor another solid (the
    /// underside of what stands on a floor, the outside of a pipe with the fluid inside it); None:
    /// no heat crosses there. Surfaces in `boundaries` have their own. A part only.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outside: Option<SolidBc>,
    /// Cell size of the solid's conduction mesh, m; None: automatic (twice the fluid mesh's
    /// cell on the part, at least four cells across the part, and less across its fins and other
    /// thin places).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_size: Option<f64>,
    #[serde(default)]
    pub provenance: Provenance,
}

named!(Solid);

impl Provenanced for Solid {
    fn provenance(&self) -> &Provenance {
        &self.provenance
    }
    fn provenance_mut(&mut self) -> &mut Provenance {
        &mut self.provenance
    }
}

/// The automatic properties of a built-in material, saying where they come from.
pub fn library_properties(material: &str) -> Option<Resolved<SolidProperties>> {
    let m = library_material(material)?;
    Some(Resolved::auto(
        m.properties,
        "solid.material_library",
        format!("the built-in values for {}: {}", m.name, m.source),
        vec![Input::new("material", m.name)],
    ))
}

/// The properties of a material the library does not have: aluminium's, automatic (so the
/// library's replace them when the material is a built-in one), until you give your own.
fn unknown_material() -> Resolved<SolidProperties> {
    Resolved::auto(
        library()[0].properties,
        "solid.material_unknown",
        "not a built-in material: aluminium's values until you give your own",
        vec![],
    )
}

impl Solid {
    /// The inside of `part`, made of the built-in `material` (aluminium, copper, steel, …).
    /// Unknown materials get aluminium's values, unlocked, until you give your own.
    pub fn part(name: &str, part: &str, material: &str) -> Solid {
        let properties = library_properties(material).unwrap_or_else(unknown_material);
        Solid {
            name: name.into(),
            shape: SolidShape::Part { part: part.into() },
            material: material.into(),
            properties,
            heat_source: None,
            initial_temperature: None,
            boundaries: vec![],
            outside: None,
            cell_size: None,
            provenance: Provenance::User,
        }
    }

    /// A thin wall of `thickness` (m) on `surfaces`, with convection at `coefficient`
    /// (W/(m²·K)) to `ambient` (K) on its outside.
    pub fn thin_wall(
        name: &str,
        surfaces: &[&str],
        thickness: f64,
        material: &str,
        outside: SolidBc,
    ) -> Solid {
        Solid {
            shape: SolidShape::ThinWall {
                surfaces: surfaces.iter().map(|s| s.to_string()).collect(),
                thickness,
                outside,
            },
            ..Solid::part(name, "", material)
        }
    }

    /// The part whose inside is this solid (None for a thin wall).
    pub fn part_name(&self) -> Option<&str> {
        match &self.shape {
            SolidShape::Part { part } => Some(part),
            SolidShape::ThinWall { .. } => None,
        }
    }

    /// Whether heat is made (or taken out) inside it.
    pub fn makes_heat(&self) -> bool {
        self.heat_source.is_some_and(|q| q.value() != 0.0)
    }

    /// Take the library's values again when the material is built in and the values are not
    /// locked.
    pub fn refresh(&mut self) {
        if let Some(p) = library_properties(&self.material) {
            self.properties.refresh(p);
        }
    }

    /// The solid's starting temperature, K, given the physics' one.
    pub fn start_temperature(&self, physics_initial: f64) -> f64 {
        self.initial_temperature.unwrap_or(physics_initial)
    }

    /// The condition on surface `surface` ("<part>/<surface>"), if it has one of its own
    /// (None: it exchanges heat with the fluid).
    pub fn condition_of(&self, surface: &str) -> Option<SolidBc> {
        self.boundaries
            .iter()
            .find(|b| b.surfaces.iter().any(|s| s == surface))
            .map(|b| b.condition)
    }

    /// Surfaces of the solid that exchange heat with the fluid: a part's surfaces without a
    /// condition of their own that are walls of the fluid (not its openings), or a thin wall's
    /// surfaces.
    pub fn interface_surfaces(&self, setup: &Setup) -> Vec<String> {
        match &self.shape {
            SolidShape::Part { part } => setup
                .parts
                .by_name(part)
                .map(|p| {
                    p.surfaces
                        .iter()
                        .map(|s| format!("{part}/{s}"))
                        .filter(|s| self.condition_of(s).is_none())
                        .filter(|s| setup.regions.get(0).and_then(|r| r.boundary_for(s)).is_none_or(|b| matches!(b.kind, BoundaryKind::Wall { .. })))
                        .collect()
                })
                .unwrap_or_default(),
            SolidShape::ThinWall { surfaces, .. } => surfaces.clone(),
        }
    }

    /// Smallest extent of the part's box is not known here; the time a solid of size
    /// `length` (m) takes to even out its temperature by conduction, L²/α, s.
    pub fn diffusion_time(&self, length: f64) -> f64 {
        length * length / self.properties.value.diffusivity().max(1e-300)
    }
}

/// Surfaces of all solids that exchange heat with the fluid, with the solid's name.
pub fn interface_surfaces(setup: &Setup) -> Vec<(String, String)> {
    setup
        .solids
        .iter()
        .flat_map(|s| {
            s.interface_surfaces(setup)
                .into_iter()
                .map(move |f| (s.name.clone(), f))
        })
        .collect()
}

/// Problems with the contacts between the solids, at the first solid of each.
fn contact_issues(setup: &Setup) -> Vec<Issue> {
    let mut v = vec![];
    for (i, c) in setup.solid_contacts.iter().enumerate() {
        let [a, b] = &c.solids;
        let node = NodePath::new(&["solids", a]);
        let part = |n: &str| setup.solids.by_name(n).is_some_and(|s| s.part_name().is_some());
        if let Some(n) = [a, b].into_iter().find(|n| !part(n)) {
            let why = if setup.solids.by_name(n).is_some() { "is a thin wall: only the insides of parts touch each other" } else { "does not exist" };
            v.push(
                Issue::error(node.clone(), format!("a contact is given for solids \"{a}\" and \"{b}\", and \"{n}\" {why}"))
                    .rule("solid.contact_unknown")
                    .fix("Remove the contact", "solid.contact", json!({"solids": c.solids, "contact": null})),
            );
        } else if a == b {
            v.push(
                Issue::error(node.clone(), format!("a contact is given for solid \"{a}\" with itself: name the two solids that touch"))
                    .rule("solid.contact_unknown")
                    .fix("Remove the contact", "solid.contact", json!({"solids": c.solids, "contact": null})),
            );
        } else if setup.solid_contacts[..i].iter().any(|x| x.is_of(a, b)) {
            v.push(Issue::error(node.clone(), format!("solids \"{a}\" and \"{b}\" have two contacts: keep one")).rule("solid.contact_twice"));
        }
        if let Some(p) = c.joint.problem() {
            v.push(Issue::error(node, format!("the contact between \"{a}\" and \"{b}\": {p}")).rule("solid.contact_value"));
        }
    }
    v
}

/// Problems with the solids, at tree nodes `solids/<name>`.
pub fn issues(setup: &Setup) -> Vec<Issue> {
    let mut v = contact_issues(setup);
    if setup.solids.is_empty() {
        return v;
    }
    let region = setup.regions.get(0);
    let phys = region.and_then(|r| setup.physics.by_name(&r.physics));
    let mut taken: Vec<(String, String)> = vec![];
    for s in setup.solids.iter() {
        let node = NodePath::new(&["solids", &s.name]);
        match &s.shape {
            SolidShape::Part { part } => match setup.parts.by_name(part) {
                None => v.push(Issue::error(node.clone(), format!("solid \"{}\" is the inside of part \"{part}\", which does not exist: pick one of the parts", s.name)).rule("solid.part_missing")),
                Some(p) => {
                    for b in &s.boundaries {
                        for f in &b.surfaces {
                            if !p.surfaces.iter().any(|x| format!("{part}/{x}") == *f) {
                                v.push(Issue::error(node.clone(), format!("solid \"{}\": surface \"{f}\" is not a surface of part \"{part}\"", s.name)).rule("solid.surface_unknown"));
                            }
                        }
                    }
                    if setup.bodies.iter().any(|b| b.free() && b.surfaces.iter().any(|f| f.starts_with(&format!("{part}/")))) {
                        v.push(Issue::error(node.clone(), format!("solid \"{}\" moves with a free body: conducting solids must stay where they are for now", s.name)).rule("solid.moving"));
                    }
                }
            },
            SolidShape::ThinWall { surfaces, thickness, outside } => {
                if !(thickness.is_finite() && *thickness > 0.0) {
                    v.push(Issue::error(node.clone(), "the wall thickness must be above zero (m)").rule("solid.thin_wall_thickness"));
                }
                if let Some(p) = outside.problem() {
                    v.push(Issue::error(node.clone(), format!("the outside of thin wall \"{}\": {p}", s.name)).rule("solid.boundary_value"));
                }
                let known = setup.named_surfaces();
                for f in surfaces {
                    if !known.contains(f) {
                        v.push(Issue::error(node.clone(), format!("thin wall \"{}\": there is no surface \"{f}\"", s.name)).rule("solid.surface_unknown"));
                    }
                }
                if surfaces.is_empty() {
                    v.push(Issue::error(node.clone(), format!("thin wall \"{}\" is on no surface: list the wall surfaces it covers", s.name)).rule("solid.thin_wall_surfaces"));
                }
            }
        }
        if let Some(p) = s.outside.and_then(|b| b.problem()) {
            v.push(Issue::error(node.clone(), format!("the outside of solid \"{}\": {p}", s.name)).rule("solid.boundary_value"));
        }
        if let Some(p) = s.properties.value.problem() {
            v.push(
                Issue::error(node.clone(), format!("solid \"{}\": {p}", s.name))
                    .rule("solid.properties"),
            );
        }
        if s.properties.is_auto() && library_material(&s.material).is_none() {
            v.push(
                Issue::error(node.clone(), format!("\"{}\" is not a built-in solid material: give its density, specific heat and conductivity, or pick aluminium, copper, steel, stainless steel, concrete, glass or PVC", s.material))
                    .rule("solid.material_unknown"),
            );
        }
        if s.initial_temperature
            .is_some_and(|t| !(t.is_finite() && t > 0.0))
        {
            v.push(
                Issue::error(
                    node.clone(),
                    "temperatures are in kelvin and must be above zero (20 °C is 293.15 K)",
                )
                .rule("solid.temperature"),
            );
        }
        if s.heat_source.is_some_and(|q| !q.value().is_finite()) {
            v.push(
                Issue::error(node.clone(), "the heat source must be a number (W/m³ or W)")
                    .rule("solid.heat_source"),
            );
        }
        if s.cell_size.is_some_and(|h| !(h.is_finite() && h > 0.0)) {
            v.push(
                Issue::error(
                    node.clone(),
                    "the solid's cell size must be above zero (m), or left automatic",
                )
                .rule("solid.cell_size"),
            );
        }
        for b in &s.boundaries {
            if let Some(p) = b.condition.problem() {
                v.push(
                    Issue::error(node.clone(), format!("solid \"{}\": {p}", s.name))
                        .rule("solid.boundary_value"),
                );
            }
        }
        // heat must be able to leave a steady solid: through the fluid or a boundary
        let interfaces = s.interface_surfaces(setup);
        let open = s.part_name().and_then(|p| setup.parts.by_name(p)).is_some_and(|p| p.surfaces.iter().any(|x| s.condition_of(&format!("{}/{x}", p.name)).is_none()));
        let out = !interfaces.is_empty()
            || s.boundaries.iter().any(|b| b.condition.lets_heat_out())
            || (open && s.outside.is_some_and(|b| b.lets_heat_out()))
            || matches!(&s.shape, SolidShape::ThinWall { outside, .. } if outside.lets_heat_out());
        if !out
            && phys.is_some_and(|p| p.time == Time::Steady)
            && matches!(s.shape, SolidShape::Part { .. })
        {
            v.push(
                Issue::error(node.clone(), format!("solid \"{}\" touches the fluid nowhere and every surface is adiabatic or a given heat flux: a steady run has no answer", s.name))
                    .rule("solid.no_way_out")
                    .hint("leave a surface without a condition (it then exchanges heat with the fluid), or give one a temperature or convection"),
            );
        }
        for f in interfaces {
            if let Some((other, _)) = taken.iter().find(|(_, x)| *x == f) {
                v.push(Issue::error(node.clone(), format!("surface \"{f}\" belongs to solids \"{other}\" and \"{}\": a surface can bound only one solid", s.name)).rule("solid.surface_twice"));
            }
            taken.push((s.name.clone(), f));
        }
    }
    match phys {
        Some(p) if p.energy.is_none() => v.push(
            Issue::error(NodePath::new(&["solids"]), format!("solids conduct heat, but physics \"{}\" has no heat: switch the energy equation on", p.name))
                .rule("solid.needs_energy")
                .fix("Switch heat on", "energy.set", json!({"physics": p.name, "energy": crate::thermal::Energy::at(293.15)})),
        ),
        Some(p) if matches!(p.phases, Phases::FreeSurface { .. }) => v.push(
            Issue::error(NodePath::new(&["solids"]), "conducting solids are not available with a free surface yet: the two-phase solver's heat does not reach solids").rule("solid.free_surface"),
        ),
        _ => {}
    }
    // the Eulerian solver does not carry heat to solids: the run stops at them. Without this rule
    // solid.needs_energy and eulerian.energy send each other's fix round in a circle (solids need
    // heat, the Eulerian model has none) and nothing says that the two do not go together.
    if let Some(p) = phys.filter(|p| p.eulerian.is_some()) {
        v.push(
            Issue::error(NodePath::new(&["solids"]), format!("conducting solids are not available with the Eulerian multiphase model yet: physics \"{}\" has it on, and the run stops", p.name))
                .rule("solid.eulerian")
                .fix("Switch the Eulerian model off", "eulerian.set", json!({"physics": p.name, "eulerian": null}))
                .hint("Or delete the solids (setup.delete): the Eulerian model runs the flow of its phases without them."),
        );
    }
    // a fluid boundary's own heat condition on a coupled surface is replaced by the interface
    if let Some(r) = region {
        let coupled = interface_surfaces(setup);
        for b in r.boundaries.iter().filter(|b| b.thermal.is_some()) {
            if let Some((solid, f)) = coupled.iter().find(|(_, f)| b.surfaces.contains(f)) {
                v.push(
                    Issue::warning(NodePath::new(&["regions", &r.name, &b.name]), format!("boundary \"{}\" has a heat condition on \"{f}\", which exchanges heat with solid \"{solid}\": the interface sets the wall temperature there, so the condition is ignored", b.name))
                        .rule("solid.boundary_thermal_ignored")
                        .fix("Remove the heat condition", "boundary.thermal", json!({"region": r.name, "name": b.name, "thermal": null})),
                );
            }
        }
    }
    v
}

/// Check a solid before it goes into the setup.
fn check(s: &Solid) -> Result<(), String> {
    if s.name.trim().is_empty() {
        return Err("give the solid a name".into());
    }
    if let Some(p) = s.properties.value.problem() {
        return Err(p);
    }
    if let Some(t) = s.initial_temperature {
        if !(t.is_finite() && t > 0.0) {
            return Err(
                "temperatures are in kelvin and must be above zero (20 °C is 293.15 K)".into(),
            );
        }
    }
    for b in &s.boundaries {
        if let Some(p) = b.condition.problem() {
            return Err(p);
        }
    }
    if let Some(p) = s.outside.and_then(|b| b.problem()) {
        return Err(p);
    }
    if let SolidShape::ThinWall {
        thickness, outside, ..
    } = &s.shape
    {
        if s.outside.is_some() {
            return Err("a thin wall has its outside condition in its shape: {\"shape\": {\"type\": \"thin_wall\", …, \"outside\": …}}, or use solid.outside".into());
        }
        if !(thickness.is_finite() && *thickness > 0.0) {
            return Err("the wall thickness must be above zero (m)".into());
        }
        if let Some(p) = outside.problem() {
            return Err(p);
        }
    }
    Ok(())
}

fn find<'a>(setup: &'a mut Setup, name: &str) -> Result<&'a mut Solid, String> {
    let i = setup
        .solids
        .find(name)
        .ok_or_else(|| format!("no solid named \"{name}\""))?;
    Ok(setup.solids.get_mut(i).expect("found above"))
}

/// `solid.add`: add a solid (its properties from the library when its material is built in and
/// it gives none of its own).
pub fn add(setup: &mut Setup, mut s: Solid) -> Result<NodePath, String> {
    check(&s)?;
    if s.properties.is_auto() {
        s.refresh();
    }
    let i = setup.solids.add(s);
    Ok(NodePath::new(&[
        "solids",
        setup.solids.get(i).expect("just added").name.as_str(),
    ]))
}

/// `solid.set`: replace a solid with a changed one (same name).
pub fn set(setup: &mut Setup, mut s: Solid) -> Result<NodePath, String> {
    check(&s)?;
    let old = find(setup, &s.name)?;
    let mut p = old.provenance.clone();
    p.touch();
    s.provenance = p;
    if s.properties.is_auto() {
        s.refresh();
    }
    let name = s.name.clone();
    *old = s;
    Ok(NodePath::new(&["solids", &name]))
}

/// `solid.material`: change a solid's material; `properties` gives your own values (locked),
/// None takes the library's for a built-in material.
pub fn set_material(
    setup: &mut Setup,
    name: &str,
    material: &str,
    properties: Option<SolidProperties>,
) -> Result<NodePath, String> {
    if let Some(p) = properties.and_then(|p| p.problem()) {
        return Err(p);
    }
    let s = find(setup, name)?;
    match properties {
        Some(p) => s.properties = Resolved::user(p),
        None => match library_properties(material) {
            Some(p) => s.properties = p,
            None => return Err(format!("\"{material}\" is not a built-in solid material: give its properties (density, specific heat, conductivity)")),
        },
    }
    s.material = material.trim().to_string();
    s.provenance.touch();
    Ok(NodePath::new(&["solids", name]))
}

/// `solid.heat_source`: set or remove a solid's heat source.
pub fn set_heat_source(
    setup: &mut Setup,
    name: &str,
    heat_source: Option<HeatSource>,
) -> Result<NodePath, String> {
    if heat_source.is_some_and(|q| !q.value().is_finite()) {
        return Err("the heat source must be a number (W/m³ or W)".into());
    }
    let s = find(setup, name)?;
    s.heat_source = heat_source;
    s.provenance.touch();
    Ok(NodePath::new(&["solids", name]))
}

/// `solid.boundary`: give surfaces of a solid part a condition of their own (they then no
/// longer exchange heat with the fluid), or, with None, couple them to the fluid again.
pub fn set_boundary(
    setup: &mut Setup,
    name: &str,
    surfaces: Vec<String>,
    condition: Option<SolidBc>,
) -> Result<NodePath, String> {
    if let Some(p) = condition.and_then(|c| c.problem()) {
        return Err(p);
    }
    let s = find(setup, name)?;
    if s.part_name().is_none() {
        return Err("a thin wall has one outside condition: change it with solid.set".into());
    }
    for b in s.boundaries.iter_mut() {
        b.surfaces.retain(|f| !surfaces.contains(f));
    }
    s.boundaries.retain(|b| !b.surfaces.is_empty());
    if let Some(c) = condition {
        s.boundaries.push(SolidBoundary {
            surfaces,
            condition: c,
        });
    }
    s.provenance.touch();
    Ok(NodePath::new(&["solids", name]))
}

/// `solid.outside`: the condition where a solid part touches neither the fluid nor another solid, or
/// a thin wall's outside condition; None: no heat crosses there.
pub fn set_outside(
    setup: &mut Setup,
    name: &str,
    condition: Option<SolidBc>,
) -> Result<NodePath, String> {
    if let Some(p) = condition.and_then(|c| c.problem()) {
        return Err(p);
    }
    let s = find(setup, name)?;
    match &mut s.shape {
        SolidShape::Part { .. } => s.outside = condition,
        SolidShape::ThinWall { outside, .. } => *outside = condition.unwrap_or(SolidBc::Adiabatic),
    }
    s.provenance.touch();
    Ok(NodePath::new(&["solids", name]))
}

/// `solid.contact`: the joint between two solids where they touch; None: as if they were one piece,
/// with nothing said about it.
pub fn set_contact(
    setup: &mut Setup,
    solids: [String; 2],
    joint: Option<Joint>,
) -> Result<NodePath, String> {
    if let Some(p) = joint.and_then(|j| j.problem()) {
        return Err(p);
    }
    let [a, b] = &solids;
    if joint.is_some() {
        for n in [a, b] {
            let s = setup
                .solids
                .by_name(n)
                .ok_or_else(|| format!("no solid named \"{n}\""))?;
            if s.part_name().is_none() {
                return Err(format!("\"{n}\" is a thin wall: only the insides of parts touch each other"));
            }
        }
        if a == b {
            return Err("name two different solids".into());
        }
    } else if !setup.solid_contacts.iter().any(|c| c.is_of(a, b)) {
        return Err(format!("solids \"{a}\" and \"{b}\" have no contact of their own to remove"));
    }
    let node = NodePath::new(&["solids", a]);
    let at = setup.solid_contacts.iter().position(|c| c.is_of(a, b));
    match (joint, at) {
        (Some(j), Some(i)) => setup.solid_contacts[i].joint = j,
        (Some(joint), None) => setup.solid_contacts.push(SolidContact { solids, joint }),
        (None, _) => {
            let (a, b) = (a.clone(), b.clone());
            setup.solid_contacts.retain(|c| !c.is_of(&a, &b));
        }
    }
    Ok(node)
}

/// Let the contacts follow solid `name` to its new name, or go with it when it is deleted.
pub fn contacts_follow(setup: &mut Setup, name: &str, new: Option<&str>) {
    match new {
        Some(new) => {
            for n in setup.solid_contacts.iter_mut().flat_map(|c| c.solids.iter_mut()).filter(|n| *n == name) {
                *n = new.to_string();
            }
        }
        None => setup.solid_contacts.retain(|c| !c.has(name)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::SetupEdit;

    #[test]
    fn library_and_spellings() {
        assert_eq!(
            library_material("aluminum")
                .unwrap()
                .properties
                .conductivity,
            237.0
        );
        assert_eq!(
            library_material("Stainless Steel")
                .unwrap()
                .properties
                .conductivity,
            14.9
        );
        assert!(library_material("unobtainium").is_none());
        for m in library() {
            assert!(m.properties.problem().is_none(), "{}", m.name);
        }
        // copper: α = k / (ρ c_p) = 1.17e-4 m²/s (Incropera Table A.1)
        let cu = library_material("copper").unwrap().properties;
        assert!((cu.diffusivity() / 1.17e-4 - 1.0).abs() < 0.01);
    }

    #[test]
    fn a_solid_needs_only_its_material_name() {
        // without properties a built-in material takes the library's, automatic; another
        // material takes aluminium's until you give your own, and is flagged
        let mut setup = Setup::default();
        for (name, material) in [("Fin", "Copper"), ("Slab", "Granite")] {
            let s: Solid = serde_json::from_value(json!({
                "name": name,
                "shape": {"type": "part", "part": name},
                "material": material,
            }))
            .unwrap();
            assert!(s.properties.is_auto() && !s.properties.locked);
            setup.apply(SetupEdit::AddSolid { solid: s }).unwrap();
        }
        let fin = setup.solids.by_name("Fin").unwrap();
        assert_eq!(fin.properties.value.conductivity, 401.0);
        let slab = setup.solids.by_name("Slab").unwrap();
        assert_eq!(slab.properties.value.conductivity, 237.0);
        assert!(setup
            .issues()
            .iter()
            .any(|i| i.rule == "solid.material_unknown"));
    }

    #[test]
    fn solids_read_with_defaults_and_report_problems() {
        let s: Solid = serde_json::from_value(json!({
            "name": "Chip",
            "shape": {"type": "part", "part": "Chip"},
            "material": "Copper",
            "properties": {"density": 8933.0, "specific_heat": 385.0, "conductivity": 401.0},
        }))
        .unwrap();
        // values given bare are the user's and locked
        assert!(s.properties.locked);
        assert!(s.boundaries.is_empty() && s.heat_source.is_none());
        let mut setup = Setup::default();
        assert!(setup
            .apply(SetupEdit::AddSolid { solid: s.clone() })
            .is_ok());
        let rules: Vec<String> = setup.issues().iter().map(|i| i.rule.clone()).collect();
        assert!(rules.iter().any(|r| r == "solid.part_missing"), "{rules:?}");
        // a heat source and a boundary through their commands
        setup
            .apply(SetupEdit::SetSolidHeatSource {
                name: "Chip".into(),
                heat_source: Some(HeatSource::Total { value: 5.0 }),
            })
            .unwrap();
        assert_eq!(
            setup.solids.by_name("Chip").unwrap().heat_source,
            Some(HeatSource::Total { value: 5.0 })
        );
        assert!(setup
            .apply(SetupEdit::SetSolidBoundary {
                name: "Chip".into(),
                surfaces: vec!["Chip/surface".into()],
                condition: Some(SolidBc::Temperature { value: -3.0 })
            })
            .is_err());
        setup
            .apply(SetupEdit::SetSolidMaterial {
                name: "Chip".into(),
                material: "Aluminium".into(),
                properties: None,
            })
            .unwrap();
        let s = setup.solids.by_name("Chip").unwrap();
        assert!(s.properties.is_auto() && s.properties.value.conductivity == 237.0);
        assert!(setup
            .apply(SetupEdit::SetSolidMaterial {
                name: "Chip".into(),
                material: "Wood".into(),
                properties: None
            })
            .is_err());
        let back: Setup = serde_json::from_str(&serde_json::to_string(&setup).unwrap()).unwrap();
        assert_eq!(back.solids, setup.solids);
        // old case files have no solids, and a setup without any writes none
        let empty: Setup = serde_json::from_str("{}").unwrap();
        assert!(empty.solids.is_empty());
        assert!(!serde_json::to_string(&empty).unwrap().contains("solids"));
    }

    fn chip_and_board() -> Setup {
        let mut setup: Setup = serde_json::from_value(json!({
            "parts": [
                {"name": "Chip", "file": "chip.stl", "scale": 1.0, "surfaces": ["top", "under"]},
                {"name": "Board", "file": "board.stl", "scale": 1.0, "surfaces": ["top", "under"]}]
        }))
        .unwrap();
        for name in ["Chip", "Board"] {
            setup.apply(SetupEdit::AddSolid { solid: Solid::part(name, name, "Copper") }).unwrap();
        }
        setup
    }

    fn contact_rules(setup: &Setup) -> Vec<String> {
        setup.issues().into_iter().map(|i| i.rule).filter(|r| r.starts_with("solid.contact")).collect()
    }

    #[test]
    fn two_solids_get_the_joint_where_they_touch_and_it_follows_their_names() {
        let mut setup = chip_and_board();
        let both = |a: &str, b: &str| [a.to_string(), b.to_string()];
        assert_eq!(joint(&setup, "Chip", "Board"), None);
        // thermal paste, 0.1 mm of 5 W/(m·K): t/k = 2e-5 m²·K/W
        let paste = Joint::Layer { thickness: 1e-4, conductivity: 5.0 };
        setup.apply(SetupEdit::SetSolidContact { solids: both("Chip", "Board"), contact: Some(paste) }).unwrap();
        assert!((joint(&setup, "Board", "Chip").unwrap().resistance() - 2e-5).abs() < 1e-18);
        // the same two named the other way round: the joint is replaced, not doubled
        setup.apply(SetupEdit::SetSolidContact { solids: both("Board", "Chip"), contact: Some(Joint::Resistance { value: 1e-4 }) }).unwrap();
        assert_eq!(setup.solid_contacts.len(), 1);
        assert_eq!(joint(&setup, "Chip", "Board"), Some(Joint::Resistance { value: 1e-4 }));
        assert!(contact_rules(&setup).is_empty());
        // the case file: one [[solid_contacts]] with its numbers beside the names
        let text = serde_json::to_value(&setup).unwrap();
        assert_eq!(text["solid_contacts"], json!([{"solids": ["Chip", "Board"], "type": "resistance", "value": 1e-4}]));
        let back: Setup = serde_json::from_value(text).unwrap();
        assert_eq!(back.solid_contacts, setup.solid_contacts);
        // a new name goes along, and the joint goes with either solid
        contacts_follow(&mut setup, "Chip", Some("CPU"));
        assert_eq!(setup.solid_contacts[0].solids, both("CPU", "Board"));
        contacts_follow(&mut setup, "CPU", Some("Chip"));
        let mut without = setup.clone();
        without.apply(SetupEdit::Delete { kind: crate::setup::SetupKind::Solid, name: "Board".into(), region: None }).unwrap();
        assert!(without.solid_contacts.is_empty());
        // taken away again, and not twice
        setup.apply(SetupEdit::SetSolidContact { solids: both("Board", "Chip"), contact: None }).unwrap();
        assert!(setup.solid_contacts.is_empty() && !serde_json::to_string(&setup).unwrap().contains("solid_contacts"));
        assert!(setup.apply(SetupEdit::SetSolidContact { solids: both("Board", "Chip"), contact: None }).is_err());
        // no heat crosses an insulating joint; two solids in perfect contact have none
        assert_eq!((Joint::Perfect.resistance(), Joint::Insulated.resistance()), (0.0, f64::INFINITY));
    }

    #[test]
    fn a_joint_needs_two_solid_parts_and_numbers_that_hold() {
        let mut setup = chip_and_board();
        setup
            .apply(SetupEdit::AddSolid {
                solid: serde_json::from_value(json!({"name": "Pane", "material": "Glass",
                    "shape": {"type": "thin_wall", "surfaces": ["ground"], "thickness": 0.004, "outside": {"type": "adiabatic"}}})).unwrap(),
            })
            .unwrap();
        let mut set = |a: &str, b: &str, joint: Joint| setup.apply(SetupEdit::SetSolidContact { solids: [a.into(), b.into()], contact: Some(joint) });
        for (a, b, joint, why) in [
            ("Chip", "Lid", Joint::Perfect, "no solid named \"Lid\""),
            ("Chip", "Pane", Joint::Perfect, "thin wall"),
            ("Chip", "Chip", Joint::Perfect, "two different solids"),
            ("Chip", "Board", Joint::Resistance { value: -1.0 }, "zero or more"),
            ("Chip", "Board", Joint::Layer { thickness: 1e-3, conductivity: 0.0 }, "above zero"),
            ("Chip", "Board", Joint::Layer { thickness: f64::NAN, conductivity: 1.0 }, "zero or more"),
        ] {
            let e = set(a, b, joint).unwrap_err();
            assert!(e.contains(why), "{e}");
        }
        assert!(setup.solid_contacts.is_empty());
        // what the commands refuse is said of a case file written by hand
        let c = |a: &str, b: &str, joint: Joint| SolidContact { solids: [a.into(), b.into()], joint };
        setup.solid_contacts = vec![
            c("Chip", "Board", Joint::Resistance { value: f64::INFINITY }),
            c("Board", "Chip", Joint::Perfect),
            c("Board", "Lid", Joint::Perfect),
            c("Pane", "Board", Joint::Perfect),
            c("Board", "Board", Joint::Perfect),
        ];
        assert_eq!(contact_rules(&setup), ["solid.contact_value", "solid.contact_twice", "solid.contact_unknown", "solid.contact_unknown", "solid.contact_unknown"]);
        // and the fix takes the contact away
        let fix = setup.issues().into_iter().find(|i| i.message.contains("\"Lid\" does not exist")).and_then(|i| i.fix).unwrap();
        assert_eq!((fix.command.as_str(), &fix.params), ("solid.contact", &json!({"solids": ["Board", "Lid"], "contact": null})));
        setup.apply(SetupEdit::SetSolidContact { solids: ["Board".into(), "Lid".into()], contact: None }).unwrap();
        assert_eq!(contact_rules(&setup).len(), 4);
    }

    #[test]
    fn the_outside_of_a_solid_has_a_condition_of_its_own() {
        let mut setup = chip_and_board();
        let air = SolidBc::Convection { coefficient: 10.0, ambient: 293.15 };
        setup.apply(SetupEdit::SetSolidOutside { name: "Board".into(), condition: Some(air) }).unwrap();
        assert_eq!(setup.solids.by_name("Board").unwrap().outside, Some(air));
        assert!(setup.apply(SetupEdit::SetSolidOutside { name: "Board".into(), condition: Some(SolidBc::Temperature { value: 0.0 }) }).is_err());
        assert!(setup.apply(SetupEdit::SetSolidOutside { name: "Lid".into(), condition: None }).is_err());
        setup.apply(SetupEdit::SetSolidOutside { name: "Board".into(), condition: None }).unwrap();
        assert!(!serde_json::to_string(&setup.solids.by_name("Board").unwrap()).unwrap().contains("outside"));
        // a thin wall keeps it in its shape
        let pane = json!({"name": "Pane", "material": "Glass", "shape": {"type": "thin_wall", "surfaces": ["ground"], "thickness": 0.004, "outside": {"type": "adiabatic"}}});
        let mut twice: Solid = serde_json::from_value(pane.clone()).unwrap();
        twice.outside = Some(air);
        assert!(setup.apply(SetupEdit::AddSolid { solid: twice }).unwrap_err().contains("solid.outside"));
        setup.apply(SetupEdit::AddSolid { solid: serde_json::from_value(pane).unwrap() }).unwrap();
        let outside = |s: &Setup| match &s.solids.by_name("Pane").unwrap().shape {
            SolidShape::ThinWall { outside, .. } => *outside,
            _ => unreachable!(),
        };
        setup.apply(SetupEdit::SetSolidOutside { name: "Pane".into(), condition: Some(air) }).unwrap();
        assert_eq!(outside(&setup), air);
        setup.apply(SetupEdit::SetSolidOutside { name: "Pane".into(), condition: None }).unwrap();
        assert_eq!(outside(&setup), SolidBc::Adiabatic);
    }
}
