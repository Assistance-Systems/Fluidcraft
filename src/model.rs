// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case's general run model ([`fluidcraft_case::setup`]) and the templates that build it.
//!
//! The wind tunnel is one template: its inputs are the `[tunnel]` settings (part, unit, speed,
//! fluid). Whenever they change, [`Case::sync_setup`] rebuilds the setup objects the template
//! made and nobody touched; objects the user changed are kept and reported as conflicts. When
//! only the tunnel's parts change, the setup's parts and the surfaces of its boundaries follow
//! them, and nothing else is made again.

use crate::case::{
    automatic_criteria, converged_default, limits_run, Basis, Case, Kind, MeshKind, MeshSpec, MeshSurface, Monitor, Normalisation, PolySource, RansModel, Report, ReportKind,
    RunKind, SolverMethod, SolverSpec, StopCriterion, StopKind, TimeScheme,
};
use crate::reports::SurfaceStat;
use crate::solver::Face;
use crate::tunnel::{TunnelFaces, TunnelOpts};
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::provenance::Provenance;
use fluidcraft_case::setup::templates::{self, Lifeboat};
use fluidcraft_case::rotation::WallMotion;
use fluidcraft_case::setup::{Boundary, BoundaryKind, Choice, Continuum, Domain, Inflow, Initial, InletGiven, Material, Part as SetupPart, Phases, Region, Setup, DOMAIN_SURFACES};
use fluidcraft_case::units::Quantity;
use fluidcraft_case::wind::Land;
use serde::{Deserialize, Serialize};

/// What a case has from the mesh it runs on, as it was before that mesh changed
/// ([`Case::before_the_mesh_changes`]).
#[derive(Clone, Copy, Debug)]
pub struct MeshBefore {
    /// The [`Case::standard_directions`] of the force reports.
    directions: [[f64; 3]; 3],
    run: RunKind,
    /// The fidelity that gave a steady run its length.
    level: Option<crate::preflight::Level>,
}

/// `names` in a sentence: "a", "b" and "c".
pub(crate) fn listed(names: &[String]) -> String {
    match names.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} and {last}", rest.join(", ")),
        _ => names.concat(),
    }
}

/// The inlet that sets a wind tunnel's free stream ([`Region::main_inlet`]).
pub fn main_inlet(r: &Region) -> Option<&Boundary> {
    r.main_inlet()
}

/// A remembered value that is not part of what it is kept in: two cases equal but for it are
/// equal.
#[derive(Clone, Copy, Debug)]
pub struct Memo<T>(pub Option<T>);

impl<T> Default for Memo<T> {
    fn default() -> Memo<T> {
        Memo(None)
    }
}

impl<T> PartialEq for Memo<T> {
    fn eq(&self, _: &Memo<T>) -> bool {
        true
    }
}

/// The speed and the unit direction of an inlet (+X when it has none): the direction given, or
/// with the flow normal to the boundary the normal into the tunnel of the face it is on
/// ([`Boundary::inflow_direction`]).
pub(crate) fn inlet_velocity(b: &Boundary) -> Option<(f64, [f64; 3])> {
    match b.kind {
        BoundaryKind::Inlet { speed, .. } => Some((speed, b.inflow_direction().unwrap_or([1.0, 0.0, 0.0]))),
        _ => None,
    }
}

/// What the lattice solver cannot do with a boundary of a wind tunnel: its name, why, and
/// whether the run is blocked (else it runs with what is said).
pub fn lbm_boundary_problems(r: &Region) -> Vec<(String, String, bool)> {
    let mut v = vec![];
    for b in r.boundaries.iter() {
        let on_part = b.surfaces.iter().any(|s| !s.starts_with("domain/"));
        let on_side = b.surfaces.iter().any(|s| s.starts_with("domain/"));
        let word = match b.kind {
            BoundaryKind::CalmSea { .. } => Some("a calm sea needs a free surface"),
            BoundaryKind::WaveInlet => Some("a wave inlet needs a free surface"),
            BoundaryKind::FreeStream { .. } => Some("a compressible free stream needs an ideal gas"),
            // (a part's surface lets out what it is told to: crate::carried)
            BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } if on_side => Some("a flow-rate inlet on a side of the domain needs the finite-volume solver (use a velocity inlet)"),
            BoundaryKind::TotalPressureInlet { .. } if on_side && b.kind.draws_from_rest() => Some("a total-pressure inlet needs the finite-volume solver (use an outlet: what comes in through one comes from rest here)"),
            BoundaryKind::TotalPressureInlet { .. } => Some("a total-pressure inlet needs the finite-volume solver (use a velocity inlet)"),
            BoundaryKind::Outflow { .. } => Some("a flow-split outlet needs the finite-volume solver"),
            _ => None,
        };
        if let Some(w) = word {
            v.push((b.name.clone(), format!("Boundary \"{}\": {w}, which the lattice Boltzmann solver does not have", b.name), true));
            continue;
        }
        if on_part {
            let what = match b.kind {
                BoundaryKind::Outlet { .. } if b.target_mass_flow.is_none() => Some("an outlet; the lattice Boltzmann solver needs to know how much goes out there: give it a target mass flow"),
                BoundaryKind::Wall { slip: true } => Some("a slip wall; the lattice Boltzmann solver has them only on the sides of the domain"),
                BoundaryKind::Symmetry => Some("a symmetry plane; the lattice Boltzmann solver has them only on the sides of the domain"),
                _ => None,
            };
            if let Some(w) = what {
                v.push((b.name.clone(), format!("Boundary \"{}\" makes a part's surface {w}", b.name), true));
            }
        }
        if b.profile.is_some() && matches!(b.kind, BoundaryKind::Inlet { .. }) {
            v.push((b.name.clone(), format!("Inlet \"{}\" takes its velocity from a profile file; the lattice Boltzmann solver lets the flow in at the inlet's one speed", b.name), false));
        }
        if on_side && matches!(b.kind, BoundaryKind::Outlet { .. }) && (!b.backflow.is_default() || b.target_mass_flow.is_some()) {
            v.push((b.name.clone(), format!("Outlet \"{}\": the lattice Boltzmann solver has no backflow setting or target mass flow; it runs as a plain pressure outlet", b.name), false));
        }
        if let Some(m @ WallMotion::WithZone { .. }) = &b.motion {
            v.push((b.name.clone(), format!("Boundary \"{}\" {}; the lattice Boltzmann solver has no rotating zones (use the finite-volume solver)", b.name, m.describe()), true));
        }
    }
    v
}

/// The rough ground under the main inlet's wind, which the lattice solver, having no rough
/// wall, takes no friction off: the wind's profile is in balance over its own ground, the
/// friction and the turbulence that feeds it cancelling, and the solver computes neither.
pub(crate) fn frictionless_ground(r: &Region) -> Option<&Boundary> {
    main_inlet(r)?.wind?;
    r.boundaries.iter().find(|b| b.surfaces.iter().any(|s| s == "domain/z-") && matches!(b.kind, BoundaryKind::Wall { slip: false }) && b.roughness.is_some())
}

/// The templates FluidCraft has, with what they are for.
pub fn template_list() -> Vec<(&'static str, &'static str)> {
    vec![
        ("wind_tunnel", "A part in a wind or water tunnel: forces, drag and lift at a steady speed. Inputs: part file, unit, speed, fluid."),
        ("internal_flow", "The flow through a pipe, a duct, a valve or a tank, and the pressure drop it takes. Inputs: part file, unit, speed at the inlet, fluid."),
        (
            "wind_on_building",
            "The wind on a building, a mast or anything else that stands on the ground: the force on it, the pressure on its walls and the wind around it. Inputs: part file, unit, wind speed, where the wind comes from, terrain.",
        ),
        ("wind_comfort", "The wind round buildings, and how often it blows too hard for people on foot there (NEN 8100, Lawson). Inputs: the buildings (a map file or a model), the terrain, the wind of the place."),
        (
            "hot_part",
            "A part that makes heat, cooled by air or water that flows past it or stands still: how hot it gets. Inputs: part file, unit, material, heat, speed, temperature, fluid.",
        ),
        (
            "free_fall_lifeboat",
            "A free-fall lifeboat dropped from its rail into calm water: free surface, gravity and a body free to move. Inputs: hull file, mass, CG, inertia, drop height, rail exit speed and angle.",
        ),
    ]
}

/// Inputs of a template.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "template", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum TemplateInputs {
    /// A part in a wind or water tunnel. Inputs left out keep their defaults; change them
    /// later with case.set and geometry.import.
    WindTunnel(WindTunnel),
    /// The flow inside a part: a pipe, a duct, a valve or a tank. Every opening of the part gets a
    /// lid; the first from low to high x is the inlet, the others are outlets.
    InternalFlow(InternalFlow),
    /// The wind on a building: a wind that grows with the height over ground as rough as the terrain
    /// is, and room around the building for it. The building is turned so that the wind runs along +X.
    WindOnBuilding(WindOnBuilding),
    /// A part that makes heat in a stream of air or water: the part conducts it, the flow takes it
    /// away, and the run goes on until the part's highest temperature has settled.
    HotPart(HotPart),
    /// The wind round buildings, and how often it blows too hard for people on foot there. The
    /// tunnel is made ready for them, and the wind is run from every direction.
    WindComfort(WindRoundBuildings),
    FreeFallLifeboat(Lifeboat),
}

/// The inputs of the template for the wind comfort round buildings.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindRoundBuildings {
    /// The buildings at full size: a map file (an OpenStreetMap reply from the Overpass API with
    /// `out geom`, or GeoJSON), or a model of them, an STL, 3MF or STEP file with z up and y to
    /// the north.
    pub buildings: std::path::PathBuf,
    /// Factor from an STL file's units to metres (metres when left out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<f64>,
    /// The land round them, which the wind comes in over: `sea`, `open`, `farmland`, `suburb`
    /// (when left out) or `city`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub land: Option<Land>,
    /// How fine the cells are where people walk, and how long each direction runs: `draft` (a first
    /// look, when left out), `standard` or `final`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub level: Option<crate::preflight::Level>,
    /// The wind of the place: a CSV file of measured hours with the wind's speed and the direction
    /// it comes from, as seklima.met.no, KNMI and Open-Meteo give them. Read it later
    /// (`wind_comfort.climate`) when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weather: Option<std::path::PathBuf>,
}

impl WindRoundBuildings {
    /// Whether the buildings are a map's, and not a model.
    pub fn from_a_map(&self) -> bool {
        crate::buildings::is_map(&self.buildings)
    }

    /// The buildings as a part on the ground of a tunnel: what the case is until the tunnel is made
    /// ready for them. Those of a map come in after.
    pub fn tunnel(&self) -> WindTunnel {
        let model = !self.from_a_map();
        WindTunnel { part: model.then(|| self.buildings.clone()), scale: model.then(|| self.scale.unwrap_or(1.0)), speed: None, fluid: None, ground: Some(true) }
    }
}

/// The inputs of the template for the flow inside a part.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InternalFlow {
    /// The part the fluid is inside, drawn with its walls, or the fluid itself as a closed part: an
    /// STL file, or a 3MF or STEP file, which carries its own unit (a STEP file is read by
    /// SolidCraft, when that is installed).
    pub part: std::path::PathBuf,
    /// Factor from an STL file's units to metres (0.001 for millimetres); when left out, a part
    /// larger than 20 units is taken to be in millimetres.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<f64>,
    /// Speed at the inlet, m/s ([`InternalFlow::SPEED`] when neither it nor a flow is given).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub speed: Option<f64>,
    /// How much comes in at the inlet, m³/s, instead of its speed: 0.002 for 120 litres a minute.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow: Option<f64>,
    /// How much comes in at the inlet, kg/s, instead of its speed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_flow: Option<f64>,
    /// The fluid, a material of the library: "Water" (when left out), "Sea water" or "Air".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluid: Option<String>,
}

impl InternalFlow {
    /// The speed (m/s) and the fluid of a pipe when they are left out.
    pub const SPEED: f64 = 1.0;
    pub const FLUID: &'static str = "Water";

    /// The part, its speed and its fluid as a tunnel's: what the case is until the fluid goes
    /// inside the part.
    pub fn tunnel(&self) -> WindTunnel {
        WindTunnel {
            part: Some(self.part.clone()),
            scale: self.scale,
            speed: Some(self.speed.unwrap_or(Self::SPEED)),
            fluid: Some(self.fluid.clone().unwrap_or_else(|| Self::FLUID.into())),
            ground: None,
        }
    }
}

/// The inputs of the template for the wind on a building.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindOnBuilding {
    /// The building as it stands, its height along Z: an STL file, or a 3MF or STEP file, which
    /// carries its own unit (a STEP file is read by SolidCraft, when that is installed). Its lowest
    /// point is on the ground.
    pub part: std::path::PathBuf,
    /// Factor from an STL file's units to metres (0.001 for millimetres); when left out, a building
    /// larger than 1000 units is taken to be in millimetres.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<f64>,
    /// Wind speed 10 m above the ground where the building stands, m/s ([`WindOnBuilding::SPEED`]
    /// when left out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub speed: Option<f64>,
    /// Where the wind comes from, degrees clockwise from north, with north along the drawing's +Y:
    /// 0 is the north, 90 the east (+X), 180 the south and 270 the west ([`WindOnBuilding::WEST`],
    /// when left out), whose wind runs along the drawing's +X.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wind_from: Option<f64>,
    /// The land the wind comes in over: `sea`, `open`, `farmland` (when left out), `suburb` or `city`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub land: Option<Land>,
}

impl WindOnBuilding {
    /// The wind 10 m above the ground when it is left out, m/s: a fresh breeze.
    pub const SPEED: f64 = 10.0;
    /// A wind from the west, degrees: along the drawing's +X.
    pub const WEST: f64 = 270.0;
    /// The largest size, in the file's units, of a building in metres: a larger one is taken to be in
    /// millimetres (no building is a kilometre high; a shed in millimetres is larger than 1000).
    pub const LARGEST: f64 = 1000.0;
    /// The land around the building when it is left out.
    pub const LAND: Land = Land::Farmland;

    /// The tunnel the case starts as, before it has the building and the ground.
    pub fn tunnel(&self) -> WindTunnel {
        WindTunnel { speed: Some(self.speed.unwrap_or(Self::SPEED)), ..WindTunnel::default() }
    }

    /// The room around a building of `size` (m along X, the wind's way, Y and Z), in part lengths:
    /// 5 heights before it, to its sides and over it and 15 behind it (COST Action 732, Franke et al.
    /// 2007), and at least the room any part on the ground gets ([`fluidcraft_case::room::needed`]).
    /// Each is rounded up to a tenth.
    pub fn domain(size: [f64; 3]) -> fluidcraft_case::setup::Domain {
        let l = fluidcraft_case::setup::part_length(size);
        let size = size.map(|s| s / l);
        let near = (5.0 * size[2]).max(2.0);
        let sides = fluidcraft_case::room::needed(size, [near, (15.0 * size[2]).max(6.0), near, near, 0.0, near]);
        fluidcraft_case::setup::Domain::part_lengths(fluidcraft_case::room::in_tenths(sides))
    }
}

/// The inputs of the template for a part that makes heat.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct HotPart {
    /// The part that makes the heat: an STL file, or a 3MF or STEP file, which carries its own unit
    /// (a STEP file is read by SolidCraft, when that is installed).
    pub part: std::path::PathBuf,
    /// Factor from an STL file's units to metres (0.001 for millimetres); when left out, a part
    /// larger than 3 units is taken to be in millimetres.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<f64>,
    /// What the part is made of, a solid of the library: "Aluminium" (when left out), "Copper",
    /// "Steel", "Stainless steel", "Concrete", "Glass" or "PVC".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<String>,
    /// The heat the part makes, W, spread evenly over its volume ([`HotPart::HEAT`] when left out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat: Option<f64>,
    /// How fast the air or water comes, m/s ([`HotPart::SPEED`] when left out). 0 where nothing blows:
    /// the part's own warmth then sets the air or water round it in motion.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub speed: Option<f64>,
    /// Its temperature before it meets the part, K (293.15 K, 20 °C, when left out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// The fluid, a material of the library: "Air" (when left out), "Water" or "Sea water".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluid: Option<String>,
}

impl HotPart {
    /// The heat (W) and the speed (m/s) when they are left out: a small heat sink in a light draught.
    pub const HEAT: f64 = 10.0;
    pub const SPEED: f64 = 2.0;
    /// The temperature the fluid comes with when it is left out, K: 20 °C.
    pub const TEMPERATURE: f64 = 293.15;
    pub const MATERIAL: &'static str = "Aluminium";
    /// The largest size, in the file's units, of a part in metres: a larger one is taken to be in
    /// millimetres. Many a heat sink is less than 20 mm wide, and few parts that make heat are larger
    /// than 3 m.
    pub const LARGEST: f64 = 3.0;

    /// Whether nothing is to blow on the part.
    pub fn is_still(&self) -> bool {
        self.speed == Some(0.0)
    }

    /// The tunnel the case starts as, before it has the part and its heat.
    pub fn tunnel(&self) -> WindTunnel {
        WindTunnel { speed: Some(self.speed.filter(|_| !self.is_still()).unwrap_or(Self::SPEED)), fluid: self.fluid.clone(), ..WindTunnel::default() }
    }
}

/// The inputs of the wind-tunnel template. Every one may be left out.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindTunnel {
    /// The part to put in the tunnel: an STL file, or a 3MF or STEP file, which carries its own
    /// unit (a STEP file is read by SolidCraft, when that is installed); import it later when left
    /// out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub part: Option<std::path::PathBuf>,
    /// Factor from an STL file's units to metres (0.001 for millimetres); when left out, a part
    /// larger than 20 units is taken to be in millimetres.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale: Option<f64>,
    /// Free-stream speed at the inlet, m/s (10 when left out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub speed: Option<f64>,
    /// The fluid, a material of the library: "Air" (when left out), "Water" or "Sea water".
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluid: Option<String>,
    /// The part stands on the ground (a car on the road, a building): the floor of the tunnel
    /// touches the part's lowest point, as the region's "Ground at the part's lowest point" does.
    /// Off when left out: the part then floats in the middle of the tunnel, as a ball or a wing
    /// does.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ground: Option<bool>,
}

impl WindTunnel {
    /// Kinematic viscosity (m²/s) and density (kg/m³) of a tunnel fluid by name: a Newtonian
    /// fluid of the material library ([`fluidcraft_case::setup::materials`]), so a tunnel's air is
    /// the library's air.
    pub fn fluid_properties(name: &str) -> Option<(f64, f64)> {
        let name = name.trim();
        let name = if name.eq_ignore_ascii_case("fresh water") { "Water" } else { name };
        fluidcraft_case::setup::material(name).filter(|m| m.non_newtonian.is_none()).map(|m| (m.nu(), m.density))
    }
}

/// A named face of a part: its name and triangles in the file's units.
pub type NamedFace = (String, Vec<[[f64; 3]; 3]>);

/// The surface name an STL solid's name makes: one word, so "Exhaust stack" becomes "Exhaust_stack" and
/// "a/b" becomes "a_b". Empty for a solid without a name.
pub fn face_name(solid: &str) -> String {
    solid.split_whitespace().collect::<Vec<_>>().join("_").replace('/', "_")
}

/// The named faces of a part file: the solids of an ASCII STL with two or more distinct
/// names, solids of the same name together. `None` for a part in one piece.
pub fn part_faces(path: &std::path::Path) -> Option<Vec<NamedFace>> {
    if !path.extension().is_some_and(|e| e.eq_ignore_ascii_case("stl")) {
        return None;
    }
    let mut faces: Vec<NamedFace> = vec![];
    for (name, tris) in crate::stl::read_stl_solids(path).ok()? {
        let name = face_name(&name);
        if name.is_empty() {
            return None;
        }
        match faces.iter_mut().find(|(n, _)| *n == name) {
            Some((_, t)) => t.extend(tris),
            None => faces.push((name, tris)),
        }
    }
    (faces.len() > 1).then_some(faces)
}

/// The part of a wind tunnel's setup that stands for the tunnel's part `p`: its surfaces as
/// the part names them (`surface` while it cannot be made), made by the template as `made` is.
fn setup_part(p: &crate::parts::Part, made: &SetupPart) -> SetupPart {
    use crate::parts::PartSource;
    let surfaces = p.surface_names(std::path::Path::new(".")).ok().filter(|n| !n.is_empty()).unwrap_or_else(|| vec!["surface".into()]);
    let (file, scale) = match &p.source {
        PartSource::Discrete { file, unit, .. } => (file.clone(), unit.metres() * p.placement.scale),
        PartSource::Parametric { design: file, .. } | PartSource::Buildings { file, .. } => (file.clone(), p.placement.scale),
        _ => (std::path::PathBuf::new(), p.placement.scale),
    };
    SetupPart { name: p.name.clone(), file, scale, surfaces, provenance: made.provenance.clone() }
}

/// Whether a setup object comes from the wind tunnel, as it made it or as you changed it.
fn from_tunnel(p: &Provenance) -> bool {
    matches!(p, Provenance::Template { template } | Provenance::UserModified { template } if template == templates::WIND_TUNNEL)
}

/// The wind tunnel makes a part of the setup for each of the tunnel's parts. In a tunnel made
/// of parts the setup's parts are the tunnel's, whatever made them (the mesh is made of the
/// tunnel's parts only), so they are renamed, added and deleted with them. A tunnel's one STL
/// part keeps the name you gave it. When the tunnel's parts give way to it, in a setup whose
/// parts all come from the wind tunnel, the parts the template made go (one you changed stays,
/// last) and the STL part comes.
fn follow_template_parts(setup: &mut Setup, old: &Setup, fresh: &Setup, made_of_parts: bool) {
    if made_of_parts {
        setup.parts = fresh.parts.clone();
        return;
    }
    if !setup.parts.iter().all(|p| from_tunnel(&p.provenance)) {
        return;
    }
    let names = |s: &Setup| s.parts.iter().map(|p| p.name.clone()).collect::<Vec<_>>();
    if setup.parts.is_empty() || names(old) == names(fresh) {
        return;
    }
    setup.parts.0.retain(|p| !p.provenance.rebuildable() || fresh.parts.find(&p.name).is_some());
    for f in fresh.parts.iter() {
        if setup.parts.find(&f.name).is_none() {
            setup.parts.add(f.clone());
        }
    }
    // in the tunnel's order (a part you changed and the tunnel no longer has comes last)
    setup.parts.0.sort_by_key(|p| fresh.parts.find(&p.name).unwrap_or(usize::MAX));
}

/// Every surface of the parts gets a boundary: the mesh makes each its own patch, and one that
/// no boundary takes is only a plain no-slip wall
/// ([`fluidcraft_case::setup::Boundary::default_wall`]), not the parts' wall as you set it up.
/// So when the parts' surfaces changed (in a tunnel made of parts, or one whose parts just gave
/// way to its STL part), the wind tunnel's boundaries let go of names no part makes any more,
/// and the surfaces no boundary takes go to the parts' wall, also when you changed it (its
/// kind, its heat). A wall you deleted, or replaced by boundaries of your own, comes back for
/// them.
fn walls_take_the_parts(setup: &mut Setup, fresh: &Setup) {
    use fluidcraft_case::setup::{Boundary, DOMAIN_SURFACES};
    use std::collections::HashSet;
    let made: Vec<String> = fresh.parts.iter().flat_map(|p| p.surfaces.iter().map(move |s| format!("{}/{s}", p.name))).collect();
    // an imported mesh's surfaces stay where you put them
    let mesh = setup.mesh_surfaces.clone();
    let known: HashSet<&str> = made.iter().chain(&mesh).map(String::as_str).chain(DOMAIN_SURFACES).collect();
    for f in fresh.regions.iter() {
        let Some(r) = setup.regions.find(&f.name) else { continue };
        let r = &mut setup.regions.0[r];
        // the template's wall for the parts, or else the first of the tunnel's boundaries on a part
        // (of its walls on a part, when the fluid is inside the parts and its openings are on them too)
        let inside = f.domain.is_inside();
        let wall_like = |b: &Boundary| !inside || matches!(b.kind, BoundaryKind::Wall { .. });
        let made_wall = f.boundaries.iter().find(|b| wall_like(b) && b.surfaces.iter().any(|s| made.contains(s)));
        let on_part = |b: &Boundary| from_tunnel(&b.provenance) && wall_like(b) && b.surfaces.iter().any(|s| !DOMAIN_SURFACES.contains(&s.as_str()));
        let wall = made_wall
            .and_then(|w| r.boundaries.find(&w.name))
            .filter(|&i| from_tunnel(&r.boundaries.0[i].provenance))
            .or_else(|| r.boundaries.iter().position(on_part));
        for b in r.boundaries.0.iter_mut().filter(|b| from_tunnel(&b.provenance)) {
            b.surfaces.retain(|s| known.contains(s.as_str()));
        }
        let taken: HashSet<&str> = r.boundaries.iter().flat_map(|b| b.surfaces.iter().map(String::as_str)).collect();
        let mut free: Vec<String> = made.iter().filter(|s| !taken.contains(s.as_str())).cloned().collect();
        if inside {
            // an opening goes to the inlet or the outlet that has it in the template, while that
            // is still there
            free.retain(|s| {
                let has = f.boundaries.iter().find(|b| !matches!(b.kind, BoundaryKind::Wall { .. }) && b.surfaces.contains(s));
                let Some(i) = has.and_then(|b| r.boundaries.find(&b.name)).filter(|&i| from_tunnel(&r.boundaries.0[i].provenance)) else { return true };
                r.boundaries.0[i].surfaces.push(s.clone());
                r.boundaries.0[i].provenance.touch();
                false
            });
        }
        if free.is_empty() {
            continue;
        }
        let i = match (wall, made_wall) {
            (Some(i), _) => i,
            (None, Some(w)) => {
                let mut w = w.clone();
                w.surfaces.clear();
                r.boundaries.add(w)
            }
            (None, None) => continue,
        };
        // its surfaces are not the template's any more: a later sync keeps them
        let b = &mut r.boundaries.0[i];
        b.surfaces.extend(free);
        b.provenance.touch();
    }
}

/// The surfaces a template's boundary takes follow the parts also in a boundary you changed
/// (its kind, its heat), unless you changed which surfaces it takes: a renamed or new
/// part keeps its wall. `old` follows too, so only your other changes count as conflicts
/// (also when the boundary has the new surfaces already: a renamed part's).
fn follow_surfaces(setup: &mut Setup, old: &mut Setup, fresh: &Setup) {
    for f in fresh.regions.iter() {
        let (Some(r), Some(o)) = (setup.regions.find(&f.name), old.regions.find(&f.name)) else { continue };
        for fb in f.boundaries.iter() {
            let (Some(i), Some(j)) = (setup.regions.0[r].boundaries.find(&fb.name), old.regions.0[o].boundaries.find(&fb.name)) else { continue };
            let ob = &mut old.regions.0[o].boundaries.0[j];
            let b = &mut setup.regions.0[r].boundaries.0[i];
            if matches!(b.provenance, Provenance::UserModified { .. }) && (b.surfaces == ob.surfaces || b.surfaces == fb.surfaces) && ob.surfaces != fb.surfaces {
                b.surfaces = fb.surfaces.clone();
                ob.surfaces = fb.surfaces.clone();
            }
        }
    }
}

/// How the flow starts is the template's also in a physics you changed (its models, its fluid) or
/// gave another name, unless you set the start itself: it follows the tunnel's speed, as the
/// inlet's speed does. A run at 1 m/s that started at the 10 m/s the tunnel had before diverged.
/// What else you changed in it stays, and is a conflict as before.
fn follow_start(setup: &mut Setup, old: &Setup, fresh: &Setup) {
    for f in fresh.physics.iter() {
        let Some(was) = old.physics.by_name(&f.name) else { continue };
        let named = || setup.regions.get(0).filter(|r| from_tunnel(&r.provenance)).and_then(|r| setup.physics.find(&r.physics));
        let Some(i) = setup.physics.find(&f.name).or_else(named) else { continue };
        let p = &mut setup.physics.0[i];
        if p.initial == was.initial {
            p.initial = f.initial.clone();
        }
    }
}

/// The settings of `o` the wind-tunnel template makes the setup from, the others at their
/// defaults: what a case keeps as the inputs its setup was last built from. A setting the
/// template does not use (the grid, the collision model) so leaves no trace there: changed and
/// changed back, or different in a recovered or a saved copy of the case, it does not make the
/// case differ from its saved self.
pub(crate) fn template_inputs(o: &TunnelOpts) -> TunnelOpts {
    let domain = is_inside(o).then(Domain::inside);
    TunnelOpts { stl: o.stl.clone(), scale: o.scale, speed: o.speed, nu: o.nu, rho: o.rho, parts: o.parts.clone(), fluid: Some(template_fluid(o)), domain, ..TunnelOpts::default() }
}

/// Whether the fluid is inside the parts ([`Domain::inside`]).
fn is_inside(o: &TunnelOpts) -> bool {
    o.domain.as_ref().is_some_and(Domain::is_inside)
}

/// The surfaces of the parts that are no walls when the fluid is inside them, as `Part/Surface`.
#[derive(Clone, Debug, Default, PartialEq)]
struct Ways {
    inlets: Vec<String>,
    outlets: Vec<String>,
    symmetry: Vec<String>,
    /// Openings in boundaries of your own, where the parts cannot be made to find them.
    elsewhere: Vec<String>,
}

/// Where the fluid inside `parts` comes in and goes out ([`crate::inside::Inside::openings`]). A
/// surface whose name says what it is (as an imported mesh's, [`Boundary::for_mesh_surface`]) is
/// that: a lid on an opening, and any surface of parts that are the fluid itself. Of the lids
/// left, the first (from low x to high x, then y, then z) is the inlet when none is named one and
/// the flow can leave through another, and the rest are outlets. While the parts cannot be made
/// they stay as the case's own setup `now` has them.
fn ways(parts: &[crate::parts::Part], now: Option<&Setup>) -> Ways {
    let mut w = Ways::default();
    let Ok(made) = made_inside(parts, now) else {
        for b in now.and_then(|s| s.regions.get(0)).iter().flat_map(|r| r.boundaries.iter()) {
            let list = match b.name.as_str() {
                INLET => &mut w.inlets,
                OUTLET => &mut w.outlets,
                SYMMETRY => &mut w.symmetry,
                _ if !from_tunnel(&b.provenance) => &mut w.elsewhere,
                _ => continue,
            };
            list.extend(b.surfaces.iter().filter(|s| !DOMAIN_SURFACES.contains(&s.as_str())).cloned());
        }
        return w;
    };
    let mut names: Vec<String> = made.openings().into_iter().map(|o| o.name).collect();
    if made.of_fluid {
        for p in &made.pieces {
            if !names.contains(&p.name) {
                names.push(p.name.clone());
            }
        }
    }
    let mut left = vec![];
    for n in names {
        // the surface's own name: a part called "Inlet pipe" says nothing about its ends
        let own = parts.iter().find_map(|p| n.strip_prefix(&p.name)?.strip_prefix('/')).unwrap_or(&n);
        match Boundary::for_mesh_surface(own, "", 1.0).kind {
            BoundaryKind::Inlet { .. } => w.inlets.push(n),
            BoundaryKind::Outlet { .. } => w.outlets.push(n),
            BoundaryKind::Symmetry => w.symmetry.push(n),
            _ if !made.of_fluid => left.push(n),
            _ => {}
        }
    }
    if w.inlets.is_empty() && left.len() + w.outlets.len() > 1 && !left.is_empty() {
        w.inlets.push(left.remove(0));
    }
    w.outlets.extend(left);
    w
}

/// The fluid inside `parts`, those placed in a frame of `setup` where it puts them.
fn made_inside(parts: &[crate::parts::Part], setup: Option<&Setup>) -> Result<std::sync::Arc<crate::inside::Inside>, String> {
    let placed = match setup {
        Some(s) => parts.iter().map(|p| p.in_lab(s)).collect::<Result<Vec<_>, _>>()?,
        None => parts.to_vec(),
    };
    crate::inside::inside(&placed, std::path::Path::new("."))
}

/// A surface of the parts without the part's name: "Opening 2" of "Pipe/Opening 2".
pub fn short_name(surface: &str) -> &str {
    surface.rsplit('/').next().unwrap_or(surface)
}

/// The report `name` of how much flows through `opening`, a surface of the parts.
fn flow_through(opening: &str, name: &str) -> Report {
    let kind = ReportKind::Surface { statistic: SurfaceStat::VolumeFlow, field: crate::reports::pressure(), parts: vec![opening.into()], field_unit: String::new() };
    Report::new(&format!("Flow through {name}"), kind)
}

/// Whether `r` is the report `made` as the case started with it. The unit of its field, and that of a temperature, are of the
/// units you prefer, which may be others now.
fn as_it_came(r: &Report, made: &Report) -> bool {
    let mut r = r.clone();
    if r.name == OUTLET_TEMPERATURE {
        r.display_unit.clone_from(&made.display_unit);
    }
    r.per_surface == made.per_surface && reads_the_same(&r, made) && Report { kind: made.kind.clone(), ..r } == *made
}

/// Whether `r` still reads what `made` does, whatever you have set of how it is shown.
fn reads_the_same(r: &Report, made: &Report) -> bool {
    let mut kind = r.kind.clone();
    if let (ReportKind::Surface { field_unit, .. }, ReportKind::Surface { field_unit: unit, .. }) = (&mut kind, &made.kind) {
        field_unit.clone_from(unit);
    }
    kind == made.kind
}

/// What the reports a case starts with are chosen by ([`Case::fit_reports`]).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct ReportsFor {
    /// Whether the fluid of the first region is inside the parts.
    pub inside: bool,
    /// The surfaces it leaves through then, in the order of their boundaries.
    pub outlets: Vec<String>,
    /// Whether its heat is solved.
    pub heat: bool,
    /// What tells how much flows, when its inlets give a pressure and the flow is for the run to find
    /// ([`Case::flow_by_pressure`]).
    pub flow: Option<SurfaceStat>,
    /// Whether nothing blows on the parts ([`Case::in_still_fluid`]): what the warm fluid that rises past them does to them
    /// weighs next to nothing.
    pub still: bool,
}

/// The name of the report of how warm the flow is where it leaves.
pub const OUTLET_TEMPERATURE: &str = "Outlet temperature";

/// How warm the flow is where it leaves through `outlets`: the average over what flows, and with several of them that of
/// each. In °C, unless you have picked a unit for temperatures.
fn outlet_temperature(outlets: &[String]) -> Report {
    let kind = ReportKind::Surface {
        statistic: SurfaceStat::MassFlowAverage,
        field: fluidcraft_case::scene::FieldRef::new("Temperature"),
        parts: outlets.to_vec(),
        field_unit: String::new(),
    };
    let unit = fluidcraft_case::units::preferred_for(fluidcraft_case::units::Dim::TEMPERATURE).is_none().then(|| "°C".to_string());
    Report { display_unit: unit, per_surface: outlets.len() > 1, ..Report::new(OUTLET_TEMPERATURE, kind) }
}

/// How much flows, as the `statistic` tells it: what leaves through all of `outlets`.
fn whole_flow(statistic: SurfaceStat, outlets: &[String]) -> Report {
    Report::new(statistic.label(), ReportKind::Surface { statistic, field: crate::reports::pressure(), parts: outlets.to_vec(), field_unit: String::new() })
}

/// The reports and plots a case starts with, but for its residuals: [`Case::from_tunnel`]'s for the flow around its parts, none
/// where that is still, and for a flow inside them the pressure it loses. Before that comes how much flows when a pressure
/// drives it, and how warm it leaves when its heat is solved; where it leaves through several openings how much goes through
/// each comes last.
fn starting_reports(f: &ReportsFor) -> (Vec<Report>, Vec<Monitor>) {
    if !f.inside && f.still {
        return (vec![], vec![]);
    }
    if !f.inside {
        let c = Case::from_tunnel(TunnelOpts::default());
        return (c.reports.0, c.monitors.0.into_iter().filter(|m| !m.residuals).collect());
    }
    let outlets = if f.outlets.len() > 1 { &f.outlets[..] } else { &[] };
    let drop = ReportKind::PressureDrop { from: vec![], to: vec![], pressure: Default::default(), weighting: Default::default() };
    let (mut reports, mut plots) = (vec![Report::new("Pressure drop", drop)], vec![Monitor::of("Pressure drop monitor", &["Pressure drop"])]);
    if !outlets.is_empty() {
        // (two parts may each have an "Opening 1")
        let alone = |o: &String| outlets.iter().filter(|x| short_name(x) == short_name(o)).count() == 1;
        let through = outlets.iter().map(|o| flow_through(o, if alone(o) { short_name(o) } else { o }));
        let names: Vec<String> = through.clone().map(|r| r.name).collect();
        reports.extend(through);
        plots.push(Monitor::of("Flow through the outlets", &names.iter().map(String::as_str).collect::<Vec<_>>()));
    }
    if f.heat && !f.outlets.is_empty() {
        reports.insert(0, outlet_temperature(&f.outlets));
        plots.insert(0, Monitor::of(&format!("{OUTLET_TEMPERATURE} monitor"), &[OUTLET_TEMPERATURE]));
    }
    if let Some(stat) = f.flow.filter(|_| !f.outlets.is_empty()) {
        let flow = whole_flow(stat, &f.outlets);
        plots.insert(0, Monitor::of(&format!("{} monitor", flow.name), &[&flow.name]));
        reports.insert(0, flow);
    }
    (reports, plots)
}

/// The names of the boundaries that a wind tunnel, and the fluid inside parts, come in and leave through.
pub const INLET: &str = "Inlet";
pub const OUTLET: &str = "Outlet";
const SYMMETRY: &str = "Symmetry";

/// Make the wind tunnel's setup `s` the one of a fluid inside the parts: no box around them, an
/// inlet and an outlet on their openings, and their other surfaces the wall. The flow starts at
/// rest (a steady run then starts from potential flow, which follows the walls).
fn inside_the_parts(s: &mut Setup, w: Ways) {
    let Some(r) = s.regions.0.first_mut() else { return };
    r.domain = Domain::inside();
    let mut made = std::mem::take(&mut r.boundaries).0;
    let mut take = |name: &str| made.iter().position(|b| b.name == name).map(|i| made.remove(i));
    let (inlet, outlet) = (take(INLET), take(OUTLET));
    let Some(mut wall) = made.into_iter().find(|b| b.surfaces.iter().any(|s| !DOMAIN_SURFACES.contains(&s.as_str()))) else { return };
    wall.surfaces.retain(|s| ![&w.inlets, &w.outlets, &w.symmetry, &w.elsewhere].into_iter().any(|v| v.contains(s)));
    let symmetry = Boundary { name: SYMMETRY.into(), kind: BoundaryKind::Symmetry, ..wall.clone() };
    for (b, surfaces) in [(inlet, w.inlets), (outlet, w.outlets), (Some(symmetry), w.symmetry)] {
        let Some(mut b) = b.filter(|_| !surfaces.is_empty()) else { continue };
        if let BoundaryKind::Inlet { given, .. } = &mut b.kind {
            *given = InletGiven::Normal;
        }
        b.surfaces = surfaces;
        r.boundaries.add(b);
    }
    r.boundaries.add(wall);
    for p in s.physics.0.iter_mut() {
        p.initial = Initial::Uniform { velocity: [0.0; 3] };
    }
}

/// The fluid went from around the parts to inside them, or back: what the tunnel's boundaries take
/// and how its inlets flow is the template's, also of those you changed. Going inside, the sides of
/// the box leave every boundary, and one with no surface left goes. Boundaries of your own keep the
/// surfaces of the parts they have.
fn turn(setup: &mut Setup, fresh: &Setup) {
    let Some(f) = fresh.regions.get(0) else { return };
    let Some(i) = setup.regions.find(&f.name) else { return };
    let r = &mut setup.regions.0[i];
    let side = |s: &String| DOMAIN_SURFACES.contains(&s.as_str());
    let yours: Vec<String> = r.boundaries.iter().filter(|b| !from_tunnel(&b.provenance)).flat_map(|b| b.surfaces.iter().filter(|s| !side(s)).cloned()).collect();
    if f.domain.is_inside() {
        r.boundaries.0.retain_mut(|b| {
            let had = b.surfaces.iter().any(side);
            b.surfaces.retain(|s| !side(s));
            !had || !b.surfaces.is_empty() || (from_tunnel(&b.provenance) && f.boundaries.by_name(&b.name).is_some())
        });
    }
    for b in r.boundaries.0.iter_mut().filter(|b| from_tunnel(&b.provenance)) {
        let Some(fb) = f.boundaries.by_name(&b.name) else { continue };
        b.surfaces = fb.surfaces.iter().filter(|s| !yours.contains(s)).cloned().collect();
        if let (BoundaryKind::Inlet { direction, given, .. }, BoundaryKind::Inlet { direction: d, given: g, .. }) = (&mut b.kind, &fb.kind) {
            (*direction, *given) = (*d, *g);
            // a wind over the ground, and a direction in a frame, belong to the box
            (b.wind, b.direction_frame) = (None, None);
        }
    }
}

/// Give the template's region and physics in `s` the names they have in the case's setup `now`. The
/// template's objects are found there by their names, so a tunnel called "Pipe" stopped following
/// its parts: an opening that came with a new part was a wall.
fn named_as(s: &mut Setup, now: &Setup) {
    let Some(r) = now.regions.get(0).filter(|r| from_tunnel(&r.provenance)) else { return };
    let (Some(region), Some(physics)) = (s.regions.0.first_mut(), s.physics.0.first_mut()) else { return };
    region.name = r.name.clone();
    // a physics renamed, and not another one that the region has now
    if now.physics.find(&physics.name).is_none() {
        physics.name = r.physics.clone();
        region.physics = r.physics.clone();
    }
}

/// The template makes other boundaries than before, because the openings of the parts came or went
/// or the fluid changed side: those it makes now come, and those it no longer makes go, unless you
/// changed them. One you deleted stays away, and a surface of a boundary of your own stays there.
fn follow_boundaries(setup: &mut Setup, old: &Setup, fresh: &Setup) {
    for f in fresh.regions.iter() {
        let (Some(i), Some(o)) = (setup.regions.find(&f.name), old.regions.by_name(&f.name)) else { continue };
        let r = &mut setup.regions.0[i];
        r.boundaries.0.retain(|b| !b.provenance.rebuildable() || o.boundaries.by_name(&b.name).is_none() || f.boundaries.by_name(&b.name).is_some());
        for (k, b) in f.boundaries.iter().enumerate() {
            if o.boundaries.by_name(&b.name).is_some() || r.boundaries.by_name(&b.name).is_some() {
                continue;
            }
            let mut b = b.clone();
            b.surfaces.retain(|s| !r.boundaries.iter().any(|x| !x.provenance.rebuildable() && x.surfaces.contains(s)));
            if !b.surfaces.is_empty() {
                let k = k.min(r.boundaries.len());
                r.boundaries.0.insert(k, b);
            }
        }
    }
}

/// The fluid the template makes its material and physics from: the setup's material
/// (`o.fluid`, which `nu` and `rho` come from), else the one `nu` and `rho` describe
/// ([`tunnel_fluid`]). Where it came from is left out: the template marks what it makes.
fn template_fluid(o: &TunnelOpts) -> Material {
    Material { provenance: Provenance::User, ..o.fluid.clone().unwrap_or_else(|| tunnel_fluid(o)) }
}

/// Whether two values are the same but for rounding (a viscosity made from a kinematic one and
/// back).
pub(crate) fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * a.abs().max(b.abs())
}

/// The fluid a tunnel's kinematic viscosity `nu` and density `rho` describe, as a material: the
/// library's material with these values (Air, Water, Sea water); air and water as FluidCraft
/// took them before its fluids came from the library (1.5e-5 m²/s and 1.2 kg/m³, 1.0e-6 m²/s and
/// 998 kg/m³), under their names, so a case saved then keeps its fluid; else "Tunnel fluid".
pub fn tunnel_fluid(o: &TunnelOpts) -> Material {
    if let Some(m) = fluidcraft_case::setup::materials().into_iter().find(|m| m.non_newtonian.is_none() && near(m.density, o.rho) && near(m.nu(), o.nu)) {
        return m;
    }
    let name = match (o.nu, o.rho) {
        (n, r) if n == 1.5e-5 && r == 1.2 => "Air",
        (n, r) if n == 1.0e-6 && r == 998.0 => "Water",
        _ => "Tunnel fluid",
    };
    let built_in = fluidcraft_case::setup::material(name);
    let thermal = built_in.as_ref().and_then(|m| m.thermal);
    let sutherland = built_in.as_ref().and_then(|m| m.sutherland);
    let vapour_pressure = built_in.and_then(|m| m.vapour_pressure);
    Material { name: name.into(), density: o.rho, viscosity: o.nu * o.rho, thermal, sutherland, vapour_pressure, non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User }
}

impl Case {
    /// The wind-tunnel template's setup for these settings. With the fluid inside the parts
    /// ([`Domain::inside`]) it has no tunnel: the flow goes through the parts' openings.
    pub fn wind_tunnel_setup(o: &TunnelOpts) -> Setup {
        Case::template_setup(o, None)
    }

    /// [`Case::wind_tunnel_setup`] for a case whose setup is `now`: while its parts cannot be made,
    /// their openings are what they are there, and its region and physics have the names you gave
    /// them there ([`named_as`]).
    fn template_setup(o: &TunnelOpts, now: Option<&Setup>) -> Setup {
        let mut s = Case::tunnel_setup(o);
        if is_inside(o) {
            inside_the_parts(&mut s, ways(&o.parts, now));
        }
        if let Some(now) = now {
            named_as(&mut s, now);
        }
        s
    }

    /// The setup of a tunnel around the parts.
    fn tunnel_setup(o: &TunnelOpts) -> Setup {
        let mut s = templates::wind_tunnel(o.stl.clone(), o.scale, o.speed, template_fluid(o));
        // a tunnel made of parts: each is a part of the setup, with its named surfaces, and all
        // of them start in the part's wall, so a report can take one part or some of its surfaces
        if !o.parts.is_empty() {
            let Some(made) = s.parts.0.first().cloned() else { return s };
            let parts: Vec<SetupPart> = o.parts.iter().map(|p| setup_part(p, &made)).collect();
            let names: Vec<String> = parts.iter().flat_map(|p| p.surfaces.iter().map(move |x| format!("{}/{x}", p.name))).collect();
            let wall = format!("{}/surface", made.name);
            for r in s.regions.0.iter_mut() {
                for b in r.boundaries.0.iter_mut().filter(|b| b.surfaces.contains(&wall)) {
                    b.surfaces = names.clone();
                }
            }
            s.parts = parts.into_iter().collect();
            return s;
        }
        // a part exported in named pieces keeps them as surfaces, so each can get its own
        // boundary condition (an exhaust outlet on a platform); all start as the part's wall
        if let Some(faces) = part_faces(&o.stl) {
            let names: Vec<String> = faces.into_iter().map(|(n, _)| n).collect();
            if let Some(p) = s.parts.0.first_mut() {
                p.surfaces = names.clone();
                let part = p.name.clone();
                for r in s.regions.0.iter_mut() {
                    for b in r.boundaries.0.iter_mut().filter(|b| b.surfaces.iter().any(|x| x == &format!("{part}/surface"))) {
                        b.surfaces = names.iter().map(|n| format!("{part}/{n}")).collect();
                    }
                }
            }
        }
        s
    }

    /// Bring the setup in step with the tunnel settings after they changed. Returns conflicts:
    /// objects you changed that the template would now make differently, and values you locked
    /// that could not be kept.
    pub fn sync_setup(&mut self) -> Vec<String> {
        self.sync_setup_with(false)
    }

    /// [`Case::sync_setup`], also when the tunnel's settings did not change, for a tunnel made of
    /// parts: the setup then names the parts' surfaces as they are made now (a triangle or STEP
    /// file, or a design, changed since), and nothing else is made again. Quick when nothing changed:
    /// the names are remembered per part and file, and a part that could not be made is tried
    /// again when its file changes, once it is made otherwise (the case's geometry, a run's
    /// mesh) or after [`crate::parts::forget_failed_surface_names`].
    /// Every command of the API does this first, and so do opening a case and a run, so every
    /// patch of a run's mesh has its boundary.
    pub fn sync_setup_parts(&mut self) -> Vec<String> {
        if self.tunnel.parts.is_empty() {
            return self.sync_setup();
        }
        self.sync_setup_with(true)
    }

    /// Whether the setup is the wind tunnel's: its first region is the tunnel the template made
    /// (also renamed or changed), so its outer faces are the tunnel's.
    pub fn is_tunnel_region(&self) -> bool {
        self.setup.regions.get(0).is_some_and(|r| from_tunnel(&r.provenance))
    }

    /// Whether the lattice Boltzmann solver runs the physics `name`: it is the case's solver, and this is the wind
    /// tunnel's physics.
    pub fn lattice_runs(&self, name: &str) -> bool {
        matches!(self.solver.method, SolverMethod::Lbm { .. }) && self.is_tunnel_region() && self.setup.regions.get(0).is_some_and(|r| r.physics == name)
    }

    /// Every option of the physics `c`, with whether the solver that runs it allows it now.
    pub fn physics_choices(&self, c: &Continuum) -> Vec<Choice> {
        let moving = self.setup.moving_bodies();
        if self.lattice_runs(&c.name) {
            c.choices_on_lattice(moving)
        } else {
            c.choices(moving)
        }
    }

    /// Whether the first region's fluid is inside the parts ([`Domain::inside`]), not in a box
    /// around them.
    pub fn fluid_inside(&self) -> bool {
        self.setup.regions.get(0).is_some_and(|r| r.domain.is_inside())
    }

    /// Whether the fluid of the first region moves by its own warmth alone: it has heat and buoyancy, and nothing else drives
    /// it. No side gives it a speed or a flow, the same pressure stands on all its openings, and no wall moves and no fan or
    /// rotor turns in it.
    pub fn in_still_fluid(&self) -> bool {
        use fluidcraft_case::zones::ZoneModel;
        let Some(r) = self.setup.regions.get(0) else { return false };
        let rises = self.setup.physics.by_name(&r.physics).and_then(|p| p.energy.as_ref()).is_some_and(|e| e.buoyancy);
        let opening = |b: &Boundary| match b.kind {
            BoundaryKind::Outlet { pressure: p } | BoundaryKind::TotalPressureInlet { total_pressure: p, .. } => Some(p),
            _ => None,
        };
        let drives = |b: &Boundary| match b.kind {
            BoundaryKind::Inlet { speed, .. } => speed != 0.0 || b.mass_flow.is_some(),
            _ => b.motion.is_some() || b.target_mass_flow.is_some() || (b.kind.lets_flow_in() && opening(b).is_none()),
        };
        let (least, most) = r.boundaries.iter().filter_map(opening).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, z), p| (a.min(p), z.max(p)));
        let turns = |m: &ZoneModel| !matches!(m, ZoneModel::Porous(_) | ZoneModel::Net(_) | ZoneModel::Vegetation(_));
        rises && least >= most && !r.boundaries.iter().any(drives) && !r.zones.iter().any(|z| turns(&z.model))
    }

    /// The fluid inside the parts, when it is there ([`Case::fluid_inside`]), or why it cannot be
    /// made.
    pub fn inside(&self) -> Option<Result<std::sync::Arc<crate::inside::Inside>, String>> {
        self.fluid_inside().then(|| made_inside(&self.tunnel.parts, Some(&self.setup)))
    }

    /// The surfaces of the parts that the fluid of the first region leaves through.
    pub fn outlets(&self) -> Vec<String> {
        let boundaries = self.setup.regions.get(0).into_iter().flat_map(|r| r.boundaries.iter());
        boundaries.filter(|b| matches!(b.kind, BoundaryKind::Outlet { .. })).flat_map(|b| b.surfaces.iter().cloned()).collect()
    }

    /// What tells how much flows through the parts when that is for the run to find: every inlet gives a total pressure, and
    /// none a speed or a flow. The mass of a gas that compresses, whose volume is another at each place, else the volume.
    /// `None` when an inlet says how much comes in, or the fluid is not inside the parts.
    pub fn flow_by_pressure(&self) -> Option<SurfaceStat> {
        let r = self.setup.regions.get(0).filter(|r| r.domain.is_inside())?;
        let inlets: Vec<_> = r.boundaries.iter().filter(|b| b.kind.lets_flow_in() && !b.surfaces.is_empty()).collect();
        let driven = !inlets.is_empty() && inlets.iter().all(|b| matches!(b.kind, BoundaryKind::TotalPressureInlet { .. }));
        let constant = self.setup.physics.by_name(&r.physics).is_none_or(|p| p.equation_of_state.is_constant_density());
        driven.then_some(if constant { SurfaceStat::VolumeFlow } else { SurfaceStat::MassFlow })
    }

    /// What the reports this case starts with are chosen by.
    pub(crate) fn reports_for(&self) -> ReportsFor {
        let inside = self.fluid_inside();
        let outlets = if inside { self.outlets() } else { vec![] };
        ReportsFor { inside, outlets, heat: inside && self.start_temperature().is_some(), flow: self.flow_by_pressure(), still: !inside && self.in_still_fluid() }
    }

    /// Bring the reports and plots a case starts with in step with its flow ([`ReportsFor`]), when that is another than the
    /// last time: the forces on the part for a flow around it that something blows, the pressure the flow loses on its way for
    /// one inside it, how much flows when a pressure drives it, how warm it leaves when its heat is solved, and where it leaves
    /// through several openings how much goes through each.
    /// Those that no longer fit go while they are as the case started with them and nothing of yours uses them, and those of
    /// the openings follow them. One you took away stays away.
    pub fn fit_reports(&mut self) {
        let now = self.reports_for();
        let Some(was) = std::mem::replace(&mut self.reports_synced, Memo(Some(now.clone()))).0.filter(|w| *w != now) else { return };
        let ((old, old_plots), (new, new_plots)) = (starting_reports(&was), starting_reports(&now));
        let stays = |name: &str| new.iter().any(|r| r.name == name);
        // the criterion that the fidelity gave a steady run watches one that goes, and goes on to what
        // the run is made for now
        let level = crate::preflight::steady_level(self);
        let watches = |c: &StopCriterion| {
            let one_of_them = matches!(&c.kind, StopKind::Asymptotic { report, .. } if !stays(report) && old.iter().any(|r| r.name == *report));
            one_of_them && level.is_some_and(|l| crate::preflight::made_by(l, c))
        };
        let had = self.stopping.len();
        self.stopping.0.retain(|c| !watches(c));
        let watched = self.stopping.len() < had;
        for r in &old {
            let Some(i) = self.reports.find(&r.name) else { continue };
            match new.iter().find(|n| n.name == r.name) {
                // the same number of other openings
                Some(n) if reads_the_same(&self.reports.0[i], r) => {
                    let mine = &mut self.reports.0[i];
                    if let (ReportKind::Surface { parts, .. }, ReportKind::Surface { parts: to, .. }) = (&mut mine.kind, &n.kind) {
                        parts.clone_from(to);
                        mine.per_surface = n.per_surface;
                    }
                }
                None if as_it_came(&self.reports.0[i], r) && !self.report_is_used(i, &old_plots) => {
                    self.reports.remove(i);
                }
                _ => {}
            }
        }
        // (a part with another name has its openings' reports already, which followed it)
        let had = |name: &str| old.iter().any(|r| r.name == name);
        for (k, r) in new.iter().enumerate() {
            if !had(&r.name) && !self.reports.iter().any(|x| x.name == r.name || reads_the_same(x, r)) {
                self.reports.0.insert(k.min(self.reports.len()), r.clone());
            }
        }
        let reports = &self.reports;
        for m in self.monitors.0.iter_mut().filter(|m| old_plots.contains(m)) {
            if let Some(n) = new_plots.iter().find(|n| n.name == m.name && n.reports.iter().all(|r| reports.find(r).is_some())) {
                m.reports.clone_from(&n.reports);
            }
            m.reports.retain(|r| reports.find(r).is_some());
        }
        self.monitors.0.retain(|m| !m.reports.is_empty() || !old_plots.iter().any(|o| Monitor { reports: vec![], ..o.clone() } == *m));
        let had = |name: &str| old_plots.iter().any(|m| m.name == name);
        for (k, m) in new_plots.into_iter().enumerate().filter(|(_, m)| !had(&m.name) && self.monitors.find(&m.name).is_none()).collect::<Vec<_>>() {
            self.monitors.0.insert(k.min(self.monitors.len()), m);
        }
        if let Some(l) = level.filter(|_| watched) {
            crate::preflight::watch_the_answer(self, l);
        }
    }

    /// What came to the reports and what went since they were `was`, in words; None when neither did.
    pub fn reports_moved(&self, was: &[Report]) -> Option<String> {
        let in_it = |all: &[Report], r: &Report| all.iter().any(|x| x.name == r.name);
        let names = |from: &[Report], not_in: &[Report]| from.iter().filter(|r| !in_it(not_in, r)).map(|r| format!("\"{}\"", r.name)).collect::<Vec<_>>();
        let (came, gone) = (names(&self.reports.0, was), names(was, &self.reports.0));
        let list = |n: &[String]| (if n.len() == 1 { "report " } else { "reports " }).to_string() + &n.join(", ");
        match (came.is_empty(), gone.is_empty()) {
            (true, true) => None,
            (false, true) => Some(format!("{} added", list(&came))),
            (true, false) => Some(format!("{} removed", list(&gone))),
            (false, false) => Some(format!("{} in place of {}", list(&came), list(&gone))),
        }
    }

    /// Whether anything but the plots `plots` names report `i`: what follows it when it is renamed.
    fn report_is_used(&self, i: usize, plots: &[Monitor]) -> bool {
        let mut c = self.clone();
        if c.rename(Kind::Report, i, "\u{2026}").is_err() {
            return true;
        }
        let others = |c: &Case| c.reports.iter().enumerate().filter(|(k, _)| *k != i).map(|(_, r)| r.clone()).collect::<Vec<_>>();
        let plot = c.monitors.iter().zip(self.monitors.iter()).any(|(a, b)| a != b && !plots.contains(b));
        plot || others(&c) != others(self) || c.stopping != self.stopping || c.bindings != self.bindings
    }

    /// True when the lattice Boltzmann solver runs region `name`: the wind tunnel's region.
    pub fn lattice_region(&self, name: &str) -> bool {
        matches!(self.solver.method, SolverMethod::Lbm { .. }) && self.is_tunnel_region() && self.setup.regions.get(0).is_some_and(|r| r.name == name)
    }

    /// The domain of region `r` as its panel shows it: an automatic domain in the lengths the
    /// solver that runs takes around parts whose box is `size` (m), the lattice Boltzmann tunnel's
    /// own or the finite-volume mesh's.
    pub fn shown_domain(&self, r: &fluidcraft_case::setup::Region, size: Option<[f64; 3]>) -> fluidcraft_case::setup::Domain {
        use fluidcraft_case::setup::{part_length, Domain};
        match size.filter(|s| part_length(*s) > 0.0) {
            Some(s) if r.domain.automatic && self.lattice_region(&r.name) => {
                let e = crate::tunnel::extents(s, Some(&r.domain));
                let l = part_length(s);
                Domain { automatic: true, ..Domain::part_lengths([e[0][0], e[0][1], e[1][0], e[1][1], e[2][0], e[2][1]].map(|v| v / l)) }
            }
            Some(s) => r.domain.around(s),
            None => r.domain.clone(),
        }
    }

    /// Put the floor of the tunnel at the parts' lowest point, as the domain's "Ground at the
    /// part's lowest point" does. An automatic domain stays automatic, with only its floor at the
    /// parts: the other sides stay each solver's own, so the case has its right size whichever
    /// solver runs it (a car goes from the lattice to the finite-volume solver for the force on
    /// each part). A domain you have set keeps its lengths but the floor. Needs no part yet.
    pub fn ground_parts(&mut self) -> Result<(), String> {
        let r = self.setup.regions.get(0).ok_or("the case has no region")?;
        if r.domain.is_inside() {
            return Err("the fluid is inside the parts, which has no ground: put it around them first (region.set)".into());
        }
        let domain = if r.domain.automatic { fluidcraft_case::setup::Domain::automatic_on_ground() } else { fluidcraft_case::setup::Domain { z_min: 0.0, ..r.domain.clone() } };
        let name = r.name.clone();
        self.setup.apply(fluidcraft_case::setup::SetupEdit::SetRegion { name, physics: None, domain: Some(domain) }).map(|_| ())
    }

    /// A wind tunnel's free-stream speed is its main inlet's ([`main_inlet`]): after you set the
    /// inlet's speed, the tunnel's follows, and with it the Reynolds number, the lattice and what
    /// the template makes from the speed (the initial velocity). When the tunnel's speed changed
    /// itself since the setup was last made, the inlet follows it instead
    /// ([`Case::set_free_stream_speed`], [`Case::sync_setup`]).
    /// Only a change counts: an inlet whose speed is as it was at the last sync stays as it is,
    /// also when it differs from the tunnel's (a case that says so as a conflict).
    /// Where a flow rate makes the speed ([`Case::speed_by_flow`]) there is none to differ in: the tunnel's is always that.
    fn tunnel_follows_inlet(&mut self) {
        let by_flow = self.speed_by_flow().is_some();
        if self.tunnel.speed != self.template_inputs.speed && !by_flow || !self.is_tunnel_region() {
            return;
        }
        let Some(speed) = self.main_inlet_speed() else { return };
        if self.inlet_synced.0 == Some(speed) && !by_flow {
            return;
        }
        if speed.is_finite() && speed > 0.0 && speed != self.tunnel.speed {
            self.tunnel.speed = speed;
        }
    }

    /// The wind tunnel's fluid: the material of its region's physics (with one fluid), the
    /// case's own or the library's. The lattice Boltzmann solver takes its viscosity and density
    /// from it, as the finite-volume solver does ([`Case::tunnel_opts`]).
    pub fn tunnel_material(&self) -> Option<Material> {
        let r = self.setup.regions.get(0).filter(|_| self.is_tunnel_region())?;
        match &self.setup.physics.by_name(&r.physics)?.phases {
            Phases::Single { material } => self.setup.material(material),
            Phases::FreeSurface { .. } => None,
        }
    }

    /// Whether the tunnel's `nu` or `rho` changed themselves since the setup was last made: set
    /// on the tunnel (case.set, a binding of node "tunnel", a study's point), not on its
    /// material.
    pub(crate) fn tunnel_fluid_changed(&self) -> bool {
        self.tunnel.nu != self.template_inputs.nu || self.tunnel.rho != self.template_inputs.rho
    }

    /// A wind tunnel's fluid is its physics' material ([`Case::tunnel_material`]): after you
    /// change the material or pick another one, the tunnel's `nu` and `rho` follow, and with them
    /// the Reynolds number and the lattice. When they changed themselves since the setup was last
    /// made ([`Case::tunnel_fluid_changed`]), the material follows them instead
    /// ([`Case::material_follows_tunnel`]).
    fn tunnel_follows_material(&mut self) {
        if self.tunnel_fluid_changed() {
            self.material_follows_tunnel();
        }
        if let Some(m) = self.tunnel_material() {
            if !(near(self.tunnel.nu, m.nu()) && near(self.tunnel.rho, m.density)) {
                (self.tunnel.nu, self.tunnel.rho) = (m.nu(), m.density);
            }
        }
    }

    /// The wind tunnel's material takes the tunnel's `nu` and `rho` (its dynamic viscosity is
    /// `nu`·`rho`): a material of the library becomes the case's own copy under its name, as
    /// material.set makes it; the case's own keeps where it came from.
    pub(crate) fn material_follows_tunnel(&mut self) {
        let (nu, rho) = (self.tunnel.nu, self.tunnel.rho);
        if !(nu > 0.0 && nu.is_finite() && rho > 0.0 && rho.is_finite()) {
            return;
        }
        let Some(m) = self.tunnel_material() else { return };
        if near(m.nu(), nu) && near(m.density, rho) {
            return;
        }
        match self.setup.materials.find(&m.name) {
            Some(i) => {
                let o = &mut self.setup.materials.0[i];
                (o.density, o.viscosity) = (rho, nu * rho);
            }
            None => {
                self.setup.materials.add(Material { density: rho, viscosity: nu * rho, provenance: Provenance::User, ..m });
            }
        }
    }

    /// The speed of the wind tunnel's main inlet ([`main_inlet`]), if it has one, or what a flow rate makes of it
    /// ([`Case::speed_by_flow`]).
    pub(crate) fn main_inlet_speed(&self) -> Option<f64> {
        if !self.is_tunnel_region() {
            return None;
        }
        let by_flow = self.speed_by_flow().map(|(_, f)| f.speed);
        by_flow.or_else(|| self.setup.regions.get(0).and_then(main_inlet).and_then(inlet_velocity).map(|(s, _)| s))
    }

    /// The speed of the flow into the case's region, m/s: what a flow rate makes of it ([`Case::speed_by_flow`]), else what
    /// the setup says ([`Setup::inflow_speed`](fluidcraft_case::setup::Setup::inflow_speed)).
    pub fn inflow_speed(&self) -> Option<f64> {
        let by_flow = self.speed_by_flow().map(|(_, f)| f.speed);
        by_flow.or_else(|| self.setup.inflow_speed(self.setup.regions.get(0)?))
    }

    /// The inlet whose flow rate makes the wind tunnel's speed, with what it brings ([`Case::inflow`]): the main inlet
    /// ([`main_inlet`]) when it has a mass flow, and without a velocity inlet the first that gives a flow rate. None where
    /// the speed is given itself.
    pub fn speed_by_flow(&self) -> Option<(&Boundary, Inflow)> {
        let r = self.setup.regions.get(0).filter(|_| self.is_tunnel_region())?;
        match main_inlet(r) {
            Some(b) => b.mass_flow.and_then(|_| Some((b, self.inflow(b)?))),
            None => r.boundaries.iter().find_map(|b| Some((b, self.inflow(b)?))),
        }
    }

    /// What comes in through inlet `b` of the first region, where its fluid is inside the parts, which tells how large the
    /// openings are. None where that is not known before the run: where no one number says it
    /// ([`Boundary::brings_one_flow`]), and for a gas that is compressed.
    pub fn inflow(&self, b: &Boundary) -> Option<Inflow> {
        let r = self.setup.regions.get(0).filter(|r| r.boundaries.by_name(&b.name) == Some(b))?;
        // (asked before the parts are read)
        let p = self.setup.physics.by_name(&r.physics).filter(|p| b.brings_one_flow(&b.kind) && p.equation_of_state.is_constant_density())?;
        let material = match &p.phases {
            Phases::Single { material } => material,
            // (whose solver goes by the speed of a velocity inlet, also of one with a mass flow)
            Phases::FreeSurface { liquid, .. } => b.mass_flow.is_none().then_some(liquid)?,
        };
        let density = self.setup.material(material)?.density;
        let made = self.inside()?.ok()?;
        let area: f64 = made.pieces.iter().filter(|p| r.boundary_for(&p.name).is_some_and(|x| x.name == b.name)).map(|p| p.area).sum();
        if !(area > 0.0 && density > 0.0) {
            return None;
        }
        let volume = match b.kind {
            BoundaryKind::MassFlowInlet { mass_flow_rate, .. } => mass_flow_rate / density,
            BoundaryKind::VolumeFlowInlet { volume_flow_rate, .. } => volume_flow_rate,
            BoundaryKind::Inlet { speed, .. } => b.mass_flow.map_or(speed * area, |m| m / density),
            _ => return None,
        };
        // (six digits: the area is a sum over many small triangles)
        let speed = format!("{:.5e}", volume / area).parse().unwrap_or(volume / area);
        Some(Inflow { area, speed, volume, mass: volume * density })
    }

    /// What of [`Case::inflow`] comes in through `surface`, one of those of inlet `b`: its share by its area.
    pub fn inflow_through(&self, b: &Boundary, surface: &str) -> Option<Inflow> {
        let whole = self.inflow(b)?;
        let made = self.inside()?.ok()?;
        let area: f64 = made.pieces.iter().filter(|p| p.name == surface).map(|p| p.area).sum();
        let share = area / whole.area;
        (area > 0.0).then_some(Inflow { area, speed: whole.speed, volume: share * whole.volume, mass: share * whole.mass })
    }

    /// Set the wind tunnel's free-stream speed: the tunnel's and its main inlet's, also when you
    /// changed that inlet otherwise (its direction, its turbulence), so the two stay one value.
    pub fn set_free_stream_speed(&mut self, speed: f64) {
        self.tunnel.speed = speed;
        if !self.is_tunnel_region() {
            return;
        }
        let Some(name) = self.setup.regions.get(0).and_then(main_inlet).map(|b| b.name.clone()) else { return };
        let r = &mut self.setup.regions.0[0];
        if let Some(i) = r.boundaries.find(&name) {
            let b = &mut r.boundaries.0[i];
            if let BoundaryKind::Inlet { speed: s, .. } = &mut b.kind {
                if *s != speed && matches!(b.provenance, Provenance::UserModified { .. } | Provenance::User) {
                    *s = speed;
                    // what follows from the speed (the inlet's turbulence) follows it too, so an
                    // inlet that differs from the template only in its speed is the template's again
                    self.setup.refresh_auto();
                }
            }
        }
    }

    /// The lattice solver's six outer faces from the wind tunnel's boundaries: an inlet holds
    /// its velocity (along its direction, or normal to the face into the tunnel when it is given
    /// so), an outlet its pressure, a wall is a no-slip wall, a slip wall or a symmetry plane a
    /// mirror; a face no boundary takes is a wall, as in the setup. The velocities are in step
    /// with the tunnel's speed: the main inlet's is the free stream at that speed, the others
    /// scale with it.
    pub fn tunnel_faces(&self) -> TunnelFaces {
        let speed = self.tunnel.speed;
        let Some(r) = self.setup.regions.get(0).filter(|_| self.is_tunnel_region()) else { return TunnelFaces::legacy(speed) };
        let main = main_inlet(r).and_then(inlet_velocity);
        // velocities relative to the main inlet's, which is the tunnel's speed
        let factor = match main {
            Some((s, _)) if s > 0.0 && s.is_finite() => speed / s,
            _ => 1.0,
        };
        let free_stream = main.map_or([0.0; 3], |(_, d)| d.map(|x| x * speed));
        let free_wind = main_inlet(r).and_then(|b| b.wind);
        // a wind without gusts has none of the turbulence that brings the ground what its friction takes, and would only
        // slow down
        let rough_ground = free_wind.filter(|w| w.gusts.is_some()).and(frictionless_ground(r)).and_then(|b| b.roughness).map(|h| h.length());
        let mut f = TunnelFaces { kinds: [[Face::Wall; 2]; 3], velocity: [[[0.0; 3]; 2]; 3], free_stream, wind: [[None; 2]; 3], free_wind, rough_ground };
        for (i, surface) in DOMAIN_SURFACES.iter().enumerate() {
            let (a, side) = (i / 2, i % 2);
            let Some(b) = r.boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == surface)) else { continue };
            f.kinds[a][side] = match b.kind {
                BoundaryKind::Inlet { speed, .. } => {
                    // given normal to the boundary, each face's own normal into the tunnel
                    let d = b.inflow_direction_on(surface).unwrap_or([1.0, 0.0, 0.0]);
                    f.velocity[a][side] = d.map(|x| x * speed * factor);
                    f.wind[a][side] = b.wind;
                    Face::Velocity
                }
                BoundaryKind::Outlet { .. } => Face::Pressure,
                BoundaryKind::Wall { slip: true } | BoundaryKind::Symmetry => Face::Symmetry,
                BoundaryKind::Wall { slip: false } if (a, side) == (2, 0) && frictionless_ground(r).is_some() => Face::Symmetry,
                // a no-slip wall; what the solver cannot do is an issue of the case
                _ => Face::Wall,
            };
        }
        f
    }

    /// Tell the setup what its boundaries may list besides the parts' and the domain's: the
    /// imported meshes' surfaces, and whether the solver runs on one of those meshes.
    pub fn note_meshes(&mut self) {
        self.setup.mesh_surfaces = self.imported_surfaces();
        self.setup.file_mesh = self.mesh_file_surfaces().is_some();
    }

    /// The surfaces of the imported mesh the solver runs on; `None` on a mesh made here.
    pub(crate) fn mesh_file_surfaces(&self) -> Option<&[MeshSurface]> {
        match &self.active_mesh()?.kind {
            MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } } => Some(surfaces),
            _ => None,
        }
    }

    /// The surfaces of the imported mesh the solver runs on, when its file has been read.
    pub(crate) fn known_mesh_file_surfaces(&self) -> Option<&[MeshSurface]> {
        self.mesh_file_surfaces().filter(|f| !f.is_empty())
    }

    /// Whether boundary `b` is on the mesh the solver runs on: named after a surface of that mesh
    /// or listing one. True when an imported mesh's surfaces are not known (it was not read yet).
    pub fn on_mesh(&self, b: &Boundary) -> bool {
        let named = |s: &str| b.name == s || b.surfaces.iter().any(|x| x == s);
        match self.mesh_file_surfaces() {
            Some(f) => f.is_empty() || f.iter().any(|s| named(&s.name)),
            None => {
                // one that is on an imported mesh's surfaces alone is not on a mesh made here
                // (what the parts have is listed last: it takes the longest, and few cases need it)
                let imported = self.imported_surfaces();
                !imported.iter().any(|s| named(s)) || b.surfaces.iter().any(|s| !imported.contains(s)) || self.setup.surfaces().iter().any(|s| named(s))
            }
        }
    }

    /// The inlets follow the mesh the solver runs on. An imported mesh has an inlet of its own,
    /// and the wind tunnel's is on a side of a domain that mesh does not have: with both in the
    /// region, the one that is not there would count as the flow's. So when the region has an
    /// inlet on the mesh, those that are not on it are put aside with their settings
    /// ([`Setup::other_inlets`]), and they come back with their mesh. The flow keeps its speed: a
    /// wind tunnel's main inlet takes the tunnel's.
    /// For when the mesh changes, not for every sync: a case as it was saved stays as it is.
    pub fn inlets_follow_the_mesh(&mut self) {
        self.note_meshes();
        if self.setup.regions.is_empty() {
            return;
        }
        let (back, mut aside): (Vec<_>, Vec<_>) = std::mem::take(&mut self.setup.other_inlets).into_iter().partition(|b| self.on_mesh(b));
        let boundaries = &mut self.setup.regions.0[0].boundaries;
        let moved = !back.is_empty();
        for mut b in back.into_iter().rev() {
            // a surface you gave another boundary since is that one's
            if b.surfaces.iter().any(|s| boundaries.iter().any(|x| x.name == *s || x.surfaces.contains(s))) {
                aside.push(b);
                continue;
            }
            b.name = boundaries.unique_name(&b.name);
            // first in the list, where the template has its inlet
            boundaries.0.insert(0, b);
        }
        let own = std::mem::take(&mut boundaries.0);
        if own.iter().any(|b| b.kind.lets_flow_in() && self.on_mesh(b)) {
            let (off, on): (Vec<_>, Vec<_>) = own.into_iter().partition(|b| b.kind.lets_flow_in() && !self.on_mesh(b));
            aside.extend(off);
            self.setup.regions.0[0].boundaries.0 = on;
        } else {
            self.setup.regions.0[0].boundaries.0 = own;
        }
        self.setup.other_inlets = aside;
        if moved && self.is_tunnel_region() {
            let speed = self.tunnel.speed;
            let main = self.setup.regions.get(0).and_then(main_inlet).map(|b| b.name.clone());
            let main = main.and_then(|n| self.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == n));
            if let Some(BoundaryKind::Inlet { speed: s, .. }) = main.map(|b| &mut b.kind) {
                if *s != speed {
                    *s = speed;
                    self.setup.refresh_auto();
                }
            }
        }
    }

    /// The directions of the standard force reports on the mesh in use: along the flow, up and
    /// sideways. In a wind tunnel those are X, Z and Y. On a 2D mesh the flow is in X and Y: the
    /// drag is along the flow that comes in and the lift square to it, and there is no side force
    /// (Z, out of the plane).
    pub fn standard_directions(&self) -> [[f64; 3]; 3] {
        if self.two_d().is_none() {
            return [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]];
        }
        let flow = self.flows_in().map(|(_, d)| d).find(|d| d[2] == 0.0).unwrap_or([1.0, 0.0, 0.0]);
        [flow, [0.0 - flow[1], flow[0], 0.0], [0.0, 0.0, 1.0]]
    }

    /// What the case has from the mesh it runs on now, for [`Case::follow_the_mesh`].
    pub fn before_the_mesh_changes(&self) -> MeshBefore {
        MeshBefore { directions: self.standard_directions(), run: self.solver.method.run_kind(), level: crate::preflight::steady_level(self) }
    }

    /// The solver runs on another mesh now; `was` is what the case had from the one before
    /// ([`Case::before_the_mesh_changes`]). The inlets follow it ([`Case::inlets_follow_the_mesh`]), and so do the
    /// standard force reports that had the directions of the one before: the lift of a 2D wing
    /// section is along Y, where a wind tunnel's is along Z. A steady run that had its length from
    /// the fidelity of the one before gets that of the new one. What you set yourself stays.
    pub fn follow_the_mesh(&mut self, was: MeshBefore) {
        self.inlets_follow_the_mesh();
        if (was.run, self.solver.method.run_kind()) == (RunKind::Steady, RunKind::Steady) {
            crate::preflight::length_follows_the_mesh(self, was.level);
        }
        self.turn_reports(was.directions, self.standard_directions());
    }

    /// Imported mesh `i` is about to go: the boundaries on its surfaces alone go with it, as a run
    /// cannot start with a boundary on a surface nothing has, and others let go of its surfaces.
    pub(crate) fn boundaries_leave_with(&mut self, i: usize) {
        let surfaces = |m: &MeshSpec| match &m.kind {
            MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } } => surfaces.iter().map(|s| s.name.clone()).collect(),
            _ => vec![],
        };
        let mut kept = self.setup.surfaces();
        kept.extend(self.meshes.iter().enumerate().filter(|(j, _)| *j != i).flat_map(|(_, m)| surfaces(m)));
        let gone: Vec<String> = self.meshes.get(i).map(surfaces).unwrap_or_default().into_iter().filter(|s| !kept.contains(s)).collect();
        let stays = |b: &mut Boundary| {
            if b.surfaces.is_empty() {
                return !gone.contains(&b.name);
            }
            b.surfaces.retain(|s| !gone.contains(s));
            !b.surfaces.is_empty()
        };
        let mut left = vec![];
        for r in self.setup.regions.0.iter_mut() {
            r.boundaries.0.retain_mut(|b| {
                let stays = stays(b);
                if !stays {
                    left.push(NodePath::new(&["regions", &r.name, &b.name]).0);
                }
                stays
            });
        }
        self.setup.other_inlets.retain_mut(stays);
        for node in left {
            self.drop_bindings_under(&node);
        }
    }

    /// What a change of mesh did to the rest of the case since it was `before`, in words, for the
    /// person who made it: the inlets that came back and those put aside, the reports that turned,
    /// when the run stops ([`Case::follow_the_mesh`]), and the boundaries that went with a deleted
    /// mesh.
    pub fn followed_the_mesh(&self, before: &Case) -> Vec<String> {
        let mut said = self.boundaries_moved(&before.setup);
        said.extend(self.reports_turned(before));
        let length = |c: &Case| (c.solver.method.run_kind() == RunKind::Steady).then(|| crate::preflight::steady_length(c)).flatten();
        if let (Some(now), Some(was)) = (length(self), length(before)) {
            if now != was {
                said.push(format!("the run {now}"));
            }
        }
        said
    }

    /// The force reports that have another direction than in `before`, in words: "Drag force" is along the flow now.
    pub fn reports_turned(&self, before: &Case) -> Vec<String> {
        let direction = |r: &Report| match r.kind {
            ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } => Some(direction),
            _ => None,
        };
        let [flow, lift, _] = self.standard_directions();
        let mut turned: Vec<(String, Vec<String>)> = vec![];
        for r in self.reports.iter() {
            let (Some(now), Some(was)) = (direction(r), before.reports.by_name(&r.name).and_then(direction)) else { continue };
            if now == was {
                continue;
            }
            let how = match now {
                [1.0, 0.0, 0.0] => "along X now".to_string(),
                [0.0, 1.0, 0.0] => "along Y now".to_string(),
                [0.0, 0.0, 1.0] if self.two_d().is_some() => "along Z now, which a 2D flow has none of".to_string(),
                [0.0, 0.0, 1.0] => "along Z now".to_string(),
                d if d == flow => "along the flow now".to_string(),
                d if d == lift => "square to the flow now".to_string(),
                d => format!("along ({}) now", d.map(|x| ((x * 1e3).round() / 1e3).to_string()).join(", ")),
            };
            let name = format!("\"{}\"", r.name);
            match turned.iter_mut().find(|(a, _)| *a == how) {
                Some((_, names)) => names.push(name),
                None => turned.push((how, vec![name])),
            }
        }
        turned.iter().map(|(how, names)| format!("{} {} {how}", listed(names), if names.len() == 1 { "is" } else { "are" })).collect()
    }

    fn boundaries_moved(&self, before: &Setup) -> Vec<String> {
        let same = |a: &Boundary, b: &Boundary| a.name == b.name && a.surfaces == b.surfaces;
        let among = |v: &[Boundary], b: &Boundary| v.iter().any(|x| same(x, b));
        let aside = &self.setup.other_inlets;
        let there: Vec<&Boundary> = self.setup.regions.get(0).map(|r| r.boundaries.iter().collect()).unwrap_or_default();
        let mut said = vec![];
        for b in before.other_inlets.iter().filter(|b| !among(aside, b)) {
            match there.iter().find(|x| x.surfaces == b.surfaces && x.kind.lets_flow_in()).map(|x| (&x.name, &x.kind)) {
                Some((name, BoundaryKind::Inlet { speed, .. })) => {
                    said.push(format!("\"{name}\" is back as the inlet, at {}", Quantity::format(*speed, "m/s").unwrap_or_default()))
                }
                Some((name, _)) => said.push(format!("\"{name}\" is back as the inlet")),
                None => {}
            }
        }
        for b in aside.iter().filter(|b| !among(&before.other_inlets, b)) {
            said.push(format!("\"{}\" is not on this mesh: it is put aside with its settings, and comes back with the mesh it is on", b.name));
        }
        let gone: Vec<String> = before
            .regions
            .iter()
            .flat_map(|r| r.boundaries.iter().filter(|b| self.setup.regions.by_name(&r.name).is_some_and(|n| n.boundaries.by_name(&b.name).is_none())))
            .chain(&before.other_inlets)
            .filter(|b| !aside.iter().any(|a| a.name == b.name) && !there.iter().any(|x| x.surfaces == b.surfaces))
            .map(|b| format!("\"{}\"", b.name))
            .collect();
        if !gone.is_empty() {
            said.push(format!("{} went with the mesh {} on", listed(&gone), if gone.len() == 1 { "it was" } else { "they were" }));
        }
        said
    }

    fn sync_setup_with(&mut self, always: bool) -> Vec<String> {
        // boundaries may list the imported meshes' surfaces
        self.note_meshes();
        self.tunnel_follows_inlet();
        self.tunnel_follows_material();
        let c = self.follow_the_tunnel(always);
        self.setup.fill_in_turbulence();
        self.inlet_synced = Memo(self.main_inlet_speed());
        self.fit_reports();
        self.criterion_follows_the_answer();
        self.reports_follow_the_flow();
        c
    }

    /// What a run is mostly made for changes with the setup: how hot a part gets, once it makes heat
    /// and a report says so ([`Case::headline_report`]). The criterion that the fidelity gave a
    /// steady run then goes on to it, as the run would stop on the drag long before the part is
    /// warm. One you made or changed stays.
    fn criterion_follows_the_answer(&mut self) {
        let now = self.headline_report().map(|r| r.name.clone());
        let was = std::mem::replace(&mut self.answer_synced, Memo(now.clone())).0;
        let (Some(was), Some(now)) = (was, now) else { return };
        let Some(level) = crate::preflight::steady_level(self).filter(|_| was != now) else { return };
        let Some(i) = self.stopping.iter().position(|c| c.kind.report() == Some(&was) && crate::preflight::made_by(level, c)) else { return };
        self.stopping.remove(i);
        if !self.stopping.iter().any(|c| c.kind.report() == Some(&now)) {
            crate::preflight::watch_the_answer(self, level);
        }
    }

    fn follow_the_tunnel(&mut self, always: bool) -> Vec<String> {
        let now = self.tunnel_as_set();
        // what the template makes, besides the parts and the surfaces their wall takes
        let same = |a: &TunnelOpts, b: &TunnelOpts| {
            a.stl == b.stl && a.scale == b.scale && a.speed == b.speed && a.nu == b.nu && a.rho == b.rho && is_inside(a) == is_inside(b) && template_fluid(a) == template_fluid(b)
        };
        if same(&now, &self.template_inputs) {
            if always || now.parts != self.template_inputs.parts {
                self.follow_the_parts(&now);
            }
            return vec![];
        }
        let (made_of_parts, was_parts) = (!now.parts.is_empty(), !self.template_inputs.parts.is_empty());
        let before = self.setup.surfaces();
        let mut old = Case::template_setup(&self.template_inputs, Some(&self.setup));
        let fresh = Case::template_setup(&now, Some(&self.setup));
        // From the one STL part to parts (also when a case is read: its parts are not in the
        // template's inputs then), `old` is the STL part's setup, not the one the setup was
        // made from: the parts' wall takes their surfaces below instead, and a wall you changed
        // is no conflict.
        let to_parts = made_of_parts && !was_parts;
        let turned = is_inside(&now) != is_inside(&self.template_inputs);
        if turned {
            turn(&mut self.setup, &fresh);
        }
        if !to_parts {
            follow_surfaces(&mut self.setup, &mut old, &fresh);
        }
        follow_boundaries(&mut self.setup, &old, &fresh);
        follow_start(&mut self.setup, &old, &fresh);
        let mut c = self.setup.rebuild_from(&old, &fresh);
        if to_parts || turned {
            c.clear();
        }
        follow_template_parts(&mut self.setup, &old, &fresh, made_of_parts);
        if (made_of_parts || was_parts) && (turned || self.setup.surfaces() != before) {
            walls_take_the_parts(&mut self.setup, &fresh);
        }
        self.template_inputs = template_inputs(&now);
        c
    }

    /// The tunnel's parts changed, or a part's file names its pieces anew, and its other settings
    /// did not: the setup's parts follow the tunnel's, the boundaries the template made as it
    /// made them take the surfaces it makes now, the tunnel's other boundaries let go of names
    /// that are gone, and the parts' wall takes the new ones ([`walls_take_the_parts`]). Nothing
    /// else is made again. Of the template's inputs only the parts change: a case still equals
    /// its saved self when a setting the template does not use (the grid) changed and changed
    /// back.
    fn follow_the_parts(&mut self, now: &TunnelOpts) {
        let (made_of_parts, was_parts) = (!now.parts.is_empty(), !self.template_inputs.parts.is_empty());
        let before = self.setup.surfaces();
        let mut old = Case::template_setup(&self.template_inputs, Some(&self.setup));
        let fresh = Case::template_setup(now, Some(&self.setup));
        // from the one STL part to parts (also when a case is read: its parts are not in the
        // template's inputs then), a wall you changed is not compared with the STL part's: the
        // parts' wall takes their surfaces below
        let to_parts = made_of_parts && !was_parts;
        if !to_parts {
            follow_surfaces(&mut self.setup, &mut old, &fresh);
        }
        follow_boundaries(&mut self.setup, &old, &fresh);
        follow_template_parts(&mut self.setup, &old, &fresh, made_of_parts);
        // a part the template made, as it makes it now (the STL part, when the parts gave way)
        for f in fresh.parts.iter() {
            if let Some(p) = self.setup.parts.0.iter_mut().find(|p| p.name == f.name && p.provenance.rebuildable()) {
                *p = f.clone();
            }
        }
        for f in fresh.regions.iter() {
            let Some(r) = self.setup.regions.find(&f.name) else { continue };
            for b in self.setup.regions.0[r].boundaries.0.iter_mut().filter(|b| b.provenance.rebuildable()) {
                if let Some(fb) = f.boundaries.by_name(&b.name) {
                    b.surfaces = fb.surfaces.clone();
                }
            }
        }
        if (made_of_parts || was_parts) && self.setup.surfaces() != before {
            walls_take_the_parts(&mut self.setup, &fresh);
        }
        self.template_inputs.parts = now.parts.clone();
    }

    /// Show the physics' turbulence model and time scheme in the finite-volume solver method:
    /// the run uses the physics, the solver method tells what it will do. LES has no RANS
    /// model, so the method keeps its last one and the run explains the conflict.
    /// A change between steady and transient brings the stopping criteria of the new kind of
    /// run ([`Case::adapt_criteria`]).
    pub fn sync_solver_from_physics(&mut self) {
        let Some(c) = self.setup.regions.get(0).and_then(|r| self.setup.physics.by_name(&r.physics)).or(self.setup.physics.get(0)) else {
            return;
        };
        let (t, time) = (c.turbulence, c.time);
        let (before, level) = (self.solver.method.run_kind(), crate::preflight::steady_level(self));
        if let SolverMethod::FvDensity { time: st, .. } = &mut self.solver.method {
            *st = if time == fluidcraft_case::setup::Time::Steady { TimeScheme::Steady } else { TimeScheme::Transient };
        }
        if let SolverMethod::FvRans { time: st, turbulence } = &mut self.solver.method {
            if let Some(m) = RansModel::of(t) {
                *turbulence = m;
            }
            *st = if time == fluidcraft_case::setup::Time::Steady { TimeScheme::Steady } else { TimeScheme::Transient };
        }
        self.adapt_criteria(before, level);
    }

    /// Give the stopping criteria to a run of another kind than `before` (the solver or the
    /// physics' time changed): the automatic criteria of `before` that are as FluidCraft made
    /// them and that the new kind does not have go, and the new kind's automatic criteria that
    /// the case lacks come ([`crate::case::automatic_criteria`]). Criteria you made or changed
    /// stay, but a convergence criterion with a window in seconds takes a steady run's default
    /// window in iterations ([`converged_default`]): a steady run counts iterations, not time.
    /// What the fidelity `level` gave the steady run before goes with it
    /// ([`crate::preflight::steady_level`]), and the new kind of run gets the length of the
    /// fidelity the case has now ([`crate::preflight::set_level`]).
    /// Returns the names of the criteria added.
    pub fn adapt_criteria(&mut self, before: RunKind, level: Option<crate::preflight::Level>) -> Vec<String> {
        let now = self.solver.method.run_kind();
        if now == before {
            return vec![];
        }
        let keep = automatic_criteria(now);
        let old = automatic_criteria(before);
        self.stopping.0.retain(|c| keep.contains(c) || !(old.contains(c) || level.is_some_and(|l| crate::preflight::made_by(l, c))));
        if now == RunKind::Steady {
            for c in self.stopping.0.iter_mut() {
                if let StopKind::Asymptotic { report, basis: Basis::Time, .. } = &c.kind {
                    c.kind = converged_default(report, now, None);
                }
            }
        }
        let mut added = self.add_automatic_criteria();
        let n = self.stopping.len();
        crate::preflight::follow_level(self);
        added.extend(self.stopping.iter().skip(n).map(|c| c.name.clone()));
        added
    }

    /// Add the automatic criteria of the case's kind of run that it lacks: for a steady run a
    /// residual limit when it has none, and maximum steps when nothing limits the run; for a
    /// finite-volume run in time the inner-iteration criteria of the kinds it has none of.
    /// Returns the names of the criteria added.
    pub fn add_automatic_criteria(&mut self) -> Vec<String> {
        let kind = self.solver.method.run_kind();
        let mut added = vec![];
        for c in automatic_criteria(kind) {
            let missing = match c.kind {
                StopKind::Residual { .. } => !self.stopping.iter().any(|x| matches!(x.kind, StopKind::Residual { .. })),
                StopKind::Steps { .. } => !limits_run(&self.stopping, kind),
                _ => !self.stopping.iter().any(|x| std::mem::discriminant(&x.kind) == std::mem::discriminant(&c.kind)),
            };
            if missing {
                let i = self.stopping.add(c);
                added.push(self.stopping.get(i).expect("added").name.clone());
            }
        }
        added
    }

    /// Show the rules a case file from before 0.10 stopped its runs at without showing them:
    /// a steady finite-volume run also stopped when every residual was below 1e-5, and after
    /// 2000 iterations when no criterion limited it. They become the criteria "Residual limit"
    /// and "Maximum steps" (when the case has no residual limit, and no step or wall-clock
    /// limit), so it runs as it did and shows why it stops. A finite-volume run in time ended
    /// each time step after 20 inner iterations or once its residuals were below 1e-5: they
    /// become "Maximum inner iterations" and "Inner residuals below". Its convergence criteria,
    /// whose windows counted iterations (a steady run's time), say iterations. Returns what was
    /// added, for the Output; nothing for a case that shows its rules already.
    pub fn show_hidden_criteria(&mut self) -> Vec<String> {
        if self.solver.criteria_shown {
            return vec![];
        }
        self.solver.criteria_shown = true;
        // a steady run's time was its iteration count: a convergence window in "seconds"
        // counted iterations, and says so now
        if self.solver.method.run_kind() == RunKind::Steady {
            for c in self.stopping.0.iter_mut() {
                if let StopKind::Asymptotic { basis, .. } = &mut c.kind {
                    *basis = Basis::Iterations;
                }
            }
        }
        let added = self.add_automatic_criteria();
        if added.is_empty() {
            return vec![];
        }
        let what: Vec<String> = added
            .iter()
            .filter_map(|n| self.stopping.by_name(n))
            .map(|c| format!("\"{}\" ({})", c.name, c.kind.describe()))
            .collect();
        vec![format!(
            "stopping criteria: this case is from an older FluidCraft, whose {} also followed rules the stopping criteria did not show; they are criteria now: {}",
            self.solver.method.run_kind().runs(),
            what.join(" and ")
        )]
    }

    /// The equations whose residuals a run of the case reports, named as the solver names
    /// them, for the residual monitor before a run has any and for residual limits: continuity
    /// and X/Y/Z momentum on the lattice; continuity on the density-based solver; pressure and
    /// the water volume error with a free surface; otherwise X/Y/Z momentum (Ux, Uy, Uz), p,
    /// continuity, the turbulence model's variables (k, omega, epsilon, nu_tilde,
    /// intermittency), energy and the passive scalars.
    pub fn residual_equations(&self) -> Vec<String> {
        let names = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        match self.solver.method {
            SolverMethod::Lbm { .. } => return names(&["continuity", "x-momentum", "y-momentum", "z-momentum"]),
            SolverMethod::FvDensity { .. } => return names(&["continuity"]),
            SolverMethod::FvRans { .. } => {}
        }
        let Some(p) = self.setup.regions.get(0).and_then(|r| self.setup.physics.by_name(&r.physics)) else {
            return vec![];
        };
        if p.free_surface() {
            return names(&["pressure", "water volume error"]);
        }
        let mut v = names(&["Ux", "Uy", "Uz", "p", "continuity"]);
        v.extend(names(p.turbulence_variables()));
        if p.energy.is_some() {
            v.push("energy".into());
        }
        v.extend(p.scalars.iter().map(|s| s.name.clone()));
        v
    }

    /// The case's residual plot: the first plot of residuals, if it has one.
    pub fn residual_plot(&self) -> Option<&Monitor> {
        self.monitors.iter().find(|m| m.residuals)
    }

    /// How the case's residual plot scales the residuals: how a steady run's Residual limit reads
    /// them and its iteration table prints them (as the solver scales them without a residual
    /// plot), so the numbers you see are the numbers that stop the run.
    pub fn residual_normalisation(&self) -> Normalisation {
        self.residual_plot().map_or(Normalisation::Solver, |m| m.normalisation)
    }

    /// A new case from a template.
    pub fn from_template(t: &TemplateInputs) -> Case {
        match t {
            TemplateInputs::InternalFlow(i) => Case::from_template(&TemplateInputs::WindTunnel(i.tunnel())),
            TemplateInputs::WindOnBuilding(b) => Case::from_template(&TemplateInputs::WindTunnel(b.tunnel())),
            TemplateInputs::HotPart(h) => Case::from_template(&TemplateInputs::WindTunnel(h.tunnel())),
            TemplateInputs::WindComfort(w) => Case::from_template(&TemplateInputs::WindTunnel(w.tunnel())),
            TemplateInputs::WindTunnel(w) => {
                let mut o = TunnelOpts::default();
                if let Some(p) = &w.part {
                    o.stl = p.clone();
                }
                if let Some(s) = w.scale {
                    o.scale = s;
                }
                if let Some(v) = w.speed {
                    o.speed = v;
                }
                if let Some((nu, rho)) = w.fluid.as_deref().and_then(WindTunnel::fluid_properties) {
                    (o.nu, o.rho) = (nu, rho);
                }
                Case::starting(o)
            }
            TemplateInputs::FreeFallLifeboat(l) => {
                let mut o = TunnelOpts { stl: l.hull.clone(), scale: l.scale, ..TunnelOpts::default() };
                // the tunnel table is not used by this case, but keep its fluid honest
                if let Some(w) = fluidcraft_case::setup::material(&l.water) {
                    o.rho = w.density;
                    o.nu = w.nu();
                }
                let mut c = Case::from_tunnel(o);
                // the sea and its mesh are sized from the hull length: read it from the hull
                let mut l = l.clone();
                if l.hull_length.is_none() {
                    l.hull_length = crate::stl::read_stl(&l.hull).ok().filter(|t| !t.is_empty()).map(|t| {
                        let (lo, hi) = crate::geometry::TriMesh::new(t).aabb();
                        (hi[0] - lo[0]) * l.scale
                    });
                }
                c.setup = templates::free_fall_lifeboat(&l);
                let mesh = MeshSpec::new("Automated mesh", MeshKind::Polyhedral { source: PolySource::automated() });
                c.meshes = [mesh].into_iter().collect();
                c.solver = SolverSpec {
                    mesh: "Automated mesh".into(),
                    method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::KOmegaSst },
                    collision_choice: None,
                    precision: None,
                    autosave: None,
                    save_fields: None,
                    criteria_shown: true,
                    step_size: None,
                    numerics: Default::default(),
                    linear_solver: Default::default(),
                    amg: Default::default(),
                };
                // fall from the rail plus a few seconds of dive and rise
                let fall = (2.0 * l.drop_height.max(0.0) / 9.80665).sqrt();
                let t_end = ((fall + 4.0) * 10.0).ceil() / 10.0;
                c.stopping = std::iter::once(StopCriterion::new(StopKind::PhysicalTime { seconds: t_end })).chain(automatic_criteria(RunKind::Transient)).collect();
                c.scenes.0.retain(|s| !matches!(s.kind, crate::case::SceneKind::VelocityHorizontal | crate::case::SceneKind::VelocityVertical));
                c.reports.0.clear();
                c.monitors.0.clear();
                c
            }
        }
    }
}

/// The box of a block mesh around a part spanning `lo..hi` (m): the region's `domain`, or with
/// an automatic one the lattice's own tunnel ([`crate::tunnel::extents`]).
pub fn block_box(lo: [f64; 3], hi: [f64; 3], domain: Option<&fluidcraft_case::setup::Domain>) -> ([f64; 3], [f64; 3]) {
    let size = [0, 1, 2].map(|a| hi[a] - lo[a]);
    let e = crate::tunnel::extents(size, domain);
    ([0, 1, 2].map(|a| lo[a] - e[a][0]), [0, 1, 2].map(|a| hi[a] + e[a][1]))
}

/// The polyhedral mesh a finite-volume run uses, made from a mesh object's source. A block is
/// the box of the region's `domain` around the part ([`block_box`]), with its sides named by the
/// case's domain surfaces ("domain/x-", …) so they join the boundaries that list them.
/// `part_box` is the part's bounding box in metres.
pub fn poly_mesh(
    source: &crate::case::PolySource,
    part_box: Option<([f64; 3], [f64; 3])>,
    domain: Option<&fluidcraft_case::setup::Domain>,
) -> Result<fluidcraft_mesh::PolyMesh, String> {
    use crate::case::PolySource;
    use fluidcraft_case::setup::DOMAIN_SURFACES;
    use fluidcraft_mesh::{block::BlockMesh, PatchKind};
    match source {
        PolySource::Block { cells } => {
            let (lo, hi) = part_box.ok_or("a block mesh is made around the part: import the part first")?;
            let (min, max) = block_box(lo, hi, domain);
            let mut b = BlockMesh::new(*cells, min, max);
            for (i, name) in DOMAIN_SURFACES.iter().enumerate() {
                b = b.side(i, name, PatchKind::Patch);
            }
            b.build().map_err(|e| e.to_string())
        }
        PolySource::File { path, unit, thickness_2d, .. } => {
            let scale = unit.metres();
            if path.is_file() {
                // a Fluent, CGNS or STAR-CCM+ file: say what it is and what to do
                fluidcraft_mesh::gmsh::check_format(path).map_err(|e| format!("{}: {e}", path.display()))?;
            }
            let r = if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("msh")) {
                // 2D files are extruded one cell thick, in the file's unit before it is scaled
                fluidcraft_mesh::gmsh::read(path, thickness_2d.unwrap_or(crate::case::THICKNESS_2D) / scale)
            } else {
                let dir = if path.join("constant/polyMesh").is_dir() { path.join("constant/polyMesh") } else { path.clone() };
                fluidcraft_mesh::foam::read(&dir)
            };
            let mut m = r.map_err(|e| format!("{}: {e}", path.display()))?;
            if scale != 1.0 {
                let points = m.points().iter().map(|p| p.map(|v| v * scale)).collect();
                m.set_points(points);
            }
            Ok(m)
        }
        PolySource::Automated { .. } => Err("the automated mesh is made from the whole case: mesh it through fluidcraft_api::mesh::make".into()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::Edit;
    use fluidcraft_case::setup::{BoundaryKind, BoundaryType, SetupEdit};

    #[test]
    fn tunnel_settings_flow_into_the_setup() {
        let mut c = Case::default();
        assert!(c.setup.issues().iter().all(|i| !i.is_error()));
        c.tunnel.speed = 25.0;
        assert!(c.sync_setup().is_empty());
        let r = c.setup.regions.get(0).unwrap();
        assert_eq!(r.boundaries.by_name("Inlet").unwrap().kind, BoundaryKind::inlet(25.0, [1.0, 0.0, 0.0]));
        assert_eq!(c.setup.physics.get(0).unwrap().initial, Initial::Uniform { velocity: [25.0, 0.0, 0.0] });
        // the fluid is the physics' material, the library's air in a new case: values set on
        // the tunnel go to the material, and another material picked is the tunnel's fluid
        let air = fluidcraft_case::setup::material("Air").unwrap();
        assert_eq!(c.tunnel_material().map(|m| (m.density, m.viscosity)), Some((air.density, air.viscosity)));
        assert_eq!((c.tunnel.nu, c.tunnel.rho), (air.nu(), air.density));
        (c.tunnel.nu, c.tunnel.rho) = (2.0e-5, 1.1);
        c.sync_setup();
        let m = c.tunnel_material().unwrap();
        assert_eq!((m.name.as_str(), m.density), ("Air", 1.1));
        assert!((m.viscosity - 2.2e-5).abs() < 1e-18 && c.setup.materials.len() == 1);
        let water = fluidcraft_case::setup::material("Water").unwrap();
        let pick = |m: &str| SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: None,
            turbulence: None,
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: Some(fluidcraft_case::setup::Phases::Single { material: m.into() }),
            initial: None,
            equation_of_state: None,
            reference_pressure: None,
        };
        c.setup.apply(pick("Water")).unwrap();
        c.sync_setup();
        assert_eq!((c.tunnel.nu, c.tunnel.rho), (water.nu(), water.density));
        assert_eq!(c.tunnel_opts().fluid.map(|m| m.name), Some("Water".into()));
        assert!(c.issues().iter().all(|i| !i.is_error()), "{:?}", c.issues());

        // a user-changed inlet stays and is reported when the speed changes
        c.setup
            .apply(SetupEdit::SetBoundary {
                region: "Tunnel".into(),
                name: "Inlet".into(),
                kind: Some(BoundaryKind::inlet(3.0, [1.0, 0.0, 0.0])),
                surfaces: None,
                damping: None,
            })
            .unwrap();
        c.tunnel.speed = 30.0;
        let conflicts = c.sync_setup();
        assert_eq!(conflicts.len(), 1, "{conflicts:?}");

        // round trip through the case file
        let back = Case::from_toml(&c.to_toml().unwrap()).unwrap();
        assert_eq!(back.setup, c.setup);
        // edits also sync first
        let mut d = Case::default();
        d.tunnel.speed = 5.0;
        d.apply(Edit::EnableStop { name: d.stopping.get(0).unwrap().name.clone(), enabled: true }).unwrap();
        assert_eq!(d.setup.physics.get(0).unwrap().initial, Initial::Uniform { velocity: [5.0, 0.0, 0.0] });
    }

    /// A rough ground under the wind takes no friction off it in the lattice solver, which has
    /// no rough wall; a smooth ground, or a rough one without a wind, stays a no-slip wall.
    #[test]
    fn a_rough_ground_under_a_wind_takes_no_friction_off_it_in_the_lattice() {
        use fluidcraft_case::roughness::WallRoughness;
        let mut c = Case::default();
        c.sync_setup();
        let ground = "Tunnel sides \u{2212}Z";
        c.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        c.setup.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: ground.into(), kind: Some(BoundaryKind::Wall { slip: false }), surfaces: None, damping: None }).unwrap();
        let rough = |c: &mut Case, on: bool| {
            c.setup.apply(SetupEdit::SetBoundaryRoughness { region: "Tunnel".into(), name: ground.into(), roughness: on.then(|| WallRoughness::roughness_length(1.0)) }).unwrap();
        };
        rough(&mut c, true);
        assert_eq!(c.tunnel_faces().kinds[2][0], Face::Wall, "without a wind it is a wall");
        let wind = fluidcraft_case::wind::WindProfile { reference_height: 10.0, roughness_length: 1.0, ground: None, gusts: None };
        c.setup.apply(SetupEdit::SetBoundaryWind { region: "Tunnel".into(), name: "Inlet".into(), wind: Some(wind) }).unwrap();
        assert_eq!(c.tunnel_faces().kinds[2][0], Face::Symmetry);
        // and the case does not say the roughness goes unused
        let i = c.issues();
        assert!(i.iter().all(|i| i.rule != "boundary.roughness_unused"), "{i:?}");
        rough(&mut c, false);
        assert_eq!(c.tunnel_faces().kinds[2][0], Face::Wall, "a smooth ground is what it says");
    }

    /// The lattice solver's outer faces are the wind tunnel's boundaries, whatever you made
    /// of them: renamed, retyped, split.
    #[test]
    fn the_lattice_takes_the_tunnels_boundaries() {
        let mut c = Case::default();
        c.sync_setup();
        let f = c.tunnel_faces();
        assert_eq!(f.kinds, [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Symmetry; 2]], "slip sides are mirrors");
        assert_eq!(f.velocity[0][0], [c.tunnel.speed, 0.0, 0.0]);
        let set = |name: &str, kind: BoundaryKind| SetupEdit::SetBoundary { region: "Tunnel".into(), name: name.into(), kind: Some(kind), surfaces: None, damping: None };
        c.setup.apply(set("Tunnel sides", BoundaryKind::Wall { slip: false })).unwrap();
        assert_eq!(c.tunnel_faces().kinds[1], [Face::Wall; 2]);
        c.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        c.setup.apply(set("Tunnel sides +Z", BoundaryKind::Outlet { pressure: 0.0 })).unwrap();
        c.setup.apply(set("Tunnel sides \u{2212}Y", BoundaryKind::Symmetry)).unwrap();
        let f = c.tunnel_faces();
        assert_eq!(f.kinds, [[Face::Velocity, Face::Pressure], [Face::Symmetry, Face::Wall], [Face::Wall, Face::Pressure]]);
        // renamed, the inlet is still the tunnel's main inlet
        rename_boundary(&mut c, "Inlet", "Upstream");
        assert_eq!(c.tunnel_faces().kinds[0][0], Face::Velocity);
        // a second inlet on the floor blows at its own speed, scaled with the tunnel's
        c.setup.apply(set("Tunnel sides \u{2212}Z", BoundaryKind::inlet(2.0, [0.0, 0.0, 1.0]))).unwrap();
        let f = c.tunnel_faces();
        assert_eq!(f.kinds[2][0], Face::Velocity);
        assert_eq!(f.velocity[2][0], [0.0, 0.0, 2.0]);
        // given normal to the boundary, it blows into the tunnel whatever its direction says
        let normal = BoundaryKind::Inlet { speed: 2.0, direction: [1.0, 0.0, 0.0], given: fluidcraft_case::setup::InletGiven::Normal };
        c.setup.apply(set("Tunnel sides \u{2212}Z", normal)).unwrap();
        assert_eq!(c.tunnel_faces().velocity[2][0], [0.0, 0.0, 2.0]);
        assert!(c.issues().iter().all(|i| i.rule != "lbm.boundary_unsupported"), "{:?}", c.issues());
        // a calm sea is beyond the lattice: the case says so, with the fix
        c.setup.apply(set("Outlet", BoundaryKind::CalmSea { level: 0.0, pressure: 0.0 })).unwrap();
        let i = c.issues().into_iter().find(|i| i.rule == "lbm.boundary_unsupported").expect("flagged");
        assert!(i.is_error() && i.node.0 == "regions/Tunnel/Outlet", "{i:?}");
    }

    fn rename_boundary(c: &mut Case, from: &str, to: &str) {
        let r = &mut c.setup.regions.0[0];
        let i = r.boundaries.find(from).unwrap();
        r.boundaries.0[i].name = to.into();
    }

    /// The tunnel's speed and its main inlet's are one value: set either, the other follows,
    /// and nothing is reported as a conflict.
    #[test]
    fn the_free_stream_is_the_tunnel_speed_and_the_inlet_speed() {
        let mut c = Case::default();
        c.sync_setup();
        let inlet = |c: &Case| match c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind {
            BoundaryKind::Inlet { speed, .. } => speed,
            _ => f64::NAN,
        };
        // the inlet's speed, as its panel sets it: the tunnel follows, the inlet is the template's again
        let set = SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Inlet".into(), kind: Some(BoundaryKind::inlet(4.0, [1.0, 0.0, 0.0])), surfaces: None, damping: None };
        c.setup.apply(set).unwrap();
        assert!(c.sync_setup().is_empty());
        assert_eq!(c.tunnel.speed, 4.0);
        assert!(c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().provenance.rebuildable());
        assert_eq!(c.setup.physics.get(0).unwrap().initial, Initial::Uniform { velocity: [4.0, 0.0, 0.0] }, "what the template makes from it follows");
        // the tunnel's speed: the inlet follows, also one you changed otherwise
        let tilted = SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Inlet".into(), kind: Some(BoundaryKind::inlet(4.0, [1.0, 0.1, 0.0])), surfaces: None, damping: None };
        c.setup.apply(tilted).unwrap();
        c.set_free_stream_speed(12.0);
        let conflicts = c.sync_setup();
        assert_eq!(inlet(&c), 12.0);
        assert_eq!(c.tunnel.speed, 12.0);
        assert_eq!(conflicts.len(), 1, "only the direction you changed is yours: {conflicts:?}");
    }

    /// The flow starts at the tunnel's speed also when you changed the physics first (its
    /// turbulence, its fluid, in the same command as the speed, its name): it started at the speed
    /// the tunnel had before. A start of your own stays, and is told of.
    #[test]
    fn the_start_follows_the_tunnel_speed_in_a_physics_you_changed() {
        let physics = |initial: Option<Initial>, fluid: Option<&str>, turbulence| SetupEdit::SetPhysics {
            name: "Fluid".into(),
            time: None,
            turbulence,
            wall_treatment: None,
            gravity: None,
            gravity_off: false,
            phases: fluid.map(|m| fluidcraft_case::setup::Phases::Single { material: m.into() }),
            initial,
            equation_of_state: None,
            reference_pressure: None,
        };
        let start = |c: &Case| c.setup.physics.get(0).unwrap().initial.clone();
        let along = |u: f64| Initial::Uniform { velocity: [u, 0.0, 0.0] };
        let mut c = Case::default();
        c.sync_setup();
        c.setup.apply(physics(None, None, Some(fluidcraft_case::setup::Turbulence::RealizableKEpsilon))).unwrap();
        c.set_free_stream_speed(4.0);
        assert_eq!(c.sync_setup().len(), 1, "the model you picked is named");
        assert_eq!(start(&c), along(4.0));
        assert_eq!(c.setup.physics.get(0).unwrap().turbulence, fluidcraft_case::setup::Turbulence::RealizableKEpsilon);
        // the speed and the fluid at once
        c.setup.apply(physics(None, Some("Water"), None)).unwrap();
        c.set_free_stream_speed(1.0);
        c.sync_setup();
        assert_eq!((start(&c), c.tunnel_material().map(|m| m.name)), (along(1.0), Some("Water".into())));
        // under a name of your own
        let mut named = c.clone();
        named.setup.physics.0[0].name = "Sea".into();
        named.setup.regions.0[0].physics = "Sea".into();
        named.set_free_stream_speed(3.0);
        named.sync_setup();
        assert_eq!((start(&named), named.setup.physics.len()), (along(3.0), 1));
        // a start of your own
        c.setup.apply(physics(Some(along(0.5)), None, None)).unwrap();
        c.set_free_stream_speed(2.0);
        assert_eq!((start(&c), c.sync_setup().len()), (along(0.5), 1));
        assert_eq!(start(&c), along(0.5));
    }

    #[test]
    fn wind_tunnel_template_takes_its_inputs() {
        let t: TemplateInputs = serde_json::from_value(serde_json::json!({"template": "wind_tunnel"})).unwrap();
        assert_eq!(Case::from_template(&t), Case::starting(Default::default()), "no inputs: the default tunnel, on the finite-volume solver");
        let t: TemplateInputs = serde_json::from_value(serde_json::json!({"template": "wind_tunnel", "part": "car.stl", "scale": 0.001, "speed": 30.0, "fluid": "Water"})).unwrap();
        let c = Case::from_template(&t);
        assert_eq!(c.tunnel.stl, std::path::PathBuf::from("car.stl"));
        let water = fluidcraft_case::setup::material("Water").unwrap();
        assert_eq!((c.tunnel.scale, c.tunnel.speed, c.tunnel.nu, c.tunnel.rho), (0.001, 30.0, water.nu(), water.density));
        assert_eq!(c.setup.materials.get(0).unwrap(), &Material { provenance: Provenance::template(templates::WIND_TUNNEL), ..water });
        let inlet = serde_json::to_value(&c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind).unwrap();
        assert_eq!(inlet["speed"], 30.0);
        assert_eq!(serde_json::to_value(TemplateInputs::WindTunnel(WindTunnel::default())).unwrap(), serde_json::json!({"template": "wind_tunnel"}));
    }

    #[test]
    fn the_flow_inside_a_part_starts_as_that_part_in_a_tunnel() {
        let from = |j: serde_json::Value| serde_json::from_value::<TemplateInputs>(j).map(|t| Case::from_template(&t));
        let tunnel = |c: &Case| (c.tunnel.stl.display().to_string(), c.tunnel.scale, c.tunnel.speed, c.tunnel_material().map(|m| m.name));
        // left out they are a pipe's, not a car's
        let c = from(serde_json::json!({"template": "internal_flow", "part": "pipe.stl"})).unwrap();
        assert_eq!(tunnel(&c), ("pipe.stl".into(), 1.0, InternalFlow::SPEED, Some(InternalFlow::FLUID.into())));
        let c = from(serde_json::json!({"template": "internal_flow", "part": "duct.stl", "scale": 0.001, "speed": 8.0, "fluid": "Air"})).unwrap();
        assert_eq!(tunnel(&c), ("duct.stl".into(), 0.001, 8.0, Some("Air".into())));
        // there is no inside without a part
        assert!(from(serde_json::json!({"template": "internal_flow"})).unwrap_err().to_string().contains("part"));
    }

    /// A pipe in a file of its own, with lids on its ends.
    fn closed_pipe(dir: &std::path::Path, name: &str, x: f64) -> crate::parts::Part {
        use crate::inside::tests::{at, closed, pipe};
        let mut p = at(closed(dir, name, &pipe(1.0, 0.06, 0.05)), x);
        if let crate::parts::PartSource::Discrete { file, .. } = &mut p.source {
            *file = dir.join(&*file);
        }
        p
    }

    fn put_fluid(c: &mut Case, domain: Domain) -> Vec<String> {
        c.setup.apply(SetupEdit::SetRegion { name: "Tunnel".into(), physics: None, domain: Some(domain) }).unwrap();
        c.sync_setup_parts()
    }

    /// The boundaries of the case's region with their surfaces.
    fn boundaries(c: &Case) -> Vec<(&str, Vec<&str>)> {
        c.setup.regions.get(0).unwrap().boundaries.iter().map(|b| (b.name.as_str(), b.surfaces.iter().map(String::as_str).collect())).collect()
    }

    #[test]
    fn a_fluid_inside_the_parts_comes_in_and_goes_out_through_their_openings() {
        let d = crate::inside::tests::folder("model_inside");
        let mut c = Case::starting(TunnelOpts { speed: 2.0, parts: vec![closed_pipe(&d, "Pipe", 0.0)], ..TunnelOpts::default() });
        c.sync_setup_parts();
        let around = c.clone();
        let sides = ["domain/y-", "domain/y+", "domain/z-", "domain/z+"].to_vec();
        let all = ["Pipe/Surface", "Pipe/Opening 1", "Pipe/Opening 2"].to_vec();
        assert_eq!(boundaries(&c), [("Inlet", vec!["domain/x-"]), ("Outlet", vec!["domain/x+"]), ("Tunnel sides", sides), ("Part surface", all)]);
        assert!(put_fluid(&mut c, Domain::inside()).is_empty(), "no conflicts");
        let made = [("Inlet", vec!["Pipe/Opening 1"]), ("Outlet", vec!["Pipe/Opening 2"]), ("Part surface", vec!["Pipe/Surface"])];
        assert_eq!(boundaries(&c), made);
        let r = c.setup.regions.get(0).unwrap();
        assert!(matches!(r.boundaries.get(0).unwrap().kind, BoundaryKind::Inlet { speed: 2.0, given: InletGiven::Normal, .. }));
        assert_eq!(c.setup.physics.get(0).unwrap().initial, Initial::Uniform { velocity: [0.0; 3] });
        let i = c.issues();
        assert!(i.iter().all(|i| !i.is_error()), "{i:?}");
        assert_eq!(c.inside().unwrap().unwrap().openings().len(), 2);
        // the speed is still the case's
        c.tunnel.speed = 3.0;
        c.sync_setup();
        assert!(matches!(c.setup.regions.get(0).unwrap().boundaries.get(0).unwrap().kind, BoundaryKind::Inlet { speed: 3.0, given: InletGiven::Normal, .. }));
        // a second pipe on the end of the first: the flow goes on through it
        c.tunnel.parts.push(closed_pipe(&d, "Next", 1.0));
        c.sync_setup_parts();
        assert_eq!(boundaries(&c), [("Inlet", vec!["Pipe/Opening 1"]), ("Outlet", vec!["Next/Opening 2"]), ("Part surface", vec!["Pipe/Surface", "Pipe/Opening 2", "Next/Surface", "Next/Opening 1"])]);
        // lids named after what they are
        c.tunnel.parts.pop();
        let rename = |from: &str, to: &str| crate::surfaceops::SurfaceOp::Rename { from: from.into(), to: to.into() };
        c.tunnel.parts[0].surface_ops.extend([rename("Opening 1", "Outflow"), rename("Opening 2", "Inlet")]);
        c.sync_setup_parts();
        assert_eq!(boundaries(&c), [("Inlet", vec!["Pipe/Inlet"]), ("Outlet", vec!["Pipe/Outflow"]), ("Part surface", vec!["Pipe/Surface"])]);
        // without its lids the pipe's material is the fluid, with nothing to flow through, and back
        // around the parts everything is as it was
        c.tunnel.parts[0].surface_ops.clear();
        c.sync_setup_parts();
        assert_eq!(boundaries(&c), [("Part surface", vec!["Pipe/Surface"])]);
        (c.tunnel.parts, c.tunnel.speed) = (around.tunnel.parts.clone(), 2.0);
        c.sync_setup_parts();
        assert_eq!(boundaries(&c), made);
        assert!(put_fluid(&mut c, Domain::automatic()).is_empty());
        assert_eq!(boundaries(&c), boundaries(&around));
        assert_eq!(c.setup.physics, around.setup.physics);
        assert_eq!(c.setup.regions.get(0).unwrap().boundaries, around.setup.regions.get(0).unwrap().boundaries);
    }

    /// How much an inlet brings is told each of the three ways once the openings are known, and an inlet that gives a flow
    /// makes the case's speed.
    #[test]
    fn a_flow_makes_the_speed_inside_the_parts() {
        let d = crate::inside::tests::folder("model_flow_rate");
        let water = fluidcraft_case::setup::material("Water").unwrap();
        let rho = water.density;
        let mut c = Case::starting(TunnelOpts { speed: 2.0, parts: vec![closed_pipe(&d, "Pipe", 0.0)], nu: water.nu(), rho, ..TunnelOpts::default() });
        c.sync_setup_parts();
        let inflow = |c: &Case| c.inflow(c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap());
        assert_eq!(inflow(&c), None, "around the parts it is not known");
        put_fluid(&mut c, Domain::inside());
        let give = |c: &mut Case, kind: BoundaryKind| {
            c.setup.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Inlet".into(), kind: Some(kind), surfaces: None, damping: None }).unwrap();
            c.sync_setup();
        };
        let f = inflow(&c).unwrap();
        let rho = c.tunnel_material().unwrap().density;
        assert!((f.area / (std::f64::consts::PI * 0.05 * 0.05) - 1.0).abs() < 0.01, "{f:?}");
        assert!(near(f.speed, 2.0) && near(f.volume, 2.0 * f.area) && near(f.mass, rho * f.volume), "{f:?}");
        assert!(c.speed_by_flow().is_none(), "the inlet gives its speed itself");
        // a volume, and a mass
        give(&mut c, BoundaryKind::VolumeFlowInlet { volume_flow_rate: 3.0 * f.area, direction: None });
        assert_eq!((c.tunnel.speed, c.speed_by_flow().map(|(b, _)| b.name.as_str())), (3.0, Some("Inlet")));
        give(&mut c, BoundaryKind::MassFlowInlet { mass_flow_rate: 4.0 * f.area * rho, direction: Some([1.0, 0.0, 0.0]) });
        assert_eq!(c.tunnel.speed, 4.0);
        assert!(near(inflow(&c).unwrap().volume, 4.0 * f.area));
        // one that was set beside it does not stay, as in a file of a version that kept the two apart
        c.tunnel.speed = 1.0;
        c.sync_setup();
        assert_eq!(c.tunnel.speed, 4.0);
        // the mass that a velocity inlet is given makes its speed
        give(&mut c, BoundaryKind::Inlet { speed: 2.0, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal });
        assert_eq!((c.tunnel.speed, c.speed_by_flow()), (2.0, None));
        c.setup.regions.0[0].boundaries.0[0].mass_flow = Some(5.0 * f.area * rho);
        c.sync_setup();
        assert_eq!((c.tunnel.speed, c.speed_by_flow().map(|(_, f)| (1e6 * f.speed).round())), (5.0, Some(5e6)));
        c.setup.regions.0[0].boundaries.0[0].mass_flow = None;
        // what no number says is not told: a direction of its own, a pressure
        give(&mut c, BoundaryKind::inlet(2.0, [1.0, 0.1, 0.0]));
        assert_eq!((inflow(&c), c.tunnel.speed), (None, 2.0));
        give(&mut c, BoundaryKind::TotalPressureInlet { total_pressure: 100.0, direction: None, temperature: None });
        assert_eq!((inflow(&c), c.speed_by_flow(), c.tunnel.speed), (None, None, 2.0));
    }

    /// A region and a physics under names of your own follow the parts, the speed and the side the
    /// fluid is on as they do under the template's.
    #[test]
    fn a_renamed_region_follows_its_parts() {
        let d = crate::inside::tests::folder("model_inside_renamed");
        let made = |renamed: bool| {
            let mut c = Case::starting(TunnelOpts { speed: 2.0, parts: vec![closed_pipe(&d, "Pipe", 0.0)], ..TunnelOpts::default() });
            c.sync_setup_parts();
            if renamed {
                for (from, r) in [("Tunnel", true), ("Fluid", false)] {
                    let of = if r { &mut c.setup.regions.0[0].provenance } else { &mut c.setup.physics.0[0].provenance };
                    of.touch();
                    let name = format!("My {from}");
                    match r {
                        true => c.setup.regions.0[0].name = name,
                        false => (c.setup.physics.0[0].name, c.setup.regions.0[0].physics) = (name.clone(), name),
                    }
                }
            }
            c
        };
        let (mut c, mut named) = (made(false), made(true));
        let same = |c: &Case, named: &Case, when: &str| {
            assert_eq!(boundaries(c), boundaries(named), "{when}");
            assert_eq!(c.setup.physics.get(0).unwrap().initial, named.setup.physics.get(0).unwrap().initial, "{when}");
            let r = named.setup.regions.get(0).unwrap();
            assert_eq!((r.name.as_str(), r.physics.as_str(), named.setup.regions.len(), named.setup.physics.len()), ("My Tunnel", "My Fluid", 1, 1), "{when}");
        };
        for c in [&mut c, &mut named] {
            c.tunnel.parts.push(closed_pipe(&d, "Next", 1.0));
            assert_eq!(c.sync_setup_parts(), Vec::<String>::new());
        }
        assert_eq!(boundaries(&named).last().unwrap().1.len(), 6, "the wall has both parts");
        same(&c, &named, "a part came");
        for c in [&mut c, &mut named] {
            let name = c.setup.regions.0[0].name.clone();
            c.setup.apply(SetupEdit::SetRegion { name, physics: None, domain: Some(Domain::inside()) }).unwrap();
            assert_eq!(c.sync_setup_parts(), Vec::<String>::new());
        }
        assert_eq!(boundaries(&named)[1], ("Outlet", vec!["Next/Opening 2"]));
        same(&c, &named, "the fluid went inside");
        for c in [&mut c, &mut named] {
            c.tunnel.parts.pop();
            c.set_free_stream_speed(3.0);
            assert_eq!(c.sync_setup_parts(), Vec::<String>::new());
        }
        assert_eq!(boundaries(&named)[1], ("Outlet", vec!["Pipe/Opening 2"]));
        same(&c, &named, "the part went and the speed changed");
        // read back from its file it still does
        let mut back = Case::from_toml(&named.to_toml().unwrap()).unwrap();
        assert_eq!(back.sync_setup_parts(), Vec::<String>::new());
        assert_eq!(boundaries(&back), boundaries(&named));
    }

    /// The reports and plots a case starts with follow where its flow leaves and whether its heat is solved. Those you changed
    /// stay, and one you took away stays away.
    #[test]
    fn the_starting_reports_follow_the_outlets_and_the_heat() {
        let d = crate::inside::tests::folder("model_reports");
        let pipes = vec![closed_pipe(&d, "Pipe A", 0.0), closed_pipe(&d, "Pipe B", 2.0)];
        let mut c = Case::starting(TunnelOpts { speed: 2.0, parts: pipes, ..TunnelOpts::default() });
        c.sync_setup_parts();
        put_fluid(&mut c, Domain::inside());
        // (by itself only the first of the four openings is an inlet)
        let let_in = |c: &mut Case, surface: &str| {
            let (region, name, surface) = ("Tunnel".into(), "Outlet".into(), Some(surface.into()));
            c.setup.apply(SetupEdit::SetBoundaryType { region, name, surface, to: BoundaryType::Inlet, case_speed: None, brings: None }).unwrap();
            c.sync_setup();
        };
        let_in(&mut c, "Pipe B/Opening 1");
        let reports = |c: &Case| c.reports.iter().map(|r| r.name.clone()).collect::<Vec<_>>();
        let plots = |c: &Case| c.monitors.iter().filter(|m| !m.residuals).map(|m| m.name.clone()).collect::<Vec<_>>();
        let openings = |c: &Case, name: &str| match &c.reports.by_name(name).unwrap().kind {
            ReportKind::Surface { parts, .. } => parts.clone(),
            k => panic!("{k:?}"),
        };
        let heat = |c: &mut Case, on: bool| {
            let energy = on.then(|| fluidcraft_case::setup::Energy::at(293.15));
            c.setup.apply(SetupEdit::SetEnergy { physics: "Fluid".into(), energy }).unwrap();
            c.sync_setup();
        };
        let was = c.reports.0.clone();
        assert_eq!(c.reports_moved(&was), None);
        let through = ["Flow through Pipe A/Opening 2", "Flow through Pipe B/Opening 2"];
        assert_eq!(reports(&c), ["Pressure drop", through[0], through[1]]);

        // with heat how warm each of them leaves comes first, and the answer stays the pressure drop
        heat(&mut c, true);
        assert_eq!(reports(&c), [OUTLET_TEMPERATURE, "Pressure drop", through[0], through[1]]);
        assert_eq!(plots(&c), ["Outlet temperature monitor", "Pressure drop monitor", "Flow through the outlets"]);
        assert_eq!(openings(&c, OUTLET_TEMPERATURE), ["Pipe A/Opening 2", "Pipe B/Opening 2"]);
        assert!(c.reports.by_name(OUTLET_TEMPERATURE).unwrap().per_surface && c.outlet_temperature().is_some());
        assert_eq!(c.headline_report().unwrap().name, "Pressure drop");
        assert_eq!(c.reports_moved(&was).as_deref(), Some("report \"Outlet temperature\" added"));

        // one of the outlets made an inlet: what is left is one, and how much leaves through it is what comes in
        let was = c.reports.0.clone();
        let_in(&mut c, "Pipe B/Opening 2");
        assert_eq!(reports(&c), [OUTLET_TEMPERATURE, "Pressure drop"]);
        assert_eq!(plots(&c), ["Outlet temperature monitor", "Pressure drop monitor"]);
        assert_eq!(openings(&c, OUTLET_TEMPERATURE), ["Pipe A/Opening 2"]);
        assert!(!c.reports.by_name(OUTLET_TEMPERATURE).unwrap().per_surface);
        assert_eq!(c.reports_moved(&was), Some(format!("reports \"{}\", \"{}\" removed", through[0], through[1])));

        // it goes with the heat, but not once you have changed it
        heat(&mut c, false);
        assert_eq!((reports(&c), plots(&c)), (vec!["Pressure drop".to_string()], vec!["Pressure drop monitor".to_string()]));
        heat(&mut c, true);
        assert_eq!(c.reports.by_name(OUTLET_TEMPERATURE).unwrap().display_unit.as_deref(), Some("°C"));
        c.reports.get_mut(0).unwrap().group = Some("Mine".into());
        heat(&mut c, false);
        assert_eq!(reports(&c), [OUTLET_TEMPERATURE, "Pressure drop"]);

        // one you took away stays away, until there is a reason for it again
        c.reports.remove(0);
        c.monitors.0.retain(|m| m.name != "Outlet temperature monitor");
        heat(&mut c, true);
        assert_eq!(reports(&c)[0], OUTLET_TEMPERATURE);
        c.reports.remove(0);
        c.sync_setup();
        let mut back = Case::from_toml(&c.to_toml().unwrap()).unwrap();
        back.sync_setup();
        assert!(reports(&c) == ["Pressure drop"] && reports(&back) == ["Pressure drop"], "{:?}", reports(&back));
    }

    /// Warmth alone moves the fluid where no side gives it a speed or a flow, and the same pressure stands on all that are open.
    #[test]
    fn the_fluid_is_still_where_warmth_alone_moves_it() {
        use fluidcraft_case::thermal::Energy;
        let mut c = Case::starting(TunnelOpts { speed: 2.0, ..TunnelOpts::default() });
        c.sync_setup_parts();
        let of = |c: &mut Case, name: &str, kind: BoundaryKind| {
            c.setup.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: name.into(), kind: Some(kind), surfaces: None, damping: None }).unwrap();
            c.in_still_fluid()
        };
        c.setup.physics.get_mut(0).unwrap().energy = Some(Energy { buoyancy: true, ..Energy::at(293.15) });
        assert!(!c.in_still_fluid(), "the tunnel's inlet blows");
        assert!(of(&mut c, "Inlet", BoundaryKind::inlet(0.0, [1.0, 0.0, 0.0])));
        let rest = |p: f64| BoundaryKind::TotalPressureInlet { total_pressure: p, direction: None, temperature: None };
        assert!(of(&mut c, "Inlet", rest(0.0)));
        assert!(!of(&mut c, "Inlet", rest(5.0)) && !of(&mut c, "Inlet", rest(-5.0)), "a pressure drives it, or draws it");
        assert!(of(&mut c, "Outlet", BoundaryKind::Outlet { pressure: -5.0 }), "the same on both");
        c.setup.regions.get_mut(0).unwrap().boundaries.0[1].target_mass_flow = Some(0.1);
        assert!(!c.in_still_fluid(), "a fan draws it out");
        c.setup.regions.get_mut(0).unwrap().boundaries.0[1].target_mass_flow = None;
        c.setup.physics.get_mut(0).unwrap().energy.as_mut().unwrap().buoyancy = false;
        assert!(!c.in_still_fluid(), "without buoyancy nothing moves it");
    }

    /// When you give a pressure, how much flows is the answer, and the run goes on until that has settled.
    #[test]
    fn a_flow_that_a_pressure_drives_is_reported() {
        let d = crate::inside::tests::folder("model_driven");
        let mut c = Case::starting(TunnelOpts { speed: 2.0, parts: vec![closed_pipe(&d, "Pipe", 0.0)], ..TunnelOpts::default() });
        c.sync_setup_parts();
        put_fluid(&mut c, Domain::inside());
        crate::preflight::set_level(&mut c, crate::preflight::Level::Draft).unwrap();
        let reports = |c: &Case| c.reports.iter().map(|r| r.name.clone()).collect::<Vec<_>>();
        let watched = |c: &Case| c.stopping.iter().find_map(|s| if let StopKind::Asymptotic { report, .. } = &s.kind { Some(report.clone()) } else { None });
        let inlet = |c: &mut Case, kind: BoundaryKind| {
            c.setup.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Inlet".into(), kind: Some(kind), surfaces: None, damping: None }).unwrap();
            c.sync_setup();
        };
        assert_eq!((reports(&c), watched(&c).as_deref()), (vec!["Pressure drop".to_string()], Some("Pressure drop")));

        let pressure = BoundaryKind::TotalPressureInlet { total_pressure: 5000.0, direction: None, temperature: None };
        inlet(&mut c, pressure.clone());
        assert_eq!(reports(&c), ["Volume flow", "Pressure drop"]);
        assert_eq!((c.headline_report().unwrap().name.as_str(), watched(&c).as_deref()), ("Volume flow", Some("Volume flow")));
        assert_eq!(c.monitors.iter().find(|m| !m.residuals).unwrap().name, "Volume flow monitor");

        // of a gas that compresses it is the mass: its volume is another at each place
        c.setup.physics.get_mut(0).unwrap().equation_of_state = fluidcraft_case::setup::EquationOfState::air();
        c.sync_setup();
        assert_eq!((reports(&c), watched(&c).as_deref()), (vec!["Mass flow".to_string(), "Pressure drop".into()], Some("Mass flow")));

        // with a speed given it is no answer any more (and such a gas has its heat solved, so how warm it leaves is told too)
        inlet(&mut c, BoundaryKind::inlet(2.0, [1.0, 0.0, 0.0]));
        assert_eq!((reports(&c), watched(&c).as_deref()), (vec![OUTLET_TEMPERATURE.to_string(), "Pressure drop".into()], Some("Pressure drop")));
        // and without its report the drop in pressure leads
        inlet(&mut c, pressure);
        c.reports.remove(0);
        assert_eq!(c.headline_report().unwrap().name, "Pressure drop");
    }

    #[test]
    fn what_you_set_stays_when_the_fluid_goes_inside_the_parts() {
        let d = crate::inside::tests::folder("model_inside_kept");
        let mut c = Case::starting(TunnelOpts { parts: vec![closed_pipe(&d, "Pipe", 0.0)], ..TunnelOpts::default() });
        c.sync_setup_parts();
        let set = |name: &str, kind: BoundaryKind| SetupEdit::SetBoundary { region: "Tunnel".into(), name: name.into(), kind: Some(kind), surfaces: None, damping: None };
        // an inlet and an outlet with values of your own, the tunnel's sides split, and a boundary
        // of your own on the ground
        c.setup.apply(set("Inlet", BoundaryKind::inlet(7.0, [0.0, 1.0, 0.0]))).unwrap();
        c.setup.apply(set("Outlet", BoundaryKind::Outlet { pressure: 50.0 })).unwrap();
        c.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        let mut own = Boundary { name: "Vent".into(), surfaces: vec!["domain/z-".into()], ..Boundary::default_wall("Vent") };
        c.setup.regions.0[0].boundaries.0.retain(|b| b.surfaces != ["domain/z-"]);
        c.setup.regions.0[0].boundaries.add(own.clone());
        c.sync_setup_parts();
        assert!(put_fluid(&mut c, Domain::inside()).is_empty());
        assert_eq!(boundaries(&c), [("Inlet", vec!["Pipe/Opening 1"]), ("Outlet", vec!["Pipe/Opening 2"]), ("Part surface", vec!["Pipe/Surface"])]);
        let kinds: Vec<BoundaryKind> = c.setup.regions.get(0).unwrap().boundaries.iter().map(|b| b.kind.clone()).collect();
        assert!(matches!(kinds[0], BoundaryKind::Inlet { speed: 7.0, given: InletGiven::Normal, .. }), "{kinds:?}");
        assert_eq!(kinds[1], BoundaryKind::Outlet { pressure: 50.0 });
        assert_eq!(c.tunnel.speed, 7.0, "the case's speed is its inlet's");
        // an outlet you deleted for a boundary of your own stays away, also in the saved case
        let i = c.setup.regions.get(0).unwrap().boundaries.find("Outlet").unwrap();
        c.setup.regions.0[0].boundaries.remove(i);
        own.surfaces = vec!["Pipe/Opening 2".into()];
        own.kind = BoundaryKind::Outlet { pressure: 0.0 };
        c.setup.regions.0[0].boundaries.add(own);
        c.sync_setup_parts();
        let kept = [("Inlet", vec!["Pipe/Opening 1"]), ("Part surface", vec!["Pipe/Surface"]), ("Vent", vec!["Pipe/Opening 2"])];
        assert_eq!(boundaries(&c), kept);
        let file = d.join("case.fluidcraft.toml");
        c.save(&file).unwrap();
        let text = std::fs::read_to_string(&file).unwrap();
        assert!(text.contains("fluid = \"inside\"") && !text.contains("x_min"), "{text}");
        let mut read = Case::load(&file).unwrap();
        assert!(read.fluid_inside() && read.sync_setup_parts().is_empty());
        assert_eq!(boundaries(&read), kept);
        // a study plans with the parts it has not made: the openings stay as they are
        crate::parts::planning(|| {
            read.tunnel.parts[0].placement.translate[0] = 5.0;
            read.tunnel.speed = 9.0;
            read.sync_setup();
        });
        assert_eq!(boundaries(&read), kept);
        assert_eq!(read.main_inlet_speed(), Some(9.0));
    }

    #[test]
    fn the_surfaces_of_a_fluid_volume_say_what_they_are() {
        use crate::parts::PartSource;
        let mut duct = crate::inside::tests::part("Inlet duct", PartSource::Box { size: [2.0, 1.0, 1.0] });
        let names = duct.surface_names(std::path::Path::new(".")).unwrap();
        assert_eq!(names.len(), 6, "{names:?}");
        let rename = |from: &String, to: &str| crate::surfaceops::SurfaceOp::Rename { from: from.clone(), to: to.into() };
        let mut c = Case::starting(TunnelOpts::default());
        assert!(put_fluid(&mut c, Domain::inside()).is_empty(), "before there is a part");
        assert_eq!(boundaries(&c), [("Part surface", vec!["Part/surface"])]);
        assert!(c.ground_parts().is_err());
        c.tunnel.parts = vec![duct.clone()];
        c.sync_setup_parts();
        assert_eq!(boundaries(&c).len(), 1, "nothing says where the flow comes in: {:?}", boundaries(&c));
        duct.surface_ops.extend([rename(&names[0], "Air in"), rename(&names[1], "Air out"), rename(&names[2], "Symmetry")]);
        c.tunnel.parts = vec![duct];
        c.sync_setup_parts();
        let b = boundaries(&c);
        assert_eq!(b[..3], [("Inlet", vec!["Inlet duct/Air in"]), ("Outlet", vec!["Inlet duct/Air out"]), ("Symmetry", vec!["Inlet duct/Symmetry"])]);
        assert_eq!((b.len(), b[3].0, b[3].1.len()), (4, "Part surface", 3));
        let i = c.issues();
        assert!(i.iter().all(|i| !i.is_error()), "{i:?}");
    }

    #[test]
    fn a_tunnel_made_of_parts_keeps_what_you_locked_and_its_template_inputs() {
        use crate::parts::{Part, PartSource, Placement};
        let shape = |name: &str, radius: f64| Part { name: name.into(), source: PartSource::Sphere { radius }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let mut c = Case::default();
        c.tunnel.parts = vec![shape("Ball", 0.05)];
        c.sync_setup_parts();
        let saved = c.clone();
        // a setting the template does not use (the collision model, which the tunnel's settings
        // take from the solver) changes and changes back, with a new speed and back meanwhile
        let method = c.solver.method.clone();
        c.solver.method = SolverMethod::Lbm { collision: crate::solver::Collision::Cumulant, gpu: true };
        assert!(c.tunnel_opts() != saved.tunnel_opts());
        assert!(c.sync_setup_parts().is_empty());
        assert!(c.template_inputs == saved.template_inputs, "of the template's inputs only the parts change");
        let speed = c.tunnel.speed;
        c.tunnel.speed = 2.0 * speed;
        assert!(c.sync_setup().is_empty());
        c.tunnel.speed = speed;
        assert!(c.sync_setup().is_empty());
        c.solver.method = method;
        assert!(c.sync_setup_parts().is_empty());
        assert!(c == saved, "the case equals its saved self again");
        // they hold only what the template uses: a case made with another grid has the same
        let mut fine = Case::from_tunnel(TunnelOpts { cells: c.tunnel.cells + 20, ..c.tunnel.clone() });
        assert!(fine.sync_setup_parts().is_empty());
        assert!(fine.template_inputs == c.template_inputs);
        // a value you locked in an object the template made stays, also when a part comes
        let locked = |c: &Case| c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap().intensity;
        let i = c.setup.regions.0[0].boundaries.find("Inlet").unwrap();
        let t = c.setup.regions.0[0].boundaries.0[i].turbulence.as_mut().unwrap();
        t.intensity.value = 0.005;
        t.intensity.locked = true;
        c.sync_setup_parts();
        assert!(locked(&c).locked && locked(&c).value == 0.005, "{:?}", locked(&c));
        c.tunnel.parts.push(shape("Second", 0.02));
        assert!(c.sync_setup().is_empty());
        assert_eq!(c.setup.parts.iter().map(|p| p.name.as_str()).collect::<Vec<_>>(), ["Ball", "Second"]);
        assert!(locked(&c).locked && locked(&c).value == 0.005, "{:?}", locked(&c));
        // a new speed makes the template's objects again: the inlet takes it, and keeps what
        // you locked in it
        c.tunnel.speed *= 2.0;
        c.sync_setup();
        let speed = c.tunnel.speed;
        assert!(matches!(c.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind, BoundaryKind::Inlet { speed: s, .. } if s == speed));
        assert!(locked(&c).locked && locked(&c).value == 0.005, "{:?}", locked(&c));
    }

    #[test]
    fn a_tunnel_made_of_parts_has_them_in_its_setup() {
        use crate::parts::{Axis, Part, PartSource, Placement};
        let shape = |name: &str, source: PartSource| Part { name: name.into(), source, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let mut c = Case::default();
        c.tunnel.stl = "ball.stl".into();
        c.tunnel.parts = vec![shape("Ball", PartSource::Sphere { radius: 0.05 }), shape("Sting", PartSource::Cylinder { radius: 0.01, length: 0.3, axis: Axis::X })];
        c.sync_setup();
        let names = |c: &Case| c.setup.parts.iter().map(|p| p.name.clone()).collect::<Vec<_>>();
        let wall = |c: &Case| c.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces.clone();
        assert_eq!(names(&c), ["Ball", "Sting"], "the STL part went");
        assert_eq!(c.setup.parts.by_name("Sting").unwrap().surfaces, ["Side", "Bottom", "Top"]);
        assert_eq!(wall(&c), ["Ball/Surface", "Sting/Side", "Sting/Bottom", "Sting/Top"]);
        assert!(c.setup.issues().iter().all(|i| !i.is_error()), "{:?}", c.setup.issues());
        // a report on one part's surfaces is known to the case's checks
        c.reports.add(crate::case::Report { surfaces: vec!["Ball/*".into()], ..crate::case::Report::force("Ball drag", [1.0, 0.0, 0.0]) });
        c.apply(Edit::SetSolver { method: crate::case::SolverMethod::FvRans { time: crate::case::TimeScheme::Steady, turbulence: crate::case::RansModel::KOmegaSst } }).unwrap();
        c.apply(Edit::UseMesh { mesh: "Automated mesh".into() }).unwrap();
        assert!(c.issues().iter().all(|i| !i.rule.starts_with("report.")), "{:?}", c.issues());

        // a renamed part and a new one follow; a deleted one goes
        c.tunnel.parts[1].name = "Support".into();
        c.tunnel.parts.push(shape("Plate", PartSource::Box { size: [0.1, 0.01, 0.1] }));
        c.sync_setup();
        assert_eq!(names(&c), ["Ball", "Support", "Plate"]);
        assert_eq!(wall(&c).len(), 1 + 3 + 6, "{:?}", wall(&c));
        c.tunnel.parts.truncate(1);
        c.sync_setup();
        assert_eq!(names(&c), ["Ball"]);
        assert_eq!(wall(&c), ["Ball/Surface"]);
        // a wall you changed keeps your change and still takes a renamed part's surfaces
        let b = c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap();
        b.kind = BoundaryKind::Wall { slip: true };
        b.provenance.touch();
        c.tunnel.parts[0].name = "Sphere".into();
        assert_eq!(c.sync_setup(), Vec::<String>::new());
        assert_eq!(wall(&c), ["Sphere/Surface"]);
        assert_eq!(c.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().kind, BoundaryKind::Wall { slip: true });
        // no parts: the STL part again
        c.tunnel.parts.clear();
        c.sync_setup();
        assert_eq!(names(&c), ["Part"]);
        assert_eq!(wall(&c), ["Part/surface"]);

        // the case file keeps the setup that follows the parts, reading it changes nothing, and
        // a setup stored before it did is brought in step at the first sync
        c.tunnel.parts = vec![shape("Ball", PartSource::Sphere { radius: 0.05 })];
        let text = c.to_toml().unwrap();
        let back = Case::from_toml(&text).unwrap();
        assert_eq!(names(&back), ["Ball"]);
        let mut synced = back.clone();
        assert_eq!(synced.sync_setup(), Vec::<String>::new());
        assert_eq!(synced.setup, back.setup);
        let before = Case::default().to_toml().unwrap()
            + r#"
[[tunnel.parts]]
name = "Ball"
source = { type = "sphere", radius = 0.05 }
"#;
        let mut read = Case::from_toml(&before).unwrap();
        assert_eq!(names(&read), ["Part"], "as stored");
        read.sync_setup();
        assert_eq!(names(&read), ["Ball"]);
        assert_eq!(wall(&read), ["Ball/Surface"]);

        // also when the one part is called Part, as the template's STL part is, and you changed
        // the wall (its kind): it takes the part's surfaces
        let mut changed = Case::default();
        let b = changed.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap();
        b.kind = BoundaryKind::Wall { slip: true };
        b.provenance.touch();
        let before = changed.to_toml().unwrap()
            + r#"
[[tunnel.parts]]
name = "Part"
source = { type = "sphere", radius = 0.05 }
"#;
        let mut read = Case::from_toml(&before).unwrap();
        read.sync_setup();
        assert_eq!(names(&read), ["Part"]);
        assert_eq!(wall(&read), ["Part/Surface"]);
        assert_eq!(read.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().kind, BoundaryKind::Wall { slip: true });
    }

    #[test]
    fn a_wall_you_changed_takes_the_surfaces_a_part_file_names_now() {
        use crate::parts::{LengthUnit, Part, PartSource, Placement};
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("fluidcraft-model-walls-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("wing.stl");
        // an ASCII STL with a solid (one triangle) for each name, changed at `stamp` (a new
        // change time also when it is written twice within the clock's resolution)
        let write = |names: &[&str], stamp: u64| {
            let mut f = std::fs::File::create(&file).unwrap();
            for (i, n) in names.iter().enumerate() {
                let x = i as f64;
                writeln!(f, "solid {n}\nfacet normal 0 0 1\nouter loop\nvertex {x} 0 0\nvertex {} 0 0\nvertex {x} 1 0\nendloop\nendfacet\nendsolid {n}", x + 1.0).unwrap();
            }
            f.set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(stamp)).unwrap();
        };
        let wall = |c: &Case| c.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().clone();
        write(&["Wing", "Flap"], 1_000_000_000);
        let mut c = Case::default();
        c.tunnel.parts = vec![Part { name: "W".into(), source: PartSource::Discrete { file: file.clone(), unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() }];
        c.sync_setup();
        assert_eq!(wall(&c).surfaces, ["W/Wing", "W/Flap"]);
        let b = c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap();
        b.kind = BoundaryKind::Wall { slip: true };
        b.provenance.touch();
        // a user boundary on the wing keeps it
        let mut own = wall(&c);
        (own.name, own.surfaces, own.provenance) = ("Wing heat".into(), vec!["W/Wing".into()], Provenance::User);
        c.setup.regions.0[0].boundaries.add(own);
        c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap().surfaces = vec!["W/Flap".into()];

        // the file names its pieces otherwise now; the tunnel's settings are the same
        write(&["Wing", "Slat", "Tab"], 1_000_000_100);
        c.sync_setup();
        assert_eq!(wall(&c).surfaces, ["W/Flap"], "a plain sync sees no change");
        assert_eq!(c.sync_setup_parts(), Vec::<String>::new());
        assert_eq!(c.setup.parts.get(0).unwrap().surfaces, ["Wing", "Slat", "Tab"]);
        assert_eq!(wall(&c).surfaces, ["W/Slat", "W/Tab"], "the flap went, the new pieces came, the wing stays yours");
        assert_eq!(wall(&c).kind, BoundaryKind::Wall { slip: true });
        assert_eq!(c.setup.regions.get(0).unwrap().boundaries.by_name("Wing heat").unwrap().surfaces, ["W/Wing"]);
        // nothing changed: the wall stays as you leave it
        let b = c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap();
        b.surfaces = vec!["W/Slat".into()];
        c.sync_setup_parts();
        assert_eq!(wall(&c).surfaces, ["W/Slat"]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Every surface of the parts keeps a boundary, so every patch of the mesh has one: the
    /// setup's parts are the tunnel's, also in a setup stored with a part of its own; a wall you
    /// replaced by one of your own comes back for a new part's surfaces and keeps them; and the
    /// tunnel's one STL part, when the parts give way to it, goes to the wall.
    #[test]
    fn every_surface_of_the_parts_keeps_a_boundary() {
        use crate::parts::{Axis, Part, PartSource, Placement};
        let shape = |name: &str, source: PartSource| Part { name: name.into(), source, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let names = |c: &Case| c.setup.parts.iter().map(|p| p.name.clone()).collect::<Vec<_>>();
        let boundary = |c: &Case, n: &str| c.setup.regions.get(0).unwrap().boundaries.by_name(n).cloned();
        let mut c = Case::default();
        c.tunnel.stl = "ball.stl".into();
        c.tunnel.parts = vec![shape("Ball", PartSource::Sphere { radius: 0.05 })];
        c.sync_setup();
        let mut mine = c.setup.parts.get(0).unwrap().clone();
        (mine.name, mine.provenance) = ("Mast".into(), Provenance::User);
        c.setup.parts.add(mine);
        c.sync_setup_parts();
        assert_eq!(names(&c), ["Ball"], "the mesh is made of the tunnel's parts");

        // the wall replaced by a boundary of your own
        let r = &mut c.setup.regions.0[0];
        let i = r.boundaries.find("Part surface").unwrap();
        let mut own = r.boundaries.0.remove(i);
        (own.name, own.provenance) = ("Ball wall".into(), Provenance::User);
        r.boundaries.add(own);
        c.tunnel.parts.push(shape("Sting", PartSource::Cylinder { radius: 0.01, length: 0.3, axis: Axis::X }));
        c.sync_setup();
        assert_eq!(boundary(&c, "Ball wall").unwrap().surfaces, ["Ball/Surface"]);
        let wall = boundary(&c, "Part surface").expect("the wall is back for the sting");
        assert_eq!(wall.surfaces, ["Sting/Side", "Sting/Bottom", "Sting/Top"]);
        assert!(matches!(wall.provenance, Provenance::UserModified { .. }), "{:?}", wall.provenance);
        c.tunnel.speed = 12.0;
        c.sync_setup();
        assert_eq!(boundary(&c, "Part surface").unwrap().surfaces, ["Sting/Side", "Sting/Bottom", "Sting/Top"], "a later sync keeps them");
        assert!(c.setup.issues().iter().all(|i| !i.is_error()), "{:?}", c.setup.issues());

        // no parts: the wall takes the STL part; your boundary keeps its name (the checks name it)
        c.tunnel.parts.clear();
        c.sync_setup();
        assert_eq!(names(&c), ["Part"]);
        assert_eq!(boundary(&c, "Part surface").unwrap().surfaces, ["Part/surface"]);
        assert_eq!(boundary(&c, "Ball wall").unwrap().surfaces, ["Ball/Surface"]);
    }

    /// Reading a case made of parts is not taken for a tunnel whose parts just came: a wall you
    /// changed keeps your surfaces, also when they happen to be the STL part's.
    #[test]
    fn reading_a_case_keeps_a_wall_you_changed() {
        use crate::parts::{Axis, LengthUnit, Part, PartSource, Placement};
        let dir = std::env::temp_dir().join(format!("fluidcraft-model-read-wall-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("hull.stl");
        std::fs::write(&file, "solid surface\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid surface\n").unwrap();
        let mut c = Case::default();
        c.tunnel.parts = vec![
            Part { name: "Part".into(), source: PartSource::Discrete { file, unit: LengthUnit::M, solid: None }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() },
            Part { name: "Sting".into(), source: PartSource::Cylinder { radius: 0.01, length: 0.3, axis: Axis::X }, placement: Placement::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() },
        ];
        c.sync_setup();
        assert_eq!(c.setup.parts.get(0).unwrap().surfaces, ["surface"]);
        // the sting's surfaces go to a boundary of your own
        let r = &mut c.setup.regions.0[0];
        let i = r.boundaries.find("Part surface").unwrap();
        let mut own = r.boundaries.0[i].clone();
        (own.name, own.surfaces, own.provenance) = ("Sting wall".into(), vec!["Sting/Side".into(), "Sting/Bottom".into(), "Sting/Top".into()], Provenance::User);
        r.boundaries.0[i].surfaces = vec!["Part/surface".into()];
        r.boundaries.0[i].provenance.touch();
        r.boundaries.add(own);
        assert!(c.setup.issues().iter().all(|i| !i.is_error()), "{:?}", c.setup.issues());
        let mut read = Case::from_toml(&c.to_toml().unwrap()).unwrap();
        assert_eq!(read.sync_setup_parts(), Vec::<String>::new());
        assert_eq!(read.setup, c.setup);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A case read from its file keeps a value you locked in an object the template made: its
    /// part's path, taken from the file's folder, is the path the template's inputs have.
    #[test]
    fn a_case_read_from_its_file_keeps_what_you_locked() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-model-read-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut c = Case::default();
        c.tunnel.stl = "part.stl".into();
        c.sync_setup();
        let i = c.setup.regions.0[0].boundaries.find("Inlet").unwrap();
        let t = c.setup.regions.0[0].boundaries.0[i].turbulence.as_mut().unwrap();
        (t.intensity.value, t.intensity.locked) = (0.005, true);
        let file = dir.join("locked.toml");
        c.save(&file).unwrap();
        let mut read = Case::load(&file).unwrap();
        assert_eq!(read.tunnel.stl, dir.join("part.stl"));
        assert_eq!(read.template_inputs.stl, read.tunnel.stl);
        assert!(read.sync_setup_parts().is_empty());
        let t = read.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap().intensity;
        assert!(t.locked && t.value == 0.005, "{t:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A 3D model a field scene shows is found from the case file's folder, like the part.
    #[test]
    fn a_scene_model_is_read_from_the_case_files_folder() {
        use crate::case::{Scene, SceneKind};
        use fluidcraft_case::scene::{ColorBy, Displayer, FieldScene, Shape};
        let dir = std::env::temp_dir().join(format!("fluidcraft-model-scene-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut c = Case::default();
        let d = Displayer::new("Team", Shape::Model { path: "team.obj".into(), placement: Default::default() }, ColorBy::default());
        c.scenes.0.push(Scene::new("Team", SceneKind::Field(FieldScene::with(d))));
        let file = dir.join("case.fluidcraft.toml");
        c.save(&file).unwrap();
        let read = Case::load(&file).unwrap();
        let SceneKind::Field(f) = &read.scenes.by_name("Team").unwrap().kind else { panic!() };
        let Shape::Model { path, placement } = &f.displayers[0].shape else { panic!() };
        assert_eq!(*path, dir.join("team.obj"));
        assert!(placement.is_identity());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Save writes the paths inside the case file's folder relative to it, so a copy of the folder opens with its own
    /// files (a reference project opened and saved in Studio, then moved), and leaves a path outside it as it is. The
    /// case in memory keeps its paths.
    #[test]
    fn a_saved_case_keeps_the_paths_inside_its_folder_relative() {
        use crate::case::{MeshKind, MeshSpec, PolySource, Scene, SceneKind};
        use fluidcraft_case::fsi::{FsiCoupling, ModalSpec, Structure};
        use fluidcraft_case::profile::{InletProfile, ProfileMethod};
        use fluidcraft_case::scene::{ColorBy, DerivedPart, Displayer, FieldScene, PartShape, Shape};
        use fluidcraft_case::table::{parse, Table};
        fn copy_folder(from: &std::path::Path, to: &std::path::Path) {
            std::fs::create_dir_all(to).unwrap();
            for e in std::fs::read_dir(from).unwrap().map(|e| e.unwrap()) {
                if e.file_type().unwrap().is_dir() {
                    copy_folder(&e.path(), &to.join(e.file_name()));
                } else {
                    std::fs::copy(e.path(), to.join(e.file_name())).unwrap();
                }
            }
        }
        let root = std::env::temp_dir().join(format!("fluidcraft-model-portable-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let (dir, copy, elsewhere) = (root.join("project"), root.join("copy"), root.join("elsewhere"));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("inlet.csv"), "x,y,z,u,v,w\n0,0,0,1,0,0\n0,1,0,2,0,0\n").unwrap();

        let mut c = Case::default();
        c.tunnel.stl = elsewhere.join("part.stl");
        c.sync_setup(); // the STL is an input of the template: the setup follows it before the profile is set on the inlet
        c.tunnel.out = dir.join("results");
        c.meshes.add(MeshSpec::new("Channel", MeshKind::Polyhedral { source: PolySource::file(dir.join("meshes").join("channel.msh")) }));
        let inlet = c.setup.regions.0[0].boundaries.find("Inlet").unwrap();
        c.setup.regions.0[0].boundaries.0[inlet].profile = Some(InletProfile { file: dir.join("inlet.csv"), table: None, method: ProfileMethod::Nearest });
        c.setup.regions.0[0].boundaries.0[inlet].provenance.touch();
        c.tables.add(Table::from_parsed("Tank data", &elsewhere.join("tank.csv").to_string_lossy(), parse("x [m],u [m/s]\n0,1\n1,2\n", None).unwrap()));
        let team = Displayer::new("Team", Shape::Model { path: dir.join("models").join("team.obj"), placement: Default::default() }, ColorBy::default());
        c.scenes.0.push(Scene::new("Team", SceneKind::Field(FieldScene::with(team))));
        c.derived_parts.add(DerivedPart::new("Hull", PartShape::Stl { path: dir.join("hull.stl"), scale: 1.0 }));
        let modes = ModalSpec { file: Some(dir.join("modes.json")), beam: None, modes: 0, damping_ratio: 0.0 };
        c.setup.fsi.0.push(FsiCoupling::new("Fin", vec!["Part/surface".into()], Structure::Modal(modes)));

        let as_it_was = c.to_toml().unwrap();
        let file = dir.join("case.fluidcraft.toml");
        c.save(&file).unwrap();
        assert_eq!(c.to_toml().unwrap(), as_it_was, "saving does not change the case");
        assert_eq!(c.tunnel.out, dir.join("results"));

        // the file as written: the paths inside the folder are relative, the one outside is not
        let text = std::fs::read_to_string(&file).unwrap();
        for line in ["out = \"results\"", "path = \"meshes/channel.msh\"", "file = \"inlet.csv\"", "file = \"modes.json\""] {
            assert!(text.contains(line), "{line} is not in the file:\n{text}");
        }
        let raw = Case::from_toml(&text).unwrap();
        assert_eq!(raw.tunnel.out, std::path::Path::new("results"));
        assert_eq!(raw.tunnel.stl, elsewhere.join("part.stl"), "a path outside the folder stays as it is");
        let MeshKind::Polyhedral { source: PolySource::File { path, .. } } = &raw.meshes.by_name("Channel").unwrap().kind else { panic!("a mesh file") };
        assert_eq!(*path, std::path::Path::new("meshes").join("channel.msh"));
        let profile = raw.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().profile.clone().unwrap();
        assert_eq!(profile.file, std::path::Path::new("inlet.csv"));
        assert_eq!(raw.tables.get(0).unwrap().file, std::path::Path::new("tables").join("Tank_data.csv"));

        // the folder copied, the first one gone: the case opens from the copy, with the copy's files
        copy_folder(&dir, &copy);
        std::fs::remove_dir_all(&dir).unwrap();
        let read = Case::load(&copy.join("case.fluidcraft.toml")).unwrap();
        assert_eq!(read.tunnel.out, copy.join("results"));
        assert_eq!(read.tunnel.stl, elsewhere.join("part.stl"));
        let MeshKind::Polyhedral { source: PolySource::File { path, .. } } = &read.meshes.by_name("Channel").unwrap().kind else { panic!("a mesh file") };
        assert_eq!(path.as_os_str(), copy.join("meshes").join("channel.msh").as_os_str(), "with this system's separators, not the case file's");
        let profile = read.setup.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().profile.clone().unwrap();
        assert_eq!(profile.file, copy.join("inlet.csv"));
        assert!(profile.problem().is_none(), "the profile is read from the copy: {:?}", profile.problem());
        assert_eq!(read.tables.get(0).unwrap().rows.len(), 2, "the table's rows are read from the copy");
        let SceneKind::Field(f) = &read.scenes.by_name("Team").unwrap().kind else { panic!("a field scene") };
        let Shape::Model { path, .. } = &f.displayers[0].shape else { panic!("a model") };
        assert_eq!(*path, copy.join("models").join("team.obj"));
        let PartShape::Stl { path, .. } = &read.derived_parts.by_name("Hull").unwrap().shape else { panic!("an STL part") };
        assert_eq!(*path, copy.join("hull.stl"));
        let Structure::Modal(ModalSpec { file: Some(path), .. }) = &read.setup.fsi.get(0).unwrap().structure else { panic!("a modal structure") };
        assert_eq!(*path, copy.join("modes.json"));

        // a run has the case with the paths of its time: moved with the folder it is the case as it opens there
        let mut then = c.clone();
        then.template_inputs.stl = dir.join("hull.stl");
        then.move_with(&read, &dir, &copy);
        assert_eq!(then.to_toml().unwrap(), read.to_toml().unwrap());
        assert_eq!((then.template_inputs.stl, then.tunnel.stl), (copy.join("hull.stl"), elsewhere.join("part.stl")));
        let _ = std::fs::remove_dir_all(&root);
    }

    /// The set-up names its parts' files too: beside the case file they are written by name alone,
    /// so a case that is passed on does not carry the folders of the computer it was made on.
    #[test]
    fn the_files_of_the_set_ups_parts_go_with_the_folder() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-model-setup-parts-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("case.fluidcraft.toml");
        for renamed in [false, true] {
            let mut c = Case::default();
            c.tunnel.stl = dir.join("house.stl");
            c.tunnel.out = dir.join("results");
            c.sync_setup();
            if renamed {
                let p = &mut c.setup.parts.0[0];
                p.name = "House".into();
                p.provenance.touch();
            }
            c.save(&file).unwrap();
            let text = std::fs::read_to_string(&file).unwrap();
            assert!(!text.contains(&*dir.to_string_lossy()), "the folder is in the file:\n{text}");
            let back = Case::load(&file).unwrap();
            assert_eq!(back.setup.parts, c.setup.parts);
            assert_eq!(back.setup.parts.get(0).unwrap().file, dir.join("house.stl"));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_renamed_stl_part_keeps_its_name() {
        // as setup.rename does: the part and the wall's surfaces, both now changed by you
        let mut c = Case::default();
        let p = &mut c.setup.parts.0[0];
        p.name = "Hull".into();
        p.provenance.touch();
        let b = c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap();
        b.surfaces = vec!["Hull/surface".into()];
        b.provenance.touch();
        c.tunnel.speed = 20.0;
        c.sync_setup();
        assert_eq!(c.setup.parts.iter().map(|p| p.name.as_str()).collect::<Vec<_>>(), ["Hull"], "the template's part does not come back");
        assert_eq!(c.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces, ["Hull/surface"]);
    }

    #[test]
    fn v2_files_without_setup_get_the_tunnel_template() {
        let c = Case::from_toml("fluidcraft_case = 2\n[tunnel]\nstl = \"p.stl\"\nspeed = 7.0\n").unwrap();
        assert_eq!(c.setup.parts.get(0).unwrap().file, std::path::PathBuf::from("p.stl"));
        let r = c.setup.regions.get(0).unwrap();
        assert_eq!(r.boundaries.by_name("Inlet").unwrap().kind, BoundaryKind::inlet(7.0, [1.0, 0.0, 0.0]));
    }

    #[test]
    fn lifeboat_template() {
        let l = Lifeboat {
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
        };
        let c = Case::from_template(&TemplateInputs::FreeFallLifeboat(l));
        assert!(c.setup.bodies.get(0).unwrap().free());
        assert!(matches!(c.stopping.get(0).unwrap().kind, StopKind::PhysicalTime { seconds } if seconds > 6.0 && seconds < 7.0));
        let errors: Vec<_> = c.issues().into_iter().filter(|i| i.is_error()).collect();
        assert!(errors.is_empty(), "{errors:?}");
        let back = Case::from_toml(&c.to_toml().unwrap()).unwrap();
        assert_eq!(back.setup, c.setup);
    }
}
