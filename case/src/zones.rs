// SPDX-License-Identifier: AGPL-3.0-or-later
//! Physics zones: volumes of a fluid region where extra physics acts on the flow, such as a
//! porous medium, a propeller modelled as a disk of forces, a rotating frame around a rotor or
//! the crown of a tree
//! ("Cell zone conditions" in Fluent; a region's "Porous" physics, "Virtual disk" and "Motion:
//! rotation / moving reference frame" in STAR-CCM+).
//!
//! A zone is a shape ([`ZoneShape`], the same shapes as the automated mesh's refinement zones)
//! and a model ([`ZoneModel`]). The cells whose centres lie inside the shape belong to the zone
//! ([`ZoneShape::contains`]). Zones live in their region ([`crate::setup::Region::zones`]) and
//! are edited with the commands `zone.add`, `zone.set` and `setup.delete` (kind `zone`).
//!
//! Each model's solver side lives with its solver (for the finite-volume solver, a
//! `fluidcraft_fv::simple::MomentumSource` per zone). The model structs here hold what the user
//! sets; a model that is not built yet in a solver says so in the case check.

use crate::provenance::Provenance;
use crate::setup::ZoneShape;
use crate::units::In;
use serde::{Deserialize, Serialize};

mod figures;
mod surface;
pub use figures::{advance_speed, operating_point, radial_shape, report_lines, settled_point, too_close, DiskOnMesh, Figure, OperatingPoint};
pub use surface::SurfacePiece;

/// A volume of a region with a physics model of its own.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PhysicsZone {
    pub name: String,
    /// The volume, in the case's coordinates (m). Cells whose centres lie inside belong to it.
    pub shape: ZoneShape,
    /// What happens to the flow inside.
    pub model: ZoneModel,
    /// Whether the automated mesh makes finer cells in the shape ("Refine the mesh here"):
    /// automatically by the model, off, or to a cell size ([`crate::setup::ZoneRefine`]).
    #[serde(default, skip_serializing_if = "crate::setup::ZoneRefine::is_auto")]
    pub refine: crate::setup::ZoneRefine,
    #[serde(default)]
    pub provenance: Provenance,
}

/// What a physics zone does to the flow.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ZoneModel {
    /// A porous medium that resists the flow: packed beds, filters, heat-exchanger cores,
    /// aquaculture nets ("Porous region" / "Porous media").
    Porous(Porous),
    /// A propeller or rotor modelled as a disk of forces: thrust and swirl without the blades
    /// ("Virtual disk" in STAR-CCM+, "Fan / actuator disk" in Fluent).
    ActuatorDisk(ActuatorDisk),
    /// A rotating frame of reference around a rotor, impeller or propeller: the flow inside is
    /// solved as seen by the rotating blades ("Moving reference frame" / "Frozen rotor").
    Rotating(Rotating),
    /// A net or screen: a fish-farm net cage (the side, and the bottom, of a cylinder) or a flat
    /// net panel (a thin box), its force from a screen model of the net's solidity ("Porous
    /// baffle" / "Porous jump" in STAR-CCM+ and Fluent; [`crate::porous`]).
    Net(Net),
    /// A fan that pushes the flow along its axis with the pressure rise of its fan curve at the
    /// flow through it: tunnel ventilation, ducts, HVAC ("Fan interface" or a momentum source in
    /// STAR-CCM+, "Fan" boundary or "3D fan zone" in Fluent).
    Fan(Fan),
    /// A rotor as one turning line of forces per blade, each from its blade sections' lift and
    /// drag in the flow it meets (the "actuator line model"; transient runs only;
    /// [`crate::blades::ActuatorLine`]).
    ActuatorLine(crate::blades::ActuatorLine),
    /// Trees, hedges and other plants the wind blows through: their leaves slow the flow, make
    /// turbulence and can cool the air (a "canopy" or "vegetation" model;
    /// [`crate::vegetation::Vegetation`]).
    Vegetation(crate::vegetation::Vegetation),
}

impl ZoneModel {
    /// The name in case files and commands ("porous").
    pub fn id(&self) -> &'static str {
        match self {
            ZoneModel::Porous(_) => "porous",
            ZoneModel::ActuatorDisk(_) => "actuator_disk",
            ZoneModel::Rotating(_) => "rotating",
            ZoneModel::Net(_) => "net",
            ZoneModel::Fan(_) => "fan",
            ZoneModel::ActuatorLine(_) => "actuator_line",
            ZoneModel::Vegetation(_) => "vegetation",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            ZoneModel::Porous(_) => "Porous medium",
            ZoneModel::ActuatorDisk(_) => "Propeller disk",
            ZoneModel::Rotating(_) => "Rotating frame",
            ZoneModel::Net(_) => "Net or screen",
            ZoneModel::Fan(_) => "Fan",
            ZoneModel::ActuatorLine(_) => "Actuator line",
            ZoneModel::Vegetation(_) => "Vegetation",
        }
    }

    /// What is wrong with the model's settings, if anything.
    pub fn problem(&self) -> Option<String> {
        match self {
            ZoneModel::Porous(p) => p.problem(),
            ZoneModel::ActuatorDisk(d) => d.problem(),
            ZoneModel::Rotating(r) => r.problem(),
            ZoneModel::Net(n) => n.problem(),
            ZoneModel::Fan(f) => f.problem(),
            ZoneModel::ActuatorLine(l) => l.problem(),
            ZoneModel::Vegetation(v) => v.problem(),
        }
    }
}

fn finite3(v: &[f64; 3]) -> bool {
    v.iter().all(|x| x.is_finite())
}

fn nonzero3(v: &[f64; 3]) -> bool {
    finite3(v) && v.iter().map(|x| x * x).sum::<f64>() > 0.0
}

fn x_axis() -> [f64; 3] {
    [1.0, 0.0, 0.0]
}

fn y_axis() -> [f64; 3] {
    [0.0, 1.0, 0.0]
}

fn one() -> f64 {
    1.0
}

/// A Darcy–Forchheimer porous medium: the pressure falls along principal direction i by
/// μ/K_i · u_i + ½ ρ C2_i |u| u_i per metre (superficial velocity u), so the resistance has a
/// viscous (Darcy) part and an inertial (Forchheimer) part.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Porous {
    /// Viscous resistance 1/K along the three principal directions, 1/m² ("Porous viscous
    /// resistance"). Zero: none.
    pub viscous: [f64; 3],
    /// Inertial resistance C2 along the three principal directions, 1/m ("Porous inertial
    /// resistance"). Zero: none.
    pub inertial: [f64; 3],
    /// First principal direction (normalised when used).
    #[serde(default = "x_axis")]
    pub direction_1: [f64; 3],
    /// Second principal direction; the third is normal to both.
    #[serde(default = "y_axis")]
    pub direction_2: [f64; 3],
    /// Porosity: the share of the zone's volume open to the fluid (0 to 1). The solver works
    /// with the superficial velocity (the flow rate per unit of the whole cross-section, solid
    /// included), so the porosity does not change the steady flow; it sets Ergun's coefficients
    /// of a packed bed ([`PorousFit::PackedBed`]) and the velocity between the grains.
    #[serde(default = "one")]
    pub porosity: f64,
    /// Work the resistances out from measurements or a packed bed instead of typing them. None:
    /// `viscous` and `inertial` as given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fit: Option<PorousFit>,
}

/// Where a porous medium's resistances come from when FluidCraft works them out.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "from", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PorousFit {
    /// Pressure drops measured across a sample `thickness` m thick, as (velocity m/s, pressure
    /// drop Pa) points: the law Δp/L = a u + b u² through them (least squares) gives 1/K = a/μ and
    /// C2 = 2b/ρ in the region's fluid, along the first principal direction; the other two
    /// directions take `transverse` times as much.
    Measured {
        points: Vec<[f64; 2]>,
        thickness: f64,
        #[serde(default = "one")]
        transverse: f64,
    },
    /// A packed bed of spheres of `diameter` m at the zone's porosity: Ergun (1952), the same in
    /// all directions.
    PackedBed { diameter: f64 },
}

/// A porous medium's resistances as the solver uses them, with where they came from.
#[derive(Clone, Debug, PartialEq)]
pub struct PorousResistance {
    /// Viscous resistance 1/K along the principal directions, 1/m².
    pub viscous: [f64; 3],
    /// Inertial resistance C2 along the principal directions, 1/m.
    pub inertial: [f64; 3],
    /// How they were found, in plain words ("as typed", "Ergun (1952) with d = 5 mm, ε = 0.4").
    pub why: String,
}

impl Porous {
    pub fn problem(&self) -> Option<String> {
        if !(finite3(&self.viscous) && finite3(&self.inertial)) || self.viscous.iter().chain(&self.inertial).any(|x| *x < 0.0) {
            return Some("the porous resistances must be zero or above".into());
        }
        if !(nonzero3(&self.direction_1) && nonzero3(&self.direction_2)) {
            return Some("the principal directions of the porous medium must not be zero".into());
        }
        if !(self.porosity.is_finite() && self.porosity > 0.0 && self.porosity <= 1.0) {
            return Some("the porosity must be above 0 and at most 1".into());
        }
        if self.frame().is_none() {
            return Some("the two principal directions of the porous medium must not be parallel".into());
        }
        match &self.fit {
            Some(PorousFit::PackedBed { diameter }) => crate::porous::ergun_problem(*diameter, self.porosity),
            Some(PorousFit::Measured { points, thickness, transverse }) => {
                if !(transverse.is_finite() && *transverse >= 0.0) {
                    return Some("the transverse factor must be zero or above".into());
                }
                crate::porous::fit_pressure_drop(points, *thickness).err()
            }
            None => None,
        }
    }

    /// The principal directions as unit vectors (the third normal to the first two), or None
    /// when they are zero or parallel.
    pub fn frame(&self) -> Option<[[f64; 3]; 3]> {
        let e1 = crate::setup::unit(self.direction_1)?;
        let d2 = crate::setup::unit(self.direction_2)?;
        let e3 = crate::setup::unit(cross(e1, d2))?;
        Some([e1, cross(e3, e1), e3])
    }

    /// The resistances in a fluid of kinematic viscosity `nu` (m²/s) and density `rho` (kg/m³):
    /// as typed, or from the fit.
    pub fn resistance(&self, nu: f64, rho: f64) -> Result<PorousResistance, String> {
        if let Some(p) = self.problem() {
            return Err(p);
        }
        Ok(match &self.fit {
            None => PorousResistance { viscous: self.viscous, inertial: self.inertial, why: "as typed".into() },
            Some(PorousFit::PackedBed { diameter }) => {
                let (v, i) = crate::porous::ergun(*diameter, self.porosity);
                PorousResistance {
                    viscous: [v; 3],
                    inertial: [i; 3],
                    why: format!("Ergun (1952) packed bed: 1/K = 150 (1 − ε)²/(ε³ d²), C2 = 3.5 (1 − ε)/(ε³ d) with d = {} m, ε = {}", diameter, self.porosity),
                }
            }
            Some(PorousFit::Measured { points, thickness, transverse }) => {
                let (a, b) = crate::porous::fit_pressure_drop(points, *thickness)?;
                let (v, i) = crate::porous::coefficients_of_law(a, b, nu, rho);
                PorousResistance {
                    viscous: [v, v * transverse, v * transverse],
                    inertial: [i, i * transverse, i * transverse],
                    why: format!(
                        "fitted to {} measured point(s): Δp/L = {:.4} u + {:.4} u² (Pa/m), 1/K = a/μ, C2 = 2b/ρ with μ = {:.4e} Pa·s, ρ = {} kg/m³",
                        points.len(),
                        a,
                        b,
                        nu * rho,
                        rho
                    ),
                }
            }
        })
    }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn yes() -> bool {
    true
}

/// A net or screen of twines: a fish-farm net cage or a flat net panel. Its force per unit of
/// net area is ½ ρ U² (C_D along the flow + C_L across it), with the coefficients of a screen
/// model ([`crate::porous::ScreenModel`]) from the net's solidity, the angle between the flow
/// and the net and (Reynolds-dependent model) the twine Reynolds number. The force is spread over
/// a layer a few cells thick.
///
/// The zone's shape sets the net: a **cylinder** is a cage, the net on its side (and across the
/// end the axis points away from, when `bottom` is on), normals radial and along the axis; a
/// **box** is a flat panel across its thinnest side, which is also the layer's thickness.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Net {
    /// Net solidity Sn: the share of the net's outline area the twines cover, 0 to 1. None:
    /// from the twine diameter and the mesh bar length.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solidity: Option<f64>,
    /// Twine diameter d, m.
    pub twine_diameter: f64,
    /// Mesh bar length (knot to knot, half the stretched mesh size), m.
    pub bar_length: f64,
    /// The screen model of the force coefficients.
    #[serde(default)]
    pub screen: crate::porous::ScreenModel,
    /// Thickness of a cage's net layer, m. None: three cells of the mesh at the net. (A panel's
    /// layer is its box.)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// A cage also has a net across its bottom (the end the cylinder's axis points away from).
    #[serde(default = "yes")]
    pub bottom: bool,
    /// The net stands in open water, where the flow can pass around it: the screen model's
    /// coefficients refer to the speed far upstream, and the flow slows down on its way into the
    /// net (momentum theory), so the force at the local speed is raised to match. Off: all the
    /// flow passes through (a net across a flume), and the coefficients act at the local speed.
    #[serde(default = "yes")]
    pub open_water: bool,
}

impl Net {
    pub fn problem(&self) -> Option<String> {
        if let Some(sn) = self.solidity {
            if !(sn.is_finite() && sn > 0.0 && sn < 1.0) {
                return Some("the net solidity must be above 0 and below 1".into());
            }
        }
        if !(self.twine_diameter.is_finite() && self.twine_diameter > 0.0) {
            return Some("the twine diameter must be above 0 m".into());
        }
        if !(self.bar_length.is_finite() && self.bar_length > self.twine_diameter) {
            return Some("the mesh bar length must be longer than the twine diameter".into());
        }
        if let Some(t) = self.thickness {
            if !(t.is_finite() && t > 0.0) {
                return Some("the net layer's thickness must be above 0 m".into());
            }
        }
        None
    }

    /// The solidity: as given, or 2d/l − (d/l)² from the twines.
    pub fn sn(&self) -> f64 {
        self.solidity.unwrap_or_else(|| crate::porous::net_solidity(self.twine_diameter, self.bar_length))
    }

    /// The solidity with where it came from.
    pub fn solidity_resolved(&self) -> crate::resolved::Resolved<f64> {
        match self.solidity {
            Some(s) => crate::resolved::Resolved::user(s),
            None => crate::resolved::Resolved::auto(
                self.sn(),
                "net.solidity",
                "Sn = 2 d/l − (d/l)² (knotless square mesh: two sets of twines less their overlap)",
                vec![
                    crate::resolved::Input::new("twine diameter d", format!("{} mm", self.twine_diameter * 1e3)),
                    crate::resolved::Input::new("mesh bar length l", format!("{} mm", self.bar_length * 1e3)),
                ],
            ),
        }
    }
}

/// A propeller or rotor as a disk of body forces over the zone (a cylinder: its axis is the
/// direction the disk pushes the fluid, its radius the propeller's, its length the disk's
/// thickness). Thrust acts along the axis, torque about it.
///
/// The thrust and torque are given (`mode` = given, the default), or come every iteration from
/// the propeller's open-water curve KT(J), KQ(J) at the advance ratio J = V_A/(nD) the flow gives
/// (`mode` = open_water): T = ρ n² D⁴ KT, Q = ρ n² D⁵ KQ, with D the zone's diameter and n the
/// rotation rate. The finite-volume solver spreads them over the cells inside so that their sum
/// is the thrust and torque exactly (`fluidcraft_fv::actuator_disk`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ActuatorDisk {
    /// Thrust on the fluid along the zone's axis, N (with `mode` given). Negative: the disk
    /// brakes the flow along its axis (a turbine).
    #[serde(default)]
    pub thrust: f64,
    /// Torque the disk puts on the fluid, N·m, in the sense the propeller turns (`rotation`):
    /// positive when the propeller drives the flow (with `mode` given).
    #[serde(default)]
    pub torque: f64,
    /// Radius of the hub, m: no force inside it.
    #[serde(default)]
    pub hub_radius: f64,
    /// Which way the propeller turns, seen from behind it (from downstream, looking upstream at
    /// the disk, as a ship's propeller is seen from astern). The swirl it gives the flow turns
    /// the same way. Without it: anticlockwise, right-handed about the axis.
    #[serde(default)]
    pub rotation: Rotation,
    /// How the thrust and torque are spread from the hub to the tip.
    #[serde(default)]
    pub distribution: Distribution,
    /// Where the thrust and torque come from: given, or the open-water curve.
    #[serde(default)]
    pub mode: DiskMode,
    /// Rotation rate, revolutions per minute. Needed with the open-water curve; with a given
    /// thrust it is optional (0) and gives the advance ratio and coefficients in the report.
    #[serde(default)]
    pub rpm: f64,
    /// The propeller's open-water curve: thrust and torque coefficients against the advance
    /// ratio, J increasing (`mode` = open_water).
    #[serde(default)]
    pub open_water: Vec<OpenWaterPoint>,
    /// Where the advance speed V_A of the open-water curve is measured.
    #[serde(default)]
    pub inflow: Inflow,
    /// With `inflow` = upstream: how far upstream of the disk's centre the plane is, in
    /// propeller diameters.
    #[serde(default = "one")]
    pub upstream_diameters: f64,
    /// The blades, whose sections give the thrust and torque (`mode` = blade_element;
    /// [`crate::blades`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blades: Option<crate::blades::Blades>,
}

impl Default for ActuatorDisk {
    fn default() -> Self {
        ActuatorDisk {
            thrust: 0.0,
            torque: 0.0,
            hub_radius: 0.0,
            rotation: Rotation::default(),
            distribution: Distribution::default(),
            mode: DiskMode::default(),
            rpm: 0.0,
            open_water: Vec::new(),
            inflow: Inflow::default(),
            upstream_diameters: 1.0,
            blades: None,
        }
    }
}

/// The sense a propeller turns, seen from behind it: from downstream, looking upstream at the
/// disk, as a ship's propeller is seen from astern and an aircraft's from the cockpit.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Rotation {
    /// Clockwise seen from behind: a right-handed ship propeller (left-handed about the zone's
    /// axis, which points downstream).
    Clockwise,
    /// Anticlockwise seen from behind: a left-handed ship propeller (right-handed about the
    /// zone's axis).
    #[default]
    Anticlockwise,
}

impl Rotation {
    pub const ALL: [Rotation; 2] = [Rotation::Clockwise, Rotation::Anticlockwise];

    pub fn id(self) -> &'static str {
        match self {
            Rotation::Clockwise => "clockwise",
            Rotation::Anticlockwise => "anticlockwise",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Rotation::Clockwise => "Clockwise seen from behind (right-handed propeller)",
            Rotation::Anticlockwise => "Anticlockwise seen from behind (left-handed propeller)",
        }
    }

    /// +1 when the swirl is right-handed about the zone's axis (anticlockwise seen from
    /// behind), −1 otherwise.
    pub fn sign(self) -> f64 {
        match self {
            Rotation::Clockwise => -1.0,
            Rotation::Anticlockwise => 1.0,
        }
    }
}

/// How a disk's thrust and torque are spread over its radius.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Distribution {
    /// The same force per volume from the hub to the tip: the loading of momentum theory.
    #[default]
    Uniform,
    /// A propeller's loading, zero at the hub and the tip and largest at about two thirds of
    /// the blade: the optimum-type distribution of Hough & Ordway (1965) as used for ship
    /// propellers by Stern et al. (1988).
    Optimum,
}

impl Distribution {
    pub const ALL: [Distribution; 2] = [Distribution::Uniform, Distribution::Optimum];

    pub fn id(self) -> &'static str {
        match self {
            Distribution::Uniform => "uniform",
            Distribution::Optimum => "optimum",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Distribution::Uniform => "Uniform (momentum theory)",
            Distribution::Optimum => "Propeller (Hough–Ordway optimum)",
        }
    }
}

/// Where a disk's thrust and torque come from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DiskMode {
    /// The thrust and torque as given.
    #[default]
    Given,
    /// From the open-water curve at the rotation rate and the advance speed the flow gives,
    /// updated every iteration (self-propulsion, a propeller behind a hull).
    OpenWater,
    /// From the blades: each annulus's sections take their lift and drag at the flow they meet
    /// at the disk, time-averaged over a turn ("Blade Element Method" of STAR-CCM+'s virtual
    /// disk, Fluent's "Virtual Blade Model"; [`crate::blades`]).
    BladeElement,
}

impl DiskMode {
    pub const ALL: [DiskMode; 3] = [DiskMode::Given, DiskMode::OpenWater, DiskMode::BladeElement];

    pub fn id(self) -> &'static str {
        match self {
            DiskMode::Given => "given",
            DiskMode::OpenWater => "open_water",
            DiskMode::BladeElement => "blade_element",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            DiskMode::Given => "Thrust and torque given",
            DiskMode::OpenWater => "Open-water curve and rotation rate",
            DiskMode::BladeElement => "Blade elements (sections and polars)",
        }
    }
}

/// Where the advance speed V_A of a disk on its open-water curve is measured.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Inflow {
    /// The axial velocity averaged over the disk's cells, less the speed the disk itself adds
    /// there by momentum theory (w = T/(2ρAV)): works behind a hull, where no plane upstream is
    /// free of it. Exact for a uniformly loaded disk in momentum theory.
    #[default]
    Disk,
    /// The axial velocity averaged over a disk-sized plane `upstream_diameters` upstream: for
    /// open water and ducts. It still holds some of the disk's own induced speed (about 10 %
    /// of it one diameter upstream).
    Upstream,
}

impl Inflow {
    pub const ALL: [Inflow; 2] = [Inflow::Disk, Inflow::Upstream];

    pub fn id(self) -> &'static str {
        match self {
            Inflow::Disk => "disk",
            Inflow::Upstream => "upstream",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Inflow::Disk => "At the disk, less its own induced speed",
            Inflow::Upstream => "On a plane upstream",
        }
    }
}

/// One point of a propeller's open-water curve.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct OpenWaterPoint {
    /// Advance ratio J = V_A/(nD).
    pub j: f64,
    /// Thrust coefficient KT = T/(ρ n² D⁴).
    pub kt: f64,
    /// Torque coefficient KQ = Q/(ρ n² D⁵).
    pub kq: f64,
}

/// Linear interpolation in `points` (x increasing) at `x`, held at the end values outside
/// them; and whether `x` lies within them.
fn interpolate<const N: usize>(points: &[(f64, [f64; N])], x: f64) -> Option<([f64; N], bool)> {
    let (first, last) = (points.first()?, points.last()?);
    if x <= first.0 {
        return Some((first.1, x >= first.0));
    }
    if x >= last.0 {
        return Some((last.1, x <= last.0));
    }
    let k = points.windows(2).position(|w| x <= w[1].0)?;
    let (a, b) = (&points[k], &points[k + 1]);
    let t = (x - a.0) / (b.0 - a.0);
    Some((std::array::from_fn(|i| a.1[i] + t * (b.1[i] - a.1[i])), true))
}

/// What is wrong with the x values of a curve, if anything: not numbers, or not increasing.
fn curve_problem(xs: impl Iterator<Item = f64>, what: &str) -> Option<String> {
    let mut last = f64::NEG_INFINITY;
    for x in xs {
        if !x.is_finite() {
            return Some(format!("the {what} of the curve must be numbers"));
        }
        if x <= last {
            return Some(format!("the {what} of the curve must increase from row to row"));
        }
        last = x;
    }
    None
}

/// Fewer cells than this along a propeller disk's or fan's radius go against ITTC 7.5-03-03-01
/// (2024), §2.1.2: "discretize the propeller radius in at least 10 elements". The solver checks
/// the mesh it gets, the advisor the cell size an automated mesh will give.
pub const CELLS_ALONG_RADIUS: f64 = 10.0;
/// Fewer cells than this through a disk's thickness hold its pressure jump in one or two cell
/// layers (ITTC 7.5-03-03-01 asks for 10 through a propeller's axial extent).
pub const CELLS_THROUGH_THICKNESS: f64 = 3.0;
/// A disk or fan with fewer cells than this has its force in a handful of cells.
pub const FEW_CELLS: usize = 20;
/// A disk or fan whose cells (outside the hub) fill less than this share of its cylinder is
/// partly outside the fluid (in a hull or a wall, or larger than the duct it sits in).
pub const LEAST_FILLED: f64 = 0.5;
/// An inlet or outlet closer than this many diameters to a propeller disk: about 3 % of the
/// disk's induced speed is left two diameters upstream, and the slipstream has 98.5 % of its
/// final speed two diameters downstream (a uniformly loaded disk's vortex cylinder, on the axis).
pub const CLEAR_DIAMETERS: f64 = 2.0;

impl ActuatorDisk {
    pub fn problem(&self) -> Option<String> {
        if !(self.thrust.is_finite() && self.torque.is_finite()) {
            return Some("the thrust and torque of the disk must be numbers".into());
        }
        if !(self.hub_radius.is_finite() && self.hub_radius >= 0.0) {
            return Some("the hub radius must be zero or above".into());
        }
        if !(self.rpm.is_finite() && self.rpm >= 0.0) {
            return Some("the rotation rate must be zero or above (the sense is set by the rotation)".into());
        }
        if self.mode == DiskMode::OpenWater {
            if self.rpm <= 0.0 {
                return Some("a disk on its open-water curve needs the rotation rate (rpm)".into());
            }
            if self.open_water.len() < 2 {
                return Some("the open-water curve needs at least two rows (J, KT, KQ)".into());
            }
            if let Some(p) = curve_problem(self.open_water.iter().map(|p| p.j), "advance ratios J") {
                return Some(p);
            }
            if self.open_water.iter().any(|p| !(p.kt.is_finite() && p.kq.is_finite())) {
                return Some("the KT and KQ of the open-water curve must be numbers".into());
            }
            if self.inflow == Inflow::Upstream && !(self.upstream_diameters.is_finite() && self.upstream_diameters > 0.0) {
                return Some("the upstream plane must lie upstream: give a distance above 0 diameters".into());
            }
        }
        if self.mode == DiskMode::BladeElement {
            return crate::blades::disk_problem(self);
        }
        None
    }

    /// Rotation rate, revolutions per second.
    pub fn rps(&self) -> f64 {
        self.rpm / 60.0
    }

    /// The open-water curve's KT and KQ at advance ratio `j` (linear between its rows, the end
    /// row's beyond them), and whether `j` lies within the curve. None without rows.
    pub fn coefficients(&self, j: f64) -> Option<(f64, f64, bool)> {
        let pts: Vec<(f64, [f64; 2])> = self.open_water.iter().map(|p| (p.j, [p.kt, p.kq])).collect();
        interpolate(&pts, j).map(|([kt, kq], inside)| (kt, kq, inside))
    }

    /// The range of advance ratios the open-water curve covers.
    pub fn j_range(&self) -> Option<(f64, f64)> {
        Some((self.open_water.first()?.j, self.open_water.last()?.j))
    }
}

/// A fan as a uniform push along the zone's axis (a cylinder: its axis is the direction the
/// fan blows, its length the fan's thickness): the pressure rise of the fan curve at the
/// volume flow through the fan, times the fan's area, spread evenly over the cells inside.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Fan {
    /// The fan curve: static pressure rise against volume flow, flow increasing. One row: the
    /// same pressure rise at every flow.
    pub curve: Vec<FanPoint>,
    /// Radius of the hub, m: no force inside it, and the fan's area is the ring around it.
    #[serde(default)]
    pub hub_radius: f64,
}

/// One point of a fan curve.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FanPoint {
    /// Volume flow through the fan, m³/s.
    pub flow: f64,
    /// Pressure rise across the fan, Pa.
    pub pressure_rise: f64,
}

impl Fan {
    pub fn problem(&self) -> Option<String> {
        if self.curve.is_empty() {
            return Some("the fan curve needs at least one row (flow, pressure rise)".into());
        }
        if let Some(p) = curve_problem(self.curve.iter().map(|p| p.flow), "flows") {
            return Some(p);
        }
        if self.curve.iter().any(|p| !p.pressure_rise.is_finite()) {
            return Some("the pressure rises of the fan curve must be numbers".into());
        }
        if !(self.hub_radius.is_finite() && self.hub_radius >= 0.0) {
            return Some("the hub radius must be zero or above".into());
        }
        None
    }

    /// The pressure rise (Pa) at volume flow `q` (m³/s): linear between the curve's rows, the
    /// end row's beyond them; and whether `q` lies within the curve.
    pub fn pressure_rise(&self, q: f64) -> (f64, bool) {
        let pts: Vec<(f64, [f64; 1])> = self.curve.iter().map(|p| (p.flow, [p.pressure_rise])).collect();
        interpolate(&pts, q).map_or((0.0, false), |([dp], inside)| (dp, inside))
    }
}

/// What is wrong with a hub of radius `hub` in the cylinder `shape`, if anything.
fn hub_problem(hub: f64, shape: &ZoneShape) -> Option<String> {
    match shape {
        ZoneShape::Cylinder { radius, .. } if hub >= *radius => {
            Some(format!("the hub radius ({hub}) must be smaller than the zone's radius ({radius})", hub = In(hub, "m"), radius = In(*radius, "m")))
        }
        _ => None,
    }
}

/// A rotating frame of reference (MRF): the zone's flow is solved as seen from the rotor,
/// turning at `rpm` about an axis through `origin`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Rotating {
    /// Rotation rate, revolutions per minute, right-handed about the axis.
    pub rpm: f64,
    /// A point on the axis, m. None: the centre of the zone's cylinder.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub origin: Option<[f64; 3]>,
    /// Direction of the axis. None: the axis of the zone's cylinder.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// How the zone is solved: a frozen rotor (moving reference frame, the default) or a
    /// sliding mesh ([`crate::rotation`]).
    #[serde(default)]
    pub mode: crate::rotation::RotatingMode,
}

impl Rotating {
    pub fn problem(&self) -> Option<String> {
        if !self.rpm.is_finite() {
            return Some("the rotation rate must be a number".into());
        }
        if self.origin.is_some_and(|o| !finite3(&o)) {
            return Some("the axis origin must be a point".into());
        }
        if self.axis.is_some_and(|a| !nonzero3(&a)) {
            return Some("the rotation axis must not be zero".into());
        }
        None
    }

    /// Angular velocity, rad/s.
    pub fn omega(&self) -> f64 {
        self.rpm * std::f64::consts::TAU / 60.0
    }

    /// The axis (origin, unit direction): the model's own, else the zone's cylinder's. None for
    /// a box or sphere zone without an axis of its own.
    pub fn axis_of(&self, shape: &ZoneShape) -> Option<([f64; 3], [f64; 3])> {
        let (c, a) = match shape {
            ZoneShape::Cylinder { centre, axis, .. } => (Some(*centre), Some(*axis)),
            _ => (None, None),
        };
        let origin = self.origin.or(c)?;
        let axis = crate::setup::unit(self.axis.or(a)?)?;
        Some((origin, axis))
    }
}

impl PhysicsZone {
    /// The zone with the case on a turntable: turned `degrees` about the vertical through the origin, x
    /// towards y, with the directions its model has of its own (the layers of a porous medium, the axis
    /// of a rotor).
    pub fn turned(&self, degrees: f64) -> PhysicsZone {
        let by = |v: [f64; 3]| crate::setup::turned_by(v, degrees);
        let model = match self.model.clone() {
            ZoneModel::Porous(p) => ZoneModel::Porous(Porous { direction_1: by(p.direction_1), direction_2: by(p.direction_2), ..p }),
            ZoneModel::Rotating(r) => ZoneModel::Rotating(Rotating { origin: r.origin.map(by), axis: r.axis.map(by), ..r }),
            // these follow the shape's axis, or have no direction
            m @ (ZoneModel::ActuatorDisk(_) | ZoneModel::Net(_) | ZoneModel::Fan(_) | ZoneModel::ActuatorLine(_) | ZoneModel::Vegetation(_)) => m,
        };
        PhysicsZone { shape: self.shape.turned(degrees), model, ..self.clone() }
    }

    /// What is wrong with the zone, if anything.
    pub fn problem(&self) -> Option<String> {
        if let Some(p) = self.shape.problem() {
            return Some(format!("zone \"{}\": {p}", self.name));
        }
        if let Some(p) = self.model.problem() {
            return Some(format!("zone \"{}\": {p}", self.name));
        }
        match &self.model {
            ZoneModel::ActuatorDisk(_) if !matches!(self.shape, ZoneShape::Cylinder { .. }) => {
                Some(format!("zone \"{}\": a propeller disk needs a cylinder (its axis is the shaft)", self.name))
            }
            ZoneModel::Rotating(r) if r.axis_of(&self.shape).is_none() => {
                Some(format!("zone \"{}\": a rotating frame needs an axis: give one, or make the zone a cylinder", self.name))
            }
            ZoneModel::Net(_) if matches!(self.shape, ZoneShape::Sphere { .. }) => {
                Some(format!("zone \"{}\": a net needs a cylinder (a cage) or a thin box (a flat panel)", self.name))
            }
            ZoneModel::Fan(_) if !matches!(self.shape, ZoneShape::Cylinder { .. }) => {
                Some(format!("zone \"{}\": a fan needs a cylinder (its axis is the direction it blows)", self.name))
            }
            ZoneModel::ActuatorLine(_) if !matches!(self.shape, ZoneShape::Cylinder { .. }) => {
                Some(format!("zone \"{}\": an actuator line needs a cylinder (its axis is the rotor's shaft, its radius the blades' tip)", self.name))
            }
            ZoneModel::ActuatorLine(l) => hub_problem(l.hub_radius, &self.shape).map(|p| format!("zone \"{}\": {p}", self.name)),
            ZoneModel::ActuatorDisk(d) => hub_problem(d.hub_radius, &self.shape).map(|p| format!("zone \"{}\": {p}", self.name)),
            ZoneModel::Fan(f) => hub_problem(f.hub_radius, &self.shape).map(|p| format!("zone \"{}\": {p}", self.name)),
            _ => None,
        }
    }
}

/// Zones a free-surface (volume-of-fluid) run does not take, in region `r` (tree node `node`)
/// whose physics has a free surface when `free_surface`: actuator lines. Porous zones, nets,
/// vegetation, propeller disks and fans act in free-surface runs (`fluidcraft_fv::vof::zones`), and so do
/// rotating zones, frozen rotors and sliding meshes alike (`fluidcraft_fv::vof::rotation`).
pub fn free_surface_issues(r: &crate::setup::Region, free_surface: bool, node: &crate::issue::NodePath) -> Vec<crate::issue::Issue> {
    if !free_surface {
        return vec![];
    }
    r.zones
        .iter()
        .filter_map(|z| {
            let (what, rule, fix) = match z.model {
                ZoneModel::ActuatorLine(_) => ("an actuator line", "zone.actuator_line_free_surface", "Delete the actuator line"),
                _ => return None,
            };
            Some(
                crate::issue::Issue::error(
                    node.child("zones").child(&z.name),
                    format!("zone \"{}\" is {what}, which the free-surface solver does not take yet: a propeller under the free surface can be a propeller disk instead", z.name),
                )
                .rule(rule)
                .fix(fix, "setup.delete", serde_json::json!({"kind": "zone", "name": z.name, "region": r.name})),
            )
        })
        .collect()
}

crate::objects::named!(PhysicsZone);

impl crate::setup::Provenanced for PhysicsZone {
    fn provenance(&self) -> &Provenance {
        &self.provenance
    }
    fn provenance_mut(&mut self) -> &mut Provenance {
        &mut self.provenance
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn disk() -> PhysicsZone {
        PhysicsZone {
            name: "Propeller".into(),
            shape: ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 0.05 },
            model: ZoneModel::ActuatorDisk(ActuatorDisk { thrust: 100.0, torque: 10.0, hub_radius: 0.1, ..Default::default() }),
            refine: Default::default(),
            provenance: Provenance::User,
        }
    }

    #[test]
    fn a_zone_turns_with_the_directions_of_its_own() {
        let same = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12);
        // a disk's axis is its shape's
        assert_eq!(disk().turned(90.0).shape, ZoneShape::Cylinder { centre: [0.0; 3], axis: [0.0, 1.0, 0.0], radius: 0.5, length: 0.05 });
        assert_eq!(disk().turned(90.0).model, disk().model);
        // the layers of a porous medium and the axis of a rotor are the model's own
        let layers = ZoneModel::Porous(Porous { viscous: [1e6; 3], inertial: [10.0; 3], direction_1: [1.0, 0.0, 0.0], direction_2: [0.0, 0.0, 1.0], porosity: 0.5, fit: None });
        let block = PhysicsZone { shape: ZoneShape::Box { min: [1.0, 0.0, 0.0], max: [2.0, 1.0, 1.0] }, model: layers, ..disk() };
        let t = block.turned(30.0);
        let ZoneModel::Porous(p) = &t.model else { panic!() };
        assert!(same(p.direction_1, [0.75f64.sqrt(), 0.5, 0.0]) && same(p.direction_2, [0.0, 0.0, 1.0]), "{p:?}");
        assert!(matches!(t.shape, ZoneShape::TurnedBox { turn, .. } if turn == 30.0));
        let rotor = PhysicsZone { model: ZoneModel::Rotating(Rotating { rpm: 100.0, origin: Some([1.0, 0.0, 0.5]), axis: Some([1.0, 0.0, 0.0]), mode: Default::default() }), ..disk() };
        let t = rotor.turned(-90.0);
        let ZoneModel::Rotating(r) = &t.model else { panic!() };
        assert!(same(r.origin.unwrap(), [0.0, -1.0, 0.5]) && same(r.axis.unwrap(), [0.0, -1.0, 0.0]), "{r:?}");
        // the name and all else stay
        assert_eq!((t.name, t.refine, t.provenance), (rotor.name, rotor.refine, rotor.provenance));
    }

    #[test]
    fn zones_round_trip_through_json() {
        let z = disk();
        let j = serde_json::to_value(&z).unwrap();
        assert_eq!(j["model"]["type"], "actuator_disk");
        assert_eq!(j["shape"]["type"], "cylinder");
        assert_eq!(serde_json::from_value::<PhysicsZone>(j).unwrap(), z);
        let p: PhysicsZone = serde_json::from_value(serde_json::json!({
            "name": "Bed", "shape": {"type": "box", "min": [0, 0, 0], "max": [1, 1, 1]},
            "model": {"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [10, 10, 10]}
        }))
        .unwrap();
        assert_eq!(p.model.id(), "porous");
        assert!(p.problem().is_none());
    }

    #[test]
    fn problems_are_found() {
        assert!(disk().problem().is_none());
        let mut z = disk();
        z.shape = ZoneShape::Sphere { centre: [0.0; 3], radius: 1.0 };
        assert!(z.problem().unwrap().contains("cylinder"));
        let r = PhysicsZone { model: ZoneModel::Rotating(Rotating { rpm: 100.0, origin: None, axis: None, mode: Default::default() }), ..z.clone() };
        assert!(r.problem().unwrap().contains("axis"));
        let r = PhysicsZone { model: ZoneModel::Rotating(Rotating { rpm: 100.0, origin: Some([0.0; 3]), axis: Some([0.0, 0.0, 2.0]), mode: Default::default() }), ..z };
        assert!(r.problem().is_none());
        let ZoneModel::Rotating(rot) = &r.model else { unreachable!() };
        assert_eq!(rot.axis_of(&r.shape).unwrap().1, [0.0, 0.0, 1.0]);
        assert!((rot.omega() - 100.0 * std::f64::consts::TAU / 60.0).abs() < 1e-12);
        let mut p = disk();
        p.model = ZoneModel::Porous(Porous { viscous: [-1.0, 0.0, 0.0], inertial: [0.0; 3], direction_1: x_axis(), direction_2: y_axis(), porosity: 1.0, fit: None });
        assert!(p.problem().unwrap().contains("resistances"));
    }

    fn porous(fit: Option<PorousFit>) -> Porous {
        Porous { viscous: [1e5, 1e6, 1e6], inertial: [10.0, 0.0, 0.0], direction_1: [1.0, 1.0, 0.0], direction_2: [0.0, 0.0, 3.0], porosity: 0.4, fit }
    }

    #[test]
    fn porous_resistances_come_from_the_fit() {
        let p = porous(None);
        let f = p.frame().unwrap();
        let s = 0.5f64.sqrt();
        assert!((f[0][0] - s).abs() < 1e-12 && (f[1][2] - 1.0).abs() < 1e-12 && (f[2][0] - s).abs() < 1e-12 && (f[2][1] + s).abs() < 1e-12, "{f:?}");
        assert_eq!(p.resistance(1e-6, 1000.0).unwrap().viscous, [1e5, 1e6, 1e6]);
        let bed = porous(Some(PorousFit::PackedBed { diameter: 5e-3 }));
        let r = bed.resistance(1e-6, 1000.0).unwrap();
        assert!((r.viscous[2] - 3.375e7).abs() < 1.0 && r.why.contains("Ergun"));
        let m = porous(Some(PorousFit::Measured { points: vec![[1.0, 32.0], [3.0, 276.0]], thickness: 0.1, transverse: 100.0 }));
        let r = m.resistance(1e-6, 1000.0).unwrap();
        assert!((r.viscous[0] - 2e4).abs() < 1e-6 && (r.inertial[0] - 0.6).abs() < 1e-12, "{r:?}");
        assert!((r.inertial[1] - 60.0).abs() < 1e-9);
        let mut parallel = porous(None);
        parallel.direction_2 = [2.0, 2.0, 0.0];
        assert!(parallel.problem().unwrap().contains("parallel"));
        assert!(porous(Some(PorousFit::PackedBed { diameter: 0.0 })).problem().is_some());
        // old files without a fit still load
        let j = serde_json::json!({"type": "porous", "viscous": [1, 1, 1], "inertial": [0, 0, 0]});
        let ZoneModel::Porous(p) = serde_json::from_value::<ZoneModel>(j).unwrap() else { unreachable!() };
        assert!(p.fit.is_none() && p.porosity == 1.0);
        let j = serde_json::to_value(ZoneModel::Porous(bed)).unwrap();
        assert_eq!(j["fit"]["from"], "packed_bed");
    }

    #[test]
    fn nets_check_and_resolve_their_solidity() {
        let n = Net { solidity: None, twine_diameter: 2.8e-3, bar_length: 29e-3, screen: Default::default(), thickness: None, bottom: true, open_water: true };
        assert!(n.problem().is_none());
        let r = n.solidity_resolved();
        assert!(r.is_auto() && (r.value - 0.1838).abs() < 1e-3, "{r:?}");
        assert!(r.explain("Sn").contains("twine diameter d = 2.8 mm"));
        let z = PhysicsZone { name: "Cage".into(), shape: ZoneShape::Sphere { centre: [0.0; 3], radius: 1.0 }, model: ZoneModel::Net(n.clone()), refine: Default::default(), provenance: Provenance::User };
        assert!(z.problem().unwrap().contains("cylinder"));
        let j = serde_json::json!({"type": "net", "twine_diameter": 0.003, "bar_length": 0.02, "solidity": 0.25});
        let m: ZoneModel = serde_json::from_value(j).unwrap();
        assert_eq!(m.id(), "net");
        let ZoneModel::Net(n2) = &m else { unreachable!() };
        assert!(n2.bottom && n2.open_water && n2.sn() == 0.25 && !n2.solidity_resolved().is_auto());
        assert!(Net { bar_length: 1e-3, ..n.clone() }.problem().unwrap().contains("bar length"));
        assert!(Net { solidity: Some(1.2), ..n }.problem().unwrap().contains("solidity"));
    }
}

#[cfg(test)]
mod disk_tests {
    use super::*;
    use serde_json::json;

    fn zone(model: serde_json::Value) -> PhysicsZone {
        serde_json::from_value(json!({
            "name": "Prop",
            "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [1, 0, 0], "radius": 0.5, "length": 0.05},
            "model": model
        }))
        .unwrap()
    }

    #[test]
    fn an_old_disk_loads_with_the_given_thrust_and_its_old_sense() {
        let z = zone(json!({"type": "actuator_disk", "thrust": 100.0, "torque": 10.0}));
        let ZoneModel::ActuatorDisk(d) = &z.model else { unreachable!() };
        assert_eq!(d.mode, DiskMode::Given);
        assert_eq!(d.distribution, Distribution::Uniform);
        // the torque was right-handed about the axis
        assert_eq!(d.rotation.sign(), 1.0);
        assert!(z.problem().is_none());
        // and the new settings round-trip
        let j = serde_json::to_value(&z).unwrap();
        assert_eq!(j["model"]["rotation"], "anticlockwise");
        assert_eq!(j["model"]["mode"], "given");
        assert_eq!(serde_json::from_value::<PhysicsZone>(j).unwrap(), z);
    }

    #[test]
    fn the_open_water_curve_is_interpolated_and_held_at_its_ends() {
        let d = ActuatorDisk {
            mode: DiskMode::OpenWater,
            rpm: 600.0,
            open_water: vec![OpenWaterPoint { j: 0.1, kt: 0.5, kq: 0.07 }, OpenWaterPoint { j: 0.5, kt: 0.3, kq: 0.05 }, OpenWaterPoint { j: 0.9, kt: 0.1, kq: 0.02 }],
            ..Default::default()
        };
        assert!(d.problem().is_none());
        assert_eq!(d.rps(), 10.0);
        let (kt, kq, inside) = d.coefficients(0.3).unwrap();
        assert!((kt - 0.4).abs() < 1e-12 && (kq - 0.06).abs() < 1e-12 && inside);
        let (kt, kq, inside) = d.coefficients(0.7).unwrap();
        assert!((kt - 0.2).abs() < 1e-12 && (kq - 0.035).abs() < 1e-12 && inside);
        assert_eq!(d.coefficients(1.2), Some((0.1, 0.02, false)));
        assert_eq!(d.coefficients(0.0), Some((0.5, 0.07, false)));
        assert_eq!(d.coefficients(0.1), Some((0.5, 0.07, true)));
        assert_eq!(d.j_range(), Some((0.1, 0.9)));
    }

    #[test]
    fn disk_and_fan_problems_are_found() {
        let bad = |m: serde_json::Value| zone(m).problem().unwrap_or_default();
        assert!(bad(json!({"type": "actuator_disk", "thrust": 1.0, "mode": "open_water", "open_water": [{"j": 0.1, "kt": 0.3, "kq": 0.04}, {"j": 0.5, "kt": 0.1, "kq": 0.02}]}))
            .contains("rotation rate"));
        assert!(bad(json!({"type": "actuator_disk", "thrust": 1.0, "mode": "open_water", "rpm": 100.0, "open_water": [{"j": 0.1, "kt": 0.3, "kq": 0.04}]})).contains("two rows"));
        assert!(bad(json!({"type": "actuator_disk", "thrust": 1.0, "mode": "open_water", "rpm": 100.0, "open_water": [{"j": 0.5, "kt": 0.3, "kq": 0.04}, {"j": 0.5, "kt": 0.1, "kq": 0.02}]})).contains("increase"));
        assert!(bad(json!({"type": "actuator_disk", "thrust": 1.0, "hub_radius": 0.6})).contains("smaller than the zone's radius"));
        assert!(bad(json!({"type": "actuator_disk", "thrust": 1.0, "rpm": -5.0})).contains("rotation rate"));
        assert!(bad(json!({"type": "fan", "curve": []})).contains("at least one row"));
        assert!(bad(json!({"type": "fan", "curve": [{"flow": 2.0, "pressure_rise": 100.0}, {"flow": 1.0, "pressure_rise": 50.0}]})).contains("increase"));
        let mut f = zone(json!({"type": "fan", "curve": [{"flow": 0.0, "pressure_rise": 300.0}, {"flow": 10.0, "pressure_rise": 0.0}]}));
        assert!(f.problem().is_none());
        assert_eq!(f.model.id(), "fan");
        f.shape = ZoneShape::Box { min: [0.0; 3], max: [1.0; 3] };
        assert!(f.problem().unwrap().contains("a fan needs a cylinder"));
    }

    #[test]
    fn the_fan_curve_gives_the_pressure_rise_at_the_flow() {
        let f = Fan { curve: vec![FanPoint { flow: 0.0, pressure_rise: 300.0 }, FanPoint { flow: 10.0, pressure_rise: 100.0 }], hub_radius: 0.0 };
        assert_eq!(f.pressure_rise(5.0), (200.0, true));
        assert_eq!(f.pressure_rise(12.0), (100.0, false));
        assert_eq!(f.pressure_rise(-1.0), (300.0, false));
        let one = Fan { curve: vec![FanPoint { flow: 3.0, pressure_rise: 50.0 }], hub_radius: 0.0 };
        assert_eq!(one.pressure_rise(100.0).0, 50.0);
    }
}
