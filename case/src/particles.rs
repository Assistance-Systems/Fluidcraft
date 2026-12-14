// SPDX-License-Identifier: AGPL-3.0-or-later
//! Lagrangian particles in the run model: droplets, dust, sand or bubbles carried by the flow
//! ("Lagrangian multiphase" in STAR-CCM+, "Discrete phase model (DPM)" in Fluent).
//!
//! * [`ParticleModel`] – the particle model of a physics: the forces on a particle, turbulent
//!   dispersion, one- or two-way coupling and how finely tracks are stepped.
//! * [`Injector`] – where particles come from (a point, a cone-shaped spray or a boundary), how
//!   big and how heavy they are, the mass flow and how many parcels stand for it
//!   (STAR-CCM+: injector; Fluent: injection).
//! * [`ParticleBc`] – what a boundary does with a particle that reaches it: rebound, stick,
//!   escape, or join the wall's liquid film (Fluent: the DPM boundary condition reflect, trap,
//!   escape or wall-film).
//! * [`ParticleResults`] – what a run gives back: the tracks, the parcels in flight and where
//!   the particles ended up, per boundary ("fates").
//! * Wall erosion by particle impacts ([`crate::erosion`]), and droplets that break up and
//!   evaporate ([`crate::droplets`]): optional parts of the model.
//!
//! A *parcel* is one computed particle that stands for many real particles of the same size and
//! density (STAR-CCM+: parcel; Fluent: particle stream). Each parcel follows Newton's second law
//! with the forces of the model; a steady run tracks the parcels through the converged flow at
//! its end, a transient run moves them with every time step of the flow.
//!
//! Units are SI: diameters in m, densities in kg/m³, mass flows in kg/s, angles in radians.

use crate::issue::{Issue, NodePath};
use crate::objects::Named;
use crate::provenance::Provenance;
use serde::{Deserialize, Serialize};
use serde_json::json;

fn yes() -> bool {
    true
}

fn is_false(b: &bool) -> bool {
    !*b
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_zero_u32(x: &u32) -> bool {
    *x == 0
}

fn is_zero_u64(x: &u64) -> bool {
    *x == 0
}

// ------------------------------------------------------------------ the model

/// Whether the particles act back on the flow.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Coupling {
    /// The flow moves the particles; the particles do not change the flow. Right while the
    /// particles take up less than about 1e-6 of the volume (Elghobashi 1994).
    #[default]
    OneWay,
    /// The particles' drag also pushes on the flow (a momentum source in the cells they cross;
    /// Crowe, Sharma and Stock 1977). Needed above about 1e-6 of the volume.
    TwoWay,
}

/// The drag coefficient of a sphere as a function of its Reynolds number.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DragLaw {
    /// Schiller and Naumann (1933): C_D = 24/Re (1 + 0.15 Re^0.687) up to Re = 1000, 0.44
    /// above. The usual choice for solid spheres and small droplets.
    #[default]
    SchillerNaumann,
    /// Morsi and Alexander (1972): C_D = a₁ + a₂/Re + a₃/Re², fitted piecewise from Re 0.1 to 5e4.
    MorsiAlexander,
    /// Stokes drag, C_D = 24/Re: exact for creeping flow (Re ≪ 1) only.
    Stokes,
}

impl DragLaw {
    pub fn label(self) -> &'static str {
        match self {
            DragLaw::SchillerNaumann => "Schiller-Naumann",
            DragLaw::MorsiAlexander => "Morsi-Alexander",
            DragLaw::Stokes => "Stokes",
        }
    }
}

/// The particle model of a physics ("Lagrangian multiphase" with a Lagrangian phase in
/// STAR-CCM+; "Discrete phase model" in Fluent). Gravity and buoyancy come from the physics'
/// gravity; drag always acts.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ParticleModel {
    /// One-way (the default) or two-way coupling with the flow.
    #[serde(default)]
    pub coupling: Coupling,
    /// Drag law (Schiller–Naumann by default).
    #[serde(default)]
    pub drag: DragLaw,
    /// Pressure-gradient force: the fluid's own acceleration acting on the particle's volume.
    /// Matters when the particle is not much heavier than the fluid (bubbles, sand in water);
    /// negligible for droplets and dust in air.
    #[serde(default, skip_serializing_if = "is_false")]
    pub pressure_gradient: bool,
    /// Virtual (added) mass: the fluid the particle drags along when it speeds up, half its own
    /// volume for a sphere. Needed for bubbles.
    #[serde(default, skip_serializing_if = "is_false")]
    pub virtual_mass: bool,
    /// Saffman lift in shear flow (Saffman 1965, 1968): pushes a particle that lags the flow
    /// towards the faster fluid. Valid for small particle Reynolds numbers.
    #[serde(default, skip_serializing_if = "is_false")]
    pub saffman_lift: bool,
    /// Turbulent dispersion by a random walk through eddies (Gosman and Ioannides 1983), from the
    /// RANS model's k and ε (or ω). On by default; it has no effect in laminar flow.
    #[serde(default = "yes")]
    pub dispersion: bool,
    /// Step length as a fraction of the cell a parcel crosses per step; 0 = automatic (0.3).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub step: f64,
    /// Longest time a parcel is followed, s; 0 = automatic (no limit but the steps). A parcel
    /// still in the flow then counts as "still in the flow" (Fluent: incomplete).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub max_time: f64,
    /// Most steps per parcel; 0 = automatic (50 000).
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub max_steps: u32,
    /// Seed of the random numbers (spray directions, sizes, the random walk), so a run repeats
    /// exactly; 0 = a fixed default seed.
    #[serde(default, skip_serializing_if = "is_zero_u64")]
    pub seed: u64,
    /// Two-way coupling of a steady run: the parcels are tracked again every so many flow
    /// iterations and their drag passed to the flow; 0 = automatic (20).
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub coupling_every: u32,
    /// Most tracks kept for scenes and saved with the run; 0 = automatic (500).
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub tracks_kept: u32,
    /// Erosion of the walls the particles hit (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub erosion: Option<crate::erosion::Erosion>,
    /// Breakup of liquid droplets (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub breakup: Option<crate::droplets::Breakup>,
    /// Heating and evaporation of liquid droplets (None: off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evaporation: Option<crate::droplets::Evaporation>,
    /// The discrete element method: every particle a real sphere that collides with the others
    /// and with the walls (None: off, parcels pass through each other).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dem: Option<crate::dem::Dem>,
    /// What droplets do when they reach a wall with a liquid film ([`ParticleBc::Film`]): the
    /// impingement regimes of Bai and Gosman (None: every droplet joins the film).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub impingement: Option<crate::film::Impingement>,
}

impl Default for ParticleModel {
    fn default() -> Self {
        ParticleModel {
            coupling: Coupling::OneWay,
            drag: DragLaw::SchillerNaumann,
            pressure_gradient: false,
            virtual_mass: false,
            saffman_lift: false,
            dispersion: true,
            step: 0.0,
            max_time: 0.0,
            max_steps: 0,
            seed: 0,
            coupling_every: 0,
            tracks_kept: 0,
            erosion: None,
            breakup: None,
            evaporation: None,
            dem: None,
            impingement: None,
        }
    }
}

impl ParticleModel {
    /// Default step as a fraction of the cell a parcel crosses.
    pub const STEP: f64 = 0.3;
    /// Default most steps per parcel.
    pub const MAX_STEPS: u32 = 50_000;
    /// Default flow iterations between two trackings of a steady two-way coupled run.
    pub const COUPLING_EVERY: u32 = 20;
    /// Default most tracks kept.
    pub const TRACKS_KEPT: u32 = 500;
    /// Seed used when none is given.
    pub const SEED: u64 = 0x5eed_1e55_f00d;

    /// The model for bubbles in a liquid: pressure gradient and virtual mass on.
    pub fn bubbles() -> ParticleModel {
        ParticleModel { pressure_gradient: true, virtual_mass: true, ..ParticleModel::default() }
    }

    pub fn step_fraction(&self) -> f64 {
        if self.step > 0.0 && self.step.is_finite() {
            self.step.clamp(0.01, 2.0)
        } else {
            Self::STEP
        }
    }

    pub fn steps_limit(&self) -> u32 {
        if self.max_steps > 0 {
            self.max_steps
        } else {
            Self::MAX_STEPS
        }
    }

    pub fn time_limit(&self) -> f64 {
        if self.max_time > 0.0 && self.max_time.is_finite() {
            self.max_time
        } else {
            f64::INFINITY
        }
    }

    pub fn rng_seed(&self) -> u64 {
        if self.seed != 0 {
            self.seed
        } else {
            Self::SEED
        }
    }

    pub fn coupling_interval(&self) -> u32 {
        if self.coupling_every > 0 {
            self.coupling_every
        } else {
            Self::COUPLING_EVERY
        }
    }

    pub fn tracks_limit(&self) -> usize {
        if self.tracks_kept > 0 {
            self.tracks_kept as usize
        } else {
            Self::TRACKS_KEPT as usize
        }
    }

    /// What is wrong with the settings, in plain words.
    pub fn problem(&self) -> Option<String> {
        if self.step < 0.0 || !self.step.is_finite() {
            return Some("the step must be a fraction of a cell above zero (0 = automatic)".into());
        }
        if self.max_time < 0.0 || !self.max_time.is_finite() {
            return Some("the longest time a parcel is followed must be zero (automatic) or more".into());
        }
        if let Some(p) = self.erosion.as_ref().and_then(|e| e.problem()) {
            return Some(p);
        }
        if let Some(p) = self.dem.as_ref().and_then(|d| d.problem()) {
            return Some(p);
        }
        self.breakup.as_ref().and_then(|b| b.problem()).or_else(|| self.evaporation.as_ref().and_then(|e| e.problem()))
    }
}

// ------------------------------------------------------------------ injectors

/// Where an injector puts its parcels and how fast they start.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InjectorShape {
    /// All parcels start at one point ("Point injector"; Fluent: single injection).
    Point {
        position: [f64; 3],
        /// Starting velocity, m/s.
        #[serde(default)]
        velocity: [f64; 3],
    },
    /// A spray: parcels leave a nozzle in directions spread evenly over a cone ("Cone
    /// injector"; Fluent: cone injection).
    Cone {
        /// The nozzle's centre.
        position: [f64; 3],
        /// The cone's axis (the spray direction).
        direction: [f64; 3],
        /// Half the cone's opening angle, rad (15° = 0.262).
        half_angle: f64,
        /// Speed of the parcels as they leave, m/s.
        speed: f64,
        /// Nozzle radius, m: parcels start spread over a disc this size (0: from the centre).
        #[serde(default, skip_serializing_if = "is_zero")]
        radius: f64,
    },
    /// Parcels spread evenly over a boundary by area, just inside the flow ("Surface
    /// injector"; Fluent: surface injection).
    Surface {
        /// The boundary, by its name (or a mesh surface such as "domain/x-").
        boundary: String,
        /// Speed into the flow, normal to the boundary, m/s; None: the flow's velocity there.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        speed: Option<f64>,
    },
    /// DEM only: fill a box with `parcels` particles at random places where they touch nothing
    /// (random sequential insertion), once, when the injector starts; they then settle into a
    /// packed bed under gravity (STAR-CCM+: random injector filling a part; Fluent: volume
    /// injection).
    Fill {
        /// The box's lowest corner, m.
        min: [f64; 3],
        /// The box's highest corner, m.
        max: [f64; 3],
        /// Let the particles settle under gravity, without the flow, before the run starts, so
        /// the run starts from a packed bed (on by default). The openings are closed while they
        /// settle, so none leaves before the run.
        #[serde(default = "yes")]
        settle: bool,
    },
}

impl InjectorShape {
    pub fn label(&self) -> &'static str {
        match self {
            InjectorShape::Point { .. } => "Point",
            InjectorShape::Cone { .. } => "Cone (spray)",
            InjectorShape::Surface { .. } => "Surface",
            InjectorShape::Fill { .. } => "Fill a box (packed bed)",
        }
    }
}

/// How the particle sizes of an injector are spread. Every parcel of an injector carries the
/// same mass, so the distribution is one of mass: in a Rosin–Rammler spray most of the mass is
/// in the larger droplets.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SizeDistribution {
    /// Every particle has this diameter, m.
    Fixed { diameter: f64 },
    /// Diameters spread evenly between `min` and `max`, m.
    Uniform { min: f64, max: f64 },
    /// Rosin–Rammler (Weibull): the mass fraction in particles larger than d is
    /// exp(−(d / size)^spread) (Rosin and Rammler 1933). `size` is the diameter with 36.8 % of
    /// the mass above it, `spread` how narrow the distribution is (3.5 is a typical spray).
    /// `min` and `max` cut it off (0 = no cut).
    RosinRammler {
        size: f64,
        spread: f64,
        #[serde(default, skip_serializing_if = "is_zero")]
        min: f64,
        #[serde(default, skip_serializing_if = "is_zero")]
        max: f64,
    },
}

impl SizeDistribution {
    /// The mass-weighted mean diameter, m (for a Rosin–Rammler distribution without cut-offs,
    /// size · Γ(1 + 1/spread)).
    pub fn mean(&self) -> f64 {
        match *self {
            SizeDistribution::Fixed { diameter } => diameter,
            SizeDistribution::Uniform { min, max } => 0.5 * (min + max),
            SizeDistribution::RosinRammler { size, spread, .. } => size * crate::particles::gamma(1.0 + 1.0 / spread),
        }
    }

    /// The smallest and largest diameter the distribution gives (the Rosin–Rammler tail without
    /// a cut is taken at 0.01 % and 99.99 % of the mass).
    pub fn range(&self) -> (f64, f64) {
        match *self {
            SizeDistribution::Fixed { diameter } => (diameter, diameter),
            SizeDistribution::Uniform { min, max } => (min.min(max), min.max(max)),
            SizeDistribution::RosinRammler { size, spread, min, max } => {
                let q = |f: f64| size * (-(1.0 - f).ln()).powf(1.0 / spread);
                let lo = if min > 0.0 { min } else { q(1e-4) };
                let hi = if max > 0.0 { max } else { q(1.0 - 1e-4) };
                (lo, hi)
            }
        }
    }

    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        match *self {
            SizeDistribution::Fixed { diameter } if !pos(diameter) => Some("the particle diameter must be above zero (in m: 50 µm is 5e-5)".into()),
            SizeDistribution::Uniform { min, max } if !pos(min) || !pos(max) || max < min => {
                Some("the diameters must be above zero, with the largest at least the smallest".into())
            }
            SizeDistribution::RosinRammler { size, spread, min, max } => {
                if !pos(size) || !pos(spread) {
                    Some("the Rosin-Rammler size and spread must be above zero".into())
                } else if min < 0.0 || max < 0.0 || (max > 0.0 && max <= min) {
                    Some("the cut-offs must be zero (none) or above zero, with the largest above the smallest".into())
                } else {
                    None
                }
            }
            _ => None,
        }
    }
}

/// A source of particles ("Injector" in STAR-CCM+, "Injection" in Fluent).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Injector {
    pub name: String,
    pub shape: InjectorShape,
    /// Particle density, kg/m³ (sand 2650, water droplets 998, glass beads 2500, air bubbles 1.2).
    pub density: f64,
    /// Particle sizes.
    pub diameter: SizeDistribution,
    /// Mass flow of particles, kg/s. It sets how many real particles each parcel stands for,
    /// which matters for two-way coupling and the particle volume fraction; the tracks
    /// themselves do not depend on it.
    #[serde(default = "Injector::default_mass_flow")]
    pub mass_flow: f64,
    /// Parcels: a steady run tracks this many from the injector; a transient run releases this
    /// many every time step while the injector is on. More parcels give smoother statistics.
    #[serde(default = "Injector::default_parcels")]
    pub parcels: u32,
    /// Transient runs: when the injector starts, s.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub start: f64,
    /// Transient runs: when it stops, s; 0 = it keeps going.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub stop: f64,
    /// The particles are droplets of this liquid (they can break up and evaporate when the
    /// particle model says so); None: solid particles or bubbles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub liquid: Option<crate::droplets::Liquid>,
    /// DEM: the contact material of its particles (None: the DEM settings' particle material).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material: Option<crate::dem::DemMaterial>,
    #[serde(default)]
    pub provenance: Provenance,
}

impl Injector {
    pub const MASS_FLOW: f64 = 1e-3;
    pub const PARCELS: u32 = 200;

    fn default_mass_flow() -> f64 {
        Self::MASS_FLOW
    }

    fn default_parcels() -> u32 {
        Self::PARCELS
    }

    /// A point injector of `diameter` particles of `density` at `position`, starting at rest.
    pub fn point(name: &str, position: [f64; 3], diameter: f64, density: f64) -> Injector {
        Injector {
            name: name.into(),
            shape: InjectorShape::Point { position, velocity: [0.0; 3] },
            density,
            diameter: SizeDistribution::Fixed { diameter },
            mass_flow: Self::MASS_FLOW,
            parcels: Self::PARCELS,
            start: 0.0,
            stop: 0.0,
            liquid: None,
            material: None,
            provenance: Provenance::User,
        }
    }

    /// Is the injector releasing parcels at time `t` (transient runs)?
    pub fn on_at(&self, t: f64) -> bool {
        t + 1e-12 >= self.start && (self.stop <= 0.0 || t < self.stop)
    }

    /// What is wrong with it, in plain words (`boundaries`: the names a surface injector may use).
    pub fn problem(&self, boundaries: &[String]) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if !pos(self.density) {
            return Some("the particle density must be above zero, kg/m³ (sand 2650, water 998, air bubbles 1.2)".into());
        }
        if let Some(p) = self.diameter.problem() {
            return Some(p);
        }
        if !(self.mass_flow.is_finite() && self.mass_flow >= 0.0) {
            return Some("the mass flow must be zero or more, kg/s".into());
        }
        if self.parcels == 0 {
            return Some("an injector needs at least one parcel".into());
        }
        if self.stop > 0.0 && self.stop <= self.start {
            return Some("the injector stops before it starts: give a stop time after the start, or 0 to keep going".into());
        }
        match &self.shape {
            InjectorShape::Cone { direction, half_angle, speed, radius, .. } => {
                if direction.iter().all(|d| *d == 0.0) || direction.iter().any(|d| !d.is_finite()) {
                    return Some("the spray needs a direction".into());
                }
                if !(half_angle.is_finite() && *half_angle >= 0.0 && *half_angle < std::f64::consts::PI) {
                    return Some("the cone's half angle is in radians, from 0 to below π (15° = 0.262)".into());
                }
                if !(speed.is_finite() && *speed >= 0.0) || !(radius.is_finite() && *radius >= 0.0) {
                    return Some("the spray speed and nozzle radius must be zero or more".into());
                }
            }
            InjectorShape::Surface { boundary, speed } => {
                if !boundaries.iter().any(|b| b == boundary) {
                    return Some(format!("there is no boundary \"{boundary}\" to inject from"));
                }
                if speed.is_some_and(|s| !s.is_finite()) {
                    return Some("the injection speed must be a number".into());
                }
            }
            InjectorShape::Point { position, velocity } => {
                if position.iter().chain(velocity).any(|v| !v.is_finite()) {
                    return Some("the position and velocity must be numbers".into());
                }
            }
            InjectorShape::Fill { min, max, .. } => {
                if min.iter().chain(max).any(|v| !v.is_finite()) || (0..3).any(|k| max[k] <= min[k]) {
                    return Some("the box to fill needs its highest corner above its lowest in X, Y and Z".into());
                }
                let d = self.diameter.range().1;
                if (0..3).any(|k| max[k] - min[k] < d) {
                    return Some("the box to fill is thinner than a particle: make it at least a diameter wide in X, Y and Z".into());
                }
            }
        }
        if let Some(p) = self.material.as_ref().and_then(|m| m.problem()) {
            return Some(p);
        }
        None
    }
}

impl Named for Injector {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, n: String) {
        self.name = n;
    }
}

impl crate::setup::Provenanced for Injector {
    fn provenance(&self) -> &Provenance {
        &self.provenance
    }
    fn provenance_mut(&mut self) -> &mut Provenance {
        &mut self.provenance
    }
}

// ------------------------------------------------------------------ boundaries

/// What a boundary does with a particle that reaches it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ParticleBc {
    /// Bounce off (STAR-CCM+: rebound; Fluent: reflect). After the bounce the velocity normal to
    /// the wall is `normal` times what it was, reversed, and the velocity along the wall
    /// `tangential` times what it was (1 and 1: an elastic bounce).
    Rebound { normal: f64, tangential: f64 },
    /// Stay where they hit: deposition (STAR-CCM+: stick; Fluent: trap).
    Stick,
    /// Leave the domain (inlets and outlets).
    Escape,
    /// Join the wall's liquid film: the droplet's mass and momentum go into the film where it
    /// hits (STAR-CCM+: impingement into the fluid film; Fluent: wall-film). With the particle
    /// model's impingement regimes, droplets may also rebound or splash ([`crate::film`]). The
    /// default on walls the film is solved on.
    Film,
}

impl ParticleBc {
    /// An elastic bounce.
    pub const ELASTIC: ParticleBc = ParticleBc::Rebound { normal: 1.0, tangential: 1.0 };

    pub fn label(&self) -> &'static str {
        match self {
            ParticleBc::Rebound { .. } => "Rebound",
            ParticleBc::Stick => "Stick",
            ParticleBc::Escape => "Escape",
            ParticleBc::Film => "Film",
        }
    }

    /// What a boundary of this kind does when the case does not say: particles leave through
    /// inlets, outlets and open boundaries, and bounce elastically off walls and symmetry
    /// planes (the default of STAR-CCM+ and Fluent; set walls to stick for deposition).
    pub fn default_for(kind: &crate::setup::BoundaryKind) -> ParticleBc {
        use crate::setup::BoundaryKind as K;
        match kind {
            K::Wall { .. } | K::Symmetry => ParticleBc::ELASTIC,
            K::Inlet { .. } | K::Outlet { .. } | K::CalmSea { .. } | K::WaveInlet | K::FreeStream { .. } | K::MassFlowInlet { .. } | K::VolumeFlowInlet { .. } | K::TotalPressureInlet { .. } | K::Outflow { .. } => ParticleBc::Escape,
        }
    }

    /// Why a boundary of this kind does that by default, for the property panel.
    pub fn default_reason(kind: &crate::setup::BoundaryKind) -> &'static str {
        match ParticleBc::default_for(kind) {
            ParticleBc::Escape => "automatic: particles leave through inlets, outlets and open boundaries",
            _ => "automatic: particles bounce elastically off walls and symmetry planes (set Stick for deposition)",
        }
    }

    pub fn problem(&self) -> Option<String> {
        match *self {
            ParticleBc::Rebound { normal, tangential } if !(0.0..=1.0).contains(&normal) || !(0.0..=1.0).contains(&tangential) => {
                Some("the restitution coefficients go from 0 (the velocity is lost) to 1 (an elastic bounce)".into())
            }
            _ => None,
        }
    }
}

// ------------------------------------------------------------------ checks

/// Problems with the particle settings of `setup`: injectors without the particle model, a
/// model without injectors, settings out of range, particles in a free-surface physics.
pub fn issues(setup: &crate::setup::Setup) -> Vec<Issue> {
    let mut v = vec![];
    let with_model: Vec<&crate::setup::Continuum> = setup.physics.iter().filter(|c| c.particles.is_some()).collect();
    for c in &with_model {
        let node = NodePath::new(&["physics", &c.name, "particles"]);
        let m = c.particles.as_ref().expect("filtered");
        if let Some(p) = m.problem() {
            let mut i = Issue::error(node.clone(), p).rule("particles.settings");
            if let Some((label, command, params)) = crate::erosion::hardness_fix(&c.name, m) {
                i = i.fix(label, command, params);
            }
            v.push(i);
        }
        if c.free_surface() {
            v.push(Issue::error(node.clone(), "particles are not tracked in a free-surface (two-phase) flow yet").rule("particles.free_surface").fix(
                "Switch particles off",
                "particles.set",
                json!({"physics": c.name, "particles": null}),
            ));
        }
        if setup.injectors.is_empty() {
            v.push(Issue::warning(node.clone(), "particles are on, but there is no injector: add one to release particles").rule("particles.no_injector").fix(
                "Add an injector",
                "injector.add",
                json!({"injector": Injector::point("Injector", [0.0; 3], 1e-4, 1000.0)}),
            ));
        }
        if c.gravity.is_none() {
            v.push(
                Issue::info(node.clone(), "the physics has no gravity, so the particles neither settle nor rise; switch gravity on for sedimentation or bubbles")
                    .rule("particles.no_gravity"),
            );
        }
    }
    if !setup.injectors.is_empty() && with_model.is_empty() {
        let fix = setup.physics.iter().next().map(|c| c.name.clone());
        let first = setup.injectors.iter().next().map(|i| i.name.clone()).unwrap_or_default();
        let mut i = Issue::warning(NodePath::new(&["injectors", &first]), "there are injectors, but no physics has the particle model on: no particles are released")
            .rule("particles.model_off");
        if let Some(name) = fix {
            i = i.fix("Switch particles on", "particles.set", json!({"physics": name, "particles": ParticleModel::default()}));
        }
        v.push(i);
    }
    let boundaries: Vec<String> = setup.regions.iter().flat_map(|r| r.boundaries.iter().flat_map(|b| std::iter::once(b.name.clone()).chain(b.surfaces.iter().cloned()))).collect();
    for inj in setup.injectors.iter() {
        if let Some(p) = inj.problem(&boundaries) {
            v.push(Issue::error(NodePath::new(&["injectors", &inj.name]), p).rule("injector.invalid"));
        }
    }
    for r in setup.regions.iter() {
        for b in r.boundaries.iter() {
            if let Some(p) = b.particles.and_then(|p| p.problem()) {
                v.push(Issue::error(NodePath::new(&["regions", &r.name, &b.name]), p).rule("boundary.particles"));
            }
        }
    }
    v.extend(crate::erosion::issues(setup));
    v.extend(crate::droplets::issues(setup));
    v.extend(crate::dem::issues(setup));
    v
}

// ------------------------------------------------------------------ results

/// One parcel's path, as kept for scenes and reports.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Track {
    /// Index of the injector in the setup's list (see [`ParticleResults::injectors`]).
    pub injector: u32,
    /// Particle diameter, m.
    pub diameter: f64,
    /// How the track ended: "escaped", "stuck", "in flow", "time limit" or "lost", with the
    /// boundary for the first two.
    pub fate: String,
    /// Points along the path.
    pub points: Vec<[f32; 3]>,
    /// Residence time at each point, s.
    pub time: Vec<f32>,
    /// Particle speed at each point, m/s.
    pub speed: Vec<f32>,
    /// Droplet diameter at each point, m (empty: it stays `diameter`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub diameters: Vec<f32>,
    /// Droplet temperature at each point, K (empty: not evaporating).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub temperature: Vec<f32>,
    /// Droplet Weber number ρ_g |u − v|² d / σ at each point (empty: no breakup model).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub weber: Vec<f32>,
}

/// One parcel in flight at the moment of a snapshot (transient runs).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ParcelState {
    pub injector: u32,
    pub position: [f32; 3],
    pub velocity: [f32; 3],
    pub diameter: f32,
    /// Residence time, s.
    pub age: f32,
    /// Real particles it stands for.
    pub count: f32,
    /// Droplet temperature, K (0: not a heated droplet).
    #[serde(default, skip_serializing_if = "is_zero_f32")]
    pub temperature: f32,
    /// Droplet Weber number (0: no breakup model).
    #[serde(default, skip_serializing_if = "is_zero_f32")]
    pub weber: f32,
}

fn is_zero_f32(x: &f32) -> bool {
    *x == 0.0
}

/// Where the parcels of one category ended up: how many, what share of the injected mass, and
/// how long they had been in the flow.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct FateCount {
    pub parcels: u64,
    /// Mass, kg (transient), or mass flow, kg/s (steady).
    pub mass: f64,
    pub mean_time: f64,
    pub min_time: f64,
    pub max_time: f64,
}

impl FateCount {
    pub fn is_empty(&self) -> bool {
        self.parcels == 0 && self.mass == 0.0
    }

    pub fn add(&mut self, mass: f64, time: f64) {
        if self.parcels == 0 {
            self.min_time = time;
            self.max_time = time;
        } else {
            self.min_time = self.min_time.min(time);
            self.max_time = self.max_time.max(time);
        }
        self.mean_time = (self.mean_time * self.parcels as f64 + time) / (self.parcels + 1) as f64;
        self.parcels += 1;
        self.mass += mass;
    }

    /// Merge, keeping mass that came without parcels (evaporation).
    pub fn merge_mass(&mut self, o: &FateCount) {
        let mass = self.mass + o.mass;
        self.merge(o);
        self.mass = mass;
    }

    pub fn merge(&mut self, o: &FateCount) {
        if o.parcels == 0 {
            return;
        }
        if self.parcels == 0 {
            *self = o.clone();
            return;
        }
        let n = (self.parcels + o.parcels) as f64;
        self.mean_time = (self.mean_time * self.parcels as f64 + o.mean_time * o.parcels as f64) / n;
        self.min_time = self.min_time.min(o.min_time);
        self.max_time = self.max_time.max(o.max_time);
        self.parcels += o.parcels;
        self.mass += o.mass;
    }
}

/// The particles' fates at one boundary.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BoundaryFate {
    pub boundary: String,
    /// Left the domain here.
    pub escaped: FateCount,
    /// Stuck (deposited) here.
    pub stuck: FateCount,
    /// Bounces off this boundary (parcel hits, all parcels together).
    pub rebounds: u64,
    /// Joined the liquid film on this wall.
    #[serde(default, skip_serializing_if = "FateCount::is_empty")]
    pub film: FateCount,
}

/// Where the particles went, over the whole run (STAR-CCM+: parcel fate reports; Fluent: the
/// DPM summary "escaped / trapped / incomplete").
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Fates {
    /// Parcels released.
    pub injected: FateCount,
    pub boundaries: Vec<BoundaryFate>,
    /// Still in the flow at the end (transient), or at the time or step limit (steady).
    pub in_flow: FateCount,
    /// Parcels the tracking could not place in the mesh (should stay zero).
    pub lost: u64,
    /// Droplets that evaporated completely (`mass`: all the mass evaporated, parcels: those
    /// that vanished).
    #[serde(default, skip_serializing_if = "FateCount::is_empty")]
    pub evaporated: FateCount,
    /// Droplet hits on film walls by impingement regime (None: no droplet reached a film wall
    /// with the impingement regimes on).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub impacts: Option<crate::film::ImpactCounts>,
}

impl Fates {
    /// The entry of boundary `name`, made when missing.
    pub fn boundary(&mut self, name: &str) -> &mut BoundaryFate {
        if let Some(i) = self.boundaries.iter().position(|b| b.boundary == name) {
            return &mut self.boundaries[i];
        }
        self.boundaries.push(BoundaryFate { boundary: name.into(), ..Default::default() });
        self.boundaries.last_mut().expect("pushed")
    }

    pub fn merge(&mut self, o: &Fates) {
        self.injected.merge(&o.injected);
        for b in &o.boundaries {
            let me = self.boundary(&b.boundary);
            me.escaped.merge(&b.escaped);
            me.stuck.merge(&b.stuck);
            me.rebounds += b.rebounds;
            me.film.merge_mass(&b.film);
        }
        self.in_flow.merge(&o.in_flow);
        self.lost += o.lost;
        self.evaporated.merge_mass(&o.evaporated);
        if let Some(i) = &o.impacts {
            self.impacts.get_or_insert_with(Default::default).merge(i);
        }
    }

    /// The share of the injected mass that escaped and stuck, summed over boundaries.
    pub fn shares(&self) -> (f64, f64) {
        let m = self.injected.mass.max(1e-300);
        let esc: f64 = self.boundaries.iter().map(|b| b.escaped.mass).sum();
        let st: f64 = self.boundaries.iter().map(|b| b.stuck.mass).sum();
        (esc / m, st / m)
    }

    /// One line for a run note: "200 parcels: 61 % escaped (Outlet 61 %), 39 % stuck (Bend 39 %)".
    pub fn summary(&self) -> String {
        let m = self.injected.mass;
        let by_parcels = m <= 0.0;
        let total = if by_parcels { self.injected.parcels as f64 } else { m };
        let pct = |c: &FateCount| 100.0 * if by_parcels { c.parcels as f64 } else { c.mass } / total.max(1e-300);
        let list = |pick: fn(&BoundaryFate) -> &FateCount| -> (f64, Vec<String>) {
            let mut sum = 0.0;
            let mut parts = vec![];
            for b in &self.boundaries {
                let c = pick(b);
                if c.parcels > 0 {
                    sum += pct(c);
                    parts.push(format!("{} {:.0} %", b.boundary, pct(c)));
                }
            }
            (sum, parts)
        };
        let (esc, ep) = list(|b| &b.escaped);
        let (st, sp) = list(|b| &b.stuck);
        let mut s = format!("{} parcels: {esc:.0} % escaped", self.injected.parcels);
        if !ep.is_empty() {
            s.push_str(&format!(" ({})", ep.join(", ")));
        }
        s.push_str(&format!(", {st:.0} % stuck"));
        if !sp.is_empty() {
            s.push_str(&format!(" ({})", sp.join(", ")));
        }
        if self.in_flow.parcels > 0 {
            s.push_str(&format!(", {:.0} % still in the flow", pct(&self.in_flow)));
        }
        if self.evaporated.mass > 0.0 && !by_parcels {
            s.push_str(&format!(", {:.0} % evaporated", 100.0 * self.evaporated.mass / total.max(1e-300)));
        }
        let (film, fp) = list(|b| &b.film);
        if !fp.is_empty() {
            s.push_str(&format!(", {film:.0} % into liquid films ({})", fp.join(", ")));
        }
        if self.lost > 0 {
            s.push_str(&format!(", {} lost by the tracking", self.lost));
        }
        s
    }
}

/// What an injector released, for reports: its particles' relaxation time and Stokes number.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct InjectorSummary {
    pub name: String,
    /// Mass-weighted mean diameter, m.
    pub mean_diameter: f64,
    pub density: f64,
    /// Particle relaxation time of the mean diameter in Stokes flow, ρ_p d² / (18 μ), s.
    pub relaxation_time: f64,
    /// Stokes number of the mean diameter: relaxation time × reference speed / reference length.
    pub stokes_number: f64,
    /// Settling (terminal) speed of the mean diameter in still fluid, m/s (0 without gravity).
    pub terminal_speed: f64,
}

/// The particle results of a run at one moment: tracks (the paths of up to
/// [`ParticleModel::tracks_limit`] parcels), the parcels in flight (transient runs) and the
/// fates so far.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ParticleResults {
    /// Physical time, s (steady runs: the iteration they were tracked at).
    pub time: f64,
    /// Injector names, in the setup's order.
    pub injectors: Vec<String>,
    pub tracks: Vec<Track>,
    pub parcels: Vec<ParcelState>,
    pub fates: Fates,
    #[serde(default)]
    pub summaries: Vec<InjectorSummary>,
    /// Steady or transient tracking, coupling, forces: one line for reports.
    #[serde(default)]
    pub method: String,
    /// Mean volume fraction of the particles over the domain (steady: from the mass flows and
    /// the residence times; transient: of the parcels in flight).
    #[serde(default)]
    pub volume_fraction: f64,
    /// Wall erosion, when the model has it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub erosion: Option<crate::erosion::ErosionResults>,
    /// Droplet breakup and evaporation, when the model has them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub droplets: Option<crate::droplets::DropletResults>,
    /// Contacts, energy and wall forces of the DEM, when the model has it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dem: Option<crate::dem::DemResults>,
}

/// The names of the quantities a particle-track displayer can be coloured by, with their units.
pub const TRACK_QUANTITIES: [(&str, &str); 5] =
    [("Particle velocity", "m/s"), ("Particle diameter", "m"), ("Residence time", "s"), ("Droplet temperature", "K"), ("Weber number", "")];

/// Γ(x) for x > 0 (Lanczos approximation, g = 7, n = 9; about 15 digits).
pub fn gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // reflection
        return std::f64::consts::PI / ((std::f64::consts::PI * x).sin() * gamma(1.0 - x));
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + G + 0.5;
    for (i, c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    (2.0 * std::f64::consts::PI).sqrt() * t.powf(x + 0.5) * (-t).exp() * a
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gamma_function() {
        assert!((gamma(1.0) - 1.0).abs() < 1e-13);
        assert!((gamma(5.0) - 24.0).abs() < 1e-10);
        assert!((gamma(0.5) - std::f64::consts::PI.sqrt()).abs() < 1e-13);
        // Γ(1 + 1/3.5) = 0.89975 (tables)
        assert!((gamma(1.0 + 1.0 / 3.5) - 0.899_747).abs() < 1e-5);
    }

    #[test]
    fn old_files_read_and_defaults() {
        let m: ParticleModel = serde_json::from_str("{}").unwrap();
        assert_eq!(m, ParticleModel::default());
        assert!(m.dispersion);
        assert_eq!(m.step_fraction(), 0.3);
        let i: Injector = serde_json::from_value(json!({
            "name": "Sand", "shape": {"type": "point", "position": [0, 0, 1]}, "density": 2650,
            "diameter": {"type": "fixed", "diameter": 1e-4}
        }))
        .unwrap();
        assert_eq!(i.parcels, Injector::PARCELS);
        assert!(i.problem(&[]).is_none());
        assert!(i.on_at(0.0));
        let bad = Injector { density: 0.0, ..i.clone() };
        assert!(bad.problem(&[]).unwrap().contains("density"));
        let surf = Injector { shape: InjectorShape::Surface { boundary: "Inlet".into(), speed: None }, ..i };
        assert!(surf.problem(&[]).unwrap().contains("Inlet"));
        assert!(surf.problem(&["Inlet".into()]).is_none());
    }

    #[test]
    fn rosin_rammler_mean_and_range() {
        let d = SizeDistribution::RosinRammler { size: 1e-4, spread: 3.5, min: 0.0, max: 0.0 };
        assert!((d.mean() - 1e-4 * 0.899_747).abs() < 1e-9);
        let (lo, hi) = d.range();
        assert!(lo < 1e-4 && hi > 1e-4);
        assert!(SizeDistribution::RosinRammler { size: 1e-4, spread: 0.0, min: 0.0, max: 0.0 }.problem().is_some());
    }

    #[test]
    fn boundary_defaults_and_fates() {
        use crate::setup::BoundaryKind;
        assert_eq!(ParticleBc::default_for(&BoundaryKind::Outlet { pressure: 0.0 }), ParticleBc::Escape);
        assert_eq!(ParticleBc::default_for(&BoundaryKind::Wall { slip: false }), ParticleBc::ELASTIC);
        assert!(ParticleBc::Rebound { normal: 1.5, tangential: 1.0 }.problem().is_some());
        let mut f = Fates::default();
        for k in 0..4 {
            f.injected.add(1.0, 0.0);
            if k < 3 {
                f.boundary("Outlet").escaped.add(1.0, k as f64);
            } else {
                f.boundary("Floor").stuck.add(1.0, 5.0);
            }
        }
        assert_eq!(f.shares(), (0.75, 0.25));
        assert!((f.boundaries[0].escaped.mean_time - 1.0).abs() < 1e-12);
        let s = f.summary();
        assert!(s.contains("75 % escaped (Outlet 75 %)") && s.contains("25 % stuck (Floor 25 %)"), "{s}");
        let mut g = Fates::default();
        g.merge(&f);
        g.merge(&f);
        assert_eq!(g.injected.parcels, 8);
        assert_eq!(g.boundary("Floor").stuck.parcels, 2);
    }
}
