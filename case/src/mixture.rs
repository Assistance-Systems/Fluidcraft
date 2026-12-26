// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mixture (drift-flux) model of a physics: one dispersed phase — gas bubbles in a liquid,
//! sand or sediment in water, droplets or dust in air — carried by the physics' fluid with a
//! slip velocity of its own ("Multiphase Mixture" with the algebraic slip model in STAR-CCM+,
//! the "Mixture" multiphase model with slip velocities in Fluent).
//!
//! The model solves one momentum equation for the mixture and one volume-fraction equation for
//! the dispersed phase, whose velocity differs from the mixture's by the slip that drag,
//! buoyancy and the mixture's acceleration balance: the algebraic slip model of Manninen,
//! Taivassalo & Kallio (1996), *On the mixture model for multiphase flow*, VTT Publications 288,
//! and the drift-flux model of Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of Two-Phase
//! Flow*, 2nd ed., Springer. It is the model for many small particles or bubbles that follow the
//! flow closely (Stokes number well below one); larger or heavier ones that do not are
//! Lagrangian particles ([`crate::particles`]).
//!
//! * [`Mixture`] – the dispersed phase of a physics: what it is ([`Dispersed`]), its particle or
//!   bubble diameter, the drag law of its slip ([`SlipLaw`]), hindered settling with the
//!   Richardson–Zaki exponent, the packing limit, the mixture viscosity ([`MixtureViscosity`]),
//!   turbulent dispersion, where it starts ([`FractionStart`]) and its injections
//!   ([`Injection`]: aerators, spargers, feeds).
//! * [`DispersedBc`] – what a boundary does with the dispersed phase: the volume fraction that
//!   comes in (an inlet, or backflow at an outlet), or degassing (bubbles leave, the liquid does
//!   not: a free surface treated as a slip wall).
//! * [`Slip`] – the slip law resolved for a run, with the formulas the solver and the advisor
//!   share: the terminal velocity of one particle or bubble, the drag coefficients, the
//!   Richardson–Zaki exponent, the Eötvös number, the mixture viscosity and the particle
//!   relaxation time behind the Stokes number.
//!
//! The continuous fluid is the material of the physics' phases (one fluid, `Phases::Single`).
//! Both phases keep their own density; the mixture's density is α ρ_d + (1 − α) ρ_c.
//!
//! Written from the papers and books cited at each formula, not from any CFD code.

use crate::issue::{Issue, NodePath};
use crate::multiphase::StartRegion;
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Continuum, Phases, Setup, ZoneShape};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The packing limit of solid spheres the model keeps the dispersed fraction below: Ishii &
/// Zuber (1979) take α_dm ≈ 0.62 for solid particles in their mixture viscosity; random close
/// packing of equal spheres is about 0.64 (Scott & Kilgour 1969, J. Phys. D 2, 863).
pub const PACKING_LIMIT: f64 = 0.62;
/// Surface tension of water against air at 20 °C, N/m: 72.7 mN/m (IAPWS 1994, *Release on
/// Surface Tension of Ordinary Water Substance*, from Vargaftik, Volkov & Voljak 1983, J. Phys.
/// Chem. Ref. Data 12, 817).
pub const WATER_AIR_TENSION: f64 = 0.0727;
/// Turbulent Schmidt number of the dispersed phase: its turbulent diffusivity is ν_t / Sc_t.
/// For fine sediment the eddy diffusivity of the particles is about that of the fluid (van
/// Rijn 1984, J. Hydraul. Eng. 110(11), 1613–1641: β = 1/Sc_t ≈ 1, rising for coarser grains).
pub const SCHMIDT_T: f64 = 1.0;
/// The mixture viscosity is held below this many times the continuous fluid's, as the laws
/// diverge at the packing limit.
pub const MAX_VISCOSITY_RATIO: f64 = 1000.0;
/// Density of quartz sand and of most natural sediment, kg/m³ (Soulsby 1997, *Dynamics of
/// Marine Sands*, Thomas Telford: ρ_s = 2650 kg/m³).
pub const SAND_DENSITY: f64 = 2650.0;
/// Added-mass coefficient of a sphere, for the relaxation time of bubbles (Crowe et al. 2012,
/// *Multiphase Flows with Droplets and Particles*, 2nd ed., CRC Press: C_A = ½).
pub const ADDED_MASS: f64 = 0.5;
/// The slip falls linearly to zero over this last span of volume fraction below the packing
/// limit (a numerical ramp, so that the drift flux is continuous at the limit; at most half
/// the limit).
pub const PACKING_RAMP: f64 = 0.02;

fn yes() -> bool {
    true
}

fn is_true(b: &bool) -> bool {
    *b
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

// ------------------------------------------------------------------ what the dispersed phase is

/// What the dispersed phase is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Dispersed {
    /// Bubbles of a gas of the gas library ("air", "n2", "o2", "co2", "ch4", …), at 1 atm and
    /// the physics' temperature (15 °C without heat).
    Bubbles { gas: String },
    /// Droplets of a material of the case or the library (water droplets in air, oil in water).
    Material { material: String },
    /// Solid particles of a given density, kg/m³ (sand and sediment 2650, quartz).
    Particles { name: String, density: f64 },
}

impl Dispersed {
    /// Quartz sand.
    pub fn sand() -> Dispersed {
        Dispersed::Particles { name: "Sand".into(), density: SAND_DENSITY }
    }

    /// Bubbles of air.
    pub fn air_bubbles() -> Dispersed {
        Dispersed::Bubbles { gas: "air".into() }
    }

    /// The phase in plain words ("Air bubbles", "Sand", "Water droplets").
    pub fn label(&self) -> String {
        match self {
            Dispersed::Bubbles { gas } => {
                let name = crate::species::library_gas(gas).map_or(gas.clone(), |g| g.name.to_string());
                format!("{name} bubbles")
            }
            Dispersed::Material { material } => format!("{material} droplets"),
            Dispersed::Particles { name, .. } => name.clone(),
        }
    }

    /// Bubbles and drops deform (the distorted and cap regimes of Ishii–Zuber drag apply and
    /// their viscosity enters the mixture's); solid particles do not.
    pub fn is_fluid(&self) -> bool {
        !matches!(self, Dispersed::Particles { .. })
    }

    /// Gas bubbles.
    pub fn is_gas(&self) -> bool {
        matches!(self, Dispersed::Bubbles { .. })
    }
}

/// Density, viscosity and kind of the dispersed phase as the run takes them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PhaseProperties {
    /// kg/m³
    pub density: f64,
    /// Pa·s (infinite for solid particles).
    pub viscosity: f64,
    /// Bubbles or drops (they deform), not solid particles.
    pub fluid: bool,
}

// ------------------------------------------------------------------ settings

/// The drag law that sets the slip velocity.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SlipLaw {
    /// Schiller & Naumann (1933): C_D = 24/Re (1 + 0.15 Re^0.687) up to Re = 1000, 0.44 above.
    /// Solid spheres, small droplets, and bubbles below about 1 mm.
    #[default]
    SchillerNaumann,
    /// Ishii & Zuber (1979): the viscous regime C_D = 24/Re (1 + 0.1 Re^0.75), then for bubbles
    /// and drops the distorted regime C_D = (2/3) √Eo and the cap regime C_D = 8/3 (solid
    /// particles: Newton's 0.45). For bubbles larger than about 1 mm, which wobble and flatten.
    IshiiZuber,
    /// A terminal (settling or rise) velocity you give, m/s, for one particle in still fluid
    /// under the physics' gravity (a measured settling velocity). Other accelerations scale it
    /// as in the Stokes regime.
    TerminalVelocity { velocity: f64 },
}

impl SlipLaw {
    pub fn id(self) -> &'static str {
        match self {
            SlipLaw::SchillerNaumann => "schiller_naumann",
            SlipLaw::IshiiZuber => "ishii_zuber",
            SlipLaw::TerminalVelocity { .. } => "terminal_velocity",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            SlipLaw::SchillerNaumann => "Schiller–Naumann (spheres)",
            SlipLaw::IshiiZuber => "Ishii–Zuber (distorted bubbles and drops)",
            SlipLaw::TerminalVelocity { .. } => "Terminal velocity you give",
        }
    }
}

/// How the mixture's viscosity follows the dispersed fraction.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MixtureViscosity {
    /// Ishii & Zuber (1979): μ_m = μ_c (1 − α/α_max)^(−2.5 α_max μ*), μ* = (μ_d + 0.4 μ_c)/(μ_d
    /// + μ_c): Krieger–Dougherty for solid particles (μ* = 1), weaker for bubbles (μ* = 0.4).
    #[default]
    IshiiZuber,
    /// Krieger & Dougherty (1959): μ_m = μ_c (1 − α/α_max)^(−[η] α_max), [η] = 2.5 (Einstein's
    /// value for rigid spheres): suspensions of solid particles.
    KriegerDougherty,
    /// The continuous fluid's viscosity everywhere (dilute flow).
    Continuous,
}

impl MixtureViscosity {
    pub const ALL: [MixtureViscosity; 3] = [MixtureViscosity::IshiiZuber, MixtureViscosity::KriegerDougherty, MixtureViscosity::Continuous];

    pub fn label(self) -> &'static str {
        match self {
            MixtureViscosity::IshiiZuber => "Ishii–Zuber",
            MixtureViscosity::KriegerDougherty => "Krieger–Dougherty (suspensions)",
            MixtureViscosity::Continuous => "Continuous fluid's",
        }
    }

    /// μ_m/μ_c at dispersed fraction `alpha` with packing limit `packing`, for viscosities
    /// `mu_c` (continuous) and `mu_d` (dispersed; infinite for solid particles), held below
    /// [`MAX_VISCOSITY_RATIO`].
    pub fn ratio(self, alpha: f64, packing: f64, mu_c: f64, mu_d: f64) -> f64 {
        let exponent = match self {
            MixtureViscosity::Continuous => return 1.0,
            MixtureViscosity::KriegerDougherty => 2.5 * packing,
            MixtureViscosity::IshiiZuber => {
                let star = if mu_d.is_finite() { (mu_d + 0.4 * mu_c) / (mu_d + mu_c) } else { 1.0 };
                2.5 * packing * star
            }
        };
        let free = 1.0 - alpha.max(0.0) / packing;
        if free <= 0.0 {
            return MAX_VISCOSITY_RATIO;
        }
        free.powf(-exponent).min(MAX_VISCOSITY_RATIO)
    }
}

/// Where the dispersed phase starts at another fraction than the physics' starting one (a
/// suspension in a settling column, a sediment bed).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FractionStart {
    pub region: StartRegion,
    /// Volume fraction of the dispersed phase there, 0 to the packing limit.
    pub fraction: f64,
}

/// Where an injection puts the dispersed phase in.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InjectionPlace {
    /// Spread over the cells inside a zone, by volume: a diffuser grid or a sparger ring as a
    /// thin box or cylinder.
    Zone { shape: ZoneShape },
    /// Through the surfaces of a boundary of the region (usually a wall: a porous floor, a
    /// diffuser plate), into the cells next to them, by area. The continuous fluid does not
    /// come in through it.
    Boundary { boundary: String },
}

/// How much an injection puts in.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InjectionRate {
    /// kg/s of the dispersed phase.
    MassFlow(f64),
    /// m³/s of the dispersed phase at its density in the model (gas bubbles: at 1 atm and the
    /// physics' temperature).
    VolumeFlow(f64),
}

impl InjectionRate {
    /// The volume flow, m³/s, for a dispersed phase of density `rho_d`.
    pub fn volume_flow(self, rho_d: f64) -> f64 {
        match self {
            InjectionRate::MassFlow(m) => m / rho_d,
            InjectionRate::VolumeFlow(q) => q,
        }
    }

    fn value(self) -> f64 {
        match self {
            InjectionRate::MassFlow(x) | InjectionRate::VolumeFlow(x) => x,
        }
    }
}

/// A source of the dispersed phase inside the domain or through a wall: an aerator, a sparger,
/// a bubble curtain's perforated hose, a sediment feed ("Mass source" of the dispersed phase).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Injection {
    pub name: String,
    pub place: InjectionPlace,
    pub rate: InjectionRate,
    /// When it starts, s.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub start: f64,
    /// How long it lasts, s (None: to the end of the run).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub duration: Option<f64>,
}

impl Injection {
    /// The share of a time step from `t0` to `t1` s in which it injects (1 in a steady run).
    pub fn share(&self, t0: f64, t1: f64, steady: bool) -> f64 {
        if steady {
            return 1.0;
        }
        let end = self.duration.map_or(f64::INFINITY, |d| self.start + d);
        let s = (t1.min(end) - t0.max(self.start)) / (t1 - t0);
        if s.is_finite() {
            s.clamp(0.0, 1.0)
        } else {
            0.0
        }
    }

    /// What is wrong with it on its own, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.name.trim().is_empty() {
            return Some("give the injection a name".into());
        }
        let r = self.rate.value();
        if !(r.is_finite() && r > 0.0) {
            return Some(format!("injection {}: the mass or volume flow must be above zero", self.name));
        }
        if !(self.start.is_finite() && self.start >= 0.0) || self.duration.is_some_and(|d| !(d.is_finite() && d > 0.0)) {
            return Some(format!("injection {}: the start must be zero or later and the duration above zero (s)", self.name));
        }
        match &self.place {
            InjectionPlace::Zone { shape } => shape.problem().map(|p| format!("injection {}: {p}", self.name)),
            InjectionPlace::Boundary { boundary } if boundary.trim().is_empty() => Some(format!("injection {}: name the boundary it comes through", self.name)),
            InjectionPlace::Boundary { .. } => None,
        }
    }
}

impl crate::objects::Named for Injection {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, n: String) {
        self.name = n;
    }
}

/// What a boundary does with the dispersed phase.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DispersedBc {
    /// The volume fraction coming in: through an inlet, or flowing back in through an outlet
    /// (unset: the physics' starting fraction).
    Fraction { value: f64 },
    /// Bubbles leave, the liquid does not ("Degassing boundary"): the water surface of a tank
    /// or a basin as a slip wall for the liquid, through which the dispersed phase leaves with
    /// its slip velocity. Put it on a slip wall or a symmetry plane.
    Degassing,
}

/// The mixture model of a physics. See the module documentation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Mixture {
    /// What the dispersed phase is.
    pub dispersed: Dispersed,
    /// Diameter of the particles, drops or bubbles, m.
    pub diameter: f64,
    /// The drag law of the slip (Schiller–Naumann by default).
    #[serde(default)]
    pub drag: SlipLaw,
    /// Surface tension between the phases, N/m, for the Eötvös number of bubbles and drops
    /// (Ishii–Zuber); water against air at 20 °C by default.
    #[serde(default = "Mixture::default_tension")]
    pub surface_tension: f64,
    /// Hindered settling: a crowd of particles settles (or rises) slower than one alone, by
    /// (1 − α)^(n−1) on the slip (Richardson & Zaki 1954). Off: one particle's slip at every
    /// fraction.
    #[serde(default = "yes", skip_serializing_if = "is_true")]
    pub hindered_settling: bool,
    /// The Richardson–Zaki exponent n: automatic from the particle Reynolds number at the
    /// terminal velocity (4.65 in the Stokes regime down to 2.39 above Re 500).
    #[serde(default = "Mixture::auto_exponent_default")]
    pub exponent: Resolved<f64>,
    /// The packing limit α_max: the dispersed fraction stays below it (0.62).
    #[serde(default = "Mixture::default_packing")]
    pub packing_limit: f64,
    /// How the mixture's viscosity follows the fraction (Ishii–Zuber).
    #[serde(default)]
    pub viscosity: MixtureViscosity,
    /// Turbulent Schmidt number Sc_t of the dispersed phase: turbulence spreads it with ν_t/Sc_t
    /// (1).
    #[serde(default = "Mixture::default_schmidt")]
    pub turbulent_schmidt: f64,
    /// The slip feels the mixture's own acceleration as well as gravity (Manninen et al. 1996):
    /// swirl throws heavy particles out and draws bubbles in. Off: gravity alone.
    #[serde(default = "yes", skip_serializing_if = "is_true")]
    pub acceleration: bool,
    /// The dispersed fraction everywhere at the start, and what inlets bring and backflow at
    /// outlets brings back unless a boundary says otherwise.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub initial: f64,
    /// Regions where it starts at another fraction, in order (a later one over an earlier one).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub start: Vec<FractionStart>,
    /// Sources of the dispersed phase (aerators, spargers, feeds).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub injections: Vec<Injection>,
}

impl Mixture {
    fn default_tension() -> f64 {
        WATER_AIR_TENSION
    }

    fn default_packing() -> f64 {
        PACKING_LIMIT
    }

    fn default_schmidt() -> f64 {
        SCHMIDT_T
    }

    fn auto_exponent_default() -> Resolved<f64> {
        Mixture::auto_exponent(None)
    }

    /// A mixture of `dispersed` with particles or bubbles of `diameter` m and the default
    /// settings.
    pub fn new(dispersed: Dispersed, diameter: f64) -> Mixture {
        let drag = if dispersed.is_gas() && diameter > 1e-3 { SlipLaw::IshiiZuber } else { SlipLaw::SchillerNaumann };
        Mixture {
            dispersed,
            diameter,
            drag,
            surface_tension: WATER_AIR_TENSION,
            hindered_settling: true,
            exponent: Mixture::auto_exponent(None),
            packing_limit: PACKING_LIMIT,
            viscosity: MixtureViscosity::IshiiZuber,
            turbulent_schmidt: SCHMIDT_T,
            acceleration: true,
            initial: 0.0,
            start: vec![],
            injections: vec![],
        }
    }

    /// Air bubbles of 3 mm (Ishii–Zuber drag): aeration, bubble plumes and curtains.
    pub fn air_bubbles() -> Mixture {
        Mixture::new(Dispersed::air_bubbles(), 3e-3)
    }

    /// Fine sand of 0.2 mm: sediment, settling tanks, slurries.
    pub fn sand() -> Mixture {
        Mixture::new(Dispersed::sand(), 2e-4)
    }

    /// The usual dispersed phase in fluid `continuous`: air bubbles in a liquid, water droplets
    /// in a gas.
    pub fn default_for(continuous: Option<&crate::setup::Material>) -> Mixture {
        match continuous {
            Some(m) if m.density < 100.0 => Mixture::new(Dispersed::Material { material: "Water".into() }, 5e-5),
            _ => Mixture::air_bubbles(),
        }
    }

    /// The automatic Richardson–Zaki exponent for terminal Reynolds number `re` (None: not
    /// known yet, the Stokes regime's 4.65).
    pub fn auto_exponent(re: Option<f64>) -> Resolved<f64> {
        match re {
            Some(re) => Resolved::auto(
                richardson_zaki(re),
                "mixture.richardson_zaki",
                "Richardson & Zaki (1954): n = 4.65 for Re_t < 0.2, 4.35 Re_t^−0.03 below 1, 4.45 Re_t^−0.1 below 500, 2.39 above",
                vec![Input::new("terminal Reynolds number Re_t", format!("{re:.3}"))],
            ),
            None => Resolved::auto(
                4.65,
                "mixture.richardson_zaki",
                "Richardson & Zaki (1954): 4.65 in the Stokes regime, until the particles' terminal Reynolds number is known",
                vec![],
            ),
        }
    }

    /// What is wrong with the settings on their own (not against the case), if anything.
    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        match &self.dispersed {
            Dispersed::Bubbles { gas } if crate::species::library_gas(gas).is_none() => {
                return Some(format!("\"{gas}\" is not in the gas library: use air, n2, o2, co2, h2, he, ch4, nh3, h2o or c3h8"));
            }
            Dispersed::Material { material } if material.trim().is_empty() => return Some("name the material of the droplets".into()),
            Dispersed::Particles { name, density } => {
                if name.trim().is_empty() {
                    return Some("give the particles a name".into());
                }
                if !pos(*density) {
                    return Some(format!("the density of {name} must be above zero (kg/m³; quartz sand 2650)"));
                }
            }
            _ => {}
        }
        if !pos(self.diameter) {
            return Some("the particle or bubble diameter must be above zero (m)".into());
        }
        if self.diameter > 0.1 {
            return Some(format!("the diameter is {} m; it is in metres (3 mm is 0.003)", self.diameter));
        }
        if let SlipLaw::TerminalVelocity { velocity } = self.drag {
            if !pos(velocity) {
                return Some("the terminal velocity must be above zero (m/s); its direction follows gravity and the densities".into());
            }
        }
        if !pos(self.surface_tension) {
            return Some("the surface tension must be above zero (N/m; water against air 0.0727)".into());
        }
        if !(self.packing_limit > 0.0 && self.packing_limit <= 1.0) {
            return Some("the packing limit is a volume fraction above 0 and at most 1 (spheres: 0.62)".into());
        }
        if !(self.exponent.value.is_finite() && self.exponent.value >= 1.0) {
            return Some("the Richardson–Zaki exponent must be 1 or more (2.39 to 4.65 by Richardson & Zaki)".into());
        }
        if !pos(self.turbulent_schmidt) {
            return Some("the turbulent Schmidt number must be above zero (1 by default)".into());
        }
        let fraction_ok = |a: f64| a.is_finite() && (0.0..=self.packing_limit).contains(&a);
        if !fraction_ok(self.initial) {
            return Some(format!("the starting volume fraction must be between 0 and the packing limit {}", self.packing_limit));
        }
        for s in &self.start {
            if !fraction_ok(s.fraction) {
                return Some(format!("a start region's volume fraction must be between 0 and the packing limit {}", self.packing_limit));
            }
            match s.region {
                StartRegion::Layer { from, to } if !(from.is_finite() && to.is_finite() && from < to) => {
                    return Some("a start layer must go from a lower height to a higher one (m)".into())
                }
                StartRegion::Box { min, max } if !(0..3).all(|i| min[i].is_finite() && max[i].is_finite() && min[i] < max[i]) => {
                    return Some("a start box needs a lower corner below its upper corner in x, y and z (m)".into())
                }
                _ => {}
            }
        }
        for (i, inj) in self.injections.iter().enumerate() {
            if let Some(p) = inj.problem() {
                return Some(p);
            }
            if self.injections[..i].iter().any(|o| o.name == inj.name) {
                return Some(format!("two injections are called {}", inj.name));
            }
        }
        None
    }

    /// The dispersed phase's density, viscosity and kind, at temperature `temperature` K for
    /// gas bubbles (at 1 atm).
    pub fn properties(&self, setup: &Setup, temperature: f64) -> Result<PhaseProperties, String> {
        match &self.dispersed {
            Dispersed::Bubbles { gas } => {
                let g = crate::species::library_gas(gas).ok_or_else(|| format!("\"{gas}\" is not in the gas library"))?;
                let rho = crate::species::ideal_gas_density(crate::species::STANDARD_PRESSURE, g.properties.molar_mass, temperature);
                Ok(PhaseProperties { density: rho, viscosity: g.properties.viscosity_at(temperature), fluid: true })
            }
            Dispersed::Material { material } => {
                let m = setup.material(material).ok_or_else(|| format!("material \"{material}\" is not defined: add it under materials"))?;
                Ok(PhaseProperties { density: m.density, viscosity: m.viscosity, fluid: true })
            }
            Dispersed::Particles { density, .. } => Ok(PhaseProperties { density: *density, viscosity: f64::INFINITY, fluid: false }),
        }
    }

    /// The slip law of physics `phys` with the phases resolved from `setup`.
    pub fn slip(&self, setup: &Setup, phys: &Continuum) -> Result<Slip, String> {
        let Phases::Single { material } = &phys.phases else {
            return Err("the mixture model needs one continuous fluid, not a free surface".into());
        };
        let c = setup.material(material).ok_or_else(|| format!("material \"{material}\" is not defined"))?;
        let t = phys.energy.as_ref().map_or(crate::species::STANDARD_TEMPERATURE, |e| e.reference());
        let d = self.properties(setup, t)?;
        let g = phys.gravity.map_or(0.0, |g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt());
        Ok(Slip {
            law: self.drag,
            diameter: self.diameter,
            rho_c: c.density,
            mu_c: c.viscosity,
            rho_d: d.density,
            mu_d: d.viscosity,
            fluid: d.fluid,
            surface_tension: self.surface_tension,
            gravity: g,
            exponent: self.hindered_settling.then_some(self.exponent.value),
            packing: self.packing_limit,
            viscosity: self.viscosity,
        })
    }

    /// Bring the automatic exponent up to date with the terminal Reynolds number of `slip`.
    pub fn refresh(&mut self, slip: Option<&Slip>) {
        let re = slip.filter(|s| s.gravity > 0.0).map(|s| s.reynolds(s.gravity)).filter(|r| r.is_finite());
        self.exponent.refresh(Mixture::auto_exponent(re));
    }
}

// ------------------------------------------------------------------ the slip law, resolved

/// The slip law of a run: both phases and the settings, resolved from the case.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slip {
    pub law: SlipLaw,
    /// m
    pub diameter: f64,
    /// Continuous phase: density (kg/m³) and viscosity (Pa·s).
    pub rho_c: f64,
    pub mu_c: f64,
    /// Dispersed phase: density (kg/m³) and viscosity (Pa·s, infinite for solid particles).
    pub rho_d: f64,
    pub mu_d: f64,
    /// Bubbles or drops, which deform.
    pub fluid: bool,
    /// N/m
    pub surface_tension: f64,
    /// The physics' gravity, m/s² (0 without).
    pub gravity: f64,
    /// The Richardson–Zaki exponent n, None without hindered settling.
    pub exponent: Option<f64>,
    /// The packing limit α_max.
    pub packing: f64,
    pub viscosity: MixtureViscosity,
}

impl Slip {
    /// Eötvös number at acceleration `a`: Eo = a |ρ_d − ρ_c| d² / σ (gravity against surface
    /// tension; above about 1 a bubble or drop is no longer round).
    pub fn eotvos(&self, a: f64) -> f64 {
        eotvos(a, (self.rho_d - self.rho_c).abs(), self.diameter, self.surface_tension)
    }

    /// The drag coefficient at particle Reynolds number `re` and acceleration `a`.
    pub fn drag_coefficient(&self, re: f64, a: f64) -> f64 {
        match self.law {
            SlipLaw::IshiiZuber => ishii_zuber(re, self.eotvos(a), self.fluid),
            // the drag that gives the velocity you set, in the Stokes regime
            SlipLaw::TerminalVelocity { .. } | SlipLaw::SchillerNaumann => schiller_naumann(re),
        }
    }

    /// Terminal velocity of one particle or bubble in the still continuous fluid under an
    /// acceleration of magnitude `a` m/s² (its magnitude, m/s): drag balances the weight less
    /// the buoyancy, (π d³/6) |ρ_d − ρ_c| a = C_D (π d²/4) ρ_c u²/2, solved for u with the drag
    /// law's C_D(Re) (the product C_D Re² = (4/3) Ar rises with Re, so it has one root).
    pub fn terminal(&self, a: f64) -> f64 {
        if let SlipLaw::TerminalVelocity { velocity } = self.law {
            return if self.gravity > 0.0 { velocity * a / self.gravity } else { velocity };
        }
        let re = self.reynolds(a);
        re * self.mu_c / (self.rho_c * self.diameter)
    }

    /// The particle Reynolds number ρ_c u_t d / μ_c at the terminal velocity under `a`.
    pub fn reynolds(&self, a: f64) -> f64 {
        let dr = (self.rho_d - self.rho_c).abs();
        if !(a > 0.0 && dr > 0.0 && self.diameter > 0.0 && self.mu_c > 0.0 && self.rho_c > 0.0) {
            return 0.0;
        }
        if let SlipLaw::TerminalVelocity { velocity } = self.law {
            let u = if self.gravity > 0.0 { velocity * a / self.gravity } else { velocity };
            return self.rho_c * u * self.diameter / self.mu_c;
        }
        // Archimedes number
        let ar = self.rho_c * dr * a * self.diameter.powi(3) / (self.mu_c * self.mu_c);
        let target = 4.0 / 3.0 * ar;
        let f = |re: f64| self.drag_coefficient(re, a) * re * re - target;
        // bisection in ln Re: C_D Re² rises monotonically from 0
        let (mut lo, mut hi) = (1e-14_f64.ln(), 1e9_f64.ln());
        if f(hi.exp()) < 0.0 {
            return hi.exp();
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid.exp()) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo < 1e-13 {
                break;
            }
        }
        (0.5 * (lo + hi)).exp()
    }

    /// The hindrance of the slip at fraction `alpha`: (1 − α)^(n−1) with hindered settling, 1
    /// without, falling linearly to 0 over the last [`PACKING_RAMP`] below the packing limit,
    /// and 0 above it. Particles in a closed vessel then settle at u_t (1 − α)^n (Richardson &
    /// Zaki 1954; Kynch 1952) up to close to the packing limit, and a packed bed stays packed:
    /// with the slip continuous in α a cell just below the limit cannot draw the bed above it
    /// down into itself and over the limit.
    pub fn hindrance(&self, alpha: f64) -> f64 {
        if alpha >= self.packing {
            return 0.0;
        }
        let a = alpha.clamp(0.0, 1.0);
        let crowd = match self.exponent {
            Some(n) => (1.0 - a).powf(n - 1.0),
            None => 1.0,
        };
        let ramp = PACKING_RAMP.min(0.5 * self.packing);
        crowd * ((self.packing - a) / ramp).min(1.0)
    }

    /// The mixture density α ρ_d + (1 − α) ρ_c, kg/m³.
    pub fn mixture_density(&self, alpha: f64) -> f64 {
        let a = alpha.clamp(0.0, 1.0);
        a * self.rho_d + (1.0 - a) * self.rho_c
    }

    /// The dispersed phase's drift flux per unit slip, f(α) = α (1 − α) H(α): its volume flux
    /// relative to the mixture's volume is f(α) times the single particle's slip u_t, which is
    /// Kynch's (1952) batch flux of a suspension in a closed vessel. It rises from zero, peaks
    /// and falls to zero at the packing limit, continuously. (Relative to the mixture's centre
    /// of mass it is ρ_c/ρ_m of that; Manninen et al. 1996: u_dm = (1 − c_d) u_dc, c_d = α ρ_d/ρ_m.)
    pub fn flux_shape(&self, alpha: f64) -> f64 {
        if alpha <= 0.0 || alpha >= self.packing {
            return 0.0;
        }
        alpha * (1.0 - alpha) * self.hindrance(alpha)
    }

    /// The fraction below the packing limit where [`Slip::flux_shape`] is largest (by golden
    /// section: the function rises from zero and falls again).
    pub fn flux_peak(&self) -> f64 {
        let (mut a, mut b) = (0.0, self.packing.min(1.0));
        let r = 0.5 * (5f64.sqrt() - 1.0);
        let mut c = b - r * (b - a);
        let mut d = a + r * (b - a);
        for _ in 0..80 {
            if self.flux_shape(c) > self.flux_shape(d) {
                b = d;
            } else {
                a = c;
            }
            c = b - r * (b - a);
            d = a + r * (b - a);
        }
        0.5 * (a + b)
    }

    /// The mixture viscosity at fraction `alpha`, Pa·s.
    pub fn mixture_viscosity(&self, alpha: f64) -> f64 {
        self.mu_c * self.viscosity.ratio(alpha, self.packing, self.mu_c, self.mu_d)
    }

    /// The relaxation time of one particle or bubble, s: the time it takes to reach its
    /// terminal velocity, τ = (ρ_d + C_A ρ_c) u_t / (|ρ_d − ρ_c| g), with the added mass of a
    /// sphere (C_A = ½). In the Stokes regime it is (ρ_d + ½ρ_c) d²/(18 μ_c) (Crowe et al. 2012).
    pub fn relaxation_time(&self) -> f64 {
        let dr = (self.rho_d - self.rho_c).abs();
        if !(self.gravity > 0.0 && dr > 0.0) {
            // without gravity or buoyancy: the Stokes-regime time
            return (self.rho_d + ADDED_MASS * self.rho_c) * self.diameter * self.diameter / (18.0 * self.mu_c);
        }
        (self.rho_d + ADDED_MASS * self.rho_c) * self.terminal(self.gravity) / (dr * self.gravity)
    }
}

/// Drag coefficient of a sphere by Schiller & Naumann (1933), Z. Ver. Dtsch. Ing. 77, 318–320:
/// C_D = 24/Re (1 + 0.15 Re^0.687) up to Re = 1000, 0.44 above.
pub fn schiller_naumann(re: f64) -> f64 {
    if re >= 1000.0 {
        0.44
    } else {
        24.0 / re.max(1e-300) * (1.0 + 0.15 * re.max(0.0).powf(0.687))
    }
}

/// Drag coefficient of one particle by Ishii & Zuber (1979), AIChE J. 25(5), 843–855, in the
/// single-particle limit: viscous regime 24/Re (1 + 0.1 Re^0.75); for bubbles and drops
/// (`fluid`) the distorted regime (2/3) √Eo up to the cap regime's 8/3; for solid particles
/// Newton's regime 0.45. The regime with the larger drag of viscous and the others applies.
pub fn ishii_zuber(re: f64, eotvos: f64, fluid: bool) -> f64 {
    let viscous = 24.0 / re.max(1e-300) * (1.0 + 0.1 * re.max(0.0).powf(0.75));
    let inertial = if fluid { (2.0 / 3.0 * eotvos.max(0.0).sqrt()).min(8.0 / 3.0) } else { 0.45 };
    viscous.max(inertial)
}

/// Eötvös number a Δρ d²/σ: buoyancy against surface tension on a bubble or drop of diameter
/// `d` m (Clift, Grace & Weber 1978, *Bubbles, Drops, and Particles*).
pub fn eotvos(a: f64, delta_rho: f64, d: f64, sigma: f64) -> f64 {
    a * delta_rho * d * d / sigma
}

/// The Richardson–Zaki exponent n at terminal Reynolds number `re` (Richardson & Zaki 1954,
/// *Sedimentation and fluidisation: Part I*, Trans. Inst. Chem. Eng. 32, 35–53, for vessels much
/// wider than the particles): 4.65 below Re 0.2, 4.35 Re^−0.03 below 1, 4.45 Re^−0.1 below 500,
/// 2.39 above.
pub fn richardson_zaki(re: f64) -> f64 {
    if re < 0.2 {
        4.65
    } else if re < 1.0 {
        4.35 * re.powf(-0.03)
    } else if re < 500.0 {
        4.45 * re.powf(-0.1)
    } else {
        2.39
    }
}

// ------------------------------------------------------------------ commands

fn physics_mut<'a>(setup: &'a mut Setup, name: &str) -> Result<&'a mut Continuum, String> {
    let i = setup.physics.find(name).ok_or_else(|| format!("no physics named \"{name}\""))?;
    Ok(setup.physics.get_mut(i).expect("found"))
}

/// `mixture.set`: switch the mixture model on with its settings, or off (None); off clears the
/// boundaries' dispersed-phase conditions of the physics' regions.
pub fn set(setup: &mut Setup, physics: &str, mixture: Option<Mixture>) -> Result<NodePath, String> {
    if let Some(p) = mixture.as_ref().and_then(|m| m.problem()) {
        return Err(p);
    }
    if let Some(Dispersed::Material { material }) = mixture.as_ref().map(|m| &m.dispersed) {
        if setup.material(material).is_none() {
            return Err(format!("material \"{material}\" is not defined: add it first (material.add)"));
        }
    }
    let c = physics_mut(setup, physics)?;
    let off = mixture.is_none();
    c.mixture = mixture;
    c.provenance.touch();
    if off {
        for r in setup.regions.0.iter_mut().filter(|r| r.physics == physics) {
            for b in r.boundaries.0.iter_mut() {
                b.dispersed = None;
            }
        }
    }
    Ok(NodePath::new(&["physics", physics, "mixture"]))
}

/// `boundary.dispersed`: what a boundary does with the dispersed phase (None: the default for
/// its kind).
pub fn set_boundary(setup: &mut Setup, region: &str, name: &str, dispersed: Option<DispersedBc>) -> Result<NodePath, String> {
    if let Some(DispersedBc::Fraction { value }) = dispersed {
        if !(value.is_finite() && (0.0..=1.0).contains(&value)) {
            return Err("the volume fraction must be between 0 and 1".into());
        }
    }
    let ri = setup.regions.find(region).ok_or_else(|| format!("no region named \"{region}\""))?;
    let r = setup.regions.get_mut(ri).expect("found");
    let bi = r.boundaries.find(name).ok_or_else(|| format!("no boundary named \"{name}\""))?;
    let b = r.boundaries.get_mut(bi).expect("found");
    if let Some(DispersedBc::Degassing) = dispersed {
        if !matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry) {
            return Err(format!("boundary \"{name}\" is not a wall: degassing belongs on the water surface as a slip wall (or a symmetry plane), which the liquid does not cross"));
        }
    }
    b.dispersed = dispersed;
    b.provenance.touch();
    Ok(NodePath::new(&["regions", region, name]))
}

/// `injection.set`: add an injection to a physics' mixture, or replace the one of that name.
pub fn set_injection(setup: &mut Setup, physics: &str, injection: Injection) -> Result<NodePath, String> {
    if let Some(p) = injection.problem() {
        return Err(p);
    }
    let c = physics_mut(setup, physics)?;
    let m = c.mixture.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no mixture model: switch it on first (mixture.set)"))?;
    let name = injection.name.clone();
    match m.injections.iter_mut().find(|i| i.name == name) {
        Some(i) => *i = injection,
        None => m.injections.push(injection),
    }
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "mixture", &name]))
}

/// `injection.remove`: remove an injection from a physics' mixture.
pub fn remove_injection(setup: &mut Setup, physics: &str, name: &str) -> Result<NodePath, String> {
    let c = physics_mut(setup, physics)?;
    let m = c.mixture.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no mixture model"))?;
    let n = m.injections.len();
    m.injections.retain(|i| i.name != name);
    if m.injections.len() == n {
        return Err(format!("physics \"{physics}\" has no injection \"{name}\""));
    }
    c.provenance.touch();
    Ok(NodePath::new(&["physics", physics, "mixture"]))
}

/// The automatic values of every physics' mixture: the Richardson–Zaki exponent from the
/// terminal Reynolds number.
pub fn refresh(setup: &mut Setup) {
    let slips: Vec<Option<Slip>> = setup.physics.0.iter().map(|c| c.mixture.as_ref().and_then(|m| m.slip(setup, c).ok())).collect();
    for (c, slip) in setup.physics.0.iter_mut().zip(slips) {
        if let Some(m) = c.mixture.as_mut() {
            m.refresh(slip.as_ref());
        }
    }
}

// ------------------------------------------------------------------ case checks

/// The case check's findings on the mixture models and the boundaries' dispersed conditions.
pub fn issues(setup: &Setup) -> Vec<Issue> {
    let mut v = vec![];
    for c in setup.physics.iter() {
        let Some(m) = &c.mixture else { continue };
        let node = NodePath::new(&["physics", &c.name, "mixture"]);
        let off = json!({"physics": c.name, "mixture": null});
        if let Some(p) = m.problem() {
            v.push(Issue::error(node.clone(), p).rule("mixture.settings"));
        }
        if c.free_surface() {
            v.push(Issue::error(node.clone(), "the mixture model works in one continuous fluid; with a free surface it is not available yet").rule("mixture.free_surface").fix(
                "Switch the mixture model off",
                "mixture.set",
                off.clone(),
            ));
            continue;
        }
        if let Dispersed::Material { material } = &m.dispersed {
            if setup.material(material).is_none() {
                v.push(Issue::error(node.clone(), format!("the droplets' material \"{material}\" is not defined: add it under materials")).rule("mixture.material_unknown"));
            }
        }
        if !c.equation_of_state.is_constant_density() {
            v.push(
                Issue::error(node.clone(), "the mixture model keeps a constant density; this physics is an ideal gas, whose density follows pressure and temperature")
                    .rule("mixture.compressible")
                    .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": {"type": "constant_density"}})),
            );
        }
        if !c.density.is_constant() {
            v.push(
                Issue::error(node.clone(), "the mixture model sets the density itself (α ρ_d + (1 − α) ρ_c): the density model must be constant")
                    .rule("mixture.density_model")
                    .fix("Use constant density", "density.set", json!({"physics": c.name, "density": crate::species::DensityModel::Constant})),
            );
        }
        if c.species.is_some() {
            v.push(Issue::error(node.clone(), "gas mixtures and the mixture model together are not available yet").rule("mixture.species").fix(
                "Remove the gases",
                "species.set",
                json!({"physics": c.name, "species": null}),
            ));
        }
        // (an ideal gas needs its heat: `mixture.compressible` comes first)
        if c.energy.is_some() && c.equation_of_state.is_constant_density() {
            v.push(Issue::error(node.clone(), "heat is not carried with the mixture model yet").rule("mixture.energy").fix(
                "Switch heat off",
                "energy.set",
                json!({"physics": c.name, "energy": null}),
            ));
        }
        if !c.fires.is_empty() {
            v.push(Issue::error(node.clone(), "fires and the mixture model together are not available yet").rule("mixture.fires").fix(
                "Switch the mixture model off",
                "mixture.set",
                off.clone(),
            ));
        }
        // gravity off is advice (bp.mixture.gravity_off), which a user may accept with a reason
        if let Ok(s) = m.slip(setup, c) {
            if (s.rho_d - s.rho_c).abs() <= 1e-9 * s.rho_c {
                v.push(Issue::info(node.clone(), "the dispersed phase is as dense as the fluid: it has no slip and simply goes with the flow").rule("mixture.no_slip"));
            }
        }
        let regions: Vec<&crate::setup::Region> = setup.regions.iter().filter(|r| r.physics == c.name).collect();
        // a mixing plane passes the fraction on with the flow, not the slip of the bubbles or grains
        if regions.iter().any(|r| !crate::mixing::mixing_planes(r).is_empty()) {
            v.push(
                Issue::warning(node.clone(), "the dispersed phase crosses the mixing planes with the flow only: its slip through them is left out")
                    .rule("mixture.mixing_plane"),
            );
        }
        for inj in &m.injections {
            if let InjectionPlace::Boundary { boundary } = &inj.place {
                if !regions.iter().any(|r| r.boundaries.iter().any(|b| &b.name == boundary)) {
                    v.push(
                        Issue::error(node.child(&inj.name), format!("injection {} comes through boundary \"{boundary}\", which no region of physics \"{}\" has", inj.name, c.name))
                            .rule("mixture.injection_boundary")
                            .fix("Remove the injection", "injection.remove", json!({"physics": c.name, "name": inj.name})),
                    );
                }
            }
        }
    }
    for r in setup.regions.iter() {
        let phys = setup.physics.by_name(&r.physics);
        let mixture = phys.and_then(|c| c.mixture.as_ref());
        for b in r.boundaries.iter() {
            let Some(d) = b.dispersed else { continue };
            let bn = NodePath::new(&["regions", &r.name, &b.name]);
            let clear = json!({"region": r.name, "name": b.name, "dispersed": null});
            let Some(m) = mixture else {
                v.push(
                    Issue::warning(bn, format!("boundary \"{}\" has a dispersed-phase condition, but physics \"{}\" has no mixture model; it is ignored", b.name, r.physics))
                        .rule("boundary.dispersed_unused")
                        .fix("Remove the condition", "boundary.dispersed", clear),
                );
                continue;
            };
            match d {
                DispersedBc::Fraction { value } => {
                    if !(value.is_finite() && (0.0..=m.packing_limit).contains(&value)) {
                        v.push(
                            Issue::error(bn.clone(), format!("boundary \"{}\": the volume fraction must be between 0 and the packing limit {}", b.name, m.packing_limit))
                                .rule("boundary.dispersed_fraction"),
                        );
                    }
                    if !matches!(b.kind, BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. }) {
                        v.push(
                            Issue::warning(bn, format!("boundary \"{}\" gives a volume fraction, but nothing flows in through a {}; it is ignored", b.name, kind_word(&b.kind)))
                                .rule("boundary.dispersed_kind")
                                .fix("Remove the condition", "boundary.dispersed", clear),
                        );
                    }
                }
                DispersedBc::Degassing => {
                    if !matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry) {
                        v.push(
                            Issue::error(
                                bn,
                                format!(
                                    "boundary \"{}\" degasses but is a {}: degassing belongs on a slip wall or a symmetry plane (the water surface)",
                                    b.name,
                                    kind_word(&b.kind)
                                ),
                            )
                            .rule("boundary.degassing_kind")
                            .fix(
                                "Make it a slip wall",
                                "boundary.set",
                                json!({"region": r.name, "name": b.name, "kind": {"type": "wall", "slip": true}}),
                            ),
                        );
                    }
                }
            }
        }
    }
    v
}

fn kind_word(k: &BoundaryKind) -> &'static str {
    match k {
        BoundaryKind::Inlet { .. } => "inlet",
        BoundaryKind::Outlet { .. } => "outlet",
        BoundaryKind::Wall { slip: true } => "slip wall",
        BoundaryKind::Wall { slip: false } => "wall",
        BoundaryKind::Symmetry => "symmetry plane",
        BoundaryKind::CalmSea { .. } => "calm-sea boundary",
        BoundaryKind::WaveInlet => "wave inlet",
        BoundaryKind::FreeStream { .. } => "free stream",
        BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } => "flow-rate inlet",
        BoundaryKind::TotalPressureInlet { .. } => "total-pressure inlet",
        BoundaryKind::Outflow { .. } => "outflow",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn slip(law: SlipLaw, d: f64, rho_d: f64, fluid: bool) -> Slip {
        Slip {
            law,
            diameter: d,
            rho_c: 998.2,
            mu_c: 1.002e-3,
            rho_d,
            mu_d: if fluid { 1.8e-5 } else { f64::INFINITY },
            fluid,
            surface_tension: WATER_AIR_TENSION,
            gravity: 9.80665,
            exponent: Some(4.65),
            packing: PACKING_LIMIT,
            viscosity: MixtureViscosity::IshiiZuber,
        }
    }

    /// A small sand grain settles at Stokes' velocity Δρ g d² / (18 μ) (Schiller–Naumann's
    /// correction is below 1 % at Re 0.01).
    #[test]
    fn stokes_settling_velocity() {
        let s = slip(SlipLaw::SchillerNaumann, 2e-5, SAND_DENSITY, false);
        let stokes = (SAND_DENSITY - 998.2) * 9.80665 * 4e-10 / (18.0 * 1.002e-3);
        let u = s.terminal(9.80665);
        let re = s.reynolds(9.80665);
        assert!(re < 0.01, "{re}");
        // Schiller–Naumann: u = u_Stokes / (1 + 0.15 Re^0.687)
        let expect = stokes / (1.0 + 0.15 * re.powf(0.687));
        assert!((u / expect - 1.0).abs() < 1e-9, "{u} {expect}");
        assert!((u / stokes - 1.0).abs() < 0.01, "{u} {stokes}");
    }

    /// At any Reynolds number the terminal velocity satisfies the force balance with the
    /// law's drag coefficient.
    #[test]
    fn terminal_velocity_balances_drag_and_buoyancy() {
        for (law, d, rho_d, fluid) in [
            (SlipLaw::SchillerNaumann, 2e-4, SAND_DENSITY, false),
            (SlipLaw::SchillerNaumann, 2e-3, SAND_DENSITY, false),
            (SlipLaw::SchillerNaumann, 1e-3, 1.2, true),
            (SlipLaw::IshiiZuber, 5e-3, 1.2, true),
            (SlipLaw::IshiiZuber, 3e-2, 1.2, true),
        ] {
            let s = slip(law, d, rho_d, fluid);
            let g = 9.80665;
            let u = s.terminal(g);
            let re = 998.2 * u * d / 1.002e-3;
            let cd = s.drag_coefficient(re, g);
            let weight = (rho_d - 998.2).abs() * g * std::f64::consts::PI * d.powi(3) / 6.0;
            let drag = cd * std::f64::consts::PI * d * d / 4.0 * 998.2 * u * u / 2.0;
            assert!((drag / weight - 1.0).abs() < 1e-8, "{law:?} d {d}: drag {drag} weight {weight}");
        }
    }

    /// A distorted air bubble in water rises at √2 (g Δρ σ / ρ_c²)^¼, about 0.23 m/s, whatever
    /// its size, in Ishii–Zuber's distorted regime.
    #[test]
    fn distorted_bubble_rise_velocity() {
        let s = slip(SlipLaw::IshiiZuber, 5e-3, 1.2, true);
        let g = 9.80665;
        let expect = 2f64.sqrt() * (g * (998.2 - 1.2) * WATER_AIR_TENSION / (998.2 * 998.2)).powf(0.25);
        let u = s.terminal(g);
        assert!((u / expect - 1.0).abs() < 1e-9, "{u} {expect}");
        assert!((0.22..0.24).contains(&u), "{u}");
        // the Eötvös number of a 5 mm bubble is above 3
        assert!(s.eotvos(g) > 3.0);
    }

    #[test]
    fn richardson_zaki_exponent_follows_the_reynolds_number() {
        assert_eq!(richardson_zaki(0.01), 4.65);
        assert!((richardson_zaki(0.5) - 4.35 * 0.5f64.powf(-0.03)).abs() < 1e-12);
        assert!((richardson_zaki(10.0) - 4.45 * 10f64.powf(-0.1)).abs() < 1e-12);
        assert_eq!(richardson_zaki(1e4), 2.39);
        // about continuous at Re 500
        assert!((richardson_zaki(499.999) - 2.39).abs() < 0.01);
    }

    /// Hindered settling: in a closed vessel the particles settle at u_t (1 − α)^n, so the slip
    /// is u_t (1 − α)^(n−1); the drift flux vanishes at the packing limit.
    #[test]
    fn hindrance_and_flux_shape() {
        let s = slip(SlipLaw::SchillerNaumann, 1e-4, SAND_DENSITY, false);
        assert!((s.hindrance(0.2) - 0.8f64.powf(3.65)).abs() < 1e-14);
        assert_eq!(s.hindrance(PACKING_LIMIT), 0.0);
        assert_eq!(s.flux_shape(PACKING_LIMIT), 0.0);
        // continuous: halfway down the ramp, half the crowd's hindrance
        let a = PACKING_LIMIT - 0.5 * PACKING_RAMP;
        assert!((s.hindrance(a) - 0.5 * (1.0 - a).powf(3.65)).abs() < 1e-14);
        assert!(s.flux_shape(PACKING_LIMIT - 1e-9) < 1e-8);
        let peak = s.flux_peak();
        assert!(peak > 0.05 && peak < 0.3, "{peak}");
        let f = |a| s.flux_shape(a);
        assert!(f(peak) >= f(peak - 0.01) && f(peak) >= f(peak + 0.01));
    }

    #[test]
    fn mixture_viscosity_laws() {
        // Krieger–Dougherty: (1 − α/0.62)^(−1.55); Ishii–Zuber equals it for solid particles
        let kd = MixtureViscosity::KriegerDougherty.ratio(0.3, 0.62, 1e-3, f64::INFINITY);
        assert!((kd - (1.0 - 0.3 / 0.62f64).powf(-1.55)).abs() < 1e-12);
        assert!((MixtureViscosity::IshiiZuber.ratio(0.3, 0.62, 1e-3, f64::INFINITY) - kd).abs() < 1e-12);
        // bubbles: μ* = (μ_d + 0.4 μ_c)/(μ_d + μ_c) ≈ 0.4
        let b = MixtureViscosity::IshiiZuber.ratio(0.3, 0.62, 1e-3, 1.8e-5);
        assert!(b < kd && b > 1.0);
        assert_eq!(MixtureViscosity::Continuous.ratio(0.5, 0.62, 1e-3, 1.0), 1.0);
        assert_eq!(MixtureViscosity::KriegerDougherty.ratio(0.62, 0.62, 1e-3, 1.0), MAX_VISCOSITY_RATIO);
        // dilute limit: Einstein's 1 + 2.5 α
        let e = MixtureViscosity::KriegerDougherty.ratio(1e-4, 0.62, 1e-3, f64::INFINITY);
        assert!((e - 1.0 - 2.5e-4).abs() < 1e-7, "{e}");
    }

    #[test]
    fn relaxation_time_in_the_stokes_regime() {
        let s = slip(SlipLaw::SchillerNaumann, 1e-5, SAND_DENSITY, false);
        let stokes = (SAND_DENSITY + 0.5 * 998.2) * 1e-10 / (18.0 * 1.002e-3);
        // Schiller–Naumann's correction 1 + 0.15 Re^0.687 is about 0.1 % at Re 1e-4
        let re = s.reynolds(9.80665);
        let expect = stokes / (1.0 + 0.15 * re.powf(0.687));
        assert!((s.relaxation_time() / expect - 1.0).abs() < 1e-9, "{} {expect}", s.relaxation_time());
        assert!((s.relaxation_time() / stokes - 1.0).abs() < 2e-3, "{} {stokes}", s.relaxation_time());
    }

    #[test]
    fn settings_round_trip_and_old_files_load() {
        let mut m = Mixture::air_bubbles();
        m.injections.push(Injection {
            name: "Aerator".into(),
            place: InjectionPlace::Zone { shape: ZoneShape::Box { min: [0.0; 3], max: [0.1, 0.1, 0.02] } },
            rate: InjectionRate::VolumeFlow(1e-4),
            start: 0.0,
            duration: None,
        });
        m.start.push(FractionStart { region: StartRegion::Layer { from: 0.0, to: 0.3 }, fraction: 0.1 });
        let s = serde_json::to_string(&m).unwrap();
        let back: Mixture = serde_json::from_str(&s).unwrap();
        assert_eq!(back, m);
        // the least a file can say
        let min: Mixture = serde_json::from_str(r#"{"dispersed": {"type": "particles", "name": "Sand", "density": 2650}, "diameter": 0.0002}"#).unwrap();
        assert!(min.hindered_settling && min.acceleration && min.problem().is_none());
        assert_eq!(min.packing_limit, PACKING_LIMIT);
        let bc: DispersedBc = serde_json::from_str(r#"{"type": "degassing"}"#).unwrap();
        assert_eq!(bc, DispersedBc::Degassing);
        let rate: InjectionRate = serde_json::from_str(r#"{"mass_flow": 0.001}"#).unwrap();
        assert_eq!(rate, InjectionRate::MassFlow(0.001));
    }

    /// The commands through the API's JSON, and the case check's findings with their fixes.
    #[test]
    fn commands_and_their_issues() {
        use crate::setup::{material, templates::wind_tunnel, SetupEdit};
        let mut s = wind_tunnel("tank.stl".into(), 1.0, 0.1, material("Water").unwrap());
        let edit = |s: &mut Setup, v: serde_json::Value| s.apply(serde_json::from_value::<SetupEdit>(v).unwrap());
        let rules = |s: &Setup| s.issues().into_iter().map(|i| i.rule).collect::<Vec<_>>();
        let sand = json!({"dispersed": {"type": "particles", "name": "Sand", "density": 2650.0}, "diameter": 2e-4});
        edit(&mut s, json!({"command": "mixture.set", "physics": "Fluid", "mixture": sand})).unwrap();
        // sand settles under gravity (the advisor asks for it: bp.mixture.gravity_off)
        edit(&mut s, json!({"command": "physics.set", "name": "Fluid", "gravity": crate::setup::STANDARD_GRAVITY})).unwrap();
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        // the automatic Richardson–Zaki exponent follows the grains' terminal Reynolds number
        s.refresh_auto();
        let m = s.physics.by_name("Fluid").unwrap().mixture.clone().unwrap();
        assert!(m.exponent.is_auto() && m.exponent.value < 4.65 && m.exponent.value > 3.5, "{:?}", m.exponent);
        // inlet fraction; degassing only on a wall or symmetry plane
        edit(&mut s, json!({"command": "boundary.dispersed", "region": "Tunnel", "name": "Inlet", "dispersed": {"type": "fraction", "value": 0.05}})).unwrap();
        assert!(edit(&mut s, json!({"command": "boundary.dispersed", "region": "Tunnel", "name": "Outlet", "dispersed": {"type": "degassing"}})).is_err());
        edit(&mut s, json!({"command": "boundary.dispersed", "region": "Tunnel", "name": "Tunnel sides", "dispersed": {"type": "degassing"}})).unwrap();
        assert!(edit(&mut s, json!({"command": "boundary.dispersed", "region": "Tunnel", "name": "Inlet", "dispersed": {"type": "fraction", "value": 1.5}})).is_err());
        // injections: in a zone or through a boundary that exists
        let shape = json!({"type": "box", "min": [0.0, 0.0, 0.0], "max": [0.1, 0.1, 0.02]});
        edit(
            &mut s,
            json!({"command": "injection.set", "physics": "Fluid", "injection": {"name": "Feed", "place": {"type": "zone", "shape": shape}, "rate": {"mass_flow": 0.01}}}),
        )
        .unwrap();
        edit(&mut s, json!({"command": "injection.set", "physics": "Fluid", "injection": {"name": "Floor", "place": {"type": "boundary", "boundary": "Nowhere"}, "rate": {"volume_flow": 1e-5}}})).unwrap();
        assert!(rules(&s).contains(&"mixture.injection_boundary".to_string()));
        edit(&mut s, json!({"command": "injection.remove", "physics": "Fluid", "name": "Floor"})).unwrap();
        assert!(edit(&mut s, json!({"command": "injection.remove", "physics": "Fluid", "name": "Floor"})).is_err());
        assert!(edit(
            &mut s,
            json!({"command": "injection.set", "physics": "Fluid", "injection": {"name": "Bad", "place": {"type": "zone", "shape": shape}, "rate": {"mass_flow": -1.0}}})
        )
        .is_err());
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        // heat is not carried yet: an error whose fix switches it off
        edit(&mut s, json!({"command": "energy.set", "physics": "Fluid", "energy": {"initial_temperature": 293.15}})).unwrap();
        assert!(rules(&s).contains(&"mixture.energy".to_string()));
        edit(&mut s, json!({"command": "energy.set", "physics": "Fluid", "energy": null})).unwrap();
        // nor fires
        let fire = crate::fire::Fire::new("F", crate::fire::FireShape::Sphere { centre: [0.0; 3], radius: 0.1 }, crate::fire::HrrCurve::Constant { hrr: 1e5 });
        s.physics.0[0].fires.push(fire);
        assert!(rules(&s).contains(&"mixture.fires".to_string()));
        s.physics.0[0].fires.clear();
        // the model off takes the boundary conditions with it
        edit(&mut s, json!({"command": "mixture.set", "physics": "Fluid", "mixture": null})).unwrap();
        let r = s.regions.by_name("Tunnel").unwrap();
        assert!(r.boundaries.iter().all(|b| b.dispersed.is_none()));
        assert!(edit(
            &mut s,
            json!({"command": "injection.set", "physics": "Fluid", "injection": {"name": "Feed", "place": {"type": "zone", "shape": shape}, "rate": {"mass_flow": 0.01}}})
        )
        .is_err());
        // a condition left without the model is a warning that removes it
        s.regions.0[0].boundaries.0[0].dispersed = Some(DispersedBc::Fraction { value: 0.1 });
        assert!(rules(&s).contains(&"boundary.dispersed_unused".to_string()));
    }

    #[test]
    fn problems_say_what_to_fix() {
        let mut m = Mixture::sand();
        m.diameter = 3.0;
        assert!(m.problem().unwrap().contains("metres"));
        let mut m = Mixture::sand();
        m.initial = 0.7;
        assert!(m.problem().unwrap().contains("packing"));
        let m = Mixture::new(Dispersed::Bubbles { gas: "unobtainium".into() }, 1e-3);
        assert!(m.problem().unwrap().contains("gas library"));
    }
}
