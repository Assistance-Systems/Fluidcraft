// SPDX-License-Identifier: AGPL-3.0-or-later
//! The general run model (WP-INF-04): what is simulated, in plain physical terms, independent of
//! the solver. A [`Setup`] has parts (geometry), physics (a continuum: fluid or fluids, time,
//! turbulence, gravity), regions with their boundaries, and bodies that may move. Templates
//! ([`templates`]) build whole setups from a few physical inputs; the wind tunnel is one of them.
//!
//! Names in the UI are plain words; the matching STAR-CCM+ and Fluent words are in
//! [`synonyms`] for tooltips and search.
//!
//! Physics choices depend on each other (a free surface needs gravity and a transient run, a
//! free body needs a transient run). [`Continuum::resolve`] applies these rules and says what
//! it changed and why; [`Continuum::choices`] tells a picker which options are allowed and why
//! the others are not.

use crate::issue::{Issue, NodePath};
use crate::objects::{named, Named, ObjectList};
use crate::outlet::Backflow;
use crate::provenance::Provenance;
use crate::resolved::{Input, Resolved};
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::path::PathBuf;

pub use crate::property_law::{PropertyLaw, PropertyLaws};
pub use crate::scale_resolving::{DesBase, DesVariant, ScaleResolving, Statistics, SubgridModel};
pub use crate::cavitation::{Cavitation, CavitationModel};
pub use crate::multiphase::{Multiphase, PhaseStart, StartRegion};
pub use crate::species::{Component, DensityModel, GasProperties, ReleaseZone, Species, SpeciesCondition};
pub use crate::surface_tension::SurfaceTension;
pub use crate::thermal::{Energy, PassiveScalar, ScalarCondition, ThermalBc, ThermalProperties, ThinWall};
pub use crate::radiation::{Radiation, RadiationModel, SurfaceRadiation};
pub use crate::solid::{HeatSource, Joint, Solid, SolidBc, SolidBoundary, SolidContact, SolidProperties, SolidShape};

// ------------------------------------------------------------------ materials

/// A fluid's properties at one temperature.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Material {
    pub name: String,
    /// kg/m³
    pub density: f64,
    /// Dynamic viscosity, Pa·s.
    pub viscosity: f64,
    /// Heat properties, for physics with the energy equation (None: not known).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<ThermalProperties>,
    /// How the viscosity of a gas rises with its temperature, which matters in compressible
    /// flow, where the gas by a wall can be hundreds of degrees hotter than the free stream.
    /// None: the same viscosity at every temperature. The conductivity follows the viscosity at
    /// the material's Prandtl number.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sutherland: Option<Sutherland>,
    /// How the viscosity of a non-Newtonian fluid (blood, polymer solutions, drilling mud,
    /// fresh concrete) follows the shear rate (STAR-CCM+ and Fluent: "Non-Newtonian viscosity").
    /// None: Newtonian, the same viscosity at every shear rate. With a law, `viscosity` is the
    /// reference value for Reynolds numbers, the turbulence model and the start of a run; the
    /// law gives the viscosity in the flow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub non_newtonian: Option<crate::rheology::NonNewtonian>,
    /// Vapour pressure of a liquid at the material's temperature, Pa (absolute), for
    /// cavitation ("Saturation pressure"). None: not known (or a gas).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vapour_pressure: Option<f64>,
    /// Melting and solidification (enthalpy–porosity; STAR-CCM+ "Melting-Solidification",
    /// Fluent "Solidification & Melting"): solidus, liquidus, latent heat and the mushy-zone
    /// constant ([`crate::phase_change`]). None: the material stays liquid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub phase_change: Option<crate::phase_change::PhaseChange>,
    /// How density, viscosity, conductivity and specific heat follow the temperature
    /// (STAR-CCM+ "Property Method"): Sutherland's law, a power law, kinetic theory, Eucken's
    /// relation, a constant Prandtl number, NASA polynomials, the fluid's reference
    /// correlation, a polynomial in T or a table ([`crate::property_law`]); the pressure-based
    /// solver takes them in every cell. None for a property: the constant value above (the
    /// viscosity in the density-based solver: Sutherland's law where `sutherland` is set).
    #[serde(default, skip_serializing_if = "PropertyLaws::is_empty")]
    pub laws: PropertyLaws,
    #[serde(default)]
    pub provenance: Provenance,
}

/// Sutherland's law through a material's viscosity μ₀ at temperature T₀:
/// μ = μ₀ (T/T₀)^{3/2} (T₀ + S)/(T + S) (STAR-CCM+ and Fluent: "Sutherland's Law"), the usual
/// law for air in compressible flow (White, *Viscous Fluid Flow*, 3rd ed., ch. 1).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Sutherland {
    /// T₀, the temperature at which the material's viscosity holds, K.
    pub temperature: f64,
    /// Sutherland's constant S, K (air 110.4).
    pub constant: f64,
}

impl Sutherland {
    /// Air at the built-in material's 15 °C: S = 110.4 K. Through 1.789e-5 Pa·s at 288.15 K it
    /// gives 1.716e-5 Pa·s at 273.15 K, the usual reference value.
    pub const AIR: Sutherland = Sutherland { temperature: 288.15, constant: 110.4 };

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        if !(self.temperature.is_finite() && self.temperature > 0.0) {
            return Some("the temperature of Sutherland's law must be above 0 K".into());
        }
        if !(self.constant.is_finite() && self.constant > 0.0) {
            return Some("Sutherland's constant must be above 0 K (air: 110.4 K)".into());
        }
        None
    }
}

impl Material {
    /// Kinematic viscosity, m²/s.
    pub fn nu(&self) -> f64 {
        self.viscosity / self.density
    }

    /// The viscosity as a function of temperature: Sutherland's law through `viscosity`, or the
    /// same viscosity at every temperature.
    pub fn viscosity_law(&self) -> crate::gas::Viscosity {
        use crate::gas::Viscosity;
        use crate::property_law::{MAX_COEFFICIENTS, MAX_POINTS};
        match &self.laws.viscosity {
            Some(PropertyLaw::Constant) => return Viscosity::Constant { mu: self.viscosity },
            Some(PropertyLaw::Sutherland { temperature, constant }) => return Viscosity::Sutherland { mu_ref: self.viscosity, t_ref: *temperature, s: *constant },
            Some(PropertyLaw::Polynomial { coefficients, t_min, t_max }) if !coefficients.is_empty() && coefficients.len() <= MAX_COEFFICIENTS => {
                let mut c = [0.0; MAX_COEFFICIENTS];
                c[..coefficients.len()].copy_from_slice(coefficients);
                return Viscosity::Polynomial { coefficients: c, n: coefficients.len(), t_min: *t_min, t_max: *t_max };
            }
            Some(PropertyLaw::Table { points }) if !points.is_empty() && points.len() <= MAX_POINTS => {
                let mut p = [[0.0; 2]; MAX_POINTS];
                for (q, (t, v)) in p.iter_mut().zip(points) {
                    *q = [*t, *v];
                }
                return Viscosity::Table { points: p, n: points.len() };
            }
            Some(PropertyLaw::PowerLaw { temperature, exponent }) => return Viscosity::PowerLaw { mu_ref: self.viscosity, t_ref: *temperature, n: *exponent },
            Some(PropertyLaw::KineticTheory { molar_mass, sigma, epsilon }) => return Viscosity::KineticTheory { molar_mass: *molar_mass, sigma: *sigma, epsilon: *epsilon },
            Some(PropertyLaw::Reference { fluid }) if fluid.has(crate::property_law::Property::Viscosity) => return Viscosity::Reference { fluid: *fluid },
            _ => {}
        }
        match self.sutherland {
            Some(s) => crate::gas::Viscosity::Sutherland { mu_ref: self.viscosity, t_ref: s.temperature, s: s.constant },
            None => crate::gas::Viscosity::Constant { mu: self.viscosity },
        }
    }

    /// Density at `t` K, kg/m³: its law, or the constant value.
    pub fn density_at_temperature(&self, t: f64) -> f64 {
        crate::properties::value(self, crate::property_law::Property::Density, t).unwrap_or(self.density)
    }

    /// Dynamic viscosity at `t` K, Pa·s (Sutherland's law or the viscosity's own law).
    pub fn viscosity_at_temperature(&self, t: f64) -> f64 {
        self.viscosity_law().at(t)
    }

    /// Thermal conductivity at `t` K, W/(m·K): its law, or the constant value (None: no heat
    /// properties).
    pub fn conductivity_at_temperature(&self, t: f64) -> Option<f64> {
        crate::properties::value(self, crate::property_law::Property::Conductivity, t)
    }

    /// Specific heat at `t` K, J/(kg·K): its law, or the constant value (None: no heat properties).
    pub fn specific_heat_at_temperature(&self, t: f64) -> Option<f64> {
        crate::properties::value(self, crate::property_law::Property::SpecificHeat, t)
    }

    /// Thermal diffusivity k/(ρ c_p), m²/s.
    pub fn alpha(&self) -> Option<f64> {
        self.thermal.map(|t| t.conductivity / (self.density * t.specific_heat))
    }

    /// Prandtl number μ c_p / k.
    pub fn prandtl(&self) -> Option<f64> {
        self.thermal.map(|t| self.viscosity * t.specific_heat / t.conductivity)
    }

    /// The dynamic viscosity (Pa·s) at shear rate `shear_rate` (1/s): the non-Newtonian law
    /// within its bounds, or the constant viscosity.
    pub fn viscosity_at(&self, shear_rate: f64) -> f64 {
        self.non_newtonian.map_or(self.viscosity, |n| n.viscosity(shear_rate))
    }
}

/// The built-in materials: air at 15 °C, fresh water at 20 °C and sea water at 15 °C
/// (ITTC 7.5-02-01-03 fresh and sea water tables; ISA sea-level air). Heat properties: air
/// from Incropera & DeWitt Table A.4 at 288 K (β = 1/T, ideal gas), fresh water from their
/// Table A.6 at 293 K, sea water (35 g/kg) from Sharqawy, Lienhard & Zubair (2010) at 15 °C.
/// Then the non-Newtonian fluids of [`non_newtonian_materials`].
/// Vapour pressures: water from the IAPWS saturation line (Wagner & Pruß 1993) at 20 °C, sea
/// water of 35 g/kg from Nayar et al. (2016) at 15 °C ([`crate::cavitation`]). Water vapour:
/// saturated at 20 °C, ρ = 0.0173 kg/m³ and μ = 9.73·10⁻⁶ Pa·s (Çengel & Cimbala, *Fluid
/// Mechanics*, Table A-3), the gas of a cavitating water flow.
pub fn materials() -> Vec<Material> {
    let th = |specific_heat, conductivity, expansion| Some(ThermalProperties { specific_heat, conductivity, expansion });
    let mut v = vec![
        Material { name: "Air".into(), density: 1.225, viscosity: 1.789e-5, thermal: th(1005.0, 0.0253, 1.0 / 288.15), sutherland: Some(Sutherland::AIR), vapour_pressure: None, non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User },
        Material { name: "Water".into(), density: 998.2, viscosity: 1.002e-3, thermal: th(4182.0, 0.598, 2.07e-4), sutherland: None, vapour_pressure: Some(2339.2), non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User },
        Material { name: "Sea water".into(), density: 1025.9, viscosity: 1.2200e-3, thermal: th(3993.0, 0.594, 2.0e-4), sutherland: None, vapour_pressure: Some(1674.4), non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User },
        Material { name: WATER_VAPOUR.into(), density: 0.0173, viscosity: 9.73e-6, thermal: None, sutherland: None, vapour_pressure: None, non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User },
    ];
    v.extend(non_newtonian_materials());
    v.extend(crate::evaporation::saturated_water_materials());
    v
}

/// The built-in non-Newtonian fluids. Their `viscosity` (the reference value for Reynolds
/// numbers and the start of a run) is the law's viscosity at a shear rate of 100 1/s.
///
/// * Blood (whole human blood at 37 °C): Carreau law of Cho & Kensey (1991), Biorheology 28,
///   241–262: μ₀ = 0.056 Pa·s, μ∞ = 0.00345 Pa·s, λ = 3.313 s, n = 0.3568. Density 1050 kg/m³,
///   within the 1043–1057 kg/m³ that Hinghofer-Szalkay & Greenleaf (1987, J. Appl. Physiol. 63)
///   measured.
/// * Xanthan gum solution (0.25 % in tap water, 20 °C): Cross law fitted to all laboratories'
///   data by Escudier et al. (2001), J. Non-Newtonian Fluid Mech. 97, 99–124, Table 3 ("ALL
///   XG"): μ₀ = 11.6 Pa·s, μ∞ = 2.09e-3 Pa·s, λ = 58.7 s, m = 0.675. Density that of water at
///   20 °C (a dilute solution).
/// * Bentonite drilling mud (12 g sodium bentonite in 350 g water, 25 °C): Herschel–Bulkley
///   fit of Amiri et al. (2025), Annual Transactions of the Nordic Rheology Society 33, 95–102,
///   Table 3: τ_y = 1.963 Pa, K = 0.09558 Pa·sⁿ, n = 0.6287. Density 1019 kg/m³ from the mix
///   (bentonite taken at 2.6 g/cm³).
/// * Fresh concrete (flowing concrete): Bingham values of Banfill (2006), "Rheology of fresh
///   cement and concrete", Rheology Reviews 2006, 61–130, Table 2: τ_y = 400 Pa, μ_p = 20 Pa·s.
///   Density 2400 kg/m³, the concrete of Ferraris (1999), J. Res. NIST 104, 461–478, Fig. 23.
pub fn non_newtonian_materials() -> Vec<Material> {
    use crate::rheology::{NonNewtonian, ViscosityLaw};
    let m = |name: &str, density: f64, viscosity: f64, law: ViscosityLaw| Material {
        name: name.into(),
        density,
        viscosity,
        thermal: None,
        sutherland: None,
        vapour_pressure: None,
        non_newtonian: Some(NonNewtonian::new(law)),
        phase_change: None,
        laws: Default::default(),
        provenance: Provenance::User,
    };
    vec![
        m("Blood", 1050.0, 4.71e-3, ViscosityLaw::Carreau { zero_shear: 0.056, infinite_shear: 0.00345, time_constant: 3.313, index: 0.3568 }),
        m("Xanthan gum solution", 998.2, 3.52e-2, ViscosityLaw::Cross { zero_shear: 11.6, infinite_shear: 2.09e-3, time_constant: 58.7, exponent: 0.675 }),
        m("Drilling mud", 1019.0, 3.69e-2, ViscosityLaw::HerschelBulkley { yield_stress: 1.963, consistency: 0.09558, index: 0.6287 }),
        m("Fresh concrete", 2400.0, 24.0, ViscosityLaw::Bingham { yield_stress: 400.0, plastic_viscosity: 20.0 }),
    ]
}

pub fn material(name: &str) -> Option<Material> {
    materials().into_iter().find(|m| m.name.eq_ignore_ascii_case(name))
}

/// The built-in vapour of water (and sea water), the gas of a cavitating physics.
pub const WATER_VAPOUR: &str = "Water vapour";

// ------------------------------------------------------------------ physics

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Time {
    /// Settles to one answer (forces of a car at constant speed).
    #[default]
    Steady,
    /// Follows the flow through time (a drop, a wave, vortex shedding).
    Transient,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Turbulence {
    Laminar,
    /// k-ω SST (Menter 2003): the usual choice for ships, cars and wings; good near walls and
    /// where the flow is about to separate.
    #[default]
    KOmegaSst,
    /// k-ω SST with Menter's γ transition model (2015): boundary layers start laminar and the
    /// model finds where they turn turbulent. For bodies with long laminar runs (models in wind
    /// tunnels, gliders, drones, spheres and cylinders around the drag crisis); needs the first
    /// cell at y+ of about 1.
    KOmegaSstGamma,
    /// k-ω SST with the γ-Reθ transition model of Langtry & Menter (2009): two more equations,
    /// the intermittency and the transition onset Reynolds number, carry the free stream's
    /// empirical onset correlation (turbulence intensity and pressure gradient) into the
    /// boundary layers, and laminar separation bubbles turn turbulent through the
    /// separation-induced intermittency. The model of turbomachinery and airfoil transition
    /// ("Gamma ReTheta" in STAR-CCM+, "Transition SST" in Fluent); needs the first cell at y+ of
    /// about 1.
    KOmegaSstGammaReTheta,
    /// Spalart–Allmaras: one equation, made for wings and attached boundary layers. Cheap and
    /// robust; less reliable once the flow separates.
    SpalartAllmaras,
    /// Realizable k-ε with a two-layer treatment next to walls: robust for internal and
    /// industrial flows; less accurate than SST where the flow separates.
    RealizableKEpsilon,
    /// Standard k-ε (Launder & Spalding 1974, Launder & Sharma's constants) with a two-layer
    /// treatment next to walls: the classic two-equation model, for internal flows, mixing and
    /// heat transfer away from separation. It overproduces turbulence where the flow stagnates
    /// unless its Kato–Launder production is on.
    StandardKEpsilon,
    /// RNG k-ε (Yakhot et al. 1992) with a two-layer treatment next to walls: k-ε from
    /// renormalisation-group theory, whose extra term lowers the eddy viscosity where the flow
    /// is strained fast; better than the standard model in swirl, recirculation and curved flow.
    RngKEpsilon,
    /// The elliptic-blending k-ε model (Billard & Laurence 2012): k-ε resolved to the wall
    /// without damping functions, with two more variables, the wall-normal stress ratio v²/k
    /// and the elliptic blending coefficient, that bring in the blocking of the wall. Made for
    /// near-wall flow, separation and heat transfer at walls; needs the first cell at y+ of
    /// about 1 ("Elliptic Blending K-Epsilon" in STAR-CCM+).
    EllipticBlendingKEpsilon,
    /// Standard k-ω (Wilcox 2006): good in boundary layers and adverse pressure gradients.
    KOmega,
    /// The explicit algebraic Reynolds stress model (EARSM) of Hellsten (2005), a k-ω model
    /// whose stresses are an explicit function of strain and rotation (Wallin & Johansson
    /// 2000): different normal stresses, so the secondary flows in the corners of ducts and at
    /// junctions, and the effects of swirl, rotation and curvature, at the cost of a
    /// two-equation model.
    KOmegaEarsm,
    /// The SSG/LRR-ω Reynolds stress model (Eisfeld, Rumsey & Togiti 2016): transports the six
    /// Reynolds stresses and ω, with no eddy-viscosity assumption. For swirl, strong curvature,
    /// rotation and secondary flows where two-equation models fail; needs the first cell at y+
    /// of about 1 and converges slower. Experimental.
    SsgLrrRsm,
    /// Large-eddy simulation: resolves the big eddies, needs a fine mesh and a transient run.
    /// The subgrid model is in the physics' scale-resolving settings.
    Les,
    /// Detached-eddy simulation (hybrid RANS-LES): a RANS model in attached boundary layers,
    /// LES in separated regions and wakes. Needs a transient run and a mesh fine enough to
    /// resolve the eddies where the flow separates; the formulation (DDES by default) and the
    /// RANS model under it are in the scale-resolving settings.
    Des,
    /// SST-SAS, the scale-adaptive simulation (Menter & Egorov 2010): k-ω SST that resolves
    /// eddies in unsteady separated flow (bluff-body wakes, cavities, jets in crossflow) where
    /// the mesh and the time step allow, and stays RANS in attached boundary layers, with no
    /// switch that depends on the mesh as in DES. Needs a transient run.
    KOmegaSstSas,
    /// No viscosity at all (the Euler equations): shocks and expansions in fast compressible
    /// flow, where friction and boundary layers matter little. Walls are slip walls. The
    /// density-based solver.
    Inviscid,
}

impl Turbulence {
    /// Every option, in picker order.
    pub const ALL: [Turbulence; 16] = [
        Turbulence::Inviscid,
        Turbulence::Laminar,
        Turbulence::KOmegaSst,
        Turbulence::KOmegaSstGamma,
        Turbulence::KOmegaSstGammaReTheta,
        Turbulence::SpalartAllmaras,
        Turbulence::RealizableKEpsilon,
        Turbulence::StandardKEpsilon,
        Turbulence::RngKEpsilon,
        Turbulence::EllipticBlendingKEpsilon,
        Turbulence::KOmega,
        Turbulence::KOmegaEarsm,
        Turbulence::SsgLrrRsm,
        Turbulence::Les,
        Turbulence::Des,
        Turbulence::KOmegaSstSas,
    ];

    /// The name in case files and commands ("k_omega_sst").
    pub fn id(self) -> &'static str {
        match self {
            Turbulence::Laminar => "laminar",
            Turbulence::KOmegaSst => "k_omega_sst",
            Turbulence::KOmegaSstGamma => "k_omega_sst_gamma",
            Turbulence::KOmegaSstGammaReTheta => "k_omega_sst_gamma_re_theta",
            Turbulence::SpalartAllmaras => "spalart_allmaras",
            Turbulence::RealizableKEpsilon => "realizable_k_epsilon",
            Turbulence::StandardKEpsilon => "standard_k_epsilon",
            Turbulence::RngKEpsilon => "rng_k_epsilon",
            Turbulence::EllipticBlendingKEpsilon => "elliptic_blending_k_epsilon",
            Turbulence::KOmega => "k_omega",
            Turbulence::KOmegaEarsm => "k_omega_earsm",
            Turbulence::SsgLrrRsm => "ssg_lrr_rsm",
            Turbulence::Les => "les",
            Turbulence::Des => "des",
            Turbulence::KOmegaSstSas => "k_omega_sst_sas",
            Turbulence::Inviscid => "inviscid",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            Turbulence::Laminar => "Laminar",
            Turbulence::KOmegaSst => "k-ω SST",
            Turbulence::KOmegaSstGamma => "k-ω SST + γ transition",
            Turbulence::KOmegaSstGammaReTheta => "k-ω SST + γ-Reθ transition",
            Turbulence::SpalartAllmaras => "Spalart–Allmaras",
            Turbulence::RealizableKEpsilon => "Realizable k-ε (two-layer)",
            Turbulence::StandardKEpsilon => "Standard k-ε (two-layer)",
            Turbulence::RngKEpsilon => "RNG k-ε (two-layer)",
            Turbulence::EllipticBlendingKEpsilon => "Elliptic-blending k-ε",
            Turbulence::KOmega => "Standard k-ω (Wilcox 2006)",
            Turbulence::KOmegaEarsm => "EARSM k-ω (anisotropic)",
            Turbulence::SsgLrrRsm => "Reynolds stress (SSG/LRR-ω)",
            Turbulence::Les => "LES",
            Turbulence::Des => "DES (hybrid RANS-LES)",
            Turbulence::KOmegaSstSas => "SST-SAS (scale-adaptive)",
            Turbulence::Inviscid => "Inviscid",
        }
    }

    /// A RANS model: the mean flow with a turbulence model, steady or transient.
    pub fn is_rans(self) -> bool {
        matches!(
            self,
            Turbulence::KOmegaSst | Turbulence::KOmegaSstGamma | Turbulence::SpalartAllmaras | Turbulence::RealizableKEpsilon | Turbulence::KOmega
                | Turbulence::StandardKEpsilon
                | Turbulence::RngKEpsilon
                | Turbulence::KOmegaEarsm
                | Turbulence::SsgLrrRsm
                | Turbulence::KOmegaSstGammaReTheta
                | Turbulence::EllipticBlendingKEpsilon
        )
    }

    /// Large-eddy or detached-eddy simulation, or the scale-adaptive simulation: resolves
    /// eddies through time, so the run is transient.
    pub fn is_scale_resolving(self) -> bool {
        matches!(self, Turbulence::Les | Turbulence::Des | Turbulence::KOmegaSstSas)
    }

    /// A model with a wall treatment to choose: the RANS models and DES (whose RANS model
    /// covers the boundary layers). LES aims at the sublayer (y+ ≈ 1) and falls back to the law
    /// of the wall only where the first cell is thicker, with no choice to make.
    pub fn uses_wall_treatment(self) -> bool {
        self.is_rans() || self == Turbulence::Des || self == Turbulence::KOmegaSstSas
    }

    /// A model that predicts laminar boundary layers and their transition: it needs the viscous
    /// sublayer resolved (y+ ≈ 1), so not wall functions.
    pub fn resolves_transition(self) -> bool {
        self == Turbulence::KOmegaSstGamma || self == Turbulence::KOmegaSstGammaReTheta
    }

    /// The variables the finite-volume solver transports for this model, as its fields and
    /// residuals are named; none for laminar and inviscid flow and for LES. DES transports
    /// those of the RANS model under it: k and omega on k-ω SST, its default
    /// ([`Continuum::turbulence_variables`] knows the continuum's).
    pub fn variables(self) -> &'static [&'static str] {
        match self {
            Turbulence::KOmegaSst | Turbulence::KOmega | Turbulence::Des => &["k", "omega"],
            Turbulence::KOmegaSstSas => &["k", "omega"],
            Turbulence::KOmegaEarsm => &["k", "omega"],
            Turbulence::SsgLrrRsm => &["Rxx", "Ryy", "Rzz", "Rxy", "Rxz", "Ryz", "omega"],
            Turbulence::KOmegaSstGamma => &["k", "omega", "intermittency"],
            Turbulence::KOmegaSstGammaReTheta => &["k", "omega", "intermittency", "re_theta_t"],
            Turbulence::SpalartAllmaras => &["nu_tilde"],
            Turbulence::RealizableKEpsilon => &["k", "epsilon"],
            Turbulence::StandardKEpsilon | Turbulence::RngKEpsilon => &["k", "epsilon"],
            Turbulence::EllipticBlendingKEpsilon => &["k", "epsilon", "phi", "elliptic_blending"],
            Turbulence::Laminar | Turbulence::Les | Turbulence::Inviscid => &[],
        }
    }
}

impl std::fmt::Display for Turbulence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.label())
    }
}

/// How the flow right next to walls is modelled ("Wall treatment" in STAR-CCM+, "Near-wall
/// treatment" in Fluent). y+ is the first cell centre's distance from the wall in viscous units.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum WallTreatment {
    /// Works for any first-cell height: resolves the viscous sublayer on fine meshes (y+ near 1)
    /// and blends into the log law on coarser ones ("All y+" in STAR-CCM+, "y+ insensitive" in
    /// Fluent).
    #[default]
    AllYPlus,
    /// Resolves the viscous sublayer; needs the first cell at y+ of about 1 or below ("Low y+").
    LowYPlus,
    /// Wall functions: the first cell sits in the log layer, y+ from 30 to 300. Cheap meshes,
    /// less accurate where the flow separates ("High y+", "Standard wall functions").
    WallFunctions,
}

impl WallTreatment {
    pub const ALL: [WallTreatment; 3] = [WallTreatment::AllYPlus, WallTreatment::LowYPlus, WallTreatment::WallFunctions];

    pub fn id(self) -> &'static str {
        match self {
            WallTreatment::AllYPlus => "all_y_plus",
            WallTreatment::LowYPlus => "low_y_plus",
            WallTreatment::WallFunctions => "wall_functions",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            WallTreatment::AllYPlus => "All y+",
            WallTreatment::LowYPlus => "Low y+",
            WallTreatment::WallFunctions => "Wall functions (high y+)",
        }
    }

    /// The y+ of the first cell centre a mesh should aim for.
    pub fn target_y_plus(self) -> f64 {
        match self {
            WallTreatment::AllYPlus | WallTreatment::LowYPlus => 1.0,
            WallTreatment::WallFunctions => 50.0,
        }
    }

    /// The y+ range of the first cell centre in which the treatment is accurate.
    pub fn y_plus_range(self) -> (f64, f64) {
        match self {
            WallTreatment::AllYPlus => (0.0, 300.0),
            WallTreatment::LowYPlus => (0.0, 2.0),
            WallTreatment::WallFunctions => (30.0, 300.0),
        }
    }
}

/// One fluid, or two separated by a free surface.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Phases {
    Single {
        material: String,
    },
    /// Free surface between a liquid and a gas (volume of fluid).
    FreeSurface {
        liquid: String,
        gas: String,
        /// Not active yet: it does nothing in this version, and the gas is incompressible whether
        /// it is on or off.
        #[serde(default)]
        compressible_gas: bool,
    },
}

/// How a run in time steps through time ("Time-Step" and the "Adaptive Time-Step" model in
/// STAR-CCM+, "Time Advancement: Fixed / Adaptive" in Fluent).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum TimeStepping {
    /// The same time step all through: [`Continuum::time_step`], yours, or the one the run
    /// picks from the Courant number on the mesh.
    Fixed,
    /// The time step follows the flow: after every step it is scaled so that the largest and
    /// the mean Courant number come to their targets, growing at most `max_change_factor`
    /// times a step (it shrinks at once), within `min_dt` and `max_dt` (s; 0: no limit). It
    /// starts from [`Continuum::time_step`]. The thin cells along walls do not count, since the
    /// flow goes along them. A free-surface run counts every cell; it takes the largest Courant
    /// number, the largest time step (keeping its own 0.01 s without one) and the change
    /// factor; its free-surface Courant limit stays 0.25 (with `max_alpha_substeps` above 1 it applies to each α sub-step).
    Adaptive {
        #[serde(default = "TimeStepping::default_mean_courant")]
        target_mean_courant: f64,
        #[serde(default = "TimeStepping::default_max_courant")]
        target_max_courant: f64,
        #[serde(default)]
        min_dt: f64,
        #[serde(default)]
        max_dt: f64,
        #[serde(default = "TimeStepping::default_change_factor")]
        max_change_factor: f64,
        /// A free-surface run may move the phase fraction in up to this many sub-steps of one
        /// flow step ("implicit multi-step VOF" in STAR-CCM+): the flow step then follows the
        /// flow Courant number and the free-surface Courant limit is met per sub-step. 1: no
        /// sub-stepping, the free-surface Courant limit sets the step.
        #[serde(default = "TimeStepping::default_alpha_substeps")]
        max_alpha_substeps: usize,
    },
}

impl TimeStepping {
    /// The Courant number of the automatic fixed time step, on the cell smallest along the
    /// flow at the inflow speed (the thin cells along walls aside).
    pub const COURANT: f64 = 1.0;

    fn default_mean_courant() -> f64 {
        0.5
    }

    fn default_max_courant() -> f64 {
        2.0
    }

    fn default_change_factor() -> f64 {
        1.2
    }

    fn default_alpha_substeps() -> usize {
        1
    }

    /// Adaptive time steps with FluidCraft's targets: mean Courant number 0.5, largest 2,
    /// growing at most 1.2 times a step, no limits on the step.
    pub fn adaptive() -> TimeStepping {
        TimeStepping::Adaptive {
            target_mean_courant: Self::default_mean_courant(),
            target_max_courant: Self::default_max_courant(),
            min_dt: 0.0,
            max_dt: 0.0,
            max_change_factor: Self::default_change_factor(),
            max_alpha_substeps: Self::default_alpha_substeps(),
        }
    }

    /// What a free-surface run does on its own: its flow Courant number at most 0.5, steps up
    /// to 0.01 s, growing at most 1.2 times a step.
    pub fn free_surface() -> TimeStepping {
        TimeStepping::Adaptive { target_mean_courant: 0.5, target_max_courant: 0.5, min_dt: 0.0, max_dt: 0.01, max_change_factor: 1.2, max_alpha_substeps: 1 }
    }

    pub fn is_adaptive(&self) -> bool {
        matches!(self, TimeStepping::Adaptive { .. })
    }

    /// The step after one of `dt` (s) whose largest and mean Courant numbers were `max` and
    /// `mean`: `dt` itself when fixed; scaled to the targets when adaptive.
    pub fn next(&self, dt: f64, max: f64, mean: f64) -> f64 {
        let TimeStepping::Adaptive { target_mean_courant, target_max_courant, min_dt, max_dt, max_change_factor, .. } = *self else {
            return dt;
        };
        let mut f = f64::INFINITY;
        if max > 0.0 {
            f = f.min(target_max_courant / max);
        }
        if mean > 0.0 {
            f = f.min(target_mean_courant / mean);
        }
        // grows at most by the factor (also when nothing flows yet); shrinks at once
        let mut next = dt * f.min(max_change_factor.max(1.0));
        if max_dt > 0.0 {
            next = next.min(max_dt);
        }
        if min_dt > 0.0 {
            next = next.max(min_dt);
        }
        next
    }
}

impl std::fmt::Display for TimeStepping {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            TimeStepping::Fixed => f.write_str("fixed"),
            TimeStepping::Adaptive { target_mean_courant, target_max_courant, .. } => {
                write!(f, "adaptive (Courant number ≤ {target_max_courant}, mean ≤ {target_mean_courant})")
            }
        }
    }
}

/// How a finite-volume flow field starts from the initial conditions, before the first
/// iteration ("Start from" under Initial conditions).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum FlowStart {
    /// The starting velocity made divergence-free and tangent to the walls (potential flow
    /// around the parts), the pressure left alone: Fluent's hybrid initialization does the like.
    #[default]
    PotentialFlow,
    /// The starting velocity as it is, everywhere.
    #[serde(alias = "uniform")]
    UniformVelocity,
}

impl FlowStart {
    pub const ALL: [FlowStart; 2] = [FlowStart::PotentialFlow, FlowStart::UniformVelocity];

    /// The word `value.set` takes.
    pub fn id(self) -> &'static str {
        match self {
            FlowStart::PotentialFlow => "potential_flow",
            FlowStart::UniformVelocity => "uniform_velocity",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            FlowStart::PotentialFlow => "Potential flow",
            FlowStart::UniformVelocity => "Uniform velocity",
        }
    }
}

impl std::fmt::Display for FlowStart {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.label().to_lowercase())
    }
}

/// How the fluid starts.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Initial {
    /// Uniform velocity everywhere (m/s).
    Uniform { velocity: [f64; 3] },
    /// Liquid below `level` (m, along gravity), at rest, with hydrostatic pressure.
    CalmWater { level: f64 },
    /// The inflow everywhere: the velocity the region's first inlet brings in, its speed along
    /// its direction (a wind profile's speed at each height); at rest without an inlet ("From
    /// the inlets"; Fluent's standard initialization computed from an inlet).
    FromInlets,
    /// The velocity's X, Y and Z components as expressions of the position `x`, `y`, `z` (m),
    /// with units: `10 m/s * z / 2 m` is 10 m/s at z = 2 m; a plain number is taken in m/s
    /// ([`crate::initial`]; a field function in STAR-CCM+, a patch with an expression in Fluent).
    Field { velocity: [String; 3] },
}

/// The turbulence a flow starts with, of its starting speed ("Turbulence Specification:
/// Intensity + Viscosity Ratio" of STAR-CCM+'s initial conditions; Fluent's initial k and ω
/// follow from them).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StartTurbulence {
    /// Turbulence intensity u′/U (0.01 = 1 %).
    pub intensity: f64,
    /// Eddy viscosity over the fluid's own viscosity, ν_t/ν.
    pub viscosity_ratio: f64,
}

impl StartTurbulence {
    /// Err: what is wrong with the values.
    pub fn check(&self) -> Result<(), String> {
        if !(self.intensity >= 0.0 && self.intensity.is_finite()) {
            return Err(format!("the initial turbulence intensity must be zero or above, not {}", self.intensity));
        }
        if !(self.viscosity_ratio > 0.0 && self.viscosity_ratio.is_finite()) {
            return Err(format!("the initial turbulent viscosity ratio must be above zero, not {}", self.viscosity_ratio));
        }
        Ok(())
    }
}

/// How the density follows pressure and temperature ("Equation of state" in STAR-CCM+, the
/// material's "Density" in Fluent).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum EquationOfState {
    /// The material's density everywhere: incompressible flow, right up to about Mach 0.3.
    #[default]
    ConstantDensity,
    /// An ideal gas, p = ρ R T with R = R_u / M and the material's specific heat c_p:
    /// compressible flow. It needs heat (the energy equation), which is switched on with it.
    /// The density-based solver runs it at any speed, shocks included; the pressure-based
    /// solver runs it from Mach 0 to about 0.8, without shock capturing.
    IdealGas {
        /// Molar mass, kg/mol (dry air 0.028 964 7).
        #[serde(default = "EquationOfState::air_molar_mass")]
        molar_mass: f64,
        /// The absolute pressure that the pressures of boundaries and of the "Pressure" field
        /// are relative to, Pa ("Reference pressure"; sea-level air 101 325).
        #[serde(default = "EquationOfState::sea_level_pressure")]
        reference_pressure: f64,
    },
}

impl EquationOfState {
    /// Molar mass of dry air, kg/mol (ISO 2533 standard atmosphere).
    pub const AIR_MOLAR_MASS: f64 = 0.028_964_7;
    /// Sea-level pressure of the standard atmosphere, Pa.
    pub const SEA_LEVEL_PRESSURE: f64 = 101_325.0;

    fn air_molar_mass() -> f64 {
        Self::AIR_MOLAR_MASS
    }

    fn sea_level_pressure() -> f64 {
        Self::SEA_LEVEL_PRESSURE
    }

    /// Air as an ideal gas, with pressures relative to sea level.
    pub fn air() -> EquationOfState {
        EquationOfState::IdealGas { molar_mass: Self::AIR_MOLAR_MASS, reference_pressure: Self::SEA_LEVEL_PRESSURE }
    }

    pub fn is_constant_density(&self) -> bool {
        matches!(self, EquationOfState::ConstantDensity)
    }

    pub fn id(&self) -> &'static str {
        match self {
            EquationOfState::ConstantDensity => "constant_density",
            EquationOfState::IdealGas { .. } => "ideal_gas",
        }
    }

    /// The absolute pressure that gauge pressures are relative to, Pa (0 with constant density,
    /// where only differences of pressure matter).
    pub fn reference_pressure(&self) -> f64 {
        match self {
            EquationOfState::ConstantDensity => 0.0,
            EquationOfState::IdealGas { reference_pressure, .. } => *reference_pressure,
        }
    }

    /// The ideal gas of `material`: R = R_u / M from the molar mass, and γ = c_p / (c_p − R)
    /// from the material's specific heat (air: γ = 1.4). `None` with constant density; an error
    /// says what is missing or wrong.
    pub fn gas(&self, material: &Material) -> Option<Result<crate::gas::IdealGas, String>> {
        let EquationOfState::IdealGas { molar_mass, .. } = *self else {
            return None;
        };
        if !molar_mass.is_finite() || molar_mass <= 0.0 {
            return Some(Err("the molar mass of the ideal gas must be above zero".into()));
        }
        let r = crate::gas::R_UNIVERSAL / molar_mass;
        let Some(cp) = material.thermal.map(|t| t.specific_heat) else {
            return Some(Err(format!("the ideal gas takes its specific heat c_p from the material, and {} has none", material.name)));
        };
        if !cp.is_finite() || cp <= r {
            return Some(Err(format!("the specific heat of {} ({cp} J/(kg·K)) must be above the gas constant R = {r:.1} J/(kg·K)", material.name)));
        }
        Some(Ok(crate::gas::IdealGas { gamma: cp / (cp - r), gas_constant: r }))
    }
}

/// The physics of a region ("Physics continuum" in STAR-CCM+, "Models" in Fluent).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Continuum {
    pub name: String,
    pub phases: Phases,
    pub time: Time,
    /// The turbulence model the run uses.
    pub turbulence: Turbulence,
    /// Why `turbulence` is what it is: picked by FluidCraft from the flow regime
    /// ([`crate::regime`]: laminar, transition model or fully turbulent, from the Reynolds number
    /// and the inflow's turbulence), or by you, which locks it. [`Continuum::refresh_turbulence`]
    /// keeps the two in step; `None` in files from before the automatic choice.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence_choice: Option<Resolved<Turbulence>>,
    /// How RANS models treat the flow next to walls.
    #[serde(default)]
    pub wall_treatment: WallTreatment,
    /// Gravity vector, m/s²; None for no gravity.
    pub gravity: Option<[f64; 3]>,
    pub initial: Initial,
    /// The gauge pressure the flow starts at, Pa, relative to the reference pressure as the
    /// outlets' pressures are; 0 by default ("Initial Conditions > Pressure" in STAR-CCM+,
    /// "Gauge Pressure" of Fluent's initial values). Written also when 0, so an expression can
    /// be bound to it (ƒx).
    #[serde(default)]
    pub initial_pressure: f64,
    /// The turbulence the flow starts with; None: the first inlet's (with no inlet 1 % and
    /// ν_t/ν = 10), as before.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_turbulence: Option<StartTurbulence>,
    /// How a finite-volume run's flow starts from the initial conditions: potential flow, or
    /// the starting velocity as it is. Automatic: potential flow for steady runs, the starting
    /// velocity in time ([`Continuum::auto_start`]); files from before get the automatic one.
    #[serde(default = "Continuum::potential_start")]
    pub start: Resolved<FlowStart>,
    /// Time step of a transient run, s (the first one when [`Continuum::time_stepping`] is
    /// adaptive). Automatic by default: a finite-volume run picks it from the Courant number on
    /// its mesh and records the rule and inputs here.
    #[serde(default = "Continuum::auto_time_step")]
    pub time_step: Resolved<f64>,
    /// Fixed or adaptive (Courant-based) time steps. Automatic: fixed, and adaptive with a
    /// free surface.
    #[serde(default = "Continuum::fixed_time_stepping")]
    pub time_stepping: Resolved<TimeStepping>,
    /// Waves on the free surface ("VOF waves"); None: calm water. They come in through wave
    /// inlet boundaries and fill the domain from the start.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub waves: Option<Waves>,
    /// Heat: the energy equation, with or without buoyancy (None: isothermal flow).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy: Option<Energy>,
    /// Scalars the flow carries (gas, smoke, dye).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub scalars: Vec<PassiveScalar>,
    /// How the density follows pressure and temperature: constant (incompressible flow) or an
    /// ideal gas (compressible flow: shocks with the density-based solver, subsonic flow to about
    /// Mach 0.8 with the pressure-based one).
    #[serde(default, skip_serializing_if = "EquationOfState::is_constant_density")]
    pub equation_of_state: EquationOfState,
    /// The absolute pressure that every pressure of this physics (boundaries, initial pressure,
    /// the Pressure field) is measured from, Pa: "Reference Pressure" of STAR-CCM+, "Operating
    /// Pressure" of Fluent. Automatic: the standard atmosphere, 101 325 Pa. An ideal gas uses it
    /// as its reference ([`EquationOfState::IdealGas`] keeps the same value); absolute pressure =
    /// gauge pressure + this.
    #[serde(default = "Continuum::auto_reference_pressure")]
    pub reference_pressure: Resolved<f64>,
    /// LES subgrid model, DES formulation and time statistics (None: the defaults, WALE, SST
    /// DDES and statistics for LES and DES).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale_resolving: Option<ScaleResolving>,
    /// Lagrangian particles (droplets, dust, sand, bubbles) carried by this physics' flow
    /// (None: no particles). Injectors release them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub particles: Option<crate::particles::ParticleModel>,
    /// Cavitation: the liquid boils where its pressure falls below its vapour pressure, and the
    /// gas of the phases is its vapour (None: nothing changes phase).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cavitation: Option<Cavitation>,
    /// More fluids between the liquid and the gas of the free surface: oil on water under air
    /// (None: the two fluids of the phases).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub multiphase: Option<Multiphase>,
    /// How the density varies in the pressure-based solver: constant, Boussinesq (only in the
    /// gravity term), or from temperature and composition at low Mach number.
    #[serde(default, skip_serializing_if = "DensityModel::is_constant")]
    pub density: DensityModel,
    /// Gases that mix (species transport): the carrier and the others (None: one fluid).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species: Option<Species>,
    /// Curvature correction of the RANS model (k-ω SST, Spalart–Allmaras): its production
    /// follows the rotation and curvature of the streamlines (None: off). See
    /// [`crate::curvature`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curvature_correction: Option<crate::curvature::CurvatureCorrection>,
    /// The quadratic constitutive relation (QCR) on the Reynolds stresses of Spalart–Allmaras
    /// and k-ω SST: corner and junction flows get their secondary flows (None: off, the linear
    /// relation). See [`crate::turbulence_options`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub qcr: Option<crate::turbulence_options::Qcr>,
    /// Kato–Launder production of the standard and RNG k-ε models: from strain times vorticity,
    /// so that no turbulence builds up where the flow stagnates (false: from the strain alone).
    /// See [`crate::turbulence_options`].
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub kato_launder: bool,
    /// Fires: sources of heat and smoke with a heat release rate you give ([`crate::fire`]).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub fires: Vec<crate::fire::Fire>,
    /// Ventilation and indoor-climate results: age of air, comfort, humidity
    /// ([`crate::ventilation`]; None: not worked out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ventilation: Option<crate::ventilation::Ventilation>,
    /// Broadband noise sources: acoustic power estimates from the steady RANS turbulence
    /// ([`crate::broadband`]; None: not worked out).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub broadband_noise: Option<crate::broadband::BroadbandNoise>,
    /// The sun's heat on the walls: where the sun is, how strong it shines, the shadows of the
    /// model's walls ([`crate::solar`]; None: no sun).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solar: Option<crate::solar::SolarLoad>,
    /// A dispersed phase carried with a slip velocity: the mixture (drift-flux) model of
    /// bubbles, sediment, droplets or dust (None: one fluid).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mixture: Option<crate::mixture::Mixture>,
    /// Surface tension of the free surface (None: none). Each wall boundary has its contact
    /// angle ([`Boundary::contact_angle`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_tension: Option<SurfaceTension>,
    /// Evaporation and condensation at the free surface (Lee model): the gas is the liquid's
    /// vapour, and liquid evaporates where the mixture is above the saturation temperature
    /// (None: nothing changes phase). Needs heat. See [`crate::evaporation`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub evaporation: Option<crate::evaporation::Evaporation>,
    /// A thin liquid film on chosen walls, fed at its edges and by spray droplets (None: no
    /// film). See [`crate::film`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub film: Option<crate::film::LiquidFilm>,
    /// Eulerian multiphase, the two-fluid model: a dispersed phase of bubbles, drops or
    /// particles with a velocity and a volume fraction of its own, sharing the pressure (None:
    /// one fluid). See [`crate::eulerian`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eulerian: Option<crate::eulerian::Eulerian>,
    /// Options of the turbulence model in free-surface (VOF) runs: turbulence damping at the
    /// interface (None: none; the model the physics picks runs either way). A file with an `on`
    /// field from an earlier version loads, the field is ignored. See [`crate::free_surface_turbulence`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub free_surface_turbulence: Option<crate::free_surface_turbulence::FreeSurfaceTurbulence>,
    /// The full viscous stress at the interface (the free surface): the momentum equation takes the transposed
    /// part ∇·(μ (∇u)ᵀ) of the viscous stress too, which matters where the viscosity jumps (the
    /// interface) and waves are damped by a viscous liquid (false: the Laplacian ∇·(μ ∇u)
    /// alone, which is right in each fluid but halves the damping of waves). A file from an
    /// earlier version has it off. See [`crate::viscous_stress`].
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub full_viscous_stress: bool,
    #[serde(default)]
    pub provenance: Provenance,
}

/// How waves start in the domain.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum WaveStart {
    /// The whole domain starts with the waves already in it (no wait for them to cross).
    #[default]
    Waves,
    /// Calm water; the waves come in through the wave inlets.
    Calm,
}

/// Waves on the free surface ("VOF waves" in STAR-CCM+, "Open channel wave BC" in Fluent).
/// The still water level is the calm-water level of the start.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Waves {
    /// The wave: regular (height, period, theory) or an irregular sea from a spectrum.
    pub wave: fluidcraft_waves::WaveSpec,
    /// Horizontal direction the waves travel.
    #[serde(default = "Waves::default_heading")]
    pub heading: [f64; 3],
    /// Water depth below the still water level, m. None: from the mesh (the still water level
    /// down to the lowest point of the domain).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depth: Option<f64>,
    /// A point where the wave phase is zero at t = 0 (a crest there for a regular wave).
    #[serde(default)]
    pub origin: [f64; 3],
    /// Time over which the waves grow from calm water, s.
    #[serde(default = "Waves::default_ramp")]
    pub ramp: Resolved<f64>,
    #[serde(default)]
    pub start: WaveStart,
}

impl Waves {
    pub fn default_heading() -> [f64; 3] {
        [1.0, 0.0, 0.0]
    }

    fn default_ramp() -> Resolved<f64> {
        Resolved::auto(0.0, "waves.ramp", "not known until the wave period is", vec![])
    }

    /// Regular waves along +x with the automatic theory.
    pub fn regular(height: f64, period: f64) -> Waves {
        let mut w = Waves {
            wave: fluidcraft_waves::WaveSpec::Regular { height, period, theory: None, current: Default::default() },
            heading: Waves::default_heading(),
            depth: None,
            origin: [0.0; 3],
            ramp: Waves::default_ramp(),
            start: WaveStart::default(),
        };
        w.refresh();
        w
    }

    /// Typical (regular: the) period of the waves, s.
    pub fn period(&self) -> f64 {
        match &self.wave {
            fluidcraft_waves::WaveSpec::Regular { period, .. } => *period,
            fluidcraft_waves::WaveSpec::Irregular(s) => 2.0 * std::f64::consts::PI / s.spectrum.peak(),
        }
    }

    /// Typical (regular: the) height of the waves, m.
    pub fn height(&self) -> f64 {
        match &self.wave {
            fluidcraft_waves::WaveSpec::Regular { height, .. } => *height,
            fluidcraft_waves::WaveSpec::Irregular(s) => s.spectrum.hs(),
        }
    }

    /// Wave length of the (peak) period in water of `depth` (None: deep water), m.
    pub fn wave_length(&self, depth: Option<f64>, g: f64) -> f64 {
        let w = 2.0 * std::f64::consts::PI / self.period();
        let d = depth.or(self.depth).unwrap_or(1e4);
        2.0 * std::f64::consts::PI / fluidcraft_waves::linear_wave_number(w, d, 0.0, g)
    }

    /// Bring the automatic values up to date.
    pub fn refresh(&mut self) {
        let t = self.period();
        self.ramp.refresh(Resolved::auto(
            if self.start == WaveStart::Waves { 0.0 } else { 2.0 * t },
            "waves.ramp",
            if self.start == WaveStart::Waves { "the domain starts with the waves in it: no ramp needed" } else { "two wave periods: the waves grow smoothly from calm water" },
            vec![Input::new("wave period", format!("{t:.3} s"))],
        ));
    }
}

impl Continuum {
    /// Potential flow, the automatic start of a steady run.
    pub fn potential_start() -> Resolved<FlowStart> {
        Resolved::auto(
            FlowStart::PotentialFlow,
            "init.start",
            "a steady run starts from potential flow: the starting velocity made divergence-free and tangent to the walls, so that the first pressure correction does not take the whole mismatch of a uniform start around the parts",
            vec![],
        )
    }

    /// How the flow starts when you do not choose: potential flow for a steady run, the starting
    /// velocity as it is for a run in time (its first time steps develop the flow) and with a
    /// free surface.
    pub fn auto_start(&self) -> Resolved<FlowStart> {
        if self.time == Time::Steady && !self.free_surface() {
            Continuum::potential_start()
        } else {
            Continuum::uniform_start()
        }
    }

    /// The starting velocity as it is, the automatic start of a run in time.
    pub fn uniform_start() -> Resolved<FlowStart> {
        Resolved::auto(
            FlowStart::UniformVelocity,
            "init.start",
            "a run in time starts from the starting velocity as it is: its first time steps develop the flow around the parts",
            vec![],
        )
    }

    /// How the flow starts: yours, or the automatic choice.
    pub fn flow_start(&self) -> FlowStart {
        if self.start.locked {
            self.start.value
        } else {
            self.auto_start().value
        }
    }

    /// The reference pressure when you do not set one: sea-level atmosphere.
    pub fn auto_reference_pressure() -> Resolved<f64> {
        Resolved::auto(
            EquationOfState::SEA_LEVEL_PRESSURE,
            "reference.pressure",
            "the standard atmosphere at sea level (ISO 2533); the pressures you enter and read are gauge pressures, relative to it, and an ideal gas adds it to get the absolute pressure",
            vec![],
        )
    }

    /// Make the ideal-gas reference pressure and [`Continuum::reference_pressure`] one value. A
    /// file from before the physics had its own reference pressure carries it in the ideal gas:
    /// that value is kept, as one you set.
    pub fn sync_reference_pressure(&mut self) {
        if let EquationOfState::IdealGas { reference_pressure, .. } = &mut self.equation_of_state {
            if !self.reference_pressure.locked && self.reference_pressure.is_auto() && *reference_pressure != EquationOfState::SEA_LEVEL_PRESSURE {
                self.reference_pressure.set(*reference_pressure);
            }
            *reference_pressure = self.reference_pressure.value;
        }
        // reset to automatic: unlocked values go back to the standard atmosphere
        if !self.reference_pressure.locked && !self.reference_pressure.is_auto() {
            self.reference_pressure = Continuum::auto_reference_pressure();
            if let EquationOfState::IdealGas { reference_pressure, .. } = &mut self.equation_of_state {
                *reference_pressure = self.reference_pressure.value;
            }
        }
    }

    /// The time step before a run has chosen one (0 = not chosen yet).
    pub fn auto_time_step() -> Resolved<f64> {
        Resolved::auto(
            0.0,
            "dt.auto",
            "chosen by the run from its mesh: Courant number 1 on the cell smallest along the flow at the inflow speed, the thin cells along walls aside (a free surface: its Courant limits, 0.5 in the flow and 0.25 at the surface), and with far-field noise 20 time steps a period of its highest frequency or shorter",
            vec![],
        )
    }

    /// Fixed time steps, the automatic choice without a free surface.
    pub fn fixed_time_stepping() -> Resolved<TimeStepping> {
        Resolved::auto(TimeStepping::Fixed, "dt.stepping", "one time step all through; choose adaptive to let it follow the Courant number", vec![])
    }

    /// Fixed or adaptive time steps as a run takes them: yours, or the automatic choice.
    pub fn stepping(&self) -> TimeStepping {
        if self.time_stepping.locked {
            self.time_stepping.value
        } else {
            self.auto_time_stepping().value
        }
    }

    /// Whether a run's time step changes from step to step: adaptive time steps, except that a
    /// time step you set fixes the steps unless you chose adaptive ones yourself.
    pub fn time_step_varies(&self) -> bool {
        let yours = self.time_step.locked && self.time_step.value > 0.0;
        self.time == Time::Transient && self.stepping().is_adaptive() && (self.time_stepping.locked || !yours)
    }

    /// How this physics steps through time when you do not choose: fixed time steps, or the
    /// free surface's adaptive ones.
    pub fn auto_time_stepping(&self) -> Resolved<TimeStepping> {
        if self.free_surface() {
            Continuum::free_surface_time_stepping()
        } else {
            Continuum::fixed_time_stepping()
        }
    }

    /// A free surface's own adaptive time steps, the automatic choice with one.
    pub fn free_surface_time_stepping() -> Resolved<TimeStepping> {
        Resolved::auto(
            TimeStepping::free_surface(),
            "dt.stepping",
            "a free surface's time step follows its Courant numbers (0.5 in the flow, 0.25 at the surface), up to 0.01 s, growing at most 1.2 times a step",
            vec![],
        )
    }

    /// Pick the turbulence model yourself: it is locked against the automatic choice.
    pub fn pick_turbulence(&mut self, t: Turbulence) {
        self.turbulence = t;
        self.turbulence_choice = Some(Resolved::user(t));
    }

    /// The variables the finite-volume solver transports for the turbulence model
    /// ([`Turbulence::variables`]), DES's from the RANS model under it.
    pub fn turbulence_variables(&self) -> &'static [&'static str] {
        match (self.turbulence, &self.scale_resolving) {
            (Turbulence::Des, Some(s)) if s.des_base == DesBase::SpalartAllmaras => Turbulence::SpalartAllmaras.variables(),
            (t, _) => t.variables(),
        }
    }

    /// Hand the turbulence model to the automatic choice; `t` runs until the next refresh.
    pub fn auto_turbulence(&mut self, t: Turbulence) {
        self.turbulence = t;
        self.turbulence_choice = Some(Resolved::auto(t, crate::regime::RULE, "not chosen yet: the Reynolds number is not known until a part is loaded", vec![]));
    }

    /// Bring the turbulence model in step with its choice. A locked choice (yours) is the model;
    /// an automatic one follows the flow regime for the Reynolds number `re` (U L / ν on the
    /// body's length along the flow; `None` while it is not known) and the inflow's turbulence
    /// `intensity`, and whether a wall in it is `rough`. A file from before the automatic choice keeps
    /// a model you picked, and lets FluidCraft choose when it has the default (k-ω SST). Returns true
    /// when the model changed.
    pub fn refresh_turbulence(&mut self, re: Option<f64>, intensity: f64, rough: bool) -> bool {
        self.follow_turbulence(re.filter(|r| r.is_finite() && *r > 0.0).map(|re| crate::regime::auto_turbulence(re, intensity, rough)))
    }

    /// [`Continuum::refresh_turbulence`] with the automatic choice made (`None`: it cannot be made
    /// now, and an automatic model stays as it is).
    pub fn follow_turbulence(&mut self, auto: Option<Resolved<Turbulence>>) -> bool {
        let before = self.turbulence;
        let t = self.turbulence;
        let choice = self.turbulence_choice.get_or_insert_with(|| {
            if t == Turbulence::KOmegaSst {
                Resolved::auto(t, crate::regime::RULE, "not chosen yet: the Reynolds number is not known until a part is loaded", vec![])
            } else {
                Resolved::user(t)
            }
        });
        if !choice.locked {
            if let Some(mut auto) = auto {
                if let crate::resolved::Source::Auto { inputs, .. } = &mut auto.source {
                    for i in inputs.iter_mut() {
                        i.node = Some(NodePath::new(&["physics", &self.name]));
                    }
                }
                *choice = auto;
            }
        }
        self.turbulence = choice.value;
        self.turbulence != before
    }

    /// The y+ of the first cell centre next to walls that a mesh for this physics should aim
    /// for: about 1 unless a RANS model uses wall functions.
    pub fn target_y_plus(&self) -> f64 {
        if self.turbulence.uses_wall_treatment() && !self.turbulence.resolves_transition() && self.turbulence != Turbulence::EllipticBlendingKEpsilon {
            self.wall_treatment.target_y_plus()
        } else {
            1.0
        }
    }

    /// Whether the first cell must stay at y+ of about 1, with no fall-back to wall functions:
    /// the transition model (it resolves the laminar boundary layer), the elliptic-blending k-ε
    /// model (it has no wall law) and the low-y+ treatment.
    pub fn resolves_wall(&self) -> bool {
        self.turbulence.resolves_transition()
            || self.turbulence == Turbulence::EllipticBlendingKEpsilon
            || (self.turbulence.is_rans() && self.wall_treatment == WallTreatment::LowYPlus)
    }
}

/// Something a dependency rule changed, with the reason in plain words.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Change {
    pub field: String,
    pub value: String,
    pub reason: String,
}

/// One option of a physics setting, and whether it can be picked now.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Choice {
    pub field: String,
    pub value: String,
    pub allowed: bool,
    /// Why not, when not allowed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub why_not: Option<String>,
}

pub const STANDARD_GRAVITY: [f64; 3] = [0.0, 0.0, -9.80665];

impl Continuum {
    pub fn free_surface(&self) -> bool {
        matches!(self.phases, Phases::FreeSurface { .. })
    }

    /// Apply the dependency rules. `moving_bodies` is true when a body in a region with this
    /// physics is free to move. Returns what changed.
    pub fn resolve(&mut self, moving_bodies: bool) -> Vec<Change> {
        let mut c = vec![];
        if self.cavitation.is_some() {
            if let Phases::Single { material } = &self.phases {
                let liquid = material.clone();
                self.phases = Phases::FreeSurface { liquid: liquid.clone(), gas: WATER_VAPOUR.into(), compressible_gas: false };
                c.push(Change {
                    field: "phases".into(),
                    value: format!("{liquid} and {WATER_VAPOUR}"),
                    reason: "cavitation turns the liquid into its vapour, so the run carries both".into(),
                });
            }
        }
        // with surface tension a free surface holds together without gravity (a droplet in
        // weightlessness), so gravity may stay off
        if self.free_surface() && self.gravity.is_none() && self.cavitation.is_none() && self.surface_tension.is_none() {
            self.gravity = Some(STANDARD_GRAVITY);
            c.push(Change { field: "gravity".into(), value: "9.81 m/s² down".into(), reason: "a free surface needs gravity to stay level".into() });
        }
        if !self.equation_of_state.is_constant_density() && self.energy.is_none() {
            self.energy = Some(Energy::at(Energy::STANDARD_TEMPERATURE));
            c.push(Change {
                field: "energy".into(),
                value: format!("on, {}", In(Energy::STANDARD_TEMPERATURE, "K")),
                reason: "the density of an ideal gas follows its temperature, so the run solves for it".into(),
            });
        }
        if matches!(self.density, DensityModel::Polynomial { .. }) && self.energy.is_none() {
            self.energy = Some(Energy::at(Energy::STANDARD_TEMPERATURE));
            c.push(Change {
                field: "energy".into(),
                value: format!("on, {}", In(Energy::STANDARD_TEMPERATURE, "K")),
                reason: "the density polynomial follows the temperature, so the run solves for it".into(),
            });
        }
        if self.time == Time::Steady {
            let why = if self.cavitation.is_some() {
                Some("cavities grow, break off and collapse, so the run follows them through time")
            } else if self.free_surface() {
                Some("a free surface moves, so the run follows it through time")
            } else if moving_bodies {
                Some("a body that is free to move needs a run through time")
            } else if self.turbulence == Turbulence::Les {
                Some("large-eddy simulation resolves eddies through time")
            } else if self.turbulence == Turbulence::Des {
                Some("detached-eddy simulation resolves eddies through time")
            } else if self.turbulence == Turbulence::KOmegaSstSas {
                Some("the scale-adaptive simulation resolves eddies through time")
            } else {
                None
            };
            if let Some(r) = why {
                self.time = Time::Transient;
                c.push(Change { field: "time".into(), value: "transient".into(), reason: r.into() });
            }
        }
        if self.turbulence.resolves_transition() && self.wall_treatment == WallTreatment::WallFunctions {
            self.wall_treatment = WallTreatment::AllYPlus;
            c.push(Change {
                field: "wall_treatment".into(),
                value: WallTreatment::AllYPlus.id().into(),
                reason: "the transition model resolves the laminar boundary layer, which wall functions skip".into(),
            });
        }
        if self.turbulence == Turbulence::EllipticBlendingKEpsilon && self.wall_treatment != WallTreatment::LowYPlus {
            self.wall_treatment = WallTreatment::LowYPlus;
            c.push(Change {
                field: "wall_treatment".into(),
                value: WallTreatment::LowYPlus.id().into(),
                reason: "the elliptic-blending k-ε model resolves the viscous sublayer: it has no wall law".into(),
            });
        }
        // a fire brings heat, the ideal-gas density and gravity
        c.extend(crate::fire::resolve(self));
        // reactions bring heat, the ideal-gas density and their rate model
        c.extend(crate::combustion::resolve(self));
        // the gases' automatic diffusivities, at the run's temperature and pressure
        let t = self.energy.as_ref().map_or(Energy::STANDARD_TEMPERATURE, |e| e.reference());
        let p = match self.density {
            DensityModel::IdealGas { reference_pressure } => reference_pressure,
            _ => crate::species::STANDARD_PRESSURE,
        };
        if let Some(sp) = self.species.as_mut() {
            sp.refresh(t, p);
        }
        c
    }

    /// Every option of the physics picker, with whether it is allowed now.
    pub fn choices(&self, moving_bodies: bool) -> Vec<Choice> {
        let mut v = vec![];
        let mut add = |field: &str, value: &str, why_not: Option<&str>| {
            v.push(Choice { field: field.into(), value: value.into(), allowed: why_not.is_none(), why_not: why_not.map(str::to_string) })
        };
        let steady_block = if self.cavitation.is_some() {
            Some("cavitation needs a transient run")
        } else if self.free_surface() {
            Some("a free surface needs a transient run")
        } else if moving_bodies {
            Some("a moving body needs a transient run")
        } else if self.turbulence == Turbulence::Les {
            Some("LES needs a transient run")
        } else if self.turbulence == Turbulence::Des {
            Some("DES needs a transient run")
        } else if self.turbulence == Turbulence::KOmegaSstSas {
            Some("SST-SAS needs a transient run")
        } else {
            None
        };
        add("time", "steady", steady_block);
        add("time", "transient", None);
        // picking LES switches the run to transient (see resolve), so it is allowed unless the
        // free-surface solver does not run the model
        for t in Turbulence::ALL {
            let free_surface = (self.free_surface() && !crate::turbulence_options::free_surface_turbulence_supported(t)).then_some("the free-surface solver does not run this model (it runs laminar flow, k-ω SST, Spalart–Allmaras, the k-ε and k-ω models, LES, DES and SST-SAS)");
            add("turbulence", t.id(), free_surface);
        }
        let no_wall_model = (!self.turbulence.uses_wall_treatment()).then_some("only RANS models (k-ω SST, Spalart–Allmaras, k-ε, k-ω) and DES use a wall treatment");
        for w in WallTreatment::ALL {
            let transition = (self.turbulence.resolves_transition() && w == WallTreatment::WallFunctions)
                .then_some("the transition model resolves the laminar boundary layer: it needs the first cell at y+ of about 1, not wall functions");
            let elliptic_blending = (self.turbulence == Turbulence::EllipticBlendingKEpsilon && w != WallTreatment::LowYPlus)
                .then_some("the elliptic-blending k-ε model resolves the viscous sublayer: it needs the first cell at y+ of about 1 (low y+)");
            add("wall_treatment", w.id(), no_wall_model.or(transition).or(elliptic_blending));
        }
        add("gravity", "off", (self.free_surface() && self.cavitation.is_none() && self.surface_tension.is_none()).then_some("a free surface needs gravity"));
        add("gravity", "on", None);
        add("phases", "single", None);
        add("phases", "free_surface", None);
        let one_fluid = self.free_surface().then_some("a free surface keeps each fluid's own density");
        add("density", "constant", None);
        add("density", "boussinesq", one_fluid);
        add("density", "ideal_gas", one_fluid);
        add("density", "polynomial", one_fluid);
        add("equation_of_state", "constant_density", None);
        add("equation_of_state", "ideal_gas", self.free_surface().then_some("an ideal gas with a free surface is not supported yet"));
        v
    }

    /// [`Continuum::choices`] for the physics of a wind tunnel that the lattice Boltzmann solver runs. Whether its walls take
    /// the friction of the law of the wall does not go by the turbulence model.
    pub fn choices_on_lattice(&self, moving_bodies: bool) -> Vec<Choice> {
        let mut v = self.choices(moving_bodies);
        for c in v.iter_mut().filter(|c| c.field == "wall_treatment") {
            (c.allowed, c.why_not) = (true, None);
        }
        v
    }
}

// ------------------------------------------------------------------ geometry, regions, bodies

/// Imported geometry ("Part" in STAR-CCM+). Surfaces keep the names from the CAD file so
/// boundaries survive geometry changes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Part {
    pub name: String,
    pub file: PathBuf,
    /// Multiply file coordinates by this to get metres.
    pub scale: f64,
    /// Named surfaces of the part; an STL file has one, "surface".
    pub surfaces: Vec<String>,
    #[serde(default)]
    pub provenance: Provenance,
}

/// What happens at a boundary.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BoundaryKind {
    /// Flow comes in at a given speed ("Velocity inlet"): along `direction`, or normal to the
    /// boundary, as `given` says.
    Inlet {
        /// The speed, m/s.
        speed: f64,
        /// The way the flow goes (any length; +X is `[1, 0, 0]`). Not used when the flow comes in
        /// normal to the boundary.
        direction: [f64; 3],
        /// How the velocity is given: its speed and direction (when left out), its X, Y and Z
        /// components (`speed` times `direction` as a unit vector: Studio shows the three
        /// numbers), or its speed normal to the boundary, into the domain at each face.
        #[serde(default, skip_serializing_if = "InletGiven::is_default")]
        given: InletGiven,
    },
    /// Flow leaves at a given pressure ("Pressure outlet"), the same from top to bottom: with a free
    /// surface water that stands against it runs out (a calm sea holds it).
    Outlet { pressure: f64 },
    /// A solid surface. `slip` walls have no friction (far tunnel sides, sea bottom).
    Wall {
        #[serde(default)]
        slip: bool,
    },
    /// A mirror plane: half the model, half the cost.
    Symmetry,
    /// Open to a calm sea ("Hydrostatic outlet"): the water stands at `level` (m, against
    /// gravity) and the air above has the gauge pressure `pressure` (Pa), as at the top.
    /// Waves leave through it; pair it with damping so they do not reflect.
    CalmSea {
        level: f64,
        #[serde(default)]
        pressure: f64,
    },
    /// Waves come in ("Wave inlet", "VOF wave velocity inlet"): the velocity and the water
    /// below the surface of the physics' waves. Its damping zone becomes a forcing zone towards
    /// the waves, which makes them clean and absorbs what comes back from the domain.
    WaveInlet,
    /// The undisturbed flow far from the body ("Free stream"): its Mach number, direction,
    /// static pressure (Pa, relative to the physics' reference pressure) and static temperature
    /// (K). Waves leave through it, so it fits every outer boundary of a domain around a body,
    /// and the run starts from it everywhere. Needs ideal-gas physics.
    FreeStream {
        mach: f64,
        direction: [f64; 3],
        #[serde(default)]
        pressure: f64,
        temperature: f64,
    },
    /// Flow comes in at a given mass flow rate ("Mass flow inlet"), kg/s: the solver turns it
    /// into a uniform velocity from the density and the boundary's area. Along `direction`, or
    /// normal to the boundary (None).
    MassFlowInlet {
        mass_flow_rate: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        direction: Option<[f64; 3]>,
    },
    /// Flow comes in at a given volume flow rate, m³/s: like [`BoundaryKind::MassFlowInlet`] with
    /// the flow rate in volume (Fluent: a velocity inlet with a given flow rate).
    VolumeFlowInlet {
        volume_flow_rate: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        direction: Option<[f64; 3]>,
    },
    /// Flow comes in at a given total (stagnation) pressure ("Stagnation inlet", Fluent's
    /// "Pressure inlet"): `total_pressure` in Pa (gauge, against the physics' reference
    /// pressure), the way it flows in along `direction` or normal to the boundary (None), and the
    /// total temperature in K for a gas with heat (None: the starting temperature).
    TotalPressureInlet {
        total_pressure: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        direction: Option<[f64; 3]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        temperature: Option<f64>,
    },
    /// A flow-split outlet ("Flow-Split Outlet" in STAR-CCM+, "Outflow" in Fluent): zero-gradient
    /// outflow that takes the fraction `split` (0 to 1) of everything that comes in; the splits
    /// of a region's outflows add up to 1. Not mixed with pressure outlets. See [`crate::outlet`].
    Outflow {
        #[serde(default = "BoundaryKind::whole")]
        split: f64,
    },
}

impl BoundaryKind {
    fn whole() -> f64 {
        1.0
    }

    /// Sea-level standard air at `mach` along `direction`.
    pub fn free_stream(mach: f64, direction: [f64; 3]) -> BoundaryKind {
        BoundaryKind::FreeStream { mach, direction, pressure: 0.0, temperature: Energy::STANDARD_TEMPERATURE }
    }

    /// A velocity inlet: `speed` (m/s) along `direction`.
    pub fn inlet(speed: f64, direction: [f64; 3]) -> BoundaryKind {
        BoundaryKind::Inlet { speed, direction, given: InletGiven::SpeedAndDirection }
    }

    /// Whether what comes in here has a turbulence that can be given ([`Boundary::turbulence`]).
    pub fn brings_turbulence(&self) -> bool {
        use BoundaryKind::*;
        matches!(self, Inlet { .. } | MassFlowInlet { .. } | VolumeFlowInlet { .. } | TotalPressureInlet { .. } | FreeStream { .. })
    }

    /// The speed (m/s) of a velocity inlet. What comes in elsewhere has one that the run finds.
    fn inlet_speed(&self) -> Option<f64> {
        match *self {
            BoundaryKind::Inlet { speed, .. } => Some(speed),
            _ => None,
        }
    }

    /// The type of boundary it is.
    pub fn type_of(&self) -> BoundaryType {
        match self {
            BoundaryKind::Inlet { .. } => BoundaryType::Inlet,
            BoundaryKind::Outlet { .. } => BoundaryType::Outlet,
            BoundaryKind::Wall { slip: false } => BoundaryType::Wall,
            BoundaryKind::Wall { slip: true } => BoundaryType::SlipWall,
            BoundaryKind::Symmetry => BoundaryType::Symmetry,
            BoundaryKind::CalmSea { .. } => BoundaryType::CalmSea,
            BoundaryKind::WaveInlet => BoundaryType::WaveInlet,
            BoundaryKind::FreeStream { .. } => BoundaryType::FreeStream,
            BoundaryKind::MassFlowInlet { .. } => BoundaryType::MassFlowInlet,
            BoundaryKind::VolumeFlowInlet { .. } => BoundaryType::VolumeFlowInlet,
            BoundaryKind::TotalPressureInlet { .. } => BoundaryType::TotalPressureInlet,
            BoundaryKind::Outflow { .. } => BoundaryType::Outflow,
        }
    }

    /// Whether the flow comes in through it: an inlet of any type, or the free stream.
    pub fn lets_flow_in(&self) -> bool {
        matches!(
            self,
            BoundaryKind::Inlet { .. }
                | BoundaryKind::MassFlowInlet { .. }
                | BoundaryKind::VolumeFlowInlet { .. }
                | BoundaryKind::TotalPressureInlet { .. }
                | BoundaryKind::FreeStream { .. }
        )
    }

    /// Whether fluid at rest stands outside it, and comes in as the flow draws it in: a total pressure of 0 Pa, which is what
    /// the sides of a box in still air have for the finite volumes ([`Region::open`]). No wind blows through it.
    pub fn draws_from_rest(&self) -> bool {
        matches!(self, BoundaryKind::TotalPressureInlet { total_pressure, .. } if *total_pressure == 0.0)
    }

    /// Whether what gets too much for the region finds a way out here, as hot gas that expands does: an outlet, or a side that is open
    /// to fluid at rest.
    pub fn lets_out(&self) -> bool {
        matches!(self, BoundaryKind::Outlet { .. }) || self.draws_from_rest()
    }

    /// Whether it has values of its own (a speed, a pressure, a level), which a boundary keeps
    /// when it changes type ([`Boundary::earlier`]).
    fn has_values(&self) -> bool {
        matches!(self, BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. } | BoundaryKind::CalmSea { .. } | BoundaryKind::FreeStream { .. } | BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } | BoundaryKind::TotalPressureInlet { .. } | BoundaryKind::Outflow { .. })
    }
}

/// The types of boundary, as `boundary.type` takes them ("Type" of a boundary in STAR-CCM+ and
/// in Fluent's boundary conditions).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BoundaryType {
    /// A no-slip wall.
    Wall,
    /// A wall without friction.
    SlipWall,
    /// A velocity inlet.
    Inlet,
    /// A pressure outlet.
    Outlet,
    /// A symmetry plane.
    Symmetry,
    /// Open to a calm sea (free surface).
    CalmSea,
    /// Waves come in (free surface with waves).
    WaveInlet,
    /// The undisturbed compressible flow far from the body (ideal gas).
    FreeStream,
    /// Flow comes in at a given mass flow rate.
    MassFlowInlet,
    /// Flow comes in at a given volume flow rate.
    VolumeFlowInlet,
    /// Flow comes in at a given total (stagnation) pressure.
    TotalPressureInlet,
    /// A flow-split outlet (outflow).
    Outflow,
}

impl BoundaryType {
    /// The id as commands and the case file write it: `slip_wall`.
    pub fn id(self) -> &'static str {
        match self {
            BoundaryType::Wall => "wall",
            BoundaryType::SlipWall => "slip_wall",
            BoundaryType::Inlet => "inlet",
            BoundaryType::Outlet => "outlet",
            BoundaryType::Symmetry => "symmetry",
            BoundaryType::CalmSea => "calm_sea",
            BoundaryType::WaveInlet => "wave_inlet",
            BoundaryType::FreeStream => "free_stream",
            BoundaryType::MassFlowInlet => "mass_flow_inlet",
            BoundaryType::VolumeFlowInlet => "volume_flow_inlet",
            BoundaryType::TotalPressureInlet => "total_pressure_inlet",
            BoundaryType::Outflow => "outflow",
        }
    }

    /// The type of id `id` (`slip_wall`).
    pub fn from_id(id: &str) -> Option<BoundaryType> {
        serde_json::from_value(json!(id)).ok()
    }

    /// Plain words for it: "inlet", "slip wall".
    pub fn words(self) -> &'static str {
        match self {
            BoundaryType::Wall => "wall",
            BoundaryType::SlipWall => "slip wall",
            BoundaryType::Inlet => "inlet",
            BoundaryType::Outlet => "outlet",
            BoundaryType::Symmetry => "symmetry plane",
            BoundaryType::CalmSea => "calm sea",
            BoundaryType::WaveInlet => "wave inlet",
            BoundaryType::FreeStream => "free stream",
            BoundaryType::MassFlowInlet => "mass flow inlet",
            BoundaryType::VolumeFlowInlet => "volume flow inlet",
            BoundaryType::TotalPressureInlet => "total-pressure inlet",
            BoundaryType::Outflow => "flow-split outlet",
        }
    }
}

/// How [`SetupEdit::AssignParts`] makes the boundaries of the parts it assigns to a region.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum AssignBoundaries {
    /// One boundary for each surface of the parts, named after the part and the surface
    /// (STAR-CCM+: Create a Boundary for Each Part Surface).
    #[default]
    PerSurface,
    /// One boundary for all their surfaces, named after the part (STAR-CCM+: one boundary for
    /// all part surfaces).
    One,
}

/// A direction as people read it: "+X" along an axis, else its three components.
pub fn direction_words(d: [f64; 3]) -> String {
    const AXES: [&str; 3] = ["X", "Y", "Z"];
    if let Some(e) = unit(d) {
        for (i, a) in AXES.iter().enumerate() {
            if (e[i].abs() - 1.0).abs() < 1e-9 {
                return format!("{}{a}", if e[i] > 0.0 { "+" } else { "\u{2212}" });
            }
        }
    }
    let n = |x: f64| format!("{}", (x * 1000.0).round() / 1000.0);
    format!("({}, {}, {})", n(d[0]), n(d[1]), n(d[2]))
}

/// An inlet's velocity in words: "40 m/s along +X", "40 m/s normal to the boundary".
fn inlet_words(speed: f64, direction: [f64; 3], given: InletGiven) -> String {
    match given {
        InletGiven::Normal => format!("{} normal to the boundary", In(speed, "m/s")),
        _ => format!("{} along {}", In(speed, "m/s"), direction_words(direction)),
    }
}

fn upper_first(t: &str) -> String {
    let mut c = t.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

/// What comes in through the openings of an inlet, in each of the ways that an inlet can give it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Inflow {
    /// The area of the openings, m².
    pub area: f64,
    /// The mean speed straight into them, m/s.
    pub speed: f64,
    /// m³/s.
    pub volume: f64,
    /// kg/s.
    pub mass: f64,
}

impl Inflow {
    /// The inlet of type `ty` that brings this flow, with the name of its number and the number in words; what else
    /// `before` says, the values the inlet last had as that type, stays. None for a type that does not say how much comes
    /// in, and where `before` brings as much.
    fn said_as(self, ty: BoundaryType, before: Option<&BoundaryKind>) -> Option<(BoundaryKind, &'static str, String)> {
        let mut kind = match (before, ty) {
            (Some(k), _) => k.clone(),
            (None, BoundaryType::Inlet) => BoundaryKind::Inlet { speed: f64::NAN, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal },
            (None, BoundaryType::MassFlowInlet) => BoundaryKind::MassFlowInlet { mass_flow_rate: f64::NAN, direction: None },
            (None, BoundaryType::VolumeFlowInlet) => BoundaryKind::VolumeFlowInlet { volume_flow_rate: f64::NAN, direction: None },
            _ => return None,
        };
        let (number, now, name, unit) = match &mut kind {
            BoundaryKind::Inlet { speed, .. } => (speed, self.speed, "Inlet velocity", "m/s"),
            BoundaryKind::MassFlowInlet { mass_flow_rate, .. } => (mass_flow_rate, self.mass, "Mass flow rate", "kg/s"),
            BoundaryKind::VolumeFlowInlet { volume_flow_rate, .. } => (volume_flow_rate, self.volume, "Volume flow rate", "m\u{b3}/s"),
            _ => return None,
        };
        if (*number - now).abs() <= 1e-3 * now.abs() {
            return None;
        }
        // (four digits: nobody gives a flow more closely)
        *number = format!("{now:.3e}").parse().unwrap_or(now);
        let words = In(*number, unit).to_string();
        Some((kind, name, words))
    }
}

/// How a velocity inlet's velocity is given ("Velocity specification").
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InletGiven {
    /// Its speed and the direction it flows in.
    #[default]
    SpeedAndDirection,
    /// Its X, Y and Z components, m/s (kept as the speed and the direction).
    Components,
    /// Its speed only: the flow comes in normal to each face of the boundary, into the domain.
    Normal,
}

impl InletGiven {
    pub fn is_default(&self) -> bool {
        *self == InletGiven::SpeedAndDirection
    }
}

/// The unit normal into the domain on one of its sides ([`DOMAIN_SURFACES`]): +X on the −X side.
pub fn inward_normal(surface: &str) -> Option<[f64; 3]> {
    let i = DOMAIN_SURFACES.iter().position(|s| *s == surface)?;
    let mut n = [0.0; 3];
    n[i / 2] = if i % 2 == 0 { 1.0 } else { -1.0 };
    Some(n)
}

/// The direction of a flow turned from +X by the angle of attack `alpha` (rad, towards +Z, about
/// the Y axis) and the yaw angle `beta` (rad, towards +Y, about the Z axis):
/// (cos α cos β, sin β, sin α cos β).
pub fn direction_from_angles(alpha: f64, beta: f64) -> [f64; 3] {
    [alpha.cos() * beta.cos(), beta.sin(), alpha.sin() * beta.cos()]
}

/// The angle of attack and the yaw angle (rad) of a flow along `direction`
/// ([`direction_from_angles`]); `None` for a zero direction.
pub fn angles_of(direction: [f64; 3]) -> Option<(f64, f64)> {
    let e = unit(direction)?;
    Some((e[2].atan2(e[0]), e[1].clamp(-1.0, 1.0).asin()))
}

/// A damping zone along a boundary ("Wave damping", "VOF wave damping"): over `length` inward
/// from the boundary, waves are calmed at the rate `strength`, so they leave without
/// reflecting back at the boat.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Damping {
    /// Depth of the zone from the boundary, m.
    pub length: Resolved<f64>,
    /// Damping rate, 1/s.
    pub strength: Resolved<f64>,
}

impl Damping {
    /// A zone sized for waves of length `wave_length` (m) and period `period` (s): one wave
    /// length at a wave inlet (`inlet`), two at the far end, at the forcing rate 2ω.
    pub fn for_waves(wave_length: f64, period: f64, inlet: bool) -> Damping {
        let n = if inlet { 1.0 } else { 2.0 };
        let omega = 2.0 * std::f64::consts::PI / period;
        let inputs = || vec![Input::new("wave length λ", format!("{wave_length:.3} m")), Input::new("wave period T", format!("{period:.3} s"))];
        Damping {
            length: Resolved::auto(
                n * wave_length,
                "damping.length",
                if inlet { "one wave length at a wave inlet (forcing zone)" } else { "two wave lengths at the far end: less than 1 % of the wave height reflects" },
                inputs(),
            ),
            strength: Resolved::auto(2.0 * omega, "damping.strength", "2ω = 4π/T: little reflection from the zone itself (Perić & Abdel-Maksoud 2016)", inputs()),
        }
    }

    /// Wave period the automatic values are made for: the short waves a lifeboat drop makes.
    pub const PERIOD: f64 = 2.5;

    /// A zone with automatic length and strength.
    pub fn auto() -> Damping {
        let t = Damping::PERIOD;
        let g = STANDARD_GRAVITY[2].abs();
        let wavelength = g * t * t / (2.0 * std::f64::consts::PI);
        Damping {
            length: Resolved::auto(
                wavelength,
                "damping.length",
                "one deep-water wavelength g·T²/2π of the waves the drop makes",
                vec![Input::new("wave period T", format!("{t} s")), Input::new("gravity g", format!("{g} m/s²"))],
            ),
            strength: Resolved::auto(
                2.0 * std::f64::consts::PI / t,
                "damping.strength",
                "2π/T: about one wave period to calm a wave",
                vec![Input::new("wave period T", format!("{t} s"))],
            ),
        }
    }
}

/// How the turbulence of the incoming flow is given ("Turbulence specification").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum TurbulenceSpec {
    /// Intensity and eddy viscosity ratio ("Intensity + Viscosity Ratio").
    #[default]
    ViscosityRatio,
    /// Intensity and eddy size ("Intensity + Length Scale").
    LengthScale,
}

/// The turbulence of the flow coming in through an inlet. The three numbers are automatic
/// (1 % intensity and ν_t/ν = 10, as in STAR-CCM+); the one that the specification does not
/// use shows the value the other two imply. Setting the length scale switches the
/// specification to it, setting the viscosity ratio switches it back.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InletTurbulence {
    #[serde(default)]
    pub specification: TurbulenceSpec,
    /// Turbulence intensity u′/U (0.01 = 1 %).
    pub intensity: Resolved<f64>,
    /// Eddy viscosity over the fluid's own viscosity, ν_t/ν.
    pub viscosity_ratio: Resolved<f64>,
    /// Size of the incoming eddies, m.
    pub length_scale: Resolved<f64>,
}

/// C_μ of the k-ε family, which links k, ε, ω and the length scale.
pub const C_MU: f64 = 0.09;

impl InletTurbulence {
    pub const INTENSITY: f64 = 0.01;
    pub const VISCOSITY_RATIO: f64 = 10.0;

    /// Automatic values for an inlet at `speed` (m/s, None: known once the run is under way) into a
    /// fluid of kinematic viscosity `nu`.
    pub fn auto(speed: impl Into<Option<f64>>, nu: f64) -> InletTurbulence {
        let mut t = InletTurbulence {
            specification: TurbulenceSpec::ViscosityRatio,
            intensity: Resolved::default(),
            viscosity_ratio: Resolved::default(),
            length_scale: Resolved::default(),
        };
        t.intensity.locked = false;
        t.refresh(speed, nu);
        t
    }

    /// Turbulent kinetic energy k = 3/2 (I U)², m²/s².
    pub fn k(&self, speed: f64) -> f64 {
        1.5 * (self.intensity.value * speed).powi(2)
    }

    /// Recompute the automatic values after the inlet speed, the fluid or a locked value
    /// changed. An inlet with a flow rate or a total pressure has no speed of its own, and a free
    /// stream has a Mach number (`None`): what the other two numbers imply is 0 there, as the run
    /// finds it.
    pub fn refresh(&mut self, speed: impl Into<Option<f64>>, nu: f64) {
        match (self.viscosity_ratio.locked, self.length_scale.locked) {
            (true, false) => self.specification = TurbulenceSpec::ViscosityRatio,
            (false, true) => self.specification = TurbulenceSpec::LengthScale,
            _ => {}
        }
        let i = Self::INTENSITY;
        self.intensity.refresh(Resolved::auto(i, "inlet.intensity", "1 %: a quiet wind tunnel or towing tank", vec![]));
        let Some(speed) = speed.into() else {
            if !self.length_scale.locked {
                self.specification = TurbulenceSpec::ViscosityRatio;
            }
            let given = self.specification == TurbulenceSpec::LengthScale;
            self.viscosity_ratio.refresh(match given {
                true => Resolved::auto(
                    0.0,
                    "inlet.viscosity_ratio",
                    "implied by the length scale and the speed the flow comes in at, which the run finds: ν_t/ν = C_μ^¼ √k ℓ / ν, k = 3/2 (I U)²",
                    vec![],
                ),
                false => Resolved::auto(Self::VISCOSITY_RATIO, "inlet.viscosity_ratio", "10: a common inflow value", vec![]),
            });
            self.length_scale.refresh(Resolved::auto(
                0.0,
                "inlet.length_scale",
                "implied by the viscosity ratio and the speed the flow comes in at, which the run finds: ℓ = (ν_t/ν) ν / (C_μ^¼ √k), k = 3/2 (I U)²",
                vec![],
            ));
            return;
        };
        let k = self.k(speed);
        let sk = k.sqrt();
        let speed_in = Input::new("inlet speed U", format!("{speed} m/s"));
        let int_in = Input::new("intensity I", format!("{} %", self.intensity.value * 100.0));
        let nu_in = Input::new("viscosity ν", format!("{nu:e} m²/s"));
        match self.specification {
            TurbulenceSpec::ViscosityRatio => {
                self.viscosity_ratio.refresh(Resolved::auto(Self::VISCOSITY_RATIO, "inlet.viscosity_ratio", "10: a common inflow value", vec![]));
                let r = self.viscosity_ratio.value;
                let l = if sk > 0.0 { sig6(r * nu / (C_MU.powf(0.25) * sk)) } else { 0.0 };
                self.length_scale.refresh(Resolved::auto(
                    l,
                    "inlet.length_scale",
                    "implied by the viscosity ratio: ℓ = (ν_t/ν) ν / (C_μ^¼ √k), k = 3/2 (I U)²",
                    vec![Input::new("viscosity ratio ν_t/ν", r), int_in, speed_in, nu_in],
                ));
            }
            TurbulenceSpec::LengthScale => {
                // an unlocked length scale under this specification keeps the value implied by
                // the default viscosity ratio
                let l0 = if sk > 0.0 { sig6(Self::VISCOSITY_RATIO * nu / (C_MU.powf(0.25) * sk)) } else { 0.0 };
                self.length_scale.refresh(Resolved::auto(l0, "inlet.length_scale", "the eddy size that gives ν_t/ν = 10", vec![int_in.clone(), speed_in.clone(), nu_in.clone()]));
                let l = self.length_scale.value;
                let r = if nu > 0.0 { sig6(C_MU.powf(0.25) * sk * l / nu) } else { 0.0 };
                self.viscosity_ratio.refresh(Resolved::auto(
                    r,
                    "inlet.viscosity_ratio",
                    "implied by the length scale: ν_t/ν = C_μ^¼ √k ℓ / ν, k = 3/2 (I U)²",
                    vec![Input::new("length scale ℓ", format!("{l} m")), int_in, speed_in, nu_in],
                ));
            }
        }
    }

    /// k (m²/s²) and ω (1/s) of the inflow, for k-ω models.
    pub fn k_omega(&self, speed: f64, nu: f64) -> (f64, f64) {
        let k = self.k(speed).max(1e-30);
        let w = match self.specification {
            TurbulenceSpec::ViscosityRatio => k / (self.viscosity_ratio.value.max(1e-12) * nu),
            TurbulenceSpec::LengthScale => k.sqrt() / (C_MU.powf(0.25) * self.length_scale.value.max(1e-30)),
        };
        (k, w)
    }

    /// k (m²/s²) and ε (m²/s³) of the inflow, for k-ε models.
    pub fn k_epsilon(&self, speed: f64, nu: f64) -> (f64, f64) {
        let (k, w) = self.k_omega(speed, nu);
        (k, C_MU * k * w)
    }

    /// The Spalart–Allmaras variable ν̃ (m²/s) of the inflow: the ν̃ whose eddy viscosity
    /// ν̃ f_v1 gives the viscosity ratio.
    pub fn nu_tilde(&self, speed: f64, nu: f64) -> f64 {
        let (k, w) = self.k_omega(speed, nu);
        let ratio = (k / w / nu).max(0.0);
        sa_chi_for_ratio(ratio) * nu
    }
}

/// `x` to six significant digits, so derived values read well and survive a JSON round trip.
fn sig6(x: f64) -> f64 {
    format!("{x:.5e}").parse().unwrap_or(x)
}

/// χ = ν̃/ν with χ f_v1(χ) = `ratio` (Spalart–Allmaras, c_v1 = 7.1).
pub fn sa_chi_for_ratio(ratio: f64) -> f64 {
    let cv1 = 7.1f64.powi(3);
    let f = |x: f64| x.powi(4) / (x.powi(3) + cv1) - ratio;
    // f is increasing for χ > 0; bisect
    let (mut lo, mut hi) = (0.0, ratio.max(1.0) + 10.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid
        } else {
            hi = mid
        }
    }
    0.5 * (lo + hi)
}

/// The domain's outer surfaces, for boundaries that are not on a part.
pub const DOMAIN_SURFACES: [&str; 6] = ["domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-", "domain/z+"];

/// A surface as people read it: a side of the domain by its axis ("−X", "+Z"), a part's surface
/// by its own name ("deck"; the part's name is in the boundary already).
pub fn surface_label(surface: &str) -> String {
    const SIDES: [&str; 6] = ["\u{2212}X", "+X", "\u{2212}Y", "+Y", "\u{2212}Z", "+Z"];
    if let Some(i) = DOMAIN_SURFACES.iter().position(|d| *d == surface) {
        return SIDES[i].to_string();
    }
    surface.rsplit_once('/').map_or(surface, |(_, s)| s).to_string()
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Boundary {
    pub name: String,
    /// The folder ("group") it is drawn in under its tree folder; none: directly in the folder.
    /// Groups only organise the tree and never change a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// Surfaces it applies to: "<part>/<surface>" or one of [`DOMAIN_SURFACES`].
    pub surfaces: Vec<String>,
    #[serde(flatten)]
    pub kind: BoundaryKind,
    /// Wave damping next to this boundary (for calm-sea and outlet boundaries).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping: Option<Damping>,
    /// Turbulence of the incoming flow (inlets; filled in automatically).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence: Option<InletTurbulence>,
    /// Heat at this boundary, for physics with energy (None: inlets bring the initial
    /// temperature, walls are adiabatic, outlets and symmetry planes pass heat through).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<ThermalBc>,
    /// Passive scalars at this boundary (unlisted: inlets bring the scalar's initial value,
    /// walls let none through).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub scalars: Vec<ScalarCondition>,
    /// An atmospheric boundary layer at an inlet: the speed is the wind at the profile's
    /// reference height, and the velocity and turbulence follow the height above the ground.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wind: Option<crate::wind::WindProfile>,
    /// The velocity of a velocity inlet from a table file (x, y, z, u, v, w): "Profile" in
    /// Fluent, "Table" in STAR-CCM+. Replaces the inlet's speed and direction.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub profile: Option<crate::profile::InletProfile>,
    /// Values that follow tables of the case: a velocity inlet's speed or a temperature wall's
    /// temperature in time, a wall's temperature or an inlet's turbulence over the surface
    /// ([`crate::given`]; none in most files).
    #[serde(default, skip_serializing_if = "crate::given::BoundaryTables::is_empty")]
    pub tables: crate::given::BoundaryTables,
    /// Values that follow a function of the position and the time: an inlet's speed over its
    /// surface, a pressure that grows with the depth, a wall's temperature along it
    /// ([`crate::function`]; none in most files).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub functions: Vec<crate::function::ValueFunction>,
    /// Thermal radiation at this boundary, for physics with radiation: a wall's emissivity, the
    /// radiation temperature of an inlet or outlet (None: a black wall, surroundings at the
    /// boundary's temperature).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radiation: Option<SurfaceRadiation>,
    /// What a no-slip wall does with the sunshine of a solar load: its solar absorptivity and,
    /// for glazing, transmissivity (None: black and opaque). See [`crate::solar`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub solar: Option<crate::solar::SurfaceSolar>,
    /// How a no-slip wall moves: turning about an axis, or with a rotating zone (None: it
    /// stands still). See [`crate::rotation`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub motion: Option<crate::rotation::WallMotion>,
    /// What the boundary does with particles that reach it (None: the default for its kind,
    /// [`crate::particles::ParticleBc::default_for`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub particles: Option<crate::particles::ParticleBc>,
    /// Mass fractions of the mixture's gases at this boundary (unlisted: inlets and backflow at
    /// outlets bring the gas's starting value, walls let none through).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub species: Vec<SpeciesCondition>,
    /// Mass flow in through an inlet, kg/s ("Mass flow inlet"): the inlet speed follows from it
    /// and the density of what comes in. For a gas release from a surface.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mass_flow: Option<f64>,
    /// How rough a no-slip wall is: an equivalent sand-grain height, or the roughness length of
    /// the ground under a wind (None: smooth). See [`crate::roughness`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub roughness: Option<crate::roughness::WallRoughness>,
    /// The values the boundary last had as each other type that has values (an inlet's speed and
    /// direction, an outlet's pressure, a calm sea's level, a free stream's state): changed back
    /// to that type (`boundary.type`), it gets them again. One per type; none in most files.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub earlier: Vec<BoundaryKind>,
    /// What the boundary does with the mixture model's dispersed phase: the volume fraction
    /// that comes in, or degassing (None: inlets and backflow bring the physics' starting
    /// fraction, walls let none through). See [`crate::mixture::DispersedBc`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dispersed: Option<crate::mixture::DispersedBc>,
    /// The static contact angle of a wall with the free surface, degrees, measured through the
    /// liquid, for physics with surface tension (None: 90°, the surface meets the wall square).
    /// See [`crate::surface_tension`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contact_angle: Option<f64>,
    /// How high the liquid stands that comes in through a velocity inlet of a free-surface run, m
    /// against gravity: liquid below, gas above, both at the inlet's speed, as at the inflow end of a
    /// towing tank (None: liquid over the whole inlet). See [`crate::water_level`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub water_level: Option<f64>,
    /// What the boundary does with the phases of the Eulerian model: what comes in of each
    /// dispersed phase, or degassing (None: inlets bring the starting fractions, walls let none
    /// through). See [`crate::eulerian::PhaseBc`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eulerian: Option<crate::eulerian::PhaseBc>,
    /// What a pressure outlet does with flow that would come back in (normal: let it in).
    /// See [`crate::outlet`].
    #[serde(default, skip_serializing_if = "crate::outlet::Backflow::is_default")]
    pub backflow: crate::outlet::Backflow,
    /// The mass flow a pressure outlet should let out, kg/s (None: the pressure alone decides):
    /// the outlet's pressure is adjusted every iteration until the flow reaches it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_mass_flow: Option<f64>,
    /// A layer of solid on a wall that is not meshed, adding its resistance t/k in series with
    /// the heat condition (None: none). See [`ThermalBc::outside_resistance`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thin_wall: Option<ThinWall>,
    /// The frame an inlet's `direction` is written in (None: the lab, the global axes). A
    /// cylindrical frame reads it as radial, tangential and axial components at the frame's X
    /// axis. Resolved to a lab direction when a run starts ([`Setup::resolve_frames`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction_frame: Option<String>,
    #[serde(default)]
    pub provenance: Provenance,
}

impl Boundary {
    /// Turbulence intensity of what comes in here (0.01 = 1 %): a wind profile brings its own, and
    /// the inlet's value is not used then. None where there is neither.
    pub fn inflow_intensity(&self) -> Option<f64> {
        let wind = self.wind.filter(|w| w.problem().is_none()).map(|w| w.intensity());
        wind.or_else(|| self.turbulence.as_ref().map(|t| t.intensity.value))
    }

    /// What it does with heat: the condition you gave it, and on a total-pressure inlet the total temperature given with
    /// its pressure, which is how warm the fluid is where it stands still before it comes in.
    pub fn heat_condition(&self) -> Option<ThermalBc> {
        match self.kind {
            BoundaryKind::TotalPressureInlet { temperature: Some(value), .. } => Some(ThermalBc::Temperature { value }),
            _ => self.thermal,
        }
    }

    /// How warm what comes in through it is, K, where the case says so ([`Boundary::heat_condition`]).
    pub fn inflow_temperature(&self) -> Option<f64> {
        match self.heat_condition() {
            Some(ThermalBc::Temperature { value }) => Some(value),
            _ => None,
        }
    }

    /// Make it `kind`. Changed to another type, it keeps the values of the old one in
    /// [`Boundary::earlier`]; a wind profile, an inlet's, goes when it is no longer an inlet.
    pub fn set_kind(&mut self, kind: BoundaryKind) {
        let (was, now) = (self.kind.type_of(), kind.type_of());
        let old = std::mem::replace(&mut self.kind, kind);
        let old_speed = match &old {
            BoundaryKind::Inlet { speed, .. } => Some(*speed),
            _ => None,
        };
        if was != now {
            self.earlier.retain(|k| k.type_of() != was && k.type_of() != now);
            if old.has_values() {
                self.earlier.push(old);
            }
        }
        if !matches!(self.kind, BoundaryKind::Inlet { .. }) {
            self.wind = None;
            self.profile = None;
            self.water_level = None;
        }
        // a speed that follows a table stays with an inlet whose speed is not given as another
        // number; a number of your own replaces the table
        let same = matches!((old_speed, &self.kind), (Some(a), BoundaryKind::Inlet { speed: b, .. }) if a == *b);
        if !same {
            self.tables.speed = None;
        }
        // (a function goes with the number it is of: it is written with that number, `value`)
        self.drop_lost_functions();
    }

    /// The values it last had as type `ty` ([`Boundary::earlier`]).
    pub fn earlier_kind(&self, ty: BoundaryType) -> Option<&BoundaryKind> {
        self.earlier.iter().find(|k| k.type_of() == ty)
    }

    /// Whether the boundary, were it of kind `kind`, brings what one number says: a flow rate, or a speed straight into
    /// its openings that is alike all over them. Not where the liquid comes in below a water level.
    pub fn brings_one_flow(&self, kind: &BoundaryKind) -> bool {
        let one_speed = || self.profile.is_none() && self.wind.is_none() && self.tables.speed.is_none() && self.functions.iter().all(|f| f.field != "speed");
        match kind {
            BoundaryKind::Inlet { given, .. } => self.water_level.is_none() && (self.mass_flow.is_some() || *given == InletGiven::Normal && one_speed()),
            BoundaryKind::MassFlowInlet { .. } | BoundaryKind::VolumeFlowInlet { .. } => true,
            _ => false,
        }
    }

    /// The unit direction an inlet's flow comes in along on `surface`: the direction given, or
    /// with the flow normal to the boundary the normal into the domain there
    /// ([`inward_normal`]). `None` for what is not an inlet, a zero direction, and a normal
    /// inflow on a part's surface, where each face has its own normal.
    pub fn inflow_direction_on(&self, surface: &str) -> Option<[f64; 3]> {
        match self.kind {
            BoundaryKind::Inlet { given: InletGiven::Normal, .. } => inward_normal(surface),
            BoundaryKind::Inlet { direction, .. } => unit(direction),
            _ => None,
        }
    }

    /// The unit direction an inlet's flow comes in along, where it has one: the direction
    /// given, or with the flow normal to the boundary the normal into the domain on the one
    /// side of the domain the inlet is on (`None` on a part's surface or on several sides,
    /// where it follows the faces).
    pub fn inflow_direction(&self) -> Option<[f64; 3]> {
        match self.kind {
            BoundaryKind::Inlet { given: InletGiven::Normal, .. } => match self.surfaces.as_slice() {
                [s] => inward_normal(s),
                _ => None,
            },
            BoundaryKind::Inlet { direction, .. } => unit(direction),
            _ => None,
        }
    }

    /// The unit direction that the flow coming in here is given along. `None` where it comes in normal to
    /// the boundary, for a zero direction, and for what lets no flow in.
    pub fn given_direction(&self) -> Option<[f64; 3]> {
        match self.kind {
            BoundaryKind::Inlet { given: InletGiven::Normal, .. } => None,
            BoundaryKind::Inlet { direction, .. } | BoundaryKind::FreeStream { direction, .. } => unit(direction),
            BoundaryKind::MassFlowInlet { direction, .. } | BoundaryKind::VolumeFlowInlet { direction, .. } | BoundaryKind::TotalPressureInlet { direction, .. } => {
                unit(direction?)
            }
            _ => None,
        }
    }

    /// Turn the flow coming in here into `to`, where it is given along a direction
    /// ([`Boundary::given_direction`]).
    pub fn turn_inflow(&mut self, to: [f64; 3]) {
        if self.given_direction().is_none() {
            return;
        }
        match &mut self.kind {
            BoundaryKind::Inlet { direction, .. } | BoundaryKind::FreeStream { direction, .. } => *direction = to,
            BoundaryKind::MassFlowInlet { direction, .. } | BoundaryKind::VolumeFlowInlet { direction, .. } | BoundaryKind::TotalPressureInlet { direction, .. } => {
                *direction = Some(to)
            }
            _ => {}
        }
    }

    /// The boundary an imported mesh's surface gets, named after it, its type guessed from its
    /// name and the type the mesh file gives it (`file_kind`: "wall", "symmetry", "patch"): an
    /// inlet ("inlet", "inflow", "in"), where the flow comes in normal to it at `speed`; an
    /// outlet ("outlet", "outflow", "exit", "out"); a symmetry plane ("symmetry", "sym"); a slip
    /// wall ("slip"); else a no-slip wall.
    pub fn for_mesh_surface(surface: &str, file_kind: &str, speed: f64) -> Boundary {
        let l = surface.to_lowercase();
        let words: Vec<&str> = l.split(|c: char| !c.is_ascii_alphanumeric()).filter(|w| !w.is_empty()).collect();
        let has = |keys: &[&str]| keys.iter().any(|k| l.contains(k));
        let word = |keys: &[&str]| words.iter().any(|w| keys.contains(w));
        let kind = if file_kind.starts_with("symmetry") || has(&["symmetry"]) || word(&["sym", "symm"]) {
            BoundaryKind::Symmetry
        } else if file_kind == "wall" {
            BoundaryKind::Wall { slip: has(&["slip"]) }
        } else if has(&["farfield", "far_field", "far-field", "freestream", "free_stream", "free-stream"]) {
            // the undisturbed flow far away; a pressure outlet is what an incompressible solver
            // can make of it (a compressible gas has the Free stream type to pick)
            BoundaryKind::Outlet { pressure: 0.0 }
        } else if has(&["inlet", "inflow"]) || word(&["in"]) {
            BoundaryKind::Inlet { speed: if speed > 0.0 { speed } else { 1.0 }, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal }
        } else if has(&["outlet", "outflow", "exit"]) || word(&["out"]) {
            BoundaryKind::Outlet { pressure: 0.0 }
        } else {
            BoundaryKind::Wall { slip: has(&["slip"]) }
        };
        Boundary { kind, ..Boundary::default_wall(surface) }
    }

    /// The boundary a part's surface has when no boundary takes it: a no-slip wall (the check
    /// says so, rule `boundary.default_wall`), named after the surface.
    pub fn default_wall(surface: &str) -> Boundary {
        Boundary {
            group: None,
            name: surface.to_string(),
            surfaces: vec![surface.to_string()],
            kind: BoundaryKind::Wall { slip: false },
            damping: None,
            turbulence: None,
            thermal: None,
            scalars: vec![],
            wind: None,
            profile: None,
            tables: Default::default(),
            functions: vec![],
            radiation: None,
            solar: None,
            motion: None,
            particles: None,
            species: vec![],
            mass_flow: None,
            roughness: None,
            earlier: vec![],
            dispersed: None,
            contact_angle: None,
            water_level: None,
            eulerian: None,
            backflow: crate::outlet::Backflow::Normal,
            target_mass_flow: None,
            thin_wall: None,
            direction_frame: None,
            provenance: Provenance::default(),
        }
    }
}

/// The fluid volume of a region: a box around the parts. Each of its six sides is a free length
/// out from the parts' box: towards −X (`x_min`) and +X (`x_max`), −Y and +Y, −Z and +Z, in part
/// lengths (the largest size of the parts' box along X, Y or Z, [`part_length`]) or in metres
/// ([`DomainUnit`]). `z_min` 0 puts the floor at the parts' lowest point.
///
/// An automatic domain (`automatic`, as the wind tunnel template makes it) is the one each solver
/// sizes for itself: the finite-volume mesh takes 6 part lengths towards +X and 2 to the other
/// sides, or more to those where the parts are blunt ([`Domain::automatic`], [`Domain::around`]);
/// the lattice Boltzmann tunnel takes 2 frontal sizes (the larger of the parts' sizes along Y and
/// Z) towards −X, 5 towards +X and 1.5 to the other sides. Lengths you set are both solvers'. An automatic domain
/// can have its floor at the parts' lowest point ([`Domain::automatic_on_ground`], `z_min` 0): a
/// car on the road, a building; the other five sides stay each solver's own, so the case keeps
/// its right size when the solver changes.
///
/// With the fluid inside the parts (`fluid` = `inside`, [`Domain::inside`]) there is no box: the
/// parts' own walls bound the fluid, from their openings on (a pipe, a valve, a tank).
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Domain {
    /// Free length towards −X, before the parts (a wind tunnel's inlet side). The six lengths are
    /// given together; an automatic domain, and one inside the parts, have none.
    #[cfg_attr(feature = "schema", schemars(with = "Option<f64>"))]
    pub x_min: f64,
    /// Free length towards +X, behind the parts (a wind tunnel's outlet side).
    #[cfg_attr(feature = "schema", schemars(with = "Option<f64>"))]
    pub x_max: f64,
    /// Free length towards −Y.
    #[cfg_attr(feature = "schema", schemars(with = "Option<f64>"))]
    pub y_min: f64,
    /// Free length towards +Y.
    #[cfg_attr(feature = "schema", schemars(with = "Option<f64>"))]
    pub y_max: f64,
    /// Free length towards −Z, below the parts: 0 puts the floor at their lowest point.
    #[cfg_attr(feature = "schema", schemars(with = "Option<f64>"))]
    pub z_min: f64,
    /// Free length towards +Z.
    #[cfg_attr(feature = "schema", schemars(with = "Option<f64>"))]
    pub z_max: f64,
    /// What the lengths are in: part lengths (when left out) or metres.
    #[cfg_attr(feature = "schema", schemars(default))]
    pub unit: DomainUnit,
    /// Sized by each solver for itself (see [`Domain`]); false when you give the lengths.
    #[cfg_attr(feature = "schema", schemars(default))]
    pub automatic: bool,
    /// Which side of the parts' walls the fluid is on: `around` them, in the box the lengths make
    /// (when left out), or `inside` them.
    #[cfg_attr(feature = "schema", schemars(default))]
    pub fluid: FluidSide,
}

/// Which side of the parts' walls a region's fluid is on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum FluidSide {
    /// Around the parts: a car in a wind tunnel.
    #[default]
    Around,
    /// Inside the parts, from opening to opening: a pipe, a valve, a duct, a tank.
    Inside,
}

/// The six lengths with their unit, or, for a fluid inside the parts, that it is.
impl Serialize for Domain {
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        if self.is_inside() {
            let mut d = s.serialize_struct("Domain", 1)?;
            d.serialize_field("fluid", &self.fluid)?;
            return d.end();
        }
        let mut d = s.serialize_struct("Domain", 8)?;
        d.serialize_field("x_min", &self.x_min)?;
        d.serialize_field("x_max", &self.x_max)?;
        d.serialize_field("y_min", &self.y_min)?;
        d.serialize_field("y_max", &self.y_max)?;
        d.serialize_field("z_min", &self.z_min)?;
        d.serialize_field("z_max", &self.z_max)?;
        d.serialize_field("unit", &self.unit)?;
        d.serialize_field("automatic", &self.automatic)?;
        d.end()
    }
}

/// What a [`Domain`]'s lengths are measured in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DomainUnit {
    /// Lengths of the parts: the largest size of their box along X, Y or Z ([`part_length`]).
    #[default]
    PartLengths,
    /// Metres.
    #[serde(alias = "meters", alias = "m")]
    Metres,
}

/// A part length, m: the largest size of the parts' box along X, Y or Z (`size`, m), the length
/// a [`Domain`] is given in. Both solvers take the domain in it.
pub fn part_length(size: [f64; 3]) -> f64 {
    size[0].max(size[1]).max(size[2])
}

impl Domain {
    /// The domain each solver sizes for itself (see [`Domain`]), with the finite-volume mesh's
    /// least lengths: 2 part lengths towards −X, 6 towards +X and 2 to the other sides.
    pub fn automatic() -> Domain {
        Domain { automatic: true, ..Domain::part_lengths([2.0, 6.0, 2.0, 2.0, 2.0, 2.0]) }
    }

    /// The automatic domain with the floor at the parts' lowest point (`z_min` 0): each solver
    /// sizes the other five sides itself.
    pub fn automatic_on_ground() -> Domain {
        Domain { z_min: 0.0, ..Domain::automatic() }
    }

    /// The fluid inside the parts: no box around them, and no lengths.
    pub fn inside() -> Domain {
        Domain { fluid: FluidSide::Inside, ..Domain::automatic() }
    }

    /// Whether the fluid is inside the parts.
    pub fn is_inside(&self) -> bool {
        self.fluid == FluidSide::Inside
    }

    /// The automatic domain as this one has it: it keeps no length of its own but the floor,
    /// which is at the parts' lowest point or not ([`Domain::automatic`] or
    /// [`Domain::automatic_on_ground`]).
    pub fn automatic_like(&self) -> Domain {
        if self.is_inside() {
            Domain::inside()
        } else if self.z_min == 0.0 {
            Domain::automatic_on_ground()
        } else {
            Domain::automatic()
        }
    }

    /// A domain you set, in part lengths: `sides` towards −X, +X, −Y, +Y, −Z and +Z.
    pub fn part_lengths(sides: [f64; 6]) -> Domain {
        let [x_min, x_max, y_min, y_max, z_min, z_max] = sides;
        Domain { x_min, x_max, y_min, y_max, z_min, z_max, unit: DomainUnit::PartLengths, automatic: false, fluid: FluidSide::Around }
    }

    /// The six free lengths, towards −X, +X, −Y, +Y, −Z and +Z, in the domain's unit. Those of an
    /// automatic domain are the least it has: [`Domain::around`] the parts it can have more.
    pub fn sides(&self) -> [f64; 6] {
        [self.x_min, self.x_max, self.y_min, self.y_max, self.z_min, self.z_max]
    }

    /// The domain with the lengths it has around parts whose box is `size` (m). An automatic one
    /// has its inlet (−X) and its sides (±Y and ±Z) further out than its least lengths where a blunt
    /// part needs that ([`crate::room::needed`]), to a tenth of a part length. One you set, and one
    /// whose lengths are worked out already, stay as they are.
    pub fn around(&self, size: [f64; 3]) -> Domain {
        let l = part_length(size);
        if !self.automatic || self.is_inside() || *self != self.automatic_like() || l.is_nan() || l <= 0.0 {
            return self.clone();
        }
        let sides = crate::room::needed(size.map(|v| v / l), self.sides());
        Domain { automatic: true, ..Domain::part_lengths(crate::room::in_tenths(sides)) }
    }

    /// The free length on each side of parts whose box is `size` (m), in metres:
    /// `[[−X, +X], [−Y, +Y], [−Z, +Z]]`.
    pub fn metres(&self, size: [f64; 3]) -> [[f64; 2]; 3] {
        let k = match self.unit {
            DomainUnit::PartLengths => part_length(size),
            DomainUnit::Metres => 1.0,
        };
        let s = self.around(size).sides().map(|v| v * k);
        [[s[0], s[1]], [s[2], s[3]], [s[4], s[5]]]
    }

    /// The same box in `unit`, for parts whose box is `size` (m).
    pub fn in_unit(&self, unit: DomainUnit, size: [f64; 3]) -> Domain {
        let l = part_length(size);
        let k = match (self.unit, unit) {
            (a, b) if a == b => 1.0,
            (DomainUnit::PartLengths, DomainUnit::Metres) => l,
            _ => 1.0 / l,
        };
        let s = self.around(size).sides().map(|v| v * k);
        Domain { unit, automatic: self.automatic, fluid: self.fluid, ..Domain::part_lengths(s) }
    }

    /// What is wrong with the lengths: each is a length of zero or more.
    pub fn check(&self) -> Result<(), String> {
        match self.sides().iter().position(|v| !(v.is_finite() && *v >= 0.0)) {
            Some(i) => Err(format!("the domain's {} side is {}: give a length of zero or more", AXIS_SIDES[i], self.sides()[i])),
            None => Ok(()),
        }
    }
}

/// The sides of a box in the order of [`Domain::sides`].
pub const AXIS_SIDES: [&str; 6] = ["−X", "+X", "−Y", "+Y", "−Z", "+Z"];

/// A [`Domain`] as a case file or a command gives it: the six lengths (`x_min`, `x_max`, … or
/// `minus_x`, `plus_x`, `minus_y`, `plus_y`, `minus_z`, `plus_z`: the side of the box that is
/// towards −X, +X and so on), or the five a domain had before its sides were given one by one
/// (`upstream` is −X, `downstream` +X, `sides` both Y, `above` +Z, `below` −Z). A fluid inside the
/// parts has no lengths.
#[derive(Deserialize)]
struct DomainIn {
    #[serde(alias = "minus_x")]
    x_min: Option<f64>,
    #[serde(alias = "plus_x")]
    x_max: Option<f64>,
    #[serde(alias = "minus_y")]
    y_min: Option<f64>,
    #[serde(alias = "plus_y")]
    y_max: Option<f64>,
    #[serde(alias = "minus_z")]
    z_min: Option<f64>,
    #[serde(alias = "plus_z")]
    z_max: Option<f64>,
    upstream: Option<f64>,
    downstream: Option<f64>,
    sides: Option<f64>,
    above: Option<f64>,
    below: Option<f64>,
    #[serde(default)]
    unit: DomainUnit,
    automatic: Option<bool>,
    fluid: Option<FluidSide>,
}

impl<'de> Deserialize<'de> for Domain {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Domain, D::Error> {
        let f = DomainIn::deserialize(d)?;
        if f.fluid == Some(FluidSide::Inside) {
            return Ok(Domain::inside());
        }
        let lengths = [f.x_min, f.x_max, f.y_min, f.y_max, f.z_min, f.z_max, f.upstream, f.downstream, f.sides, f.above, f.below];
        // "around" with nothing else is the way back from "inside"
        let back = f.fluid.is_some() && lengths.iter().all(Option::is_none);
        if f.automatic.unwrap_or(back) {
            // an automatic domain keeps nothing of its lengths but the floor at the parts
            return Ok(if f.z_min == Some(0.0) { Domain::automatic_on_ground() } else { Domain::automatic() });
        }
        let side = |new: Option<f64>, old: Option<f64>, key: &'static str| new.or(old).ok_or_else(|| serde::de::Error::missing_field(key));
        let sides = [
            side(f.x_min, f.upstream, "x_min")?,
            side(f.x_max, f.downstream, "x_max")?,
            side(f.y_min, f.sides, "y_min")?,
            side(f.y_max, f.sides, "y_max")?,
            side(f.z_min, f.below, "z_min")?,
            side(f.z_max, f.above, "z_max")?,
        ];
        let d = Domain { unit: f.unit, ..Domain::part_lengths(sides) };
        // a domain written before its sides were given one by one is the template's own when it
        // has the template's lengths: automatic, as the lattice Boltzmann tunnel ran it
        let old = f.upstream.is_some() || f.downstream.is_some() || f.sides.is_some() || f.above.is_some() || f.below.is_some();
        let template = Domain { automatic: false, ..Domain::automatic() };
        Ok(if f.automatic.is_none() && old && d == template { Domain::automatic() } else { d })
    }
}

/// A zone of an automated mesh with cells of its own size, where the flow needs finer cells than
/// the part's surface and wake get: the tip of a nose, a gap, a jet ("Volumetric control" in
/// STAR-CCM+, "Body of influence" in Fluent). Cells inside are the base size halved until they
/// are at most `size`; outside they grow back to the base size at the mesh's growth rate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MeshZone {
    pub name: String,
    pub shape: ZoneShape,
    /// Cell size inside, m.
    pub size: f64,
}

/// The shape of a [`MeshZone`], in the case's coordinates (m).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ZoneShape {
    /// A ball.
    Sphere { centre: [f64; 3], radius: f64 },
    /// A box with sides along x, y and z, from corner `min` to corner `max`.
    Box { min: [f64; 3], max: [f64; 3] },
    /// A cylinder: its axis runs through `centre` along `axis` (any length, normalised when
    /// used), `length` long in all (half on each side of the centre) and `radius` wide. A
    /// propeller disk, a rotor's rotating zone, a jet.
    Cylinder { centre: [f64; 3], axis: [f64; 3], radius: f64, length: f64 },
    /// A box turned about the vertical: `size` long, wide and high about `centre`, its length `turn` degrees
    /// from x towards y. A hedge or a row of trees along a street, a filter across a slanted duct.
    TurnedBox { centre: [f64; 3], size: [f64; 3], turn: f64 },
}

/// `v` turned about z by the angle with this sine and cosine, x towards y.
fn turned(v: [f64; 3], (sin, cos): (f64, f64)) -> [f64; 3] {
    [cos * v[0] - sin * v[1], sin * v[0] + cos * v[1], v[2]]
}

/// The point or direction `v` turned `degrees` about the vertical through the origin, x towards y: where it is
/// with the case on a turntable.
pub fn turned_by(v: [f64; 3], degrees: f64) -> [f64; 3] {
    turned(v, sin_cos(degrees))
}

/// The sine and cosine of an angle in degrees, exact at every right angle.
fn sin_cos(degrees: f64) -> (f64, f64) {
    match degrees.rem_euclid(360.0) {
        0.0 => (0.0, 1.0),
        90.0 => (1.0, 0.0),
        180.0 => (0.0, -1.0),
        270.0 => (-1.0, 0.0),
        d => d.to_radians().sin_cos(),
    }
}

/// `v` scaled to length one; None for a zero or non-finite vector.
pub fn unit(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(v);
    (n.is_finite() && n > 0.0).then(|| v.map(|x| x / n))
}

/// The directions along the length, the width and the height of a box turned `turn` degrees from x towards y.
pub fn box_axes(turn: f64) -> [[f64; 3]; 3] {
    let by = sin_cos(turn);
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| turned(e, by))
}

impl ZoneShape {
    /// What is wrong with the shape, if anything: a radius, length or box that encloses no
    /// volume.
    pub fn problem(&self) -> Option<String> {
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        match self {
            ZoneShape::Sphere { centre, radius } if !(finite(centre) && radius.is_finite() && *radius > 0.0) => Some("the radius must be above 0 m".into()),
            ZoneShape::Box { min, max } if !(finite(min) && finite(max) && (0..3).all(|a| max[a] > min[a])) => {
                Some("each side of the box must run from a smaller to a larger value".into())
            }
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                if !(finite(centre) && radius.is_finite() && *radius > 0.0) {
                    Some("the radius must be above 0 m".into())
                } else if !(length.is_finite() && *length > 0.0) {
                    Some("the length must be above 0 m".into())
                } else if unit(*axis).is_none() {
                    Some("the axis must not be zero".into())
                } else {
                    None
                }
            }
            ZoneShape::TurnedBox { centre, size, turn } => {
                if !(finite(size) && size.iter().all(|s| *s > 0.0)) {
                    Some("the box must be longer, wider and higher than 0 m".into())
                } else if !(finite(centre) && turn.is_finite()) {
                    Some("the box needs a centre and an angle".into())
                } else {
                    None
                }
            }
            _ => None,
        }
    }

    /// The point or direction `v` along the sides of a box turned `turn` degrees: `v` turned back.
    fn turned_back(turn: f64, v: [f64; 3]) -> [f64; 3] {
        let (s, c) = sin_cos(turn);
        turned(v, (-s, c))
    }

    /// The shape turned about the z axis through the origin by `degrees`, x towards y. A box whose sides no longer
    /// lie along x and y becomes a turned box.
    pub fn turned(&self, degrees: f64) -> ZoneShape {
        let by = sin_cos(degrees);
        match self {
            ZoneShape::Sphere { centre, radius } => ZoneShape::Sphere { centre: turned(*centre, by), radius: *radius },
            ZoneShape::Cylinder { centre, axis, radius, length } => ZoneShape::Cylinder { centre: turned(*centre, by), axis: turned(*axis, by), radius: *radius, length: *length },
            ZoneShape::Box { min, max } => {
                let (a, b) = (turned(*min, by), turned(*max, by));
                if by.0 == 0.0 || by.1 == 0.0 {
                    ZoneShape::Box { min: std::array::from_fn(|k| a[k].min(b[k])), max: std::array::from_fn(|k| a[k].max(b[k])) }
                } else {
                    let turned = ZoneShape::TurnedBox { centre: std::array::from_fn(|k| 0.5 * (min[k] + max[k])), size: std::array::from_fn(|k| max[k] - min[k]), turn: 0.0 };
                    turned.turned(degrees)
                }
            }
            ZoneShape::TurnedBox { centre, size, turn } => ZoneShape::TurnedBox { centre: turned(*centre, by), size: *size, turn: (turn + degrees).rem_euclid(360.0) },
        }
    }

    /// Whether point `p` (m) lies inside (or on) the shape.
    pub fn contains(&self, p: [f64; 3]) -> bool {
        match self {
            ZoneShape::Sphere { centre, radius } => {
                let d = [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]];
                dot(d, d) <= radius * radius
            }
            ZoneShape::Box { min, max } => (0..3).all(|a| p[a] >= min[a] && p[a] <= max[a]),
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let Some(a) = unit(*axis) else { return false };
                let d = [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]];
                let along = dot(d, a);
                let r2 = (dot(d, d) - along * along).max(0.0);
                along.abs() <= 0.5 * length && r2 <= radius * radius
            }
            ZoneShape::TurnedBox { centre, size, turn } => {
                let d = Self::turned_back(*turn, std::array::from_fn(|a| p[a] - centre[a]));
                (0..3).all(|a| d[a].abs() <= 0.5 * size[a])
            }
        }
    }

    /// How far point `p` (m) lies from the shape's surface: positive outside, negative inside.
    /// For a cylinder without an axis, infinite.
    pub fn distance(&self, p: [f64; 3]) -> f64 {
        // from the distances past each pair of sides: the longest one inside, the diagonal outside
        let past = |d: &[f64]| {
            let most = d.iter().fold(f64::NEG_INFINITY, |m, x| m.max(*x));
            if most <= 0.0 {
                most
            } else {
                d.iter().map(|x| x.max(0.0).powi(2)).sum::<f64>().sqrt()
            }
        };
        match self {
            ZoneShape::Sphere { centre, radius } => norm([p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]]) - radius,
            ZoneShape::Box { min, max } => past(&[0, 1, 2].map(|a| (min[a] - p[a]).max(p[a] - max[a]))),
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let Some(a) = unit(*axis) else { return f64::INFINITY };
                let d = [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]];
                let along = dot(d, a);
                let r = (dot(d, d) - along * along).max(0.0).sqrt();
                past(&[r - radius, along.abs() - 0.5 * length])
            }
            ZoneShape::TurnedBox { centre, size, turn } => {
                let d = Self::turned_back(*turn, std::array::from_fn(|a| p[a] - centre[a]));
                past(&[0, 1, 2].map(|a| d[a].abs() - 0.5 * size[a]))
            }
        }
    }

    /// The shape's volume, m³.
    pub fn volume(&self) -> f64 {
        match self {
            ZoneShape::Sphere { radius, .. } => 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3),
            ZoneShape::Box { min, max } => (0..3).map(|a| (max[a] - min[a]).max(0.0)).product(),
            ZoneShape::Cylinder { radius, length, .. } => std::f64::consts::PI * radius * radius * length,
            ZoneShape::TurnedBox { size, .. } => size.iter().product(),
        }
    }

    /// The area the shape covers seen along the unit vector `dir`, m²: its shadow on a plane
    /// across `dir`.
    pub fn shadow(&self, dir: [f64; 3]) -> f64 {
        match self {
            ZoneShape::Sphere { radius, .. } => std::f64::consts::PI * radius * radius,
            ZoneShape::Box { min, max } => {
                let s: [f64; 3] = std::array::from_fn(|a| max[a] - min[a]);
                dir[0].abs() * s[1] * s[2] + dir[1].abs() * s[2] * s[0] + dir[2].abs() * s[0] * s[1]
            }
            ZoneShape::Cylinder { axis, radius, length, .. } => {
                let c = unit(*axis).map_or(1.0, |a| dot(a, dir)).abs();
                std::f64::consts::PI * radius * radius * c + 2.0 * radius * length * (1.0 - c * c).max(0.0).sqrt()
            }
            ZoneShape::TurnedBox { size, turn, .. } => ZoneShape::Box { min: [0.0; 3], max: *size }.shadow(Self::turned_back(*turn, dir)),
        }
    }

    /// How far the shape reaches along the unit vector `dir`: the least and the greatest p·dir
    /// (m) of its points.
    pub fn extent(&self, dir: [f64; 3]) -> (f64, f64) {
        match self {
            ZoneShape::Sphere { centre, radius } => (dot(*centre, dir) - radius, dot(*centre, dir) + radius),
            ZoneShape::Box { min, max } => (0..3).fold((0.0, 0.0), |(lo, hi), a| {
                let (x, y) = (min[a] * dir[a], max[a] * dir[a]);
                (lo + x.min(y), hi + x.max(y))
            }),
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let c = unit(*axis).map_or(1.0, |a| dot(a, dir));
                let h = 0.5 * length * c.abs() + radius * (1.0 - c * c).max(0.0).sqrt();
                (dot(*centre, dir) - h, dot(*centre, dir) + h)
            }
            ZoneShape::TurnedBox { centre, size, turn } => {
                let own = Self::turned_back(*turn, dir);
                let h = (0..3).map(|a| 0.5 * size[a] * own[a].abs()).sum::<f64>();
                (dot(*centre, dir) - h, dot(*centre, dir) + h)
            }
        }
    }

    /// The eight corners of a box, also a turned one, m; none for a round shape.
    pub fn corners(&self) -> Vec<[f64; 3]> {
        let (centre, half, axes) = match self {
            ZoneShape::Box { min, max } => (std::array::from_fn(|a| 0.5 * (min[a] + max[a])), std::array::from_fn(|a| 0.5 * (max[a] - min[a])), box_axes(0.0)),
            ZoneShape::TurnedBox { centre, size, turn } => (*centre, size.map(|s| 0.5 * s), box_axes(*turn)),
            ZoneShape::Sphere { .. } | ZoneShape::Cylinder { .. } => return vec![],
        };
        let side = |n: usize, k: usize| if n >> k & 1 == 0 { -half[k] } else { half[k] };
        (0..8).map(|n| std::array::from_fn(|a| (0..3).fold(centre[a], |x: f64, k| x + side(n, k) * axes[k][a]))).collect()
    }

    /// The shape's bounding box (min, max), m.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        match self {
            ZoneShape::Sphere { centre, radius } => (centre.map(|c| c - radius), centre.map(|c| c + radius)),
            ZoneShape::Box { min, max } => (*min, *max),
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                let a = unit(*axis).unwrap_or([1.0, 0.0, 0.0]);
                // half extent along each coordinate: the axis' share of the half length plus the
                // rim's reach, r·√(1 − a_k²)
                let h: [f64; 3] = std::array::from_fn(|k| 0.5 * length * a[k].abs() + radius * (1.0 - a[k] * a[k]).max(0.0).sqrt());
                (std::array::from_fn(|k| centre[k] - h[k]), std::array::from_fn(|k| centre[k] + h[k]))
            }
            ZoneShape::TurnedBox { .. } => {
                let along = |k: usize| self.extent(std::array::from_fn(|a| if a == k { 1.0 } else { 0.0 }));
                (std::array::from_fn(|k| along(k).0), std::array::from_fn(|k| along(k).1))
            }
        }
    }
}

impl MeshZone {
    /// What is wrong with the zone, if anything: a size, radius or box that cannot make cells.
    pub fn problem(&self) -> Option<String> {
        if !(self.size.is_finite() && self.size > 0.0) {
            return Some(format!("zone \"{}\": the cell size must be above 0 m", self.name));
        }
        self.shape.problem().map(|p| format!("zone \"{}\": {p}", self.name))
    }

    /// The cell size the mesh makes inside for base size `base`: the base size halved until it
    /// is at most the zone's size.
    pub fn cell_size(&self, base: f64) -> f64 {
        let mut h = base;
        while h > self.size * (1.0 + 1e-9) && h > 0.0 {
            h /= 2.0;
        }
        h
    }

    /// The zone's volume, m³.
    pub fn volume(&self) -> f64 {
        self.shape.volume()
    }

    /// The zone's bounds, m.
    pub fn bounds(&self) -> ([f64; 3], [f64; 3]) {
        self.shape.bounds()
    }
}

/// Whether the automated mesh makes finer cells in a physics zone ("Refine the mesh here" on
/// the zone), as STAR-CCM+ users put a volumetric control on a porous or rotating region's shape
/// and Fluent users a body of influence: automatically by what the zone does, not at all, or to
/// a cell size you give. The refinement is the zone's own shape, so it follows the zone when the
/// zone moves; the mesh lists it greyed under its refinement zones as "from physics zone <name>".
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ZoneRefine {
    /// By the zone's model ([`ZoneRefine::auto_rule`]): an eighth of the base size in a propeller
    /// disk, a fan or an actuator line, a quarter in a rotating frame or in vegetation, none in a
    /// porous medium or a net.
    #[default]
    Auto,
    /// No finer cells than the mesh makes there anyway.
    Off,
    /// Cells of at most this size inside (the base size halved until it fits), m.
    Size(f64),
}

impl ZoneRefine {
    /// Whether FluidCraft chooses: the default, which case files leave out.
    pub fn is_auto(&self) -> bool {
        matches!(self, ZoneRefine::Auto)
    }

    /// What is wrong with it, if anything: a cell size that is no size.
    pub fn problem(&self) -> Option<String> {
        match self {
            ZoneRefine::Size(h) if !(h.is_finite() && *h > 0.0) => Some("the cell size to refine the mesh to must be above 0 m".into()),
            _ => None,
        }
    }

    /// What a zone of model `model` left automatic gets: its cells as a share of the base size
    /// (`None`: no finer cells than the mesh makes there anyway), and why.
    pub fn auto_rule(model: &crate::zones::ZoneModel) -> (Option<f64>, &'static str) {
        use crate::zones::ZoneModel as M;
        match model {
            M::ActuatorDisk(_) | M::Fan(_) => (Some(0.125), "an eighth of the base size: its forces act in a thin disk, which needs a few cells across"),
            M::ActuatorLine(_) => (Some(0.125), "an eighth of the base size: the blades' forces are spread over a few cells around each line"),
            M::Rotating(_) => (Some(0.25), "a quarter of the base size: the flow turning with the frame meets the still flow at its edge"),
            M::Porous(_) => (None, "none: a porous medium resists the flow evenly through its volume, which the mesh's own cells carry"),
            M::Net(_) => (None, "none: a net acts at its sides, so finer cells all through its volume would cost many cells for little"),
            M::Vegetation(_) => (Some(0.25), "a quarter of the base size: the wind slows down on its way through the leaves and turns past their edge"),
        }
    }

    /// The cell size a zone of model `model` with this setting asks of an automated mesh of base
    /// size `base` (m): its own, or its model's share of the base size; `None` when it asks for
    /// none, or when it is automatic and FluidCraft has yet to choose the base size (`base` 0).
    pub fn size(&self, model: &crate::zones::ZoneModel, base: f64) -> Option<f64> {
        match *self {
            ZoneRefine::Size(h) => self.problem().is_none().then_some(h),
            ZoneRefine::Auto if base > 0.0 => ZoneRefine::auto_rule(model).0.map(|s| s * base),
            _ => None,
        }
    }

    /// Whether a zone of model `model` with this setting gets finer cells.
    pub fn refines(&self, model: &crate::zones::ZoneModel) -> bool {
        match self {
            ZoneRefine::Auto => ZoneRefine::auto_rule(model).0.is_some(),
            ZoneRefine::Off => false,
            ZoneRefine::Size(_) => self.problem().is_none(),
        }
    }
}

/// A cell size or thickness of the automated mesh: a share of the base size, which follows the
/// base size when it changes ("Relative to base" in STAR-CCM+), or a length of its own.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MeshLength {
    /// Percent of the base size.
    PercentOfBase(f64),
    /// Metres.
    Metres(f64),
}

impl MeshLength {
    /// The length in metres for base size `base` (m).
    pub fn metres(self, base: f64) -> f64 {
        match self {
            MeshLength::PercentOfBase(p) => p / 100.0 * base,
            MeshLength::Metres(m) => m,
        }
    }

    /// What is wrong with it, if anything.
    pub fn problem(self) -> Option<String> {
        let v = match self {
            MeshLength::PercentOfBase(p) | MeshLength::Metres(p) => p,
        };
        (!(v.is_finite() && v > 0.0)).then(|| "it must be above 0".to_string())
    }
}

/// What kind of cells the automated mesh is made of.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum Mesher {
    /// Hexahedral cells from an octree cut by the parts and snapped onto them (trimmed mesh): the
    /// fastest per cell.
    #[default]
    Trimmed,
    /// Tetrahedra: the octree's lattice cut along the parts, 12 to every cube of the octree.
    /// Robust round any shape.
    Tet,
    /// Polyhedral cells of mostly 14 faces (the dual of the tetrahedra): two to every cube of the
    /// octree, each with 14 neighbours instead of 6.
    Polyhedral,
    /// Prism layers that grow out from an even mesh of the parts' surface, with polyhedral cells in
    /// the room they leave (the "advancing layer mesher" of STAR-CCM+). Sharp edges are edges of the
    /// mesh, and the layers go round them whole.
    AdvancingLayers,
}

impl Mesher {
    pub const ALL: [Mesher; 4] = [Mesher::Trimmed, Mesher::Tet, Mesher::Polyhedral, Mesher::AdvancingLayers];

    pub fn is_default(&self) -> bool {
        *self == Mesher::Trimmed
    }

    /// The word of the case file and of `value.set`: "trimmed", "tet", "polyhedral" or
    /// "advancing_layers".
    pub fn word(self) -> &'static str {
        match self {
            Mesher::Trimmed => "trimmed",
            Mesher::Tet => "tet",
            Mesher::Polyhedral => "polyhedral",
            Mesher::AdvancingLayers => "advancing_layers",
        }
    }

    /// The name Studio shows.
    pub fn label(self) -> &'static str {
        match self {
            Mesher::Trimmed => "Trimmed (hexahedra)",
            Mesher::Tet => "Tetrahedra",
            Mesher::Polyhedral => "Polyhedra",
            Mesher::AdvancingLayers => "Advancing layers (sharp edges)",
        }
    }

    /// The mesher a word or another name for it stands for ("hex", "tetrahedral", "poly" …).
    pub fn parse(text: &str) -> Option<Mesher> {
        let t = text.trim().to_lowercase().replace([' ', '-', '_'], "");
        Some(match t.as_str() {
            "trimmed" | "trim" | "hex" | "hexa" | "hexahedra" | "hexahedral" | "hexdominant" | "cartesian" | "auto" => Mesher::Trimmed,
            "tet" | "tets" | "tetra" | "tetrahedra" | "tetrahedral" | "tetrahedron" => Mesher::Tet,
            "polyhedral" | "polyhedra" | "polyhedron" | "poly" | "polyhedralmesh" => Mesher::Polyhedral,
            "advancinglayers" | "advancinglayer" | "advancing" | "advancinglayermesher" | "alm" => Mesher::AdvancingLayers,
            _ => return None,
        })
    }
}

/// The automated mesh's settings beyond its base size and prism layer count, each automatic
/// (`None`) until you set it. FluidCraft works the automatic ones out from the part, the flow
/// and the settings you made; a case written before they existed has them all automatic.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct AutoMeshControls {
    /// The fidelity the mesh is sized for (`case.level`): at Draft the automatic base size, and
    /// with it every size made from it, is twice the Standard one, at Final half of it. A base
    /// size you set is used as it is.
    #[serde(default, skip_serializing_if = "MeshLevel::is_standard")]
    pub level: MeshLevel,
    /// The kind of cells (automatic: trimmed hexahedra).
    #[serde(default, skip_serializing_if = "Mesher::is_default")]
    pub mesher: Mesher,
    /// Experimental local wall refinement and quality checks for the trimmed mesher.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub adaptive_quality: bool,
    /// Cell size on the parts' surfaces (automatic: the base size halved four times, and more on parts that are thin for
    /// their length, such as a long wing).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surface_size: Option<MeshLength>,
    /// Cell size in the wake refinement behind the parts (automatic: the base size halved twice).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wake_size: Option<MeshLength>,
    /// Where the wake refinement goes, how far and how wide, or none at all (automatic: a box
    /// from the middle of the parts to two part lengths past them along the flow).
    #[serde(default, skip_serializing_if = "WakeRefinement::is_auto")]
    pub wake: WakeRefinement,
    /// How fast cells grow from the fine cells to the base size, as the size ratio of
    /// neighbouring cells (automatic: 1.2). 1.05 to 2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// No prism layers at all (the mesh's `prism_layers` is then 0).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub no_prism_layers: bool,
    /// The y⁺ the first prism layer is sized for (automatic: what the wall treatment wants).
    /// A first layer thickness, when set, is used instead.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_plus: Option<f64>,
    /// First prism layer thickness, m (automatic: from the y⁺).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_layer: Option<f64>,
    /// Prism layer stretching: each layer this many times as thick as the one below it
    /// (automatic: what fills the total thickness). 1 to 2.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub prism_ratio: Option<f64>,
    /// Total thickness of the prism layers (automatic: up to 0.45 of the surface cell, which
    /// the layers fill). When set, what is automatic of the stretching and the first layer
    /// follows to make it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub total_thickness: Option<MeshLength>,
    /// Curvature refinement: points per circle, so that a small radius gets surface cells of a
    /// circle's circumference over this many (automatic: 12 on parts that are thin for their length, off on others).
    /// 4 to 200, or 0 for off.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curvature: Option<f64>,
    /// Gap refinement: cells across a narrow gap between two surfaces (automatic: off, but 8 for the fluid inside the
    /// parts). 1 to 50, or 0 for off.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub proximity: Option<f64>,
    /// The finest surface cell curvature and gap refinement make (automatic: an eighth of the
    /// surface cell size, or a quarter of it where they are on by themselves for thin parts).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_surface_size: Option<MeshLength>,
    /// Surfaces of the parts with settings of their own.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub surfaces: Vec<SurfaceControl>,
}

/// A direction along one of the axes: +X, −X, +Y, −Y, +Z or −Z.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum AxisDirection {
    #[serde(rename = "+x")]
    PlusX,
    #[serde(rename = "-x")]
    MinusX,
    #[serde(rename = "+y")]
    PlusY,
    #[serde(rename = "-y")]
    MinusY,
    #[serde(rename = "+z")]
    PlusZ,
    #[serde(rename = "-z")]
    MinusZ,
}

impl AxisDirection {
    pub const ALL: [AxisDirection; 6] = [AxisDirection::PlusX, AxisDirection::MinusX, AxisDirection::PlusY, AxisDirection::MinusY, AxisDirection::PlusZ, AxisDirection::MinusZ];

    /// The axis: 0 for X, 1 for Y, 2 for Z.
    pub fn axis(self) -> usize {
        match self {
            AxisDirection::PlusX | AxisDirection::MinusX => 0,
            AxisDirection::PlusY | AxisDirection::MinusY => 1,
            AxisDirection::PlusZ | AxisDirection::MinusZ => 2,
        }
    }

    /// 1 towards +, −1 towards −.
    pub fn sign(self) -> f64 {
        match self {
            AxisDirection::PlusX | AxisDirection::PlusY | AxisDirection::PlusZ => 1.0,
            _ => -1.0,
        }
    }

    /// The unit vector.
    pub fn vector(self) -> [f64; 3] {
        let mut v = [0.0; 3];
        v[self.axis()] = self.sign();
        v
    }

    /// As people write it: "+X", "−X" (with a minus sign), …
    pub fn label(self) -> &'static str {
        ["+X", "\u{2212}X", "+Y", "\u{2212}Y", "+Z", "\u{2212}Z"][Self::ALL.iter().position(|d| *d == self).unwrap_or(0)]
    }

    /// The direction a text names: "+x", "x" (+X), "-y", "−Y", "minus z", …
    pub fn parse(text: &str) -> Option<AxisDirection> {
        let t: String = text.trim().to_lowercase().replace('\u{2212}', "-").replace("minus", "-").replace("plus", "+").split_whitespace().collect();
        let (sign, axis) = match t.as_bytes() {
            [a] => (b'+', *a),
            [s @ (b'+' | b'-'), a] => (*s, *a),
            _ => return None,
        };
        let k = match axis {
            b'x' => 0,
            b'y' => 2,
            b'z' => 4,
            _ => return None,
        };
        Some(Self::ALL[k + usize::from(sign == b'-')])
    }

    /// The axis direction nearest to `v` (the axis of its largest component, with its sign);
    /// none for a zero or broken vector.
    pub fn nearest(v: [f64; 3]) -> Option<AxisDirection> {
        let a = (0..3).max_by(|&i, &j| v[i].abs().total_cmp(&v[j].abs()))?;
        (v[a].is_finite() && v[a] != 0.0).then(|| Self::ALL[2 * a + usize::from(v[a] < 0.0)])
    }
}

impl std::fmt::Display for AxisDirection {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.label())
    }
}

/// The wake refinement of an automated mesh ("Wake refinement" of a surface control in
/// STAR-CCM+, a body of influence in Fluent): finer cells, of the wake cell size, from the middle
/// of the parts to `length` part lengths past them along `direction`, the parts' cross-section
/// grown by a tenth of the body length all round, widening by `spread_angle` on each side as it
/// goes. Each setting is automatic (`None`) until you set it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WakeRefinement {
    /// No wake refinement: behind the parts the cells grow to the base size as anywhere else.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub off: bool,
    /// The way the wake goes (automatic: the flow direction, along the axis nearest to it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub direction: Option<AxisDirection>,
    /// How far it reaches past the parts, in part lengths (automatic: 2). Up to 100.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// How much it widens on each side as it goes, degrees (automatic: 0, a box). 0 to 60.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spread_angle: Option<f64>,
}

impl WakeRefinement {
    /// Everything automatic.
    pub fn is_auto(&self) -> bool {
        *self == WakeRefinement::default()
    }

    /// What is wrong with it, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.length.is_some_and(|l| !(l.is_finite() && l > 0.0 && l <= 100.0)) {
            return Some("wake length: it must be above 0 and at most 100 part lengths".into());
        }
        if self.spread_angle.is_some_and(|a| !(a.is_finite() && (0.0..=60.0).contains(&a))) {
            return Some("spread angle: it must be from 0° (a box) to 60°".into());
        }
        None
    }
}

/// Whether surface `name` matches `pattern`, in which `*` stands for any run of characters
/// (none too); without a `*` the two must be equal.
pub fn surface_matches(pattern: &str, name: &str) -> bool {
    let pieces: Vec<&str> = pattern.split('*').collect();
    let [first, middle @ .., last] = &pieces[..] else { return pattern == name };
    let Some(mut rest) = name.strip_prefix(first) else { return false };
    // the pieces between stars in order, each as early as it comes
    for p in middle {
        match rest.find(p) {
            Some(i) => rest = &rest[i + p.len()..],
            None => return false,
        }
    }
    rest.ends_with(last)
}

/// Settings of their own for some surfaces of the parts in an automated mesh, a "surface
/// control" (Custom Controls > Surface Control in STAR-CCM+, local face sizing in Fluent): a
/// cell size of their own, or no prism layers. Where two controls cover a surface and both set
/// the same thing, the later one in the list counts.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SurfaceControl {
    pub name: String,
    /// The surfaces it covers, as the setup names them ("Ball/Surface"); `*` stands for any run
    /// of characters, so "Wing/*" covers every surface of part Wing.
    #[serde(default)]
    pub surfaces: Vec<String>,
    /// Cell size on them (`None`: the mesh's surface cell size).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<MeshLength>,
    /// Prism layers on them: as the mesh has them, or none.
    #[serde(default, skip_serializing_if = "SurfaceLayers::is_same")]
    pub prism_layers: SurfaceLayers,
}

/// Prism layers on the surfaces of a surface control.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SurfaceLayers {
    /// As the mesh has them.
    #[default]
    #[serde(alias = "on")]
    Same,
    /// None on these surfaces.
    #[serde(alias = "none")]
    Off,
}

impl SurfaceLayers {
    pub fn is_same(&self) -> bool {
        *self == SurfaceLayers::Same
    }
}

impl SurfaceControl {
    /// Whether it covers surface `surface` ("Part/Surface").
    pub fn covers(&self, surface: &str) -> bool {
        self.surfaces.iter().any(|p| surface_matches(p, surface))
    }

    /// What is wrong with it, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.name.trim().is_empty() {
            return Some("a surface control needs a name".into());
        }
        self.size.and_then(MeshLength::problem).map(|p| format!("surface control \"{}\": cell size: {p}", self.name))
    }
}

impl AutoMeshControls {
    /// The cell size of its own that surface `surface` ("Part/Surface") has: that of the last surface control that covers
    /// it and sets one.
    pub fn size_on(&self, surface: &str) -> Option<MeshLength> {
        self.surfaces.iter().rev().filter(|c| c.covers(surface)).find_map(|c| c.size)
    }

    /// Everything automatic: what a case written before these settings has.
    pub fn is_auto(&self) -> bool {
        *self == AutoMeshControls::default()
    }

    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.adaptive_quality && self.mesher != Mesher::Trimmed {
            return Some("Adaptive mesh quality requires the trimmed mesher.".into());
        }
        let sizes = [("surface cell size", self.surface_size), ("wake cell size", self.wake_size), ("prism layer total thickness", self.total_thickness), ("minimum surface size", self.min_surface_size)];
        if let Some(p) = sizes.iter().find_map(|(n, s)| s.and_then(MeshLength::problem).map(|p| format!("{n}: {p}"))) {
            return Some(p);
        }
        let out = |v: Option<f64>, lo: f64, hi: f64| v.is_some_and(|v| !(v.is_finite() && (lo..=hi).contains(&v)));
        if out(self.growth, 1.05, 2.0) {
            return Some("growth rate: it must be from 1.05 to 2".into());
        }
        if let Some(p) = self.wake.problem() {
            return Some(p);
        }
        if out(self.prism_ratio, 1.0, 2.0) {
            return Some("prism layer stretching: it must be from 1 (layers of one thickness) to 2".into());
        }
        if self.curvature != Some(0.0) && out(self.curvature, 4.0, 200.0) {
            return Some("curvature refinement: points per circle must be from 4 to 200, or 0 for off".into());
        }
        if self.proximity != Some(0.0) && out(self.proximity, 1.0, 50.0) {
            return Some("gap refinement: cells per gap must be from 1 to 50, or 0 for off".into());
        }
        if self.y_plus.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Some("target y⁺: it must be above 0".into());
        }
        if self.first_layer.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
            return Some("first layer thickness: it must be above 0 m".into());
        }
        if let Some(p) = self.surfaces.iter().find_map(SurfaceControl::problem) {
            return Some(p);
        }
        let mut names: Vec<&str> = self.surfaces.iter().map(|c| c.name.as_str()).collect();
        names.sort_unstable();
        if let Some(w) = names.windows(2).find(|w| w[0] == w[1]) {
            return Some(format!("two surface controls are named \"{}\"", w[0]));
        }
        None
    }
}

/// How fine a grid to buy: the same three levels as the run's fidelity level (case.level).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MeshLevel {
    /// Cells twice as large: a quick look.
    Draft,
    #[default]
    Standard,
    /// Cells half as large: numbers to hand over.
    Final,
}

impl MeshLevel {
    /// Standard: what a mesh is sized for unless its case says otherwise.
    pub fn is_standard(&self) -> bool {
        *self == MeshLevel::Standard
    }

    /// Factor on cell sizes.
    pub fn cell_factor(self) -> f64 {
        match self {
            MeshLevel::Draft => 2.0,
            MeshLevel::Standard => 1.0,
            MeshLevel::Final => 0.5,
        }
    }

    /// The base size an automated mesh takes in a flow round parts `length` long, m: a fifth of that at Standard. With whole
    /// cells of it the drag of a car then lies 7 % from that of the next fidelity, and with a quarter 17 %.
    pub fn base_size(self, length: f64) -> f64 {
        length / 5.0 * self.cell_factor()
    }
}

/// The mesh plan of a sea region: how big the sea is, the refinement band around the free
/// surface and the fine zone around the hull (the overset mesh), all automatic from the hull
/// length, the drop height and the sea state, and all overridable. The mesher builds the
/// background mesh fine in the band and coarser outwards, and the hull zone as its own mesh.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SeaMesh {
    /// Hull length overall, m (from the hull geometry when it is read).
    pub hull_length: f64,
    /// Height of the drop above calm water, m.
    pub drop_height: f64,
    /// Waves in the sea (a larger sea so they develop); false: calm water.
    #[serde(default)]
    pub waves: bool,
    /// Grid level; changes with case.level.
    #[serde(default)]
    pub level: MeshLevel,
    /// Sea length along the launch direction (x), m.
    pub domain_length: Resolved<f64>,
    /// Sea width (y), m.
    pub domain_width: Resolved<f64>,
    /// Water depth below calm water, m.
    pub domain_depth: Resolved<f64>,
    /// Air height above calm water, m.
    pub domain_height: Resolved<f64>,
    /// Half thickness of the fine band around the free surface, m.
    pub band: Resolved<f64>,
    /// Cell size in the free-surface band, m.
    pub band_cell: Resolved<f64>,
    /// Cells grow by this factor per layer away from the band, up to the far field.
    pub growth: f64,
    /// Margin of the hull zone (overset mesh) around the hull, m.
    pub hull_zone: Resolved<f64>,
    /// Cell size in the hull zone, m.
    pub hull_cell: Resolved<f64>,
    /// Which pose of the boat the sea is drawn around: the hand-off pose (default), so the
    /// free-surface band is level in world coordinates when the CFD starts.
    #[serde(default)]
    pub pose: Resolved<SeaPose>,
    /// Radius of the isotropic refinement where the boat meets the water, m.
    #[serde(default)]
    pub entry_radius: Resolved<f64>,
    /// Cell size (all directions) in the entry refinement, m.
    #[serde(default)]
    pub entry_cell: Resolved<f64>,
    /// How the mesh follows the boat: the whole sea turns with it, or an overset hull zone
    /// moves through a still sea.
    #[serde(default)]
    pub body_mesh_motion: Resolved<BodyMeshMotion>,
    /// Background (sea) cell size around the hull zone, m: matched to the hull zone's outer
    /// cells so the overset hand-over between the two meshes is smooth.
    #[serde(default)]
    pub background_cell_at_hull_zone: Resolved<f64>,
}

/// How the mesh follows a moving body.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BodyMeshMotion {
    /// The whole mesh moves rigidly with the body (one body, calm water, small pitch change).
    #[default]
    WholeDomain,
    /// The hull zone mesh moves with the body over a still background (waves, large pitch
    /// change, several bodies).
    Overset,
}

/// Cells of each size before the size doubles, for a geometric growth factor per layer.
pub fn buffer_layers_for_growth(growth: f64) -> usize {
    if growth <= 1.0 {
        return 8;
    }
    (2f64.ln() / growth.ln()).round().clamp(1.0, 8.0) as usize
}

/// The boat pose a sea mesh is drawn around.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SeaPose {
    /// Where the CFD takes over from the launch (`StartPose::state`): the band is level at the
    /// start, the first mesh update is the identity, and the mesh turns with the boat from there.
    #[default]
    HandOff,
    /// As the hull geometry is drawn (`StartPose::reference`): the cells lie along the level boat, and
    /// are turned with it to where the launch leaves it before the run starts.
    Drawn,
}

/// Above this expected pitch change the free-surface band, turning with the boat, tilts too far.
pub const SEA_PITCH_LIMIT_DEG: f64 = 15.0;

impl SeaMesh {
    pub fn new(hull_length: f64, drop_height: f64, waves: bool, level: MeshLevel) -> SeaMesh {
        let mut m = SeaMesh {
            hull_length,
            drop_height,
            waves,
            level,
            domain_length: Resolved::auto(0.0, "", "", vec![]),
            domain_width: Resolved::auto(0.0, "", "", vec![]),
            domain_depth: Resolved::auto(0.0, "", "", vec![]),
            domain_height: Resolved::auto(0.0, "", "", vec![]),
            band: Resolved::auto(0.0, "", "", vec![]),
            band_cell: Resolved::auto(0.0, "", "", vec![]),
            growth: 1.2,
            hull_zone: Resolved::auto(0.0, "", "", vec![]),
            hull_cell: Resolved::auto(0.0, "", "", vec![]),
            pose: Resolved::default(),
            entry_radius: Resolved::auto(0.0, "", "", vec![]),
            entry_cell: Resolved::auto(0.0, "", "", vec![]),
            body_mesh_motion: Resolved::default(),
            background_cell_at_hull_zone: Resolved::auto(0.0, "", "", vec![]),
        };
        m.refresh();
        m
    }

    /// The automatic values for the current inputs (locked values stay).
    pub fn auto_values(&self) -> [Resolved<f64>; 10] {
        let l = self.hull_length.max(0.1);
        let h = self.drop_height.max(0.0);
        let f = self.level.cell_factor();
        let li = || Input::new("hull length L", format!("{l:.3} m"));
        let hi = || Input::new("drop height H", format!("{h:.3} m"));
        let sea = || Input::new("sea", if self.waves { "waves" } else { "calm water" });
        let lev = || Input::new("mesh level", format!("{:?}", self.level));
        let wave_factor = if self.waves { 1.5 } else { 1.0 };
        let length = (10.0 * l + 2.0 * h).max(100.0) * wave_factor;
        [
            Resolved::auto(
                length,
                "sea.length",
                "10 L + 2 H, at least 100 m, so the dive, the forward run and the first waves stay clear of the sides; ×1.5 with waves",
                vec![li(), hi(), sea()],
            ),
            Resolved::auto(
                0.8 * length,
                "sea.width",
                "0.8 × the sea length: the boat runs along x, the waves spread to the sides",
                vec![Input::new("sea length", format!("{length:.1} m"))],
            ),
            Resolved::auto((4.0 * l).max(0.8 * h + 2.0 * l), "sea.depth", "the larger of 4 L and 0.8 H + 2 L: room for the dive and its rebound", vec![li(), hi()]),
            Resolved::auto(h + 2.0 * l, "sea.height", "H + 2 L: the boat starts on the ramp, H above the water, with air above it", vec![li(), hi()]),
            Resolved::auto(
                (0.3 * l).max(0.5) * if self.waves { 2.0 } else { 1.0 },
                "sea.band",
                "±0.3 L (at least ±0.5 m) around calm water, doubled with waves: splash and the bow wave stay in fine cells",
                vec![li(), sea()],
            ),
            Resolved::auto(l / 80.0 * f, "sea.band_cell", "L/80 at Standard (×2 Draft, ×0.5 Final): resolves the spray sheet and the wave the drop makes", vec![li(), lev()]),
            Resolved::auto((0.3 * l).max(0.5), "hull.zone", "0.3 L around the hull (at least 0.5 m): room for the overset fringe and the boundary layer", vec![li()]),
            Resolved::auto(l / 150.0 * f, "hull.cell", "L/150 at Standard (×2 Draft, ×0.5 Final): slamming pressures need fine cells on the hull", vec![li(), lev()]),
            Resolved::auto(
                0.5 * l,
                "sea.entry_radius",
                "0.5 L around the point where the boat meets calm water: splash makes the surface steep there in every direction",
                vec![li()],
            ),
            Resolved::auto(
                l / 80.0 * f,
                "sea.entry_cell",
                "the band cell size, in all directions (the band itself is coarser sideways)",
                vec![Input::new("band cell", format!("{:.4} m", l / 80.0 * f)), lev()],
            ),
        ]
    }

    /// The automatic mesh motion: overset with waves (the band must stay level while the boat
    /// pitches and rolls), else the whole sea moves with the boat.
    pub fn auto_mesh_motion(&self) -> Resolved<BodyMeshMotion> {
        let sea = Input::new("sea", if self.waves { "waves" } else { "calm water" });
        if self.waves {
            Resolved::auto(BodyMeshMotion::Overset, "motion.mesh", "overset with waves: the hull zone moves and the sea with its free-surface band stays level (MOT-06)", vec![sea])
        } else {
            Resolved::auto(BodyMeshMotion::WholeDomain, "motion.mesh", "the whole sea moves with the boat in calm water: simplest and robust for one body (MOT-04)", vec![sea])
        }
    }

    /// The automatic pose: the hand-off pose.
    pub fn auto_pose() -> Resolved<SeaPose> {
        Resolved::auto(
            SeaPose::HandOff,
            "sea.pose",
            "drawn around the boat where the CFD takes over from the launch, so the free-surface band is level at the start; the whole sea then turns with the boat",
            vec![],
        )
    }

    /// Recompute every value that is not locked.
    pub fn refresh(&mut self) {
        let [a, b, c, d, e, f, g, h, i, j] = self.auto_values();
        self.domain_length.refresh(a);
        self.domain_width.refresh(b);
        self.domain_depth.refresh(c);
        self.domain_height.refresh(d);
        self.band.refresh(e);
        self.band_cell.refresh(f);
        self.hull_zone.refresh(g);
        self.hull_cell.refresh(h);
        self.entry_radius.refresh(i);
        self.entry_cell.refresh(j);
        self.pose.refresh(Self::auto_pose());
        self.body_mesh_motion.refresh(self.auto_mesh_motion());
        self.background_cell_at_hull_zone.refresh(self.auto_background_cell_at_hull_zone());
    }

    /// Cells of each size before the size doubles, for the plan's growth factor per layer: the
    /// mesher keeps this many cells of a size, so 1.2 per layer doubles in about 4.
    pub fn buffer_layers(&self) -> usize {
        buffer_layers_for_growth(self.growth)
    }

    /// The cell size at the outside of the hull zone mesh, m: the hull cell, doubled as often
    /// as the growth allows across the zone margin (`buffer_layers` cells of each size). The
    /// mesher makes the hull zone's root cells this size, and the sea matches it around the zone.
    pub fn hull_zone_outer_cell(&self) -> f64 {
        let (h, d) = (self.hull_cell.value, self.hull_zone.value);
        if !(h > 0.0 && d > 0.0) {
            return h.max(0.0);
        }
        let n = self.buffer_layers() as f64;
        // sizes up to h·2^m reach n·h·(2^(m+1) − 2) from the hull
        let m = ((d / (n * h) + 2.0).log2().ceil() as i32 - 1).max(0);
        h * 2f64.powi(m)
    }

    /// The automatic background cell around the hull zone: the hull zone's outer cell (taken
    /// from the zone and hull cell as they are now, set by you or not).
    pub fn auto_background_cell_at_hull_zone(&self) -> Resolved<f64> {
        Resolved::auto(
            self.hull_zone_outer_cell(),
            "sea.background_at_hull_zone",
            "the hull zone's outer cell size (the hull cell, doubled as often as the growth allows across the zone margin), so the sea and the hull zone hand over between cells of the same size",
            vec![
                Input::new("hull zone", format!("{:.3} m", self.hull_zone.value)),
                Input::new("hull cell", format!("{:.4} m", self.hull_cell.value)),
                Input::new("growth", format!("{} per layer ({} cells of each size)", self.growth, self.buffer_layers())),
            ],
        )
    }

    /// The same sea as a [`Domain`] around the hull, in metres: half the length and the width
    /// beyond the hull to each side, the water's depth below and the air's height above.
    pub fn domain(&self) -> Domain {
        let l = self.hull_length.max(0.1);
        let free = |total: f64| ((total - l) / 2.0).max(0.0);
        let (length, width) = (free(self.domain_length.value), free(self.domain_width.value));
        let sides = [length, length, width, width, self.domain_depth.value, self.domain_height.value];
        Domain { unit: DomainUnit::Metres, ..Domain::part_lengths(sides) }
    }
}

/// A fluid region ("Region" in STAR-CCM+, "Cell zone" in Fluent).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Region {
    pub name: String,
    /// Name of the physics it uses.
    pub physics: String,
    pub domain: Domain,
    pub boundaries: ObjectList<Boundary>,
    /// The mesh plan of a sea (lifeboat drops); sets the domain when present.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sea_mesh: Option<SeaMesh>,
    /// Volumes with physics of their own: porous media, propeller disks, rotating frames
    /// ([`crate::zones`]).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub zones: ObjectList<crate::zones::PhysicsZone>,
    /// Surfaces joined to each other as periodic pairs ([`crate::periodic`]).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub periodic: ObjectList<crate::periodic::PeriodicPair>,
    /// Surfaces joined to each other across non-matching faces ([`crate::periodic`]).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub interfaces: ObjectList<crate::periodic::MeshInterface>,
    /// The region's own start, in place of its physics' `initial` ("Initial Condition Option:
    /// Region Values" in STAR-CCM+, a patch of the cell zone in Fluent); None: its physics'.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<Initial>,
    #[serde(default)]
    pub provenance: Provenance,
}

impl Region {
    /// The inlet that sets a wind tunnel's free stream: the inlet on the tunnel's −X face, else
    /// the first inlet on one of its outer faces, else its first inlet (one on a part).
    pub fn main_inlet(&self) -> Option<&Boundary> {
        let inlet = |b: &&Boundary| matches!(b.kind, BoundaryKind::Inlet { .. });
        let on = |b: &Boundary, f: &dyn Fn(&str) -> bool| b.surfaces.iter().any(|s| f(s));
        self.boundaries
            .iter()
            .filter(inlet)
            .find(|b| on(b, &|s| s == "domain/x-"))
            .or_else(|| self.boundaries.iter().filter(inlet).find(|b| on(b, &|s| s.starts_with("domain/"))))
            .or_else(|| self.boundaries.iter().find(inlet))
    }

    /// The boundary that takes mesh surface `surface` in a run: the first one named after it or
    /// listing it in its Surfaces.
    pub fn boundary_for(&self, surface: &str) -> Option<&Boundary> {
        self.boundaries.iter().find(|b| b.name == surface || b.surfaces.iter().any(|s| s == surface))
    }

    /// The boundary that `surface` of boundary `name` has when it is to be of type `to`: that one where it covers no other
    /// surface or is of that type already, else a new one beside it with the same settings, named after the surface. With it
    /// what was done, where it was split off.
    fn boundary_of_its_own(&mut self, name: &str, surface: &str, to: BoundaryType) -> Result<(String, Option<Change>), String> {
        let list = |all: &[String]| all.iter().map(|s| surface_label(s)).collect::<Vec<_>>().join(", ");
        let i = self.boundaries.find(name).ok_or_else(|| format!("no boundary named \"{name}\""))?;
        let b = &mut self.boundaries.0[i];
        let k = b.surfaces.iter().position(|s| s == surface).ok_or_else(|| match b.surfaces.as_slice() {
            [] => format!("boundary \"{name}\" does not cover \"{surface}\": it covers no surface"),
            all => format!("boundary \"{name}\" does not cover \"{surface}\": it covers {}", all.join(", ")),
        })?;
        if b.surfaces.len() == 1 || b.kind.type_of() == to {
            return Ok((name.into(), None));
        }
        let mut own = Boundary { surfaces: vec![b.surfaces.remove(k)], ..b.clone() };
        // both are changed by you now: the template that made the one keeps its hands off them
        b.provenance.touch();
        own.provenance.touch();
        let left = list(&b.surfaces);
        let label = surface_label(surface);
        own.name = match (surface.starts_with("domain/"), self.boundaries.find(&label)) {
            (true, _) => self.boundaries.unique_name(&format!("{name} {label}")),
            (false, None) => label.clone(),
            // (two parts may each have an "Opening 1")
            (false, Some(_)) => self.boundaries.unique_name(&surface.replace('/', " ")),
        };
        let made = own.name.clone();
        self.boundaries.0.insert(i + 1, own);
        Ok((made.clone(), Some(Change { field: "Boundary".into(), value: made, reason: format!("{label} has a boundary of its own now, and \"{name}\" keeps {left}") })))
    }

    /// What the sides of the box that [`Region::open`] opened are called, with its floor, and its top.
    pub const OPEN_SIDES: &'static str = "Open sides";
    pub const OPEN_TOP: &'static str = "Open top";

    /// Open the box around the parts to fluid at rest, where gravity is `g`: a total pressure of zero on its sides and its floor,
    /// and a top that lets out what rises. A ground or another wall that is no slip wall stays, and so do symmetry planes, sides
    /// that are joined to another, and those of `except`. A top that is the only side to open lets fluid in from rest as well, and
    /// with `from_above` it is one of the sides: what sinks draws fluid down after it. What was done: nothing where all of them are
    /// open like that already.
    ///
    /// Outlets all round would not do. What comes back in through one gets its speed for nothing, so that an even stream of any
    /// speed through the box is as good an answer as none, and one grows by itself and takes the heat away: a plate of 10 W got to
    /// 24 to 52 °C, by the size of the box, which a total pressure and a top that lets nothing back in leave at 57 °C in all of them.
    fn open(&mut self, g: [f64; 3], except: &[String], from_above: bool) -> Result<Vec<Change>, String> {
        let name = &self.name;
        if self.domain.is_inside() {
            return Err(format!("the fluid of region \"{name}\" is inside the parts: there is no box around them to open"));
        }
        let has = |b: &Boundary, side: &str| b.surfaces.iter().any(|s| s == side);
        let open = self.sides_to_open(except);
        // the side that gravity points away from most
        let a = (1..3).fold(0, |a, b| if g[b].abs() > g[a].abs() { b } else { a });
        let top = DOMAIN_SURFACES[2 * a + usize::from(g[a] < 0.0)];
        let (above, round): (Vec<&str>, Vec<&str>) = open.iter().copied().partition(|d| *d == top && !from_above);
        if open.is_empty() {
            return Err(format!("region \"{name}\" has no side to open: they are walls, symmetry planes or joined to another side. Give one another type first (boundary.type)"));
        }
        let of = |d: &str| self.boundaries.iter().find(|b| has(b, d));
        let lets_out = |b: &Boundary| b.kind == BoundaryKind::Outlet { pressure: 0.0 } && b.backflow == Backflow::Prevent;
        let alone = round.is_empty();
        if round.iter().all(|d| of(d).is_some_and(|b| b.kind.draws_from_rest())) && above.iter().all(|d| of(d).is_some_and(|b| if alone { b.kind.draws_from_rest() } else { lets_out(b) })) {
            return Ok(vec![]);
        }

        // the new ones stand where the first of those that had the sides stood
        let at = self.boundaries.iter().position(|b| open.iter().any(|d| has(b, d))).unwrap_or(0);
        self.boundaries.0.retain_mut(|b| {
            let had = b.surfaces.len();
            b.surfaces.retain(|s| !open.contains(&s.as_str()));
            if b.surfaces.len() < had {
                b.provenance.touch();
            }
            had == 0 || !b.surfaces.is_empty()
        });
        let mut add = |k: usize, name: &str, sides: &[&str], kind: BoundaryKind, backflow: Backflow, why: &str| {
            let name = self.boundaries.unique_name(name);
            let surfaces: Vec<String> = sides.iter().map(|s| s.to_string()).collect();
            let told = surfaces.iter().map(|s| surface_label(s)).collect::<Vec<_>>().join(", ");
            self.boundaries.0.insert(at + k, Boundary { surfaces, kind, backflow, ..Boundary::default_wall(&name) });
            Change { field: "Boundary".into(), value: name, reason: format!("{told}: {why}") }
        };
        let rest = BoundaryKind::TotalPressureInlet { total_pressure: 0.0, direction: None, temperature: None };
        if alone {
            return Ok(vec![add(0, Region::OPEN_TOP, &above, rest, Backflow::Normal, "what rises leaves, and what comes in comes from rest")]);
        }
        let mut done = vec![add(0, Region::OPEN_SIDES, &round, rest, Backflow::Normal, "what comes in comes from rest")];
        if !above.is_empty() {
            done.push(add(1, Region::OPEN_TOP, &above, BoundaryKind::Outlet { pressure: 0.0 }, Backflow::Prevent, "what rises leaves, and nothing comes back in"));
        }
        Ok(done)
    }

    /// The sides of the box around the parts that [`Region::open`] opens.
    fn sides_to_open(&self, except: &[String]) -> Vec<&'static str> {
        let has = |b: &Boundary, side: &str| b.surfaces.iter().any(|s| s == side);
        // (one wall all round is no ground: it is what a new region starts with)
        let stays = |b: &Boundary| match b.kind {
            BoundaryKind::Wall { slip } => !slip && !DOMAIN_SURFACES.iter().all(|d| has(b, d)),
            _ => b.kind == BoundaryKind::Symmetry,
        };
        let kept = |d: &str| except.iter().any(|s| s == d) || self.joins(d) || self.boundaries.iter().any(|b| stays(b) && has(b, d));
        DOMAIN_SURFACES.into_iter().filter(|d| !kept(d)).collect()
    }

    /// Whether the box around the parts has a side that can open to the surroundings, besides those of `except`.
    pub fn has_sides_to_open(&self, except: &[String]) -> bool {
        !self.domain.is_inside() && !self.sides_to_open(except).is_empty()
    }

    /// Whether mesh surface `surface` is a side of a periodic pair or a mesh interface, which
    /// join it to another surface instead of a boundary.
    pub fn joins(&self, surface: &str) -> bool {
        let on = |a: &[String], b: &[String]| a.iter().chain(b).any(|s| s == surface);
        self.periodic.iter().any(|p| on(&p.side_a, &p.side_b)) || self.interfaces.iter().any(|i| on(&i.side_a, &i.side_b))
    }
}

/// How a body may move.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BodyMotion {
    Fixed,
    /// Moves under fluid forces and gravity ("DFBI" in STAR-CCM+, "6DOF" in Fluent). `dofs` =
    /// x, y, z translation, then roll, pitch, yaw; false locks that motion.
    Free {
        dofs: [bool; 6],
    },
}

/// A rigid body made of part surfaces, with mass properties.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Body {
    pub name: String,
    /// Surfaces that belong to the body, "<part>/<surface>".
    pub surfaces: Vec<String>,
    /// kg
    pub mass: f64,
    /// Centre of gravity, m.
    pub cg: [f64; 3],
    /// Moments of inertia about the CG along the body axes, kg·m².
    pub inertia: [f64; 3],
    pub motion: BodyMotion,
    /// Starting speed, m/s, when there is no launch (with a launch, the launch phase gives it).
    #[serde(default)]
    pub initial_velocity: [f64; 3],
    /// Launch from a ramp (free-fall lifeboats): the launch phase is computed before the CFD
    /// starts, and its end state is where the CFD takes over.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub launch: Option<Launch>,
    /// Mooring lines and spring couplings that hold the body ([`crate::mooring`]).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub mooring: ObjectList<crate::mooring::MooringLine>,
    #[serde(default)]
    pub provenance: Provenance,
}

/// A ramp launch. Typical values are filled in automatically and say so.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Launch {
    /// Ramp angle below horizontal, rad.
    pub ramp_angle: f64,
    /// Height of the ramp end above calm water, m (the drop height).
    pub ramp_end_height: f64,
    /// How far the boat slides along the ramp before its CG is over the ramp end, m.
    pub slide_length: f64,
    /// Skid-on-ramp friction coefficient.
    pub friction: Resolved<f64>,
    /// Air drag coefficient × frontal area, m².
    pub drag_area: Resolved<f64>,
    /// Height of the lowest hull point above the water where the CFD takes over, m.
    pub handoff_height: Resolved<f64>,
}

impl Launch {
    pub fn new(ramp_angle: f64, ramp_end_height: f64, slide_length: f64) -> Launch {
        Launch {
            ramp_angle,
            ramp_end_height,
            slide_length,
            friction: Resolved::auto(0.07, "launch.friction", "typical value for steel skids on a greased steel ramp (0.05–0.1)", vec![]),
            drag_area: Resolved::auto(0.0, "launch.drag_area", "air drag neglected during the short launch", vec![]),
            handoff_height: Resolved::auto(
                0.4,
                "launch.handoff",
                "the CFD starts when the lowest hull point is 0.4 m above the water, well before impact",
                vec![Input::new("drop height", format!("{ramp_end_height} m"))],
            ),
        }
    }
}

/// Hull pressure panels: a grid of patches on a body's surfaces whose average pressure is
/// recorded through the run (slamming loads), independent of the mesh.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Panels {
    pub name: String,
    pub body: String,
    /// Surfaces covered, "<part>/<surface>".
    pub surfaces: Vec<String>,
    /// Panel edge length, m.
    pub size: Resolved<f64>,
    #[serde(default)]
    pub provenance: Provenance,
}

impl Panels {
    /// The automatic panel size.
    pub fn auto_size() -> Resolved<f64> {
        Resolved::auto(0.25, "panels.size", "about 0.25 m panels, fine enough for slamming peaks on a 6–12 m hull", vec![])
    }
}

/// A named coordinate frame ("Coordinate system" in STAR-CCM+): ship, body or wave frames.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Frame {
    pub name: String,
    /// Cartesian (X, Y, Z along the axes) or cylindrical (radius, angle and height about the
    /// Z axis, with angle 0 along the X axis). Left out in files from before cylindrical frames
    /// means Cartesian.
    #[serde(default, skip_serializing_if = "FrameKind::is_cartesian")]
    pub kind: FrameKind,
    /// The body it moves with; None for a frame fixed in space.
    #[serde(default)]
    pub body: Option<String>,
    pub origin: [f64; 3],
    /// Direction of the frame's x axis.
    pub x: [f64; 3],
    /// Direction of the frame's z axis; y = z × x completes a right-handed frame.
    pub z: [f64; 3],
    #[serde(default)]
    pub provenance: Provenance,
}

/// How a [`Frame`] reads vectors: along its X, Y and Z axes, or as radial, tangential and axial
/// components about its Z axis (STAR-CCM+: Cartesian and Cylindrical coordinate systems; Fluent:
/// Cartesian and Local Cylindrical).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum FrameKind {
    #[default]
    Cartesian,
    Cylindrical,
}

impl FrameKind {
    pub fn is_cartesian(&self) -> bool {
        *self == FrameKind::Cartesian
    }

    pub fn label(self) -> &'static str {
        match self {
            FrameKind::Cartesian => "Cartesian",
            FrameKind::Cylindrical => "Cylindrical",
        }
    }
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The name that means no frame: the lab (global) axes.
pub const LAB_FRAME: &str = "Lab";

impl Frame {
    /// The lab frame: the global axes, as a Cartesian frame at the origin.
    pub fn lab() -> Frame {
        Frame { name: LAB_FRAME.into(), kind: FrameKind::Cartesian, body: None, origin: [0.0; 3], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0], provenance: Provenance::default() }
    }

    /// Its unit axes `[x, y, z]` in the lab, made at right angles (the Z axis stays, the X axis
    /// is straightened against it). None when an axis is zero or they lie along each other.
    pub fn axes(&self) -> Option<[[f64; 3]; 3]> {
        let z = unit(self.z)?;
        let x = unit(self.x)?;
        let x = unit([0, 1, 2].map(|i| x[i] - dot(x, z) * z[i]))?;
        Some([x, cross3(z, x), z])
    }

    /// A lab point `p` in this frame: its X, Y and Z, or for a cylindrical frame its radius, its
    /// angle (rad, from the frame's X axis towards its Y axis, −π to π) and its height along Z.
    pub fn point_to_local(&self, p: [f64; 3]) -> Option<[f64; 3]> {
        let a = self.axes()?;
        let d = [0, 1, 2].map(|i| p[i] - self.origin[i]);
        let l = [dot(d, a[0]), dot(d, a[1]), dot(d, a[2])];
        Some(match self.kind {
            FrameKind::Cartesian => l,
            FrameKind::Cylindrical => [l[0].hypot(l[1]), l[1].atan2(l[0]), l[2]],
        })
    }

    /// The lab point at `local` in this frame (the inverse of [`Frame::point_to_local`]).
    pub fn point_to_lab(&self, local: [f64; 3]) -> Option<[f64; 3]> {
        let a = self.axes()?;
        let l = match self.kind {
            FrameKind::Cartesian => local,
            FrameKind::Cylindrical => [local[0] * local[1].cos(), local[0] * local[1].sin(), local[2]],
        };
        Some([0, 1, 2].map(|i| self.origin[i] + l[0] * a[0][i] + l[1] * a[1][i] + l[2] * a[2][i]))
    }

    /// The unit axes of what the components of a vector at lab point `at` are along: the frame's
    /// X, Y and Z, or at `at` the radial, tangential and axial directions (a point on the axis
    /// has no radial direction: the frame's X axis stands in, as at angle 0).
    pub fn component_axes(&self, at: [f64; 3]) -> Option<[[f64; 3]; 3]> {
        let a = self.axes()?;
        if self.kind == FrameKind::Cartesian {
            return Some(a);
        }
        let d = [0, 1, 2].map(|i| at[i] - self.origin[i]);
        let (lx, ly) = (dot(d, a[0]), dot(d, a[1]));
        let (c, s) = if lx.hypot(ly) > 1e-12 { (lx / lx.hypot(ly), ly / lx.hypot(ly)) } else { (1.0, 0.0) };
        let radial = [0, 1, 2].map(|i| c * a[0][i] + s * a[1][i]);
        let tangential = [0, 1, 2].map(|i| -s * a[0][i] + c * a[1][i]);
        Some([radial, tangential, a[2]])
    }

    /// The components of lab vector `v` at lab point `at` in this frame: along its axes, or
    /// radial, tangential and axial.
    pub fn vector_to_local(&self, v: [f64; 3], at: [f64; 3]) -> Option<[f64; 3]> {
        let a = self.component_axes(at)?;
        Some([dot(v, a[0]), dot(v, a[1]), dot(v, a[2])])
    }

    /// The lab vector whose components in this frame at lab point `at` are `v` (`None`: at the
    /// frame's X axis, where a cylindrical frame's angle is 0; it makes no difference to a
    /// Cartesian frame).
    pub fn vector_to_lab(&self, v: [f64; 3], at: Option<[f64; 3]>) -> Option<[f64; 3]> {
        let at = at.unwrap_or_else(|| self.point_to_lab([1.0, 0.0, 0.0]).unwrap_or(self.origin));
        let a = self.component_axes(at)?;
        Some([0, 1, 2].map(|i| v[0] * a[0][i] + v[1] * a[1][i] + v[2] * a[2][i]))
    }

    /// What is wrong with the frame's axes, if anything.
    pub fn problem(&self) -> Option<String> {
        axes_problem(self.x, self.z, "x", "z")
    }
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Two axes that should be perpendicular unit directions: None if fine, else what is wrong.
fn axes_problem(a: [f64; 3], b: [f64; 3], an: &str, bn: &str) -> Option<String> {
    if norm(a) < 1e-12 || norm(b) < 1e-12 {
        return Some(format!("{an} or {bn} is zero; give a direction"));
    }
    let c = dot(a, b) / (norm(a) * norm(b));
    (c.abs() > 0.02).then(|| format!("{an} and {bn} are not at right angles ({:.0}° apart); check the directions", c.clamp(-1.0, 1.0).acos().to_degrees()))
}

impl Body {
    pub fn free(&self) -> bool {
        matches!(&self.motion, BodyMotion::Free { dofs } if dofs.iter().any(|&d| d))
    }
}

named!(Material, Continuum, Part, Boundary, Region, Body, Panels, Frame);

/// Objects that remember whether a template made them.
pub trait Provenanced {
    fn provenance(&self) -> &Provenance;
    fn provenance_mut(&mut self) -> &mut Provenance;
}

macro_rules! provenanced {
    ($($t:ty),*) => {$(
        impl Provenanced for $t {
            fn provenance(&self) -> &Provenance {
                &self.provenance
            }
            fn provenance_mut(&mut self) -> &mut Provenance {
                &mut self.provenance
            }
        }
    )*};
}

provenanced!(Material, Continuum, Part, Boundary, Region, Body, Panels, Frame);

/// Replace the objects of `list` that a template made and nobody touched with their new
/// version from `fresh`, with the values you locked in them ([`remake`]). Objects the user
/// changed are kept; when the template's own version changed (`old` → `fresh`), they are named
/// in the conflicts. Returns whether a locked value was kept.
fn rebuild<T: Named + Provenanced + Clone + PartialEq + Serialize + serde::de::DeserializeOwned>(
    list: &mut ObjectList<T>,
    old: &ObjectList<T>,
    fresh: &ObjectList<T>,
    what: &str,
    conflicts: &mut Vec<String>,
) -> bool {
    let mut kept = false;
    for f in fresh.iter() {
        let Some(i) = list.find(f.name()) else { continue };
        let o = list.get_mut(i).unwrap();
        if o.provenance().rebuildable() {
            kept |= remake(o, f, what, f.name(), conflicts);
        } else if matches!(o.provenance(), Provenance::UserModified { .. }) && old.by_name(f.name()) != Some(f) {
            if same_but_provenance(o, f) {
                // your change is what the template makes now (an inlet speed you set, which the
                // tunnel's speed then followed): the object is the template's again
                *o.provenance_mut() = f.provenance().clone();
            } else {
                conflicts.push(format!(
                    "{what} \"{}\" was changed by you, so it did not follow the template's new inputs; set what should follow with {} (value.list with changed_only shows what you changed from the template)",
                    f.name(),
                    set_command(what)
                ));
            }
        }
    }
    kept
}

/// The command that sets an object of the kind `what` ([`rebuild`] names it so).
fn set_command(what: &str) -> &'static str {
    match what {
        "material" => "material.set",
        "physics" => "physics.set",
        "boundary" => "boundary.set",
        "region" => "region.set",
        "part" => "part.set",
        "body" => "body.set",
        "panels" => "panels.set",
        "frame" => "frame.set",
        _ => "its own set command",
    }
}

/// Whether `a` and `b` are the same object but for where they came from.
fn same_but_provenance<T: Serialize>(a: &T, b: &T) -> bool {
    let strip = |x: &T| {
        let mut j = serde_json::to_value(x).unwrap_or_default();
        if let Some(m) = j.as_object_mut() {
            m.remove("provenance");
        }
        j
    };
    strip(a) == strip(b)
}

/// Make `o`, an object the template made that you did not change, the template's new version
/// `fresh`, with the values you locked in `o` ([`keep_locked`]); whether it kept any. Locked
/// values that cannot be kept are named in the conflicts, and `o` is then `fresh` as it is.
fn remake<T: Clone + Serialize + serde::de::DeserializeOwned>(o: &mut T, fresh: &T, what: &str, name: &str, conflicts: &mut Vec<String>) -> bool {
    match keep_locked(o, fresh) {
        Ok(Some(kept)) => {
            *o = kept;
            true
        }
        Ok(None) => {
            *o = fresh.clone();
            false
        }
        Err(e) => {
            *o = fresh.clone();
            conflicts.push(format!("{what} \"{name}\" followed the template's new inputs, but the values you locked in it ({e}) could not be kept; set them again"));
            false
        }
    }
}

/// `fresh`, the template's object made again for new inputs, with the values locked in `now`
/// (one you set with `value.set`, or an automatic one you locked) where `fresh` has them
/// unlocked or leaves them out (an optional value the template does not make); `None` when
/// `now` has no such value. Locked values are kept when automatic rules run again, also when
/// the template makes their object again. The two are compared as their case-file trees,
/// fields by name and lists by position; a locked value inside a part of `now` that the fresh
/// object does not have (another kind of boundary, say) goes with the old object. The plain
/// settings the locked values decide ([`SET_BY_LOCKS`]) go with them. An error naming the
/// locked values when the result does not read back: a locked number that is not finite,
/// which the tree holds as nothing.
fn keep_locked<T: Serialize + serde::de::DeserializeOwned>(now: &T, fresh: &T) -> Result<Option<T>, String> {
    // the setup's objects always have a tree (the case file is written from it); one without
    // could hold no lock to carry
    let (Ok(now), Ok(mut tree)) = (serde_json::to_value(now), serde_json::to_value(fresh)) else {
        return Ok(None);
    };
    let mut carried = vec![];
    carry_locked(&now, &mut tree, "", &mut carried);
    if carried.is_empty() {
        return Ok(None);
    }
    serde_json::from_value(tree).map(Some).map_err(|_| carried.join(", "))
}

/// Plain settings that the values locked next to them decide, so they go with those values:
/// an inlet's turbulence is given by its length scale or its viscosity ratio, whichever you
/// set.
const SET_BY_LOCKS: &[&str] = &["specification"];

/// Put the locked resolved values of `now` into `fresh` where `fresh` has them unlocked or
/// leaves them out, and add where each was (`at` and the fields below it, joined by dots) to
/// `carried`.
fn carry_locked(now: &serde_json::Value, fresh: &mut serde_json::Value, at: &str, carried: &mut Vec<String>) {
    use serde_json::Value;
    if let (Some(locked), Some(fresh_locked)) = (resolved_locked(now), resolved_locked(fresh)) {
        if locked && !fresh_locked {
            *fresh = now.clone();
            carried.push(at.to_string());
        }
        return;
    }
    let field = |k: &str| if at.is_empty() { k.to_string() } else { format!("{at}.{k}") };
    match (now, fresh) {
        (Value::Object(now), Value::Object(fresh)) => {
            let before = carried.len();
            for (k, f) in fresh.iter_mut() {
                if let Some(n) = now.get(k) {
                    carry_locked(n, f, &field(k), carried);
                }
            }
            for (k, n) in now {
                if !fresh.contains_key(k) && resolved_locked(n) == Some(true) {
                    fresh.insert(k.clone(), n.clone());
                    carried.push(field(k));
                }
            }
            if carried.len() > before {
                for &k in SET_BY_LOCKS {
                    if let (Some(n), Some(f)) = (now.get(k), fresh.get_mut(k)) {
                        *f = n.clone();
                    }
                }
            }
        }
        (Value::Array(now), Value::Array(fresh)) => {
            for (i, (n, f)) in now.iter().zip(fresh.iter_mut()).enumerate() {
                carry_locked(n, f, &format!("{at}[{i}]"), carried);
            }
        }
        _ => {}
    }
}

/// Whether `v` is a [`Resolved`] value as its case-file tree has it, and then whether it is
/// locked.
fn resolved_locked(v: &serde_json::Value) -> Option<bool> {
    let m = v.as_object()?;
    if m.len() != 3 || !m.contains_key("value") || !m.get("source")?.is_object() {
        return None;
    }
    m.get("locked")?.as_bool()
}

/// What is simulated.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Setup {
    /// Materials of this case; names not found here are looked up in the built-in library.
    #[serde(default)]
    pub materials: ObjectList<Material>,
    #[serde(default)]
    pub parts: ObjectList<Part>,
    #[serde(default)]
    pub physics: ObjectList<Continuum>,
    #[serde(default)]
    pub regions: ObjectList<Region>,
    #[serde(default)]
    pub bodies: ObjectList<Body>,
    #[serde(default)]
    pub panels: ObjectList<Panels>,
    #[serde(default)]
    pub frames: ObjectList<Frame>,
    /// Solids that conduct heat and exchange it with the fluid (conjugate heat transfer),
    /// [`crate::solid`].
    #[serde(default, skip_serializing_if = "no_solids")]
    pub solids: ObjectList<Solid>,
    /// The joints between solids that touch ([`crate::solid::SolidContact`]); two that are not here
    /// pass heat where they touch as if they were one piece.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub solid_contacts: Vec<SolidContact>,
    /// Structures coupled to the flow (fluid–structure interaction).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub fsi: ObjectList<crate::fsi::FsiCoupling>,
    /// Sources of Lagrangian particles (used by physics with the particle model on).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    pub injectors: ObjectList<crate::particles::Injector>,
    /// Far-field noise: source surfaces, receivers and how the sound reaches them
    /// ([`crate::acoustics`]); None: the case computes no noise.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub acoustics: Option<crate::acoustics::Acoustics>,
    /// The surfaces of the case's imported meshes, which boundaries may list besides the
    /// parts' and the domain's. Not saved: the case fills it in from its meshes. Not in
    /// [`Setup::surfaces`]: a run makes walls of the parts' surfaces no boundary takes, while
    /// an imported mesh's surface needs a boundary.
    #[serde(skip)]
    pub mesh_surfaces: Vec<String>,
    /// Whether the solver runs on one of those meshes now, so that the region's boundaries are
    /// those of its surfaces and not the domain's sides. Not saved: filled in as they are.
    #[serde(skip)]
    pub file_mesh: bool,
    /// Inlets of a mesh the solver does not run on now, kept with their settings: the wind
    /// tunnel's while an imported mesh with an inlet of its own is used, and that one while a mesh
    /// made here is. They come back with their mesh (`Case::inlets_follow_the_mesh`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub other_inlets: Vec<Boundary>,
}

fn no_solids(l: &ObjectList<Solid>) -> bool {
    l.is_empty()
}

/// The undisturbed flow of a compressible region ([`Setup::free_stream`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FreeStream {
    pub gas: crate::gas::IdealGas,
    /// m/s
    pub velocity: [f64; 3],
    /// Absolute static pressure, Pa.
    pub pressure: f64,
    /// Static temperature, K.
    pub temperature: f64,
    /// kg/m³
    pub density: f64,
    pub mach: f64,
}

impl FreeStream {
    /// m/s
    pub fn speed(&self) -> f64 {
        self.velocity.iter().map(|v| v * v).sum::<f64>().sqrt()
    }
}

impl Setup {
    /// Every boundary the setup keeps, for a change of what they refer to (a surface or a table
    /// with a new name): the regions', and the inlets put aside ([`Setup::other_inlets`]).
    pub fn every_boundary_mut(&mut self) -> impl Iterator<Item = &mut Boundary> {
        self.regions.0.iter_mut().flat_map(|r| r.boundaries.0.iter_mut()).chain(self.other_inlets.iter_mut())
    }

    /// Know the case's imported meshes as the setup `was` does. For a setup read back from JSON,
    /// which does not have them ([`Setup::mesh_surfaces`], [`Setup::file_mesh`]).
    pub fn meshes_as_in(&mut self, was: &Setup) {
        self.mesh_surfaces.clone_from(&was.mesh_surfaces);
        self.file_mesh = was.file_mesh;
    }

    /// A material by name: the case's own first, then the library.
    pub fn material(&self, name: &str) -> Option<Material> {
        self.materials.by_name(name).cloned().or_else(|| material(name))
    }

    /// The model of physics `c` that does not run with an ideal gas, whose density follows its pressure, in words. With
    /// one of these the way out of a check is a change that leaves the density constant.
    pub fn needs_constant_density(&self, c: &Continuum) -> Option<&'static str> {
        let non_newtonian = matches!(&c.phases, Phases::Single { material } if self.material(material).is_some_and(|m| m.non_newtonian.is_some()));
        [
            (c.free_surface(), "a free surface"),
            (c.eulerian.is_some(), "the Eulerian multiphase model"),
            (c.mixture.is_some(), "the mixture model"),
            (c.species.as_ref().is_some_and(|s| s.reactions.is_some()), "reactions"),
            (!c.fires.is_empty(), "a fire"),
            (non_newtonian, "a non-Newtonian fluid"),
        ]
        .into_iter()
        .find_map(|(on, what)| on.then_some(what))
    }

    /// The ideal gas of a physics with that equation of state: `None` with constant density or
    /// two phases; an error says what is missing.
    pub fn gas(&self, physics: &Continuum) -> Option<Result<crate::gas::IdealGas, String>> {
        if physics.equation_of_state.is_constant_density() {
            return None;
        }
        let Phases::Single { material: name } = &physics.phases else {
            return Some(Err("an ideal gas with a free surface is not supported yet".into()));
        };
        match self.material(name) {
            Some(m) => physics.equation_of_state.gas(&m),
            None => Some(Err(format!("unknown material {name}"))),
        }
    }

    /// What is amiss with the openings of region `r`, whose fluid is inside the parts: an inlet
    /// needs a way out, and with neither something else must move the fluid.
    fn inside_issues(&self, r: &Region, node: &NodePath, v: &mut Vec<Issue>) {
        use BoundaryKind as K;
        let any = |f: &dyn Fn(&Boundary) -> bool| r.boundaries.iter().any(|b| !b.surfaces.is_empty() && f(b));
        let comes_in = any(&|b| matches!(b.kind, K::Inlet { .. } | K::MassFlowInlet { .. } | K::VolumeFlowInlet { .. } | K::TotalPressureInlet { .. } | K::WaveInlet));
        let goes_out = any(&|b| matches!(b.kind, K::Outlet { .. } | K::Outflow { .. } | K::CalmSea { .. } | K::FreeStream { .. }) || b.eulerian.is_some());
        let physics = self.physics.by_name(&r.physics);
        if comes_in && !goes_out {
            v.push(
                Issue::error(node.clone(), format!("the fluid of region \"{}\" is inside the parts, and it has an inlet but no outlet: what comes in cannot leave", r.name))
                    .rule("region.no_outlet")
                    .hint("Give another opening of the parts a boundary of type outlet (boundary.type), or close the inlet (a wall)."),
            );
        }
        let driven = !r.zones.is_empty()
            || !r.periodic.is_empty()
            || any(&|b| b.motion.is_some())
            || physics.is_some_and(|c| c.free_surface() || c.gravity.is_some() || c.energy.is_some() || !matches!(c.initial, Initial::Uniform { velocity } if velocity == [0.0; 3]))
            || !self.bodies.is_empty();
        if !comes_in && !goes_out && !driven {
            v.push(
                Issue::warning(node.clone(), format!("nothing moves the fluid of region \"{}\": it is inside the parts, and all their surfaces are walls", r.name))
                    .rule("region.no_openings")
                    .hint("Put lids on the openings of a part with walls around the fluid (part.surface.close_openings): they become its inlet and outlet. When the part is the fluid itself, give the surface where it comes in and the one where it leaves boundaries of their own (boundary.add, type inlet and outlet); split the part's surface by angle first when it is one piece (part.surface.split)."),
            );
        }
    }

    /// The undisturbed flow of a compressible region: the state of its first free-stream
    /// boundary, or else of its first inlet at the reference pressure and the inlet's own
    /// temperature (the initial one, where the inlet has none). `None` when the region's physics
    /// is not an ideal gas or it has neither.
    pub fn free_stream(&self, region: &Region) -> Option<FreeStream> {
        let phys = self.physics.by_name(&region.physics)?;
        let gas = self.gas(phys)?.ok()?;
        let p_ref = phys.equation_of_state.reference_pressure();
        let t_init = phys.energy.as_ref().map_or(Energy::STANDARD_TEMPERATURE, |e| e.initial_temperature);
        let unit = |d: [f64; 3]| {
            let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            (n > 0.0).then(|| d.map(|c| c / n))
        };
        let state = |speed: f64, e: [f64; 3], pressure: f64, temperature: f64| {
            let p = p_ref + pressure;
            FreeStream { velocity: e.map(|c| c * speed), pressure: p, temperature, density: gas.density(p, temperature), mach: speed / gas.sound_speed(temperature), gas }
        };
        let first_free = region.boundaries.iter().find_map(|b| match b.kind {
            BoundaryKind::FreeStream { mach, direction, pressure, temperature } => unit(direction).map(|e| state(mach * gas.sound_speed(temperature), e, pressure, temperature)),
            _ => None,
        });
        first_free
            .or_else(|| {
                region.boundaries.iter().find_map(|b| match b.kind {
                    BoundaryKind::Inlet { speed, .. } => b.inflow_direction().map(|e| state(speed, e, 0.0, b.inflow_temperature().unwrap_or(t_init))),
                    _ => None,
                })
            })
            // a total-pressure inlet: the gas at rest at the first outlet's pressure, at the total temperature
            .or_else(|| {
                let t = region.boundaries.iter().find_map(|b| match b.kind {
                    BoundaryKind::TotalPressureInlet { .. } => Some(b.inflow_temperature().unwrap_or(t_init)),
                    _ => None,
                })?;
                let p = region.boundaries.iter().find_map(|b| match b.kind {
                    BoundaryKind::Outlet { pressure } => Some(pressure),
                    _ => None,
                });
                Some(state(0.0, [1.0, 0.0, 0.0], p.unwrap_or(0.0), t))
            })
    }

    /// The boundary types a boundary of region `region` can take, as [`Choice`]s of the field
    /// `type` (`wall`, `slip_wall`, `inlet`, `outlet`, `symmetry`, `calm_sea`, `wave_inlet`,
    /// `free_stream`): a type the region's physics cannot use is not allowed, with the reason.
    /// A region that does not exist allows them all.
    pub fn boundary_choices(&self, region: &str) -> Vec<Choice> {
        let phys = self.regions.by_name(region).and_then(|r| self.physics.by_name(&r.physics));
        let free_surface = phys.is_none_or(Continuum::free_surface);
        let waves = phys.is_none_or(|c| c.waves.is_some());
        let gas = phys.is_none_or(|c| self.gas(c).is_some());
        let (ideal_gas, has_surface) = (phys.is_some_and(|c| self.gas(c).is_some()), phys.is_some_and(Continuum::free_surface));
        let not = |ok: bool, why: &str| (!ok).then(|| why.to_string());
        [
            ("wall", None),
            ("slip_wall", None),
            ("inlet", None),
            ("outlet", None),
            ("symmetry", None),
            ("calm_sea", not(free_surface, "a calm sea is open water: it needs free-surface physics (water and air)")),
            ("wave_inlet", not(waves, "a wave inlet needs waves in the physics, on a free surface")),
            ("free_stream", not(gas, "a free stream needs an ideal gas: compressible physics")),
            ("mass_flow_inlet", not(!(ideal_gas || has_surface), "a flow-rate inlet is for the pressure-based solver without a free surface or compressible gas")),
            ("volume_flow_inlet", not(!(ideal_gas || has_surface), "a flow-rate inlet is for the pressure-based solver without a free surface or compressible gas")),
            ("total_pressure_inlet", not(!has_surface, "a total-pressure inlet needs single-fluid physics, without a free surface")),
            ("outflow", not(phys.is_none_or(|c| !c.free_surface()), "a flow-split outlet is for single-phase flow: with a free surface use an outlet or a calm sea")),
        ]
        .into_iter()
        .map(|(value, why_not): (&str, Option<String>)| Choice { field: "type".into(), value: value.into(), allowed: why_not.is_none(), why_not })
        .collect()
    }

    /// A new region named `name`, with physics `physics` (left out: the first region's, else
    /// the first physics): its domain automatic, its six sides one no-slip wall boundary,
    /// "Domain sides" (STAR-CCM+: a new region's default boundary).
    fn new_region(&self, name: &str, physics: Option<String>) -> Result<Region, String> {
        let name = name.trim();
        if name.is_empty() {
            return Err("a region needs a name".into());
        }
        if self.regions.find(name).is_some() {
            return Err(format!("there is a region named \"{name}\" already"));
        }
        let physics = match physics {
            Some(p) if self.physics.find(&p).is_none() => return Err(format!("no physics named \"{p}\"")),
            Some(p) => p,
            None => self.regions.get(0).map(|r| r.physics.clone()).or_else(|| self.physics.get(0).map(|c| c.name.clone())).ok_or("a region needs a physics: add one first")?,
        };
        let sides = Boundary { name: "Domain sides".into(), surfaces: DOMAIN_SURFACES.iter().map(|x| x.to_string()).collect(), provenance: Provenance::User, ..Boundary::default_wall("") };
        Ok(Region {
            name: name.into(),
            physics,
            domain: Domain::automatic(),
            boundaries: [sides].into_iter().collect(),
            sea_mesh: None,
            zones: ObjectList::default(),
            periodic: ObjectList::default(),
            interfaces: ObjectList::default(),
            initial: None,
            provenance: Provenance::User,
        })
    }

    /// The parts in region `region`: those with a surface in one of its boundaries, and in the
    /// first region also those no boundary of any region takes (walls there).
    pub fn parts_in(&self, region: &str) -> Vec<String> {
        let Some(r) = self.regions.by_name(region) else { return vec![] };
        let taken = |rr: &Region, p: &Part| rr.boundaries.iter().any(|b| b.surfaces.iter().any(|x| x.strip_prefix(p.name.as_str()).is_some_and(|x| x.starts_with('/'))));
        let first = self.regions.get(0).is_some_and(|f| f.name == r.name);
        self.parts.iter().filter(|p| taken(r, p) || (first && !self.regions.iter().any(|o| taken(o, p)))).map(|p| p.name.clone()).collect()
    }

    /// A kind of type `ty` for boundary `boundary` of region `region` (`None`: a new boundary),
    /// with starting values that suit the case, and a note on where they came from. The values
    /// the boundary last had as that type come first ([`Boundary::earlier`]). Else an inlet
    /// takes its speed and direction from another inlet of the region, the physics' initial
    /// velocity or `case_speed` (a wind tunnel's speed, along +X), in that order, and 1 m/s with
    /// none of them; a direction that would not come in through a side of the domain the
    /// boundary covers is turned to come in normal to it. An outlet starts at 0 Pa, a calm sea at
    /// the physics' water level, a free stream at the region's free stream (else Mach 2 in
    /// standard air).
    ///
    /// An inlet that is to give its flow another way, as a speed, a volume or a mass, brings as much as it does now where
    /// that is known (`brings`): it takes the values it last had as that type when they do, and else another number. Where
    /// it is not known, a flow rate starts at a number of no meaning.
    pub fn starting_kind(
        &self,
        region: &str,
        boundary: Option<&str>,
        ty: BoundaryType,
        case_speed: Option<f64>,
        brings: Option<Inflow>,
    ) -> Result<(BoundaryKind, Option<Change>), String> {
        let r = self.regions.by_name(region).ok_or_else(|| format!("no region named \"{region}\""))?;
        let b = match boundary {
            Some(n) => Some(r.boundaries.by_name(n).ok_or_else(|| format!("no boundary named \"{n}\""))?),
            None => None,
        };
        let phys = self.physics.by_name(&r.physics);
        let note = |field: &str, value: String, reason: String| Some(Change { field: field.into(), value, reason });
        let earlier = b.and_then(|b| b.earlier_kind(ty));
        // the same flow, said another way
        let one_flow = earlier.is_none_or(|k| b.is_some_and(|b| b.brings_one_flow(k)));
        if let Some((kind, field, value)) = brings.filter(|_| one_flow).and_then(|f| f.said_as(ty, earlier)) {
            return Ok((kind, note(field, value, "what the inlet brought before".into())));
        }
        // the values it had the last time it was of this type
        if let Some(k) = earlier {
            let value = match *k {
                BoundaryKind::Inlet { speed, direction, given } => inlet_words(speed, direction, given),
                BoundaryKind::Outlet { pressure } => In(pressure, "Pa").to_string(),
                BoundaryKind::CalmSea { level, .. } => format!("level {}", In(level, "m")),
                BoundaryKind::FreeStream { mach, .. } => format!("Mach {mach}"),
                BoundaryKind::MassFlowInlet { mass_flow_rate, .. } => In(mass_flow_rate, "kg/s").to_string(),
                BoundaryKind::VolumeFlowInlet { volume_flow_rate, .. } => In(volume_flow_rate, "m³/s").to_string(),
                BoundaryKind::TotalPressureInlet { total_pressure, .. } => format!("{} total pressure", In(total_pressure, "Pa")),
                BoundaryKind::Outflow { split } => format!("split {split}"),
                _ => String::new(),
            };
            return Ok((k.clone(), note(&format!("{} values", upper_first(ty.words())), value, format!("the boundary's own last {} values", ty.words()))));
        }
        let level = phys.and_then(|c| match c.initial {
            Initial::CalmWater { level } => Some(level),
            _ => None,
        });
        Ok(match ty {
            BoundaryType::Wall => (BoundaryKind::Wall { slip: false }, None),
            BoundaryType::SlipWall => (BoundaryKind::Wall { slip: true }, None),
            BoundaryType::Symmetry => (BoundaryKind::Symmetry, None),
            BoundaryType::WaveInlet => (BoundaryKind::WaveInlet, None),
            BoundaryType::Outlet => (BoundaryKind::Outlet { pressure: 0.0 }, None),
            BoundaryType::Outflow => (BoundaryKind::Outflow { split: 1.0 }, None),
            BoundaryType::CalmSea => (BoundaryKind::CalmSea { level: level.unwrap_or(0.0), pressure: 0.0 }, None),
            BoundaryType::MassFlowInlet => (BoundaryKind::MassFlowInlet { mass_flow_rate: 0.1, direction: None }, note("Mass flow rate", "0.1 kg/s".into(), "a starting value: set the flow the inlet carries".into())),
            BoundaryType::VolumeFlowInlet => (BoundaryKind::VolumeFlowInlet { volume_flow_rate: 0.001, direction: None }, note("Volume flow rate", "0.001 m\u{b3}/s".into(), "a starting value: set the flow the inlet carries".into())),
            BoundaryType::TotalPressureInlet => (BoundaryKind::TotalPressureInlet { total_pressure: 100.0, direction: None, temperature: None }, note("Total pressure", "100 Pa".into(), "a starting value: set the pressure that drives the flow".into())),
            BoundaryType::FreeStream => {
                // the region's free stream when it has one (an inlet's speed in an ideal gas)
                let f = self.free_stream(r);
                let (mach, t, e) = f.map_or((2.0, Energy::STANDARD_TEMPERATURE, [1.0, 0.0, 0.0]), |f| ((f.mach * 1000.0).round() / 1000.0, f.temperature, unit(f.velocity).unwrap_or([1.0, 0.0, 0.0])));
                (BoundaryKind::FreeStream { mach, direction: e, pressure: 0.0, temperature: t }, None)
            }
            BoundaryType::Inlet => {
                let other = r.boundaries.iter().filter(|o| Some(o.name.as_str()) != boundary).find_map(|o| match o.kind {
                    BoundaryKind::Inlet { speed, direction, given } if speed > 0.0 && speed.is_finite() => Some((o.name.as_str(), speed, direction, given)),
                    _ => None,
                });
                let initial = phys.and_then(|c| match c.initial {
                    Initial::Uniform { velocity } => unit(velocity).map(|e| (norm(velocity), e)),
                    _ => None,
                });
                let (speed, direction, given, from) = if let Some((name, speed, direction, given)) = other {
                    (speed, direction, given, format!("inlet \"{name}\" of the region"))
                } else if let Some((speed, e)) = initial {
                    (speed, e, InletGiven::SpeedAndDirection, "the physics' initial velocity".to_string())
                } else if let Some(u) = case_speed.filter(|u| *u > 0.0 && u.is_finite()) {
                    (u, [1.0, 0.0, 0.0], InletGiven::SpeedAndDirection, "the case's speed".to_string())
                } else {
                    (1.0, [1.0, 0.0, 0.0], InletGiven::SpeedAndDirection, "nothing to take it from: set it".to_string())
                };
                // a flow that would not come in through a side of the domain it covers comes in
                // normal to it instead
                let sides: Vec<[f64; 3]> = b.map(|b| b.surfaces.iter().filter_map(|s| inward_normal(s)).collect()).unwrap_or_default();
                let into = |e: [f64; 3]| sides.iter().all(|n| dot(e, *n) > 1e-9);
                let (direction, given, from) = match (given, unit(direction)) {
                    (InletGiven::Normal, _) => (direction, given, from),
                    (_, Some(e)) if into(e) => (direction, given, from),
                    _ => match sides.as_slice() {
                        [] => (direction, given, from),
                        [n] => (*n, InletGiven::SpeedAndDirection, format!("{from}, turned to come in normal to the boundary")),
                        _ => (direction, InletGiven::Normal, format!("{from}, coming in normal to the boundary")),
                    },
                };
                (BoundaryKind::Inlet { speed, direction, given }, note("Inlet velocity", inlet_words(speed, direction, given), from))
            }
        })
    }

    /// The speed of the flow into a region: its free stream's when it is compressible, else
    /// its first inlet's.
    pub fn inflow_speed(&self, region: &Region) -> Option<f64> {
        let speed = |b: &Boundary| match b.kind {
            BoundaryKind::Inlet { speed, .. } => Some(speed),
            _ => None,
        };
        // an inlet of the mesh the solver uses comes first: an imported mesh's own, or the tunnel's
        let of_file = |b: &Boundary| self.mesh_surfaces.iter().any(|m| *m == b.name || b.surfaces.contains(m));
        let on_mesh = |b: &&Boundary| of_file(b) == self.file_mesh;
        self.free_stream(region).map(|f| f.speed()).or_else(|| region.boundaries.iter().filter(on_mesh).find_map(speed)).or_else(|| region.boundaries.iter().find_map(speed))
    }

    /// The boundary a surface has when no boundary of its region takes it: a no-slip wall named
    /// after it, for a part's surface and for a side of the domain alike, as the check says
    /// (rules `boundary.default_wall` and `boundary.side_open`). None for a name the setup does
    /// not know.
    pub fn default_boundary(&self, surface: &str) -> Option<Boundary> {
        self.surfaces().iter().any(|s| s == surface).then(|| Boundary::default_wall(surface))
    }

    /// All surfaces boundaries and bodies may name: the parts', and the sides of the box when the
    /// fluid of some region is around them.
    pub fn surfaces(&self) -> Vec<String> {
        let mut v: Vec<String> = self.parts.iter().flat_map(|p| p.surfaces.iter().map(move |s| format!("{}/{s}", p.name))).collect();
        if self.regions.is_empty() || self.regions.iter().any(|r| !r.domain.is_inside()) {
            v.extend(DOMAIN_SURFACES.iter().map(|s| s.to_string()));
        }
        v
    }

    /// Every surface that something of the setup may name: [`Setup::surfaces`] and those of the imported meshes, where
    /// the walls of a part, the two ends of a duct and the like have the names the mesh gives them.
    pub fn named_surfaces(&self) -> Vec<String> {
        let mut v = self.surfaces();
        let of_a_mesh: Vec<String> = self.mesh_surfaces.iter().filter(|s| !v.contains(s)).cloned().collect();
        v.extend(of_a_mesh);
        v
    }

    pub fn moving_bodies(&self) -> bool {
        self.bodies.iter().any(Body::free)
    }

    /// Bring template-made objects up to date after the template's inputs changed (UX-14):
    /// `old` and `fresh` are the template's builds before and after. Untouched objects are
    /// replaced, user-changed ones kept, and a value you locked in an untouched one
    /// (`value.set`) stays ([`keep_locked`]); what it decides then follows it, as after
    /// `value.set`. Returns the conflicts.
    pub fn rebuild_from(&mut self, old: &Setup, fresh: &Setup) -> Vec<String> {
        let mut c = vec![];
        let mut kept = rebuild(&mut self.materials, &old.materials, &fresh.materials, "material", &mut c);
        kept |= rebuild(&mut self.parts, &old.parts, &fresh.parts, "part", &mut c);
        kept |= rebuild(&mut self.physics, &old.physics, &fresh.physics, "physics", &mut c);
        kept |= rebuild(&mut self.bodies, &old.bodies, &fresh.bodies, "body", &mut c);
        kept |= rebuild(&mut self.panels, &old.panels, &fresh.panels, "panels", &mut c);
        kept |= rebuild(&mut self.frames, &old.frames, &fresh.frames, "frame", &mut c);
        let none = ObjectList::default();
        for f in fresh.regions.iter() {
            let Some(i) = self.regions.find(&f.name) else { continue };
            let was = old.regions.by_name(&f.name);
            let r = self.regions.get_mut(i).unwrap();
            let mut b = std::mem::take(&mut r.boundaries);
            kept |= rebuild(&mut b, was.map(|w| &w.boundaries).unwrap_or(&none), &f.boundaries, "boundary", &mut c);
            if r.provenance.rebuildable() {
                // templates make no physics zones, periodic pairs or interfaces: the ones you added stay
                let fresh = Region { boundaries: ObjectList::default(), zones: r.zones.clone(), periodic: r.periodic.clone(), interfaces: r.interfaces.clone(), ..f.clone() };
                kept |= remake(r, &fresh, "region", &f.name, &mut c);
            } else if matches!(r.provenance, Provenance::UserModified { .. }) && was.is_some_and(|w| w.physics != f.physics || w.domain != f.domain) {
                c.push(format!("region \"{}\" was changed by you, so it did not follow the template's new inputs; set what should follow with {} (value.list with changed_only shows what you changed from the template)", f.name, set_command("region")));
            }
            r.boundaries = b;
        }
        if kept {
            // the template made the rest for its own automatic values: what a kept value
            // decides follows it, as after `value.set` (the values a locked one implies, such as
            // an inlet's viscosity ratio from the length scale you set, and the turbulence model
            // you picked, in a physics the template made)
            for p in self.physics.0.iter_mut().filter(|p| p.provenance.rebuildable()) {
                if let Some(t) = p.turbulence_choice.as_ref().filter(|t| t.locked) {
                    p.turbulence = t.value;
                }
            }
            self.refresh_auto();
        }
        c
    }

    /// Recompute every automatic value that is not locked (after its inputs changed, or after
    /// the user handed a value back to FluidCraft).
    /// Turbulence intensity of the flow coming into the regions with the physics `name`: the
    /// first inlet's ([`Boundary::inflow_intensity`]), or the automatic 1 % before one has its own.
    pub fn inflow_intensity(&self, physics: &str) -> f64 {
        self.regions
            .0
            .iter()
            .filter(|r| r.physics == physics)
            .flat_map(|r| r.boundaries.0.iter())
            .filter(|b| matches!(b.kind, BoundaryKind::Inlet { .. }))
            .find_map(|b| b.inflow_intensity())
            .unwrap_or(InletTurbulence::INTENSITY)
    }

    /// Whether a wall of the regions with the physics `name` is rough: the ground under a wind, a hull.
    pub fn rough_walls(&self, physics: &str) -> bool {
        let rough = |b: &Boundary| b.roughness.is_some() && matches!(b.kind, BoundaryKind::Wall { slip: false });
        self.regions.iter().filter(|r| r.physics == physics).any(|r| r.boundaries.iter().any(rough))
    }

    /// Keep each physics' automatic start (potential flow or uniform) in step with its time.
    pub fn refresh_starts(&mut self) {
        for c in self.physics.0.iter_mut() {
            let auto = c.auto_start();
            c.start.refresh(auto);
        }
    }

    pub fn refresh_auto(&mut self) {
        for b in self.bodies.0.iter_mut() {
            if let Some(l) = &mut b.launch {
                let fresh = Launch::new(l.ramp_angle, l.ramp_end_height, l.slide_length);
                l.friction.refresh(fresh.friction);
                l.drag_area.refresh(fresh.drag_area);
                l.handoff_height.refresh(fresh.handoff_height);
            }
        }
        for p in self.panels.0.iter_mut() {
            p.size.refresh(Panels::auto_size());
        }
        for s in self.solids.0.iter_mut() {
            s.refresh();
        }
        for r in self.regions.0.iter_mut() {
            if let Some(m) = &mut r.sea_mesh {
                m.refresh();
                r.domain = m.domain();
            }
        }
        self.refresh_starts();
        for c in self.physics.0.iter_mut() {
            if let Some(w) = &mut c.waves {
                w.refresh();
            }
            if let Some(sr) = &mut c.scale_resolving {
                sr.refresh();
            }
            if let Some(cc) = &mut c.curvature_correction {
                cc.refresh();
            }
        }
        // Damping follows the physics' waves when there are any, else the waves a drop makes.
        let waves: Vec<Option<(f64, f64)>> = self
            .regions
            .0
            .iter()
            .map(|r| {
                let c = self.physics.by_name(&r.physics)?;
                let w = c.waves.as_ref()?;
                let g = c.gravity.map(|g| (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt()).unwrap_or(STANDARD_GRAVITY[2].abs());
                let depth = w.depth.or(r.sea_mesh.as_ref().map(|m| m.domain_depth.value));
                Some((w.wave_length(depth, g), w.period()))
            })
            .collect();
        for (r, wave) in self.regions.0.iter_mut().zip(waves) {
            for b in r.boundaries.0.iter_mut() {
                let inlet = matches!(b.kind, BoundaryKind::WaveInlet);
                if let Some(d) = b.damping.as_mut() {
                    let fresh = match wave {
                        Some((l, t)) => Damping::for_waves(l, t, inlet),
                        None => Damping::auto(),
                    };
                    d.length.refresh(fresh.length);
                    d.strength.refresh(fresh.strength);
                }
            }
        }
        // inlet turbulence follows the inlet speed and the region's fluid
        self.each_with_nu(|b, nu| match b.kind.brings_turbulence() {
            true => {
                let speed = b.kind.inlet_speed();
                b.turbulence.get_or_insert_with(|| InletTurbulence::auto(speed, nu)).refresh(speed, nu);
            }
            false => b.turbulence = None,
        });
        // cavitation: the liquid's vapour pressure and the fastest inlet of its regions
        type CavInputs = ((String, Option<f64>), Option<f64>);
        let cav: Vec<Option<CavInputs>> = self
            .physics
            .0
            .iter()
            .map(|c| {
                c.cavitation.as_ref()?;
                let liquid = match &c.phases {
                    Phases::Single { material } => material,
                    Phases::FreeSurface { liquid, .. } => liquid,
                };
                let pv = self.material(liquid).and_then(|m| m.vapour_pressure);
                let fastest = self
                    .regions
                    .0
                    .iter()
                    .filter(|r| r.physics == c.name)
                    .flat_map(|r| r.boundaries.0.iter())
                    .filter_map(|b| match b.kind {
                        BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
                        _ => None,
                    })
                    .fold(None, |m: Option<f64>, u| Some(m.map_or(u, |m| m.max(u))));
                Some(((liquid.clone(), pv), fastest))
            })
            .collect();
        for (c, inputs) in self.physics.0.iter_mut().zip(cav) {
            if let (Some(cv), Some(((liquid, pv), fastest))) = (c.cavitation.as_mut(), inputs) {
                cv.refresh((&liquid, pv), fastest);
            }
        }
        // the gases' diffusivities follow the temperature and pressure of the physics
        for c in self.physics.0.iter_mut() {
            let t = c.energy.as_ref().map_or(crate::species::STANDARD_TEMPERATURE, |e| e.reference());
            let p = match c.density {
                DensityModel::IdealGas { reference_pressure } => reference_pressure,
                _ => crate::species::STANDARD_PRESSURE,
            };
            if let Some(sp) = c.species.as_mut() {
                sp.refresh(t, p);
            }
        }
        for c in self.physics.0.iter_mut() {
            c.sync_reference_pressure();
            // a reset time step goes back to "solver chooses"; the solver fills in its value
            if !c.time_step.locked && !c.time_step.is_auto() {
                c.time_step = Continuum::auto_time_step();
            }
            let stepping = c.auto_time_stepping();
            c.time_stepping.refresh(stepping);
        }
        crate::acoustics::refresh(self);
        // a sliding mesh's rotor turns 1° per automatic time step
        crate::rotation::refresh_time_step(self);
        crate::mixture::refresh(self);
        crate::eulerian::refresh(self);
        crate::surface_tension::refresh(self);
        crate::evaporation::refresh(self);
    }

    /// Do `f` with each boundary and the kinematic viscosity (m²/s) of its region's fluid.
    fn each_with_nu(&mut self, mut f: impl FnMut(&mut Boundary, f64)) {
        let nus: Vec<f64> = self.regions.0.iter().map(|r| self.region_nu(r).unwrap_or(1.5e-5)).collect();
        for (r, nu) in self.regions.0.iter_mut().zip(nus) {
            r.boundaries.0.iter_mut().for_each(|b| f(b, nu));
        }
    }

    /// Give what comes in the automatic turbulence where the case has none of it, which is what a run takes
    /// there: at a boundary that was just made, and in a case file of an older version, which wrote it for velocity
    /// inlets alone. Two cases are held against each other with it.
    pub fn fill_in_turbulence(&mut self) {
        self.each_with_nu(|b, nu| {
            if b.turbulence.is_none() && b.kind.brings_turbulence() {
                b.turbulence = Some(InletTurbulence::auto(b.kind.inlet_speed(), nu));
            }
        });
    }

    /// Kinematic viscosity (m²/s) of the fluid in a region (the liquid of a free surface).
    pub fn region_nu(&self, r: &Region) -> Option<f64> {
        let c = self.physics.by_name(&r.physics)?;
        let m = match &c.phases {
            Phases::Single { material } => material,
            Phases::FreeSurface { liquid, .. } => liquid,
        };
        self.material(m).map(|m| m.nu())
    }

    /// Apply the physics dependency rules to every continuum.
    pub fn resolve(&mut self) -> Vec<(String, Change)> {
        let moving = self.moving_bodies();
        let mut out = vec![];
        for c in self.physics.0.iter_mut() {
            for ch in c.resolve(moving) {
                out.push((c.name.clone(), ch));
            }
        }
        out
    }

    /// Problems with the setup, at tree nodes under `geometry/`, `physics/`, `regions/` and
    /// `bodies/`, with fixes where there is an obvious one.
    pub fn issues(&self) -> Vec<Issue> {
        let mut v = vec![];
        if self.parts.is_empty() {
            v.push(Issue::error("geometry", "there is no part to simulate: import one").rule("geometry.none").fix("Import a part", "geometry.import", json!({})));
        }
        let surfaces = self.surfaces();
        let moving = self.moving_bodies();
        for c in self.physics.iter() {
            let node = NodePath::new(&["physics", &c.name]);
            let names: Vec<&str> = match &c.phases {
                Phases::Single { material } => vec![material],
                Phases::FreeSurface { liquid, gas, .. } => vec![liquid, gas],
            };
            for m in names {
                match self.material(m) {
                    None => v.push(
                        Issue::error(node.clone(), format!("material \"{m}\" is not defined: add it under materials or use one from the library (air, water, sea water)"))
                            .rule("physics.material_unknown"),
                    ),
                    Some(mat) => {
                        if let Some(p) = mat.sutherland.and_then(|s| s.problem()) {
                            v.push(Issue::error(NodePath::new(&["materials", m]), p).rule("material.sutherland_invalid"));
                        }
                        if let Some(p) = mat.non_newtonian.and_then(|n| n.problem()) {
                            v.push(Issue::error(NodePath::new(&["materials", m]), p).rule("material.non_newtonian_invalid"));
                        }
                        if let Some(p) = mat.laws.problem() {
                            v.push(Issue::error(NodePath::new(&["materials", m]), p).rule("material.property_law_invalid"));
                        }
                        if mat.non_newtonian.is_some() && !c.equation_of_state.is_constant_density() {
                            v.push(
                                Issue::error(node.clone(), format!("material \"{m}\" is non-Newtonian, which a physics with an ideal gas (a density that follows pressure and temperature) does not take"))
                                    .rule("physics.non_newtonian_compressible")
                                    .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": {"type": "constant_density"}})),
                            );
                        }
                        if mat.non_newtonian.is_some() && c.free_surface() {
                            v.push(
                                Issue::error(
                                    node.clone(),
                                    format!("material \"{m}\" is non-Newtonian, and the free-surface (two-phase) solver takes Newtonian fluids only for now"),
                                )
                                .rule("physics.non_newtonian_free_surface")
                                .hint("Use a Newtonian liquid and gas for the free surface, or single-phase physics for the non-Newtonian fluid."),
                            );
                        }
                    }
                }
            }
            if c.cavitation.is_some() {
                v.extend(crate::cavitation::issues(self, c));
            }
            if c.multiphase.is_some() {
                v.extend(crate::multiphase::issues(self, c));
            }
            if c.surface_tension.is_some() {
                v.extend(crate::surface_tension::issues(self, c));
            }
            if c.evaporation.is_some() {
                v.extend(crate::evaporation::issues(self, c));
            }
            if c.free_surface() && c.gravity.is_none() && c.cavitation.is_none() && c.surface_tension.is_none() {
                v.push(Issue::error(node.clone(), "a free surface needs gravity; without it the water does not stay down").rule("physics.vof_gravity").fix(
                    "Switch gravity on",
                    "physics.set",
                    json!({"name": c.name, "gravity": STANDARD_GRAVITY}),
                ));
            }
            v.extend(crate::water_level::order_issue(self, c, &node));
            if c.time == Time::Steady && (c.free_surface() || moving || c.turbulence.is_scale_resolving()) {
                v.push(Issue::error(node.clone(), "this physics needs a transient run (free surface, moving body, LES, DES or SAS)").rule("physics.needs_transient").fix(
                    "Make the run transient",
                    "physics.set",
                    json!({"name": c.name, "time": "transient"}),
                ));
            }
            if let Some(p) = c.scale_resolving.as_ref().and_then(|s| s.problem()) {
                v.push(Issue::error(node.clone(), p).rule("physics.scale_resolving"));
            }
            v.extend(crate::curvature::issues(c, &node));
            v.extend(crate::turbulence_options::issues(c, &node));
            v.extend(crate::turbulence_options::free_surface_issues(self, c, &node));
            v.extend(crate::reynolds_stress::issues(self, c, &node));
            v.extend(crate::free_surface_turbulence::issues(c, &node));
            v.extend(crate::viscous_stress::issues(c, &node));
            if let Phases::FreeSurface { liquid, gas, compressible_gas: true } = &c.phases {
                v.push(
                    Issue::warning(node.clone(), "\"compressible gas\" is on, but it is not active yet: no solver reads it, so the gas stays incompressible and trapped air does not cushion an impact")
                        .rule("physics.compressible_gas_inactive")
                        .fix("Switch it off", "physics.set", json!({"name": c.name, "phases": {"type": "free_surface", "liquid": liquid, "gas": gas, "compressible_gas": false}})),
                );
            }
            if let Some(e) = &c.energy {
                let en = node.child("energy");
                if c.free_surface() {
                    // two fluids carry heat; what they do not yet (see crate::evaporation)
                    v.extend(crate::evaporation::free_surface_heat_issues(self, c, &en));
                }
                if let Phases::Single { material } = &c.phases {
                    if self.material(material).is_some_and(|m| m.thermal.is_none()) {
                        v.push(
                            Issue::error(en.clone(), format!("material \"{material}\" has no heat properties (specific heat, conductivity, thermal expansion): give it them, or use air, water or sea water"))
                                .rule("energy.material"),
                        );
                    }
                }
                if e.buoyancy && c.gravity.is_none() {
                    v.push(Issue::error(en.clone(), "buoyancy needs gravity: without it warm fluid does not rise").rule("energy.buoyancy_gravity").fix(
                        "Switch gravity on",
                        "physics.set",
                        json!({"name": c.name, "gravity": STANDARD_GRAVITY}),
                    ));
                }
                if !positive(e.initial_temperature) || e.reference_temperature.is_some_and(|t| !positive(t)) {
                    v.push(Issue::error(en.clone(), "temperatures are in kelvin and must be above zero (20 °C is 293.15 K)").rule("energy.temperature"));
                }
                if let Some(rad) = &e.radiation {
                    v.extend(radiation_issues(c, rad, &en));
                }
            }
            for sc in &c.scalars {
                if sc.expansion.is_some() && c.gravity.is_none() {
                    v.push(Issue::error(node.child("energy"), format!("scalar \"{}\" changes the density, which needs gravity to act", sc.name)).rule("scalar.buoyancy_gravity").fix(
                        "Switch gravity on",
                        "physics.set",
                        json!({"name": c.name, "gravity": STANDARD_GRAVITY}),
                    ));
                }
            }
            self.species_issues(c, &node, &mut v);
            v.extend(crate::fire::issues(self, c));
            v.extend(crate::combustion::issues(self, c));
            v.extend(crate::properties::checks::issues(self, c));
            v.extend(crate::initial::physics_issues(c, &node));
            if let Some(w) = &c.waves {
                let wn = node.child("waves");
                if !c.free_surface() {
                    v.push(Issue::error(wn.clone(), "waves need a free surface: set the phases to water and air").rule("waves.no_free_surface").fix(
                        "Remove the waves",
                        "waves.set",
                        json!({"physics": c.name, "waves": null}),
                    ));
                } else if !matches!(c.initial, Initial::CalmWater { .. }) {
                    v.push(
                        Issue::error(wn.clone(), "waves need a still water level: start from calm water")
                            .rule("waves.no_level")
                            .fix("Start from calm water at 0 m", "physics.set", json!({"name": c.name, "initial": {"type": "calm_water", "level": 0.0}})),
                    );
                }
                if let fluidcraft_waves::WaveSpec::Irregular(sp) = &w.wave {
                    if let Err(e) = sp.spectrum.check() {
                        v.push(Issue::error(wn.clone(), e).rule("waves.spectrum"));
                    }
                }
                if w.depth.is_some_and(|d| d.is_nan() || d <= 0.0) {
                    v.push(Issue::error(wn.clone(), "the water depth must be above zero (or left to the mesh)").rule("waves.depth"));
                }
            }
        }
        for r in self.regions.iter() {
            let node = NodePath::new(&["regions", &r.name]);
            if self.physics.find(&r.physics).is_none() {
                let fix = self.physics.get(0).map(|c| c.name.clone());
                let i = Issue::error(node.clone(), format!("region \"{}\" uses physics \"{}\", which does not exist", r.name, r.physics)).rule("region.physics_missing");
                v.push(match fix {
                    Some(n) => i.fix(format!("Use \"{n}\""), "region.set", json!({"name": r.name, "physics": n})),
                    None => i,
                });
            }
            let has_waves = self.physics.by_name(&r.physics).is_some_and(|c| c.waves.is_some());
            let gas = self.physics.by_name(&r.physics).and_then(|c| self.gas(c));
            if let Some(Err(e)) = &gas {
                let constant = json!({"name": r.physics, "equation_of_state": EquationOfState::ConstantDensity});
                v.push(Issue::error(NodePath::new(&["physics", &r.physics]), e.clone()).rule("physics.ideal_gas").fix("Set the density constant", "physics.set", constant));
            }
            for z in r.zones.iter() {
                if let Some(p) = z.problem() {
                    v.push(Issue::error(node.child("zones").child(&z.name), p).rule("zone.invalid"));
                }
            }
            v.extend(crate::rotation::issues(r, &node));
            v.extend(crate::rotation::sliding_issues(self, r, &node));
            v.extend(crate::rotation::free_surface_issues(self, r, &node));
            v.extend(crate::blades::issues(r, self.physics.by_name(&r.physics).is_some_and(|c| c.time == Time::Transient), &node));
            v.extend(crate::mixing::issues(self, r, &node));
            v.extend(crate::initial::issues(self, r, &node));
            v.extend(crate::surface_tension::region_issues(self, r, &node));
            v.extend(crate::water_level::region_issues(self, r, &node));
            v.extend(crate::outlet::region_issues(r, &node));
            v.extend(crate::zones::free_surface_issues(r, self.physics.by_name(&r.physics).is_some_and(|c| c.free_surface()), &node));
            v.extend(crate::vegetation::issues(r, self.physics.by_name(&r.physics), &node));
            let mut used = std::collections::HashSet::new();
            for b in r.boundaries.iter() {
                let bn = node.child(&b.name);
                if let BoundaryKind::FreeStream { mach, direction, temperature, pressure } = b.kind {
                    if gas.is_none() {
                        let issue = |more: String| {
                            let text = format!("boundary \"{}\" is a free stream, which needs an ideal gas, but physics \"{}\" has constant density{more}", b.name, r.physics);
                            Issue::error(bn.clone(), text).rule("boundary.free_stream_needs_gas")
                        };
                        // (the flow goes out where it does not come in)
                        let comes_in = b.surfaces.iter().filter_map(|s| inward_normal(s)).all(|n| dot(n, direction) > 0.0);
                        let (to, what) = if comes_in { (BoundaryType::Inlet, "an inlet") } else { (BoundaryType::Outlet, "an outlet") };
                        v.push(match self.physics.by_name(&r.physics).and_then(|c| self.needs_constant_density(c)) {
                            Some(model) => {
                                issue(format!(", as {model} needs")).fix(format!("Make it {what}"), "boundary.type", json!({"region": r.name, "name": b.name, "type": to.id()}))
                            }
                            None => issue(String::new()).fix(
                                "Make the gas ideal (compressible)",
                                "physics.set",
                                json!({"name": r.physics, "equation_of_state": EquationOfState::air()}),
                            ),
                        });
                    }
                    let bad = if !(mach > 0.0 && mach.is_finite()) {
                        Some("the Mach number must be above zero")
                    } else if !(temperature > 0.0 && temperature.is_finite()) {
                        Some("the temperature must be above zero kelvin")
                    } else if direction.iter().all(|d| *d == 0.0) || direction.iter().any(|d| !d.is_finite()) {
                        Some("the flow direction must not be zero")
                    } else if !pressure.is_finite() {
                        Some("the pressure must be a number")
                    } else if gas.is_some() && self.physics.by_name(&r.physics).map_or(0.0, |c| c.equation_of_state.reference_pressure()) + pressure <= 0.0 {
                        Some("the absolute pressure (the reference pressure plus this one) must be above zero")
                    } else {
                        None
                    };
                    if let Some(bad) = bad {
                        v.push(Issue::error(bn.clone(), format!("boundary \"{}\": {bad}", b.name)).rule("boundary.free_stream_values"));
                    }
                }
                if matches!(b.kind, BoundaryKind::WaveInlet) && !has_waves {
                    let issue = |more: &str| {
                        Issue::error(bn.clone(), format!("boundary \"{}\" is a wave inlet, but physics \"{}\" has no {more}waves", b.name, r.physics))
                            .rule("waves.inlet_without_waves")
                    };
                    // waves stand on a free surface: one fluid comes in through an inlet
                    v.push(match self.physics.by_name(&r.physics).is_some_and(|c| c.free_surface()) {
                        true => issue("").fix("Add regular waves (1 m, 8 s)", "waves.set", json!({"physics": r.physics, "waves": Waves::regular(1.0, 8.0)})),
                        false => {
                            issue("free surface and no ").fix("Make it an inlet", "boundary.type", json!({"region": r.name, "name": b.name, "type": BoundaryType::Inlet.id()}))
                        }
                    });
                }
                let gone = |s: &String| !surfaces.contains(s) && !self.mesh_surfaces.contains(s);
                for s in &b.surfaces {
                    if gone(s) {
                        let i =
                            Issue::error(bn.clone(), format!("boundary \"{}\" names surface \"{s}\", which no part or imported mesh has", b.name)).rule("boundary.surface_missing");
                        let left: Vec<&String> = b.surfaces.iter().filter(|s| !gone(s)).collect();
                        v.push(if left.is_empty() {
                            i.fix("Delete the boundary", "setup.delete", json!({"kind": SetupKind::Boundary, "region": r.name, "name": b.name}))
                        } else {
                            i.fix(format!("Take \"{s}\" off it"), "boundary.set", json!({"region": r.name, "name": b.name, "surfaces": left}))
                        });
                    }
                    if !used.insert(s.clone()) {
                        v.push(Issue::error(bn.clone(), format!("surface \"{s}\" belongs to two boundaries; each surface can have only one")).rule("boundary.surface_twice"));
                    }
                }
                let phys = self.physics.by_name(&r.physics);
                if let Some(t) = b.heat_condition() {
                    let heat = phys.is_some_and(|c| c.energy.is_some());
                    if !heat {
                        v.push(
                            Issue::warning(bn.clone(), format!("boundary \"{}\" has a heat condition, but physics \"{}\" has no heat; it is ignored", b.name, r.physics))
                                .rule("boundary.thermal_unused")
                                .fix("Switch heat on", "energy.set", json!({"physics": r.physics, "energy": Energy::at(288.15)})),
                        );
                    }
                    if matches!(b.kind, BoundaryKind::Symmetry) && heat {
                        v.push(
                            Issue::warning(bn.clone(), format!("boundary \"{}\" is a symmetry plane, a mirror that no heat crosses; its heat condition is ignored (a slip wall takes one)", b.name))
                                .rule("boundary.thermal_symmetry")
                                .fix("Remove the heat condition", "boundary.thermal", json!({"region": r.name, "name": b.name, "thermal": null})),
                        );
                    }
                    if matches!(t, ThermalBc::HeatFlux { .. } | ThermalBc::Adiabatic | ThermalBc::Convection { .. }) && !matches!(b.kind, BoundaryKind::Wall { .. }) {
                        v.push(
                            Issue::error(bn.clone(), "a heat flux, a convection or an adiabatic condition belongs on a wall; inlets take a temperature, outlets pass heat through")
                                .rule("boundary.thermal_kind")
                                .fix("Use the default for this boundary", "boundary.thermal", json!({"region": r.name, "name": b.name, "thermal": null})),
                        );
                    }
                }
                if let Some(tw) = b.thin_wall {
                    let acts = matches!(b.kind, BoundaryKind::Wall { .. }) && b.thermal.is_some_and(|t| t.outside_resistance(Some(tw)).is_some());
                    if !acts {
                        v.push(
                            Issue::warning(bn.clone(), format!("boundary \"{}\" has a thin wall, which only acts together with a temperature or a convection condition on a wall; it is ignored", b.name))
                                .rule("boundary.thin_wall_unused")
                                .fix("Remove the thin wall", "boundary.thin_wall", json!({"region": r.name, "name": b.name, "thin_wall": null})),
                        );
                    }
                }
                if let Some(rad) = b.radiation {
                    v.extend(boundary_radiation_issues(r, b, &rad, phys, &bn));
                }
                if let Some(rough) = &b.roughness {
                    v.extend(crate::roughness::boundary_issues(r, b, rough, phys, &bn));
                }
                if b.wind.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    v.push(
                        Issue::warning(bn.clone(), format!("boundary \"{}\" has a wind profile but is not an inlet; it is ignored", b.name))
                            .rule("boundary.wind_kind")
                            .fix("Remove the wind profile", "boundary.wind", json!({"region": r.name, "name": b.name, "wind": null})),
                    );
                }
                for sc in &b.scalars {
                    if !phys.is_some_and(|c| c.scalars.iter().any(|x| x.name == sc.scalar)) {
                        v.push(
                            Issue::error(bn.clone(), format!("boundary \"{}\" sets scalar \"{}\", which physics \"{}\" does not have", b.name, sc.scalar, r.physics))
                                .rule("boundary.scalar_unknown")
                                .fix("Remove it from the boundary", "boundary.scalar", json!({"region": r.name, "name": b.name, "scalar": sc.scalar, "value": null})),
                        );
                    }
                }
                species_boundary_issues(r, b, phys, &bn, &mut v);
                if let BoundaryKind::Inlet { speed, direction, given } = b.kind {
                    if speed <= 0.0 && b.mass_flow.is_none() && b.profile.is_none() && b.tables.speed.is_none() {
                        let i = Issue::error(bn.clone(), "the inlet speed must be above zero").rule("boundary.inlet_speed");
                        // no wind at all is a set-up of its own: open sides, a start at rest and a run that counts seconds
                        let wind = !b.surfaces.is_empty() && b.surfaces.iter().all(|s| DOMAIN_SURFACES.contains(&s.as_str())) && phys.is_some_and(|c| matches!(c.phases, Phases::Single { .. }));
                        v.push(if wind {
                            i.fix("No wind: let the air stand still", "case.still_air", json!({"region": r.name}))
                                .hint("Without a wind, what is warm, light or on fire makes its own flow: the sides of the domain are open then, the air starts at rest, and the run counts seconds.")
                        } else {
                            i
                        });
                    }
                    let normal = json!({"region": r.name, "name": b.name, "kind": BoundaryKind::Inlet { speed, direction, given: InletGiven::Normal }});
                    if given != InletGiven::Normal && unit(direction).is_none() {
                        v.push(
                            Issue::error(bn.clone(), "the inlet's direction is zero: give the way the flow goes, or let it come in normal to the boundary")
                                .rule("boundary.inlet_direction")
                                .fix("Flow in normal to the boundary", "boundary.set", normal.clone()),
                        );
                    }
                    // a side of the domain the flow would leave through instead of coming in
                    let out: Vec<String> = b
                        .surfaces
                        .iter()
                        .filter(|s| matches!((b.inflow_direction_on(s), inward_normal(s)), (Some(e), Some(n)) if dot(e, n) < -1e-9))
                        .map(|s| surface_label(s))
                        .collect();
                    if !out.is_empty() {
                        v.push(
                            Issue::warning(bn.clone(), format!("inlet \"{}\" points out of the domain on its {} side: the flow would leave there", b.name, out.join(", ")))
                                .rule("boundary.inlet_outward")
                                .fix("Flow in normal to the boundary", "boundary.set", normal),
                        );
                    }
                }
                flow_inlet_issues(r, b, &bn, &mut v);
                if let Some(t) = &b.turbulence {
                    let reset = |field: &str| json!({"node": format!("regions/{}/{}/turbulence", r.name, b.name), "field": field});
                    let i = t.intensity.value;
                    if !(i > 0.0 && i <= 1.0) {
                        let why = if i > 1.0 { format!("{} is {:.0} %; type \"5 %\" or 0.05 for 5 %", i, 100.0 * i) } else { "it must be above zero".into() };
                        v.push(
                            Issue::error(bn.clone(), format!("the inlet turbulence intensity is a fraction of the inlet speed: {why}"))
                                .rule("boundary.turbulence_intensity")
                                .fix("Use the automatic 1 %", "value.reset", reset("intensity")),
                        );
                    }
                    let (ratio, len) = (t.viscosity_ratio.value, t.length_scale.value);
                    let by_length = t.specification == TurbulenceSpec::LengthScale;
                    // where the run finds the speed there is only the one it goes by
                    let known = matches!(b.kind, BoundaryKind::Inlet { .. });
                    if !((ratio > 0.0 || by_length && !known) && (len > 0.0 || !by_length && !known)) {
                        let field = if by_length { "length_scale" } else { "viscosity_ratio" };
                        v.push(
                            Issue::error(bn.clone(), "the inlet's turbulent viscosity ratio and length scale must be above zero")
                                .rule("boundary.turbulence_scale")
                                .fix("Use the automatic value", "value.reset", reset(field)),
                        );
                    }
                }
                let open = matches!(b.kind, BoundaryKind::CalmSea { .. } | BoundaryKind::Outlet { .. } | BoundaryKind::WaveInlet);
                let surface = phys.is_none_or(Continuum::free_surface);
                if b.damping.is_some() && !(open && surface) {
                    let why = if surface {
                        "which only acts next to calm-sea, outlet and wave inlet boundaries".to_string()
                    } else {
                        format!("and physics \"{}\" has no free surface for waves to run on", r.physics)
                    };
                    v.push(
                        Issue::warning(bn.clone(), format!("boundary \"{}\" has wave damping, {why}", b.name))
                            .rule("boundary.damping_unused")
                            .fix("Remove the damping", "boundary.set", serde_json::json!({"region": r.name, "name": b.name, "damping": false})),
                    );
                }
                if let Some(d) = &b.damping {
                    if d.length.value.is_nan() || d.length.value <= 0.0 || d.strength.value.is_nan() || d.strength.value < 0.0 {
                        v.push(Issue::error(bn.clone(), "the damping zone needs a length above zero and a strength of zero or more").rule("boundary.damping_values"));
                    }
                }
            }
            if r.domain.is_inside() {
                self.inside_issues(r, &node, &mut v);
            }
            crate::periodic::issues(r, &node, &self.named_surfaces(), &mut used, &mut v);
            // a part's surface that a boundary of another region takes is that region's
            // (and one no region takes is a wall in the first, which the solvers run)
            let elsewhere = |x: &str| self.regions.iter().any(|o| o.name != r.name && o.boundaries.iter().any(|b| b.surfaces.iter().any(|y| y == x)));
            let first = self.regions.get(0).is_some_and(|f| f.name == r.name);
            let parts_unassigned: Vec<String> =
                surfaces.iter().filter(|s| first && !self.file_mesh && !s.starts_with("domain/") && !used.contains(*s) && !elsewhere(s)).cloned().collect();
            if !parts_unassigned.is_empty() {
                v.push(Issue::info(node.clone(), format!("{} is not in any boundary and is treated as a wall", parts_unassigned.join(", "))).rule("boundary.default_wall"));
            }
            // a side of the region no boundary takes (after a boundary was deleted, or a surface
            // taken off one) is a no-slip wall, as a part's surface no boundary takes is: both
            // solvers run it so ([`Setup::default_boundary`])
            // (a mesh read from a file has its own patches and no tunnel sides, and a fluid inside
            // the parts has none either: nothing is open)
            let boxed = !self.file_mesh && !r.domain.is_inside();
            let open: Vec<&str> = if boxed { DOMAIN_SURFACES.iter().copied().filter(|s| !used.contains(*s)).collect() } else { vec![] };
            if !open.is_empty() {
                let sides: Vec<String> = open.iter().map(|s| surface_label(s)).collect();
                let (sides, one) = match sides.split_last() {
                    Some((last, rest)) if !rest.is_empty() => (format!("{} and {last} sides are", rest.join(", ")), false),
                    _ => (format!("{} side is", sides.join("")), true),
                };
                let (it, a_wall, walls) = if one { ("it", "a no-slip wall", "a slip wall") } else { ("them", "no-slip walls", "slip walls") };
                let issue = Issue::warning(node.clone(), format!("the region's {sides} in no boundary: the solvers take {it} as {a_wall}")).rule("boundary.side_open");
                // the boundary of other sides that are walls or mirror planes takes them, else
                // they become slip walls, as a wind tunnel's sides are
                let side_of = |b: &&Boundary| b.surfaces.iter().filter(|x| x.starts_with("domain/")).count();
                let like = r.boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry) && side_of(b) > 0).max_by_key(side_of);
                // the way in of a wind tunnel, with an outlet and no other way in, is an inlet
                let start = match crate::initial::start_of(self, r) {
                    Some(Initial::Uniform { velocity: [x, y, z] }) => (x * x + y * y + z * z).sqrt(),
                    _ => 0.0,
                };
                let speed = self.inflow_speed(r).unwrap_or(start);
                let on_side = |f: &dyn Fn(&BoundaryKind) -> bool| r.boundaries.iter().any(|b| side_of(&b) > 0 && f(&b.kind));
                let sea = |k: &BoundaryKind| matches!(k, BoundaryKind::CalmSea { .. } | BoundaryKind::WaveInlet);
                let blows = open == ["domain/x-"] && speed > 0.0 && on_side(&|k| matches!(k, BoundaryKind::Outlet { .. })) && !on_side(&|k| k.lets_flow_in() || sea(k));
                let issue = match like {
                    _ if blows => {
                        let boundary = Boundary {
                            name: r.boundaries.unique_name("Inlet"),
                            surfaces: vec!["domain/x-".into()],
                            kind: BoundaryKind::inlet(speed, [1.0, 0.0, 0.0]),
                            provenance: Provenance::User,
                            ..Boundary::default_wall("")
                        };
                        issue.fix(
                            format!("Make it an inlet ({})", crate::units::Quantity::format(speed, "m/s").unwrap_or_default()),
                            "boundary.add",
                            json!({"region": r.name, "boundary": boundary}),
                        )
                    }
                    Some(b) => {
                        let mut surfaces = b.surfaces.clone();
                        surfaces.extend(open.iter().map(|s| s.to_string()));
                        issue.fix(format!("Add {it} to {}", b.name), "boundary.set", json!({"region": r.name, "name": b.name, "surfaces": surfaces}))
                    }
                    None => {
                        let boundary = json!({"name": r.boundaries.unique_name("Sides"), "surfaces": open, "type": "wall", "slip": true});
                        issue.fix(format!("Make {it} {walls}"), "boundary.add", json!({"region": r.name, "boundary": boundary}))
                    }
                };
                v.push(issue.hint(format!("Or give {it} a boundary of {} own: right-click Boundaries, then New boundary.", if one { "its" } else { "their" })));
            }
        }
        // a part's surface belongs to one region; and the solvers run the first region only
        for (i, r) in self.regions.iter().enumerate().skip(1) {
            let node = NodePath::new(&["regions", &r.name]);
            for b in r.boundaries.iter() {
                for x in b.surfaces.iter().filter(|x| !x.starts_with("domain/")) {
                    if let Some(o) = self.regions.iter().take(i).find(|o| o.boundaries.iter().any(|ob| ob.surfaces.contains(x))) {
                        v.push(
                            Issue::error(node.child(&b.name), format!("surface \"{x}\" is in region \"{}\" too; a part's surface belongs to one region", o.name))
                                .rule("boundary.surface_twice")
                                .hint("Assign its part to one region: right-click the part under Geometry > Parts, then Assign to region…"),
                        );
                    }
                }
            }
            let first = &self.regions.0[0].name;
            v.push(
                Issue::warning(node, format!("region \"{}\" is set up but not run: the solvers run only the first region, \"{first}\", in which its parts are walls", r.name))
                    .rule("region.not_run"),
            );
        }
        for b in self.bodies.iter() {
            let node = NodePath::new(&["bodies", &b.name]);
            if b.mass <= 0.0 {
                v.push(Issue::error(node.clone(), "the body's mass must be above zero").rule("body.mass"));
            }
            if b.free() && b.inertia.iter().any(|&i| i <= 0.0) {
                v.push(Issue::error(node.clone(), "a body free to rotate needs moments of inertia above zero").rule("body.inertia"));
            }
            if b.surfaces.is_empty() {
                v.push(Issue::error(node.clone(), "the body has no surfaces; pick the part surfaces that move with it").rule("body.no_surfaces"));
            }
            for s in b.surfaces.iter().filter(|s| !surfaces.contains(s) && !self.mesh_surfaces.contains(s)) {
                v.push(Issue::error(node.clone(), format!("the body names surface \"{s}\", which no part has")).rule("body.surface_missing"));
            }
            if b.free() && !self.physics.iter().any(|c| c.gravity.is_some()) {
                v.push(Issue::warning(node.clone(), "the body is free to move but there is no gravity; it will only move under fluid forces").rule("body.no_gravity"));
            }
        }
        for b in self.bodies.iter() {
            if let Some(l) = &b.launch {
                let node = NodePath::new(&["bodies", &b.name, "launch"]);
                if !(0.0..std::f64::consts::FRAC_PI_2).contains(&l.ramp_angle) {
                    v.push(Issue::error(node.clone(), "the ramp angle must be between 0° and 90° below horizontal").rule("launch.angle"));
                }
                if l.ramp_end_height <= 0.0 {
                    v.push(Issue::error(node.clone(), "the ramp end must be above the water (drop height above zero)").rule("launch.height"));
                }
                if l.friction.value < 0.0 || l.slide_length < 0.0 {
                    v.push(Issue::error(node.clone(), "friction and slide length cannot be negative").rule("launch.negative"));
                }
            }
        }
        for r in self.regions.iter() {
            let Some(m) = &r.sea_mesh else { continue };
            let node = NodePath::new(&["regions", &r.name, "sea_mesh"]);
            let moving = self.bodies.iter().filter(|b| b.free()).count();
            if m.body_mesh_motion.value == BodyMeshMotion::WholeDomain && moving > 1 {
                v.push(Issue::error(node.clone(), format!("{moving} bodies move, but the whole sea can follow only one of them")).rule("motion.whole_domain_one_body").fix(
                    "Use overset",
                    "value.set",
                    json!({"node": node.to_string(), "field": "body_mesh_motion", "value": "overset"}),
                ));
            }
            let outer = m.hull_zone_outer_cell();
            let bg = m.background_cell_at_hull_zone.value;
            if m.body_mesh_motion.value == BodyMeshMotion::Overset && outer > 0.0 && bg > 0.0 && !(0.5..=2.0).contains(&(bg / outer)) {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!("the sea's cells around the hull zone ({bg:.3}) are {:.1}× the hull zone's outer cells ({outer:.3}); overset hands over best between cells of about the same size (0.5–2×)", bg / outer, bg = In(bg, "m"), outer = In(outer, "m")),
                    )
                    .rule("sea.hull_zone_hand_over")
                    .fix("Match the hull zone", "value.reset", json!({"node": node.to_string(), "field": "background_cell_at_hull_zone"})),
                );
            }
            if m.body_mesh_motion.value == BodyMeshMotion::Overset && !(m.hull_zone.value > 0.0 && m.hull_cell.value > 0.0) {
                v.push(Issue::error(node.clone(), "overset needs a hull zone: its margin and its cell size must be above zero").rule("motion.overset_needs_hull_zone").fix(
                    "Use automatic hull zone",
                    "value.reset",
                    json!({"node": node.to_string(), "field": "hull_zone"}),
                ));
            }
        }
        for r in self.regions.iter().filter(|r| r.sea_mesh.as_ref().is_some_and(|m| m.pose.value == SeaPose::HandOff && m.body_mesh_motion.value == BodyMeshMotion::WholeDomain)) {
            for b in self.bodies.iter() {
                let (Some(l), BodyMotion::Free { dofs }) = (&b.launch, &b.motion) else { continue };
                // the boat leaves the ramp pitched at least by the ramp angle and floats level later
                let pitch = l.ramp_angle.abs().to_degrees();
                if dofs[4] && pitch > SEA_PITCH_LIMIT_DEG {
                    v.push(
                        Issue::warning(
                            NodePath::new(&["regions", &r.name, "sea_mesh"]),
                            format!(
                                "\"{}\" will pitch by about {pitch:.0}° or more after the hand-off; the sea mesh turns with the boat, so the free-surface band tilts away from the water by as much",
                                b.name
                            ),
                        )
                        .rule("sea.pitch_change")
                        .fix("Use overset", "value.set", json!({"node": format!("regions/{}/sea_mesh", r.name), "field": "body_mesh_motion", "value": "overset"}))
                        .hint("with overset the hull zone turns with the boat and the sea stays still and level"),
                    );
                }
            }
        }
        for p in self.panels.iter() {
            let node = NodePath::new(&["panels", &p.name]);
            if self.bodies.find(&p.body).is_none() {
                v.push(Issue::error(node.clone(), format!("panels \"{}\" are on body \"{}\", which does not exist", p.name, p.body)).rule("panels.body_missing"));
            }
            if p.size.value <= 0.0 {
                v.push(Issue::error(node.clone(), "the panel size must be above zero").rule("panels.size"));
            }
        }
        for r in self.regions.iter() {
            for b in r.boundaries.iter().filter(|b| b.direction_frame.is_some()) {
                let node = NodePath::new(&["regions", &r.name, &b.name]);
                if let Err(e) = self.frame_named(b.direction_frame.as_deref()) {
                    v.push(Issue::error(node, format!("boundary \"{}\" gives its direction in a frame: {e}", b.name)).rule("boundary.frame_missing"));
                }
            }
        }
        for f in self.frames.iter() {
            let node = NodePath::new(&["frames", &f.name]);
            if f.name == LAB_FRAME {
                v.push(Issue::warning(node.clone(), "\"Lab\" is what a direction without a frame is written in; a frame called that cannot be picked: rename it").rule("frame.lab_name"));
            }
            if let Some(m) = axes_problem(f.x, f.z, "x", "z") {
                v.push(Issue::error(node.clone(), format!("frame \"{}\": {m}", f.name)).rule("frame.axes"));
            }
            if let Some(b) = &f.body {
                if self.bodies.find(b).is_none() {
                    v.push(Issue::error(node.clone(), format!("frame \"{}\" moves with body \"{b}\", which does not exist", f.name)).rule("frame.body_missing"));
                }
            }
        }
        v.extend(crate::solid::issues(self));
        v.extend(crate::phase_change::issues(self));
        v.extend(crate::fsi::issues(self));
        v.extend(crate::particles::issues(self));
        v.extend(crate::acoustics::issues(self));
        v.extend(crate::ventilation::issues(self));
        v.extend(crate::broadband::issues(self));
        v.extend(crate::solar::issues(self));
        v.extend(crate::mixture::issues(self));
        v.extend(crate::eulerian::issues(self));
        v.extend(crate::film::issues(self));
        v.extend(crate::mooring::issues(self));
        v
    }
}

impl Setup {
    /// The frame named `name` (`None`, "" and "Lab": no frame, the global axes), or what is wrong.
    pub fn frame_named(&self, name: Option<&str>) -> Result<Option<&Frame>, String> {
        match name.map(str::trim).filter(|n| !n.is_empty() && *n != LAB_FRAME) {
            None => Ok(None),
            Some(n) => self.frames.by_name(n).map(Some).ok_or_else(|| format!("no frame named \"{n}\"")),
        }
    }

    /// The lab vector for a direction `v` written in frame `frame` (`None` or "Lab": as is), at
    /// lab point `at` (needed by a cylindrical frame, whose directions turn round its axis; None:
    /// where its angle is 0). The helper that every direction or axis with a frame reference
    /// ([`Boundary::direction_frame`], a part's placement frame, a physics zone's axis) resolves
    /// through when a run starts.
    pub fn resolve_direction(&self, frame: Option<&str>, v: [f64; 3], at: Option<[f64; 3]>) -> Result<[f64; 3], String> {
        match self.frame_named(frame)? {
            None => Ok(v),
            Some(f) => f.vector_to_lab(v, at).ok_or_else(|| format!("frame \"{}\" has axes that are zero or along each other", f.name)),
        }
    }

    /// Write every direction that has a frame reference as the lab direction it means, and drop
    /// the reference: what a run is made from (the case itself keeps its frames). Returns what
    /// could not be resolved (a frame that is gone or has bad axes), each with the direction left
    /// as it was.
    pub fn resolve_frames(&mut self) -> Vec<String> {
        let mut problems = vec![];
        let frames = self.frames.clone();
        let probe = Setup { frames, ..Setup::default() };
        for r in self.regions.0.iter_mut() {
            for b in r.boundaries.0.iter_mut() {
                let Some(f) = b.direction_frame.take() else { continue };
                if let BoundaryKind::Inlet { direction, .. } = &mut b.kind {
                    match probe.resolve_direction(Some(&f), *direction, None) {
                        Ok(d) => *direction = d,
                        Err(e) => problems.push(format!("inlet \"{}\": {e}", b.name)),
                    }
                }
            }
        }
        problems
    }

    /// Problems with a physics' density model and gas mixture.
    fn species_issues(&self, c: &Continuum, node: &NodePath, v: &mut Vec<Issue>) {
        let dn = node.child("density");
        if let Some(p) = c.density.problem() {
            v.push(Issue::error(dn.clone(), p).rule("density.values"));
        }
        if !c.density.is_constant() {
            if c.free_surface() {
                v.push(
                    Issue::error(dn.clone(), "a free surface keeps each fluid's own density: the density model is for one fluid or a gas mixture")
                        .rule("density.free_surface")
                        .fix("Use constant density", "density.set", json!({"physics": c.name, "density": DensityModel::Constant})),
                );
            }
            if !c.equation_of_state.is_constant_density() {
                v.push(
                    Issue::error(dn.clone(), "this physics is an ideal gas (the density follows pressure and temperature) and has a low-Mach density model too: pick one")
                        .rule("density.two_models")
                        .fix("Keep the compressible ideal gas", "density.set", json!({"physics": c.name, "density": DensityModel::Constant})),
                );
            }
            if c.gravity.is_none() && c.density == DensityModel::Boussinesq {
                v.push(
                    Issue::warning(dn.clone(), "Boussinesq density acts only through gravity, which is off: the run is the same as with constant density")
                        .rule("density.boussinesq_gravity")
                        .fix("Switch gravity on", "physics.set", json!({"name": c.name, "gravity": STANDARD_GRAVITY})),
                );
            }
            // the variable density carries the weight of warm fluid and of the gases itself
            let mut unused: Vec<String> = Vec::new();
            if c.density.is_variable() && c.energy.as_ref().is_some_and(|e| e.buoyancy) {
                unused.push("the energy equation's buoyancy".into());
            }
            if c.density.is_variable() {
                unused.extend(c.scalars.iter().filter(|s| s.expansion.is_some()).map(|s| format!("scalar \"{}\"'s expansion", s.name)));
            }
            if !unused.is_empty() {
                let text = format!("with variable density the fluid's weight comes from its density, so {} is not used", unused.join(" and "));
                v.push(Issue::info(dn.clone(), text).rule("density.boussinesq_unused"));
            }
        }
        let Some(sp) = &c.species else { return };
        let sn = node.child("species");
        if c.free_surface() {
            v.push(Issue::error(sn.clone(), "gas mixtures are not available with a free surface yet").rule("species.free_surface").fix(
                "Remove the gases",
                "species.set",
                json!({"physics": c.name, "species": null}),
            ));
        }
        if let Some(p) = sp.problem() {
            v.push(Issue::error(sn.clone(), p).rule("species.mixture"));
        }
        if matches!(c.density, DensityModel::Polynomial { .. }) && !sp.components.is_empty() {
            v.push(Issue::info(sn.clone(), "the density polynomial follows the temperature only: the gases do not change the density").rule("species.polynomial_density"));
        }
        if sp.components.is_empty() {
            v.push(Issue::info(sn.clone(), format!("the mixture has only its carrier gas ({}): add the gas that is released", sp.carrier)).rule("species.empty"));
        }
    }
}

/// Problems with a boundary's gas conditions.
/// The checks of the mass-flow, volume-flow and total-pressure inlets and of an inlet's profile
/// file (rules `boundary.flow_rate`, `boundary.flow_direction`, `boundary.total_pressure`,
/// `boundary.profile_file`, `boundary.profile_kind`).
fn flow_inlet_issues(r: &Region, b: &Boundary, bn: &NodePath, v: &mut Vec<Issue>) {
    let (rate, direction, what) = match b.kind {
        BoundaryKind::MassFlowInlet { mass_flow_rate, direction, .. } => (Some(mass_flow_rate), direction, "mass flow rate (kg/s)"),
        BoundaryKind::VolumeFlowInlet { volume_flow_rate, direction, .. } => (Some(volume_flow_rate), direction, "volume flow rate (m\u{b3}/s)"),
        BoundaryKind::TotalPressureInlet { total_pressure, direction, temperature } => {
            if !total_pressure.is_finite() {
                v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the total pressure must be a number", b.name)).rule("boundary.total_pressure"));
            }
            if temperature.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
                v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the total temperature must be above 0 K", b.name)).rule("boundary.total_pressure"));
            }
            (None, direction, "")
        }
        _ => (None, None, ""),
    };
    if let Some(q) = rate {
        if !(q.is_finite() && q > 0.0) {
            v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the {what} must be above zero", b.name)).rule("boundary.flow_rate"));
        }
    }
    if direction.is_some_and(|d| unit(d).is_none()) {
        v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the flow direction is zero: give the way the flow goes, or let it come in normal to the boundary", b.name)).rule("boundary.flow_direction"));
    }
    if let Some(p) = &b.profile {
        if !matches!(b.kind, BoundaryKind::Inlet { .. }) {
            v.push(
                Issue::warning(bn.clone(), format!("boundary \"{}\" has a profile file but is not a velocity inlet; it is ignored", b.name))
                    .rule("boundary.profile_kind")
                    .fix("Remove the profile", "boundary.profile", json!({"region": r.name, "name": b.name, "profile": null})),
            );
        } else if let Some(e) = p.problem() {
            v.push(Issue::error(bn.clone(), format!("inlet \"{}\": {e}", b.name)).rule("boundary.profile_file"));
        }
    }
}

fn species_boundary_issues(r: &Region, b: &Boundary, phys: Option<&Continuum>, bn: &NodePath, v: &mut Vec<Issue>) {
    let sp = phys.and_then(|c| c.species.as_ref());
    let mut total = 0.0;
    for sc in &b.species {
        if !sp.is_some_and(|s| s.component(&sc.gas).is_some()) {
            v.push(
                Issue::error(bn.clone(), format!("boundary \"{}\" sets gas \"{}\", which is not in physics \"{}\"'s mixture", b.name, sc.gas, r.physics))
                    .rule("boundary.species_unknown")
                    .fix("Remove it from the boundary", "boundary.species", json!({"region": r.name, "name": b.name, "gas": sc.gas, "mass_fraction": null})),
            );
        }
        if !(0.0..=1.0).contains(&sc.mass_fraction) {
            v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the mass fraction of {} must be between 0 and 1", b.name, sc.gas)).rule("boundary.species_fraction"));
        }
        total += sc.mass_fraction;
    }
    if total > 1.0 + 1e-9 {
        v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the mass fractions of its gases add up to {total:.3}, more than 1", b.name)).rule("boundary.species_fraction"));
    }
    if let Some(m) = b.mass_flow {
        if !matches!(b.kind, BoundaryKind::Inlet { .. }) {
            v.push(Issue::warning(bn.clone(), format!("boundary \"{}\" has a mass flow but is not an inlet; it is ignored", b.name)).rule("boundary.mass_flow_kind").fix(
                "Remove the mass flow",
                "boundary.mass_flow",
                json!({"region": r.name, "name": b.name, "mass_flow": null}),
            ));
        } else if !(m.is_finite() && m > 0.0) {
            v.push(Issue::error(bn.clone(), format!("boundary \"{}\": the mass flow must be above zero (kg/s)", b.name)).rule("boundary.mass_flow"));
        } else if phys.is_some_and(|c| c.free_surface()) {
            v.push(
                Issue::warning(bn.clone(), format!("boundary \"{}\" has a mass flow, which the free-surface solver does not use: it takes the inlet's speed", b.name))
                    .rule("boundary.mass_flow_free_surface"),
            );
        }
    }
}

/// Kinds of setup object, for [`SetupEdit::Delete`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SetupKind {
    Material,
    Part,
    Physics,
    Region,
    Boundary,
    Body,
    Panels,
    Frame,
    /// A physics zone of a region (porous medium, propeller disk, rotating frame).
    Zone,
    /// A periodic pair of a region.
    Periodic,
    /// A mesh interface of a region.
    Interface,
    Solid,
    /// A fluid–structure coupling.
    Fsi,
    /// A particle injector.
    Injector,
}

/// A change to the setup, as a command with a stable id (`physics.set`, `boundary.add`, …).
/// Fields left out stay as they are. After every change the physics dependency rules run, and
/// what they changed comes back in [`SetupDone::changes`].
// One edit at a time passes through here (a command's payload, never a list of them), so the
// size of the physics a `physics.add` carries costs nothing worth boxing it for.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "command")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
// A command is built once per user action, so the size of its largest variant (a whole
// physics) does not matter; boxing it would only change every place that builds one.
pub enum SetupEdit {
    /// Change physics settings. Dependencies are added (a free surface brings gravity and a
    /// transient run).
    #[serde(rename = "physics.set")]
    SetPhysics {
        name: String,
        time: Option<Time>,
        turbulence: Option<Turbulence>,
        /// Wall treatment of RANS models.
        #[serde(default)]
        wall_treatment: Option<WallTreatment>,
        /// Gravity vector, m/s².
        gravity: Option<[f64; 3]>,
        /// Switch gravity off.
        #[serde(default)]
        gravity_off: bool,
        phases: Option<Phases>,
        initial: Option<Initial>,
        /// Constant density (incompressible) or an ideal gas (compressible; heat comes on with it).
        #[serde(default)]
        equation_of_state: Option<EquationOfState>,
        /// The reference (operating) pressure, Pa: the absolute pressure that gauge pressures are
        /// relative to (automatic 101 325; setting it locks it, `value.reset` hands it back).
        #[serde(default)]
        reference_pressure: Option<f64>,
    },
    /// Set how a physics' flow starts: `initial` the velocity (uniform with `velocity`;
    /// from_inlets, the first inlet's flow everywhere; field, `velocity` as three expressions of
    /// x, y and z with units; calm_water with `level`), `pressure` the gauge pressure it starts
    /// at (Pa), `turbulence` the intensity and turbulent viscosity ratio it starts with, or
    /// `turbulence_from_inlet` for the first inlet's again (the default). Fields left out stay
    /// ("Initial Conditions" of the physics continuum in STAR-CCM+, Fluent's Solution
    /// Initialization).
    #[serde(rename = "initial.set")]
    SetInitial {
        physics: String,
        #[serde(default)]
        initial: Option<Initial>,
        /// Gauge pressure at the start, Pa.
        #[serde(default)]
        pressure: Option<f64>,
        #[serde(default)]
        turbulence: Option<StartTurbulence>,
        /// Start from the first inlet's turbulence again.
        #[serde(default)]
        turbulence_from_inlet: bool,
    },
    /// Give a region a start of its own, in place of its physics' (`initial` as physics.set
    /// takes it), or its physics' again (`initial` null or left out) ("Initial Condition
    /// Option" of a region in STAR-CCM+, patching a cell zone in Fluent).
    #[serde(rename = "region.initial")]
    SetRegionInitial {
        region: String,
        #[serde(default)]
        initial: Option<Initial>,
    },
    #[serde(rename = "physics.add")]
    AddPhysics { physics: Continuum },
    /// Put waves on a physics' free surface (None: calm water). Wave inlet boundaries bring them
    /// in; damping zones size themselves to the wave length.
    #[serde(rename = "waves.set")]
    SetWaves { physics: String, waves: Option<Waves> },
    /// Pick the theory of a physics' regular waves (None: the simplest within 2 % of the exact
    /// wave, chosen automatically).
    #[serde(rename = "waves.theory")]
    SetWaveTheory { physics: String, theory: Option<fluidcraft_waves::Theory> },
    /// Switch heat on (with its settings) or off (None) for a physics.
    #[serde(rename = "energy.set")]
    SetEnergy { physics: String, energy: Option<Energy> },
    /// Set the large-eddy and detached-eddy settings of a physics: the LES subgrid model
    /// (wale, smagorinsky, dynamic_smagorinsky) and its constant (C_w or C_s; reset it with
    /// value.reset), the DES formulation (des, ddes, iddes) and the RANS model under it
    /// (k_omega_sst, spalart_allmaras), the time statistics (auto: on for LES and DES; on: also
    /// for other transient runs; off) and when they start (s), and synthetic inflow turbulence
    /// at the inlets (synthetic_inflow true: the synthetic eddy method, with each inlet's
    /// turbulence intensity and length scale). Pick LES or DES itself with physics.set
    /// turbulence "les" or "des".
    #[serde(rename = "scale_resolving.set")]
    SetScaleResolving {
        physics: String,
        #[serde(default)]
        subgrid: Option<SubgridModel>,
        #[serde(default)]
        constant: Option<f64>,
        #[serde(default)]
        des: Option<DesVariant>,
        #[serde(default)]
        des_base: Option<DesBase>,
        #[serde(default)]
        statistics: Option<Statistics>,
        #[serde(default)]
        statistics_start: Option<f64>,
        #[serde(default)]
        synthetic_inflow: Option<bool>,
    },
    /// Switch cavitation on (with its model and pressures) or off (None) for a physics. On, a
    /// one-fluid physics becomes the liquid and water vapour.
    #[serde(rename = "cavitation.set")]
    SetCavitation { physics: String, cavitation: Option<Cavitation> },
    /// Put more fluids between the liquid and the gas of a physics' free surface, with where each
    /// starts (None: the two fluids of the phases only). `liquid` and `gas` set the free
    /// surface's own fluids too; a one-fluid physics gets its material as the liquid and air as
    /// the gas.
    #[serde(rename = "multiphase.set")]
    SetMultiphase {
        physics: String,
        multiphase: Option<Multiphase>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        liquid: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gas: Option<String>,
    },
    /// Switch the curvature correction of a physics' RANS model on or off (on: k-ω SST and
    /// Spalart–Allmaras feel the rotation and curvature of the streamlines; Spalart & Shur 1997,
    /// Smirnov & Menter 2009) and set its strength (scale, C_scale: 1 as published, smaller a
    /// milder correction; a scale switches it on; reset it with value.reset). See
    /// [`crate::curvature`].
    #[serde(rename = "curvature_correction.set")]
    SetCurvatureCorrection {
        physics: String,
        #[serde(default)]
        on: Option<bool>,
        #[serde(default)]
        scale: Option<f64>,
    },
    /// Switch surface tension on a physics' free surface on (`{}`: the coefficient of the liquid
    /// against the gas, automatic for water and sea water under air; `{"coefficient": 0.03}` in
    /// N/m) or off (None). On, a one-fluid physics becomes its material under air. Each wall's
    /// contact angle is set on its boundary (boundary.contact_angle).
    #[serde(rename = "surface_tension.set")]
    SetSurfaceTension { physics: String, surface_tension: Option<SurfaceTension> },
    /// Switch evaporation and condensation at a physics' free surface on (`{}`: the Lee model
    /// with the automatic saturation temperature and latent heat of water and coefficients
    /// chosen for the mesh; or give `saturation_temperature` K, `latent_heat` J/kg,
    /// `evaporation_coefficient` and `condensation_coefficient` 1/s, `reference_pressure` Pa
    /// and a `saturation_law`) or off (None). On, a physics of water under air or water vapour
    /// becomes water and steam at 100 °C, and heat comes on at the saturation temperature.
    #[serde(rename = "evaporation.set")]
    SetEvaporation { physics: String, evaporation: Option<crate::evaporation::Evaporation> },
    /// Set the static contact angle of a wall boundary with the free surface, degrees, measured
    /// through the liquid: below 90° the liquid wets the wall (water on glass), above it does not
    /// (water on PTFE, about 110°); None: 90°, the surface meets the wall square. It acts with
    /// surface tension on the region's physics.
    #[serde(rename = "boundary.contact_angle")]
    SetContactAngle { region: String, name: String, angle: Option<f64> },
    /// Set how high the water stands that comes in through a velocity inlet of a free-surface run, m
    /// against gravity: water below the level, air above, both at the inlet's speed, as at the inflow
    /// end of a towing tank; None: water over the whole inlet. The far end is then a calm sea at the
    /// same level (boundary.type calm_sea), which holds the water back.
    #[serde(rename = "boundary.water_level")]
    SetWaterLevel { region: String, name: String, level: Option<f64> },
    /// Write an inlet's direction in a frame (`frame` names one of the case's frames: a cylindrical
    /// frame reads the direction as radial, tangential and axial components; None: the lab, the
    /// global axes). The direction keeps its three numbers; they now mean the frame's axes.
    #[serde(rename = "boundary.direction_frame")]
    SetDirectionFrame { region: String, name: String, frame: Option<String> },
    /// Switch the quadratic constitutive relation (QCR) of a physics' RANS model on or off (on:
    /// Spalart–Allmaras and k-ω SST give the secondary flows in the corners of ducts and at
    /// junctions; Spalart 2000) and pick its form (variant: qcr2000, the default, qcr2013 or
    /// qcr2013_v; a form switches it on). See [`crate::turbulence_options`].
    #[serde(rename = "qcr.set")]
    SetQcr {
        physics: String,
        #[serde(default)]
        on: Option<bool>,
        #[serde(default)]
        variant: Option<crate::turbulence_options::QcrVariant>,
    },
    /// Switch the Kato–Launder production of the standard and RNG k-ε models on or off (on: the
    /// production follows strain times vorticity, so no turbulence builds up where the flow
    /// stagnates; Kato & Launder 1993). See [`crate::turbulence_options`].
    #[serde(rename = "kato_launder.set")]
    SetKatoLaunder { physics: String, on: bool },
    /// Switch the full viscous stress at the interface of a physics on or off (on: the momentum
    /// equation takes the transposed part ∇·(μ (∇u)ᵀ) of the viscous stress where the viscosity
    /// jumps, which a viscous liquid's wave damping needs; off: the Laplacian alone). See
    /// [`crate::viscous_stress`].
    #[serde(rename = "full_viscous_stress.set")]
    SetFullViscousStress { physics: String, on: bool },
    /// Turbulence options of a free-surface (VOF) physics (the model it picks always runs there if
    /// the solver takes it): `interface_damping` switches the damping of turbulence at the interface on or off (a source in ω of k-ω SST,
    /// DES and SAS that stops the velocity jump at the surface from producing turbulence;
    /// Egorov 2004) and `damping_factor` is its factor B (a factor switches the damping on;
    /// reset it with value.reset). See [`crate::free_surface_turbulence`].
    #[serde(rename = "free_surface_turbulence.set")]
    SetFreeSurfaceTurbulence {
        physics: String,
        #[serde(default)]
        interface_damping: Option<bool>,
        #[serde(default)]
        damping_factor: Option<f64>,
    },
    /// Add a passive scalar to a physics (or replace the one with its name).
    #[serde(rename = "scalar.add")]
    AddScalar { physics: String, scalar: PassiveScalar },
    /// Remove a passive scalar from a physics, and its boundary conditions.
    #[serde(rename = "scalar.remove")]
    RemoveScalar { physics: String, name: String },
    /// Set what a boundary does with heat (None: the default for its kind).
    #[serde(rename = "boundary.thermal")]
    SetBoundaryThermal { region: String, name: String, thermal: Option<ThermalBc> },
    /// Give a wall a thin wall (a layer of solid with a thickness and a conductivity, in series
    /// with its heat condition), or take it off (None).
    #[serde(rename = "boundary.thin_wall")]
    SetBoundaryThinWall { region: String, name: String, thin_wall: Option<ThinWall> },
    /// Switch thermal radiation on (its model and the fluid's absorption, scattering and
    /// refractive index) or off (None) for a physics with heat.
    #[serde(rename = "radiation.set")]
    SetRadiation { physics: String, radiation: Option<Radiation> },
    /// Set what a boundary does with radiation: a wall's emissivity, the radiation temperature
    /// of an inlet or outlet (None: a black wall, surroundings at the boundary's temperature).
    #[serde(rename = "boundary.radiation")]
    SetBoundaryRadiation { region: String, name: String, radiation: Option<SurfaceRadiation> },
    /// Give an inlet an atmospheric boundary layer (None: uniform inflow). Its speed is then the
    /// wind at the profile's reference height.
    #[serde(rename = "boundary.wind")]
    SetBoundaryWind { region: String, name: String, wind: Option<crate::wind::WindProfile> },
    /// Give a velocity inlet its velocity from a CSV file (None: the inlet's own speed and
    /// direction): columns x, y, z, u, v, w with a header row; `method` nearest or
    /// inverse_distance (the default). A relative `file` is from the case file's folder.
    #[serde(rename = "boundary.profile")]
    SetBoundaryProfile { region: String, name: String, profile: Option<crate::profile::InletProfile> },
    /// Make a velocity inlet's speed (`quantity` speed) or a temperature wall's temperature
    /// (`quantity` temperature) follow a table of the case in time ("Given as: Table (time)"):
    /// `{"name": "Ramp", "time": "t", "value": "U"}`, its time and value columns; linear between
    /// rows, held before the first and after the last. A run in time takes the value at the end of
    /// each time step, a steady run the value at time 0 (the number then shows it). None: the
    /// value is a plain number again, the one it has. Replaces an expression the number followed.
    #[serde(rename = "boundary.table")]
    SetBoundaryTable { region: String, name: String, quantity: crate::given::Timed, table: Option<crate::given::TimeTable> },
    /// Make a number of a boundary follow a function of the position and the time ("Given as:
    /// Function"; a field function in STAR-CCM+, an expression profile or UDF in Fluent). `field` is
    /// `speed` (a velocity inlet), `pressure` (an outlet), `total_pressure`, `mass_flow_rate` or
    /// `volume_flow_rate` (time only), `thermal.value` (a wall's temperature or heat flux, an
    /// inlet's temperature) or `scalars.<name>.value`. `expression` is a formula of the variables x,
    /// y, z (m), t (s), radius (m from the middle of the surface), edge (m from its edge along the
    /// walls), width (its hydraulic diameter, m) and value (the number itself, which stays), with
    /// the case's parameters as ${Name}, units, functions and choices `condition ? a : b`: "2 *
    /// value * (1 - (2 * radius / width)^2)" is the developed laminar flow in a round pipe, "value *
    /// (max(z, 0 m) / 10 m)^0.16" a wind, "value * min(t / 1 s, 1)" a ramp. Its unit is checked
    /// against the number's. A run in time takes the value at the end of each time step, a steady
    /// run t = 0. It takes the place of a table or profile of the same number. None: the number
    /// alone again.
    #[serde(rename = "boundary.function")]
    SetBoundaryFunction { region: String, name: String, field: String, expression: Option<String> },
    /// Give a temperature wall its temperature from a table of the case over its surface (None:
    /// the wall's own temperature): `{"table": {"name": "Outlet", "x": "X", "y": "Y", "z": "Z",
    /// "value": ["T"]}, "method": "nearest"}`; the columns are the table's, in its units.
    #[serde(rename = "boundary.temperature_profile")]
    SetBoundaryTemperatureProfile { region: String, name: String, profile: Option<crate::given::TemperatureProfile> },
    /// Give a velocity inlet's turbulence from a table of the case over its surface (None: the
    /// inlet's own): `{"table": {"name": "Outlet", "x": "X", "y": "Y", "z": "Z", "value":
    /// ["I"]}}` for the intensity, or two value columns for k and `second` (omega or epsilon).
    #[serde(rename = "boundary.turbulence_profile")]
    SetBoundaryTurbulenceProfile { region: String, name: String, profile: Option<crate::given::TurbulenceProfile> },
    /// Make a no-slip wall rough (None: smooth): an equivalent sand-grain height k_s in m
    /// (type sand_grain; or colebrook, with an optional roughness constant), or the roughness
    /// length z₀ in m of the ground under a wind (type roughness_length). See
    /// [`crate::roughness`].
    #[serde(rename = "boundary.roughness")]
    SetBoundaryRoughness { region: String, name: String, roughness: Option<crate::roughness::WallRoughness> },
    /// Make a no-slip wall move (None: it stands still): slide at a velocity
    /// (`{"type": "slides", "velocity": [x, y, z]}`, m/s; only the part along each face counts: a
    /// belt, a lid, a moving ground), or turn about an axis at a rate in rpm
    /// (`{"type": "rotating", "rpm", "origin", "axis"}`, right-handed about the axis), or with a
    /// rotating zone of its region (`{"type": "with_zone", "zone"}`), as the blades and hub of a
    /// rotor inside its rotating frame do.
    #[serde(rename = "boundary.motion")]
    SetBoundaryMotion { region: String, name: String, motion: Option<crate::rotation::WallMotion> },
    /// Set a passive scalar's value (or flux) at a boundary (value None: the default).
    #[serde(rename = "boundary.scalar")]
    SetBoundaryScalar {
        region: String,
        name: String,
        scalar: String,
        value: Option<f64>,
        #[serde(default)]
        flux: bool,
    },
    /// How the density varies in the pressure-based solver: constant, Boussinesq, or variable
    /// from temperature and composition at low Mach number (ideal-gas mixture, or a polynomial
    /// of temperature for liquids).
    #[serde(rename = "density.set")]
    SetDensity { physics: String, density: DensityModel },
    /// Give a physics a gas mixture (None: one fluid again; boundary gas conditions go with it).
    #[serde(rename = "species.set")]
    SetSpecies { physics: String, species: Option<Species> },
    /// Add a gas to a physics' mixture, or replace the one of that name; the mixture (in air)
    /// comes with the first.
    #[serde(rename = "species.add")]
    AddSpecies { physics: String, component: Component },
    /// Remove a gas from a physics' mixture, with its boundary conditions and releases.
    #[serde(rename = "species.remove")]
    RemoveSpecies { physics: String, gas: String },
    /// Add a volume that releases a gas, or replace the one of that name.
    #[serde(rename = "release.set")]
    SetRelease { physics: String, release: ReleaseZone },
    #[serde(rename = "release.remove")]
    RemoveRelease { physics: String, name: String },
    /// Set the mass fraction of a gas at a boundary (None: the default).
    #[serde(rename = "boundary.species")]
    SetBoundarySpecies { region: String, name: String, gas: String, mass_fraction: Option<f64> },
    /// Give an inlet a mass flow, kg/s (None: its speed again). The speed follows from the mass
    /// flow and the density of what comes in.
    #[serde(rename = "boundary.mass_flow")]
    SetBoundaryMassFlow { region: String, name: String, mass_flow: Option<f64> },
    /// Set what a pressure outlet does with flow that would come back in: `normal` (let it in)
    /// or `prevent` (close those faces). See [`crate::outlet`].
    #[serde(rename = "boundary.backflow")]
    SetBoundaryBackflow { region: String, name: String, backflow: crate::outlet::Backflow },
    /// Give a pressure outlet a target mass flow, kg/s (None: its pressure alone decides): the
    /// outlet's pressure is adjusted each iteration until the flow through it reaches the target.
    #[serde(rename = "boundary.target_mass_flow")]
    SetBoundaryTargetMassFlow { region: String, name: String, target_mass_flow: Option<f64> },
    /// Give a physics the mixture (drift-flux) model: a dispersed phase of bubbles, sediment,
    /// droplets or dust carried with a slip velocity (None: one fluid again; the boundaries'
    /// dispersed-phase conditions go with it). See [`crate::mixture::Mixture`].
    #[serde(rename = "mixture.set")]
    SetMixture { physics: String, mixture: Option<crate::mixture::Mixture> },
    /// What a boundary does with the dispersed phase: the volume fraction that comes in through
    /// an inlet or back through an outlet, or degassing on a slip wall (None: the default).
    #[serde(rename = "boundary.dispersed")]
    SetBoundaryDispersed { region: String, name: String, dispersed: Option<crate::mixture::DispersedBc> },
    /// Add an injection of the dispersed phase to a physics' mixture (an aerator, a sparger, a
    /// feed: in a zone or through a boundary, at a mass or volume flow), or replace the one of
    /// that name.
    #[serde(rename = "injection.set")]
    SetInjection { physics: String, injection: crate::mixture::Injection },
    #[serde(rename = "injection.remove")]
    RemoveInjection { physics: String, name: String },
    /// Give a physics the Eulerian multiphase (two-fluid) model: a dispersed phase of bubbles,
    /// drops or particles with its own velocity and volume fraction (None: one fluid again; the
    /// boundaries' phase conditions go with it). The interaction models left out are automatic
    /// from what the phases are. See [`crate::eulerian::Eulerian`].
    #[serde(rename = "eulerian.set")]
    SetEulerian { physics: String, eulerian: Option<crate::eulerian::Eulerian> },
    /// Add the dispersed phase of a physics' Eulerian model, or replace the one of that name
    /// (its material, diameter, starting fraction, packing limit).
    #[serde(rename = "eulerian.phase")]
    SetEulerianPhase { physics: String, phase: crate::eulerian::DispersedPhase },
    /// Set the interaction of a dispersed phase with the continuous one: drag law, lift,
    /// virtual mass, turbulent dispersion, wall lubrication, surface tension (models left out:
    /// automatic).
    #[serde(rename = "eulerian.interaction")]
    SetEulerianInteraction { physics: String, phase: String, interaction: crate::eulerian::Interaction },
    /// Bubble or drop sizes that change: a population balance of size classes with break-up and
    /// coalescence on the Eulerian model's dispersed phase (None: one diameter again). See
    /// [`crate::eulerian_pop::PopulationBalance`].
    #[serde(rename = "eulerian.population")]
    SetEulerianPopulation { physics: String, population: Option<crate::eulerian_pop::PopulationBalance> },
    /// Heat between the phases of the Eulerian model (the physics' energy equation gives each
    /// phase a temperature): the Nusselt number model of the interphase heat transfer.
    #[serde(rename = "eulerian.heat")]
    SetEulerianHeat { physics: String, heat: crate::eulerian_pop::HeatTransfer },
    /// Gas that expands: the Eulerian model's dispersed gas as an ideal gas at the local
    /// pressure and temperature, so bubbles grow as they rise.
    #[serde(rename = "eulerian.expansion")]
    SetEulerianExpansion { physics: String, enabled: bool },
    /// What a boundary does with the Eulerian model's phases: each dispersed phase's volume
    /// fraction and velocity coming in through an inlet, or degassing on the liquid's surface
    /// (None: the default for its kind).
    #[serde(rename = "boundary.eulerian")]
    SetBoundaryEulerian { region: String, name: String, eulerian: Option<crate::eulerian::PhaseBc> },
    #[serde(rename = "material.add")]
    AddMaterial { material: Material },
    /// Give a material a non-Newtonian viscosity law, or make it Newtonian again (null):
    /// `non_newtonian` is {"law": "power_law" | "carreau" | "carreau_yasuda" | "cross" |
    /// "herschel_bulkley" | "bingham" | "casson", the law's parameters in SI units, and
    /// optionally min_viscosity and max_viscosity (Pa·s), regularisation (s) and relaxation,
    /// automatic when left out}. A built-in material is copied into the case first, so the case
    /// uses its own copy. The pressure-based finite-volume solver follows the law.
    #[serde(rename = "material.non_newtonian")]
    SetNonNewtonian { material: String, non_newtonian: Option<crate::rheology::NonNewtonian> },
    /// Let a fluid material melt and solidify (enthalpy–porosity), or switch that off (null):
    /// `phase_change` is {"solidus": K, "liquidus": K, "latent_heat": J/kg, and optionally
    /// "mushy_constant" (kg/(m³·s), automatic 1.6e6 after Brent, Voller & Reid 1988),
    /// "solid_density" (kg/m³), "solid_conductivity" (W/(m·K)) and "solid_specific_heat"
    /// (J/(kg·K)), the liquid's when left out}. A pure substance has liquidus = solidus and melts
    /// over 0.01 K above it. A built-in material is copied into the case first. It needs heat
    /// (energy.set) and a transient physics; the finite-volume solver melts and freezes it and
    /// shows the liquid and solid fractions.
    #[serde(rename = "material.phase_change")]
    SetPhaseChange { material: String, phase_change: Option<crate::phase_change::PhaseChange> },
    /// Give a physics' gas mixture mixture-averaged transport (null: each gas's constant
    /// diffusivity and the material's conductivity and specific heat again): `transport` is
    /// {"diffusion": {"model": "mixture_averaged" | "lewis" (lewis) | "schmidt" (schmidt) |
    /// "constant"}, "enthalpy_flux": true} ([`crate::properties::mixture`]).
    #[serde(rename = "species.transport")]
    SetSpeciesTransport { physics: String, transport: Option<crate::properties::MixtureTransport> },
    #[serde(rename = "part.add")]
    AddPart { part: Part },
    /// Assign parts to a region (STAR-CCM+: Assign Parts to Regions): their surfaces leave the
    /// boundaries they are in, in every region (a boundary left with no surface goes), and
    /// become boundaries of `region`: an existing region, or a new one made as region.add makes
    /// it, with the physics of the region the parts were in. `boundaries`: per_surface (the
    /// default) makes one boundary for each surface, named after the part and the surface (a
    /// part with one surface: after the part); one makes one boundary for all of them, named
    /// after the part. A new boundary keeps the conditions of the boundary its surfaces were
    /// in, else it is a no-slip wall.
    #[serde(rename = "parts.assign")]
    AssignParts {
        parts: Vec<String>,
        region: String,
        #[serde(default)]
        boundaries: AssignBoundaries,
    },
    /// Add a region (STAR-CCM+: Regions > New): it uses `physics` (left out: the first region's),
    /// its domain is automatic, and its six sides are one no-slip wall boundary, "Domain sides",
    /// to change or split by surface. Parts go into it with parts.assign. The solvers run the
    /// first region only, so far.
    #[serde(rename = "region.add")]
    AddRegion {
        name: String,
        #[serde(default)]
        physics: Option<String>,
    },
    /// Change a region: its physics, or its domain, the box around the parts: the free length
    /// towards each side (`x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`) in part lengths
    /// (the largest size of the parts' box) or metres (`unit`); `z_min` 0 puts the floor at the
    /// parts' lowest point. `automatic` true lets each solver size the domain for itself.
    #[serde(rename = "region.set")]
    SetRegion { name: String, physics: Option<String>, domain: Option<Domain> },
    /// Open the box around the parts to fluid at rest, for the finite volumes: what case.still_air does to the sides there. Fluid
    /// comes in from rest through the sides and the floor (a total pressure of 0 Pa), and what rises leaves through the top, the
    /// side that gravity points away from, which lets nothing back in. With `from_above` it comes in from rest through the top as
    /// well, for what sinks, such as a gas heavier than the fluid. Symmetry planes and walls that are not slip walls, such as a
    /// ground, stay, and so do the sides in `except` ("domain/z-").
    #[serde(rename = "region.open")]
    OpenRegion {
        region: String,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        except: Vec<String>,
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        from_above: bool,
    },
    /// Change what a sea region's mesh plan is made from; its automatic sizes follow.
    #[serde(rename = "sea.set")]
    SetSea {
        region: String,
        /// Hull length overall, m.
        hull_length: Option<f64>,
        /// Drop height above calm water, m.
        drop_height: Option<f64>,
        /// Waves (true) or calm water (false).
        waves: Option<bool>,
        level: Option<MeshLevel>,
    },
    #[serde(rename = "boundary.add")]
    AddBoundary { region: String, boundary: Boundary },
    /// Split a boundary into one per surface ("Split by surface"), each with the boundary's
    /// settings and named after its surface ("Tunnel sides −Y").
    #[serde(rename = "boundary.split")]
    SplitBoundary { region: String, name: String },
    /// Combine boundaries into the first one named ("Combine"): it takes all their surfaces and
    /// keeps its own settings; the others go.
    #[serde(rename = "boundary.merge")]
    MergeBoundaries { region: String, names: Vec<String> },
    /// Copy one boundary's conditions onto other boundaries of its region ("Copy conditions";
    /// STAR-CCM+: copy and paste of a boundary's conditions, Fluent: Copy... in Boundary
    /// Conditions): its type and values, inlet turbulence, mass flow, heat, radiation, scalars,
    /// gases, wind profile, wave damping, wall roughness and motion, and what it does with
    /// particles go to each boundary in `to`, which keep their names and surfaces (and the
    /// values of their old type, for a change back). One undo step.
    #[serde(rename = "boundary.copy_conditions", alias = "boundary.copy")]
    CopyBoundary { region: String, from: String, to: Vec<String> },
    /// Add a physics zone to a region: a porous medium, a propeller disk, a rotating frame, or
    /// trees and other plants (model {"type": "vegetation", "plant": "tree"}), in a sphere, box
    /// or cylinder. Its `refine` asks the automated mesh for finer cells in its
    /// shape: "auto" (by its model, the default), "off", or {"size": m}.
    #[serde(rename = "zone.add")]
    AddZone { region: String, zone: crate::zones::PhysicsZone },
    /// Replace a region's physics zone (matched by name).
    #[serde(rename = "zone.set")]
    SetZone { region: String, zone: crate::zones::PhysicsZone },
    /// Join two surfaces of a region as a periodic pair ("Periodic interface"): what leaves
    /// through side A comes back through side B. The shift or the angle is found from the mesh
    /// when left out; a translational pair can hold a bulk velocity, a mass flow or a pressure
    /// drop (fully developed flow).
    #[serde(rename = "periodic.add")]
    AddPeriodic { region: String, pair: crate::periodic::PeriodicPair },
    /// Replace a region's periodic pair (matched by name).
    #[serde(rename = "periodic.set")]
    SetPeriodic { region: String, pair: crate::periodic::PeriodicPair },
    /// Join two surfaces of a region whose faces do not match ("Mesh interface",
    /// "Non-conformal interface"): the overlaps of their faces become internal faces.
    #[serde(rename = "interface.add")]
    AddInterface { region: String, interface: crate::periodic::MeshInterface },
    /// Replace a region's mesh interface (matched by name).
    #[serde(rename = "interface.set")]
    SetInterface { region: String, interface: crate::periodic::MeshInterface },
    /// Make a region's mesh interface (matched by `name`) a mixing plane, the steady interface
    /// between a rotating and a stationary blade row that passes the flow averaged around the
    /// circumference in bands ("Mixing plane interface" in STAR-CCM+, "Mixing plane model" in
    /// Fluent); `mixing_plane` null glues it again (faces joined).
    #[serde(rename = "interface.mixing_plane")]
    SetMixingPlane {
        region: String,
        name: String,
        #[serde(default)]
        mixing_plane: Option<crate::mixing::MixingPlane>,
    },
    /// Change what a boundary does or which surfaces it covers.
    #[serde(rename = "boundary.set")]
    SetBoundary {
        region: String,
        name: String,
        kind: Option<BoundaryKind>,
        surfaces: Option<Vec<String>>,
        /// true: add wave damping with automatic length and strength (kept when there is one);
        /// false: remove it.
        #[serde(default)]
        damping: Option<bool>,
    },
    /// Change a boundary's type, keeping its name and surfaces, with values that suit (STAR-CCM+
    /// and Fluent: the boundary's Type): the values it had the last time it was of that type;
    /// else an inlet takes its speed and direction from another inlet of the region, the
    /// physics' initial velocity or the case's speed, in that order, and comes in normal to a
    /// side of the domain it would not come in through. `changes` says where the values came
    /// from. A wind profile goes when it is no longer an inlet. To give a kind with all its
    /// values, use boundary.set.
    #[serde(rename = "boundary.type")]
    SetBoundaryType {
        region: String,
        name: String,
        /// Only this surface of the boundary ("Pipe/Opening 2"), which gets a boundary of its own when the boundary has more:
        /// one outlet of several becomes an inlet and the others stay. The reply's `node` is that boundary.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        surface: Option<String>,
        /// wall, slip_wall, inlet, outlet, symmetry, calm_sea, wave_inlet, free_stream, mass_flow_inlet, volume_flow_inlet, total_pressure_inlet or outflow.
        #[serde(rename = "type")]
        to: BoundaryType,
        /// A wind tunnel's speed (m/s), for an inlet with nothing else to take its speed from;
        /// the command layer fills it in.
        #[serde(skip)]
        case_speed: Option<f64>,
        /// What the boundary brings now, where that is known; the command layer fills it in.
        #[serde(skip)]
        brings: Option<Inflow>,
    },
    #[serde(rename = "body.add")]
    AddBody { body: Body },
    /// Replace a body's settings (matched by name).
    #[serde(rename = "body.set")]
    SetBody { body: Body },
    /// Add a mooring line or spring coupling to a body ("Catenary coupling", "Linear spring
    /// coupling"): `type` catenary (a heavy elastic line hanging to an anchor on the seabed:
    /// `length`, `weight` in water N/m or `diameter` m and `density` kg/m³, `ea` N, optional
    /// `seabed_friction`), spring (`length` = rest length, `stiffness` N/m, `damping` N·s/m,
    /// `tension_only` for a rope) or taut (a straight elastic line: `length`, `ea`, `damping`);
    /// `anchor` in world coordinates, `fairlead` in the body's geometry coordinates, m;
    /// optional `mbl` (minimum breaking load, N).
    #[serde(rename = "body.mooring_add")]
    AddMooring { body: String, line: crate::mooring::MooringLine },
    /// Replace a body's mooring line (matched by name).
    #[serde(rename = "body.mooring_set")]
    SetMooring { body: String, line: crate::mooring::MooringLine },
    /// Remove a mooring line from a body.
    #[serde(rename = "body.mooring_remove")]
    RemoveMooring { body: String, name: String },
    /// Add a clump weight or a buoy (`clump`: `name`, `distance` along the line from the anchor
    /// m, `mass` kg, `volume` m³) to a body's dynamic mooring line.
    #[serde(rename = "body.mooring_clump_add")]
    AddMooringClump { body: String, line: String, clump: crate::mooring::Clump },
    /// Remove a clump weight or buoy from a body's dynamic mooring line.
    #[serde(rename = "body.mooring_clump_remove")]
    RemoveMooringClump { body: String, line: String, name: String },
    /// Make a body's catenary or taut mooring line a dynamic (lumped-mass) line: it keeps its
    /// ends, length, weight and stiffness; `segments` optional (default: from its length).
    #[serde(rename = "body.mooring_make_dynamic")]
    MakeMooringDynamic { body: String, line: String, #[serde(default)] segments: Option<usize> },
    #[serde(rename = "panels.add")]
    AddPanels { panels: Panels },
    #[serde(rename = "frame.add")]
    AddFrame { frame: Frame },
    /// Replace a panel grid or frame (matched by name).
    #[serde(rename = "panels.set")]
    SetPanels { panels: Panels },
    #[serde(rename = "frame.set")]
    SetFrame { frame: Frame },
    /// Couple a structure to the flow (fluid–structure interaction): the wall surfaces it
    /// carries, its structural model (beam, modal, spring-mounted body or an external solver),
    /// the coupling scheme and the mesh morphing.
    #[serde(rename = "fsi.add")]
    AddFsi { fsi: crate::fsi::FsiCoupling },
    /// Replace an FSI coupling's settings (matched by name).
    #[serde(rename = "fsi.set")]
    SetFsi { fsi: crate::fsi::FsiCoupling },
    /// Switch Lagrangian particles on for a physics, with their settings (forces, turbulent
    /// dispersion, coupling), or off (None). Injectors release the particles.
    #[serde(rename = "particles.set")]
    SetParticles { physics: String, particles: Option<crate::particles::ParticleModel> },
    /// Add a particle injector: a point, a cone-shaped spray or a boundary, with the particles'
    /// density, sizes (fixed, uniform or Rosin-Rammler), mass flow and number of parcels.
    #[serde(rename = "injector.add")]
    AddInjector { injector: crate::particles::Injector },
    /// Replace an injector's settings (matched by name).
    #[serde(rename = "injector.set")]
    SetInjector { injector: crate::particles::Injector },
    /// Set what a boundary does with particles: rebound (restitution coefficients), stick or
    /// escape (None: the default for its kind: walls rebound, inlets and outlets let them out).
    #[serde(rename = "boundary.particles")]
    SetBoundaryParticles { region: String, name: String, particles: Option<crate::particles::ParticleBc> },
    /// Give a wall boundary its own erosion settings (no erosion, its own law or wall
    /// material), or None to follow the physics' erosion settings again.
    #[serde(rename = "boundary.erosion")]
    SetBoundaryErosion { region: String, name: String, erosion: Option<crate::erosion::WallErosion> },
    /// Give a wall boundary its own DEM contact material (Young's modulus, Poisson's ratio,
    /// restitution, friction), or None to take the DEM settings' wall material again.
    #[serde(rename = "boundary.dem")]
    SetBoundaryDem { region: String, name: String, material: Option<crate::dem::DemMaterial> },
    /// Give a physics a liquid film on walls ("Fluid Film", "Eulerian Wall Film"): its liquid,
    /// the walls it is solved on, liquid fed in at its edges (None: no film). See
    /// [`crate::film::LiquidFilm`].
    #[serde(rename = "film.set")]
    SetFilm { physics: String, film: Option<crate::film::LiquidFilm> },
    /// Solve the liquid film on a wall ("Liquid film" ticked; `{"initial_thickness": m}`), or
    /// no longer (None). The region's physics gets a water film if it has none yet.
    #[serde(rename = "boundary.film")]
    SetBoundaryFilm { region: String, name: String, film: Option<crate::film::FilmWall> },
    /// Switch the heat exchange of a physics' liquid film with its walls and the gas on (its
    /// liquid's conductivity) or off (None): the film's temperature is then solved. See
    /// [`crate::film_heat::FilmHeat`].
    #[serde(rename = "film.heat")]
    SetFilmHeat { physics: String, heat: Option<crate::film_heat::FilmHeat> },
    /// Let a physics' liquid film evaporate into the gas (and its vapour condense on the film),
    /// `{}` with the automatic humidity, or no longer (None). See
    /// [`crate::film_heat::FilmEvaporation`].
    #[serde(rename = "film.evaporation")]
    SetFilmEvaporation { physics: String, evaporation: Option<crate::film_heat::FilmEvaporation> },
    /// Let a physics' liquid film freeze into ice: `{}` fresh water (aircraft and structure
    /// icing, the Messinger model), `{"salinity": 35}` sea spray; or no longer (None). See
    /// [`crate::film_heat::FilmIcing`].
    #[serde(rename = "film.icing")]
    SetFilmIcing { physics: String, icing: Option<crate::film_heat::FilmIcing> },
    /// Switch far-field noise on, or change its settings: the command changes the settings it
    /// is given and keeps the rest, sources and receivers included (`{}` switches it on with
    /// automatic ones; None switches it off).
    #[serde(rename = "acoustics.set")]
    SetAcoustics { acoustics: Option<crate::acoustics::Acoustics> },
    /// Add or replace a far-field noise source surface: solid walls or a permeable surface
    /// round the sources (source None: remove it). `panel_size` (m) fixes a permeable
    /// surface's panels.
    #[serde(rename = "acoustics.source")]
    SetAcousticSource {
        name: String,
        source: Option<crate::acoustics::SourceShape>,
        #[serde(default)]
        panel_size: Option<f64>,
    },
    /// Add or replace a far-field noise receiver: a point, a line, an arc or a sphere of
    /// microphones (receiver None: remove it).
    #[serde(rename = "acoustics.receiver")]
    SetAcousticReceiver { name: String, receiver: Option<crate::acoustics::ReceiverShape> },
    /// Delete a setup object; boundaries need their `region`.
    #[serde(rename = "setup.delete")]
    Delete { kind: SetupKind, name: String, region: Option<String> },
    /// Add a solid that conducts heat: the inside of a part, or a thin wall on wall surfaces
    /// (conjugate heat transfer). A built-in material brings its properties.
    #[serde(rename = "solid.add")]
    AddSolid { solid: Solid },
    /// Replace a solid with a changed one of the same name.
    #[serde(rename = "solid.set")]
    SetSolid { solid: Solid },
    /// Change a solid's material: a built-in one (aluminium, copper, steel, stainless steel,
    /// concrete, glass, PVC) takes the library's values; `properties` gives your own.
    #[serde(rename = "solid.material")]
    SetSolidMaterial { name: String, material: String, properties: Option<SolidProperties> },
    /// Set (or remove, with None) the heat made inside a solid: W/m³ or a total in W.
    #[serde(rename = "solid.heat_source")]
    SetSolidHeatSource { name: String, heat_source: Option<HeatSource> },
    /// Give surfaces of a solid part a condition of their own (temperature, heat flux,
    /// convection, adiabatic), so they no longer exchange heat with the fluid; None couples
    /// them to the fluid again.
    #[serde(rename = "solid.boundary")]
    SetSolidBoundary { name: String, surfaces: Vec<String>, condition: Option<SolidBc> },
    /// The condition where a solid part touches neither the fluid nor another solid, such as the
    /// underside of what stands on a floor or the outside of a pipe with the fluid inside it
    /// (temperature, heat flux, convection, adiabatic); None: no heat crosses there. For a thin
    /// wall, the condition on its other side.
    #[serde(rename = "solid.outside")]
    SetSolidOutside { name: String, condition: Option<SolidBc> },
    /// How two solids that touch pass heat to each other: `contact` is {"type": "resistance",
    /// "value": m²·K/W}, {"type": "layer", "thickness": m, "conductivity": W/(m·K)} (thermal
    /// paste, glue, a pad, a narrow gap of air), {"type": "insulated"} (no heat crosses) or
    /// {"type": "perfect"} (one piece). Solids that touch pass heat as if they were one piece
    /// until they are given a contact; None takes it away again.
    #[serde(rename = "solid.contact")]
    SetSolidContact { solids: [String; 2], contact: Option<Joint> },
    /// Add a fire to a physics, or replace the one of that name: a heat and smoke source with
    /// its shape (box, cylinder, sphere, or a burner on a wall boundary), heat release rate
    /// (W: constant, t-squared with growth slow/medium/fast/ultra_fast up to a peak, or a table
    /// of [time s, W]), fuel (a preset such as design_fire, upholstered_furniture, wood,
    /// heptane, propane, methane, pmma, polystyrene, or values of your own) and radiative
    /// fraction (0.35 by default). Heat, the ideal-gas density and gravity come with it.
    #[serde(rename = "fire.set")]
    SetFire { physics: String, fire: crate::fire::Fire },
    /// Remove a fire from a physics.
    #[serde(rename = "fire.remove")]
    RemoveFire { physics: String, name: String },
    /// Give a physics' gas mixture reactions of your own, or remove them (None): global
    /// reactions as equations ("CH4 + 2 O2 => CO2 + 2 H2O"; coefficients left out are worked out
    /// from the elements) with Arrhenius rates and orders, the rate model, ignition zones and
    /// temperature limits ([`crate::combustion`]).
    #[serde(rename = "reactions.set")]
    SetReactions { physics: String, reactions: Option<crate::combustion::Reactions> },
    /// Burn a mechanism of the library in a physics (methane_1step, methane_2step,
    /// propane_1step, hydrogen_1step) with rate model finite_rate, eddy_dissipation or
    /// finite_rate_eddy_dissipation (None: automatic). The mixture gets the mechanism's gases;
    /// an air carrier becomes nitrogen with the air's oxygen as a gas of the mixture.
    #[serde(rename = "reactions.preset")]
    PresetReactions { physics: String, mechanism: String, rate: Option<crate::combustion::RateModel> },
    /// Set how fast a physics' reactions go: finite_rate, eddy_dissipation or
    /// finite_rate_eddy_dissipation (None: automatic).
    #[serde(rename = "reactions.rate")]
    SetReactionRate { physics: String, rate: Option<crate::combustion::RateModel> },
    /// Add an ignition zone to a physics' reactions, or replace the one of that name: a box,
    /// ball or cylinder held at a temperature (1800 K by default) for a time (s, transient
    /// runs) or a number of iterations (steady runs), where the gas burns at its finite rate.
    #[serde(rename = "reactions.ignition")]
    SetIgnition { physics: String, ignition: crate::combustion::Ignition },
    /// Remove an ignition zone from a physics' reactions.
    #[serde(rename = "reactions.ignition_remove")]
    RemoveIgnition { physics: String, name: String },
    /// Switch a physics' ventilation and comfort results on (`{}`: age of air and humidity
    /// with the defaults), change them, or switch them off (None): age of air, the gas whose
    /// removal is reported, thermal comfort, the room air's relative humidity, the occupied
    /// zone ([`crate::ventilation`]).
    #[serde(rename = "ventilation.set")]
    SetVentilation { physics: String, ventilation: Option<crate::ventilation::Ventilation> },
    /// Set who the occupants are for thermal comfort (metabolic rate in met, clothing in clo)
    /// and where their mean radiant temperature comes from; None: no comfort results. Switches
    /// the ventilation results on.
    #[serde(rename = "comfort.set")]
    SetComfort { physics: String, comfort: Option<crate::ventilation::Comfort> },
    /// Set the occupied zone that averages and worst values of age and comfort are taken over:
    /// {"type": "whole_region"}, {"type": "room", "height": 1.8, "clearance": 0.5} or
    /// {"type": "box", "min": [..], "max": [..]}. Switches the ventilation results on.
    #[serde(rename = "occupied_zone.set")]
    SetOccupiedZone { physics: String, zone: crate::ventilation::OccupiedZone },
    /// Switch a physics' broadband noise sources on (`{}`: Proudman's acoustic power of the
    /// turbulence and the boundary-layer power of the walls, with the defaults), change them,
    /// or switch them off (None): acoustic power estimates from a steady RANS run, to rank where
    /// the noise comes from ([`crate::broadband`]).
    #[serde(rename = "broadband_noise.set")]
    SetBroadbandNoise { physics: String, broadband_noise: Option<crate::broadband::BroadbandNoise> },
    /// Switch a physics' solar load on (`{}`: the defaults, with the sun over Atlanta at noon
    /// on 21 July: set the place and time), change it, or switch it off (None): the sun's heat
    /// on the walls from the date, clock time and place, or a direction you give, with the
    /// ASHRAE clear sky or the irradiance you give ([`crate::solar`]).
    #[serde(rename = "solar.set")]
    SetSolar { physics: String, solar: Option<crate::solar::SolarLoad> },
    /// Set what a no-slip wall does with the sunshine: its solar absorptivity and, for glazing,
    /// its transmissivity (None: black and opaque).
    #[serde(rename = "boundary.solar")]
    SetBoundarySolar { region: String, name: String, solar: Option<crate::solar::SurfaceSolar> },
}

impl SetupEdit {
    pub fn id(&self) -> &'static str {
        match self {
            SetupEdit::SetPhysics { .. } => "physics.set",
            SetupEdit::SetInitial { .. } => "initial.set",
            SetupEdit::SetRegionInitial { .. } => "region.initial",
            SetupEdit::AddPhysics { .. } => "physics.add",
            SetupEdit::SetWaves { .. } => "waves.set",
            SetupEdit::SetWaveTheory { .. } => "waves.theory",
            SetupEdit::SetEnergy { .. } => "energy.set",
            SetupEdit::SetScaleResolving { .. } => "scale_resolving.set",
            SetupEdit::SetCavitation { .. } => "cavitation.set",
            SetupEdit::SetMultiphase { .. } => "multiphase.set",
            SetupEdit::SetCurvatureCorrection { .. } => "curvature_correction.set",
            SetupEdit::SetSurfaceTension { .. } => "surface_tension.set",
            SetupEdit::SetEvaporation { .. } => "evaporation.set",
            SetupEdit::SetContactAngle { .. } => "boundary.contact_angle",
            SetupEdit::SetWaterLevel { .. } => "boundary.water_level",
            SetupEdit::SetDirectionFrame { .. } => "boundary.direction_frame",
            SetupEdit::SetQcr { .. } => "qcr.set",
            SetupEdit::SetKatoLaunder { .. } => "kato_launder.set",
            SetupEdit::SetFullViscousStress { .. } => "full_viscous_stress.set",
            SetupEdit::SetFreeSurfaceTurbulence { .. } => "free_surface_turbulence.set",
            SetupEdit::AddScalar { .. } => "scalar.add",
            SetupEdit::RemoveScalar { .. } => "scalar.remove",
            SetupEdit::SetBoundaryThermal { .. } => "boundary.thermal",
            SetupEdit::SetBoundaryThinWall { .. } => "boundary.thin_wall",
            SetupEdit::SetRadiation { .. } => "radiation.set",
            SetupEdit::SetBoundaryRadiation { .. } => "boundary.radiation",
            SetupEdit::SetBoundaryScalar { .. } => "boundary.scalar",
            SetupEdit::SetBoundaryWind { .. } => "boundary.wind",
            SetupEdit::SetBoundaryProfile { .. } => "boundary.profile",
            SetupEdit::SetBoundaryTable { .. } => "boundary.table",
            SetupEdit::SetBoundaryFunction { .. } => "boundary.function",
            SetupEdit::SetBoundaryTemperatureProfile { .. } => "boundary.temperature_profile",
            SetupEdit::SetBoundaryTurbulenceProfile { .. } => "boundary.turbulence_profile",
            SetupEdit::SetBoundaryRoughness { .. } => "boundary.roughness",
            SetupEdit::SetBoundaryMotion { .. } => "boundary.motion",
            SetupEdit::SetDensity { .. } => "density.set",
            SetupEdit::SetSpecies { .. } => "species.set",
            SetupEdit::AddSpecies { .. } => "species.add",
            SetupEdit::RemoveSpecies { .. } => "species.remove",
            SetupEdit::SetRelease { .. } => "release.set",
            SetupEdit::RemoveRelease { .. } => "release.remove",
            SetupEdit::SetBoundarySpecies { .. } => "boundary.species",
            SetupEdit::SetBoundaryMassFlow { .. } => "boundary.mass_flow",
            SetupEdit::SetBoundaryBackflow { .. } => "boundary.backflow",
            SetupEdit::SetBoundaryTargetMassFlow { .. } => "boundary.target_mass_flow",
            SetupEdit::SetMixture { .. } => "mixture.set",
            SetupEdit::SetBoundaryDispersed { .. } => "boundary.dispersed",
            SetupEdit::SetInjection { .. } => "injection.set",
            SetupEdit::RemoveInjection { .. } => "injection.remove",
            SetupEdit::SetEulerian { .. } => "eulerian.set",
            SetupEdit::SetEulerianPhase { .. } => "eulerian.phase",
            SetupEdit::SetEulerianInteraction { .. } => "eulerian.interaction",
            SetupEdit::SetEulerianPopulation { .. } => "eulerian.population",
            SetupEdit::SetEulerianHeat { .. } => "eulerian.heat",
            SetupEdit::SetEulerianExpansion { .. } => "eulerian.expansion",
            SetupEdit::SetBoundaryEulerian { .. } => "boundary.eulerian",
            SetupEdit::AddMaterial { .. } => "material.add",
            SetupEdit::SetNonNewtonian { .. } => "material.non_newtonian",
            SetupEdit::SetPhaseChange { .. } => "material.phase_change",
            SetupEdit::SetSpeciesTransport { .. } => "species.transport",
            SetupEdit::AddPart { .. } => "part.add",
            SetupEdit::AssignParts { .. } => "parts.assign",
            SetupEdit::AddRegion { .. } => "region.add",
            SetupEdit::SetRegion { .. } => "region.set",
            SetupEdit::OpenRegion { .. } => "region.open",
            SetupEdit::SetSea { .. } => "sea.set",
            SetupEdit::AddBoundary { .. } => "boundary.add",
            SetupEdit::SplitBoundary { .. } => "boundary.split",
            SetupEdit::MergeBoundaries { .. } => "boundary.merge",
            SetupEdit::CopyBoundary { .. } => "boundary.copy_conditions",
            SetupEdit::AddZone { .. } => "zone.add",
            SetupEdit::SetZone { .. } => "zone.set",
            SetupEdit::AddPeriodic { .. } => "periodic.add",
            SetupEdit::SetPeriodic { .. } => "periodic.set",
            SetupEdit::AddInterface { .. } => "interface.add",
            SetupEdit::SetInterface { .. } => "interface.set",
            SetupEdit::SetMixingPlane { .. } => "interface.mixing_plane",
            SetupEdit::SetBoundary { .. } => "boundary.set",
            SetupEdit::SetBoundaryType { .. } => "boundary.type",
            SetupEdit::AddBody { .. } => "body.add",
            SetupEdit::SetBody { .. } => "body.set",
            SetupEdit::AddMooring { .. } => "body.mooring_add",
            SetupEdit::SetMooring { .. } => "body.mooring_set",
            SetupEdit::RemoveMooring { .. } => "body.mooring_remove",
            SetupEdit::AddMooringClump { .. } => "body.mooring_clump_add",
            SetupEdit::RemoveMooringClump { .. } => "body.mooring_clump_remove",
            SetupEdit::MakeMooringDynamic { .. } => "body.mooring_make_dynamic",
            SetupEdit::AddPanels { .. } => "panels.add",
            SetupEdit::AddFrame { .. } => "frame.add",
            SetupEdit::SetPanels { .. } => "panels.set",
            SetupEdit::SetFrame { .. } => "frame.set",
            SetupEdit::AddFsi { .. } => "fsi.add",
            SetupEdit::SetFsi { .. } => "fsi.set",
            SetupEdit::SetParticles { .. } => "particles.set",
            SetupEdit::AddInjector { .. } => "injector.add",
            SetupEdit::SetInjector { .. } => "injector.set",
            SetupEdit::SetBoundaryParticles { .. } => "boundary.particles",
            SetupEdit::SetBoundaryErosion { .. } => "boundary.erosion",
            SetupEdit::SetBoundaryDem { .. } => "boundary.dem",
            SetupEdit::SetFilm { .. } => "film.set",
            SetupEdit::SetBoundaryFilm { .. } => "boundary.film",
            SetupEdit::SetFilmHeat { .. } => "film.heat",
            SetupEdit::SetFilmEvaporation { .. } => "film.evaporation",
            SetupEdit::SetFilmIcing { .. } => "film.icing",
            SetupEdit::SetAcoustics { .. } => "acoustics.set",
            SetupEdit::SetAcousticSource { .. } => "acoustics.source",
            SetupEdit::SetAcousticReceiver { .. } => "acoustics.receiver",
            SetupEdit::Delete { .. } => "setup.delete",
            SetupEdit::AddSolid { .. } => "solid.add",
            SetupEdit::SetSolid { .. } => "solid.set",
            SetupEdit::SetSolidMaterial { .. } => "solid.material",
            SetupEdit::SetSolidHeatSource { .. } => "solid.heat_source",
            SetupEdit::SetSolidBoundary { .. } => "solid.boundary",
            SetupEdit::SetSolidOutside { .. } => "solid.outside",
            SetupEdit::SetSolidContact { .. } => "solid.contact",
            SetupEdit::SetFire { .. } => "fire.set",
            SetupEdit::RemoveFire { .. } => "fire.remove",
            SetupEdit::SetReactions { .. } => "reactions.set",
            SetupEdit::PresetReactions { .. } => "reactions.preset",
            SetupEdit::SetReactionRate { .. } => "reactions.rate",
            SetupEdit::SetIgnition { .. } => "reactions.ignition",
            SetupEdit::RemoveIgnition { .. } => "reactions.ignition_remove",
            SetupEdit::SetVentilation { .. } => "ventilation.set",
            SetupEdit::SetComfort { .. } => "comfort.set",
            SetupEdit::SetOccupiedZone { .. } => "occupied_zone.set",
            SetupEdit::SetBroadbandNoise { .. } => "broadband_noise.set",
            SetupEdit::SetSolar { .. } => "solar.set",
            SetupEdit::SetBoundarySolar { .. } => "boundary.solar",
        }
    }
}

/// What a setup edit did: the node it touched and what the dependency rules changed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SetupDone {
    pub node: NodePath,
    pub changes: Vec<Change>,
}

/// Whether two gas names mean the same gas (the same name, or the same library gas).
fn library_equal(a: &str, b: &str) -> bool {
    a.trim().eq_ignore_ascii_case(b.trim()) || matches!((crate::species::library_gas(a), crate::species::library_gas(b)), (Some(x), Some(y)) if x.id == y.id)
}

/// A finite number above zero.
fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

fn find<'a, T: Named + Clone>(l: &'a mut ObjectList<T>, name: &str, what: &str) -> Result<&'a mut T, String> {
    let i = l.find(name).ok_or_else(|| format!("no {what} named \"{name}\""))?;
    Ok(l.get_mut(i).unwrap())
}

/// Replace the object named like `new`, marking it changed by the user.
fn replace<T: Named + Provenanced + Clone>(l: &mut ObjectList<T>, mut new: T, folder: &str) -> Result<NodePath, String> {
    let name = new.name().to_string();
    let o = find(l, &name, folder.trim_end_matches('s'))?;
    let mut p = o.provenance().clone();
    p.touch();
    *new.provenance_mut() = p;
    *o = new;
    Ok(NodePath::new(&[folder, &name]))
}

impl Setup {
    pub fn apply(&mut self, e: SetupEdit) -> Result<SetupDone, String> {
        // what the edit itself chose for you, with the reason (a new type's starting values)
        let mut notes: Vec<Change> = vec![];
        let node = match e {
            SetupEdit::SetPhysics { name, time, turbulence, wall_treatment, gravity, gravity_off, phases, initial, equation_of_state, reference_pressure } => {
                let c = find(&mut self.physics, &name, "physics")?;
                let before = c.clone();
                if let Some(v) = time {
                    c.time = v;
                }
                if let Some(v) = turbulence {
                    c.pick_turbulence(v);
                }
                if let Some(v) = wall_treatment {
                    c.wall_treatment = v;
                }
                if let Some(v) = gravity {
                    c.gravity = Some(v);
                }
                if gravity_off {
                    c.gravity = None;
                }
                if let Some(v) = phases {
                    c.phases = v;
                }
                if let Some(v) = initial {
                    if let Initial::Field { velocity } = &v {
                        crate::initial::StartField::new(velocity)?;
                    }
                    c.initial = v;
                }
                if let Some(p) = reference_pressure {
                    if !(p.is_finite() && p > 0.0) {
                        return Err(format!("the reference pressure is an absolute pressure above zero (101325 Pa is the standard atmosphere), not {p}"));
                    }
                    c.reference_pressure.set(p);
                }
                if let Some(v) = equation_of_state {
                    // an ideal gas that brings its own reference pressure sets the physics' one
                    if let EquationOfState::IdealGas { reference_pressure: p, .. } = v {
                        if p != EquationOfState::SEA_LEVEL_PRESSURE && reference_pressure.is_none() && p.is_finite() && p > 0.0 {
                            c.reference_pressure.set(p);
                        }
                    }
                    c.equation_of_state = v;
                }
                c.sync_reference_pressure();
                // setting what it is already (the fluid a tunnel has) changes nothing: the physics stays
                // the template's, and follows the template's later inputs (the speed)
                if *c != before {
                    c.provenance.touch();
                }
                NodePath::new(&["physics", &name])
            }
            SetupEdit::SetInitial { physics, initial, pressure, turbulence, turbulence_from_inlet } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                if let Some(Initial::Field { velocity }) = &initial {
                    crate::initial::StartField::new(velocity)?;
                }
                if let Some(p) = pressure.filter(|p| !p.is_finite()) {
                    return Err(format!("the initial pressure must be a number of Pa, not {p}"));
                }
                if let Some(t) = &turbulence {
                    t.check()?;
                }
                if let Some(v) = initial {
                    c.initial = v;
                }
                if let Some(p) = pressure {
                    c.initial_pressure = p;
                }
                if turbulence_from_inlet {
                    c.initial_turbulence = None;
                } else if turbulence.is_some() {
                    c.initial_turbulence = turbulence;
                }
                c.provenance.touch();
                NodePath::new(&["physics", &physics])
            }
            SetupEdit::SetRegionInitial { region, initial } => {
                if let Some(Initial::Field { velocity }) = &initial {
                    crate::initial::StartField::new(velocity)?;
                }
                let r = find(&mut self.regions, &region, "region")?;
                r.initial = initial;
                r.provenance.touch();
                NodePath::new(&["regions", &region])
            }
            SetupEdit::SetWaves { physics, waves } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                if let Some(w) = &waves {
                    let (h, t) = (w.height(), w.period());
                    if h.is_nan() || h <= 0.0 || t.is_nan() || t <= 0.0 {
                        return Err("the wave height and period must be above zero".into());
                    }
                }
                c.waves = waves.map(|mut w| {
                    w.refresh();
                    w
                });
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "waves"])
            }
            SetupEdit::SetWaveTheory { physics, theory } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                match c.waves.as_mut().map(|w| &mut w.wave) {
                    Some(fluidcraft_waves::WaveSpec::Regular { theory: t, .. }) => *t = theory,
                    Some(_) => return Err("an irregular sea is a sum of linear waves; the theory applies to regular waves".into()),
                    None => return Err(format!("physics \"{physics}\" has no waves")),
                }
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "waves"])
            }
            SetupEdit::AddPhysics { physics } => {
                let i = self.physics.add(physics);
                NodePath::new(&["physics", self.physics.get(i).unwrap().name()])
            }
            SetupEdit::SetEnergy { physics, energy } => {
                if let Some(e) = &energy {
                    if !positive(e.initial_temperature) || e.reference_temperature.is_some_and(|t| !positive(t)) {
                        return Err("temperatures are in kelvin and must be above zero (20 °C is 293.15 K)".into());
                    }
                    if !positive(e.turbulent_prandtl) {
                        return Err("the turbulent Prandtl number must be above zero (0.85 for air and water)".into());
                    }
                    if let Some(p) = e.radiation.as_ref().and_then(|r| r.problem()) {
                        return Err(p);
                    }
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                c.energy = energy;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "energy"])
            }
            SetupEdit::SetScaleResolving { physics, subgrid, constant, des, des_base, statistics, statistics_start, synthetic_inflow } => {
                if constant.is_some_and(|c| !positive(c)) {
                    return Err("the subgrid model constant must be above zero (WALE 0.325, Smagorinsky 0.1 to 0.2)".into());
                }
                if statistics_start.is_some_and(|t| !(t.is_finite() && t >= 0.0)) {
                    return Err("the statistics start time must be zero or more (s)".into());
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                let sr = c.scale_resolving.get_or_insert_with(ScaleResolving::default);
                if let Some(v) = subgrid {
                    sr.subgrid = v;
                }
                if let Some(v) = constant {
                    sr.constant.set(v);
                }
                if let Some(v) = des {
                    sr.des = v;
                }
                if let Some(v) = des_base {
                    sr.des_base = v;
                }
                if let Some(v) = statistics {
                    sr.statistics = v;
                }
                if let Some(v) = statistics_start {
                    sr.statistics_start.set(v);
                }
                if let Some(v) = synthetic_inflow {
                    sr.synthetic_inflow = v;
                }
                sr.refresh();
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "scale_resolving"])
            }
            SetupEdit::SetCavitation { physics, cavitation } => {
                if let Some(p) = cavitation.as_ref().and_then(|c| c.problem()) {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                // off again: the liquid alone, as before cavitation added its vapour
                if cavitation.is_none() && c.cavitation.is_some() {
                    if let Phases::FreeSurface { liquid, gas, .. } = &c.phases {
                        if gas == WATER_VAPOUR {
                            c.phases = Phases::Single { material: liquid.clone() };
                        }
                    }
                }
                c.cavitation = cavitation;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "cavitation"])
            }
            SetupEdit::SetMultiphase { physics, multiphase, liquid, gas } => {
                if let Some(p) = multiphase.as_ref().and_then(|m| m.problem()) {
                    return Err(p);
                }
                for name in liquid.iter().chain(gas.iter()) {
                    if self.material(name).is_none() {
                        return Err(format!("material \"{name}\" is not defined: add it first (material.add)"));
                    }
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                // more fluids go on a free surface: a one-fluid physics gets one (its material
                // under air), and the liquid and gas change if asked
                if multiphase.is_some() || liquid.is_some() || gas.is_some() {
                    let (l, g) = match &c.phases {
                        Phases::FreeSurface { liquid, gas, .. } => (liquid.clone(), gas.clone()),
                        Phases::Single { material } => (material.clone(), crate::multiphase::DEFAULT_GAS.to_string()),
                    };
                    let compressible_gas = matches!(c.phases, Phases::FreeSurface { compressible_gas: true, .. });
                    c.phases = Phases::FreeSurface { liquid: liquid.unwrap_or(l), gas: gas.unwrap_or(g), compressible_gas };
                }
                c.multiphase = multiphase;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "multiphase"])
            }
            SetupEdit::SetCurvatureCorrection { physics, on, scale } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                crate::curvature::set(c, on, scale)?;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "curvature_correction"])
            }
            SetupEdit::SetSurfaceTension { physics, surface_tension } => {
                if let Some(p) = surface_tension.as_ref().and_then(|s| s.problem()) {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                // surface tension acts on a free surface: a one-fluid physics gets one (its
                // material under air)
                if let (Some(_), Phases::Single { material }) = (&surface_tension, &c.phases) {
                    c.phases = Phases::FreeSurface { liquid: material.clone(), gas: crate::multiphase::DEFAULT_GAS.to_string(), compressible_gas: false };
                }
                c.surface_tension = surface_tension;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "surface_tension"])
            }
            SetupEdit::SetEvaporation { physics, evaporation } => {
                if let Some(p) = evaporation.as_ref().and_then(|e| e.problem()) {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                crate::evaporation::set(c, evaporation);
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "evaporation"])
            }
            SetupEdit::SetContactAngle { region, name, angle } => {
                if angle.is_some_and(|a| !(a.is_finite() && (0.0..=180.0).contains(&a))) {
                    return Err("the contact angle is in degrees, from 0 (the liquid spreads over the wall) to 180 (it does not touch it); 90 meets the wall square".into());
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if angle.is_some() && !matches!(b.kind, BoundaryKind::Wall { .. }) {
                    return Err(format!("boundary \"{name}\" is not a wall: only walls take a contact angle"));
                }
                b.contact_angle = angle;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetWaterLevel { region, name, level } => {
                if level.is_some_and(|l| !l.is_finite()) {
                    return Err("the water level is a height in metres, against gravity".into());
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if level.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    return Err(format!("boundary \"{name}\" is not a velocity inlet: only those let water in up to a level (a calm sea has a level of its own)"));
                }
                b.water_level = level;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetDirectionFrame { region, name, frame } => {
                let frame = frame.map(|f| f.trim().to_string()).filter(|f| !f.is_empty() && f != LAB_FRAME);
                if let Some(f) = &frame {
                    if self.frames.find(f).is_none() {
                        return Err(format!("no frame named \"{f}\"; add one under Frames first"));
                    }
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if frame.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    return Err(format!("boundary \"{name}\" is not a velocity inlet: only inlets take a direction in a frame"));
                }
                b.direction_frame = frame;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetQcr { physics, on, variant } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                crate::turbulence_options::set_qcr(c, on, variant);
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "qcr"])
            }
            SetupEdit::SetFreeSurfaceTurbulence { physics, interface_damping, damping_factor } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                crate::free_surface_turbulence::set(c, interface_damping, damping_factor)?;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "free_surface_turbulence"])
            }
            SetupEdit::SetKatoLaunder { physics, on } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                c.kato_launder = on;
                c.provenance.touch();
                NodePath::new(&["physics", &physics])
            }
            SetupEdit::SetFullViscousStress { physics, on } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                c.full_viscous_stress = on;
                c.provenance.touch();
                NodePath::new(&["physics", &physics])
            }
            SetupEdit::AddScalar { physics, scalar } => {
                if scalar.name.trim().is_empty() {
                    return Err("give the scalar a name".into());
                }
                if !(scalar.diffusivity.is_finite() && scalar.diffusivity >= 0.0) || !positive(scalar.turbulent_schmidt) {
                    return Err("the diffusivity must be zero or more and the turbulent Schmidt number above zero".into());
                }
                if scalar.name == "T" || scalar.name.eq_ignore_ascii_case("temperature") {
                    return Err("temperature comes with the energy equation (energy.set), not as a scalar".into());
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                let name = scalar.name.clone();
                match c.scalars.iter_mut().find(|s| s.name == name) {
                    Some(s) => *s = scalar,
                    None => c.scalars.push(scalar),
                }
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "scalars", &name])
            }
            SetupEdit::RemoveScalar { physics, name } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                let n = c.scalars.len();
                c.scalars.retain(|s| s.name != name);
                if c.scalars.len() == n {
                    return Err(format!("physics \"{physics}\" has no scalar \"{name}\""));
                }
                c.provenance.touch();
                for r in self.regions.0.iter_mut().filter(|r| r.physics == physics) {
                    for b in r.boundaries.0.iter_mut() {
                        b.scalars.retain(|s| s.scalar != name);
                        b.drop_lost_functions();
                    }
                }
                NodePath::new(&["physics", &physics])
            }
            SetupEdit::SetBoundaryThermal { region, name, thermal } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                match thermal {
                    Some(ThermalBc::Temperature { value }) if !positive(value) => {
                        return Err("temperatures are in kelvin and must be above zero (20 °C is 293.15 K)".into())
                    }
                    Some(ThermalBc::HeatFlux { value }) if !value.is_finite() => return Err("the heat flux must be a number (W/m²)".into()),
                    Some(ThermalBc::Convection { htc, ambient }) if !positive(htc) || !positive(ambient) => {
                        return Err("convection needs a heat transfer coefficient above zero (W/(m²·K), air at rest 5 to 25) and an ambient temperature in kelvin (20 °C is 293.15 K)".into())
                    }
                    _ => {}
                }
                // a temperature that follows a table stays while the temperature is the one it
                // had; any other heat condition or number is yours and replaces the table
                let kept = matches!((b.thermal, thermal), (Some(ThermalBc::Temperature { value: a }), Some(ThermalBc::Temperature { value: c })) if a == c);
                if !kept {
                    b.tables.temperature = None;
                }
                if !matches!(thermal, Some(ThermalBc::Temperature { .. })) {
                    b.tables.temperature_profile = None;
                }
                // a function of a temperature is none of a heat flux
                let kind = |t: Option<ThermalBc>| t.map(|t| std::mem::discriminant(&t));
                if kind(b.thermal) != kind(thermal) {
                    b.set_function("thermal.value", None);
                }
                b.thermal = thermal;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryThinWall { region, name, thin_wall } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if thin_wall.is_some_and(|t| !t.valid()) {
                    return Err("a thin wall needs a thickness (m) and a conductivity (W/(m·K)) above zero".into());
                }
                b.thin_wall = thin_wall;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetRadiation { physics, radiation } => {
                if let Some(p) = radiation.as_ref().and_then(|r| r.problem()) {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                let e = c.energy.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no heat: switch heat on first (energy.set); radiation is part of it"))?;
                e.radiation = radiation;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "energy"])
            }
            SetupEdit::SetBoundaryRadiation { region, name, radiation } => {
                if let Some(p) = radiation.as_ref().and_then(|r| r.problem()) {
                    return Err(p);
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                b.radiation = radiation.filter(|x| *x != SurfaceRadiation::default());
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryRoughness { region, name, roughness } => {
                if let Some(p) = roughness.as_ref().and_then(|r| r.problem()) {
                    return Err(p);
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if roughness.is_some() && !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
                    return Err(format!("boundary \"{name}\" is not a no-slip wall: roughness belongs on a wall with friction"));
                }
                b.roughness = roughness;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryWind { region, name, wind } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if let Some(p) = wind.as_ref().and_then(|w| w.problem()) {
                    return Err(p);
                }
                if wind.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    return Err(format!("boundary \"{name}\" is not an inlet: a wind profile belongs on the inlet the wind comes in through"));
                }
                if wind.is_some() && b.profile.is_some() {
                    return Err(format!("inlet \"{name}\" takes its velocity from a profile file: remove it (boundary.profile with profile null) before using a wind profile"));
                }
                if wind.is_some() {
                    b.set_function("speed", None);
                }
                b.wind = wind;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryProfile { region, name, profile } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if profile.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    return Err(format!("boundary \"{name}\" is not a velocity inlet: a profile file gives the velocity of an inlet"));
                }
                if let Some(p) = profile.as_ref().filter(|p| p.table.is_some() || p.file.as_os_str().is_empty()).and_then(|p| p.problem()) {
                    return Err(p);
                }
                if profile.is_some() && b.tables.speed.is_some() {
                    return Err(format!("inlet \"{name}\" has its speed following a table in time: remove that first (boundary.table with table null), then its velocity can come from a profile"));
                }
                if profile.is_some() && b.wind.is_some() {
                    return Err(format!("inlet \"{name}\" has an atmospheric wind profile: remove it (boundary.wind with wind null) before using a profile file"));
                }
                if profile.is_some() {
                    b.set_function("speed", None);
                }
                b.profile = profile;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryTable { region, name, quantity, table } => {
                use crate::given::Timed;
                if let Some(p) = table.as_ref().and_then(|t| t.problem()) {
                    return Err(p);
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                match quantity {
                    Timed::Speed => {
                        if table.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                            return Err(format!("boundary \"{name}\" is not a velocity inlet: only an inlet's speed can follow a table"));
                        }
                        if table.is_some() && (b.profile.is_some() || b.wind.is_some()) {
                            return Err(format!("inlet \"{name}\" takes its velocity from a {}: remove it first ({}), then its speed can follow a table", if b.profile.is_some() { "profile" } else { "wind profile" }, if b.profile.is_some() { "boundary.profile with profile null" } else { "boundary.wind with wind null" }));
                        }
                        // the number shows the table's value at time 0 (the steady run's)
                        if let (Some(v), BoundaryKind::Inlet { speed, .. }) = (table.as_ref().and_then(|t| t.at(0.0)), &mut b.kind) {
                            *speed = v;
                        }
                        if table.is_some() {
                            b.set_function("speed", None);
                        }
                        b.tables.speed = table;
                    }
                    Timed::Temperature => {
                        if table.is_some() && !matches!(b.thermal, Some(ThermalBc::Temperature { .. })) {
                            return Err(format!("boundary \"{name}\" has no given temperature: set its heat condition to a temperature (boundary.thermal) first, then the temperature can follow a table"));
                        }
                        if let (Some(v), Some(ThermalBc::Temperature { value })) = (table.as_ref().and_then(|t| t.at(0.0)), &mut b.thermal) {
                            *value = v;
                        }
                        if table.is_some() {
                            b.tables.temperature_profile = None;
                            b.set_function("thermal.value", None);
                        }
                        b.tables.temperature = table;
                    }
                }
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryFunction { region, name, field, expression } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if expression.is_some() && b.takes_function(&field).is_none() {
                    let takes = b.function_fields();
                    let takes = if takes.is_empty() { "none of its numbers does".to_string() } else { format!("it can be {}", takes.join(", ")) };
                    return Err(format!("{field} of boundary \"{name}\" takes no function: {takes}"));
                }
                if expression.as_ref().is_some_and(|e| e.trim().is_empty()) {
                    return Err("write the function, e.g. value * (z / 10 m)^0.16".into());
                }
                if expression.is_none() && b.function_of(&field).is_none() {
                    return Err(format!("{field} of boundary \"{name}\" follows no function"));
                }
                b.set_function(&field, expression.as_deref());
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryTemperatureProfile { region, name, profile } => {
                if let Some(p) = profile.as_ref().and_then(|p| p.table.problem(&[1], "a temperature")) {
                    return Err(p);
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if profile.is_some() && !matches!(b.thermal, Some(ThermalBc::Temperature { .. })) {
                    return Err(format!("boundary \"{name}\" has no given temperature: set its heat condition to a temperature (boundary.thermal) first, then its temperature can come from a table"));
                }
                if profile.is_some() {
                    b.tables.temperature = None;
                    b.set_function("thermal.value", None);
                }
                b.tables.temperature_profile = profile;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryTurbulenceProfile { region, name, profile } => {
                if let Some(p) = profile.as_ref().and_then(|p| p.table.problem(&[1, 2], "turbulence")) {
                    return Err(p);
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if profile.is_some() && !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                    return Err(format!("boundary \"{name}\" is not a velocity inlet: turbulence from a table belongs on an inlet"));
                }
                b.tables.turbulence_profile = profile;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryMotion { region, name, motion } => {
                let r = find(&mut self.regions, &region, "region")?;
                find(&mut r.boundaries, &name, "boundary")?;
                if let Some(p) = motion.as_ref().and_then(|m| crate::rotation::motion_problem(r, &name, m)) {
                    return Err(p);
                }
                let b = find(&mut r.boundaries, &name, "boundary")?;
                b.motion = motion;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryScalar { region, name, scalar, value, flux } => {
                let r = find(&mut self.regions, &region, "region")?;
                let physics = r.physics.clone();
                if !self.physics.by_name(&physics).is_some_and(|c| c.scalars.iter().any(|s| s.name == scalar)) {
                    return Err(format!("physics \"{physics}\" has no scalar \"{scalar}\": add it with scalar.add"));
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                let was = b.scalars.iter().find(|s| s.scalar == scalar).map(|s| s.flux);
                b.scalars.retain(|s| s.scalar != scalar);
                if value.is_none() || was != Some(flux) {
                    // a function of a value is none of a flux
                    b.functions.retain(|f| f.field != crate::function::scalar_field(&scalar));
                }
                if let Some(v) = value {
                    if !v.is_finite() {
                        return Err("the value must be a number".into());
                    }
                    b.scalars.push(ScalarCondition { scalar, value: v, flux });
                }
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetDensity { physics, density } => {
                if let Some(p) = density.problem() {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                if !density.is_constant() && c.free_surface() {
                    return Err("a free surface keeps each fluid's own density: the density model is for one fluid or a gas mixture".into());
                }
                c.density = density;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "density"])
            }
            SetupEdit::SetSpecies { physics, species } => {
                if let Some(p) = species.as_ref().and_then(|s| s.problem()) {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                let off = species.is_none();
                c.species = species;
                c.provenance.touch();
                if off {
                    for r in self.regions.0.iter_mut().filter(|r| r.physics == physics) {
                        for b in r.boundaries.0.iter_mut() {
                            b.species.clear();
                        }
                    }
                }
                NodePath::new(&["physics", &physics, "species"])
            }
            SetupEdit::AddSpecies { physics, component } => {
                if component.gas.trim().is_empty() {
                    return Err("name the gas (CO2, H2, NH3, CH4, …)".into());
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                let mut sp = c.species.clone().unwrap_or_default();
                match sp.components.iter_mut().find(|x| x.is(&component.gas)) {
                    Some(x) => *x = component.clone(),
                    None => sp.components.push(component.clone()),
                }
                if let Some(p) = sp.problem() {
                    return Err(p);
                }
                c.species = Some(sp);
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "species", &component.gas])
            }
            SetupEdit::RemoveSpecies { physics, gas } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                let sp = c.species.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no gas mixture"))?;
                let n = sp.components.len();
                sp.components.retain(|x| !x.is(&gas));
                if sp.components.len() == n {
                    return Err(format!("physics \"{physics}\" has no gas \"{gas}\""));
                }
                sp.releases.retain(|r| !library_equal(&r.gas, &gas));
                c.provenance.touch();
                for r in self.regions.0.iter_mut().filter(|r| r.physics == physics) {
                    for b in r.boundaries.0.iter_mut() {
                        b.species.retain(|s| !library_equal(&s.gas, &gas));
                    }
                }
                NodePath::new(&["physics", &physics, "species"])
            }
            SetupEdit::SetRelease { physics, release } => {
                if release.name.trim().is_empty() {
                    return Err("give the release a name".into());
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                let sp = c.species.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no gas mixture: add the gas first (species.add)"))?;
                let mut next = sp.clone();
                match next.releases.iter_mut().find(|r| r.name == release.name) {
                    Some(r) => *r = release.clone(),
                    None => next.releases.push(release.clone()),
                }
                if let Some(p) = next.problem() {
                    return Err(p);
                }
                *sp = next;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "species", &release.name])
            }
            SetupEdit::RemoveRelease { physics, name } => {
                let c = find(&mut self.physics, &physics, "physics")?;
                let sp = c.species.as_mut().ok_or_else(|| format!("physics \"{physics}\" has no gas mixture"))?;
                let n = sp.releases.len();
                sp.releases.retain(|r| r.name != name);
                if sp.releases.len() == n {
                    return Err(format!("physics \"{physics}\" has no release \"{name}\""));
                }
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "species"])
            }
            SetupEdit::SetBoundarySpecies { region, name, gas, mass_fraction } => {
                let r = find(&mut self.regions, &region, "region")?;
                let physics = r.physics.clone();
                if !self.physics.by_name(&physics).and_then(|c| c.species.as_ref()).is_some_and(|s| s.component(&gas).is_some()) {
                    return Err(format!("physics \"{physics}\" has no gas \"{gas}\": add it with species.add"));
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                b.species.retain(|s| !library_equal(&s.gas, &gas));
                if let Some(y) = mass_fraction {
                    if !(0.0..=1.0).contains(&y) {
                        return Err("the mass fraction must be between 0 and 1".into());
                    }
                    b.species.push(SpeciesCondition { gas, mass_fraction: y });
                }
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryMassFlow { region, name, mass_flow } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if let Some(m) = mass_flow {
                    if !(m.is_finite() && m > 0.0) {
                        return Err("the mass flow must be above zero (kg/s)".into());
                    }
                    if !matches!(b.kind, BoundaryKind::Inlet { .. }) {
                        return Err(format!("boundary \"{name}\" is not an inlet: a mass flow belongs on the inlet the gas comes in through"));
                    }
                }
                b.mass_flow = mass_flow;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryBackflow { region, name, backflow } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if !backflow.is_default() && !matches!(b.kind, BoundaryKind::Outlet { .. }) {
                    return Err(format!("boundary \"{name}\" is not a pressure outlet: backflow is set on the outlet that flow may come back in through"));
                }
                b.backflow = backflow;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryTargetMassFlow { region, name, target_mass_flow } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if let Some(m) = target_mass_flow {
                    if !(m.is_finite() && m > 0.0) {
                        return Err("the target mass flow must be above zero (kg/s)".into());
                    }
                    if !matches!(b.kind, BoundaryKind::Outlet { .. }) {
                        return Err(format!("boundary \"{name}\" is not a pressure outlet: a target mass flow belongs on the outlet whose pressure is adjusted to reach it"));
                    }
                }
                b.target_mass_flow = target_mass_flow;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::AddMaterial { material } => {
                if let Some(p) = material.laws.problem() {
                    return Err(p);
                }
                let i = self.materials.add(material);
                NodePath::new(&["materials", self.materials.get(i).unwrap().name()])
            }
            SetupEdit::SetNonNewtonian { material, non_newtonian } => {
                if let Some(p) = non_newtonian.and_then(|n| n.problem()) {
                    return Err(p);
                }
                // a built-in material is copied into the case under its own name
                let name = match self.materials.find(&material) {
                    Some(_) => material,
                    None => {
                        let built_in = self::material(&material).ok_or_else(|| format!("no material named \"{material}\"; add it with material.add"))?;
                        let name = built_in.name.clone();
                        if self.materials.find(&name).is_none() {
                            self.materials.add(built_in);
                        }
                        name
                    }
                };
                let o = find(&mut self.materials, &name, "material")?;
                o.non_newtonian = non_newtonian;
                o.provenance.touch();
                NodePath::new(&["materials", &name])
            }
            SetupEdit::SetPhaseChange { material, phase_change } => {
                if let Some(p) = phase_change.and_then(|p| p.problem()) {
                    return Err(p);
                }
                // a built-in material is copied into the case under its own name
                let name = match self.materials.find(&material) {
                    Some(_) => material,
                    None => {
                        let built_in = self::material(&material).ok_or_else(|| format!("no material named \"{material}\"; add it with material.add"))?;
                        let name = built_in.name.clone();
                        if self.materials.find(&name).is_none() {
                            self.materials.add(built_in);
                        }
                        name
                    }
                };
                let o = find(&mut self.materials, &name, "material")?;
                o.phase_change = phase_change;
                o.provenance.touch();
                NodePath::new(&["materials", &name])
            }
            SetupEdit::SetSpeciesTransport { physics, transport } => crate::properties::checks::set_transport(self, &physics, transport)?,
            SetupEdit::AddPart { part } => {
                let i = self.parts.add(part);
                NodePath::new(&["geometry", self.parts.get(i).unwrap().name()])
            }
            SetupEdit::AssignParts { parts, region, boundaries } => {
                let region = region.trim().to_string();
                if parts.is_empty() {
                    return Err("name one or more parts to assign".into());
                }
                // each part with its surfaces, as boundaries name them
                let mut of_part: Vec<(String, Vec<String>)> = vec![];
                for p in &parts {
                    let part = self.parts.by_name(p).ok_or_else(|| format!("no part named \"{p}\""))?;
                    if of_part.iter().any(|(n, _)| n == p) {
                        return Err(format!("part \"{p}\" is named twice"));
                    }
                    of_part.push((p.clone(), part.surfaces.iter().map(|x| format!("{p}/{x}")).collect()));
                }
                let all: Vec<String> = of_part.iter().flat_map(|(_, v)| v.iter().cloned()).collect();
                if self.regions.find(&region).is_none() {
                    // a new region takes the physics of the region the parts were in
                    let was = self.regions.iter().find(|r| r.boundaries.iter().any(|b| b.surfaces.iter().any(|x| all.contains(x)))).map(|r| r.physics.clone());
                    let r = self.new_region(&region, was)?;
                    self.regions.add(r);
                }
                // the surfaces leave the boundaries they are in, which remember their conditions
                // for the new ones; a boundary left with no surface goes
                let mut had: Vec<(String, (String, Boundary))> = vec![];
                for r in self.regions.0.iter_mut() {
                    let rn = r.name.clone();
                    for b in r.boundaries.0.iter_mut().filter(|b| b.surfaces.iter().any(|x| all.contains(x))) {
                        let like = b.clone();
                        had.extend(b.surfaces.iter().filter(|x| all.contains(x)).map(|x| (x.clone(), (rn.clone(), like.clone()))));
                        b.surfaces.retain(|x| !all.contains(x));
                        b.provenance.touch();
                    }
                    r.boundaries.0.retain(|b| !(b.surfaces.is_empty() && had.iter().any(|(_, (n, o))| *n == rn && o.name == b.name)));
                }
                let conditions = |x: &str| had.iter().find(|(s, _)| s == x).map(|(_, o)| o);
                let made = |name: String, surfaces: Vec<String>, like: Option<&Boundary>| Boundary {
                    name,
                    surfaces,
                    earlier: vec![],
                    provenance: Provenance::User,
                    ..like.cloned().unwrap_or_else(|| Boundary::default_wall(""))
                };
                let mut new: Vec<Boundary> = vec![];
                match boundaries {
                    AssignBoundaries::PerSurface => {
                        for (p, surfaces) in &of_part {
                            for x in surfaces {
                                let name = if surfaces.len() == 1 { p.clone() } else { format!("{p} {}", surface_label(x)) };
                                new.push(made(name, vec![x.clone()], conditions(x).map(|(_, b)| b)));
                            }
                        }
                    }
                    AssignBoundaries::One => {
                        let name = if of_part.len() == 1 { of_part[0].0.clone() } else { "Part surfaces".to_string() };
                        // the conditions of the one boundary they were all in, else a wall
                        let first = all.first().and_then(|x| conditions(x));
                        let like = first.filter(|(r, b)| all.iter().all(|x| conditions(x).is_some_and(|(r2, b2)| r2 == r && b2.name == b.name)));
                        new.push(made(name, all.clone(), like.map(|(_, b)| b)));
                    }
                }
                let r = find(&mut self.regions, &region, "region")?;
                for b in new {
                    r.boundaries.add(b);
                }
                r.provenance.touch();
                NodePath::new(&["regions", &region])
            }
            SetupEdit::AddRegion { name, physics } => {
                let r = self.new_region(&name, physics)?;
                let i = self.regions.add(r);
                NodePath::new(&["regions", self.regions.get(i).unwrap().name()])
            }
            SetupEdit::SetSea { region, hull_length, drop_height, waves, level } => {
                let r = find(&mut self.regions, &region, "region")?;
                let m = r.sea_mesh.as_mut().ok_or_else(|| format!("region \"{region}\" is not a sea (it has no sea mesh plan)"))?;
                if hull_length.is_some_and(|v| v.is_nan() || v <= 0.0) || drop_height.is_some_and(|v| v.is_nan() || v < 0.0) {
                    return Err("the hull length must be above zero and the drop height zero or more".into());
                }
                m.hull_length = hull_length.unwrap_or(m.hull_length);
                m.drop_height = drop_height.unwrap_or(m.drop_height);
                m.waves = waves.unwrap_or(m.waves);
                m.level = level.unwrap_or(m.level);
                m.refresh();
                r.domain = m.domain();
                r.provenance.touch();
                NodePath::new(&["regions", &region, "sea_mesh"])
            }
            SetupEdit::SetRegion { name, physics, domain } => {
                let r = find(&mut self.regions, &name, "region")?;
                if let Some(v) = physics {
                    r.physics = v;
                }
                if let Some(v) = domain {
                    v.check()?;
                    r.domain = v;
                }
                r.provenance.touch();
                NodePath::new(&["regions", &name])
            }
            SetupEdit::AddBoundary { region, boundary } => {
                let r = find(&mut self.regions, &region, "region")?;
                let i = r.boundaries.add(boundary);
                NodePath::new(&["regions", &region, r.boundaries.get(i).unwrap().name()])
            }
            SetupEdit::OpenRegion { region, except, from_above } => {
                let physics = find(&mut self.regions, &region, "region")?.physics.clone();
                let g = self.physics.by_name(&physics).and_then(|p| p.gravity).unwrap_or(STANDARD_GRAVITY);
                let r = find(&mut self.regions, &region, "region")?;
                notes.extend(r.open(g, &except, from_above)?);
                NodePath::new(&["regions", &region])
            }
            SetupEdit::SplitBoundary { region, name } => {
                let r = find(&mut self.regions, &region, "region")?;
                let i = r.boundaries.find(&name).ok_or_else(|| format!("no boundary named \"{name}\""))?;
                let b = r.boundaries.remove(i).unwrap();
                if b.surfaces.len() < 2 {
                    let n = b.surfaces.len();
                    r.boundaries.0.insert(i, b);
                    return Err(format!("boundary \"{name}\" covers {n} surface{}; only one with two or more can be split", if n == 1 { "" } else { "s" }));
                }
                let mut first = String::new();
                for (k, s) in b.surfaces.iter().enumerate() {
                    let mut c = b.clone();
                    c.name = r.boundaries.unique_name(&format!("{} {}", b.name, surface_label(s)));
                    c.surfaces = vec![s.clone()];
                    // a piece of a template's boundary is changed by you: the template keeps its
                    // hands off it, and still knows where it came from
                    c.provenance.touch();
                    if k == 0 {
                        first = c.name.clone();
                    }
                    r.boundaries.0.insert(i + k, c);
                }
                NodePath::new(&["regions", &region, &first])
            }
            SetupEdit::MergeBoundaries { region, names } => {
                let r = find(&mut self.regions, &region, "region")?;
                if names.len() < 2 {
                    return Err("name two or more boundaries to combine".into());
                }
                let mut at = vec![];
                for n in &names {
                    let i = r.boundaries.find(n).ok_or_else(|| format!("no boundary named \"{n}\""))?;
                    if at.contains(&i) {
                        return Err(format!("boundary \"{n}\" is named twice"));
                    }
                    at.push(i);
                }
                let keep = at[0];
                let mut surfaces = r.boundaries.0[keep].surfaces.clone();
                for &i in &at[1..] {
                    for s in &r.boundaries.0[i].surfaces {
                        if !surfaces.contains(s) {
                            surfaces.push(s.clone());
                        }
                    }
                }
                let b = &mut r.boundaries.0[keep];
                b.surfaces = surfaces;
                b.provenance.touch();
                let kept = b.name.clone();
                let mut gone = at[1..].to_vec();
                gone.sort_unstable_by(|a, b| b.cmp(a));
                for i in gone {
                    r.boundaries.remove(i);
                }
                NodePath::new(&["regions", &region, &kept])
            }
            SetupEdit::CopyBoundary { region, from, to } => {
                let r = find(&mut self.regions, &region, "region")?;
                let src = r.boundaries.by_name(&from).ok_or_else(|| format!("no boundary named \"{from}\""))?.clone();
                if to.is_empty() {
                    return Err("name one or more boundaries to copy the conditions to".into());
                }
                let mut at = vec![];
                for n in &to {
                    if *n == from {
                        return Err(format!("boundary \"{n}\" is the one the conditions come from"));
                    }
                    let i = r.boundaries.find(n).ok_or_else(|| format!("no boundary named \"{n}\""))?;
                    if at.contains(&i) {
                        return Err(format!("boundary \"{n}\" is named twice"));
                    }
                    at.push(i);
                }
                for &i in &at {
                    let b = &mut r.boundaries.0[i];
                    b.set_kind(src.kind.clone());
                    b.damping = src.damping.clone();
                    b.turbulence = src.turbulence.clone();
                    b.thermal = src.thermal;
                    b.scalars = src.scalars.clone();
                    b.wind = src.wind;
                    b.radiation = src.radiation;
                    b.motion = src.motion.clone();
                    b.particles = src.particles;
                    b.species = src.species.clone();
                    b.mass_flow = src.mass_flow;
                    b.roughness = src.roughness;
                    // the mixture model's dispersed phase, and a wall's contact angle with the free surface
                    b.dispersed = src.dispersed;
                    b.contact_angle = src.contact_angle;
                    b.water_level = src.water_level;
                    b.backflow = src.backflow;
                    b.target_mass_flow = src.target_mass_flow;
                    b.direction_frame = src.direction_frame.clone();
                    // the functions its values follow, in place of the ones (and the tables) here
                    b.functions.clear();
                    for f in &src.functions {
                        b.set_function(&f.field, Some(&f.expression));
                    }
                    b.provenance.touch();
                }
                NodePath::new(&["regions", &region, &to[0]])
            }
            SetupEdit::AddZone { region, zone } => {
                if let Some(p) = zone.refine.problem() {
                    return Err(format!("zone \"{}\": {p}", zone.name));
                }
                let r = find(&mut self.regions, &region, "region")?;
                let i = r.zones.add(zone);
                NodePath::new(&["regions", &region, "zones", r.zones.get(i).unwrap().name()])
            }
            SetupEdit::SetZone { region, zone } => {
                if let Some(p) = zone.refine.problem() {
                    return Err(format!("zone \"{}\": {p}", zone.name));
                }
                let r = find(&mut self.regions, &region, "region")?;
                let name = zone.name.clone();
                let z = find(&mut r.zones, &name, "zone")?;
                let mut p = z.provenance.clone();
                p.touch();
                *z = crate::zones::PhysicsZone { provenance: p, ..zone };
                NodePath::new(&["regions", &region, "zones", &name])
            }
            SetupEdit::AddPeriodic { region, pair } => {
                let r = find(&mut self.regions, &region, "region")?;
                let i = r.periodic.add(pair);
                NodePath::new(&["regions", &region, "periodic", r.periodic.get(i).unwrap().name()])
            }
            SetupEdit::SetPeriodic { region, pair } => {
                let r = find(&mut self.regions, &region, "region")?;
                let name = pair.name.clone();
                let o = find(&mut r.periodic, &name, "periodic pair")?;
                let mut p = o.provenance.clone();
                p.touch();
                *o = crate::periodic::PeriodicPair { provenance: p, ..pair };
                NodePath::new(&["regions", &region, "periodic", &name])
            }
            SetupEdit::AddInterface { region, interface } => {
                let r = find(&mut self.regions, &region, "region")?;
                let i = r.interfaces.add(interface);
                NodePath::new(&["regions", &region, "interfaces", r.interfaces.get(i).unwrap().name()])
            }
            SetupEdit::SetInterface { region, interface } => {
                let r = find(&mut self.regions, &region, "region")?;
                let name = interface.name.clone();
                let o = find(&mut r.interfaces, &name, "interface")?;
                let mut p = o.provenance.clone();
                p.touch();
                *o = crate::periodic::MeshInterface { provenance: p, ..interface };
                NodePath::new(&["regions", &region, "interfaces", &name])
            }
            SetupEdit::SetMixingPlane { region, name, mixing_plane } => {
                let r = find(&mut self.regions, &region, "region")?;
                let o = find(&mut r.interfaces, &name, "interface")?;
                o.kind = mixing_plane.map_or(crate::mixing::InterfaceKind::Glued, crate::mixing::InterfaceKind::MixingPlane);
                o.provenance.touch();
                NodePath::new(&["regions", &region, "interfaces", &name])
            }
            SetupEdit::SetBoundary { region, name, kind, surfaces, damping } => {
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if let Some(v) = kind {
                    // the old type's values are kept for a change back; a wind profile, an
                    // inlet's, goes when the boundary is something else
                    b.set_kind(v);
                }
                match damping {
                    Some(true) if b.damping.is_none() => b.damping = Some(Damping::auto()),
                    Some(false) => b.damping = None,
                    _ => {}
                }
                if let Some(v) = surfaces {
                    b.surfaces = v;
                }
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryType { region, name, surface, to, case_speed, brings } => {
                let (kind, note) = self.starting_kind(&region, Some(&name), to, case_speed, brings)?;
                let r = find(&mut self.regions, &region, "region")?;
                let name = match surface {
                    Some(s) => {
                        let (name, left) = r.boundary_of_its_own(&name, &s, to)?;
                        notes.extend(left);
                        name
                    }
                    None => name,
                };
                let b = find(&mut r.boundaries, &name, "boundary")?;
                if b.kind.type_of() != to {
                    b.set_kind(kind);
                    b.provenance.touch();
                    notes.extend(note);
                }
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::AddBody { body } => {
                let i = self.bodies.add(body);
                NodePath::new(&["bodies", self.bodies.get(i).unwrap().name()])
            }
            SetupEdit::SetBody { body } => {
                let name = body.name.clone();
                let b = find(&mut self.bodies, &name, "body")?;
                let mut p = b.provenance.clone();
                p.touch();
                *b = Body { provenance: p, ..body };
                NodePath::new(&["bodies", &name])
            }
            SetupEdit::AddMooring { body, line } => crate::mooring::add(self, &body, line)?,
            SetupEdit::SetMooring { body, line } => crate::mooring::set(self, &body, line)?,
            SetupEdit::RemoveMooring { body, name } => crate::mooring::remove(self, &body, &name)?,
            SetupEdit::AddMooringClump { body, line, clump } => crate::mooring::add_clump(self, &body, &line, clump)?,
            SetupEdit::RemoveMooringClump { body, line, name } => crate::mooring::remove_clump(self, &body, &line, &name)?,
            SetupEdit::MakeMooringDynamic { body, line, segments } => crate::mooring::make_dynamic(self, &body, &line, segments)?,
            SetupEdit::AddPanels { panels } => {
                let i = self.panels.add(panels);
                NodePath::new(&["panels", self.panels.get(i).unwrap().name()])
            }
            SetupEdit::AddFrame { frame } => {
                let i = self.frames.add(frame);
                NodePath::new(&["frames", self.frames.get(i).unwrap().name()])
            }
            SetupEdit::SetPanels { panels } => replace(&mut self.panels, panels, "panels")?,
            SetupEdit::SetFrame { frame } => replace(&mut self.frames, frame, "frames")?,
            SetupEdit::AddFsi { fsi } => {
                let i = self.fsi.add(fsi);
                NodePath::new(&["fsi", self.fsi.get(i).unwrap().name()])
            }
            SetupEdit::SetFsi { fsi } => replace(&mut self.fsi, fsi, "fsi")?,
            SetupEdit::SetParticles { physics, particles } => {
                if let Some(p) = particles.as_ref().and_then(|m| m.problem()) {
                    return Err(p);
                }
                let c = find(&mut self.physics, &physics, "physics")?;
                c.particles = particles;
                c.provenance.touch();
                NodePath::new(&["physics", &physics, "particles"])
            }
            SetupEdit::AddInjector { injector } => {
                let i = self.injectors.add(injector);
                NodePath::new(&["injectors", self.injectors.get(i).unwrap().name()])
            }
            SetupEdit::SetInjector { injector } => replace(&mut self.injectors, injector, "injectors")?,
            SetupEdit::SetBoundaryParticles { region, name, particles } => {
                if let Some(p) = particles.as_ref().and_then(|b| b.problem()) {
                    return Err(p);
                }
                let r = find(&mut self.regions, &region, "region")?;
                let b = find(&mut r.boundaries, &name, "boundary")?;
                b.particles = particles;
                b.provenance.touch();
                NodePath::new(&["regions", &region, &name])
            }
            SetupEdit::SetBoundaryErosion { region, name, erosion } => crate::erosion::set_boundary(self, &region, &name, erosion)?,
            SetupEdit::SetBoundaryDem { region, name, material } => crate::dem::set_boundary(self, &region, &name, material)?,
            SetupEdit::SetFilm { physics, film } => crate::film::set(self, &physics, film)?,
            SetupEdit::SetBoundaryFilm { region, name, film } => crate::film::set_boundary(self, &region, &name, film)?,
            SetupEdit::SetFilmHeat { physics, heat } => crate::film_heat::set_heat(self, &physics, heat)?,
            SetupEdit::SetFilmEvaporation { physics, evaporation } => crate::film_heat::set_evaporation(self, &physics, evaporation)?,
            SetupEdit::SetFilmIcing { physics, icing } => crate::film_heat::set_icing(self, &physics, icing)?,
            SetupEdit::SetAcoustics { acoustics } => crate::acoustics::set(self, acoustics),
            SetupEdit::SetMixture { physics, mixture } => crate::mixture::set(self, &physics, mixture)?,
            SetupEdit::SetBoundaryDispersed { region, name, dispersed } => crate::mixture::set_boundary(self, &region, &name, dispersed)?,
            SetupEdit::SetInjection { physics, injection } => crate::mixture::set_injection(self, &physics, injection)?,
            SetupEdit::RemoveInjection { physics, name } => crate::mixture::remove_injection(self, &physics, &name)?,
            SetupEdit::SetEulerian { physics, eulerian } => crate::eulerian::set(self, &physics, eulerian)?,
            SetupEdit::SetEulerianPhase { physics, phase } => crate::eulerian::set_phase(self, &physics, phase)?,
            SetupEdit::SetEulerianInteraction { physics, phase, interaction } => crate::eulerian::set_interaction(self, &physics, &phase, interaction)?,
            SetupEdit::SetEulerianPopulation { physics, population } => crate::eulerian::set_population(self, &physics, population)?,
            SetupEdit::SetEulerianHeat { physics, heat } => crate::eulerian::set_heat(self, &physics, heat)?,
            SetupEdit::SetEulerianExpansion { physics, enabled } => crate::eulerian::set_expansion(self, &physics, enabled)?,
            SetupEdit::SetBoundaryEulerian { region, name, eulerian } => crate::eulerian::set_boundary(self, &region, &name, eulerian)?,
            SetupEdit::SetAcousticSource { name, source, panel_size } => crate::acoustics::set_source(self, &name, source, panel_size)?,
            SetupEdit::SetAcousticReceiver { name, receiver } => crate::acoustics::set_receiver(self, &name, receiver)?,
            SetupEdit::Delete { kind, name, region } => {
                fn del<T: Named + Clone>(l: &mut ObjectList<T>, name: &str, what: &str) -> Result<(), String> {
                    let i = l.find(name).ok_or_else(|| format!("no {what} named \"{name}\""))?;
                    l.remove(i);
                    Ok(())
                }
                match kind {
                    SetupKind::Material => del(&mut self.materials, &name, "material")?,
                    SetupKind::Part => del(&mut self.parts, &name, "part")?,
                    SetupKind::Physics => del(&mut self.physics, &name, "physics")?,
                    SetupKind::Region => del(&mut self.regions, &name, "region")?,
                    SetupKind::Body => del(&mut self.bodies, &name, "body")?,
                    SetupKind::Panels => del(&mut self.panels, &name, "panels")?,
                    SetupKind::Frame => del(&mut self.frames, &name, "frame")?,
                    SetupKind::Solid => {
                        del(&mut self.solids, &name, "solid")?;
                        crate::solid::contacts_follow(self, &name, None);
                    }
                    SetupKind::Fsi => del(&mut self.fsi, &name, "FSI coupling")?,
                    SetupKind::Injector => del(&mut self.injectors, &name, "injector")?,
                    SetupKind::Boundary => {
                        let rn = region.ok_or("give the boundary's region")?;
                        del(&mut find(&mut self.regions, &rn, "region")?.boundaries, &name, "boundary")?
                    }
                    SetupKind::Zone => {
                        let rn = region.ok_or("give the zone's region")?;
                        del(&mut find(&mut self.regions, &rn, "region")?.zones, &name, "zone")?
                    }
                    SetupKind::Periodic => {
                        let rn = region.ok_or("give the periodic pair's region")?;
                        del(&mut find(&mut self.regions, &rn, "region")?.periodic, &name, "periodic pair")?
                    }
                    SetupKind::Interface => {
                        let rn = region.ok_or("give the interface's region")?;
                        del(&mut find(&mut self.regions, &rn, "region")?.interfaces, &name, "interface")?
                    }
                }
                NodePath::from("setup")
            }
            SetupEdit::AddSolid { solid } => crate::solid::add(self, solid)?,
            SetupEdit::SetSolid { solid } => crate::solid::set(self, solid)?,
            SetupEdit::SetSolidMaterial { name, material, properties } => crate::solid::set_material(self, &name, &material, properties)?,
            SetupEdit::SetSolidHeatSource { name, heat_source } => crate::solid::set_heat_source(self, &name, heat_source)?,
            SetupEdit::SetSolidBoundary { name, surfaces, condition } => crate::solid::set_boundary(self, &name, surfaces, condition)?,
            SetupEdit::SetSolidOutside { name, condition } => crate::solid::set_outside(self, &name, condition)?,
            SetupEdit::SetSolidContact { solids, contact } => crate::solid::set_contact(self, solids, contact)?,
            SetupEdit::SetFire { physics, fire } => crate::fire::set(self, &physics, fire)?,
            SetupEdit::RemoveFire { physics, name } => crate::fire::remove(self, &physics, &name)?,
            SetupEdit::SetReactions { physics, reactions } => crate::combustion::set(self, &physics, reactions)?,
            SetupEdit::PresetReactions { physics, mechanism, rate } => crate::combustion::set_preset(self, &physics, &mechanism, rate)?,
            SetupEdit::SetReactionRate { physics, rate } => crate::combustion::set_rate(self, &physics, rate)?,
            SetupEdit::SetIgnition { physics, ignition } => crate::combustion::set_ignition(self, &physics, ignition)?,
            SetupEdit::RemoveIgnition { physics, name } => crate::combustion::remove_ignition(self, &physics, &name)?,
            SetupEdit::SetVentilation { physics, ventilation } => crate::ventilation::set(self, &physics, ventilation)?,
            SetupEdit::SetComfort { physics, comfort } => crate::ventilation::set_comfort(self, &physics, comfort)?,
            SetupEdit::SetOccupiedZone { physics, zone } => crate::ventilation::set_occupied_zone(self, &physics, zone)?,
            SetupEdit::SetBroadbandNoise { physics, broadband_noise } => crate::broadband::set(self, &physics, broadband_noise)?,
            SetupEdit::SetSolar { physics, solar } => crate::solar::set(self, &physics, solar)?,
            SetupEdit::SetBoundarySolar { region, name, solar } => crate::solar::set_surface(self, &region, &name, solar)?,
        };
        let changes = notes.into_iter().chain(self.resolve().into_iter().map(|(_, c)| c)).collect();
        self.refresh_auto();
        Ok(SetupDone { node, changes })
    }
}

/// STAR-CCM+ and Fluent words for FluidCraft's plain UI words, for tooltips and search.
/// The case check's findings on the radiation of physics `c` (tree node `en`, its energy).
fn radiation_issues(c: &Continuum, rad: &Radiation, en: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    if let Some(p) = rad.problem() {
        v.push(Issue::error(en.clone(), p).rule("radiation.settings"));
    }
    if rad.model == RadiationModel::SurfaceToSurface && rad.extinction() > 0.0 {
        let fix = Radiation { model: RadiationModel::DiscreteOrdinates, ..rad.clone() };
        v.push(
            Issue::warning(en.clone(), "surface-to-surface radiation treats the fluid as transparent: its absorption and scattering coefficients are left out; discrete ordinates take them into account")
                .rule("radiation.s2s_participating")
                .fix("Use discrete ordinates", "radiation.set", json!({"physics": c.name, "radiation": fix})),
        );
    }
    if !c.equation_of_state.is_constant_density() {
        v.push(
            Issue::warning(en.clone(), "the density-based solver does not compute thermal radiation yet: this run leaves it out")
                .rule("radiation.density_based")
                .fix("Switch radiation off", "radiation.set", json!({"physics": c.name, "radiation": null})),
        );
    }
    v
}

/// The case check's findings on what boundary `b` of region `r` does with radiation.
fn boundary_radiation_issues(r: &Region, b: &Boundary, rad: &SurfaceRadiation, phys: Option<&Continuum>, bn: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    if let Some(p) = rad.problem() {
        v.push(Issue::error(bn.clone(), p).rule("boundary.radiation"));
    }
    let on = phys.is_some_and(|c| c.energy.as_ref().is_some_and(|e| e.radiation.is_some()));
    if !on {
        v.push(
            Issue::warning(bn.clone(), format!("boundary \"{}\" has radiation settings, but physics \"{}\" has no radiation; they are ignored", b.name, r.physics))
                .rule("boundary.radiation_unused"),
        );
    }
    let wall = matches!(b.kind, BoundaryKind::Wall { .. });
    let open = matches!(b.kind, BoundaryKind::Inlet { .. } | BoundaryKind::Outlet { .. });
    if rad.emissivity.is_some() && !wall {
        let keep = SurfaceRadiation { emissivity: None, ..*rad };
        v.push(
            Issue::warning(bn.clone(), "an emissivity belongs on a wall: inlets and outlets open onto black surroundings at their radiation temperature, symmetry planes mirror radiation")
                .rule("boundary.radiation_kind")
                .fix("Remove the emissivity", "boundary.radiation", json!({"region": r.name, "name": b.name, "radiation": keep})),
        );
    }
    if rad.temperature.is_some() && !open {
        let keep = SurfaceRadiation { temperature: None, ..*rad };
        v.push(
            Issue::warning(bn.clone(), "a radiation temperature belongs on an inlet or outlet: a wall radiates at its own temperature")
                .rule("boundary.radiation_kind")
                .fix("Remove the radiation temperature", "boundary.radiation", json!({"region": r.name, "name": b.name, "radiation": keep})),
        );
    }
    v
}

pub fn synonyms() -> &'static [(&'static str, &'static str, &'static str)] {
    &[
        ("Part", "Part / Geometry part", "Geometry"),
        ("Physics", "Physics continuum", "Models + Materials"),
        ("Region", "Region", "Cell zone"),
        ("Physics zone", "Region with porous / virtual disk / rotating motion", "Cell zone conditions"),
        ("Porous medium", "Porous region (porous inertial and viscous resistance)", "Porous zone (Darcy-Forchheimer)"),
        ("Net or screen", "Porous baffle / porous region (net)", "Porous jump / porous zone (net)"),
        ("Propeller disk", "Virtual disk", "Fan / actuator disk"),
        ("Blade elements", "Virtual disk: blade element method", "Virtual blade model (VBM)"),
        ("Actuator line", "No built-in model (the actuator line model, ALM, of research codes)", "No built-in model (the actuator line model, ALM, as a user-defined source)"),
        ("Rotating frame", "Moving reference frame (rotation)", "Frame motion (MRF) / frozen rotor"),
        ("Periodic pair", "Periodic interface (translational / rotational)", "Periodic boundary condition / periodic zone pair"),
        ("Flow drive", "Fully developed flow (mass flow or pressure jump)", "Specified mass flow rate or pressure gradient"),
        ("Mesh interface", "Interface (in-place, non-conformal)", "Mesh interface / non-conformal interface"),
        ("Sliding mesh", "Rigid body motion (rotation) with an interface", "Mesh motion (sliding mesh)"),
        ("Sliding interface", "In-place interface between rotating and stationary regions", "Mesh interface between moving and stationary cell zones"),
        ("Mixing plane", "Mixing plane interface", "Mixing plane model (mixing plane pair)"),
        ("Wall motion", "Wall tangential velocity: local rotation rate", "Moving wall, rotational (absolute / relative to adjacent cell zone)"),
        ("Boundary", "Boundary", "Boundary condition / zone"),
        ("Inlet", "Velocity inlet", "Velocity inlet"),
        ("Outlet", "Pressure outlet", "Pressure outlet"),
        ("Wall", "Wall", "Wall"),
        ("Free surface", "Volume of fluid (VOF) multiphase", "VOF multiphase model"),
        ("Body", "DFBI body", "Six DOF rigid body"),
        ("Free to move", "DFBI rotation and translation", "Six DOF solver"),
        ("Mooring line", "DFBI catenary coupling", "Six DOF external force (mooring line)"),
        ("Spring", "DFBI linear spring coupling", "Six DOF spring (external force)"),
        ("Calm water", "VOF waves: flat wave / initial volume fraction", "Open channel initialisation"),
        ("Transient", "Implicit unsteady", "Transient"),
        ("Steady", "Steady", "Steady"),
        ("LES", "Large Eddy Simulation", "Large Eddy Simulation (LES)"),
        ("Subgrid model", "Subgrid scale model", "Subgrid-scale model"),
        ("DES", "Detached Eddy Simulation (DES, DDES, IDDES)", "Detached Eddy Simulation (DES); Delayed DES / Improved DDES"),
        ("Time statistics", "Field mean and field variance monitors", "Data sampling for time statistics"),
        ("Radiation", "Radiation (DOM, P1, Surface-to-Surface)", "Radiation model (DO, P1, S2S)"),
        ("Emissivity", "Surface emissivity", "Internal emissivity"),
        ("Solid", "Solid region with a solid continuum (Solid Energy)", "Solid cell zone"),
        ("Fluid–solid interface", "Contact interface (conjugate heat transfer)", "Coupled two-sided wall"),
        ("Thin wall", "Shell region / baffle", "Shell conduction / wall thickness"),
        ("Heat source", "Energy source", "Energy source term"),
        ("Convection to surroundings", "Convection (ambient temperature, heat transfer coefficient)", "Convection (free stream temperature, heat transfer coefficient)"),
        ("Particles", "Lagrangian multiphase", "Discrete phase model (DPM)"),
        ("Injector", "Injector", "Injection"),
        ("Parcel", "Parcel", "Particle stream"),
        ("Rebound", "Rebound", "Reflect"),
        ("Stick", "Stick", "Trap"),
        ("Random walk", "Turbulent dispersion", "Discrete random walk (stochastic tracking)"),
        ("Cavitation", "Cavitation (multiphase interaction, VOF)", "Cavitation model (mass transfer, mixture/VOF)"),
        ("Vapour pressure", "Saturation pressure", "Vaporization pressure"),
        ("Reference pressure", "Reference pressure", "Operating pressure"),
        ("Cavitation number", "Cavitation number", "Cavitation number"),
        ("More fluids", "VOF multiphase with three or more phases", "VOF model, number of Eulerian phases"),
        ("Volume fraction", "Volume fraction", "Volume fraction"),
        ("Start layer", "Initial volume fraction (field function)", "Patch (region adaption)"),
        ("Gases", "Multi-component gas, non-reacting species", "Species transport"),
        ("Carrier gas", "Background species (the one solved from ΣY = 1)", "Last species in the mixture"),
        ("Density model", "Equation of state: constant density, Boussinesq, ideal gas (segregated)", "Density: boussinesq, incompressible-ideal-gas"),
        ("Mass flow", "Mass flow inlet", "Mass-flow inlet"),
        ("Release zone", "Mass source in a volume", "Mass source (cell zone)"),
        ("Phase change", "Melting-Solidification (enthalpy-porosity)", "Solidification & Melting"),
        ("Mushy-zone constant", "Melting-Solidification: Mushy zone permeability / Carman-Kozeny", "Mushy Zone Constant"),
        ("Wall roughness", "Wall Surface Specification: Rough (Roughness Height, E', B')", "Wall roughness (Roughness Height, Roughness Constant)"),
        ("Roughness length", "Atmospheric boundary layer roughness length", "Aerodynamic roughness length z0 (ABL)"),
        ("Curvature correction", "Curvature Correction (SST K-Omega, Spalart-Allmaras)", "Curvature Correction (Viscous Model)"),
        ("Standard k-ε (two-layer)", "Standard K-Epsilon Two-Layer", "standard k-epsilon (enhanced wall treatment)"),
        ("RNG k-ε (two-layer)", "no RNG model (the nearest is Realizable K-Epsilon Two-Layer)", "RNG k-epsilon (enhanced wall treatment)"),
        ("SST-SAS (scale-adaptive)", "no SAS model (the nearest is SST K-Omega Detached Eddy, DDES)", "Scale-Adaptive Simulation (SAS)"),
        ("Quadratic constitutive relation (QCR)", "Constitutive Relation: Quadratic", "Corner Flow Correction"),
        ("Kato–Launder production", "", "Production Kato-Launder"),
        ("EARSM k-ω (anisotropic)", "no EARSM (the nearest is SST K-Omega with Constitutive Relation: Quadratic)", "k-omega EARSM (Explicit Algebraic Reynolds Stress Model; CFX: BSL EARSM)"),
        ("Reynolds stress (SSG/LRR-ω)", "Reynolds Stress Turbulence (Linear / Quadratic Pressure Strain, SSG)", "Reynolds Stress, Stress-BSL (Stress-omega near walls)"),
        ("k-ω SST + γ-Reθ transition", "Gamma ReTheta Transition (with SST K-Omega)", "Transition SST (4 equations, γ-Reθ)"),
        ("Elliptic-blending k-ε", "Elliptic Blending K-Epsilon (Low y+ Wall Treatment)", "no elliptic-blending model (the nearest is the v2-f model, an add-on)"),
        ("Fire", "Fire as a volumetric energy and species mass source (no reaction model)", "Fire as energy and species source terms in a cell zone (no reaction model)"),
        ("Reactions", "Reacting species transport (reacting multi-component gas)", "Species transport with volumetric reactions"),
        ("Property law", "Material property method (Polynomial in T, Sutherland's Law, Power Law, Table(T), Kinetic Theory)", "Material property as a function of temperature (polynomial, piecewise-linear, sutherland, power-law, kinetic-theory)"),
        ("Reference correlation", "Material database property (IAPWS-IF97 water, real-gas air)", "Property from the materials database (NIST real gas, IAPWS)"),
        ("Mixture-averaged transport", "Mixture-averaged diffusion with kinetic-theory properties (Multi-Component Gas)", "Mixing law viscosity, kinetic-theory mass diffusivity (Species Transport)"),
        ("Constant Lewis number", "Unity Lewis number / Lewis number diffusivity", "Unity Lewis number (mass-diffusivity: unity-lewis-number)"),
        ("Finite rate", "Laminar flame (finite-rate chemistry)", "Laminar finite-rate"),
        ("Eddy dissipation", "Eddy break-up (Eddy Dissipation)", "Eddy-dissipation"),
        ("Ignition zone", "Ignitor / initial temperature patch", "Patch (temperature) / spark ignition"),
        ("Heat release rate", "Heat release rate (HRR) of the energy source", "Heat release rate (HRR) / energy source term"),
        ("t-squared fire", "t-squared growth of the heat release rate (table or field function)", "t-squared fire growth (transient profile)"),
        ("Radiative fraction", "Radiant fraction of the heat release (source in the radiation model)", "Radiative fraction of the heat release (DO / P1 source)"),
        ("Burner", "Fire source on a boundary (flame volume above it)", "Fire source above a wall zone"),
        ("Visibility", "Visibility from soot (field function, V = C/K)", "Visibility (custom field function from soot, V = C/K)"),
        ("Erosion", "Erosion (Lagrangian wall interaction)", "Erosion/Accretion (DPM)"),
        ("Wall material", "Wall material (erosion constants)", "Erosion model constants (DNV, Oka, Finnie)"),
        ("Droplet breakup", "Droplet breakup (TAB, KH-RT)", "Breakup (TAB, KHRT wave model)"),
        ("Evaporation", "Evaporation (droplet heat and mass transfer)", "Vaporization law (droplet particles)"),
        ("Discrete element method (DEM)", "Discrete Element Model (DEM) of a Lagrangian phase", "DEM collisions of the discrete phase model"),
        ("DEM material", "Particle and wall material of the Hertz-Mindlin contact model", "DEM collision properties (Hertzian spring-dashpot, friction)"),
        ("Fill a box (packed bed)", "Random injector filling a part", "Volume injection"),
        ("Age of air", "Passive scalar with a unit source (mean age of air)", "User-defined scalar with a unit source (mean age of air)"),
        ("Thermal comfort", "PMV and PPD field functions", "PMV and PPD custom field functions"),
        ("Occupied zone", "Occupied zone (volume of interest for comfort reports)", "Occupied zone (cell register for comfort reports)"),
        ("Mixture (dispersed phase)", "Multiphase mixture (MMP) with algebraic slip", "Mixture model with slip velocities (algebraic slip)"),
        ("Dispersed phase", "Dispersed phase of the multiphase mixture", "Secondary phase"),
        ("Slip velocity", "Algebraic slip velocity (drift velocity)", "Slip velocity / drift velocity"),
        ("Hindered settling", "Hindered settling (Richardson–Zaki)", "Hindered settling (Richardson–Zaki exponent)"),
        ("Degassing", "Degassing boundary", "Degassing boundary condition"),
        ("Gas injection", "Phase mass source (aerator, sparger)", "Mass source of the secondary phase"),
        ("Eulerian multiphase", "Eulerian Multiphase (EMP)", "Eulerian model (multiphase)"),
        ("Continuous phase", "Continuous phase (phase interaction topology)", "Primary phase"),
        ("Phase interaction", "Phase Interaction (continuous-dispersed topology)", "Phase Interaction"),
        ("Interphase drag", "Drag Force (Schiller-Naumann, Tomiyama, Gidaspow drag coefficients)", "Drag (schiller-naumann, tomiyama, ishii-zuber, wen-yu, gidaspow)"),
        ("Tomiyama lift", "Lift Force (Tomiyama lift coefficient)", "Lift (tomiyama)"),
        ("Virtual mass coefficient", "Virtual Mass Force (virtual mass coefficient)", "Virtual Mass (virtual mass coefficient)"),
        ("Turbulent dispersion force", "Turbulent Dispersion Force", "Turbulent Dispersion (burns, lopez-de-bertodano)"),
        ("Wall lubrication", "Wall Lubrication Force (Antal)", "Wall Lubrication (antal)"),
        ("Bubble-induced turbulence", "Bubble-induced turbulence (Sato eddy viscosity)", "Turbulence Interaction (sato)"),
        ("Liquid film", "Fluid Film (shell region on the wall boundaries)", "Eulerian Wall Film (EWF)"),
        ("Film thickness", "Fluid film thickness", "Film height"),
        ("Film fed at an edge", "Fluid film inflow at an edge", "Wall film inflow"),
        ("Film (particle wall condition)", "Impingement into the fluid film", "wall-film (DPM boundary condition)"),
        ("Impingement regimes (Bai-Gosman)", "Bai-Gosman wall impingement", "Stanton-Rutland / O'Rourke-Amsden wall film interaction"),
        ("Film heat", "Fluid film energy (film temperature, heat transfer to the wall and the gas)", "Eulerian wall film energy equation"),
        ("Film evaporation", "Fluid film evaporation/condensation", "Wall film vaporization-condensation"),
        ("Film icing", "Fluid film freezing (icing: solidification of the film)", "Wall film solidification (FENSAP-ICE / LEWICE: Messinger icing model)"),
        ("Sea spray icing", "Fluid film freezing with saline water (brine)", "Wall film solidification of sea water (spray icing)"),
        ("Surface tension", "Surface Tension Force (VOF phase interaction)", "Surface tension coefficient (phase interaction, continuum surface force)"),
        ("Contact angle", "Contact Angle (wall, VOF)", "Wall adhesion (contact angle)"),
        ("Heat with a free surface", "Segregated fluid temperature with the VOF multiphase model", "Energy equation with the VOF model"),
        ("Evaporation and condensation", "Evaporation and condensation between VOF phases (Lee-type rate)", "Evaporation-Condensation mass transfer, Lee model (evaporation and condensation frequency)"),
        ("Saturation temperature", "Saturation temperature (phase interaction)", "Saturation temperature (evaporation-condensation)"),
        ("Wall boiling", "not modelled (VOF boiling at walls, Rohsenow)", "not modelled (RPI wall boiling, Eulerian multiphase)"),
        ("Broadband noise sources", "Broadband Noise Sources (Proudman, Curle)", "Broadband noise sources (acoustics model)"),
        ("Acoustic power level", "Proudman acoustic power (dB)", "Acoustic Power Level (dB)"),
        ("Surface acoustic power level", "Curle surface acoustic power (dB)", "Surface Acoustic Power Level (dB)"),
        ("Solar load", "Solar Loads (solar calculator)", "Solar Load Model (solar ray tracing, solar calculator)"),
        ("Sunshine factor", "Sunshine Factor", "Sunshine Factor"),
        ("Solar absorptivity", "Solar Absorptivity", "Direct and diffuse absorptivity (visible and IR)"),
        ("Solar transmissivity", "Solar Transmissivity", "Direct and diffuse transmissivity (semi-transparent wall)"),
        ("Solar heat flux", "Solar heat flux (absorbed)", "Absorbed solar flux"),
    ]
}

/// Templates: whole setups from a few physical inputs. Every object they make is marked as made
/// by the template, so changing the inputs later rebuilds only what the user has not touched.
pub mod templates {
    use super::*;

    pub const WIND_TUNNEL: &str = "Wind tunnel";
    pub const FREE_FALL_LIFEBOAT: &str = "Free-fall lifeboat";

    /// A part in a tunnel with an inlet at −x, an outlet at +x and slip side walls.
    pub fn wind_tunnel(file: PathBuf, scale: f64, speed: f64, fluid: Material) -> Setup {
        let p = Provenance::template(WIND_TUNNEL);
        let bnd = |name: &str, surfaces: &[&str], kind: BoundaryKind| Boundary {
            group: None,
            name: name.into(),
            surfaces: surfaces.iter().map(|s| s.to_string()).collect(),
            kind,
            damping: None,
            turbulence: None,
            thermal: None,
            scalars: vec![],
            wind: None,
            profile: None,
            tables: Default::default(),
            functions: vec![],
            radiation: None,
            solar: None,
            motion: None,
            particles: None,
            species: vec![],
            mass_flow: None,
            roughness: None,
            earlier: vec![],
            dispersed: None,
            contact_angle: None,
            water_level: None,
            eulerian: None,
            backflow: crate::outlet::Backflow::Normal,
            target_mass_flow: None,
            thin_wall: None,
            direction_frame: None,
            provenance: p.clone(),
        };
        Setup {
            materials: [Material { provenance: p.clone(), ..fluid.clone() }].into_iter().collect(),
            parts: [Part { name: "Part".into(), file, scale, surfaces: vec!["surface".into()], provenance: p.clone() }].into_iter().collect(),
            physics: [Continuum {
                name: "Fluid".into(),
                phases: Phases::Single { material: fluid.name.clone() },
                time: Time::Transient,
                turbulence: Turbulence::Les,
                turbulence_choice: None,
                wall_treatment: WallTreatment::AllYPlus,
                gravity: None,
                initial: Initial::Uniform { velocity: [speed, 0.0, 0.0] },
                initial_pressure: 0.0,
                initial_turbulence: None,
                start: Continuum::uniform_start(),
                time_step: Continuum::auto_time_step(),
                time_stepping: Continuum::fixed_time_stepping(),
                waves: None,
                energy: None,
                scalars: vec![],
                equation_of_state: EquationOfState::ConstantDensity,
                reference_pressure: Continuum::auto_reference_pressure(),
                scale_resolving: None,
                particles: None,
                cavitation: None,
                multiphase: None,
                density: DensityModel::Constant,
                species: None,
                curvature_correction: None,
                qcr: None,
                kato_launder: false,
                fires: vec![],
                ventilation: None,
                broadband_noise: None,
                solar: None,
                mixture: None,
                surface_tension: None,
                evaporation: None,
                film: None,
                eulerian: None,
                free_surface_turbulence: None,
                full_viscous_stress: false,
                provenance: p.clone(),
            }]
            .into_iter()
            .collect(),
            regions: [Region {
                name: "Tunnel".into(),
                physics: "Fluid".into(),
                domain: Domain::automatic(),
                sea_mesh: None,
                zones: ObjectList::default(),
                periodic: ObjectList::default(),
                interfaces: ObjectList::default(),
                initial: None,
                boundaries: [
                    Boundary { turbulence: Some(InletTurbulence::auto(speed, fluid.nu())), ..bnd("Inlet", &["domain/x-"], BoundaryKind::inlet(speed, [1.0, 0.0, 0.0])) },
                    bnd("Outlet", &["domain/x+"], BoundaryKind::Outlet { pressure: 0.0 }),
                    bnd("Tunnel sides", &["domain/y-", "domain/y+", "domain/z-", "domain/z+"], BoundaryKind::Wall { slip: true }),
                    bnd("Part surface", &["Part/surface"], BoundaryKind::Wall { slip: false }),
                ]
                .into_iter()
                .collect(),
                provenance: p.clone(),
            }]
            .into_iter()
            .collect(),
            bodies: ObjectList::default(),
            panels: ObjectList::default(),
            frames: ObjectList::default(),
            solids: ObjectList::default(),
            solid_contacts: vec![],
            fsi: ObjectList::default(),
            injectors: ObjectList::default(),
            acoustics: None,
            mesh_surfaces: vec![],
            file_mesh: false,
            other_inlets: vec![],
        }
    }

    /// The physical inputs of a free-fall lifeboat drop. Everything numeric is chosen from these.
    #[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
    #[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
    pub struct Lifeboat {
        /// Hull geometry file.
        pub hull: PathBuf,
        pub scale: f64,
        /// Loaded mass, kg.
        pub mass: f64,
        /// CG in the hull file's frame, m.
        pub cg: [f64; 3],
        /// Moments of inertia about the CG (roll, pitch, yaw), kg·m².
        pub inertia: [f64; 3],
        /// Height of the ramp end above calm water, m.
        pub drop_height: f64,
        /// Ramp angle below horizontal, rad.
        pub ramp_angle: f64,
        /// How far the boat slides before its CG is over the ramp end, m.
        pub slide_length: f64,
        #[serde(default = "sea")]
        pub water: String,
        /// Hull length overall, m; read from the hull when not given.
        #[serde(default)]
        pub hull_length: Option<f64>,
    }

    impl Lifeboat {
        /// Hull length assumed when the hull cannot be read (a common free-fall lifeboat).
        pub const TYPICAL_LENGTH: f64 = 8.0;
    }

    fn sea() -> String {
        "Sea water".into()
    }

    /// A lifeboat dropped into calm water: free surface, gravity, transient, a free body.
    pub fn free_fall_lifeboat(l: &Lifeboat) -> Setup {
        let p = Provenance::template(FREE_FALL_LIFEBOAT);
        let sea = SeaMesh::new(l.hull_length.unwrap_or(Lifeboat::TYPICAL_LENGTH), l.drop_height, false, MeshLevel::Standard);
        let bnd = |name: &str, surfaces: &[&str], kind: BoundaryKind| Boundary {
            group: None,
            name: name.into(),
            surfaces: surfaces.iter().map(|s| s.to_string()).collect(),
            kind,
            damping: None,
            turbulence: None,
            thermal: None,
            scalars: vec![],
            wind: None,
            profile: None,
            tables: Default::default(),
            functions: vec![],
            radiation: None,
            solar: None,
            motion: None,
            particles: None,
            species: vec![],
            mass_flow: None,
            roughness: None,
            earlier: vec![],
            dispersed: None,
            contact_angle: None,
            water_level: None,
            eulerian: None,
            backflow: crate::outlet::Backflow::Normal,
            target_mass_flow: None,
            thin_wall: None,
            direction_frame: None,
            provenance: p.clone(),
        };
        Setup {
            materials: ObjectList::default(),
            parts: [Part { name: "Hull".into(), file: l.hull.clone(), scale: l.scale, surfaces: vec!["surface".into()], provenance: p.clone() }].into_iter().collect(),
            physics: [Continuum {
                name: "Water and air".into(),
                phases: Phases::FreeSurface { liquid: l.water.clone(), gas: "Air".into(), compressible_gas: false },
                time: Time::Transient,
                turbulence: Turbulence::KOmegaSst,
                turbulence_choice: None,
                wall_treatment: WallTreatment::AllYPlus,
                gravity: Some(STANDARD_GRAVITY),
                initial: Initial::CalmWater { level: 0.0 },
                initial_pressure: 0.0,
                initial_turbulence: None,
                start: Continuum::uniform_start(),
                time_step: Continuum::auto_time_step(),
                time_stepping: Continuum::free_surface_time_stepping(),
                waves: None,
                energy: None,
                scalars: vec![],
                equation_of_state: EquationOfState::ConstantDensity,
                reference_pressure: Continuum::auto_reference_pressure(),
                scale_resolving: None,
                particles: None,
                cavitation: None,
                multiphase: None,
                density: DensityModel::Constant,
                species: None,
                curvature_correction: None,
                qcr: None,
                kato_launder: false,
                fires: vec![],
                ventilation: None,
                broadband_noise: None,
                solar: None,
                mixture: None,
                surface_tension: None,
                evaporation: None,
                film: None,
                eulerian: None,
                free_surface_turbulence: None,
                full_viscous_stress: false,
                provenance: p.clone(),
            }]
            .into_iter()
            .collect(),
            regions: [Region {
                name: "Sea".into(),
                physics: "Water and air".into(),
                domain: sea.domain(),
                sea_mesh: Some(sea),
                zones: ObjectList::default(),
                periodic: ObjectList::default(),
                interfaces: ObjectList::default(),
                initial: None,
                boundaries: [
                    bnd("Hull", &["Hull/surface"], BoundaryKind::Wall { slip: false }),
                    bnd("Top", &["domain/z+"], BoundaryKind::Outlet { pressure: 0.0 }),
                    bnd("Sea floor", &["domain/z-"], BoundaryKind::Wall { slip: true }),
                    // waves from the drop leave through the sides instead of reflecting
                    Boundary {
                        damping: Some(Damping::auto()),
                        ..bnd("Open sea", &["domain/x-", "domain/x+", "domain/y-", "domain/y+"], BoundaryKind::CalmSea { level: 0.0, pressure: 0.0 })
                    },
                ]
                .into_iter()
                .collect(),
                provenance: p.clone(),
            }]
            .into_iter()
            .collect(),
            bodies: [Body {
                name: "Lifeboat".into(),
                surfaces: vec!["Hull/surface".into()],
                mass: l.mass,
                cg: l.cg,
                inertia: l.inertia,
                motion: BodyMotion::Free { dofs: [true; 6] },
                initial_velocity: [0.0; 3],
                launch: Some(Launch::new(l.ramp_angle, l.drop_height, l.slide_length)),
                mooring: ObjectList::default(),
                provenance: p.clone(),
            }]
            .into_iter()
            .collect(),
            panels: [Panels { name: "Hull panels".into(), body: "Lifeboat".into(), surfaces: vec!["Hull/surface".into()], size: Panels::auto_size(), provenance: p.clone() }]
                .into_iter()
                .collect(),
            frames: [
                Frame { name: "Earth".into(), kind: FrameKind::Cartesian, body: None, origin: [0.0; 3], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0], provenance: p.clone() },
                Frame { name: "Lifeboat".into(), kind: FrameKind::Cartesian, body: Some("Lifeboat".into()), origin: l.cg, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0], provenance: p },
            ]
            .into_iter()
            .collect(),
            solids: ObjectList::default(),
            solid_contacts: vec![],
            fsi: ObjectList::default(),
            injectors: ObjectList::default(),
            acoustics: None,
            mesh_surfaces: vec![],
            file_mesh: false,
            other_inlets: vec![],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::templates::*;
    use super::*;

    /// A blunt part gets more room before it, to its sides and over it than a long one. Its ground
    /// stays where it is, and so do the outlet and every length you set.
    #[test]
    fn an_automatic_domain_has_room_for_a_blunt_part() {
        // a car, a cube, a disc across the flow, a wall, a wing, a tower: before them, beside them
        let on_ground = [
            ([4.0, 1.8, 1.4], 2.9, 2.0),
            ([1.0, 1.0, 1.0], 8.0, 4.3),
            ([0.05, 1.0, 1.0], 8.5, 4.3),
            ([0.2, 10.0, 3.0], 4.7, 2.4),
            ([1.0, 6.0, 0.15], 2.0, 2.0),
            ([20.0, 20.0, 100.0], 3.7, 2.0),
        ];
        for (size, before, beside) in on_ground {
            assert_eq!(Domain::automatic_on_ground().around(size).sides(), [before, 6.0, beside, beside, 0.0, beside], "{size:?}");
        }
        for (size, before, beside) in [([4.0, 1.8, 1.4], 2.0, 2.0), ([1.0, 1.0, 1.0], 5.5, 3.1), ([0.05, 1.0, 1.0], 6.0, 3.1)] {
            let d = Domain::automatic().around(size);
            assert_eq!((d.sides(), d.automatic), ([before, 6.0, beside, beside, beside, beside], true), "{size:?}");
            // worked out once, it stays; and in metres it is the same box
            assert_eq!(d.around(size), d);
            assert_eq!(Domain::automatic().metres(size), d.metres(size));
            let (l, metres) = (part_length(size), Domain::automatic().in_unit(DomainUnit::Metres, size));
            assert!(metres.sides().iter().zip(d.sides()).all(|(m, v)| (m - v * l).abs() < 1e-9 * l), "{metres:?}");
        }
        let mine = Domain::part_lengths([1.0, 2.0, 0.5, 0.5, 0.0, 0.5]);
        assert_eq!(mine.around([1.0; 3]), mine);
        assert_eq!(Domain::inside().around([1.0; 3]), Domain::inside());
        assert_eq!(Domain::automatic().around([0.0; 3]), Domain::automatic());
    }

    /// What comes in is as warm as its inlet says: by its heat condition, or by the temperature given with a total pressure.
    /// Where the inlet says nothing it is as warm as the start, and a wall lets nothing in.
    #[test]
    fn what_comes_in_is_as_warm_as_its_inlet_says() {
        let edit = |s: &mut Setup, v: serde_json::Value| s.apply(serde_json::from_value(v).unwrap());
        let mut s = templates::wind_tunnel("p.stl".into(), 1.0, 200.0, material("Air").unwrap());
        let inlet = |s: &Setup| s.regions.0[0].boundaries.by_name("Inlet").unwrap().clone();
        let mach = |s: &Setup| s.free_stream(s.regions.get(0).unwrap()).map(|f| (f.temperature, f.mach));
        edit(&mut s, json!({"command": "physics.set", "name": "Fluid", "equation_of_state": {"type": "ideal_gas"}})).unwrap();
        edit(&mut s, json!({"command": "energy.set", "physics": "Fluid", "energy": {"initial_temperature": 300.0}})).unwrap();
        assert_eq!((inlet(&s).heat_condition(), inlet(&s).inflow_temperature()), (None, None));
        let (t, cold) = mach(&s).unwrap();
        assert_eq!(t, 300.0);
        // sound goes faster in warmer air, by the square root of the temperature
        edit(&mut s, json!({"command": "boundary.thermal", "region": "Tunnel", "name": "Inlet", "thermal": {"type": "temperature", "value": 1200.0}})).unwrap();
        assert_eq!(inlet(&s).inflow_temperature(), Some(1200.0));
        let (t, warm) = mach(&s).unwrap();
        assert!(t == 1200.0 && (warm / cold - 0.5).abs() < 1e-12, "Mach {warm} at {t} K, {cold} at 300 K");
        // the temperature given with a total pressure comes before a heat condition left from another type
        edit(
            &mut s,
            json!({"command": "boundary.set", "region": "Tunnel", "name": "Inlet", "kind": {"type": "total_pressure_inlet", "total_pressure": 500.0, "temperature": 350.0}}),
        )
        .unwrap();
        assert_eq!(inlet(&s).inflow_temperature(), Some(350.0));
        // one that no heat carries on is said, whichever way it was given
        edit(&mut s, json!({"command": "boundary.thermal", "region": "Tunnel", "name": "Inlet", "thermal": null})).unwrap();
        edit(&mut s, json!({"command": "physics.set", "name": "Fluid", "equation_of_state": {"type": "constant_density"}})).unwrap();
        s.physics.get_mut(0).unwrap().energy = None;
        assert!(s.issues().iter().any(|i| i.rule == "boundary.thermal_unused" && i.node.0.ends_with("/Inlet")), "{:?}", s.issues());
        let mut wall = inlet(&s);
        wall.set_kind(BoundaryKind::Wall { slip: false });
        wall.thermal = Some(ThermalBc::HeatFlux { value: 100.0 });
        assert_eq!((wall.heat_condition(), wall.inflow_temperature()), (Some(ThermalBc::HeatFlux { value: 100.0 }), None));
    }

    /// An automatic domain keeps nothing of its lengths but its floor: at the parts' lowest point
    /// or not, in a case file and through the other solver.
    #[test]
    fn an_automatic_domain_keeps_only_its_floor() {
        let on = Domain::automatic_on_ground();
        assert_eq!((on.automatic, on.sides()), (true, [2.0, 6.0, 2.0, 2.0, 0.0, 2.0]));
        assert_eq!(Domain::automatic().automatic_like(), Domain::automatic());
        assert_eq!(on.automatic_like(), on);
        // written and read again, the floor stays; any other length of an automatic domain is forgotten
        let back: Domain = serde_json::from_value(serde_json::to_value(&on).unwrap()).unwrap();
        assert_eq!(back, on);
        let back: Domain = serde_json::from_value(serde_json::to_value(Domain::automatic()).unwrap()).unwrap();
        assert_eq!(back, Domain::automatic());
        let odd: Domain = serde_json::from_value(serde_json::json!({"x_min": 9.0, "x_max": 9.0, "y_min": 9.0, "y_max": 9.0, "z_min": 4.0, "z_max": 9.0, "automatic": true})).unwrap();
        assert_eq!(odd, Domain::automatic());
        // a domain you set has its floor where you set it, automatic or not
        let set: Domain = serde_json::from_value(serde_json::json!({"x_min": 1.0, "x_max": 2.0, "y_min": 3.0, "y_max": 3.0, "z_min": 0.0, "z_max": 3.0})).unwrap();
        assert_eq!((set.automatic, set.sides()), (false, [1.0, 2.0, 3.0, 3.0, 0.0, 3.0]));
    }

    /// A fluid inside the parts has no lengths: a file says only where it is, and a domain around
    /// the parts is written as before there was a choice.
    #[test]
    fn a_domain_inside_the_parts_has_no_lengths() {
        let on = Domain::inside();
        assert_eq!(serde_json::to_value(&on).unwrap(), serde_json::json!({"fluid": "inside"}));
        assert!(on.check().is_ok() && on.automatic_like() == on);
        for given in [serde_json::json!({"fluid": "inside"}), serde_json::json!({"fluid": "inside", "automatic": false, "x_min": 3.0})] {
            assert_eq!(serde_json::from_value::<Domain>(given).unwrap(), on);
        }
        let around = serde_json::to_value(Domain::automatic()).unwrap();
        assert!(around.get("fluid").is_none() && around.as_object().unwrap().len() == 8);
        for given in [serde_json::json!({"fluid": "around", "automatic": true}), serde_json::json!({"fluid": "around"})] {
            assert_eq!(serde_json::from_value::<Domain>(given).unwrap(), Domain::automatic());
        }
        // lengths of your own are given together, and an empty domain says nothing
        for given in [serde_json::json!({"fluid": "around", "x_min": 3.0}), serde_json::json!({"fluid": "around", "automatic": false}), serde_json::json!({})] {
            assert!(serde_json::from_value::<Domain>(given).unwrap_err().to_string().contains("missing field"));
        }
    }

    /// Its region has no sides, and says when nothing lets the fluid through.
    #[test]
    fn a_region_inside_the_parts_needs_a_way_in_and_out() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 12.0, material("Air").unwrap());
        s.regions.0[0].domain = Domain::inside();
        assert_eq!(s.surfaces(), ["Part/surface"]);
        let rules = |s: &Setup| s.issues().into_iter().map(|i| i.rule).collect::<Vec<_>>();
        assert!(rules(&s).contains(&"boundary.surface_missing".to_string()), "the sides are gone");
        s.regions.0[0].boundaries.0.retain(|b| b.name == "Part surface");
        s.physics.0[0].initial = Initial::Uniform { velocity: [0.0; 3] };
        assert!(rules(&s).contains(&"region.no_openings".to_string()) && !rules(&s).contains(&"boundary.side_open".to_string()));
        s.parts.0[0].surfaces.extend(["in".into(), "out".into()]);
        let mut add = |name: &str, kind: BoundaryKind| {
            s.regions.0[0].boundaries.add(Boundary { name: name.into(), surfaces: vec![format!("Part/{name}")], kind, ..Boundary::default_wall(name) });
            rules(&s)
        };
        let r = add("in", BoundaryKind::Inlet { speed: 1.0, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal });
        assert!(r.contains(&"region.no_outlet".to_string()) && !r.contains(&"region.no_openings".to_string()), "{r:?}");
        let r = add("out", BoundaryKind::Outlet { pressure: 0.0 });
        assert!(!r.iter().any(|r| r.starts_with("region.") || r.starts_with("boundary.")), "{r:?}");
    }

    #[test]
    fn adaptive_quality_is_opt_in_and_only_available_for_trimmed_cells() {
        let old: AutoMeshControls = serde_json::from_str("{}").unwrap();
        assert!(!old.adaptive_quality);
        assert!(serde_json::to_value(&old).unwrap().get("adaptive_quality").is_none());
        let on = AutoMeshControls { adaptive_quality: true, ..old };
        assert!(!on.is_auto() && on.problem().is_none());
        assert_eq!(serde_json::from_str::<AutoMeshControls>(&serde_json::to_string(&on).unwrap()).unwrap(), on);
        for mesher in [Mesher::Tet, Mesher::Polyhedral, Mesher::AdvancingLayers] {
            assert!(AutoMeshControls { mesher, ..on.clone() }.problem().unwrap().contains("trimmed"));
        }
    }

    #[test]
    fn a_mesh_is_standard_until_its_fidelity_is_set() {
        let old: AutoMeshControls = serde_json::from_str("{}").unwrap();
        assert_eq!(old.level, MeshLevel::Standard);
        assert!(old.is_auto() && serde_json::to_value(&old).unwrap().get("level").is_none(), "a case that never set it keeps its file as it was");
        let draft = AutoMeshControls { level: MeshLevel::Draft, ..old };
        assert_eq!(serde_json::to_value(&draft).unwrap()["level"], "draft");
        assert_eq!(serde_json::from_str::<AutoMeshControls>(&serde_json::to_string(&draft).unwrap()).unwrap(), draft);
    }

    #[test]
    fn a_wake_refinement_is_written_only_when_set_and_reads_its_direction_as_people_write_it() {
        for (text, d) in [("+x", AxisDirection::PlusX), ("X", AxisDirection::PlusX), ("-y", AxisDirection::MinusY), ("\u{2212}Z", AxisDirection::MinusZ), ("minus x", AxisDirection::MinusX), ("+ z", AxisDirection::PlusZ)] {
            assert_eq!(AxisDirection::parse(text), Some(d), "{text}");
        }
        for text in ["", "w", "+-x", "xy", "up"] {
            assert_eq!(AxisDirection::parse(text), None, "{text}");
        }
        assert_eq!(AxisDirection::nearest([0.2, -0.1, -0.9]), Some(AxisDirection::MinusZ));
        assert_eq!(AxisDirection::nearest([30.0, 0.0, 5.0]), Some(AxisDirection::PlusX));
        assert_eq!(AxisDirection::nearest([0.0; 3]), None);
        assert_eq!(AxisDirection::MinusY.vector(), [0.0, -1.0, 0.0]);
        assert_eq!(AxisDirection::MinusY.to_string(), "\u{2212}Y");
        // automatic: nothing in the file, and a file without it reads as automatic
        let auto = AutoMeshControls::default();
        assert!(!serde_json::to_string(&auto).unwrap().contains("wake\""));
        assert_eq!(serde_json::from_str::<AutoMeshControls>("{}").unwrap(), auto);
        let set = AutoMeshControls { wake: WakeRefinement { direction: Some(AxisDirection::MinusZ), spread_angle: Some(10.0), ..Default::default() }, ..Default::default() };
        let j = serde_json::to_string(&set).unwrap();
        assert!(j.contains(r#""wake":{"direction":"-z","spread_angle":10.0}"#), "{j}");
        assert_eq!(serde_json::from_str::<AutoMeshControls>(&j).unwrap(), set);
        // what it cannot be
        assert!(AutoMeshControls { wake: WakeRefinement { length: Some(0.0), ..Default::default() }, ..Default::default() }.problem().unwrap().contains("wake length"));
        assert!(AutoMeshControls { wake: WakeRefinement { spread_angle: Some(75.0), ..Default::default() }, ..Default::default() }.problem().unwrap().contains("spread angle"));
        assert!(set.problem().is_none());
    }

    #[test]
    fn a_physics_zone_refines_the_mesh_by_its_model_until_you_say_otherwise() {
        use crate::zones::{ActuatorDisk, PhysicsZone, ZoneModel};
        let disk = ZoneModel::ActuatorDisk(ActuatorDisk { thrust: 10.0, torque: 1.0, hub_radius: 0.05, ..Default::default() });
        let porous: ZoneModel = serde_json::from_value(serde_json::json!({"type": "porous", "viscous": [1e6, 1e6, 1e6], "inertial": [10.0, 10.0, 10.0]})).unwrap();
        // automatic: an eighth of the base size in a disk, none in a porous medium
        assert_eq!(ZoneRefine::auto_rule(&disk).0, Some(0.125));
        assert_eq!(ZoneRefine::auto_rule(&porous).0, None);
        assert!(ZoneRefine::Auto.refines(&disk) && !ZoneRefine::Auto.refines(&porous));
        assert!(!ZoneRefine::Off.refines(&disk) && ZoneRefine::Size(0.01).refines(&porous));
        assert!(!ZoneRefine::Size(0.0).refines(&disk) && ZoneRefine::Size(-1.0).problem().is_some());
        assert_eq!((ZoneRefine::Auto.size(&disk, 0.4), ZoneRefine::Auto.size(&disk, 0.0), ZoneRefine::Auto.size(&porous, 0.4)), (Some(0.05), None, None));
        assert_eq!((ZoneRefine::Size(0.01).size(&porous, 0.0), ZoneRefine::Off.size(&disk, 0.4)), (Some(0.01), None));
        // a zone written before it existed reads as automatic, and automatic is left out
        let j = serde_json::json!({"name": "Prop", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.5, "length": 0.05}, "model": {"type": "actuator_disk", "thrust": 10.0, "torque": 1.0}});
        let mut z: PhysicsZone = serde_json::from_value(j).unwrap();
        assert_eq!(z.refine, ZoneRefine::Auto);
        assert!(serde_json::to_value(&z).unwrap().get("refine").is_none());
        for (r, text) in [(ZoneRefine::Off, r#""refine":"off""#), (ZoneRefine::Size(0.02), r#""refine":{"size":0.02}"#)] {
            z.refine = r;
            let j = serde_json::to_string(&z).unwrap();
            assert!(j.contains(text), "{j}");
            assert_eq!(serde_json::from_str::<PhysicsZone>(&j).unwrap(), z);
        }
        // zone.add and zone.set take no size that is no size
        let mut s = wind_tunnel("p.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let r = s.regions.0[0].name.clone();
        z.refine = ZoneRefine::Size(0.0);
        let e = s.apply(SetupEdit::AddZone { region: r.clone(), zone: z.clone() }).unwrap_err();
        assert!(e.contains("above 0 m"), "{e}");
        z.refine = ZoneRefine::Off;
        s.apply(SetupEdit::AddZone { region: r.clone(), zone: z.clone() }).unwrap();
        z.refine = ZoneRefine::Size(f64::NAN);
        assert!(s.apply(SetupEdit::SetZone { region: r.clone(), zone: z.clone() }).is_err());
        assert_eq!(s.regions.0[0].zones.by_name("Prop").unwrap().refine, ZoneRefine::Off);
    }

    #[test]
    fn a_turned_box_is_the_box_on_a_turntable() {
        let plain = ZoneShape::Box { min: [1.0, -2.0, 0.0], max: [4.0, -1.5, 3.0] };
        let points: Vec<[f64; 3]> = (0..2000).map(|i| [17.0, 11.0, 7.0].map(|m| (i as f64 * 0.618 * m).fract())).map(|r| [6.0 * r[0] - 1.0, 5.0 * r[1] - 4.0, 5.0 * r[2] - 1.0]).collect();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-12;
        for degrees in [30.0, 90.0, -75.0, 200.0, 360.0] {
            let by = sin_cos(degrees);
            let shape = plain.turned(degrees);
            assert_eq!(matches!(shape, ZoneShape::Box { .. }), degrees % 90.0 == 0.0, "{shape:?}");
            assert_eq!(shape.problem(), None);
            assert!(near(shape.volume(), plain.volume()));
            for p in &points {
                let q = turned(*p, by);
                assert!(near(shape.distance(q), plain.distance(*p)), "{degrees}: {p:?}");
                assert!(shape.contains(q) == plain.contains(*p) || plain.distance(*p).abs() < 1e-12, "{degrees}: {p:?}");
            }
            for dir in [[0.6, 0.8, 0.0], [0.0, 0.0, 1.0], [0.48, -0.6, 0.64]] {
                let to = turned(dir, by);
                assert!(near(shape.shadow(to), plain.shadow(dir)));
                let ((a, b), (c, d)) = (shape.extent(to), plain.extent(dir));
                assert!(near(a, c) && near(b, d), "{degrees} along {dir:?}: {a} to {b}, not {c} to {d}");
            }
            // its corners are inside its bounds, and one touches each side of them
            let (lo, hi) = shape.bounds();
            let corners: Vec<[f64; 3]> = (0..8).map(|i| turned([if i & 1 == 0 { 1.0 } else { 4.0 }, if i & 2 == 0 { -2.0 } else { -1.5 }, if i & 4 == 0 { 0.0 } else { 3.0 }], by)).collect();
            let its_own = shape.corners();
            assert!(its_own.len() == 8 && corners.iter().all(|c| its_own.iter().any(|d| (0..3).all(|a| near(c[a], d[a])))), "{degrees}: {its_own:?}");
            for a in 0..3 {
                let of = |f: fn(f64, f64) -> f64, from: f64| corners.iter().map(|c| c[a]).fold(from, f);
                assert!(near(of(f64::min, f64::INFINITY), lo[a]) && near(of(f64::max, f64::NEG_INFINITY), hi[a]));
            }
            // and back again
            let back = shape.turned(-degrees).bounds();
            assert!((0..3).all(|a| near(back.0[a], [1.0, -2.0, 0.0][a]) || !matches!(shape, ZoneShape::Box { .. })));
        }
        // the other shapes turn too
        let disk = ZoneShape::Cylinder { centre: [2.0, 0.0, 1.0], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 0.1 };
        assert_eq!(disk.turned(90.0), ZoneShape::Cylinder { centre: [0.0, 2.0, 1.0], axis: [0.0, 1.0, 0.0], radius: 0.5, length: 0.1 });
        assert_eq!(ZoneShape::Sphere { centre: [2.0, 0.0, 1.0], radius: 0.5 }.turned(180.0), ZoneShape::Sphere { centre: [-2.0, 0.0, 1.0], radius: 0.5 });
        assert!(disk.corners().is_empty());
        let hedge = |size: [f64; 3], turn: f64| ZoneShape::TurnedBox { centre: [0.0; 3], size, turn };
        assert_eq!(hedge([3.0, 1.0, 2.0], 350.0).turned(20.0), hedge([3.0, 1.0, 2.0], 10.0));
        assert!(hedge([3.0, 0.0, 2.0], 0.0).problem().unwrap().contains("wider"));
        assert!(hedge([3.0, 1.0, 2.0], f64::NAN).problem().is_some());
        let j = serde_json::json!({"type": "turned_box", "centre": [0.0, 0.0, 0.0], "size": [3.0, 1.0, 2.0], "turn": 10.0});
        assert_eq!(serde_json::from_value::<ZoneShape>(j).unwrap(), hedge([3.0, 1.0, 2.0], 10.0));
    }

    #[test]
    fn a_mesh_surface_gets_a_boundary_of_the_type_its_name_says() {
        let kind = |name: &str, file: &str| Boundary::for_mesh_surface(name, file, 12.0).kind;
        let normal = BoundaryKind::Inlet { speed: 12.0, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal };
        for name in ["inlet", "Air_Inlet", "velocity-inlet-1", "INFLOW", "in"] {
            assert_eq!(kind(name, "patch"), normal, "{name}");
        }
        for name in ["outlet", "pressure-outlet", "Outflow", "exit", "out", "farfield", "Far_Field", "freestream"] {
            assert_eq!(kind(name, "patch"), BoundaryKind::Outlet { pressure: 0.0 }, "{name}");
        }
        for (name, file) in [("symmetry", "patch"), ("sym", "patch"), ("midplane", "symmetryPlane"), ("symmetry_wall", "wall")] {
            assert_eq!(kind(name, file), BoundaryKind::Symmetry, "{name}");
        }
        // a wall in the file is a wall, also with an inlet's name; anything else is a no-slip wall
        assert_eq!(kind("inlet_wall", "wall"), BoundaryKind::Wall { slip: false });
        assert_eq!(kind("slip", "patch"), BoundaryKind::Wall { slip: true });
        for name in ["cylinder", "pin", "defaultFaces", "hull"] {
            assert_eq!(kind(name, "patch"), BoundaryKind::Wall { slip: false }, "{name}");
        }
        // named after the surface and taking it, so it keeps it when renamed; no speed: 1 m/s
        let b = Boundary::for_mesh_surface("inlet", "patch", 0.0);
        assert_eq!((b.name.as_str(), b.surfaces.as_slice(), &b.provenance), ("inlet", ["inlet".to_string()].as_slice(), &Provenance::User));
        assert!(matches!(b.kind, BoundaryKind::Inlet { speed: 1.0, .. }));
        assert_eq!(b.kind.type_of(), BoundaryType::Inlet);
    }

    #[test]
    fn a_boundary_may_list_an_imported_mesh_surface() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let mut b = Boundary::for_mesh_surface("outlet", "patch", 10.0);
        b.name = "Far outlet".into();
        s.apply(SetupEdit::AddBoundary { region: "Tunnel".into(), boundary: b }).unwrap();
        let missing = |s: &Setup| s.issues().iter().any(|i| i.rule == "boundary.surface_missing");
        assert!(missing(&s), "no part has it, and no mesh");
        // the fix deletes a boundary with no surface left, and takes the name off another
        let mend = |s: &Setup| {
            let f = s.issues().into_iter().find(|i| i.rule == "boundary.surface_missing").and_then(|i| i.fix).unwrap();
            let mut p = f.params;
            p["command"] = json!(f.command);
            let mut s = s.clone();
            s.apply(serde_json::from_value(p).unwrap()).unwrap();
            assert!(!missing(&s), "{}", f.label);
            (f.label, s.regions.0[0].boundaries.by_name("Far outlet").map(|b| b.surfaces.clone()))
        };
        assert_eq!(mend(&s), ("Delete the boundary".into(), None));
        let mut both = s.clone();
        let sides = both.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Outlet").unwrap();
        sides.surfaces.clear();
        let far = both.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Far outlet").unwrap();
        far.surfaces.push("domain/x+".into());
        assert_eq!(mend(&both), ("Take \"outlet\" off it".into(), Some(vec!["domain/x+".into()])));
        s.mesh_surfaces = vec!["outlet".into()];
        assert!(!missing(&s), "an imported mesh has it");
        let r = s.regions.get(0).unwrap();
        assert_eq!(r.boundary_for("outlet").map(|b| b.name.as_str()), Some("Far outlet"));
        assert!(r.boundary_for("nope").is_none() && !r.joins("outlet"));
    }

    #[test]
    fn a_region_opens_to_fluid_at_rest() {
        let open_but = |s: &mut Setup, except: &[&str], from_above: bool| {
            let except = except.iter().map(|d| format!("domain/{d}")).collect();
            s.apply(SetupEdit::OpenRegion { region: "Tunnel".into(), except, from_above })
        };
        let open = |s: &mut Setup| open_but(s, &[], false);
        let told = |s: &Setup| s.regions.get(0).unwrap().boundaries.iter().map(|b| (b.name.clone(), b.kind.clone(), b.surfaces.clone())).collect::<Vec<_>>();
        let sides = |which: &[&str]| which.iter().map(|d| format!("domain/{d}")).collect::<Vec<_>>();
        let rest = BoundaryKind::TotalPressureInlet { total_pressure: 0.0, direction: None, temperature: None };
        let out = BoundaryKind::Outlet { pressure: 0.0 };

        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let part = told(&s).pop().unwrap();
        let d = open(&mut s).unwrap();
        let opened = vec![("Open sides".into(), rest.clone(), sides(&["x-", "x+", "y-", "y+", "z-"])), ("Open top".into(), out.clone(), sides(&["z+"])), part.clone()];
        assert_eq!(told(&s), opened);
        assert_eq!(s.regions.get(0).unwrap().boundaries.by_name("Open top").unwrap().backflow, crate::outlet::Backflow::Prevent);
        assert_eq!(
            d.changes.iter().map(|c| c.reason.as_str()).collect::<Vec<_>>(),
            ["\u{2212}X, +X, \u{2212}Y, +Y, \u{2212}Z: what comes in comes from rest", "+Z: what rises leaves, and nothing comes back in"]
        );
        // once more changes nothing, and says so
        assert_eq!(open(&mut s).unwrap().changes, vec![]);
        assert_eq!(told(&s), opened);

        // for what sinks the top is one of the sides, and it goes back to what it was for what rises
        let d = open_but(&mut s, &[], true).unwrap();
        assert_eq!(told(&s), [("Open sides".into(), rest.clone(), sides(&["x-", "x+", "y-", "y+", "z-", "z+"])), part.clone()]);
        assert_eq!(d.changes.len(), 1);
        assert_eq!(open_but(&mut s, &[], true).unwrap().changes, vec![]);
        open(&mut s).unwrap();
        assert_eq!(told(&s), opened);

        // sides to leave as they are, and a top that is alone to open lets in what it lets out
        let mut pit = s.clone();
        pit.regions.get_mut(0).unwrap().boundaries.0[0].kind = BoundaryKind::Wall { slip: true };
        let round = ["x-", "x+", "y-", "y+", "z-"];
        open_but(&mut pit, &round, false).unwrap();
        assert_eq!(told(&pit)[..2], [("Open sides".into(), BoundaryKind::Wall { slip: true }, sides(&round)), ("Open top".into(), rest.clone(), sides(&["z+"]))]);
        assert_eq!(pit.regions.get(0).unwrap().boundaries.by_name("Open top").unwrap().backflow, crate::outlet::Backflow::Normal);
        assert_eq!(open_but(&mut pit, &round, false).unwrap().changes, vec![]);

        // the top goes by gravity, a ground stays, and so does a symmetry plane
        s.physics.get_mut(0).unwrap().gravity = Some([0.0, 9.81, 0.0]);
        let r = s.regions.get_mut(0).unwrap();
        r.boundaries.0.push(Boundary { surfaces: sides(&["z-"]), ..Boundary::default_wall("Ground") });
        r.boundaries.0.push(Boundary { surfaces: sides(&["x+"]), kind: BoundaryKind::Symmetry, ..Boundary::default_wall("Mirror") });
        r.boundaries.0[0].surfaces.retain(|d| d != "domain/z-" && d != "domain/x+");
        open(&mut s).unwrap();
        assert_eq!(told(&s)[..2], [("Open sides".into(), rest, sides(&["x-", "y+", "z+"])), ("Open top".into(), out, sides(&["y-"]))]);
        assert_eq!(told(&s)[2..].iter().map(|b| b.0.as_str()).collect::<Vec<_>>(), ["Part surface", "Ground", "Mirror"]);

        // one wall all round is what a new region has, and opens
        let mut new = s.clone();
        new.regions.get_mut(0).unwrap().boundaries = ObjectList(vec![Boundary { surfaces: DOMAIN_SURFACES.map(String::from).into(), ..Boundary::default_wall("Domain sides") }]);
        open(&mut new).unwrap();
        assert_eq!(told(&new).iter().map(|b| (b.0.as_str(), b.2.len())).collect::<Vec<_>>(), [("Open sides", 5), ("Open top", 1)]);

        // with a ground that goes round all but the mirror there is nothing to open, and inside a part no box
        let mut shut = s.clone();
        shut.regions.get_mut(0).unwrap().boundaries.0[2].surfaces.extend(sides(&["x-", "y-", "y+", "z+"]));
        let before = shut.clone();
        assert!(open(&mut shut).unwrap_err().contains("has no side to open"));
        assert_eq!(shut, before);
        s.regions.get_mut(0).unwrap().domain = Domain::inside();
        assert!(open(&mut s).unwrap_err().contains("is inside the parts"));
    }

    #[test]
    fn a_boundary_splits_by_surface_and_combines_again() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let names = |s: &Setup| s.regions.get(0).unwrap().boundaries.iter().map(|b| b.name.clone()).collect::<Vec<_>>();
        let split = SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() };
        let d = s.apply(split).unwrap();
        assert_eq!(d.node.0, "regions/Tunnel/Tunnel sides \u{2212}Y");
        assert_eq!(
            names(&s),
            ["Inlet", "Outlet", "Tunnel sides \u{2212}Y", "Tunnel sides +Y", "Tunnel sides \u{2212}Z", "Tunnel sides +Z", "Part surface"],
            "in place of the boundary, in its order"
        );
        let r = s.regions.get(0).unwrap();
        let top = r.boundaries.by_name("Tunnel sides +Z").unwrap();
        assert_eq!(top.surfaces, ["domain/z+"]);
        assert_eq!(top.kind, BoundaryKind::Wall { slip: true }, "each piece keeps the settings");
        assert_eq!(top.provenance, Provenance::UserModified { template: WIND_TUNNEL.into() }, "yours now, from the template");
        // one surface: nothing to split, and nothing changes
        let before = s.clone();
        let e = s.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Inlet".into() }).unwrap_err();
        assert!(e.contains("only one with two or more"), "{e}");
        assert_eq!(s, before);
        // combine: the first keeps its settings and takes the others' surfaces
        let top_outlet = SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Tunnel sides +Z".into(), kind: Some(BoundaryKind::Outlet { pressure: 0.0 }), surfaces: None, damping: None };
        s.apply(top_outlet).unwrap();
        let merge = |n: &[&str]| SetupEdit::MergeBoundaries { region: "Tunnel".into(), names: n.iter().map(|x| x.to_string()).collect() };
        let d = s.apply(merge(&["Tunnel sides \u{2212}Y", "Tunnel sides +Y", "Tunnel sides \u{2212}Z"])).unwrap();
        assert_eq!(d.node.0, "regions/Tunnel/Tunnel sides \u{2212}Y");
        let b = s.regions.get(0).unwrap().boundaries.by_name("Tunnel sides \u{2212}Y").unwrap();
        assert_eq!(b.surfaces, ["domain/y-", "domain/y+", "domain/z-"]);
        assert_eq!(names(&s), ["Inlet", "Outlet", "Tunnel sides \u{2212}Y", "Tunnel sides +Z", "Part surface"]);
        // what cannot be combined
        assert!(s.apply(merge(&["Inlet"])).unwrap_err().contains("two or more"));
        assert!(s.apply(merge(&["Inlet", "Nope"])).unwrap_err().contains("Nope"));
        assert!(s.apply(merge(&["Inlet", "Inlet"])).unwrap_err().contains("twice"));
        // the setup still checks out: every surface has one boundary
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        assert_eq!(surface_label("domain/x-"), "\u{2212}X");
        assert_eq!(surface_label("Hull/deck"), "deck");
    }

    /// Adaptive time steps scale the step to the tighter of the two Courant targets, grow at
    /// most by the change factor and shrink at once, within the limits; fixed ones stay.
    #[test]
    fn adaptive_time_steps_follow_the_courant_targets() {
        let a = TimeStepping::adaptive();
        assert_eq!(TimeStepping::Fixed.next(0.1, 9.0, 3.0), 0.1);
        // largest 4 against 2: halved; the mean (0.1 against 0.5) would let it grow
        assert!((a.next(0.1, 4.0, 0.1) - 0.05).abs() < 1e-12);
        // the mean 1 against 0.5 is tighter than the largest 1 against 2
        assert!((a.next(0.1, 1.0, 1.0) - 0.05).abs() < 1e-12);
        // far below both targets: grows by 1.2 at most, also before anything flows
        assert!((a.next(0.1, 0.01, 0.001) - 0.12).abs() < 1e-12);
        assert!((a.next(0.1, 0.0, 0.0) - 0.12).abs() < 1e-12);
        let limited = TimeStepping::Adaptive { target_mean_courant: 0.5, target_max_courant: 2.0, min_dt: 0.08, max_dt: 0.11, max_change_factor: 1.2, max_alpha_substeps: 1 };
        assert_eq!(limited.next(0.1, 0.01, 0.001), 0.11);
        assert_eq!(limited.next(0.1, 40.0, 1.0), 0.08);
        assert_eq!(a.to_string(), "adaptive (Courant number ≤ 2, mean ≤ 0.5)");
    }

    /// The time steps a physics takes: fixed unless it has a free surface; a time step you set
    /// fixes them, unless you chose adaptive ones yourself. Files from before have fixed ones.
    #[test]
    fn time_steps_vary_when_adaptive_and_not_fixed_by_you() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let c = &mut s.physics.0[0];
        c.time = Time::Transient;
        assert_eq!(c.stepping(), TimeStepping::Fixed);
        assert!(!c.time_step_varies());
        c.time_stepping = Resolved::user(TimeStepping::adaptive());
        assert!(c.time_step_varies());
        // your time step is the first of adaptive ones you chose
        c.time_step = Resolved::user(0.01);
        assert!(c.time_step_varies());
        c.time = Time::Steady;
        assert!(!c.time_step_varies(), "a steady run has no time steps");
        let mut old = serde_json::to_value(&*c).unwrap();
        old.as_object_mut().unwrap().remove("time_stepping");
        let old: Continuum = serde_json::from_value(old).unwrap();
        assert_eq!(old.time_stepping, Continuum::fixed_time_stepping());

        let mut b = free_fall_lifeboat(&boat());
        b.refresh_auto();
        let c = &mut b.physics.0[0];
        assert_eq!(c.stepping(), TimeStepping::free_surface(), "{:?}", c.time_stepping);
        assert!(!c.time_stepping.locked && c.time_step_varies());
        // a time step you set fixes a free surface's steps, unless you chose adaptive ones
        c.time_step = Resolved::user(0.002);
        assert!(!c.time_step_varies());
        c.time_stepping = Resolved::user(TimeStepping::free_surface());
        assert!(c.time_step_varies());
    }

    #[test]
    fn a_boundarys_conditions_copy_onto_others() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        s.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        let copy = |from: &str, to: &[&str]| SetupEdit::CopyBoundary { region: "Tunnel".into(), from: from.into(), to: to.iter().map(|x| x.to_string()).collect() };
        // the outlet's conditions onto two sides: they become outlets, and keep their names and surfaces
        let d = s.apply(copy("Outlet", &["Tunnel sides +Z", "Tunnel sides +Y"])).unwrap();
        assert_eq!(d.node.0, "regions/Tunnel/Tunnel sides +Z");
        let r = s.regions.get(0).unwrap();
        let (outlet, top) = (r.boundaries.by_name("Outlet").unwrap(), r.boundaries.by_name("Tunnel sides +Z").unwrap());
        assert_eq!(top.kind, outlet.kind);
        assert_eq!(top.surfaces, ["domain/z+"]);
        assert_eq!(r.boundaries.by_name("Tunnel sides +Y").unwrap().kind, outlet.kind);
        assert_eq!(top.provenance, Provenance::UserModified { template: WIND_TUNNEL.into() });
        assert_eq!(r.boundaries.by_name("Tunnel sides \u{2212}Z").unwrap().kind, BoundaryKind::Wall { slip: true }, "the others stay");
        // an inlet's turbulence goes with it
        s.apply(copy("Inlet", &["Tunnel sides \u{2212}Y"])).unwrap();
        let r = s.regions.get(0).unwrap();
        let (inlet, side) = (r.boundaries.by_name("Inlet").unwrap(), r.boundaries.by_name("Tunnel sides \u{2212}Y").unwrap());
        assert_eq!((&side.kind, &side.turbulence), (&inlet.kind, &inlet.turbulence));
        // what cannot be copied, and nothing changes then
        let before = s.clone();
        assert!(s.apply(copy("Inlet", &[])).unwrap_err().contains("one or more"));
        assert!(s.apply(copy("Inlet", &["Inlet"])).unwrap_err().contains("come from"));
        assert!(s.apply(copy("Nope", &["Outlet"])).unwrap_err().contains("Nope"));
        assert!(s.apply(copy("Inlet", &["Outlet", "Outlet"])).unwrap_err().contains("twice"));
        assert!(s.apply(copy("Inlet", &["Outlet", "Nope"])).unwrap_err().contains("Nope"));
        assert_eq!(s, before);
    }

    /// SET-18: a side of the domain that no boundary takes is a no-slip wall, which the check
    /// says with a fix: into the boundary of the other walls, else slip walls.
    #[test]
    fn a_side_no_boundary_takes_is_a_wall_with_a_fix() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let open = |s: &Setup| s.issues().into_iter().find(|i| i.rule == "boundary.side_open");
        assert!(open(&s).is_none());
        let sides = s.regions.0[0].boundaries.iter().position(|b| b.surfaces.iter().any(|x| x == "domain/y-")).unwrap();
        let tunnel_sides = s.regions.0[0].boundaries.0.remove(sides);
        let i = open(&s).expect("a side in no boundary");
        assert!(!i.is_error() && i.message.contains("\u{2212}Y, +Y, \u{2212}Z and +Z sides are in no boundary"), "{i:?}");
        assert_eq!(s.default_boundary("domain/y-").map(|b| b.kind), Some(BoundaryKind::Wall { slip: false }));
        assert_eq!(s.default_boundary("Part/surface").map(|b| b.name), Some("Part/surface".to_string()));
        assert!(s.default_boundary("Nope/surface").is_none());
        // no other wall on a side: slip walls, as the tunnel's sides were
        let fix = i.fix.clone().unwrap();
        assert_eq!((fix.label.as_str(), fix.command.as_str()), ("Make them slip walls", "boundary.add"));
        let mut fixed = s.clone();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        fixed.apply(serde_json::from_value(p).unwrap()).unwrap();
        assert!(open(&fixed).is_none(), "{:?}", fixed.issues());
        // a floor of its own on −Z: the other sides go into it
        let mut floor = tunnel_sides.clone();
        floor.name = "Floor".into();
        floor.surfaces = vec!["domain/z-".into()];
        s.regions.0[0].boundaries.0.push(floor);
        let i = open(&s).unwrap();
        let fix = i.fix.unwrap();
        assert_eq!((fix.label.as_str(), fix.command.as_str()), ("Add them to Floor", "boundary.set"));
        assert_eq!(fix.params["surfaces"], json!(["domain/z-", "domain/y-", "domain/y+", "domain/z+"]));
        // a mesh from a file has its own patches: the tunnel's sides are not open there, but they
        // are while the solver runs on a mesh made here
        s.mesh_surfaces = vec!["inlet".into(), "walls".into()];
        assert!(open(&s).is_some());
        s.file_mesh = true;
        assert!(open(&s).is_none(), "{:?}", s.issues());
    }

    /// The side the flow of a wind tunnel comes in at becomes an inlet again, not a slip wall.
    #[test]
    fn a_tunnel_without_its_inlet_gets_one_back_with_the_fix() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 12.5, material("Air").unwrap());
        let open = |s: &Setup| s.issues().into_iter().find(|i| i.rule == "boundary.side_open");
        s.regions.0[0].boundaries.0.remove(0);
        let i = open(&s).expect("nothing lets the flow in");
        assert!(i.message.contains("\u{2212}X side is in no boundary"), "{i:?}");
        let fix = i.fix.unwrap();
        assert_eq!((fix.label.as_str(), fix.command.as_str()), ("Make it an inlet (12.5 m/s)", "boundary.add"));
        let mut fixed = s.clone();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        fixed.apply(serde_json::from_value(p).unwrap()).unwrap();
        assert!(open(&fixed).is_none(), "{:?}", fixed.issues());
        let inlet = fixed.regions.0[0].boundaries.by_name("Inlet").unwrap();
        assert_eq!((inlet.surfaces.as_slice(), &inlet.kind), (["domain/x-".to_string()].as_slice(), &BoundaryKind::inlet(12.5, [1.0, 0.0, 0.0])));
        // with another way in it is a side as the others
        let sides = s.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Outlet").unwrap();
        sides.kind = BoundaryKind::free_stream(0.3, [1.0, 0.0, 0.0]);
        assert_eq!(open(&s).unwrap().fix.unwrap().label, "Add it to Tunnel sides");
    }

    /// SET-17: a new region, and parts assigned to it with a boundary for each surface or one
    /// for all. The boundaries they leave go when nothing is left in them; the new ones keep
    /// the conditions the surfaces had.
    #[test]
    fn parts_are_assigned_to_a_new_or_existing_region() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        let surfaces = |x: &[&str]| x.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        s.apply(SetupEdit::AddPart { part: Part { name: "Box".into(), file: "box.step".into(), scale: 1.0, surfaces: surfaces(&["Lid", "Base"]), provenance: Provenance::User } }).unwrap();
        let rough = Some(crate::roughness::WallRoughness::SandGrain { height: 1e-4 });
        s.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Part surface").unwrap().roughness = rough;
        let names = |s: &Setup, r: &str| s.regions.by_name(r).unwrap().boundaries.iter().map(|b| b.name.clone()).collect::<Vec<_>>();
        let assign = |parts: &[&str], region: &str, boundaries| SetupEdit::AssignParts { parts: surfaces(parts), region: region.into(), boundaries };

        // a new region: the first region's physics, an automatic domain closed by a wall box
        let d = s.apply(SetupEdit::AddRegion { name: " Inner ".into(), physics: None }).unwrap();
        assert_eq!(d.node.0, "regions/Inner");
        let inner = s.regions.by_name("Inner").unwrap();
        assert_eq!((inner.physics.as_str(), inner.domain.automatic, inner.provenance.clone()), ("Fluid", true, Provenance::User));
        let sides = inner.boundaries.by_name("Domain sides").unwrap();
        assert_eq!((sides.surfaces.len(), &sides.kind), (6, &BoundaryKind::Wall { slip: false }));
        assert!(s.issues().iter().any(|i| i.rule == "region.not_run" && i.node.0 == "regions/Inner" && !i.is_error()));
        assert!(!s.issues().iter().any(|i| i.rule == "boundary.side_open"), "{:?}", s.issues());
        assert!(s.apply(SetupEdit::AddRegion { name: "Inner".into(), physics: None }).unwrap_err().contains("already"));
        assert!(s.apply(SetupEdit::AddRegion { name: "X".into(), physics: Some("Nope".into()) }).unwrap_err().contains("Nope"));
        assert_eq!(s.parts_in("Tunnel"), ["Part", "Box"], "the box is in no boundary: a wall of the first region");

        // a boundary for each surface, named after the part and the surface: walls
        let d = s.apply(assign(&["Box"], "Inner", AssignBoundaries::PerSurface)).unwrap();
        assert_eq!(d.node.0, "regions/Inner");
        assert_eq!(names(&s, "Inner"), ["Domain sides", "Box Lid", "Box Base"]);
        assert_eq!(s.regions.by_name("Inner").unwrap().boundaries.by_name("Box Base").unwrap().surfaces, ["Box/Base"]);
        assert_eq!((s.parts_in("Tunnel"), s.parts_in("Inner")), (vec!["Part".to_string()], vec!["Box".to_string()]));
        assert!(!s.issues().iter().any(|i| i.rule == "boundary.default_wall"), "{:?}", s.issues());

        // the part's rough wall moves with it, named after the part; the boundary it leaves is empty and goes
        s.apply(assign(&["Part"], "Inner", AssignBoundaries::One)).unwrap();
        assert_eq!(names(&s, "Tunnel"), ["Inlet", "Outlet", "Tunnel sides"]);
        let part = s.regions.by_name("Inner").unwrap().boundaries.by_name("Part").unwrap().clone();
        assert_eq!((part.surfaces.as_slice(), part.roughness, &part.kind), (&["Part/surface".to_string()][..], rough, &BoundaryKind::Wall { slip: false }));

        // both to a new region, in one boundary: a plain wall, as they came from several
        s.regions.0[0].physics = "Other".into();
        s.apply(assign(&["Part", "Box"], "Outer", AssignBoundaries::One)).unwrap();
        assert_eq!(names(&s, "Inner"), ["Domain sides"]);
        let outer = s.regions.by_name("Outer").unwrap();
        assert_eq!(outer.physics, "Fluid", "the physics of the region the parts were in");
        let all = outer.boundaries.by_name("Part surfaces").unwrap();
        assert_eq!((all.surfaces.clone(), all.roughness), (surfaces(&["Part/surface", "Box/Lid", "Box/Base"]), None));

        // a surface in two regions is an error; what is refused changes nothing
        s.regions.0[1].boundaries.0[0].surfaces.push("Box/Lid".into());
        assert!(s.issues().iter().any(|i| i.rule == "boundary.surface_twice" && i.node.0 == "regions/Outer/Part surfaces"), "{:?}", s.issues());
        let before = s.clone();
        assert!(s.apply(assign(&[], "Inner", AssignBoundaries::One)).unwrap_err().contains("one or more"));
        assert!(s.apply(assign(&["Nope"], "Inner", AssignBoundaries::One)).unwrap_err().contains("Nope"));
        assert!(s.apply(assign(&["Box", "Box"], "Inner", AssignBoundaries::One)).unwrap_err().contains("twice"));
        assert!(s.apply(assign(&["Box"], " ", AssignBoundaries::One)).unwrap_err().contains("name"));
        assert_eq!(s, before);
        // as commands and case files write them
        let e: SetupEdit = serde_json::from_value(json!({"command": "parts.assign", "parts": ["Box"], "region": "Inner"})).unwrap();
        assert!(matches!(e, SetupEdit::AssignParts { boundaries: AssignBoundaries::PerSurface, .. }));
    }

    fn near3(a: [f64; 3], b: [f64; 3]) -> bool {
        (0..3).all(|i| (a[i] - b[i]).abs() < 1e-12)
    }

    #[test]
    fn frames_of_old_cases_are_cartesian_and_kinds_round_trip() {
        let old: Frame = serde_json::from_value(json!({"name": "Boat", "origin": [0, 0, 0], "x": [1, 0, 0], "z": [0, 0, 1]})).unwrap();
        assert_eq!(old.kind, FrameKind::Cartesian);
        assert!(serde_json::to_value(&old).unwrap().get("kind").is_none(), "a Cartesian frame writes as it did");
        let cyl: Frame = serde_json::from_value(json!({"name": "Prop", "kind": "cylindrical", "origin": [0, 0, 0], "x": [1, 0, 0], "z": [0, 0, 1]})).unwrap();
        assert_eq!(cyl.kind, FrameKind::Cylindrical);
        assert_eq!(serde_json::from_str::<Frame>(&serde_json::to_string(&cyl).unwrap()).unwrap(), cyl);
    }

    #[test]
    fn a_cylindrical_frame_reads_vectors_as_radial_tangential_axial() {
        let f = Frame { kind: FrameKind::Cylindrical, origin: [1.0, 0.0, 0.0], ..Frame::lab() };
        // at 2 m from the axis along +Y: radial is +Y, tangential is −X, axial is +Z
        let at = [1.0, 2.0, 5.0];
        assert!(near3(f.vector_to_local([0.0, 3.0, 0.0], at).unwrap(), [3.0, 0.0, 0.0]));
        assert!(near3(f.vector_to_local([-4.0, 0.0, 0.0], at).unwrap(), [0.0, 4.0, 0.0]));
        assert!(near3(f.vector_to_local([0.0, 0.0, 7.0], at).unwrap(), [0.0, 0.0, 7.0]));
        // and back, and the point as radius, angle, height
        assert!(near3(f.vector_to_lab([3.0, 4.0, 7.0], Some(at)).unwrap(), [-4.0, 3.0, 7.0]));
        let l = f.point_to_local(at).unwrap();
        assert!(near3(l, [2.0, std::f64::consts::FRAC_PI_2, 5.0]));
        assert!(near3(f.point_to_lab(l).unwrap(), at));
        // with no point: where the angle is 0, so radial is +X
        assert!(near3(f.vector_to_lab([1.0, 0.0, 0.0], None).unwrap(), [1.0, 0.0, 0.0]));
        assert!(near3(f.vector_to_lab([0.0, 1.0, 0.0], None).unwrap(), [0.0, 1.0, 0.0]));
    }

    #[test]
    fn a_cartesian_frame_turned_gives_lab_directions() {
        // X along +Y, Z along +Z: its X is the lab Y, its Y the lab −X
        let f = Frame { x: [0.0, 1.0, 0.0], ..Frame::lab() };
        assert!(near3(f.vector_to_lab([1.0, 0.0, 0.0], None).unwrap(), [0.0, 1.0, 0.0]));
        assert!(near3(f.vector_to_lab([0.0, 1.0, 0.0], None).unwrap(), [-1.0, 0.0, 0.0]));
        let bad = Frame { x: [0.0, 0.0, 1.0], ..Frame::lab() };
        assert!(bad.problem().is_some());
    }

    #[test]
    fn an_inlet_direction_in_a_frame_is_resolved_for_the_run_and_the_case_keeps_it() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 40.0, material("Air").unwrap());
        s.apply(SetupEdit::AddFrame { frame: Frame { name: "Duct".into(), x: [0.0, 1.0, 0.0], ..Frame::lab() } }).unwrap();
        let edit = |frame: Option<&str>| SetupEdit::SetDirectionFrame { region: "Tunnel".into(), name: "Inlet".into(), frame: frame.map(str::to_string) };
        assert!(s.apply(edit(Some("Nowhere"))).unwrap_err().contains("no frame named"));
        assert!(s.apply(SetupEdit::SetDirectionFrame { region: "Tunnel".into(), name: "Outlet".into(), frame: Some("Duct".into()) }).unwrap_err().contains("not a velocity inlet"));
        s.apply(edit(Some("Duct"))).unwrap();
        let inlet = |s: &Setup| s.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().clone();
        assert_eq!(inlet(&s).direction_frame.as_deref(), Some("Duct"));
        // the inlet comes in along +X of the duct: the lab +Y
        let mut run = s.clone();
        assert!(run.resolve_frames().is_empty());
        let b = inlet(&run);
        assert_eq!(b.direction_frame, None);
        assert!(near3(b.inflow_direction().unwrap(), [0.0, 1.0, 0.0]), "{:?}", b.kind);
        assert_eq!(inlet(&s).direction_frame.as_deref(), Some("Duct"), "the case keeps its reference");
        // a frame that is gone is an issue, and a run copy leaves the direction as it is
        s.frames.0.retain(|f| f.name != "Duct");
        assert!(s.issues().iter().any(|i| i.rule == "boundary.frame_missing"), "{:?}", s.issues());
        assert_eq!(s.clone().resolve_frames().len(), 1);
        // Lab, or nothing, is no frame
        s.apply(edit(Some("Lab"))).unwrap();
        assert_eq!(inlet(&s).direction_frame, None);
    }

    #[test]
    fn a_cylindrical_inlet_direction_is_read_at_the_frames_x_axis() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 40.0, material("Air").unwrap());
        s.apply(SetupEdit::AddFrame { frame: Frame { name: "Swirl".into(), kind: FrameKind::Cylindrical, ..Frame::lab() } }).unwrap();
        // radial 0, tangential 1, axial 0: along +Y at angle 0
        assert!(near3(s.resolve_direction(Some("Swirl"), [0.0, 1.0, 0.0], None).unwrap(), [0.0, 1.0, 0.0]));
        // at the point on +Y, the same numbers are along −X
        assert!(near3(s.resolve_direction(Some("Swirl"), [0.0, 1.0, 0.0], Some([0.0, 2.0, 0.0])).unwrap(), [-1.0, 0.0, 0.0]));
        assert!(near3(s.resolve_direction(None, [0.0, 1.0, 0.0], Some([0.0, 2.0, 0.0])).unwrap(), [0.0, 1.0, 0.0]));
    }

    #[test]
    fn a_boundary_changed_to_another_type_starts_from_values_that_suit() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 40.0, material("Air").unwrap());
        let ty = |name: &str, to: BoundaryType, case_speed: Option<f64>| SetupEdit::SetBoundaryType {
            region: "Tunnel".into(),
            name: name.into(),
            surface: None,
            to,
            case_speed,
            brings: None,
        };
        let b = |s: &Setup, name: &str| s.regions.get(0).unwrap().boundaries.by_name(name).unwrap().clone();
        // the outlet made an inlet: the region's inlet's 40 m/s, coming in through its +X side
        let d = s.apply(ty("Outlet", BoundaryType::Inlet, None)).unwrap();
        assert_eq!(b(&s, "Outlet").kind, BoundaryKind::inlet(40.0, [-1.0, 0.0, 0.0]));
        let why = &d.changes[0];
        assert_eq!((why.field.as_str(), why.value.as_str()), ("Inlet velocity", "40 m/s along \u{2212}X"));
        assert!(why.reason.starts_with("inlet \"Inlet\" of the region, turned"), "{why:?}");
        assert!(b(&s, "Outlet").earlier.contains(&BoundaryKind::Outlet { pressure: 0.0 }), "the outlet's values are kept");
        // the four tunnel sides: no one direction comes in through all, so normal to each
        s.apply(ty("Tunnel sides", BoundaryType::Inlet, None)).unwrap();
        assert!(matches!(b(&s, "Tunnel sides").kind, BoundaryKind::Inlet { speed: 40.0, given: InletGiven::Normal, .. }));
        // an inlet of yours made a wall and back gets its own values again, wind profile aside
        let mine = BoundaryKind::inlet(33.0, [1.0, 0.1, 0.0]);
        s.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Inlet".into(), kind: Some(mine.clone()), surfaces: None, damping: None }).unwrap();
        s.apply(SetupEdit::SetBoundaryWind { region: "Tunnel".into(), name: "Inlet".into(), wind: Some(crate::wind::WindProfile::default()) }).unwrap();
        s.apply(ty("Inlet", BoundaryType::Wall, None)).unwrap();
        assert_eq!((b(&s, "Inlet").kind, b(&s, "Inlet").wind), (BoundaryKind::Wall { slip: false }, None), "a wall has no wind profile");
        let d = s.apply(ty("Inlet", BoundaryType::Inlet, None)).unwrap();
        assert_eq!(b(&s, "Inlet").kind, mine);
        assert_eq!(d.changes[0].reason, "the boundary's own last inlet values");
        assert!(b(&s, "Inlet").earlier.is_empty(), "nothing to keep from a wall");
        // the same type again changes nothing
        assert!(s.apply(ty("Inlet", BoundaryType::Inlet, None)).unwrap().changes.is_empty());
        // with no other inlet: the physics' initial velocity, then the case's speed, then 1 m/s
        for n in ["Outlet", "Tunnel sides"] {
            s.apply(ty(n, BoundaryType::Outlet, None)).unwrap();
        }
        let d = s.apply(ty("Part surface", BoundaryType::Inlet, None)).unwrap();
        assert!(d.changes[0].reason.contains("inlet \"Inlet\""), "{:?}", d.changes);
        s.apply(ty("Part surface", BoundaryType::Wall, None)).unwrap();
        let forget = |s: &mut Setup, name: &str| {
            let r = &mut s.regions.0[0];
            let i = r.boundaries.find(name).unwrap();
            r.boundaries.0[i].earlier.clear();
        };
        forget(&mut s, "Part surface");
        s.apply(ty("Inlet", BoundaryType::SlipWall, None)).unwrap();
        let initial = |s: &mut Setup, v: [f64; 3]| {
            let e = SetupEdit::SetPhysics { name: "Fluid".into(), time: None, turbulence: None, wall_treatment: None, gravity: None, gravity_off: false, phases: None, initial: Some(Initial::Uniform { velocity: v }), equation_of_state: None, reference_pressure: None };
            s.apply(e).unwrap();
        };
        initial(&mut s, [0.0, 0.0, 25.0]);
        let d = s.apply(ty("Outlet", BoundaryType::Inlet, None)).unwrap();
        assert_eq!(b(&s, "Outlet").kind, BoundaryKind::Inlet { speed: 40.0, direction: [-1.0, 0.0, 0.0], given: InletGiven::SpeedAndDirection }, "its own again");
        assert!(d.changes[0].reason.contains("own last"));
        s.apply(ty("Outlet", BoundaryType::Outlet, None)).unwrap();
        let d = s.apply(ty("Part surface", BoundaryType::Inlet, None)).unwrap();
        assert_eq!(b(&s, "Part surface").kind, BoundaryKind::inlet(25.0, [0.0, 0.0, 1.0]));
        assert_eq!(d.changes[0].reason, "the physics' initial velocity");
        s.apply(ty("Part surface", BoundaryType::Wall, None)).unwrap();
        forget(&mut s, "Part surface");
        initial(&mut s, [0.0; 3]);
        let d = s.apply(ty("Part surface", BoundaryType::Inlet, Some(12.0))).unwrap();
        assert_eq!((b(&s, "Part surface").kind, d.changes[0].reason.as_str()), (BoundaryKind::inlet(12.0, [1.0, 0.0, 0.0]), "the case's speed"));
        s.apply(ty("Part surface", BoundaryType::Wall, None)).unwrap();
        forget(&mut s, "Part surface");
        let d = s.apply(ty("Part surface", BoundaryType::Inlet, None)).unwrap();
        assert_eq!(b(&s, "Part surface").kind, BoundaryKind::inlet(1.0, [1.0, 0.0, 0.0]));
        assert!(d.changes[0].reason.contains("set it"));
        // the memory is in the case file, and a file without it reads as before
        let j = serde_json::to_value(b(&s, "Outlet")).unwrap();
        assert_eq!(j["earlier"][0]["type"], "inlet", "{j}");
        assert_eq!(serde_json::from_value::<Boundary>(j).unwrap(), b(&s, "Outlet"));
        assert!(serde_json::to_value(Boundary::default_wall("Ball/surface")).unwrap().get("earlier").is_none(), "left out when empty");
        assert!(s.apply(ty("Nope", BoundaryType::Inlet, None)).unwrap_err().contains("Nope"));
    }

    /// One surface of a boundary that is made another type gets a boundary of its own, and the others stay as they are.
    #[test]
    fn one_surface_of_a_boundary_can_be_of_another_type() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 40.0, material("Air").unwrap());
        let ty = |name: &str, surface: &str, to: BoundaryType| SetupEdit::SetBoundaryType {
            region: "Tunnel".into(),
            name: name.into(),
            surface: Some(surface.into()),
            to,
            case_speed: None,
            brings: None,
        };
        let all = |s: &Setup| s.regions.get(0).unwrap().boundaries.0.clone();
        let before = all(&s);
        let sides = before.iter().position(|b| b.name == "Tunnel sides").unwrap();
        let d = s.apply(ty("Tunnel sides", "domain/y+", BoundaryType::Inlet)).unwrap();
        assert_eq!(d.node.0, "regions/Tunnel/Tunnel sides +Y");
        let why = &d.changes[0];
        assert_eq!((why.field.as_str(), why.value.as_str()), ("Boundary", "Tunnel sides +Y"));
        assert_eq!(why.reason, "+Y has a boundary of its own now, and \"Tunnel sides\" keeps \u{2212}Y, \u{2212}Z, +Z");
        assert!(d.changes.iter().any(|c| c.field == "Inlet velocity"), "{:?}", d.changes);
        let now = all(&s);
        assert_eq!((&now[sides].kind, now[sides].surfaces.join(" ").as_str()), (&before[sides].kind, "domain/y- domain/z- domain/z+"));
        assert!(matches!(now[sides + 1].kind, BoundaryKind::Inlet { .. }) && now[sides + 1].surfaces == ["domain/y+"]);
        assert_eq!(now.len(), before.len() + 1);
        // alone on its boundary it takes the boundary with it, and of that type already it stays where it is
        assert_eq!(s.apply(ty("Tunnel sides +Y", "domain/y+", BoundaryType::Outlet)).unwrap().node.0, "regions/Tunnel/Tunnel sides +Y");
        let (same, now) = (now[sides].kind.type_of(), all(&s));
        assert!(s.apply(ty("Tunnel sides", "domain/y-", same)).unwrap().changes.is_empty());
        assert_eq!(all(&s), now);
        let e = s.apply(ty("Tunnel sides", "domain/x+", BoundaryType::Wall)).unwrap_err();
        assert_eq!(e, "boundary \"Tunnel sides\" does not cover \"domain/x+\": it covers domain/y-, domain/z-, domain/z+");
        assert_eq!(all(&s), now, "a refused edit changes nothing");
        // two parts that each have an opening of that name
        let walls = now.iter().position(|b| b.name == "Part surface").unwrap();
        s.regions.0[0].boundaries.0[walls].surfaces = ["A/Opening 1", "B/Opening 1", "B/Opening 2"].map(String::from).to_vec();
        for (one, name) in [("B/Opening 1", "Opening 1"), ("A/Opening 1", "A Opening 1")] {
            assert_eq!(s.apply(ty("Part surface", one, BoundaryType::Outlet)).unwrap().node.0, format!("regions/Tunnel/{name}"));
        }
    }

    /// An inlet that is to give its flow another way brings as much as before, where it is known how much that is.
    #[test]
    fn an_inlet_keeps_its_flow_when_it_gives_it_another_way() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 40.0, material("Water").unwrap());
        // openings of 20 cm², and water of 1000 kg/m³
        let at = |speed: f64| Some(Inflow { area: 0.002, speed, volume: 0.002 * speed, mass: 2.0 * speed });
        let to = |s: &mut Setup, to: BoundaryType, brings: Option<Inflow>| {
            let d = s.apply(SetupEdit::SetBoundaryType { region: "Tunnel".into(), name: "Inlet".into(), surface: None, to, case_speed: None, brings }).unwrap();
            let kind = s.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().kind.clone();
            (kind, d.changes[0].value.clone(), d.changes[0].reason.clone())
        };
        let give = |s: &mut Setup, kind: BoundaryKind| {
            s.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Inlet".into(), kind: Some(kind), surfaces: None, damping: None }).unwrap();
        };
        let normal = |speed: f64| BoundaryKind::Inlet { speed, direction: [1.0, 0.0, 0.0], given: InletGiven::Normal };
        let volume = |volume_flow_rate: f64, direction| BoundaryKind::VolumeFlowInlet { volume_flow_rate, direction };
        let mass = |mass_flow_rate: f64| BoundaryKind::MassFlowInlet { mass_flow_rate, direction: None };
        let (before, own) = ("what the inlet brought before", "the boundary's own last inlet values");
        give(&mut s, normal(3.00001));
        assert_eq!(to(&mut s, BoundaryType::VolumeFlowInlet, at(3.00001)), (volume(0.006, None), "0.006 m³/s".into(), before.into()));
        // and back it has the values it had, to the last digit: they bring as much
        assert_eq!(to(&mut s, BoundaryType::Inlet, at(3.0)), (normal(3.00001), "3.00001 m/s normal to the boundary".into(), own.into()));
        assert_eq!(to(&mut s, BoundaryType::MassFlowInlet, at(3.00001)), (mass(6.0), "6 kg/s".into(), before.into()));
        // another flow since then is another speed
        give(&mut s, mass(10.0));
        assert_eq!(to(&mut s, BoundaryType::Inlet, at(5.0)), (normal(5.0), "5 m/s".into(), before.into()));
        // the way a flow comes in stays
        give(&mut s, volume(0.004, Some([0.0, 1.0, 0.0])));
        to(&mut s, BoundaryType::MassFlowInlet, at(2.0));
        give(&mut s, mass(12.0));
        assert_eq!(to(&mut s, BoundaryType::VolumeFlowInlet, at(6.0)).0, volume(0.012, Some([0.0, 1.0, 0.0])));
        // an inlet with a direction, whose flow is not known, gets its own values back
        let askew = BoundaryKind::inlet(33.0, [1.0, 0.1, 0.0]);
        give(&mut s, askew.clone());
        let mut litres = crate::units::Preferred::default();
        litres.set("volume flow", "L/min").unwrap();
        let back = crate::units::preferring(litres, || to(&mut s, BoundaryType::VolumeFlowInlet, None));
        assert_eq!(back, (volume(0.012, Some([0.0, 1.0, 0.0])), "720 L/min".into(), "the boundary's own last volume flow inlet values".into()));
        assert_eq!(to(&mut s, BoundaryType::Inlet, at(6.0)), (askew, "33 m/s along (1, 0.1, 0)".into(), own.into()));
        // and the other types have nothing to do with how much came in
        assert_eq!(to(&mut s, BoundaryType::TotalPressureInlet, at(3.0)).0, BoundaryKind::TotalPressureInlet { total_pressure: 100.0, direction: None, temperature: None });
    }

    fn boat() -> Lifeboat {
        Lifeboat {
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
        }
    }

    #[test]
    fn compressible_gas_says_it_is_not_active_yet() {
        let rule = "physics.compressible_gas_inactive";
        let mut s = free_fall_lifeboat(&boat());
        assert!(!s.issues().iter().any(|i| i.rule == rule), "the template leaves it off");
        let Phases::FreeSurface { compressible_gas, .. } = &mut s.physics.0[0].phases else { panic!("the lifeboat has a free surface") };
        *compressible_gas = true;
        let i = s.issues().into_iter().find(|i| i.rule == rule).expect("the setting is flagged");
        assert_eq!(i.severity, crate::Severity::Warning);
        assert_eq!(i.node.0, "physics/Water and air");
        assert!(i.message.contains("not active yet"), "{}", i.message);
        // the fix is the edit that clears it
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "physics.set");
        let phases: Phases = serde_json::from_value(fix.params["phases"].clone()).unwrap();
        s.apply(SetupEdit::SetPhysics { name: "Water and air".into(), time: None, turbulence: None, wall_treatment: None, gravity: None, gravity_off: false, phases: Some(phases), initial: None, equation_of_state: None, reference_pressure: None }).unwrap();
        assert!(!s.issues().iter().any(|i| i.rule == rule));
    }

    #[test]
    fn gas_mixture_commands_and_their_issues() {
        let mut s = wind_tunnel("car.stl".into(), 1.0, 20.0, material("Air").unwrap());
        let edit = |s: &mut Setup, v: serde_json::Value| s.apply(serde_json::from_value::<SetupEdit>(v).unwrap());
        let rules = |s: &Setup| s.issues().into_iter().map(|i| i.rule).collect::<Vec<_>>();
        // the first gas brings the mixture, in air, and its diffusivity from Fuller's correlation
        edit(&mut s, json!({"command": "species.add", "physics": "Fluid", "component": {"gas": "H2"}})).unwrap();
        let sp = s.physics.by_name("Fluid").unwrap().species.clone().unwrap();
        assert_eq!(sp.carrier, "air");
        let d = sp.components[0].diffusivity.value;
        assert!((6e-5..8e-5).contains(&d), "H2 in air about 7e-5 m²/s, got {d}");
        // the inlet brings hydrogen at a mass flow; the outlet cannot have one
        edit(&mut s, json!({"command": "boundary.species", "region": "Tunnel", "name": "Inlet", "gas": "H2", "mass_fraction": 1.0})).unwrap();
        edit(&mut s, json!({"command": "boundary.mass_flow", "region": "Tunnel", "name": "Inlet", "mass_flow": 0.01})).unwrap();
        assert!(edit(&mut s, json!({"command": "boundary.mass_flow", "region": "Tunnel", "name": "Outlet", "mass_flow": 0.01})).is_err());
        assert!(edit(&mut s, json!({"command": "boundary.species", "region": "Tunnel", "name": "Inlet", "gas": "CO2", "mass_fraction": 0.5})).is_err(), "not in the mixture");
        assert!(edit(&mut s, json!({"command": "boundary.species", "region": "Tunnel", "name": "Inlet", "gas": "H2", "mass_fraction": 1.5})).is_err());
        // a release zone of a gas in the mixture
        let shape = json!({"type": "box", "min": [0.0, 0.0, 0.0], "max": [0.1, 0.1, 0.1]});
        edit(&mut s, json!({"command": "release.set", "physics": "Fluid", "release": {"name": "Leak", "gas": "H2", "mass_flow": 0.001, "shape": shape}})).unwrap();
        assert!(edit(&mut s, json!({"command": "release.set", "physics": "Fluid", "release": {"name": "Bad", "gas": "Xe", "mass_flow": 0.001, "shape": shape}})).is_err());
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        // variable density takes the weight from the density, so the Boussinesq settings go unused
        edit(&mut s, json!({"command": "density.set", "physics": "Fluid", "density": {"type": "ideal_gas"}})).unwrap();
        edit(&mut s, json!({"command": "energy.set", "physics": "Fluid", "energy": {"initial_temperature": 293.15, "buoyancy": true}})).unwrap();
        assert!(rules(&s).contains(&"density.boussinesq_unused".to_string()), "{:?}", s.issues());
        // removing the gas takes its boundary conditions and releases with it
        edit(&mut s, json!({"command": "species.remove", "physics": "Fluid", "gas": "hydrogen"})).unwrap();
        let sp = s.physics.by_name("Fluid").unwrap().species.clone().unwrap();
        assert!(sp.components.is_empty() && sp.releases.is_empty());
        assert!(s.regions.by_name("Tunnel").unwrap().boundaries.by_name("Inlet").unwrap().species.is_empty());
        assert!(rules(&s).contains(&"species.empty".to_string()));
        edit(&mut s, json!({"command": "species.set", "physics": "Fluid", "species": null})).unwrap();
        assert!(s.physics.by_name("Fluid").unwrap().species.is_none());
    }

    #[test]
    fn templates_are_clean() {
        let t = wind_tunnel("car.stl".into(), 1.0, 20.0, material("Air").unwrap());
        assert!(t.issues().iter().all(|i| !i.is_error()), "{:?}", t.issues());
        let mut l = free_fall_lifeboat(&boat());
        assert!(l.issues().iter().all(|i| !i.is_error()), "{:?}", l.issues());
        assert!(l.resolve().is_empty(), "the template already satisfies the rules");
        let b = l.bodies.get(0).unwrap();
        let launch = b.launch.as_ref().unwrap();
        assert!(launch.friction.is_auto() && launch.friction.explain("friction").contains("greased"));
        assert!(b.provenance.rebuildable());
    }

    #[test]
    fn dependency_rules() {
        let mut s = free_fall_lifeboat(&boat());
        let c = &mut s.physics.0[0];
        c.gravity = None;
        c.time = Time::Steady;
        let issues = s.issues();
        assert_eq!(issues.iter().filter(|i| i.is_error()).count(), 2, "{issues:?}");
        assert_eq!(issues[0].fix.as_ref().unwrap().command, "physics.set");
        let changes = s.resolve();
        assert_eq!(changes.len(), 2);
        assert!(changes[1].1.reason.contains("free surface"));
        assert!(s.issues().iter().all(|i| !i.is_error()));
        // the picker greys out steady and explains why
        let ch = s.physics.get(0).unwrap().choices(true);
        let steady = ch.iter().find(|c| c.field == "time" && c.value == "steady").unwrap();
        assert!(!steady.allowed && steady.why_not.as_deref().unwrap().contains("free surface"));
        // single phase with a moving body still needs transient
        let mut w = wind_tunnel("car.stl".into(), 1.0, 20.0, material("Air").unwrap());
        w.physics.0[0].time = Time::Steady;
        w.physics.0[0].turbulence = Turbulence::KOmegaSst;
        assert!(w.issues().iter().all(|i| !i.is_error()));
        w.bodies.add(Body {
            name: "Flap".into(),
            surfaces: vec!["Part/surface".into()],
            mass: 1.0,
            cg: [0.0; 3],
            inertia: [1.0; 3],
            motion: BodyMotion::Free { dofs: [false, false, false, false, true, false] },
            initial_velocity: [0.0; 3],
            launch: None,
            mooring: ObjectList::default(),
            provenance: Provenance::User,
        });
        assert!(w.issues().iter().any(|i| i.rule == "physics.needs_transient"));
    }

    #[test]
    fn rebuild_keeps_user_changes() {
        let air = material("Air").unwrap();
        let t20 = wind_tunnel("car.stl".into(), 1.0, 20.0, air.clone());
        let mut s = t20.clone();
        // the user changes the outlet; the template input (speed) then changes
        let r = &mut s.regions.0[0];
        let o = r.boundaries.find("Outlet").unwrap();
        r.boundaries.0[o].kind = BoundaryKind::Outlet { pressure: 100.0 };
        r.boundaries.0[o].provenance.touch();
        let t30 = wind_tunnel("car.stl".into(), 1.0, 30.0, air.clone());
        assert!(s.rebuild_from(&t20, &t30).is_empty(), "the template's outlet did not change, so no conflict");
        let b = &s.regions.get(0).unwrap().boundaries;
        assert_eq!(b.by_name("Inlet").unwrap().kind, BoundaryKind::inlet(30.0, [1.0, 0.0, 0.0]), "untouched inlet follows");
        assert_eq!(b.by_name("Outlet").unwrap().kind, BoundaryKind::Outlet { pressure: 100.0 }, "the user's outlet stays");
        assert_eq!(s.physics.get(0).unwrap().initial, Initial::Uniform { velocity: [30.0, 0.0, 0.0] });
        // a user-changed inlet is kept and reported
        let r = &mut s.regions.0[0];
        let i = r.boundaries.find("Inlet").unwrap();
        r.boundaries.0[i].provenance.touch();
        let c = s.rebuild_from(&t30, &wind_tunnel("car.stl".into(), 1.0, 40.0, air));
        assert_eq!(c.len(), 1, "{c:?}");
        assert!(c[0].contains("Inlet"));
    }

    /// Physics zones are yours, never the template's: a tree or a fan put into a wind tunnel is
    /// still there after the wind changed.
    #[test]
    fn rebuild_keeps_the_zones_you_added() {
        let air = material("Air").unwrap();
        let (t20, t30) = (wind_tunnel("house.stl".into(), 1.0, 20.0, air.clone()), wind_tunnel("house.stl".into(), 1.0, 30.0, air));
        let mut s = t20.clone();
        let tree: crate::zones::PhysicsZone = serde_json::from_value(serde_json::json!({
            "name": "Tree", "shape": {"type": "sphere", "centre": [-20.0, 0.0, 6.0], "radius": 3.0}, "model": {"type": "vegetation"}
        }))
        .unwrap();
        s.apply(SetupEdit::AddZone { region: "Tunnel".into(), zone: tree.clone() }).unwrap();
        assert!(s.rebuild_from(&t20, &t30).is_empty());
        let r = &s.regions.0[0];
        assert_eq!(r.boundaries.by_name("Inlet").unwrap().kind, BoundaryKind::inlet(30.0, [1.0, 0.0, 0.0]), "the inlet follows");
        assert_eq!(r.zones.0, [tree]);
        assert!(r.provenance.rebuildable(), "the region is still the template's");
    }

    #[test]
    fn rebuild_keeps_what_you_locked() {
        let air = material("Air").unwrap();
        let t20 = wind_tunnel("car.stl".into(), 1.0, 20.0, air.clone());
        let mut s = t20.clone();
        // the inlet's turbulence intensity set with value.set, the time step's automatic value
        // locked; neither changes the objects' provenance
        let r = &mut s.regions.0[0];
        let i = r.boundaries.find("Inlet").unwrap();
        r.boundaries.0[i].turbulence.as_mut().unwrap().intensity.set(0.005);
        let dt = s.physics.0[0].time_step.clone();
        s.physics.0[0].time_step.locked = true;
        assert!(s.physics.0[0].provenance.rebuildable() && s.regions.0[0].boundaries.0[i].provenance.rebuildable());
        let t30 = wind_tunnel("car.stl".into(), 1.0, 30.0, air);
        assert!(s.rebuild_from(&t20, &t30).is_empty());
        let inlet = s.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap();
        assert_eq!(inlet.kind, BoundaryKind::inlet(30.0, [1.0, 0.0, 0.0]), "the inlet takes the new speed");
        let t = inlet.turbulence.as_ref().unwrap();
        assert_eq!(t.intensity, Resolved::user(0.005), "and keeps the intensity you set");
        let fresh = t30.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap();
        assert_eq!(t.viscosity_ratio, fresh.viscosity_ratio, "what you did not lock follows the template");
        let phys = s.physics.get(0).unwrap();
        assert_eq!(phys.time_step, Resolved { locked: true, ..dt }, "an automatic value you locked stays");
        assert_eq!(phys.initial, Initial::Uniform { velocity: [30.0, 0.0, 0.0] }, "the rest of the physics follows");
        // nothing locked: the template's objects as made
        let mut plain = t20.clone();
        assert!(plain.rebuild_from(&t20, &t30).is_empty());
        assert!(plain == t30);
    }

    #[test]
    fn what_a_kept_lock_decides_follows_it() {
        let air = material("Air").unwrap();
        let t20 = wind_tunnel("car.stl".into(), 1.0, 20.0, air.clone());
        let t3 = wind_tunnel("car.stl".into(), 1.0, 3.0, air);
        let inlet = |s: &Setup| s.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.clone().unwrap();
        // the inlet's length scale set as value.set sets it: the inlet's turbulence is given by
        // the length scale from then on
        let mut s = t20.clone();
        let i = s.regions.0[0].boundaries.find("Inlet").unwrap();
        s.regions.0[0].boundaries.0[i].turbulence.as_mut().unwrap().length_scale.set(0.01);
        s.refresh_auto();
        assert_eq!(inlet(&s).specification, TurbulenceSpec::LengthScale);
        let set = s.clone();
        // at 3 m/s it still is: the run's ω comes from the length scale you set, and the
        // viscosity ratio it implies follows the new speed
        assert!(s.rebuild_from(&t20, &t3).is_empty());
        let t = inlet(&s);
        assert_eq!((t.specification, &t.length_scale), (TurbulenceSpec::LengthScale, &Resolved::user(0.01)));
        let nu = s.region_nu(s.regions.get(0).unwrap()).unwrap();
        let (k, w) = t.k_omega(3.0, nu);
        assert!((w - k.sqrt() / (C_MU.powf(0.25) * 0.01)).abs() <= 1e-12 * w, "ω {w}");
        assert!(!t.viscosity_ratio.locked && t.viscosity_ratio.value == sig6(C_MU.powf(0.25) * k.sqrt() * 0.01 / nu), "{:?}", t.viscosity_ratio);
        // back at 20 m/s, the setup is as it was when the value was set
        assert!(s.rebuild_from(&t3, &t20).is_empty());
        assert!(s == set);

        // a turbulence model you picked stays, though the template leaves the choice out
        let mut s = t20.clone();
        s.physics.0[0].pick_turbulence(Turbulence::RealizableKEpsilon);
        assert!(s.physics.0[0].provenance.rebuildable() && t3.physics.0[0].turbulence != Turbulence::RealizableKEpsilon);
        assert!(s.rebuild_from(&t20, &t3).is_empty());
        let p = s.physics.get(0).unwrap();
        assert_eq!((p.turbulence, &p.turbulence_choice), (Turbulence::RealizableKEpsilon, &Some(Resolved::user(Turbulence::RealizableKEpsilon))));

        // a locked value the case file's tree cannot hold is named, not dropped unseen
        let mut s = t20.clone();
        s.physics.0[0].time_step.set(f64::NAN);
        let c = s.rebuild_from(&t20, &t3);
        assert!(c.len() == 1 && c[0].contains("physics \"Fluid\"") && c[0].contains("(time_step) could not be kept"), "{c:?}");
        assert!(s.physics.get(0).unwrap() == t3.physics.get(0).unwrap());
    }

    #[test]
    fn edits_apply_dependencies() {
        let mut s = wind_tunnel("hull.stl".into(), 1.0, 2.0, material("Water").unwrap());
        let e: SetupEdit = serde_json::from_value(json!({"command": "physics.set", "name": "Fluid", "time": "steady", "turbulence": "k_omega_sst"})).unwrap();
        let d = s.apply(e).unwrap();
        assert!(d.changes.is_empty());
        assert_eq!(s.physics.get(0).unwrap().provenance, Provenance::UserModified { template: templates::WIND_TUNNEL.into() });
        // switching on a free surface brings gravity and a transient run, and says why
        let d = s
            .apply(SetupEdit::SetPhysics {
                name: "Fluid".into(),
                time: None,
                turbulence: None,
                wall_treatment: None,
                gravity: None,
                gravity_off: false,
                phases: Some(Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false }),
                initial: Some(Initial::CalmWater { level: 0.0 }),
                equation_of_state: None,
                reference_pressure: None,
            })
            .unwrap();
        assert_eq!(d.node.0, "physics/Fluid");
        let fields: Vec<&str> = d.changes.iter().map(|c| c.field.as_str()).collect();
        assert_eq!(fields, ["gravity", "time"]);
        assert!(s.issues().iter().all(|i| !i.is_error()), "{:?}", s.issues());
        s.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Outlet".into(), kind: Some(BoundaryKind::Wall { slip: true }), surfaces: None, damping: None }).unwrap();
        assert!(s.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: "Nope".into(), kind: None, surfaces: None, damping: None }).is_err());
        s.apply(SetupEdit::Delete { kind: SetupKind::Boundary, name: "Outlet".into(), region: Some("Tunnel".into()) }).unwrap();
        assert_eq!(s.regions.get(0).unwrap().boundaries.len(), 3);
        assert_eq!(SetupEdit::Delete { kind: SetupKind::Body, name: "x".into(), region: None }.id(), "setup.delete");
    }

    #[test]
    fn surface_checks_and_materials() {
        let mut t = wind_tunnel("car.stl".into(), 1.0, 20.0, material("Air").unwrap());
        t.regions.0[0].boundaries.0[3].surfaces.push("Wheel/surface".into());
        t.regions.0[0].boundaries.0[2].surfaces.push("domain/x-".into());
        let rules: Vec<String> = t.issues().into_iter().map(|i| i.rule).collect();
        assert!(rules.contains(&"boundary.surface_missing".to_string()));
        assert!(rules.contains(&"boundary.surface_twice".to_string()));
        assert!((material("sea water").unwrap().nu() - 1.189e-6).abs() < 1e-9);
        let j = serde_json::to_string(&t).unwrap();
        assert_eq!(serde_json::from_str::<Setup>(&j).unwrap(), t);
    }
}

#[cfg(test)]
mod turbulence_tests {
    use super::templates::wind_tunnel;
    use super::*;

    /// An inlet with a flow rate or a total pressure, and a free stream, come in at a speed that the
    /// run finds: their turbulence can still be given, and stays.
    #[test]
    fn an_inlet_without_a_speed_of_its_own_keeps_the_turbulence_given_to_it() {
        let mut s = wind_tunnel("p.stl".into(), 1.0, 20.0, material("Air").unwrap());
        let of = |s: &Setup| s.regions.0[0].boundaries.by_name("Inlet").unwrap().turbulence.clone();
        let inlet = s.regions.0[0].boundaries.0.iter().position(|b| b.name == "Inlet").unwrap();
        let wrong = |s: &Setup| s.issues().into_iter().filter(|i| i.rule.starts_with("boundary.turbulence")).count();
        for kind in [
            BoundaryKind::MassFlowInlet { mass_flow_rate: 5.0, direction: None },
            BoundaryKind::VolumeFlowInlet { volume_flow_rate: 5.0, direction: None },
            BoundaryKind::TotalPressureInlet { total_pressure: 50.0, direction: None, temperature: None },
            BoundaryKind::free_stream(0.4, [1.0, 0.0, 0.0]),
        ] {
            let b = &mut s.regions.0[0].boundaries.0[inlet];
            (b.kind, b.turbulence) = (kind, None);
            s.refresh_auto();
            let t = of(&s).expect("it can have a turbulence of its own");
            assert_eq!((t.specification, t.intensity.value, t.viscosity_ratio.value, t.length_scale.value), (TurbulenceSpec::ViscosityRatio, 0.01, 10.0, 0.0));
            assert_eq!(wrong(&s), 0, "a value the run finds is no mistake");
            // a length scale goes instead of the viscosity ratio, and both stay
            let given = s.regions.0[0].boundaries.0[inlet].turbulence.as_mut().unwrap();
            given.intensity.set(0.05);
            given.length_scale.set(0.02);
            s.refresh_auto();
            let t = of(&s).unwrap();
            assert_eq!((t.specification, t.intensity.value, t.viscosity_ratio.value, t.length_scale.value), (TurbulenceSpec::LengthScale, 0.05, 0.0, 0.02));
            assert_eq!(wrong(&s), 0);
            // k = 1.5 (0.05 · 10)² and ω = √k / (C_μ^¼ ℓ) at the 10 m/s the run found
            let (k, w) = t.k_omega(10.0, 1.5e-5);
            assert!((k - 0.375).abs() < 1e-12 && (w - 0.375f64.sqrt() / (C_MU.powf(0.25) * 0.02)).abs() < 1e-9);
            // (a mistake in what it goes by is still told)
            s.regions.0[0].boundaries.0[inlet].turbulence.as_mut().unwrap().length_scale.set(0.0);
            assert_eq!(wrong(&s), 1);
            // handed back, the viscosity ratio counts again
            s.regions.0[0].boundaries.0[inlet].turbulence.as_mut().unwrap().length_scale.reset_to_auto();
            s.refresh_auto();
            assert_eq!((of(&s).unwrap().specification, of(&s).unwrap().viscosity_ratio.value), (TurbulenceSpec::ViscosityRatio, 10.0));
        }
        // a velocity inlet again: what the numbers imply is known
        s.regions.0[0].boundaries.0[inlet].kind = BoundaryKind::inlet(20.0, [1.0, 0.0, 0.0]);
        s.refresh_auto();
        assert!(of(&s).unwrap().length_scale.value > 0.0);
    }

    #[test]
    fn inlet_turbulence_is_automatic_and_follows_locks() {
        let s = {
            let mut s = wind_tunnel("p.stl".into(), 1.0, 20.0, material("Air").unwrap());
            s.refresh_auto();
            s
        };
        let inlet = s.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap();
        let t = inlet.turbulence.as_ref().expect("inlets get turbulence values");
        assert_eq!(t.specification, TurbulenceSpec::ViscosityRatio);
        assert_eq!((t.intensity.value, t.viscosity_ratio.value), (0.01, 10.0));
        let nu = material("Air").unwrap().nu();
        // ℓ = (ν_t/ν) ν / (C_μ^¼ √k), k = 1.5 (0.01·20)² = 0.06
        let l = 10.0 * nu / (C_MU.powf(0.25) * 0.06f64.sqrt());
        assert!((t.length_scale.value / l - 1.0).abs() < 1e-5, "{}", t.length_scale.value);
        let (k, w) = t.k_omega(20.0, nu);
        assert!((k - 0.06).abs() < 1e-12 && (k / w / nu - 10.0).abs() < 1e-9);
        // walls get none
        assert!(s.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().turbulence.is_none());

        // setting the length scale switches the specification; the ratio follows it
        let mut t = t.clone();
        t.length_scale.set(0.01);
        t.refresh(20.0, nu);
        assert_eq!(t.specification, TurbulenceSpec::LengthScale);
        assert!(t.viscosity_ratio.is_auto() && t.viscosity_ratio.value > 10.0);
        let (k2, w2) = t.k_omega(20.0, nu);
        assert!((k2 / w2 / nu / t.viscosity_ratio.value - 1.0).abs() < 1e-5, "the shown ratio is the one used");
        // and back
        t.viscosity_ratio.set(5.0);
        t.length_scale.reset_to_auto();
        t.refresh(20.0, nu);
        assert_eq!(t.specification, TurbulenceSpec::ViscosityRatio);
        assert!((t.k_omega(20.0, nu).0 / t.k_omega(20.0, nu).1 / nu - 5.0).abs() < 1e-9);

        // "5" typed for 5 % is caught, with a fix that hands the value back
        let mut s = s.clone();
        let bs = &mut s.regions.get_mut(0).unwrap().boundaries;
        let i = bs.find("Inlet").unwrap();
        bs.get_mut(i).unwrap().turbulence.as_mut().unwrap().intensity.set(5.0);
        let issue = s.issues().into_iter().find(|i| i.rule == "boundary.turbulence_intensity").expect("intensity 500 % is flagged");
        assert!(issue.message.contains("500 %") && issue.message.contains("\"5 %\""), "{}", issue.message);
        let fix = issue.fix.expect("a fix");
        assert_eq!((fix.command.as_str(), fix.params["field"].as_str()), ("value.reset", Some("intensity")));
        assert_eq!(fix.params["node"], "regions/Tunnel/Inlet/turbulence");
    }

    #[test]
    fn spalart_allmaras_inflow() {
        // χ f_v1(χ) = ν_t/ν; TMR's ν̃ = 3ν gives ν_t/ν ≈ 0.21
        let chi = sa_chi_for_ratio(0.2105);
        assert!((chi - 3.0).abs() < 0.01, "{chi}");
        let chi10 = sa_chi_for_ratio(10.0);
        let fv1 = chi10.powi(3) / (chi10.powi(3) + 7.1f64.powi(3));
        assert!((chi10 * fv1 - 10.0).abs() < 1e-9);
    }

    #[test]
    fn models_and_wall_treatments() {
        let mut s = wind_tunnel("p.stl".into(), 1.0, 2.0, material("Water").unwrap());
        let c = s.physics.get(0).unwrap();
        assert_eq!(c.wall_treatment, WallTreatment::AllYPlus);
        let ch = c.choices(false);
        let turb: Vec<&str> = ch.iter().filter(|c| c.field == "turbulence").map(|c| c.value.as_str()).collect();
        assert_eq!(turb, ["inviscid", "laminar", "k_omega_sst", "k_omega_sst_gamma", "k_omega_sst_gamma_re_theta", "spalart_allmaras", "realizable_k_epsilon", "standard_k_epsilon", "rng_k_epsilon", "elliptic_blending_k_epsilon", "k_omega", "k_omega_earsm", "ssg_lrr_rsm", "les", "des", "k_omega_sst_sas"]);
        // the template runs LES (lattice solver), so the wall treatment is greyed out
        assert!(ch.iter().filter(|c| c.field == "wall_treatment").all(|c| !c.allowed));
        // (but where the lattice solver runs it, its walls can take the friction of the law of the wall, and nothing else changes)
        let on = c.choices_on_lattice(false);
        assert!(on.iter().filter(|c| c.field == "wall_treatment").all(|c| c.allowed && c.why_not.is_none()));
        let rest = |v: &[Choice]| -> Vec<Choice> { v.iter().filter(|c| c.field != "wall_treatment").cloned().collect() };
        assert_eq!(rest(&on), rest(&ch));
        let e: SetupEdit = serde_json::from_value(json!({"command": "physics.set", "name": "Fluid", "turbulence": "realizable_k_epsilon", "wall_treatment": "wall_functions"})).unwrap();
        s.apply(e).unwrap();
        let c = s.physics.get(0).unwrap();
        assert_eq!((c.turbulence, c.wall_treatment), (Turbulence::RealizableKEpsilon, WallTreatment::WallFunctions));
        assert_eq!(c.target_y_plus(), 50.0);
        assert!(c.choices(false).iter().filter(|c| c.field == "wall_treatment").all(|c| c.allowed));
        for t in Turbulence::ALL {
            assert_eq!(serde_json::to_value(t).unwrap(), json!(t.id()));
        }
        for w in WallTreatment::ALL {
            assert_eq!(serde_json::to_value(w).unwrap(), json!(w.id()));
        }
        // files from before keep working: no wall treatment, no inlet turbulence
        let mut j = serde_json::to_value(&s).unwrap();
        j["physics"][0].as_object_mut().unwrap().remove("wall_treatment");
        j["regions"][0]["boundaries"][0].as_object_mut().unwrap().remove("turbulence");
        let mut back: Setup = serde_json::from_value(j).unwrap();
        assert_eq!(back.physics.get(0).unwrap().wall_treatment, WallTreatment::AllYPlus);
        back.refresh_auto();
        assert!(back.regions.get(0).unwrap().boundaries.by_name("Inlet").unwrap().turbulence.is_some());
    }
}

#[cfg(test)]
mod non_newtonian_tests {
    use super::templates::wind_tunnel;
    use super::*;
    use crate::rheology::{NonNewtonian, ViscosityLaw};

    #[test]
    fn library_fluids_have_valid_laws_and_their_reference_viscosity() {
        for m in non_newtonian_materials() {
            let n = m.non_newtonian.expect("a non-Newtonian library fluid");
            assert!(n.problem().is_none(), "{}: {:?}", m.name, n.problem());
            // the reference viscosity is the law's at 100 1/s, to three digits
            let at_100 = n.viscosity(100.0);
            assert!((m.viscosity / at_100 - 1.0).abs() < 5e-3, "{}: {} against {at_100}", m.name, m.viscosity);
            assert_eq!(material(&m.name).as_ref(), Some(&m), "{} is in the library", m.name);
        }
        assert!(material("Water").unwrap().non_newtonian.is_none());
        assert_eq!(material("blood").unwrap().viscosity_at(0.0), 0.056, "the zero-shear plateau of Cho & Kensey's blood");
    }

    #[test]
    fn a_law_is_set_on_a_copy_of_a_built_in_material_and_checked() {
        let mut s = wind_tunnel("pipe.stl".into(), 1.0, 0.2, material("Water").unwrap());
        let law = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: 0.1, index: 0.5 });
        let d = s.apply(SetupEdit::SetNonNewtonian { material: "Water".into(), non_newtonian: Some(law) }).unwrap();
        assert_eq!(d.node.0, "materials/Water");
        assert_eq!(s.material("Water").unwrap().non_newtonian, Some(law));
        // a built-in one is copied in under its own name
        s.apply(SetupEdit::SetNonNewtonian { material: "blood".into(), non_newtonian: None }).unwrap();
        assert!(s.materials.by_name("Blood").is_some_and(|m| m.non_newtonian.is_none()));
        assert!(s.apply(SetupEdit::SetNonNewtonian { material: "Honey".into(), non_newtonian: None }).unwrap_err().contains("material.add"));
        let bad = NonNewtonian::new(ViscosityLaw::PowerLaw { consistency: -0.1, index: 0.5 });
        assert!(s.apply(SetupEdit::SetNonNewtonian { material: "Water".into(), non_newtonian: Some(bad) }).is_err());
        assert!(s.issues().iter().all(|i| !i.rule.contains("non_newtonian")), "{:?}", s.issues());
        // a bad law that came in another way is an error of the material
        s.materials.0.iter_mut().find(|m| m.name == "Water").unwrap().non_newtonian = Some(bad);
        assert!(s.issues().iter().any(|i| i.rule == "material.non_newtonian_invalid" && i.node.0 == "materials/Water"));
        // back to Newtonian
        s.apply(SetupEdit::SetNonNewtonian { material: "Water".into(), non_newtonian: None }).unwrap();
        assert!(s.material("Water").unwrap().non_newtonian.is_none());
        assert_eq!(SetupEdit::SetNonNewtonian { material: "Water".into(), non_newtonian: None }.id(), "material.non_newtonian");
    }

    #[test]
    fn a_non_newtonian_material_round_trips_and_old_files_read_as_newtonian() {
        let mut s = wind_tunnel("pipe.stl".into(), 1.0, 0.2, material("Fresh concrete").unwrap());
        s.materials.0[0].non_newtonian.as_mut().unwrap().regularisation = Some(20.0);
        let t = toml::to_string(&s).unwrap();
        assert!(t.contains("law = \"bingham\"") && t.contains("yield_stress = 400.0"), "{t}");
        assert_eq!(toml::from_str::<Setup>(&t).unwrap(), s);
        let j = serde_json::to_string(&s).unwrap();
        assert_eq!(serde_json::from_str::<Setup>(&j).unwrap(), s);
        // a material written before non-Newtonian fluids existed
        let old = r#"
            [[materials]]
            name = "Oil"
            density = 900.0
            viscosity = 0.1
        "#;
        let o: Setup = toml::from_str(old).unwrap();
        assert!(o.materials.by_name("Oil").unwrap().non_newtonian.is_none());
    }

    #[test]
    fn a_setup_that_still_has_seats_loads_without_them() {
        let old = r#"
            [[materials]]
            name = "Oil"
            density = 900.0
            viscosity = 0.1

            [[seats]]
            name = "Seat 1"
            body = "Lifeboat"
        "#;
        let s: Setup = toml::from_str(old).unwrap();
        assert!(s.materials.by_name("Oil").is_some());
        assert!(!toml::to_string(&s).unwrap().contains("seats"));
    }
}
