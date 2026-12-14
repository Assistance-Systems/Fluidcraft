// SPDX-License-Identifier: AGPL-3.0-or-later
//! Gas mixtures in the run model: species transport ("Multi-component gas" with non-reacting
//! species in STAR-CCM+, "Species transport" in Fluent), the density model of the
//! pressure-based solver (constant, Boussinesq, or variable at low Mach number), a library of
//! common gases with their properties, and the relations of an ideal-gas mixture.
//!
//! A mixture has a carrier gas (air by default) and N − 1 other gases. Each of those has a
//! transport equation for its mass fraction Y_k; the carrier takes what is left, 1 − Σ Y_k.
//! From the mass fractions follow (Bird, Stewart & Lightfoot 2002, §17.7 and §1.4; Poling,
//! Prausnitz & O'Connell 2001, ch. 9–11):
//!
//! ```text
//! 1/M = Σ Y_k / M_k                 mixture molar mass
//! X_k = Y_k M / M_k                 mole (= volume) fraction
//! ρ   = p_ref M / (R_u T)           density of an ideal-gas mixture at the reference pressure
//! c_p = Σ Y_k c_p,k                 specific heat (mass-weighted)
//! μ   = Σ_i X_i μ_i / Σ_j X_j Φ_ij  viscosity (Wilke 1950)
//! ```
//!
//! "Low Mach number" means the density follows temperature and composition at a fixed
//! thermodynamic pressure p_ref: the pressure changes of the flow itself (a few hundred Pa in a
//! gas release, against 101 325 Pa) are left out of the density, which is accurate while the
//! Mach number stays below about 0.3. The compressible (density-based) solver is the one for
//! faster flow.
//!
//! Written from the textbooks and papers cited at each formula, not from any CFD code.

use crate::gas::R_UNIVERSAL;
use crate::resolved::{Input, Resolved};
use crate::setup::ZoneShape;
use serde::{Deserialize, Serialize};

/// Sea-level pressure of the standard atmosphere, Pa: the default reference pressure.
pub const STANDARD_PRESSURE: f64 = 101_325.0;
/// The temperature diffusivities are worked out at when no heat is solved, K (15 °C).
pub const STANDARD_TEMPERATURE: f64 = 288.15;
/// Turbulent Schmidt number of a gas in a turbulent flow (Tominaga & Stathopoulos 2007, Atmos.
/// Environ. 41: 0.7 is the usual value; published optima run from 0.2 to 1.3).
pub const SCHMIDT_T: f64 = 0.7;
/// Exponent of the temperature law of a gas's viscosity, μ ∝ T^0.7: near room temperature the
/// viscosity of most gases at low density rises with about T^0.6 to T^0.8 (Bird, Stewart &
/// Lightfoot 2002, §1.4, Chapman–Enskog theory and Table E.1).
pub const VISCOSITY_EXPONENT: f64 = 0.7;

/// Properties of one gas as an ideal gas at low pressure, near room temperature.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct GasProperties {
    /// Molar mass, kg/mol.
    pub molar_mass: f64,
    /// Specific heat at constant pressure, J/(kg·K).
    pub specific_heat: f64,
    /// Dynamic viscosity at 300 K, Pa·s.
    pub viscosity: f64,
    /// Fuller's diffusion volume Σv (from the atoms of the molecule), for the diffusivity in
    /// another gas (Fuller, Ensley & Giddings 1969).
    pub diffusion_volume: f64,
    /// Lower and upper flammability limits in air, as volume (mole) fractions (None: not
    /// flammable).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flammability: Option<[f64; 2]>,
}

impl GasProperties {
    /// Viscosity at temperature `t` K, Pa·s: μ(300 K) (T/300)^0.7.
    pub fn viscosity_at(&self, t: f64) -> f64 {
        self.viscosity * (t.max(1.0) / 300.0).powf(VISCOSITY_EXPONENT)
    }

    /// Specific gas constant R_u / M, J/(kg·K).
    pub fn gas_constant(&self) -> f64 {
        R_UNIVERSAL / self.molar_mass
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        let pos = |x: f64| x.is_finite() && x > 0.0;
        if !pos(self.molar_mass) {
            return Some("the molar mass must be above zero (kg/mol: air 0.029)".into());
        }
        if self.molar_mass > 1.0 {
            return Some(format!("the molar mass is {} kg/mol; it is in kg/mol, not g/mol (air: 0.029)", self.molar_mass));
        }
        if !pos(self.specific_heat) || !pos(self.viscosity) || !pos(self.diffusion_volume) {
            return Some("the specific heat, viscosity and diffusion volume must be above zero".into());
        }
        if let Some([lo, hi]) = self.flammability {
            if !(lo > 0.0 && hi > lo && hi <= 1.0) {
                return Some("the flammability limits are volume fractions with 0 < lower < upper ≤ 1 (methane: 0.05 and 0.15)".into());
            }
        }
        None
    }
}

/// A gas of the built-in library.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LibraryGas {
    /// The name in case files and commands ("co2").
    pub id: &'static str,
    /// Plain name ("Carbon dioxide").
    pub name: &'static str,
    /// Chemical formula ("CO2"), used in field names.
    pub formula: &'static str,
    /// Other names it is found by.
    pub aliases: &'static [&'static str],
    pub properties: GasProperties,
}

#[allow(clippy::too_many_arguments)]
const fn gas(
    id: &'static str,
    name: &'static str,
    formula: &'static str,
    aliases: &'static [&'static str],
    molar_mass: f64,
    specific_heat: f64,
    viscosity: f64,
    diffusion_volume: f64,
    flammability: Option<[f64; 2]>,
) -> LibraryGas {
    LibraryGas { id, name, formula, aliases, properties: GasProperties { molar_mass, specific_heat, viscosity, diffusion_volume, flammability } }
}

/// The built-in gases.
///
/// Sources:
/// * molar masses from the IUPAC standard atomic weights (dry air: ISO 2533, 28.9647 g/mol);
/// * specific heat and viscosity at 300 K and 1 atm: Incropera & DeWitt, *Fundamentals of Heat
///   and Mass Transfer*, Table A.4 (air, N₂, O₂, CO₂, CO, H₂, He, NH₃); for CH₄, C₃H₈ and water
///   vapour the ideal-gas c_p of Poling, Prausnitz & O'Connell (2001), Appendix A, and the
///   low-density viscosity of the CRC Handbook of Chemistry and Physics ("Viscosity of gases"),
///   rounded;
/// * diffusion volumes: Fuller, Ensley & Giddings (1969), J. Phys. Chem. 73, 3679–3685, as
///   tabulated by Poling et al. (2001), Table 11-1 (molecules: He 2.67, H₂ 6.12, N₂ 18.5,
///   O₂ 16.3, air 19.7, CO 18.0, CO₂ 26.9, NH₃ 20.7, H₂O 13.1; atoms: C 15.9, H 2.31);
/// * flammability limits in air at room temperature and 1 atm: NFPA, *Fire Protection Guide to
///   Hazardous Materials*, 13th ed. (H₂ 4.0–75 %, CH₄ 5.0–15 %, C₃H₈ 2.1–9.5 %, CO 12.5–74 %), and Zabetakis
///   (1965), *Flammability characteristics of combustible gases and vapors*, U.S. Bureau of
///   Mines Bulletin 627 (NH₃ 15–28 %).
pub const LIBRARY: [LibraryGas; 11] = [
    gas("air", "Air", "Air", &["dry air"], 0.028_964_7, 1007.0, 1.846e-5, 19.7, None),
    gas("n2", "Nitrogen", "N2", &["nitrogen", "n₂"], 0.028_013_4, 1041.0, 1.782e-5, 18.5, None),
    gas("o2", "Oxygen", "O2", &["oxygen", "o₂"], 0.031_998_8, 920.0, 2.072e-5, 16.3, None),
    gas("co2", "Carbon dioxide", "CO2", &["carbon dioxide", "co₂"], 0.044_009_5, 851.0, 1.49e-5, 26.9, None),
    gas("h2", "Hydrogen", "H2", &["hydrogen", "h₂"], 0.002_015_88, 14_310.0, 8.96e-6, 6.12, Some([0.04, 0.75])),
    gas("he", "Helium", "He", &["helium"], 0.004_002_602, 5193.0, 1.99e-5, 2.67, None),
    gas("ch4", "Methane", "CH4", &["methane", "natural gas", "ch₄"], 0.016_042_5, 2226.0, 1.11e-5, 15.9 + 4.0 * 2.31, Some([0.05, 0.15])),
    gas("nh3", "Ammonia", "NH3", &["ammonia", "nh₃"], 0.017_030_5, 2158.0, 1.015e-5, 20.7, Some([0.15, 0.28])),
    gas("h2o", "Water vapour", "H2O", &["water vapour", "water vapor", "steam", "h₂o"], 0.018_015_28, 1865.0, 9.9e-6, 13.1, None),
    gas("c3h8", "Propane", "C3H8", &["propane", "lpg"], 0.044_095_6, 1669.0, 8.2e-6, 3.0 * 15.9 + 8.0 * 2.31, Some([0.021, 0.095])),
    gas("co", "Carbon monoxide", "CO", &["carbon monoxide"], 0.028_010_1, 1043.0, 1.75e-5, 18.0, Some([0.125, 0.74])),
];

/// A gas of the library by id, name, formula or alias (case does not matter).
pub fn library_gas(name: &str) -> Option<&'static LibraryGas> {
    let n = name.trim().to_lowercase();
    LIBRARY.iter().find(|g| g.id == n || g.name.to_lowercase() == n || g.formula.to_lowercase() == n || g.aliases.contains(&n.as_str()))
}

/// Binary diffusion coefficient of two gases, m²/s, at temperature `t` K and pressure `p` Pa,
/// from the correlation of Fuller, Schettler & Giddings (1966) with the diffusion volumes of
/// Fuller, Ensley & Giddings (1969), as in Poling, Prausnitz & O'Connell (2001), eq. (11-4.4):
///
/// ```text
/// D_AB = 0.00143 T^1.75 / (P M_AB^½ [(Σv)_A^⅓ + (Σv)_B^⅓]²)   [cm²/s; T in K, P in bar]
/// M_AB = 2 / (1/M_A + 1/M_B)                                 [g/mol]
/// ```
///
/// About 5 % from measurements for simple gases (Poling et al., Table 11-2).
pub fn fuller_diffusivity(a: &GasProperties, b: &GasProperties, t: f64, p: f64) -> f64 {
    let m_ab = 2.0 / (1.0 / (1000.0 * a.molar_mass) + 1.0 / (1000.0 * b.molar_mass));
    let sv = a.diffusion_volume.cbrt() + b.diffusion_volume.cbrt();
    let bar = p / 1e5;
    1e-4 * 0.00143 * t.powf(1.75) / (bar * m_ab.sqrt() * sv * sv)
}

/// Mixture molar mass 1 / Σ (Y_k / M_k), kg/mol, from mass fractions `y` of gases with molar
/// masses `m` (both in the same order; they should sum to one).
pub fn mixture_molar_mass(y: &[f64], m: &[f64]) -> f64 {
    1.0 / y.iter().zip(m).map(|(y, m)| y.max(0.0) / m).sum::<f64>().max(1e-300)
}

/// Mole fractions X_k = Y_k M / M_k from mass fractions.
pub fn mole_fractions(y: &[f64], m: &[f64]) -> Vec<f64> {
    let mm = mixture_molar_mass(y, m);
    y.iter().zip(m).map(|(y, m)| y.max(0.0) * mm / m).collect()
}

/// Mass fractions from mole fractions: Y_k = X_k M_k / Σ X_j M_j.
pub fn mass_fractions(x: &[f64], m: &[f64]) -> Vec<f64> {
    let s: f64 = x.iter().zip(m).map(|(x, m)| x * m).sum();
    x.iter().zip(m).map(|(x, m)| x * m / s).collect()
}

/// Density of an ideal-gas mixture of molar mass `molar_mass` (kg/mol) at pressure `p` (Pa)
/// and temperature `t` (K): ρ = p M / (R_u T), kg/m³.
pub fn ideal_gas_density(p: f64, molar_mass: f64, t: f64) -> f64 {
    p * molar_mass / (R_UNIVERSAL * t)
}

/// Viscosity of a gas mixture, Pa·s, by Wilke's rule (Wilke 1950, J. Chem. Phys. 18, 517;
/// Bird, Stewart & Lightfoot 2002, eqs. 1.4-15 and 1.4-16):
///
/// ```text
/// μ = Σ_i X_i μ_i / Σ_j X_j Φ_ij,  Φ_ij = [1 + (μ_i/μ_j)^½ (M_j/M_i)^¼]² / [8 (1 + M_i/M_j)]^½
/// ```
///
/// `x` are mole fractions, `mu` the viscosities of the pure gases and `m` their molar masses.
pub fn wilke_viscosity(x: &[f64], mu: &[f64], m: &[f64]) -> f64 {
    let n = x.len();
    let mut total = 0.0;
    for i in 0..n {
        if x[i] <= 0.0 {
            continue;
        }
        let mut den = 0.0;
        for j in 0..n {
            let a = 1.0 + (mu[i] / mu[j]).sqrt() * (m[j] / m[i]).powf(0.25);
            let phi = a * a / (8.0 * (1.0 + m[i] / m[j])).sqrt();
            den += x[j].max(0.0) * phi;
        }
        total += x[i] * mu[i] / den;
    }
    total
}

/// Fraction of the lower flammability limit of a mixture of flammable gases in air, by Le
/// Chatelier's rule: Σ X_i / LFL_i (one or more: flammable as far as the lean limit goes;
/// Le Chatelier 1891, in Zabetakis 1965, Bulletin 627). `fuel` holds (mole fraction, limits)
/// of each flammable gas.
pub fn fraction_of_lfl(fuel: &[(f64, [f64; 2])]) -> f64 {
    fuel.iter().map(|(x, l)| x.max(0.0) / l[0]).sum()
}

/// Whether a mixture lies between its flammability limits by Le Chatelier's rule: at or above
/// the lower limit (Σ X_i/LFL_i ≥ 1) and at or below the upper one (Σ X_i/UFL_i ≤ 1), where
/// the X_i are the mole fractions of the flammable gases in the mixture.
pub fn flammable(fuel: &[(f64, [f64; 2])]) -> bool {
    !fuel.is_empty() && fraction_of_lfl(fuel) >= 1.0 && fuel.iter().map(|(x, l)| x.max(0.0) / l[1]).sum::<f64>() <= 1.0
}

/// How the density varies in the pressure-based solver ("Equation of state" of a segregated
/// solver: "Constant density", "Boussinesq" or "Ideal gas" at low Mach number in STAR-CCM+;
/// "boussinesq" or "incompressible-ideal-gas" density in Fluent).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum DensityModel {
    /// The material's density everywhere. Heat with buoyancy, or a scalar with an expansion
    /// coefficient, still makes warm or light fluid rise (Boussinesq), as they say.
    #[default]
    Constant,
    /// Constant density except in the gravity term (Boussinesq): warm fluid (β = 1/T for a
    /// gas) and light gases (from their molar masses) rise, heavy ones sink. Accurate while the
    /// density differs by less than about 10 % from the surroundings.
    Boussinesq,
    /// The density of an ideal-gas mixture at a fixed reference pressure, ρ = p_ref M / (R_u T),
    /// from the temperature and the composition in every cell (low Mach number: the flow's
    /// own pressure changes leave the density alone). For gas releases, hot plumes and light
    /// or heavy gases; any density ratio.
    IdealGas {
        /// Absolute thermodynamic pressure, Pa (101 325 at sea level).
        #[serde(default = "DensityModel::standard_pressure")]
        reference_pressure: f64,
    },
    /// A liquid's density as a polynomial of the temperature, ρ = a₀ + a₁ T + a₂ T² + …
    /// (kg/m³, T in K): water and other liquids heated by tens of kelvin.
    Polynomial { coefficients: Vec<f64> },
}

impl DensityModel {
    fn standard_pressure() -> f64 {
        STANDARD_PRESSURE
    }

    /// An ideal gas at sea-level pressure.
    pub fn ideal_gas() -> DensityModel {
        DensityModel::IdealGas { reference_pressure: STANDARD_PRESSURE }
    }

    pub fn is_constant(&self) -> bool {
        matches!(self, DensityModel::Constant)
    }

    /// Whether the density changes in the flow (not only in the gravity term).
    pub fn is_variable(&self) -> bool {
        matches!(self, DensityModel::IdealGas { .. } | DensityModel::Polynomial { .. })
    }

    /// The name in case files and commands.
    pub fn id(&self) -> &'static str {
        match self {
            DensityModel::Constant => "constant",
            DensityModel::Boussinesq => "boussinesq",
            DensityModel::IdealGas { .. } => "ideal_gas",
            DensityModel::Polynomial { .. } => "polynomial",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            DensityModel::Constant => "Constant",
            DensityModel::Boussinesq => "Boussinesq (small density differences)",
            DensityModel::IdealGas { .. } => "Variable: ideal-gas mixture (low Mach)",
            DensityModel::Polynomial { .. } => "Variable: polynomial of temperature (liquids)",
        }
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        match self {
            DensityModel::IdealGas { reference_pressure } if !(reference_pressure.is_finite() && *reference_pressure > 0.0) => {
                Some("the reference pressure is absolute and must be above zero (101 325 Pa at sea level)".into())
            }
            DensityModel::Polynomial { coefficients } if coefficients.is_empty() || coefficients.iter().any(|c| !c.is_finite()) => {
                Some("give the density polynomial at least one coefficient (a₀ in kg/m³)".into())
            }
            _ => None,
        }
    }

    /// Density of the polynomial at `t` K.
    pub fn polynomial(coefficients: &[f64], t: f64) -> f64 {
        coefficients.iter().rev().fold(0.0, |acc, c| acc * t + c)
    }
}

/// One gas of a mixture besides the carrier.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Component {
    /// The gas: a library gas ("CO2", "hydrogen", "nh3", …) or a name of your own with
    /// `properties`.
    pub gas: String,
    /// Mass fraction everywhere at the start, and what inlets and backflow at outlets bring in
    /// unless they give their own (0: none of this gas in the surroundings).
    #[serde(default)]
    pub initial: f64,
    /// Molecular diffusivity in the carrier gas, m²/s. Automatic: Fuller's correlation at the
    /// reference temperature and pressure.
    #[serde(default = "Component::unknown_diffusivity")]
    pub diffusivity: Resolved<f64>,
    /// Properties of a gas that is not in the library (None: the library's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub properties: Option<GasProperties>,
}

impl Component {
    fn unknown_diffusivity() -> Resolved<f64> {
        Resolved::auto(0.0, "species.diffusivity", "not worked out yet", vec![])
    }

    /// A library gas, starting at zero.
    pub fn of(gas: &str) -> Component {
        Component { gas: gas.into(), initial: 0.0, diffusivity: Component::unknown_diffusivity(), properties: None }
    }

    /// Its properties: its own, or the library's.
    pub fn props(&self) -> Option<GasProperties> {
        self.properties.or_else(|| library_gas(&self.gas).map(|g| g.properties))
    }

    /// Short name for fields and reports: the library formula ("CO2"), or the given name.
    pub fn label(&self) -> String {
        match (self.properties, library_gas(&self.gas)) {
            (None, Some(g)) => g.formula.to_string(),
            _ => self.gas.clone(),
        }
    }

    /// Whether `name` means this gas (its name, or the library gas it is).
    pub fn is(&self, name: &str) -> bool {
        if self.gas.eq_ignore_ascii_case(name.trim()) {
            return true;
        }
        match (library_gas(&self.gas), library_gas(name)) {
            (Some(a), Some(b)) => self.properties.is_none() && a.id == b.id,
            _ => false,
        }
    }
}

/// A volume inside the domain that releases a gas ("Mass source" in a volume: a leak modelled
/// as a cloud, a vent inside a module, a fire's smoke).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ReleaseZone {
    pub name: String,
    /// The gas released (one of the mixture's components).
    pub gas: String,
    /// Mass released per second, kg/s, spread evenly over the zone's cells.
    pub mass_flow: f64,
    pub shape: ZoneShape,
    /// When the release starts, s.
    #[serde(default)]
    pub start: f64,
    /// How long it lasts, s (None: it goes on to the end of the run). A release that stops is a
    /// puff, which needs a transient run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub duration: Option<f64>,
}

impl ReleaseZone {
    /// Whether the zone releases at time `t` s.
    pub fn active(&self, t: f64) -> bool {
        t >= self.start && self.duration.is_none_or(|d| t < self.start + d)
    }

    /// Whether point `x` is inside the zone.
    pub fn contains(&self, x: [f64; 3]) -> bool {
        self.shape.contains(x)
    }

    /// The zone's volume, m³.
    pub fn volume(&self) -> f64 {
        self.shape.volume()
    }

    /// A length across the zone, m: the smallest side of its bounding box.
    pub fn size(&self) -> f64 {
        let (min, max) = self.shape.bounds();
        (0..3).map(|a| max[a] - min[a]).fold(f64::INFINITY, f64::min)
    }
}

impl crate::objects::Named for ReleaseZone {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, n: String) {
        self.name = n;
    }
}

/// Several gases mixing: the carrier gas and the others, each with a transport equation for
/// its mass fraction, and the reactions between them if any.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Species {
    /// The gas that fills what the others leave, mass fraction 1 − Σ Y (air by default).
    #[serde(default = "Species::default_carrier")]
    pub carrier: String,
    /// Properties of a carrier that is not in the library.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carrier_properties: Option<GasProperties>,
    /// The other gases.
    #[serde(default)]
    pub components: Vec<Component>,
    /// Turbulent Schmidt number Sc_t: the turbulent diffusivity is ν_t / Sc_t (0.7).
    #[serde(default = "Species::default_schmidt_t")]
    pub turbulent_schmidt: f64,
    /// Gas released inside the domain.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub releases: Vec<ReleaseZone>,
    /// Chemical reactions between the gases ([`crate::combustion`]; None: they only mix).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reactions: Option<crate::combustion::Reactions>,
    /// Mixture-averaged transport ([`crate::properties::mixture`]): the mixture's viscosity,
    /// conductivity and specific heat from its gases at the local temperature and composition
    /// (Wilke, Mathur–Saxena, NASA polynomials), every gas's diffusivity by the chosen model,
    /// and the enthalpy the gases carry as they diffuse. None: each gas keeps its constant
    /// diffusivity and the material its conductivity and specific heat.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub transport: Option<crate::properties::MixtureTransport>,
}

impl Default for Species {
    fn default() -> Self {
        Species { carrier: Species::default_carrier(), carrier_properties: None, components: vec![], turbulent_schmidt: SCHMIDT_T, releases: vec![], reactions: None, transport: None }
    }
}

impl Species {
    fn default_carrier() -> String {
        "air".into()
    }

    fn default_schmidt_t() -> f64 {
        SCHMIDT_T
    }

    /// `gases` in air.
    pub fn in_air(gases: &[&str]) -> Species {
        Species { components: gases.iter().map(|g| Component::of(g)).collect(), ..Species::default() }
    }

    /// The carrier's properties.
    pub fn carrier_props(&self) -> Option<GasProperties> {
        self.carrier_properties.or_else(|| library_gas(&self.carrier).map(|g| g.properties))
    }

    /// The component that `name` means.
    pub fn component(&self, name: &str) -> Option<&Component> {
        self.components.iter().find(|c| c.is(name))
    }

    /// Bring the automatic diffusivities up to date for temperature `t` K and pressure `p` Pa.
    pub fn refresh(&mut self, t: f64, p: f64) {
        let carrier = self.carrier_props();
        let cname = self.carrier.clone();
        for c in self.components.iter_mut() {
            let (Some(a), Some(b)) = (c.props(), carrier) else {
                continue;
            };
            let d = fuller_diffusivity(&a, &b, t, p);
            c.diffusivity.refresh(Resolved::auto(
                sig4(d),
                "species.diffusivity",
                "Fuller's correlation (Fuller, Schettler & Giddings 1966; Poling et al. 2001, eq. 11-4.4): D = 0.00143 T^1.75 / (p M_AB^½ [(Σv)_A^⅓ + (Σv)_B^⅓]²)",
                vec![Input::new("gas", c.label()), Input::new("in", cname.clone()), Input::new("temperature T", format!("{t} K")), Input::new("pressure p", format!("{p} Pa"))],
            ));
        }
    }

    /// The molar masses of the components and then the carrier, kg/mol (None when one is not
    /// known).
    pub fn molar_masses(&self) -> Option<Vec<f64>> {
        let mut v: Vec<f64> = self.components.iter().map(|c| c.props().map(|p| p.molar_mass)).collect::<Option<_>>()?;
        v.push(self.carrier_props()?.molar_mass);
        Some(v)
    }

    /// Molar mass of the mixture with mass fractions `y` of the components (the carrier takes
    /// the rest), kg/mol.
    pub fn molar_mass(&self, y: &[f64]) -> Option<f64> {
        let m = self.molar_masses()?;
        let mut all: Vec<f64> = y.to_vec();
        all.push((1.0 - y.iter().sum::<f64>()).max(0.0));
        Some(mixture_molar_mass(&all, &m))
    }

    /// The components' expansion coefficients for Boussinesq buoyancy, ρ/ρ_ref − 1 ≈ −Σ β_k
    /// (Y_k − Y_k,ref) with the composition `y_ref` of the surroundings: β_k = M_ref (1/M_k −
    /// 1/M_carrier), from ρ ∝ M at fixed pressure and temperature (light gases have β > 0 and
    /// rise).
    pub fn expansion(&self, y_ref: &[f64]) -> Option<Vec<f64>> {
        let m = self.molar_masses()?;
        let mc = *m.last()?;
        let m_ref = self.molar_mass(y_ref)?;
        Some(self.components.iter().enumerate().map(|(k, _)| m_ref * (1.0 / m[k] - 1.0 / mc)).collect())
    }

    /// What is wrong with the mixture, if anything.
    pub fn problem(&self) -> Option<String> {
        match self.carrier_props() {
            None => return Some(format!("the carrier gas \"{}\" is not in the library: give its properties, or use air, nitrogen, …", self.carrier)),
            Some(p) => {
                if let Some(e) = p.problem() {
                    return Some(format!("carrier gas \"{}\": {e}", self.carrier));
                }
            }
        }
        if !(self.turbulent_schmidt.is_finite() && self.turbulent_schmidt > 0.0) {
            return Some("the turbulent Schmidt number must be above zero (0.7 is usual)".into());
        }
        let mut seen: Vec<String> = vec![];
        for c in &self.components {
            match c.props() {
                None => {
                    return Some(format!("gas \"{}\" is not in the library ({}): give its properties", c.gas, LIBRARY.iter().map(|g| g.formula).collect::<Vec<_>>().join(", ")))
                }
                Some(p) => {
                    if let Some(e) = p.problem() {
                        return Some(format!("gas \"{}\": {e}", c.gas));
                    }
                }
            }
            if c.is(&self.carrier) {
                return Some(format!("gas \"{}\" is the carrier gas; the carrier takes what the others leave, so it needs no equation of its own", c.gas));
            }
            if !(0.0..=1.0).contains(&c.initial) {
                return Some(format!("gas \"{}\": the starting mass fraction must be between 0 and 1", c.gas));
            }
            if !(c.diffusivity.value.is_finite() && c.diffusivity.value >= 0.0) {
                return Some(format!("gas \"{}\": the diffusivity must be zero or more (m²/s)", c.gas));
            }
            let l = c.label().to_lowercase();
            if seen.contains(&l) {
                return Some(format!("gas \"{}\" is in the mixture twice", c.gas));
            }
            seen.push(l);
        }
        if self.components.iter().map(|c| c.initial).sum::<f64>() > 1.0 + 1e-12 {
            return Some("the starting mass fractions add up to more than 1".into());
        }
        for r in &self.releases {
            if self.component(&r.gas).is_none() {
                return Some(format!("release \"{}\" releases {}, which is not in the mixture: add it", r.name, r.gas));
            }
            if !(r.mass_flow.is_finite() && r.mass_flow >= 0.0) {
                return Some(format!("release \"{}\": the mass flow must be zero or more (kg/s)", r.name));
            }
            if !(r.volume() > 0.0 && r.volume().is_finite()) {
                return Some(format!("release \"{}\": the zone has no volume", r.name));
            }
            if r.duration.is_some_and(|d| !(d.is_finite() && d > 0.0)) || !r.start.is_finite() {
                return Some(format!("release \"{}\": the duration must be above zero (or none, for a release that goes on)", r.name));
            }
        }
        None
    }
}

/// The mass fraction of one gas at a boundary: what an inlet brings in, what comes back in
/// through an outlet, or the composition at a wall (an evaporating liquid surface).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SpeciesCondition {
    /// The gas (one of the physics' components).
    pub gas: String,
    /// Mass fraction, 0 to 1.
    pub mass_fraction: f64,
}

/// `x` to four significant digits.
fn sig4(x: f64) -> f64 {
    format!("{x:.3e}").parse().unwrap_or(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn props(id: &str) -> GasProperties {
        library_gas(id).unwrap().properties
    }

    #[test]
    fn library_finds_gases_by_any_name() {
        assert_eq!(library_gas("CO2").unwrap().id, "co2");
        assert_eq!(library_gas("Hydrogen").unwrap().id, "h2");
        assert_eq!(library_gas(" steam ").unwrap().id, "h2o");
        assert!(library_gas("unobtainium").is_none());
        for g in LIBRARY {
            assert!(g.properties.problem().is_none(), "{}", g.id);
        }
    }

    #[test]
    fn fuller_diffusivities_match_measured_ones() {
        let air = props("air");
        let at = |id: &str| fuller_diffusivity(&props(id), &air, 298.0, 101_325.0);
        // Incropera & DeWitt, Table A.8, at 298 K and 1 atm: CO2–air 0.16e-4, H2O–air 0.26e-4,
        // O2–air 0.21e-4 m²/s (about 5 % agreement is what the correlation gives)
        for (id, measured) in [("co2", 0.16e-4), ("h2o", 0.26e-4), ("o2", 0.21e-4)] {
            let d = at(id);
            assert!((d / measured - 1.0).abs() < 0.12, "{id}: {d:e} against {measured:e}");
        }
        // helium in air about 0.7 cm²/s
        assert!((at("he") / 0.69e-4 - 1.0).abs() < 0.1, "{:e}", at("he"));
        // D ∝ T^1.75 / p
        let d1 = fuller_diffusivity(&props("co2"), &air, 300.0, 1e5);
        let d2 = fuller_diffusivity(&props("co2"), &air, 600.0, 2e5);
        assert!((d2 / d1 - 2f64.powf(1.75) / 2.0).abs() < 1e-12);
    }

    #[test]
    fn mixture_relations() {
        // dry air from 23.2 % O2 and the rest N2 (by mass)
        let m = [props("o2").molar_mass, props("n2").molar_mass];
        let mm = mixture_molar_mass(&[0.232, 0.768], &m);
        assert!((mm - 0.02885).abs() < 1e-4, "{mm}");
        let x = mole_fractions(&[0.232, 0.768], &m);
        assert!((x[0] - 0.209).abs() < 2e-3 && (x.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        let y = mass_fractions(&x, &m);
        assert!((y[0] - 0.232).abs() < 1e-12);
        // air at 15 °C and 1 atm: 1.225 kg/m³
        assert!((ideal_gas_density(101_325.0, 0.028_964_7, 288.15) - 1.225).abs() < 1e-3);
        // a pure gas keeps its own viscosity; Wilke for H2 in N2 (BSL Example 1.4-2 style check):
        // a light gas raises the mixture viscosity less than its mole fraction suggests
        let mu = [props("h2").viscosity, props("n2").viscosity];
        let mh = [props("h2").molar_mass, props("n2").molar_mass];
        assert!((wilke_viscosity(&[1.0, 0.0], &mu, &mh) - mu[0]).abs() < 1e-18);
        let half = wilke_viscosity(&[0.5, 0.5], &mu, &mh);
        assert!(half > mu[0] && half < mu[1], "{half}");
        assert!(half > 0.5 * (mu[0] + mu[1]), "Wilke: the heavy gas dominates: {half}");
    }

    #[test]
    fn flammability_by_le_chatelier() {
        let ch4 = props("ch4").flammability.unwrap();
        assert!(!flammable(&[(0.04, ch4)]));
        assert!(flammable(&[(0.05, ch4)]));
        assert!(flammable(&[(0.10, ch4)]));
        assert!(!flammable(&[(0.16, ch4)]));
        // half the limit of each of two fuels: at the limit together
        let h2 = props("h2").flammability.unwrap();
        assert!((fraction_of_lfl(&[(0.025, ch4), (0.02, h2)]) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn boussinesq_expansion_from_molar_masses() {
        let s = Species::in_air(&["he", "co2"]);
        let b = s.expansion(&[0.0, 0.0]).unwrap();
        // helium: M_air/M_He − 1 = 6.24 (it rises), CO2: −0.34 (it sinks)
        assert!((b[0] - 6.236).abs() < 0.01, "{}", b[0]);
        assert!((b[1] + 0.342).abs() < 0.01, "{}", b[1]);
        assert!(s.problem().is_none());
        let mut bad = Species::in_air(&["air"]);
        assert!(bad.problem().unwrap().contains("carrier"));
        bad = Species::in_air(&["co2", "CO2"]);
        assert!(bad.problem().unwrap().contains("twice"));
        bad = Species::in_air(&["xenon-ish"]);
        assert!(bad.problem().unwrap().contains("library"));
    }

    #[test]
    fn species_read_with_defaults() {
        let s: Species = serde_json::from_str(r#"{"components": [{"gas": "co2"}]}"#).unwrap();
        assert_eq!(s.carrier, "air");
        assert_eq!(s.turbulent_schmidt, 0.7);
        let mut s = s;
        s.refresh(298.0, 101_325.0);
        let d = s.components[0].diffusivity.value;
        assert!(d > 1.4e-5 && d < 1.8e-5, "{d}");
        assert!(s.components[0].diffusivity.is_auto());
        let d: DensityModel = serde_json::from_str(r#"{"type": "ideal_gas"}"#).unwrap();
        assert_eq!(d, DensityModel::ideal_gas());
        assert!((DensityModel::polynomial(&[1000.0, -0.1, 0.001], 10.0) - 999.1).abs() < 1e-12);
    }
}
