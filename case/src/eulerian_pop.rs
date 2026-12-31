// SPDX-License-Identifier: AGPL-3.0-or-later
//! Second-round settings of the Eulerian two-fluid model ([`crate::eulerian`]): a **population
//! balance** of the dispersed phase (bubble or drop sizes that change by break-up and
//! coalescence; STAR-CCM+ "S-Gamma" and "Multiple Size Group (MUSIG)", Fluent "Population
//! Balance" with the discrete method), **heat between the phases** (a temperature per phase and
//! the Ranz–Marshall interphase heat transfer) and **gas that expands** (the dispersed gas an
//! ideal gas at the local pressure and temperature).
//!
//! The population balance is the discrete (size-class) one: the dispersed phase is split into
//! classes of bubble volume x_i, each with its volume fraction α_i, all sharing the dispersed
//! phase's velocity; break-up and coalescence move volume between classes with the fixed-pivot
//! scheme of Kumar & Ramkrishna (1996, *On the solution of population balance equations by
//! discretization – I. A fixed pivot technique*, Chem. Eng. Sci. 51(8), 1311–1332), which keeps
//! the number and the volume of bubbles exactly where a bubble formed between two classes is
//! shared out between them. The Sauter mean diameter d₃₂ = Σα_i / Σ(α_i/d_i) of each cell then
//! feeds every interphase force. The kernels are in the solver
//! (`fluidcraft_fv::eulerian::popbal`); here are the settings, with their published constants.
//!
//! Written from the papers cited, not from any CFD code.

use crate::resolved::Resolved;
use crate::units::In;
use serde::{Deserialize, Serialize};

/// Luo & Svendsen's (1996, *Theoretical model for drop and bubble breakup in turbulent
/// dispersions*, AIChE J. 42(5), 1225–1233) pre-factor of the break-up rate, 0.923.
pub const LUO_SVENDSEN_COEFFICIENT: f64 = 0.923;
/// … and their constant β = 2.0 in the eddy-energy criterion.
pub const LUO_SVENDSEN_BETA: f64 = 2.0;
/// Prince & Blanch's (1990, *Bubble coalescence and break-up in air-sparged bubble columns*,
/// AIChE J. 36(10), 1485–1499) initial liquid film thickness at the start of the drainage, m.
pub const PRINCE_BLANCH_INITIAL_FILM: f64 = 1e-4;
/// … and the film thickness at which it ruptures, m.
pub const PRINCE_BLANCH_FINAL_FILM: f64 = 1e-8;
/// The classes of the default population balance.
pub const DEFAULT_CLASSES: usize = 10;
/// Fewest and most size classes.
pub const CLASSES_RANGE: (usize, usize) = (2, 40);
/// Prandtl number a gas's conductivity is taken at when the gas library has no conductivity:
/// k = μ c_p / Pr with Pr = 0.71 (Incropera & DeWitt: air and most simple gases 0.7 to 0.72).
pub const GAS_PRANDTL: f64 = 0.71;

/// How a bubble or drop breaks up.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Breakup {
    /// No break-up.
    None,
    /// By collisions with turbulent eddies of about its own size (Luo & Svendsen 1996): the rate
    /// and the daughter-size distribution follow from the eddy energy needed to stretch the
    /// surface; binary break-up.
    LuoSvendsen {
        /// The rate's pre-factor (0.923).
        #[serde(default = "Breakup::coefficient_default")]
        coefficient: f64,
        /// β in the exponent (2.0).
        #[serde(default = "Breakup::beta_default")]
        beta: f64,
    },
    /// A kernel for checking the scheme against exact solutions, not for flows: every bubble
    /// breaks at the same frequency whatever its size and turbulence, into two daughters whose
    /// volume fractions f and 1 − f are uniformly distributed over (0, 1). The moments of the
    /// sizes then follow in closed form (Ziff & McGrady 1985; McCoy & Madras 2003): the number
    /// of bubbles grows as exp(γt), the volume stays, the k-th moment of the volumes changes as
    /// exp(−γ t (k − 1)/(k + 1)). It needs no dissipation rate.
    Constant {
        /// Breaks per bubble per second, 1/s.
        frequency: f64,
    },
}

impl Breakup {
    fn coefficient_default() -> f64 {
        LUO_SVENDSEN_COEFFICIENT
    }
    fn beta_default() -> f64 {
        LUO_SVENDSEN_BETA
    }
    /// Luo & Svendsen with their published constants.
    pub fn luo_svendsen() -> Breakup {
        Breakup::LuoSvendsen { coefficient: LUO_SVENDSEN_COEFFICIENT, beta: LUO_SVENDSEN_BETA }
    }
    pub fn id(self) -> &'static str {
        match self {
            Breakup::None => "none",
            Breakup::LuoSvendsen { .. } => "luo_svendsen",
            Breakup::Constant { .. } => "constant",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Breakup::None => "no break-up",
            Breakup::LuoSvendsen { .. } => "turbulent break-up (Luo & Svendsen 1996)",
            Breakup::Constant { .. } => "break-up at a constant frequency into uniformly distributed daughters (a check against exact solutions)",
        }
    }
    /// Whether the rate depends on the turbulent dissipation rate.
    pub fn needs_dissipation(self) -> bool {
        matches!(self, Breakup::LuoSvendsen { .. })
    }
}

impl Default for Breakup {
    fn default() -> Self {
        Breakup::luo_svendsen()
    }
}

/// How two bubbles or drops coalesce.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Coalescence {
    /// No coalescence.
    None,
    /// Turbulent collisions with film drainage (Prince & Blanch 1990): the collision rate of
    /// eddy-driven bubbles times the chance that the liquid film between them drains in the time
    /// they stay in contact.
    PrinceBlanch {
        /// Film thickness at the start of the drainage, m (1e-4).
        #[serde(default = "Coalescence::h0_default")]
        initial_film: f64,
        /// Film thickness at which it ruptures, m (1e-8).
        #[serde(default = "Coalescence::hf_default")]
        final_film: f64,
        /// A factor on the whole rate (1: as published); the usual tuning knob.
        #[serde(default = "Coalescence::factor_default")]
        factor: f64,
    },
    /// A kernel for checking the scheme against exact solutions, not for flows: every pair of
    /// bubbles meets at the same rate coefficient whatever the sizes and the turbulence
    /// (Smoluchowski 1917). The number of bubbles then follows N = N₀/(1 + β N₀ t/2) and the
    /// volume stays; Scott (1968) gives the whole distribution. It needs no dissipation rate.
    Constant {
        /// The rate coefficient β of a pair per unit volume, m³/s.
        rate: f64,
    },
}

impl Coalescence {
    fn h0_default() -> f64 {
        PRINCE_BLANCH_INITIAL_FILM
    }
    fn hf_default() -> f64 {
        PRINCE_BLANCH_FINAL_FILM
    }
    fn factor_default() -> f64 {
        1.0
    }
    /// Prince & Blanch with their published film thicknesses.
    pub fn prince_blanch() -> Coalescence {
        Coalescence::PrinceBlanch { initial_film: PRINCE_BLANCH_INITIAL_FILM, final_film: PRINCE_BLANCH_FINAL_FILM, factor: 1.0 }
    }
    pub fn id(self) -> &'static str {
        match self {
            Coalescence::None => "none",
            Coalescence::PrinceBlanch { .. } => "prince_blanch",
            Coalescence::Constant { .. } => "constant",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Coalescence::None => "no coalescence",
            Coalescence::PrinceBlanch { .. } => "turbulent collisions with film drainage (Prince & Blanch 1990)",
            Coalescence::Constant { .. } => "coalescence at a constant rate (Smoluchowski's kernel, a check against exact solutions)",
        }
    }
    /// Whether the rate depends on the turbulent dissipation rate.
    pub fn needs_dissipation(self) -> bool {
        matches!(self, Coalescence::PrinceBlanch { .. })
    }
}

impl Default for Coalescence {
    fn default() -> Self {
        Coalescence::prince_blanch()
    }
}

/// The population balance of the dispersed phase: size classes with break-up and coalescence.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PopulationBalance {
    /// Number of size classes (10): their volumes grow by a constant ratio from the smallest to
    /// the largest.
    #[serde(default = "PopulationBalance::classes_default")]
    pub classes: usize,
    /// Diameter of the smallest class, m (automatic: a quarter of the phase's diameter).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub smallest: Option<f64>,
    /// Diameter of the largest class, m (automatic: four times the phase's diameter).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub largest: Option<f64>,
    /// Break-up (default: Luo & Svendsen).
    #[serde(default)]
    pub breakup: Breakup,
    /// Coalescence (default: Prince & Blanch).
    #[serde(default)]
    pub coalescence: Coalescence,
    /// A turbulent dissipation rate that holds at least everywhere, m²/s³ (0: only the
    /// turbulence model's; a laminar run then has no break-up or coalescence).
    #[serde(default, skip_serializing_if = "is_zero")]
    pub dissipation_floor: f64,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

impl Default for PopulationBalance {
    fn default() -> Self {
        PopulationBalance { classes: DEFAULT_CLASSES, smallest: None, largest: None, breakup: Breakup::default(), coalescence: Coalescence::default(), dissipation_floor: 0.0 }
    }
}

impl PopulationBalance {
    fn classes_default() -> usize {
        DEFAULT_CLASSES
    }

    /// Whether break-up or coalescence take their rate from the turbulent dissipation rate (the
    /// constant kernels of the code checks do not).
    pub fn needs_dissipation(&self) -> bool {
        self.breakup.needs_dissipation() || self.coalescence.needs_dissipation()
    }

    /// The smallest class's diameter for a phase of diameter `d`, with where it came from.
    pub fn d_min(&self, d: f64) -> Resolved<f64> {
        match self.smallest {
            Some(v) => Resolved::user(v),
            None => Resolved::auto(0.25 * d, "eulerian.population", "a quarter of the phase's diameter, so the classes reach well below the start size", vec![]),
        }
    }

    /// The largest class's diameter for a phase of diameter `d`.
    pub fn d_max(&self, d: f64) -> Resolved<f64> {
        match self.largest {
            Some(v) => Resolved::user(v),
            None => Resolved::auto(4.0 * d, "eulerian.population", "four times the phase's diameter, so the classes reach well above the start size", vec![]),
        }
    }

    /// The class diameters for a phase of diameter `d`, m: volumes in a geometric progression
    /// from the smallest to the largest.
    pub fn diameters(&self, d: f64) -> Vec<f64> {
        let (a, b) = (self.d_min(d).value, self.d_max(d).value);
        let n = self.classes.max(2);
        (0..n).map(|i| a * (b / a).powf(i as f64 / (n - 1) as f64)).collect()
    }

    /// What is wrong with it for a phase of diameter `d`, if anything.
    pub fn problem(&self, d: f64) -> Option<String> {
        if !(CLASSES_RANGE.0..=CLASSES_RANGE.1).contains(&self.classes) {
            return Some(format!("the population balance takes {} to {} size classes (10 is usual)", CLASSES_RANGE.0, CLASSES_RANGE.1));
        }
        let (a, b) = (self.d_min(d).value, self.d_max(d).value);
        if !(a.is_finite() && b.is_finite() && a > 0.0 && b > a) {
            return Some("the smallest class's diameter must be above zero and below the largest's (m)".into());
        }
        if !(a <= d && d <= b) {
            return Some(format!("the phase's diameter {d} must lie between the smallest ({a}) and the largest ({b}) size class", d = In(d, "m"), a = In(a, "m"), b = In(b, "m")));
        }
        if let Breakup::LuoSvendsen { coefficient, beta } = self.breakup {
            if !(coefficient.is_finite() && coefficient > 0.0 && beta.is_finite() && beta > 0.0) {
                return Some("Luo & Svendsen's coefficient (0.923) and β (2.0) must be above zero".into());
            }
        }
        if let Breakup::Constant { frequency } = self.breakup {
            if !(frequency.is_finite() && frequency >= 0.0) {
                return Some("the constant break-up frequency must be zero or more (1/s)".into());
            }
        }
        if let Coalescence::Constant { rate } = self.coalescence {
            if !(rate.is_finite() && rate >= 0.0) {
                return Some("the constant coalescence rate coefficient must be zero or more (m³/s)".into());
            }
        }
        if let Coalescence::PrinceBlanch { initial_film, final_film, factor } = self.coalescence {
            if !(initial_film.is_finite() && final_film.is_finite() && final_film > 0.0 && initial_film > final_film) {
                return Some("Prince & Blanch's film thicknesses must satisfy 0 < final < initial (1e-8 m and 1e-4 m)".into());
            }
            if !(factor.is_finite() && factor >= 0.0) {
                return Some("the coalescence factor must be zero or more (1: as published)".into());
            }
        }
        if !(self.dissipation_floor.is_finite() && self.dissipation_floor >= 0.0) {
            return Some("the dissipation-rate floor must be zero or more (m²/s³)".into());
        }
        None
    }
}

/// The heat transfer between the phases: the Nusselt number of the dispersed phase's drops,
/// bubbles or particles, h = Nu k_c / d.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum HeatTransfer {
    /// Ranz & Marshall (1952, *Evaporation from drops*, Chem. Eng. Prog. 48(3), 141–146 and
    /// 48(4), 173–180): Nu = 2 + 0.6 Re^½ Pr^⅓, with the particle Reynolds number of the slip.
    #[default]
    RanzMarshall,
    /// A given Nusselt number (2: a sphere in still fluid).
    Constant {
        /// Nu
        value: f64,
    },
}


impl HeatTransfer {
    pub fn id(self) -> &'static str {
        match self {
            HeatTransfer::RanzMarshall => "ranz_marshall",
            HeatTransfer::Constant { .. } => "constant",
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            HeatTransfer::RanzMarshall => "Ranz–Marshall",
            HeatTransfer::Constant { .. } => "constant Nusselt number",
        }
    }
    /// The Nusselt number at particle Reynolds number `re` and Prandtl number `pr`.
    pub fn nusselt(self, re: f64, pr: f64) -> f64 {
        match self {
            HeatTransfer::RanzMarshall => 2.0 + 0.6 * re.max(0.0).sqrt() * pr.max(0.0).cbrt(),
            HeatTransfer::Constant { value } => value,
        }
    }
    pub fn problem(self) -> Option<String> {
        match self {
            HeatTransfer::Constant { value } if !(value.is_finite() && value > 0.0) => Some("the Nusselt number must be above zero (2 for a sphere in still fluid)".into()),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_classes_grow_by_a_constant_volume_ratio_over_the_range() {
        let p = PopulationBalance::default();
        let d = p.diameters(4e-3);
        assert_eq!(d.len(), DEFAULT_CLASSES);
        assert!((d[0] - 1e-3).abs() < 1e-15 && (d[9] - 16e-3).abs() < 1e-12);
        let r: Vec<f64> = d.windows(2).map(|w| (w[1] / w[0]).powi(3)).collect();
        assert!(r.iter().all(|x| (x / r[0] - 1.0).abs() < 1e-12));
        assert!(p.problem(4e-3).is_none());
        assert!(PopulationBalance { smallest: Some(1e-2), ..Default::default() }.problem(4e-3).is_some());
    }

    #[test]
    fn ranz_marshall_tends_to_two_in_still_fluid() {
        assert_eq!(HeatTransfer::RanzMarshall.nusselt(0.0, 7.0), 2.0);
        let nu = HeatTransfer::RanzMarshall.nusselt(100.0, 7.0);
        assert!((nu - (2.0 + 0.6 * 10.0 * 7f64.cbrt())).abs() < 1e-12);
    }

    #[test]
    fn old_files_and_bare_models_load() {
        let p: PopulationBalance = serde_json::from_str("{}").unwrap();
        assert_eq!(p, PopulationBalance::default());
        let b: Breakup = serde_json::from_str("{\"type\": \"luo_svendsen\"}").unwrap();
        assert_eq!(b, Breakup::luo_svendsen());
    }
}
