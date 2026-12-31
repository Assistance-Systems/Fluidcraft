// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reacting flow: chemical reactions in a gas mixture ("Reacting" with "Species transport
//! with volumetric reactions" in STAR-CCM+ and Fluent), on top of the gas mixtures of
//! [`crate::species`].
//!
//! * Reactions are global, written as equations ("CH4 + 2 O2 => CO2 + 2 H2O"). Coefficients
//!   left out are worked out from the formulas so that C, H, O and N balance ("CH4 + O2 =>
//!   CO2 + H2O"); given ones are checked. The heat a reaction gives follows from the heats of
//!   formation ([`thermo`]): no table of heats of reaction.
//! * The library holds published global mechanisms ([`MECHANISMS`]): Westbrook & Dryer's one-
//!   and two-step methane and one-step propane rates (1981) and the one-step hydrogen rate of
//!   Marinov, Westbrook & Pitz (1996).
//! * How fast they go ([`RateModel`]): the laminar finite rate (Arrhenius, with the rate orders
//!   of each reaction), eddy dissipation (Magnussen & Hjertager 1977: mixing-limited, ε/k), or
//!   the slower of the two, which keeps cold mixtures from burning.
//! * Ignition zones: a box, ball or cylinder held hot for a while, where the gas burns at its
//!   finite rate whatever the rate model, to light the flame.
//! * The energy equation follows the mixture's enthalpy with its own specific heat c_p(T, Y)
//!   and gets the heat release; the temperature is kept within limits, and the run says where
//!   it had to be. Below an optional cut-off temperature the finite rates are zero.
//!
//! The rate laws themselves, element balances and the perfectly stirred reactor are in
//! [`kinetics`]; the thermodynamic data in [`thermo`].
//!
//! Written from the papers and textbooks cited at each item, not from any CFD or chemistry
//! code.

pub mod kinetics;
pub mod thermo;

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Change, Continuum, Setup, Turbulence, ZoneShape};
use crate::species::{Component, DensityModel, Species, SpeciesCondition};
use crate::thermal::Energy;
use crate::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::BTreeMap;
use std::fmt;

/// Joules in a (thermochemical) kilocalorie, for the activation energies of the papers.
pub const KCAL: f64 = 4184.0;
/// The temperature an ignition zone holds by default, K: hot enough that the global rates of
/// the library burn a stoichiometric mixture within milliseconds.
pub const IGNITION_TEMPERATURE: f64 = 1800.0;
/// The temperature limits of a reacting run by default, K.
pub const TEMPERATURE_LIMITS: [f64; 2] = [200.0, 4000.0];
/// The room temperature a reacting physics starts at when it brings the energy equation in, K.
pub const ROOM_TEMPERATURE: f64 = 293.15;

/// How fast the reactions go.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RateModel {
    /// Laminar finite rate: the Arrhenius rates at the cell's mean temperature and
    /// composition. For laminar flames, and for turbulent ones only on meshes that resolve the
    /// flame.
    #[default]
    FiniteRate,
    /// Eddy dissipation (Magnussen & Hjertager 1977): the reactants burn as fast as turbulence
    /// mixes them, A ρ ε/k times the scarcest reactant (or B times the products), whatever the
    /// temperature. For turbulent non-premixed flames; needs k and ε.
    EddyDissipation,
    /// The slower of the finite rate and eddy dissipation in each cell: mixing-limited in the
    /// flame, kinetics-limited where the gas is cold, so a cold mixture does not burn.
    FiniteRateEddyDissipation,
}

impl RateModel {
    pub const ALL: [RateModel; 3] = [RateModel::FiniteRate, RateModel::EddyDissipation, RateModel::FiniteRateEddyDissipation];

    /// The name in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            RateModel::FiniteRate => "finite_rate",
            RateModel::EddyDissipation => "eddy_dissipation",
            RateModel::FiniteRateEddyDissipation => "finite_rate_eddy_dissipation",
        }
    }

    /// The name to show.
    pub fn label(self) -> &'static str {
        match self {
            RateModel::FiniteRate => "Finite rate (Arrhenius)",
            RateModel::EddyDissipation => "Eddy dissipation (mixing-limited)",
            RateModel::FiniteRateEddyDissipation => "Finite rate / eddy dissipation (the slower)",
        }
    }

    /// The model of name `s` (its id or label, case does not matter).
    pub fn parse(s: &str) -> Option<RateModel> {
        let s = s.trim().to_lowercase();
        RateModel::ALL.into_iter().find(|m| m.id() == s || m.label().to_lowercase() == s)
    }

    /// Whether it needs the turbulence's k and ε.
    pub fn uses_turbulence(self) -> bool {
        self != RateModel::FiniteRate
    }

    /// Whether the Arrhenius rates take part.
    pub fn uses_kinetics(self) -> bool {
        self != RateModel::EddyDissipation
    }
}

impl fmt::Display for RateModel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.id())
    }
}

/// An Arrhenius rate constant, k = A T^b exp(−E/(R T)).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Arrhenius {
    /// Pre-exponential factor A in SI units with concentrations in mol/m³:
    /// (m³/mol)^(n − 1)/s per K^b, n the sum of the rate orders.
    pub pre_exponential: f64,
    /// Temperature exponent b.
    #[serde(default)]
    pub temperature_exponent: f64,
    /// Activation energy E, J/mol.
    pub activation_energy: f64,
}

impl Arrhenius {
    /// The rate constant at `t` K.
    pub fn k(&self, t: f64) -> f64 {
        let b = if self.temperature_exponent == 0.0 { 1.0 } else { t.powf(self.temperature_exponent) };
        self.pre_exponential * b * (-self.activation_energy / (crate::gas::R_UNIVERSAL * t)).exp()
    }

    /// From the units of combustion papers: A for concentrations in mol/cm³ and the rate in
    /// mol/(cm³·s), E in kcal/mol, with `order` the sum of the rate orders. In SI units A
    /// becomes A · 10^(6 (1 − n)).
    pub fn from_cgs(a: f64, b: f64, e_kcal: f64, order: f64) -> Arrhenius {
        Arrhenius { pre_exponential: a * 10f64.powf(6.0 * (1.0 - order)), temperature_exponent: b, activation_energy: e_kcal * KCAL }
    }

    fn problem(&self) -> Option<String> {
        if !(self.pre_exponential.is_finite() && self.pre_exponential >= 0.0) {
            return Some("the pre-exponential factor must be zero or more".into());
        }
        if !(self.activation_energy.is_finite() && self.temperature_exponent.is_finite()) {
            return Some("the activation energy and the temperature exponent must be numbers".into());
        }
        None
    }
}

/// The reverse rate of a reaction that goes both ways (CO₂ back to CO and O₂).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Reverse {
    pub rate: Arrhenius,
    /// Orders of the reverse rate in the gases' concentrations (by default the products'
    /// coefficients).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub orders: BTreeMap<String, f64>,
}

/// One global reaction.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Reaction {
    /// The equation, reactants "=>" products ("CH4 + 2 O2 => CO2 + 2 H2O"); coefficients
    /// left out are worked out so that the elements balance.
    pub equation: String,
    /// The forward rate constant.
    pub rate: Arrhenius,
    /// Orders of the rate in the gases' concentrations, {"CH4": 0.7, "O2": 0.8}; a gas may
    /// speed a reaction it is not part of (H₂O in CO's oxidation). By default the reactants'
    /// coefficients, as for an elementary reaction.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub orders: BTreeMap<String, f64>,
    /// The reverse rate, if the reaction goes both ways.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reverse: Option<Reverse>,
}

impl Reaction {
    /// A reaction with rate orders given as (gas, order).
    pub fn new(equation: &str, rate: Arrhenius, orders: &[(&str, f64)]) -> Reaction {
        Reaction { equation: equation.into(), rate, orders: orders.iter().map(|(g, n)| (g.to_string(), *n)).collect(), reverse: None }
    }

    /// The equation with every coefficient worked out: (library gas id, coefficient) of the
    /// reactants and of the products.
    pub fn stoichiometry(&self) -> Result<Stoichiometry, String> {
        balance(&self.equation)
    }

    /// The balanced equation in formulas, "CH4 + 2 O2 → CO2 + 2 H2O".
    pub fn balanced(&self) -> String {
        self.stoichiometry().map_or_else(|_| self.equation.clone(), |s| s.to_string())
    }

    /// What is wrong with the reaction, if anything.
    pub fn problem(&self) -> Option<String> {
        let st = match self.stoichiometry() {
            Ok(s) => s,
            Err(e) => return Some(e),
        };
        if let Some(p) = self.rate.problem() {
            return Some(p);
        }
        for (g, n) in self.orders.iter().chain(self.reverse.iter().flat_map(|r| r.orders.iter())) {
            if thermo::thermo(g).is_none() {
                return Some(format!("the rate order is given for \"{g}\", which has no thermodynamic data ({})", thermo_gases()));
            }
            if !n.is_finite() {
                return Some(format!("the rate order of {g} must be a number"));
            }
        }
        if let Some(r) = &self.reverse {
            if let Some(p) = r.rate.problem() {
                return Some(format!("reverse rate: {p}"));
            }
        }
        if st.reactants.is_empty() || st.products.is_empty() {
            return Some("a reaction needs reactants and products".into());
        }
        None
    }
}

/// A balanced equation: (library gas id, coefficient) of the reactants and of the products.
#[derive(Clone, Debug, PartialEq)]
pub struct Stoichiometry {
    pub reactants: Vec<(String, f64)>,
    pub products: Vec<(String, f64)>,
}

impl fmt::Display for Stoichiometry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let side = |v: &[(String, f64)]| {
            v.iter()
                .map(|(g, n)| {
                    let name = thermo::thermo(g).map_or_else(|| g.clone(), |t| t.formula());
                    if *n == 1.0 {
                        name
                    } else {
                        format!("{} {name}", thermo::trim(*n))
                    }
                })
                .collect::<Vec<_>>()
                .join(" + ")
        };
        write!(f, "{} → {}", side(&self.reactants), side(&self.products))
    }
}

/// The gases with thermodynamic data, for messages.
fn thermo_gases() -> String {
    thermo::THERMO.iter().map(|t| t.formula()).collect::<Vec<_>>().join(", ")
}

/// Parse one side of an equation: terms "2 O2", "O2", "1.5O2" joined by "+".
fn side(s: &str) -> Result<Vec<(String, Option<f64>)>, String> {
    let mut out = vec![];
    for term in s.split('+') {
        let t = term.trim();
        if t.is_empty() {
            return Err("an equation has a \"+\" with nothing on one side".into());
        }
        let digits = t.find(|ch: char| !(ch.is_ascii_digit() || ch == '.')).unwrap_or(t.len());
        let (num, gas) = t.split_at(digits);
        let gas = gas.trim();
        if gas.is_empty() {
            return Err(format!("\"{t}\" has a number but no gas"));
        }
        let coefficient = if num.is_empty() { None } else { Some(num.parse::<f64>().map_err(|_| format!("\"{num}\" is not a number"))?) };
        if coefficient.is_some_and(|c| !(c.is_finite() && c > 0.0)) {
            return Err(format!("the coefficient of {gas} must be above zero"));
        }
        let id = thermo::thermo(gas).map(|t| t.id.to_string()).ok_or_else(|| format!("\"{gas}\" has no thermodynamic data ({})", thermo_gases()))?;
        out.push((id, coefficient));
    }
    Ok(out)
}

/// Balance `equation`: parse it and work out the coefficients it leaves out from the element
/// balance of C, H, O and N (the first reactant's is 1 when none is given); check the ones it
/// gives.
pub fn balance(equation: &str) -> Result<Stoichiometry, String> {
    let arrows = ["<=>", "=>", "->", "→", "="];
    let (lhs, rhs) =
        arrows.iter().find_map(|a| equation.split_once(a)).ok_or_else(|| format!("\"{equation}\" has no arrow: write reactants => products (CH4 + 2 O2 => CO2 + 2 H2O)"))?;
    let mut terms: Vec<(String, Option<f64>, f64)> = vec![];
    for (s, sign) in [(lhs, -1.0), (rhs, 1.0)] {
        for (g, c) in side(s)? {
            if terms.iter().any(|(h, _, _)| *h == g) {
                return Err(format!("{} is in the equation twice", thermo::thermo(&g).map_or(g.clone(), |t| t.formula())));
            }
            terms.push((g, c, sign));
        }
    }
    if terms.iter().all(|t| t.1.is_none()) {
        terms[0].1 = Some(1.0);
    }
    let atoms = |g: &str| thermo::thermo(g).expect("parsed above").atoms;
    let unknown: Vec<usize> = (0..terms.len()).filter(|&i| terms[i].1.is_none()).collect();
    // the element balance Σ s ν a_e = 0 for the unknown ν: 4 rows, one column per unknown
    let mut rows: Vec<Vec<f64>> = (0..4)
        .map(|e| {
            let known: f64 = terms.iter().filter_map(|(g, c, s)| c.map(|c| s * c * atoms(g)[e])).sum();
            let mut row: Vec<f64> = unknown.iter().map(|&i| terms[i].2 * atoms(&terms[i].0)[e]).collect();
            row.push(-known);
            row
        })
        .collect();
    let x = if unknown.is_empty() { Some(vec![]) } else { solve_exact(&mut rows, unknown.len()) };
    let x = x.ok_or_else(|| format!("the coefficients of \"{equation}\" cannot be worked out from the elements alone: give them (CH4 + 2 O2 => CO2 + 2 H2O)"))?;
    for (k, &i) in unknown.iter().enumerate() {
        if x[k].is_nan() || x[k] <= 1e-12 {
            return Err(format!("\"{equation}\" does not balance with positive coefficients: check which gases are reactants and which products"));
        }
        terms[i].1 = Some(x[k]);
    }
    // the elements balance
    for e in 0..4 {
        let net: f64 = terms.iter().map(|(g, c, s)| s * c.unwrap_or(0.0) * atoms(g)[e]).sum();
        let scale: f64 = terms.iter().map(|(g, c, _)| c.unwrap_or(0.0) * atoms(g)[e]).sum::<f64>().max(1.0);
        if net.abs() > 1e-9 * scale {
            return Err(format!("\"{equation}\" does not balance: {} atoms of {} on the right against the left", thermo::trim(net), thermo::ELEMENTS[e]));
        }
    }
    let pick = |sign: f64| terms.iter().filter(|t| t.2 == sign).map(|(g, c, _)| (g.clone(), c.unwrap_or(0.0))).collect();
    Ok(Stoichiometry { reactants: pick(-1.0), products: pick(1.0) })
}

/// Solve the rows [A | b] (4 equations, `n` unknowns) when they fix the unknowns: Gauss–
/// Jordan elimination with partial pivoting; None when they do not (too few independent
/// rows) or contradict each other.
fn solve_exact(rows: &mut [Vec<f64>], n: usize) -> Option<Vec<f64>> {
    let mut pivots = vec![];
    let mut r = 0;
    for col in 0..n {
        let p = (r..rows.len()).max_by(|&a, &b| rows[a][col].abs().total_cmp(&rows[b][col].abs()))?;
        if rows[p][col].abs() < 1e-12 {
            return None;
        }
        rows.swap(r, p);
        let d = rows[r][col];
        rows[r].iter_mut().for_each(|v| *v /= d);
        for i in 0..rows.len() {
            if i != r {
                let f = rows[i][col];
                if f != 0.0 {
                    let pr = rows[r].clone();
                    rows[i].iter_mut().zip(&pr).for_each(|(v, p)| *v -= f * p);
                }
            }
        }
        pivots.push(r);
        r += 1;
    }
    // the rows left over must hold: 0 = 0
    if rows[r..].iter().any(|row| row[n].abs() > 1e-9) {
        return None;
    }
    Some(pivots.iter().map(|&i| rows[i][n]).collect())
}

/// The constants of eddy dissipation (Magnussen & Hjertager 1977: A = 4, B = 0.5).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct EddyDissipation {
    /// A: the rate is A ρ ε/k times the scarcest reactant's share.
    #[serde(default = "EddyDissipation::default_a")]
    pub a: f64,
    /// B: the products' term, which keeps a mixture from burning until hot products are there.
    #[serde(default = "EddyDissipation::default_b")]
    pub b: f64,
}

impl EddyDissipation {
    fn default_a() -> f64 {
        4.0
    }
    fn default_b() -> f64 {
        0.5
    }
}

impl Default for EddyDissipation {
    fn default() -> Self {
        EddyDissipation { a: 4.0, b: 0.5 }
    }
}

/// A zone held hot for a while to light the mixture ("ignition source", "patch" a high
/// temperature). The gas in it burns at its finite rate whatever the rate model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Ignition {
    pub name: String,
    pub shape: ZoneShape,
    /// The temperature it holds, K.
    #[serde(default = "Ignition::default_temperature")]
    pub temperature: f64,
    /// When it starts, s (transient runs).
    #[serde(default)]
    pub start: f64,
    /// How long it holds, s (transient runs).
    #[serde(default = "Ignition::default_duration")]
    pub duration: f64,
    /// How many iterations it holds in a steady run.
    #[serde(default = "Ignition::default_iterations")]
    pub iterations: usize,
}

impl Ignition {
    fn default_temperature() -> f64 {
        IGNITION_TEMPERATURE
    }
    fn default_duration() -> f64 {
        0.02
    }
    fn default_iterations() -> usize {
        30
    }

    /// An ignition zone of `shape` with the default temperature and times.
    pub fn new(name: &str, shape: ZoneShape) -> Ignition {
        Ignition { name: name.into(), shape, temperature: IGNITION_TEMPERATURE, start: 0.0, duration: Ignition::default_duration(), iterations: Ignition::default_iterations() }
    }

    /// Whether it holds at time `t` s of a transient run, or at iteration `iteration` of a
    /// steady one.
    pub fn active(&self, transient: bool, t: f64, iteration: usize) -> bool {
        if transient {
            t >= self.start && t < self.start + self.duration
        } else {
            iteration < self.iterations
        }
    }

    fn problem(&self) -> Option<String> {
        if let Some(p) = self.shape.problem() {
            return Some(p);
        }
        if !(self.temperature.is_finite() && self.temperature > 0.0) {
            return Some("the temperature is in kelvin and must be above zero (1800 K lights most mixtures)".into());
        }
        if !(self.start.is_finite() && self.duration.is_finite() && self.duration > 0.0) {
            return Some("the duration must be above zero".into());
        }
        None
    }
}

impl crate::objects::Named for Ignition {
    fn name(&self) -> &str {
        &self.name
    }
    fn set_name(&mut self, n: String) {
        self.name = n;
    }
}

/// Chemical reactions in a gas mixture.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Reactions {
    /// The library mechanism they came from ("methane_1step"), or "custom".
    #[serde(default = "Reactions::custom")]
    pub mechanism: String,
    pub reactions: Vec<Reaction>,
    /// How fast they go. Automatic: the finite rate for laminar flow, the slower of the finite
    /// rate and eddy dissipation with a RANS model that has k and ε.
    #[serde(default = "Reactions::unknown_rate")]
    pub rate: Resolved<RateModel>,
    #[serde(default)]
    pub eddy_dissipation: EddyDissipation,
    /// Below this temperature the finite rates are zero, K (None: no cut-off).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cutoff_temperature: Option<f64>,
    /// The lowest and highest temperature the run allows, K; the run notes where it had to
    /// keep the temperature within them.
    #[serde(default = "Reactions::default_limits")]
    pub temperature_limits: [f64; 2],
    /// Zones held hot for a while to light the mixture.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub ignition: Vec<Ignition>,
}

impl Reactions {
    fn custom() -> String {
        "custom".into()
    }
    fn unknown_rate() -> Resolved<RateModel> {
        Resolved::auto(RateModel::FiniteRate, "reactions.rate", "not worked out yet", vec![])
    }
    fn default_limits() -> [f64; 2] {
        TEMPERATURE_LIMITS
    }

    /// Reactions of your own, with the automatic rate model.
    pub fn of(reactions: Vec<Reaction>) -> Reactions {
        Reactions {
            mechanism: Reactions::custom(),
            reactions,
            rate: Reactions::unknown_rate(),
            eddy_dissipation: EddyDissipation::default(),
            cutoff_temperature: None,
            temperature_limits: TEMPERATURE_LIMITS,
            ignition: vec![],
        }
    }

    /// The automatic rate model for turbulence model `t`.
    pub fn auto_rate(t: Turbulence) -> Resolved<RateModel> {
        let inputs = vec![Input::new("turbulence", t.id())];
        if has_k_epsilon(t) {
            Resolved::auto(
                RateModel::FiniteRateEddyDissipation,
                "reactions.rate",
                "turbulent flow with k and ε: the slower of the finite rate and eddy dissipation (mixing-limited in the flame, no burning where the gas is cold)",
                inputs,
            )
        } else {
            Resolved::auto(RateModel::FiniteRate, "reactions.rate", "laminar flow, or a turbulence model without k and ε: the finite (Arrhenius) rate", inputs)
        }
    }

    /// Every gas that takes part, by library id, in the order they first appear.
    pub fn gases(&self) -> Vec<String> {
        let mut v: Vec<String> = vec![];
        for r in &self.reactions {
            let Ok(st) = r.stoichiometry() else { continue };
            for (g, _) in st.reactants.iter().chain(&st.products) {
                if !v.contains(g) {
                    v.push(g.clone());
                }
            }
            for g in r.orders.keys().chain(r.reverse.iter().flat_map(|x| x.orders.keys())) {
                if let Some(t) = thermo::thermo(g) {
                    if !v.iter().any(|h| h == t.id) {
                        v.push(t.id.to_string());
                    }
                }
            }
        }
        v
    }

    /// The fuel: the first reactant of the first reaction that is not oxygen.
    pub fn fuel(&self) -> Option<String> {
        let st = self.reactions.first()?.stoichiometry().ok()?;
        st.reactants.into_iter().map(|(g, _)| g).find(|g| g != "o2")
    }

    /// What is wrong with the settings, if anything (the mixture aside).
    pub fn problem(&self) -> Option<String> {
        if self.reactions.is_empty() {
            return Some("give at least one reaction, or pick a mechanism of the library (methane_1step, …)".into());
        }
        for (i, r) in self.reactions.iter().enumerate() {
            if let Some(p) = r.problem() {
                return Some(format!("reaction {} ({}): {p}", i + 1, r.equation));
            }
        }
        let [lo, hi] = self.temperature_limits;
        if !(lo.is_finite() && hi.is_finite() && lo > 0.0 && hi > lo) {
            return Some("the temperature limits are in kelvin, the lower above zero and below the upper (200 and 4000 K)".into());
        }
        if self.cutoff_temperature.is_some_and(|t| !(t.is_finite() && t >= 0.0)) {
            return Some("the cut-off temperature is in kelvin and must be zero or more".into());
        }
        let e = self.eddy_dissipation;
        if !(e.a.is_finite() && e.a > 0.0 && e.b.is_finite() && e.b > 0.0) {
            return Some("the eddy-dissipation constants A and B must be above zero (4 and 0.5)".into());
        }
        let mut seen: Vec<&str> = vec![];
        for z in &self.ignition {
            if let Some(p) = z.problem() {
                return Some(format!("ignition zone \"{}\": {p}", z.name));
            }
            if seen.contains(&z.name.as_str()) {
                return Some(format!("two ignition zones are called \"{}\"", z.name));
            }
            seen.push(&z.name);
        }
        None
    }
}

/// Whether turbulence model `t` gives the k and ε that eddy dissipation needs: the two-equation
/// RANS models (k-ε and k-ω families).
pub fn has_k_epsilon(t: Turbulence) -> bool {
    t.is_rans() && t != Turbulence::SpalartAllmaras
}

// ---------------------------------------------------------------------------------------------
// The library

/// A global mechanism of the library.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mechanism {
    pub id: &'static str,
    pub name: &'static str,
    /// The fuel's library id.
    pub fuel: &'static str,
    /// Where the rates come from.
    pub source: &'static str,
    /// What to know before using it.
    pub note: &'static str,
}

/// The global mechanisms of the library.
pub const MECHANISMS: [Mechanism; 4] = [
    Mechanism {
        id: "methane_1step",
        name: "Methane, one step",
        fuel: "ch4",
        source: "Westbrook & Dryer, Simplified reaction mechanisms for the oxidation of hydrocarbon fuels in flames, Combust. Sci. Technol. 27 (1981) 31–43, Table 2, set 3: A = 6.7e12 (cm, mol, s), E = 48.4 kcal/mol, [CH4]^0.7 [O2]^0.8",
        note: "CH4 + 2 O2 → CO2 + 2 H2O. Burning straight to CO2 and H2O, it overshoots the flame temperature by about 100 K near stoichiometric (no dissociation, no CO).",
    },
    Mechanism {
        id: "methane_2step",
        name: "Methane, two steps (with CO)",
        fuel: "ch4",
        source: "Westbrook & Dryer (1981), two-step mechanism: CH4 + 1.5 O2 → CO + 2 H2O with A = 10^13.2 (cm, mol, s), E = 48.4 kcal/mol, [CH4]^0.7 [O2]^0.8; CO + 0.5 O2 ⇌ CO2 with k_f = 10^14.6 exp(−40 kcal/mol/RT) [CO][H2O]^0.5[O2]^0.25 and k_r = 5e8 exp(−40 kcal/mol/RT) [CO2] (after Dryer & Glassman 1973)",
        note: "The CO–CO2 step goes both ways, which brings the burnt gas nearer equilibrium than one step and gives CO in the flame.",
    },
    Mechanism {
        id: "propane_1step",
        name: "Propane, one step",
        fuel: "c3h8",
        source: "Westbrook & Dryer (1981), one-step parameters as tabulated by Turns, An Introduction to Combustion, 3rd ed. (2012), Table 5.1: A = 8.6e11 (cm, mol, s), E = 30 kcal/mol, [C3H8]^0.1 [O2]^1.65",
        note: "C3H8 + 5 O2 → 3 CO2 + 4 H2O.",
    },
    Mechanism {
        id: "hydrogen_1step",
        name: "Hydrogen, one step",
        fuel: "h2",
        source: "Marinov, Westbrook & Pitz, Detailed and global chemical kinetics model for hydrogen, in Transport Phenomena in Combustion vol. 1, Taylor & Francis (1996): A = 1.8e13 (cm, mol, s), E = 35 kcal/mol, [H2]^1 [O2]^0.5",
        note: "H2 + 0.5 O2 → H2O. Hydrogen diffuses much faster than heat (Lewis number about 0.3), which a mixture-averaged diffusivity carries only in part.",
    },
];

/// The library mechanism of id `id`.
pub fn mechanism(id: &str) -> Option<&'static Mechanism> {
    let id = id.trim().to_lowercase();
    MECHANISMS.iter().find(|m| m.id == id)
}

/// The reactions of library mechanism `id`.
pub fn mechanism_reactions(id: &str) -> Option<Vec<Reaction>> {
    let m = mechanism(id)?;
    Some(match m.id {
        "methane_1step" => vec![Reaction::new("CH4 + 2 O2 => CO2 + 2 H2O", Arrhenius::from_cgs(6.7e12, 0.0, 48.4, 1.5), &[("CH4", 0.7), ("O2", 0.8)])],
        "methane_2step" => {
            let mut co = Reaction::new("CO + 0.5 O2 => CO2", Arrhenius::from_cgs(10f64.powf(14.6), 0.0, 40.0, 1.75), &[("CO", 1.0), ("H2O", 0.5), ("O2", 0.25)]);
            co.reverse = Some(Reverse { rate: Arrhenius::from_cgs(5e8, 0.0, 40.0, 1.0), orders: [("CO2".to_string(), 1.0)].into_iter().collect() });
            vec![Reaction::new("CH4 + 1.5 O2 => CO + 2 H2O", Arrhenius::from_cgs(10f64.powf(13.2), 0.0, 48.4, 1.5), &[("CH4", 0.7), ("O2", 0.8)]), co]
        }
        "propane_1step" => vec![Reaction::new("C3H8 + 5 O2 => 3 CO2 + 4 H2O", Arrhenius::from_cgs(8.6e11, 0.0, 30.0, 1.75), &[("C3H8", 0.1), ("O2", 1.65)])],
        "hydrogen_1step" => vec![Reaction::new("H2 + 0.5 O2 => H2O", Arrhenius::from_cgs(1.8e13, 0.0, 35.0, 1.5), &[("H2", 1.0), ("O2", 0.5)])],
        _ => return None,
    })
}

/// Reactions of library mechanism `id` with the automatic rate model.
pub fn preset(id: &str) -> Option<Reactions> {
    let m = mechanism(id)?;
    Some(Reactions { mechanism: m.id.into(), ..Reactions::of(mechanism_reactions(id)?) })
}

// ---------------------------------------------------------------------------------------------
// Dependency rules, checks and commands

/// The reactions of physics `c`, if it has any.
pub fn of(c: &Continuum) -> Option<&Reactions> {
    c.species.as_ref()?.reactions.as_ref()
}

/// The dependency rules of reactions: the energy equation comes on (at 20 °C), the density
/// becomes an ideal gas that follows the temperature and composition, and the rate model
/// follows the turbulence model. Returns what changed.
pub fn resolve(c: &mut Continuum) -> Vec<Change> {
    let mut out = vec![];
    let turbulence = c.turbulence;
    let Some(r) = c.species.as_mut().and_then(|s| s.reactions.as_mut()) else { return out };
    let auto = Reactions::auto_rate(turbulence);
    let before = r.rate.value;
    if r.rate.refresh(auto) && r.rate.value != before {
        out.push(Change {
            field: "reactions.rate".into(),
            value: r.rate.value.id().into(),
            reason: format!("the reaction rates follow the turbulence model ({})", turbulence.id()),
        });
    }
    if c.free_surface() || !c.equation_of_state.is_constant_density() {
        return out;
    }
    if c.energy.is_none() {
        c.energy = Some(Energy::at(ROOM_TEMPERATURE));
        out.push(Change {
            field: "energy".into(),
            value: format!("on, {}", In(ROOM_TEMPERATURE, "K")),
            reason: "reactions release heat, so the run solves for the temperature".into(),
        });
    }
    if matches!(c.density, DensityModel::Constant | DensityModel::Boussinesq) {
        c.density = DensityModel::ideal_gas();
        out.push(Change {
            field: "density".into(),
            value: "ideal_gas".into(),
            reason: "a flame heats the gas by some 2000 K and changes its composition: the density follows both".into(),
        });
    }
    out
}

/// The case check's findings on the reactions of physics `c`.
pub fn issues(s: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    let Some(sp) = c.species.as_ref() else { return v };
    let Some(r) = sp.reactions.as_ref() else { return v };
    let node = NodePath::new(&["physics", &c.name, "species", "reactions"]);
    if let Some(p) = r.problem() {
        v.push(Issue::error(node.clone(), p).rule("reactions.settings"));
        return v;
    }
    // every gas of the reactions in the mixture, none of them the carrier
    for g in r.gases() {
        let f = thermo::thermo(&g).map_or(g.clone(), |t| t.formula());
        if crate::species::library_gas(&sp.carrier).is_some_and(|l| l.id == g) {
            v.push(
                Issue::error(node.clone(), format!("{f} takes part in the reactions and is the carrier gas, which only fills what the others leave"))
                    .rule("reactions.carrier")
                    .hint("Make nitrogen the carrier and add the gas to the mixture."),
            );
        } else if sp.component(&g).is_none() {
            v.push(Issue::error(node.clone(), format!("{f} takes part in the reactions but is not a gas of the mixture")).rule("reactions.missing_gas").fix(
                format!("Add {f} to the mixture"),
                "species.add",
                json!({"physics": c.name, "component": {"gas": g}}),
            ));
        }
    }
    if sp.carrier.trim().eq_ignore_ascii_case("air") {
        v.push(
            Issue::warning(node.clone(), "the carrier gas is air, whose oxygen takes no part in the reactions; only the oxygen of the mixture's O2 burns")
                .rule("reactions.air_carrier")
                .fix("Use nitrogen and oxygen for the air", "reactions.preset", json!({"physics": c.name, "mechanism": r.mechanism})),
        );
    }
    for comp in &sp.components {
        if comp.properties.is_some() || thermo::thermo(&comp.gas).is_none() {
            v.push(Issue::info(node.clone(), format!("{} has no thermodynamic data: its enthalpy uses its constant specific heat", comp.label())).rule("reactions.constant_cp"));
        }
    }
    if c.free_surface() {
        v.push(Issue::error(node.clone(), "reactions run in a gas: this physics has a free surface").rule("reactions.free_surface"));
    }
    if !c.equation_of_state.is_constant_density() {
        v.push(
            Issue::error(node.clone(), "reactions run at low Mach number with the density model of the gas mixture; this physics is an ideal gas, whose density follows pressure and temperature, and the two do not combine yet")
                .rule("reactions.compressible")
                .fix("Set the density constant", "physics.set", json!({"name": c.name, "equation_of_state": {"type": "constant_density"}})),
        );
    }
    if matches!(c.density, DensityModel::Polynomial { .. }) {
        v.push(Issue::error(node.clone(), "a flame needs the ideal-gas density; the density polynomial is for liquids").rule("reactions.density").fix(
            "Use the ideal-gas density",
            "density.set",
            json!({"physics": c.name, "density": DensityModel::ideal_gas()}),
        ));
    }
    if r.rate.value.uses_turbulence() && !has_k_epsilon(c.turbulence) {
        v.push(
            Issue::error(node.clone(), format!("eddy dissipation needs the k and ε of a two-equation turbulence model; this physics is {}", c.turbulence.label()))
                .rule("reactions.edm_needs_turbulence")
                .fix("Use the finite rate", "reactions.rate", json!({"physics": c.name, "rate": "finite_rate"})),
        );
    }
    // something must light the mixture when the rates need heat or products to start
    let hot_inlet = s
        .regions
        .0
        .iter()
        .filter(|g| g.physics == c.name)
        .flat_map(|g| g.boundaries.0.iter())
        .any(|b| matches!(b.kind, BoundaryKind::Inlet { .. }) && matches!(b.thermal, Some(crate::thermal::ThermalBc::Temperature { value }) if value >= 1000.0));
    let hot_start = c.energy.as_ref().is_some_and(|e| e.initial_temperature >= 1000.0);
    if r.ignition.is_empty() && !hot_inlet && !hot_start {
        let why = match r.rate.value {
            RateModel::EddyDissipation => "eddy dissipation burns only where hot products already are (its B term)",
            _ => "the finite rates are next to nothing in cold gas",
        };
        v.push(
            Issue::warning(node.clone(), format!("nothing lights the mixture: {why}, and no ignition zone, hot inlet or hot start is set"))
                .rule("reactions.no_ignition")
                .hint("Add an ignition zone where the fuel meets the air (reactions.ignition)."),
        );
    }
    let open = s.regions.0.iter().filter(|g| g.physics == c.name).flat_map(|g| g.boundaries.0.iter()).any(|b| matches!(b.kind, BoundaryKind::Outlet { .. }));
    if !open {
        v.push(
            Issue::error(node.clone(), "a flame's hot gases expand and need a way out: no boundary of this physics is an outlet")
                .rule("reactions.no_opening")
                .hint("Make a boundary an outlet at 0 Pa."),
        );
    }
    v
}

/// Give physics `physics` reactions `reactions`, or remove them (None).
pub fn set(s: &mut Setup, physics: &str, reactions: Option<Reactions>) -> Result<NodePath, String> {
    if let Some(r) = &reactions {
        if let Some(p) = r.problem() {
            return Err(p);
        }
    }
    let c = physics_mut(s, physics)?;
    let sp = match (c.species.as_mut(), reactions.is_some()) {
        (Some(sp), _) => sp,
        (None, false) => return Ok(node(physics)),
        (None, true) => return Err(format!("physics \"{physics}\" has no gas mixture: pick a mechanism with reactions.preset, which brings its gases, or set the gases first")),
    };
    sp.reactions = reactions;
    c.provenance.touch();
    Ok(node(physics))
}

/// Give physics `physics` the library mechanism `mechanism` with rate model `rate` (None:
/// automatic), keeping its ignition zones and limits. The mixture gets every gas of the
/// mechanism it lacks; a physics without a mixture gets one of nitrogen with the oxygen of air,
/// and an air carrier becomes nitrogen with the air's oxygen as a gas of the mixture (at the
/// starting fractions and at every boundary that gives the mixture's composition).
pub fn set_preset(s: &mut Setup, physics: &str, mechanism_id: &str, rate: Option<RateModel>) -> Result<NodePath, String> {
    let m =
        mechanism(mechanism_id).ok_or_else(|| format!("no mechanism \"{mechanism_id}\" in the library ({})", MECHANISMS.iter().map(|m| m.id).collect::<Vec<_>>().join(", ")))?;
    let mut new = preset(m.id).expect("library mechanism");
    let i = s.physics.find(physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    // the boundaries of the physics, for an air carrier that becomes nitrogen and oxygen
    let air_carrier = s.physics.get(i).and_then(|c| c.species.as_ref()).is_none_or(|sp| sp.carrier.trim().eq_ignore_ascii_case("air"));
    if air_carrier {
        let o2 = thermo::air_oxygen();
        for region in s.regions.0.iter_mut().filter(|r| r.physics == physics) {
            for b in region.boundaries.0.iter_mut() {
                if b.species.is_empty() || b.species.iter().any(|g| crate::species::library_gas(&g.gas).is_some_and(|l| l.id == "o2")) {
                    continue;
                }
                let rest = (1.0 - b.species.iter().map(|g| g.mass_fraction).sum::<f64>()).max(0.0);
                b.species.push(SpeciesCondition { gas: "o2".into(), mass_fraction: o2 * rest });
            }
        }
    }
    let c = s.physics.get_mut(i).expect("found above");
    let sp = c.species.get_or_insert_with(Species::default);
    if air_carrier {
        let o2 = thermo::air_oxygen();
        let rest = (1.0 - sp.components.iter().map(|g| g.initial).sum::<f64>()).max(0.0);
        sp.carrier = "n2".into();
        sp.carrier_properties = None;
        match sp.components.iter_mut().find(|g| g.is("o2")) {
            Some(g) => g.initial += o2 * rest,
            None => sp.components.push(Component { initial: o2 * rest, ..Component::of("o2") }),
        }
    }
    for g in new.gases() {
        if sp.component(&g).is_none() && !crate::species::library_gas(&sp.carrier).is_some_and(|l| l.id == g) {
            sp.components.push(Component::of(&g));
        }
    }
    if let Some(old) = sp.reactions.take() {
        new.ignition = old.ignition;
        new.temperature_limits = old.temperature_limits;
        new.cutoff_temperature = old.cutoff_temperature;
        new.eddy_dissipation = old.eddy_dissipation;
        if !old.rate.is_auto() {
            new.rate = old.rate;
        }
    }
    if let Some(r) = rate {
        new.rate.set(r);
    }
    sp.reactions = Some(new);
    c.provenance.touch();
    Ok(node(physics))
}

/// Set the rate model of the reactions of physics `physics` (None: back to automatic).
pub fn set_rate(s: &mut Setup, physics: &str, rate: Option<RateModel>) -> Result<NodePath, String> {
    let r = reactions_mut(s, physics)?;
    match rate {
        Some(m) => r.rate.set(m),
        None => r.rate.reset_to_auto(),
    }
    touch(s, physics);
    Ok(node(physics))
}

/// Add ignition zone `zone` to the reactions of physics `physics`, or replace the one of that
/// name.
pub fn set_ignition(s: &mut Setup, physics: &str, zone: Ignition) -> Result<NodePath, String> {
    if zone.name.trim().is_empty() {
        return Err("give the ignition zone a name".into());
    }
    if let Some(p) = zone.problem() {
        return Err(format!("ignition zone \"{}\": {p}", zone.name));
    }
    let r = reactions_mut(s, physics)?;
    let name = zone.name.clone();
    match r.ignition.iter_mut().find(|z| z.name == name) {
        Some(z) => *z = zone,
        None => r.ignition.push(zone),
    }
    touch(s, physics);
    Ok(node(physics).child("ignition").child(&name))
}

/// Remove ignition zone `name` from the reactions of physics `physics`.
pub fn remove_ignition(s: &mut Setup, physics: &str, name: &str) -> Result<NodePath, String> {
    let r = reactions_mut(s, physics)?;
    let n = r.ignition.len();
    r.ignition.retain(|z| z.name != name);
    if r.ignition.len() == n {
        return Err(format!("the reactions of physics \"{physics}\" have no ignition zone \"{name}\""));
    }
    touch(s, physics);
    Ok(node(physics))
}

fn node(physics: &str) -> NodePath {
    NodePath::new(&["physics", physics, "species", "reactions"])
}

fn physics_mut<'a>(s: &'a mut Setup, physics: &str) -> Result<&'a mut Continuum, String> {
    let i = s.physics.find(physics).ok_or_else(|| format!("no physics named \"{physics}\""))?;
    Ok(s.physics.get_mut(i).expect("found above"))
}

fn reactions_mut<'a>(s: &'a mut Setup, physics: &str) -> Result<&'a mut Reactions, String> {
    physics_mut(s, physics)?
        .species
        .as_mut()
        .and_then(|sp| sp.reactions.as_mut())
        .ok_or_else(|| format!("physics \"{physics}\" has no reactions: pick a mechanism first (reactions.preset)"))
}

fn touch(s: &mut Setup, physics: &str) {
    if let Ok(c) = physics_mut(s, physics) {
        c.provenance.touch();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equations_balance_from_the_formulas() {
        let st = balance("CH4 + O2 => CO2 + H2O").unwrap();
        assert_eq!(st.reactants, vec![("ch4".to_string(), 1.0), ("o2".to_string(), 2.0)]);
        assert_eq!(st.products, vec![("co2".to_string(), 1.0), ("h2o".to_string(), 2.0)]);
        assert_eq!(st.to_string(), "CH4 + 2 O2 → CO2 + 2 H2O");
        let p = balance("propane + oxygen -> CO2 + steam").unwrap();
        assert_eq!(p.to_string(), "C3H8 + 5 O2 → 3 CO2 + 4 H2O");
        assert_eq!(balance("CO + O2 => CO2").unwrap().to_string(), "CO + 0.5 O2 → CO2");
        assert_eq!(balance("2 H2 + O2 = 2 H2O").unwrap().to_string(), "2 H2 + O2 → 2 H2O");
        assert_eq!(balance("CH4 + 1.5 O2 => CO + 2 H2O").unwrap().to_string(), "CH4 + 1.5 O2 → CO + 2 H2O");
        // given coefficients that do not balance, gases without data, nothing to work out from
        assert!(balance("1 CH4 + 2 O2 => 1 CO2 + 1 H2O").unwrap_err().contains("does not balance"));
        // those left out are worked out, whatever the ones written suggest
        assert_eq!(balance("CH4 + 2 O2 => CO2 + H2O").unwrap().to_string(), "CH4 + 2 O2 → CO2 + 2 H2O");
        // a coefficient given and the rest worked out around it
        assert_eq!(balance("CH4 + O2 => CO2 + 2 H2O").unwrap().to_string(), "CH4 + 2 O2 → CO2 + 2 H2O");
        assert!(balance("CH4 + 2 O2 => CO2 + 2 H2O + He").is_err());
        assert!(balance("CH4 + 2 O2").unwrap_err().contains("arrow"));
        assert!(balance("CH4 + O2 => CO2 + CO + H2O").unwrap_err().contains("cannot be worked out"));
        // a coefficient that would have to be negative
        assert!(balance("CO2 => CH4 + O2 + H2O").unwrap_err().contains("positive"));
    }

    #[test]
    fn library_mechanisms_are_sound() {
        for m in MECHANISMS {
            let r = preset(m.id).unwrap();
            assert!(r.problem().is_none(), "{}: {:?}", m.id, r.problem());
            assert_eq!(r.fuel().as_deref(), Some(m.fuel), "{}", m.id);
            assert!(r.gases().iter().all(|g| thermo::thermo(g).is_some()));
        }
        // methane one step in SI: 6.7e12 · 10^(6 (1 − 1.5)) = 6.7e9 (m³/mol)^0.5/s
        let r = &preset("methane_1step").unwrap().reactions[0];
        assert!((r.rate.pre_exponential / 6.7e9 - 1.0).abs() < 1e-12);
        assert!((r.rate.activation_energy - 48.4 * 4184.0).abs() < 1e-9);
        assert_eq!(preset("methane_2step").unwrap().gases(), vec!["ch4", "o2", "co", "h2o", "co2"]);
        assert!(mechanism("Methane_1step").is_some() && mechanism("butane").is_none());
        // the Arrhenius rate: k = A exp(−E/RT)
        let a = Arrhenius { pre_exponential: 2.0, temperature_exponent: 0.0, activation_energy: 8.314_462_618 * 1000.0 };
        assert!((a.k(1000.0) - 2.0 / std::f64::consts::E).abs() < 1e-12);
    }

    #[test]
    fn rate_model_follows_the_turbulence() {
        assert_eq!(Reactions::auto_rate(Turbulence::Laminar).value, RateModel::FiniteRate);
        assert_eq!(Reactions::auto_rate(Turbulence::RealizableKEpsilon).value, RateModel::FiniteRateEddyDissipation);
        assert_eq!(Reactions::auto_rate(Turbulence::SpalartAllmaras).value, RateModel::FiniteRate);
        assert_eq!(RateModel::parse("Eddy_Dissipation"), Some(RateModel::EddyDissipation));
        let json = serde_json::to_value(preset("propane_1step").unwrap()).unwrap();
        let back: Reactions = serde_json::from_value(json).unwrap();
        assert_eq!(back, preset("propane_1step").unwrap());
        // the smallest file: one reaction
        let r: Reactions = serde_json::from_value(json!({"reactions": [{"equation": "H2 + O2 => H2O", "rate": {"pre_exponential": 1e10, "activation_energy": 1.4e5}}]})).unwrap();
        assert_eq!(r.mechanism, "custom");
        assert_eq!(r.temperature_limits, TEMPERATURE_LIMITS);
        assert!(r.problem().is_none());
    }
}
