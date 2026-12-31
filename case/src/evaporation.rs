// SPDX-License-Identifier: AGPL-3.0-or-later
//! Heat in free-surface runs, and evaporation and condensation at the free surface (the Lee
//! model; STAR-CCM+ and Fluent call it "Evaporation-Condensation" between the phases, with the
//! "evaporation and condensation frequencies").
//!
//! **Heat with a free surface.** The energy equation of a physics (`energy`) works with two
//! fluids: one temperature for the mixture, carried by the same fluxes as the free surface, with
//! each fluid's density, specific heat and conductivity from its material
//! ([`crate::setup::Material::thermal`]), and the wall and inlet conditions of single-phase runs
//! ([`crate::thermal::ThermalBc`]: a temperature, a heat flux into the fluid, adiabatic by
//! default; inlets bring fluid at their temperature, openings take back what flows in at
//! theirs). Gravity acts on the difference between the fluids' densities, as without heat; with
//! the energy's buoyancy on, each fluid's density also falls with its temperature (Boussinesq),
//! so a heated wall under the surface stirs the liquid. Not yet with more than two fluids,
//! cavitation, waves, an overset hull zone or thermal radiation ([`free_surface_heat_issues`]).
//!
//! **Evaporation and condensation** (`evaporation`, [`Evaporation`]): the gas of the free
//! surface is the liquid's own vapour. Where the mixture is hotter than the saturation
//! temperature liquid evaporates, where it is colder vapour condenses, at the Lee rate
//! ṁ = r α ρ_l (T − T_sat)/T_sat (evaporation) or r (1 − α) ρ_v (T − T_sat)/T_sat
//! (condensation), W. H. Lee, *A pressure iteration scheme for two-phase flow modeling*, in
//! T. N. Veziroglu (ed.), *Multiphase Transport: Fundamentals, Reactor Safety, Applications*,
//! Hemisphere 1980, 407–431. What a user has to get right:
//!
//! * The pair: saturation temperature at the operating pressure and latent heat. Automatic for
//!   water and its vapour from the IAPWS saturation line ([`water_saturation_temperature`],
//!   [`water_latent_heat`]): 373.12 K and 2.2567 MJ/kg at 1 atm. The built-in materials
//!   "Water at 100 °C" and "Steam at 100 °C" are the two at saturation at 1 atm.
//! * The coefficients r are numerical relaxation rates (1/s), not properties: published studies
//!   used 0.1 to 10⁷ 1/s, and the right one depends on the mesh, the time step and the flow
//!   (C. R. Kharangate & I. Mudawar, *Review of computational studies on boiling and
//!   condensation*, Int. J. Heat Mass Transfer 108 (2017) 1164–1196). Too small, and the free
//!   surface runs hotter than saturation (by about q T_sat/(r ρ_l L Δx) for a heat flux q on cells
//!   of size Δx); the run notes report how far it was. The automatic value is chosen for the mesh
//!   ([`mesh_coefficient`]).
//! * The saturation temperature can follow the pressure (Clausius–Clapeyron, or a table), which
//!   matters in deep pools: a metre of water raises it by about 2.6 K at 1 atm.
//!
//! Boiling at a heated wall (nucleate boiling, the RPI wall-boiling model) is not modelled:
//! vapour forms only where the mixture itself is superheated, so the run resolves vapour films
//! and bubbles larger than a few cells (film boiling, a growing vapour layer, condensation on a
//! cold wall), not the small bubbles that nucleate at a wall below the critical heat flux.
//!
//! The solver side is `fluidcraft_fv::vof::heat` and `fluidcraft_fv::vof::lee`; their
//! documentation has the numerics and the sources.

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BodyMeshMotion, Continuum, Material, Phases, Setup};
use crate::thermal::{Energy, ThermalProperties};
use crate::units::In;
use crate::Provenance;
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The built-in liquid water at saturation at 1 atm (99.97 °C).
pub const BOILING_WATER: &str = "Water at 100 °C";
/// The built-in water vapour at saturation at 1 atm (99.97 °C).
pub const STEAM: &str = "Steam at 100 °C";

/// One standard atmosphere, Pa.
pub const ATMOSPHERE: f64 = 101_325.0;

/// The specific gas constant of water vapour R/M, J/(kg K) (R = 8.314462618 J/(mol K),
/// M = 18.015268 g/mol).
pub const WATER_GAS_CONSTANT: f64 = 461.526;

/// The Lee coefficient the automatic setting uses at least, 1/s.
pub const DEFAULT_COEFFICIENT: f64 = 100.0;

/// How many times faster than heat conducts across a cell the automatic Lee coefficients make a
/// surface cell evaporate or condense: see [`mesh_coefficient`].
pub const COEFFICIENT_MARGIN: f64 = 10.0;

/// The Lee coefficient (1/s) for surface cells of size `cell` (m): the rate at which the Lee
/// term pulls a surface cell back to saturation, r ρ L/(T_sat ρc) per kelvin, is then
/// [`COEFFICIENT_MARGIN`] times the rate k/(ρc Δx²) at which heat crosses the cell, so the
/// surface stays within a small fraction of the driving superheat of T_sat and heat that reaches
/// it is spent there rather than passing on into the liquid (or the vapour) beyond:
///
/// ```text
/// r = 10 k T_sat / (ρ L Δx²),   at least 100 1/s,
/// ```
///
/// with k the larger of the two fluids' conductivities and ρ the density of the phase that gives:
/// the liquid's for evaporation, the vapour's for condensation (which needs a coefficient larger
/// by the density ratio). FluidCraft's scale estimate from the model's equations (a surface cell
/// fed by conduction; see `fluidcraft_fv::vof::lee`): with it the growth of a vapour layer on a
/// superheated wall (the Stefan problem) converges with the mesh, to 2 % with 20 cells across
/// the layer, where a fixed coefficient loses it on fine meshes, the sensitivity the reviews
/// report (C. R. Kharangate & I. Mudawar, Int. J. Heat Mass Transfer 108 (2017) 1164–1196,
/// §4.2.3).
pub fn mesh_coefficient(k: f64, t_sat: f64, rho: f64, latent_heat: f64, cell: f64) -> f64 {
    let r = COEFFICIENT_MARGIN * k * t_sat / (rho * latent_heat * cell * cell);
    if r.is_finite() {
        r.max(DEFAULT_COEFFICIENT)
    } else {
        DEFAULT_COEFFICIENT
    }
}

/// Water and steam at saturation at 1 atm, the pair of a boiling or condensing water run:
/// densities from the IAPWS saturation equations of W. Wagner & A. Pruß, J. Phys. Chem. Ref.
/// Data 22 (1993) 783–787 at 373.12 K (958.37 and 0.5976 kg/m³); specific heats from the
/// IAPWS-95 formulation (W. Wagner & A. Pruß, J. Phys. Chem. Ref. Data 31 (2002) 387–535;
/// 4.216 and 2.080 kJ/(kg K)); viscosities from IAPWS 2008 (M. L. Huber et al., J. Phys. Chem.
/// Ref. Data 38 (2009) 101–125; 2.82·10⁻⁴ and 1.227·10⁻⁵ Pa·s); conductivities from IAPWS 2011
/// (M. L. Huber et al., J. Phys. Chem. Ref. Data 41 (2012) 033102; 0.679 and 0.0251 W/(m K));
/// the liquid's thermal expansion 7.5·10⁻⁴ 1/K (F. P. Incropera & D. P. DeWitt, *Fundamentals
/// of Heat and Mass Transfer*, Table A.6, 373 K), the vapour's 1/T (ideal gas). The liquid's
/// vapour pressure is 1 atm.
pub fn saturated_water_materials() -> Vec<Material> {
    let th = |specific_heat, conductivity, expansion| Some(ThermalProperties { specific_heat, conductivity, expansion });
    vec![
        Material {
            name: BOILING_WATER.into(),
            density: 958.37,
            viscosity: 2.82e-4,
            thermal: th(4216.0, 0.679, 7.5e-4),
            sutherland: None,
            vapour_pressure: Some(ATMOSPHERE),
            non_newtonian: None,
            phase_change: None,
            laws: Default::default(),
            provenance: Provenance::User,
        },
        Material {
            name: STEAM.into(),
            density: 0.5976,
            viscosity: 1.227e-5,
            thermal: th(2080.0, 0.0251, 1.0 / 373.12),
            sutherland: None,
            vapour_pressure: None,
            non_newtonian: None,
            phase_change: None,
            laws: Default::default(),
            provenance: Provenance::User,
        },
    ]
}

/// τ = 1 − T/T_c of the IAPWS saturation equations, with T_c = 647.096 K.
fn tau(t: f64) -> f64 {
    1.0 - t / 647.096
}

/// Density of saturated liquid water at `t` K (273.16 to 647.096), kg/m³: the auxiliary
/// equation of Wagner & Pruß (1993), ρ'/ρ_c = 1 + Σ b_i τ^{e_i}, ρ_c = 322 kg/m³.
pub fn water_liquid_density(t: f64) -> f64 {
    const B: [f64; 6] = [1.99274064, 1.09965342, -0.510839303, -1.75493479, -45.5170352, -6.74694450e5];
    const E: [f64; 6] = [1.0 / 3.0, 2.0 / 3.0, 5.0 / 3.0, 16.0 / 3.0, 43.0 / 3.0, 110.0 / 3.0];
    let x = tau(t).max(0.0);
    322.0 * (1.0 + B.iter().zip(E).map(|(b, e)| b * x.powf(e)).sum::<f64>())
}

/// Density of saturated water vapour at `t` K, kg/m³: ln(ρ''/ρ_c) = Σ c_i τ^{e_i} (Wagner &
/// Pruß 1993).
pub fn water_vapour_density(t: f64) -> f64 {
    const C: [f64; 6] = [-2.03150240, -2.68302940, -5.38626492, -17.2991605, -44.7586581, -63.9201063];
    const E: [f64; 6] = [2.0 / 6.0, 4.0 / 6.0, 8.0 / 6.0, 18.0 / 6.0, 37.0 / 6.0, 71.0 / 6.0];
    let x = tau(t).max(0.0);
    322.0 * C.iter().zip(E).map(|(c, e)| c * x.powf(e)).sum::<f64>().exp()
}

/// Saturation temperature of water at absolute pressure `p` (Pa, 611.657 Pa to 22.064 MPa), K:
/// the IAPWS saturation-pressure equation ([`crate::cavitation::water_vapour_pressure`])
/// solved for T by Newton's method in ln p.
pub fn water_saturation_temperature(p: f64) -> f64 {
    let p = p.clamp(611.657, 22.064e6);
    let lp = p.ln();
    let mut t: f64 = 373.124;
    for _ in 0..50 {
        let h = 1e-4;
        let f = crate::cavitation::water_vapour_pressure(t).ln() - lp;
        let d = (crate::cavitation::water_vapour_pressure(t + h).ln() - crate::cavitation::water_vapour_pressure(t - h).ln()) / (2.0 * h);
        let step = f / d;
        t = (t - step).clamp(273.16, 647.0);
        if step.abs() < 1e-11 {
            break;
        }
    }
    t
}

/// Latent heat of vaporisation of water at saturation temperature `t` K, J/kg, from the
/// Clapeyron equation L = T (1/ρ'' − 1/ρ') dp_s/dT with the IAPWS saturation equations
/// (2.2567 MJ/kg at 1 atm, 2.0147 MJ/kg at 1 MPa, as the steam tables give to 0.01 %).
pub fn water_latent_heat(t: f64) -> f64 {
    let h = 1e-3;
    let dpdt = (crate::cavitation::water_vapour_pressure(t + h) - crate::cavitation::water_vapour_pressure(t - h)) / (2.0 * h);
    t * (1.0 / water_vapour_density(t) - 1.0 / water_liquid_density(t)) * dpdt
}

/// How the saturation temperature follows the local pressure.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SaturationLaw {
    /// The same saturation temperature everywhere (the usual choice for a shallow pool).
    #[default]
    Constant,
    /// Clausius–Clapeyron through the saturation temperature at the reference pressure:
    /// 1/T_sat = 1/T_ref − (R/L) ln(p/p_ref), with the vapour's gas constant R/M in J/(kg K)
    /// (water 461.5) and the latent heat.
    ClausiusClapeyron {
        #[serde(default = "SaturationLaw::water_gas_constant")]
        gas_constant: f64,
    },
    /// Saturation temperatures at absolute pressures: [pressure Pa, temperature K] points in
    /// increasing pressure, interpolated in ln p.
    Table { points: Vec<[f64; 2]> },
}

impl SaturationLaw {
    fn water_gas_constant() -> f64 {
        WATER_GAS_CONSTANT
    }

    pub fn is_constant(&self) -> bool {
        matches!(self, SaturationLaw::Constant)
    }

    /// What is wrong with it, if anything.
    pub fn problem(&self) -> Option<String> {
        match self {
            SaturationLaw::Constant => None,
            SaturationLaw::ClausiusClapeyron { gas_constant } => {
                (!(gas_constant.is_finite() && *gas_constant > 0.0)).then(|| "the vapour's gas constant R/M must be above zero (water: 461.5 J/(kg K))".to_string())
            }
            SaturationLaw::Table { points } => {
                if points.len() < 2 {
                    return Some("a saturation table needs at least two [pressure, temperature] points".into());
                }
                if points.iter().any(|p| !(p[0].is_finite() && p[0] > 0.0 && p[1].is_finite() && p[1] > 0.0)) {
                    return Some("the saturation table's pressures (Pa, absolute) and temperatures (K) must be above zero".into());
                }
                if points.windows(2).any(|w| w[1][0] <= w[0][0] || w[1][1] <= w[0][1]) {
                    return Some("the saturation table's pressures must increase, and with them the temperatures".into());
                }
                None
            }
        }
    }
}

/// Evaporation and condensation at a physics' free surface (Lee model). See the module
/// documentation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Evaporation {
    /// Saturation temperature at the reference pressure, K ("Saturation temperature").
    /// Automatic: water's at that pressure (IAPWS); 0 while the pair is not known.
    #[serde(default = "Evaporation::unknown_saturation")]
    pub saturation_temperature: Resolved<f64>,
    /// Latent heat of vaporisation at the saturation temperature, J/kg. Automatic: water's
    /// (Clapeyron with the IAPWS saturation line); 0 while the pair is not known.
    #[serde(default = "Evaporation::unknown_latent_heat")]
    pub latent_heat: Resolved<f64>,
    /// Lee coefficient of evaporation r_e, 1/s ("Evaporation frequency"). Automatic: chosen
    /// when the run starts from the smallest cell ([`mesh_coefficient`]), at least 100 1/s.
    #[serde(default = "Evaporation::default_coefficient")]
    pub evaporation_coefficient: Resolved<f64>,
    /// Lee coefficient of condensation r_c, 1/s ("Condensation frequency"). Automatic: as the
    /// evaporation coefficient, with the vapour's density.
    #[serde(default = "Evaporation::default_coefficient")]
    pub condensation_coefficient: Resolved<f64>,
    /// Absolute pressure at gauge pressure 0, Pa ("Operating pressure"): the pressure of the
    /// saturation temperature. 101 325 Pa by default.
    #[serde(default = "Evaporation::atmosphere")]
    pub reference_pressure: f64,
    /// How the saturation temperature follows the local pressure (constant by default).
    #[serde(default, skip_serializing_if = "SaturationLaw::is_constant")]
    pub saturation_law: SaturationLaw,
}

impl Default for Evaporation {
    fn default() -> Self {
        Evaporation {
            saturation_temperature: Self::unknown_saturation(),
            latent_heat: Self::unknown_latent_heat(),
            evaporation_coefficient: Self::default_coefficient(),
            condensation_coefficient: Self::default_coefficient(),
            reference_pressure: ATMOSPHERE,
            saturation_law: SaturationLaw::Constant,
        }
    }
}

impl Evaporation {
    pub fn unknown_saturation() -> Resolved<f64> {
        Resolved::auto(0.0, "evaporation.saturation_temperature", "the saturation temperature of the liquid at the reference pressure (not known yet)", vec![])
    }

    pub fn unknown_latent_heat() -> Resolved<f64> {
        Resolved::auto(0.0, "evaporation.latent_heat", "the latent heat of the liquid at its saturation temperature (not known yet)", vec![])
    }

    pub fn default_coefficient() -> Resolved<f64> {
        Resolved::auto(
            DEFAULT_COEFFICIENT,
            "evaporation.coefficient",
            "chosen when the run starts: r = 10 k T_sat/(ρ L Δx²) with the smallest cell Δx (ρ the liquid's for evaporation, the vapour's for condensation), at least 100 1/s, so a surface cell turns heat into vapour ten times faster than heat crosses it and the result does not depend on the mesh; the run notes give the value (published studies used 0.1 to 10⁷ 1/s, Kharangate & Mudawar 2017)",
            vec![],
        )
    }

    fn atmosphere() -> f64 {
        ATMOSPHERE
    }

    /// What is wrong with the numbers, if anything (unknown pair values are reported by
    /// [`issues`] with a fix).
    pub fn problem(&self) -> Option<String> {
        let nonneg = |x: f64| x.is_finite() && x >= 0.0;
        if !nonneg(self.saturation_temperature.value) {
            return Some("the saturation temperature is in kelvin and must be above zero (water at 1 atm: 373.12 K)".into());
        }
        if !nonneg(self.latent_heat.value) {
            return Some("the latent heat must be above zero, in J/kg (water at 1 atm: 2.2567e6)".into());
        }
        if !nonneg(self.evaporation_coefficient.value) || !nonneg(self.condensation_coefficient.value) {
            return Some("the evaporation and condensation coefficients are rates in 1/s and must be zero or more (100 by default)".into());
        }
        if !(self.reference_pressure.is_finite() && self.reference_pressure > 0.0) {
            return Some("the reference pressure is absolute and must be above zero, in Pa (1 atm: 101325)".into());
        }
        self.saturation_law.problem()
    }

    /// Bring the automatic values up to date for liquid `liquid` and gas `gas` (None: the
    /// physics has one fluid): water's saturation temperature and latent heat at the reference
    /// pressure when the liquid is water.
    pub fn refresh(&mut self, pair: Option<(&str, &str)>) {
        let p = self.reference_pressure;
        let water = pair.filter(|(l, _)| is_water(l));
        let (ts, lh) = match water {
            Some((l, g)) => {
                let ts = water_saturation_temperature(p);
                let inputs = || vec![Input::new("liquid", l).at(NodePath::new(&["materials", l])), Input::new("gas", g), Input::new("reference pressure", format!("{p} Pa"))];
                (
                    Resolved::auto(
                        ts,
                        "evaporation.saturation_temperature",
                        format!("water boils at {ts:.2} K at {p:.0} Pa (IAPWS saturation line, Wagner & Pruß 1993)"),
                        inputs(),
                    ),
                    Resolved::auto(
                        water_latent_heat(ts),
                        "evaporation.latent_heat",
                        format!("water's latent heat at {ts:.2} K (Clapeyron with the IAPWS saturation line; steam tables agree to 0.01 %)"),
                        inputs(),
                    ),
                )
            }
            None => (Self::unknown_saturation(), Self::unknown_latent_heat()),
        };
        self.saturation_temperature.refresh(ts);
        self.latent_heat.refresh(lh);
        self.evaporation_coefficient.refresh(Self::default_coefficient());
        self.condensation_coefficient.refresh(Self::default_coefficient());
    }
}

/// Whether material `name` is liquid water (fresh or sea water, at any built-in temperature).
pub fn is_water(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    n == "water" || n == "sea water" || n == BOILING_WATER.to_ascii_lowercase()
}

/// Whether material `name` is water vapour (the built-in vapour of cavitation or steam).
pub fn is_water_vapour(name: &str) -> bool {
    name.eq_ignore_ascii_case(crate::setup::WATER_VAPOUR) || name.eq_ignore_ascii_case(STEAM)
}

/// Bring the automatic values of every physics with evaporation up to date (called by
/// [`Setup::refresh_auto`]).
pub fn refresh(setup: &mut Setup) {
    for c in setup.physics.0.iter_mut() {
        let pair = match &c.phases {
            Phases::FreeSurface { liquid, gas, .. } => Some((liquid.clone(), gas.clone())),
            Phases::Single { .. } => None,
        };
        if let Some(e) = c.evaporation.as_mut() {
            e.refresh(pair.as_ref().map(|(l, g)| (l.as_str(), g.as_str())));
        }
    }
}

/// Switch evaporation and condensation on a physics on (`Some`) or off (`None`), with what it
/// needs: a free surface of water whose gas is plain air or water vapour becomes water and
/// steam at 100 °C, and heat comes on at the saturation temperature. Returns what changed
/// besides, for the edit's report.
pub fn set(c: &mut Continuum, evaporation: Option<Evaporation>) -> Vec<String> {
    let mut changed = vec![];
    if let Some(e) = &evaporation {
        let water_pair = match &c.phases {
            Phases::Single { material } => is_water(material).then(|| material.clone()),
            Phases::FreeSurface { liquid, gas, .. } => {
                (is_water(liquid) && (gas.eq_ignore_ascii_case(crate::multiphase::DEFAULT_GAS) || is_water_vapour(gas))).then(|| liquid.clone())
            }
        };
        if let Some(from) = water_pair {
            if !matches!(&c.phases, Phases::FreeSurface { liquid, gas, .. } if liquid == BOILING_WATER && gas == STEAM) {
                c.phases = Phases::FreeSurface { liquid: BOILING_WATER.into(), gas: STEAM.into(), compressible_gas: false };
                changed.push(format!("the phases are now {BOILING_WATER} and {STEAM} (was {from}): water boils into its own vapour"));
            }
        }
        if c.energy.is_none() {
            let t = if e.saturation_temperature.value > 0.0 { e.saturation_temperature.value } else { water_saturation_temperature(e.reference_pressure) };
            c.energy = Some(Energy::at(t));
            changed.push(format!("heat is on, starting at {:.2}: evaporation and condensation follow the temperature", In(t, "K")));
        }
    }
    c.evaporation = evaporation;
    changed
}

/// Problems with the heat of a free-surface physics `c` (its energy at `en`), with fixes:
/// what the two-fluid energy equation does not cover yet (more fluids, cavitation, waves, an
/// overset hull zone, radiation) and fluids without heat properties. Called by
/// [`Setup::issues`] for a free-surface physics with heat.
pub fn free_surface_heat_issues(setup: &Setup, c: &Continuum, en: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    // (an ideal gas needs its heat: `physics.ideal_gas` comes first)
    let Some(e) = c.energy.as_ref().filter(|_| c.equation_of_state.is_constant_density()) else {
        return v;
    };
    let off = || json!({"physics": c.name, "energy": null});
    let not_yet = |what: &str| format!("heat with a free surface works with two fluids; {what} is not available with it yet");
    if c.multiphase.is_some() {
        v.push(Issue::error(en.clone(), not_yet("more than two fluids")).rule("energy.free_surface").fix("Switch heat off", "energy.set", off()));
    }
    if c.cavitation.is_some() {
        v.push(Issue::error(en.clone(), not_yet("cavitation")).rule("energy.free_surface").fix("Switch heat off", "energy.set", off()));
    }
    if c.waves.is_some() {
        v.push(Issue::error(en.clone(), not_yet("waves")).rule("energy.free_surface").fix("Switch heat off", "energy.set", off()));
    }
    if e.radiation.is_some() {
        v.push(Issue::error(en.child("radiation"), not_yet("thermal radiation")).rule("energy.free_surface").fix(
            "Switch radiation off",
            "radiation.set",
            json!({"physics": c.name, "radiation": null}),
        ));
    }
    let overset = setup.regions.iter().any(|r| r.physics == c.name && r.sea_mesh.as_ref().is_some_and(|s| s.body_mesh_motion.value == BodyMeshMotion::Overset));
    if overset {
        v.push(Issue::error(en.clone(), not_yet("an overset hull zone")).rule("energy.free_surface").fix("Switch heat off", "energy.set", off()));
    }
    if let Phases::FreeSurface { liquid, gas, .. } = &c.phases {
        for m in [liquid, gas] {
            if setup.material(m).is_some_and(|mat| mat.thermal.is_none()) {
                let mut i = Issue::error(
                    en.clone(),
                    format!("material \"{m}\" has no heat properties (specific heat, conductivity, thermal expansion): give it them, or use one that has them"),
                )
                .rule("energy.material");
                if is_water_vapour(m) {
                    i = i.fix(
                        format!("Use {BOILING_WATER} and {STEAM}"),
                        "physics.set",
                        json!({"name": c.name, "phases": {"type": "free_surface", "liquid": BOILING_WATER, "gas": STEAM}}),
                    );
                }
                v.push(i);
            }
        }
    }
    v
}

/// Problems with the evaporation and condensation of physics `c`, with fixes (called by
/// [`Setup::issues`] for a physics with evaporation).
pub fn issues(setup: &Setup, c: &Continuum) -> Vec<Issue> {
    let mut v = vec![];
    let Some(ev) = &c.evaporation else {
        return v;
    };
    let node = NodePath::new(&["physics", &c.name, "evaporation"]);
    if let Some(p) = ev.problem() {
        v.push(Issue::error(node.clone(), p).rule("lee.invalid"));
        return v;
    }
    let (liquid, gas) = match &c.phases {
        Phases::FreeSurface { liquid, gas, .. } => (liquid.clone(), gas.clone()),
        Phases::Single { material } => {
            v.push(
                Issue::error(node.clone(), format!("evaporation and condensation happen at a free surface, but this physics has one fluid ({material})"))
                    .rule("lee.one_fluid")
                    .fix(
                        format!("Make the phases {BOILING_WATER} and {STEAM}"),
                        "physics.set",
                        json!({"name": c.name, "phases": {"type": "free_surface", "liquid": BOILING_WATER, "gas": STEAM}}),
                    ),
            );
            return v;
        }
    };
    if c.energy.is_none() {
        let t = if ev.saturation_temperature.value > 0.0 { ev.saturation_temperature.value } else { water_saturation_temperature(ATMOSPHERE) };
        v.push(Issue::error(node.clone(), "evaporation and condensation follow the temperature: switch heat on").rule("lee.no_energy").fix(
            format!("Switch heat on at {:.2}", In(t, "K")),
            "energy.set",
            json!({"physics": c.name, "energy": Energy::at(t)}),
        ));
    }
    if ev.saturation_temperature.value <= 0.0 {
        v.push(
            Issue::error(node.clone(), format!("the saturation temperature of {liquid} is not known: set it (K, at the reference pressure)")).rule("lee.unknown_saturation").fix(
                format!("Use water's at 1 atm, {:.2}", In(water_saturation_temperature(ATMOSPHERE), "K")),
                "evaporation.set",
                json!({"physics": c.name, "evaporation": {"saturation_temperature": water_saturation_temperature(ATMOSPHERE)}}),
            ),
        );
    }
    if ev.latent_heat.value <= 0.0 {
        let t = water_saturation_temperature(ATMOSPHERE);
        v.push(Issue::error(node.clone(), format!("the latent heat of {liquid} is not known: set it (J/kg)")).rule("lee.unknown_latent_heat").fix(
            format!("Use water's at 1 atm, {:.4e} J/kg", water_latent_heat(t)),
            "evaporation.set",
            json!({"physics": c.name, "evaporation": {"latent_heat": water_latent_heat(t)}}),
        ));
    }
    if gas.eq_ignore_ascii_case(crate::multiphase::DEFAULT_GAS) {
        let mut i = Issue::warning(
            node.clone(),
            format!("the gas is {gas}: the Lee model takes the gas as the liquid's pure vapour, so evaporation into air (which depends on the vapour's partial pressure) is not what it computes"),
        )
        .rule("lee.gas_not_vapour");
        if is_water(&liquid) {
            i = i.fix(
                format!("Use {BOILING_WATER} and {STEAM}"),
                "physics.set",
                json!({"name": c.name, "phases": {"type": "free_surface", "liquid": BOILING_WATER, "gas": STEAM}}),
            );
        }
        v.push(i);
    }
    if c.cavitation.is_some() {
        v.push(Issue::error(node.clone(), "cavitation and evaporation at the free surface are two models of the same boiling: use one").rule("lee.cavitation").fix(
            "Switch cavitation off",
            "cavitation.set",
            json!({"physics": c.name, "cavitation": null}),
        ));
    }
    if c.multiphase.is_some() {
        v.push(
            Issue::error(node.clone(), "evaporation and condensation work between one liquid and its vapour; with more fluids every pair would need its own")
                .rule("lee.multiphase")
                .fix("Switch evaporation off", "evaporation.set", json!({"physics": c.name, "evaporation": null})),
        );
    }
    let _ = setup;
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_saturation_follows_the_steam_tables() {
        // IAPWS-95 at 1 atm: 373.124 K, 958.37 and 0.5976 kg/m³, 2256.5 kJ/kg
        let t = water_saturation_temperature(ATMOSPHERE);
        assert!((t - 373.124).abs() < 2e-3, "{t}");
        assert!((water_liquid_density(t) - 958.37).abs() < 0.05);
        assert!((water_vapour_density(t) - 0.5976).abs() < 2e-4);
        assert!((water_latent_heat(t) - 2.2565e6).abs() < 1e3, "{}", water_latent_heat(t));
        // 100 °C: 101.418 kPa (IAPWS); 1 MPa: 179.88 °C and 2014.6 kJ/kg
        assert!((crate::cavitation::water_vapour_pressure(373.15) - 101_418.0).abs() < 1.0);
        let t1 = water_saturation_temperature(1e6);
        assert!((t1 - 453.03).abs() < 0.01, "{t1}");
        assert!((water_latent_heat(t1) - 2.0146e6).abs() < 2e3);
        // the built-in pair matches
        let m = saturated_water_materials();
        assert!((m[0].density - water_liquid_density(t)).abs() < 0.01);
        assert!((m[1].density - water_vapour_density(t)).abs() < 1e-4);
    }

    #[test]
    fn settings_read_with_defaults_and_refresh_for_water() {
        let mut e: Evaporation = serde_json::from_str("{}").unwrap();
        assert_eq!(e.reference_pressure, ATMOSPHERE);
        assert_eq!(e.evaporation_coefficient.value, DEFAULT_COEFFICIENT);
        assert!(e.problem().is_none());
        e.refresh(Some((BOILING_WATER, STEAM)));
        assert!((e.saturation_temperature.value - 373.124).abs() < 2e-3);
        assert!((e.latent_heat.value - 2.2565e6).abs() < 1e3);
        // a pair it does not know: unknown again
        e.refresh(Some(("Ethanol", "Ethanol vapour")));
        assert_eq!(e.saturation_temperature.value, 0.0);
        // the user's values stay
        let mut u: Evaporation = serde_json::from_value(json!({"saturation_temperature": 351.4, "latent_heat": 8.4e5})).unwrap();
        u.refresh(Some(("Ethanol", "Ethanol vapour")));
        assert_eq!(u.saturation_temperature.value, 351.4);
        assert_eq!(u.latent_heat.value, 8.4e5);
        let bad: Evaporation = serde_json::from_value(json!({"saturation_law": {"type": "table", "points": [[2e5, 393.0], [1e5, 373.0]]}})).unwrap();
        assert!(bad.problem().is_some());
        let cc: Evaporation = serde_json::from_value(json!({"saturation_law": {"type": "clausius_clapeyron"}})).unwrap();
        assert_eq!(cc.saturation_law, SaturationLaw::ClausiusClapeyron { gas_constant: WATER_GAS_CONSTANT });
    }
}
