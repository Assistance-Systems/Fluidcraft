// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mixture-averaged transport of a gas mixture: its viscosity, thermal conductivity, specific
//! heat and every gas's diffusivity from the gases' own properties at the local temperature
//! and composition ("Mixture-averaged" diffusion with "Kinetic theory" properties in Fluent;
//! "Mixture-averaged" transport in STAR-CCM+).
//!
//! ```text
//! μ_k       Chapman–Enskog with Lennard-Jones parameters ([`super::kinetic`])
//! λ_k       modified Eucken from μ_k and c_p,k                    (Poling et al. 2001, §10-3)
//! c_p,k     NASA polynomials ([`crate::combustion::thermo`])
//! μ         = Σ_i X_i μ_i / Σ_j X_j Φ_ij                  Wilke (1950); BSL eq. 1.4-15
//! λ         = ½ (Σ X_k λ_k + 1 / Σ X_k/λ_k)              Mathur, Tondon & Saxena (1967)
//! c_p       = Σ Y_k c_p,k
//! D_jk      Chapman–Enskog binary diffusivities (Fuller's correlation for a gas without
//!           Lennard-Jones parameters)                       BSL eq. 17.3-12; Poling eq. 11-4.4
//! D_k,m     = (1 − Y_k) / Σ_{j≠k} X_j/D_jk              Hirschfelder–Curtiss mixture average
//!                                     (Kee, Coltrin & Glarborg 2003, §12.7; Poinsot & Veynante
//!                                      2005, eq. 1.45)
//! J_k       = −ρ D_k,m ∇Y_k,  the carrier taking −Σ J_k (mass is conserved)
//! ```
//!
//! The diffusion can instead follow a constant Lewis number, D_k = λ/(ρ c_p Le), or a constant
//! Schmidt number, D_k = μ/(ρ Sc), or keep each gas's constant diffusivity in the carrier
//! (the default without mixture transport).
//!
//! In the energy equation the gases carry their enthalpy as they diffuse: the flux
//! q = −λ∇T + Σ h_s,k J_k (Poinsot & Veynante 2005, eq. 1.64; Kee et al. 2003, eq. 3.98),
//! with the sensible enthalpies h_s,k of the NASA polynomials.
//!
//! Written from the textbooks and papers cited, not from any CFD or chemistry code.

use super::kinetic::{self, LennardJones};
use crate::combustion::thermo::{self, Thermo};
use crate::gas::R_UNIVERSAL;
use crate::species::{fuller_diffusivity, library_gas, mole_fractions, wilke_viscosity, GasProperties, Species};
use serde::{Deserialize, Serialize};

/// How the gases of a mixture diffuse and conduct ("Transport" of a multi-component gas).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MixtureTransport {
    /// How each gas diffuses through the mixture.
    #[serde(default)]
    pub diffusion: Diffusion,
    /// The enthalpy the gases carry as they diffuse (Σ h_k J_k), in the energy equation.
    #[serde(default = "MixtureTransport::yes")]
    pub enthalpy_flux: bool,
}

impl Default for MixtureTransport {
    fn default() -> Self {
        MixtureTransport { diffusion: Diffusion::default(), enthalpy_flux: true }
    }
}

impl MixtureTransport {
    fn yes() -> bool {
        true
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        self.diffusion.problem()
    }
}

/// How each gas diffuses through the mixture.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Diffusion {
    /// Mixture-averaged: from the binary diffusivities of every pair at the local temperature,
    /// pressure and composition (Hirschfelder–Curtiss).
    #[default]
    MixtureAveraged,
    /// A constant Lewis number Le = λ/(ρ c_p D) for every gas (1: heat and gases diffuse
    /// alike; hydrogen has about 0.3 in air, methane 0.97).
    Lewis { lewis: f64 },
    /// A constant Schmidt number Sc = μ/(ρ D) for every gas.
    Schmidt { schmidt: f64 },
    /// Each gas's own constant diffusivity in the carrier (the gas's "diffusivity").
    Constant,
}

impl Diffusion {
    /// The name in case files and commands.
    pub fn id(&self) -> &'static str {
        match self {
            Diffusion::MixtureAveraged => "mixture_averaged",
            Diffusion::Lewis { .. } => "lewis",
            Diffusion::Schmidt { .. } => "schmidt",
            Diffusion::Constant => "constant",
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            Diffusion::MixtureAveraged => "Mixture-averaged (kinetic theory)",
            Diffusion::Lewis { .. } => "Constant Lewis number",
            Diffusion::Schmidt { .. } => "Constant Schmidt number",
            Diffusion::Constant => "Constant diffusivity per gas",
        }
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        match *self {
            Diffusion::Lewis { lewis } if !(lewis.is_finite() && lewis > 0.0) => Some("the Lewis number must be above zero (1: heat and gases diffuse alike)".into()),
            Diffusion::Schmidt { schmidt } if !(schmidt.is_finite() && schmidt > 0.0) => Some("the Schmidt number must be above zero (about 0.7 for gases in air)".into()),
            _ => None,
        }
    }
}

/// One gas of a mixture with what its transport needs.
#[derive(Clone, Debug, PartialEq)]
pub struct TransportGas {
    /// The gas library's id, or the gas's own name.
    pub name: String,
    pub props: GasProperties,
    /// Lennard-Jones parameters (None: a gas of one's own; its viscosity follows the 0.7 power
    /// of the temperature and its diffusivities Fuller's correlation).
    pub lj: Option<LennardJones>,
    /// NASA polynomials (None: the gas's constant specific heat).
    pub thermo: Option<&'static Thermo>,
    /// A monatomic gas without polynomials (helium): c_p = 5/2 R/M.
    pub monatomic: bool,
}

impl TransportGas {
    /// Gas `name` with its own properties `own`, or the library's (None when neither).
    pub fn new(name: &str, own: Option<GasProperties>) -> Option<TransportGas> {
        match (own, library_gas(name)) {
            (Some(p), _) => Some(TransportGas { name: name.to_string(), props: p, lj: None, thermo: None, monatomic: false }),
            (None, Some(g)) => {
                Some(TransportGas { name: g.id.to_string(), props: g.properties, lj: kinetic::lennard_jones(g.id), thermo: thermo::thermo(g.id), monatomic: g.id == "he" })
            }
            (None, None) => None,
        }
    }

    /// Specific gas constant R/M, J/(kg·K).
    pub fn gas_constant(&self) -> f64 {
        R_UNIVERSAL / self.props.molar_mass
    }

    /// Viscosity at `t` K, Pa·s.
    pub fn viscosity(&self, t: f64) -> f64 {
        match self.lj {
            Some(lj) => kinetic::viscosity(lj, self.props.molar_mass, t),
            None => self.props.viscosity_at(t),
        }
    }

    /// Specific heat at `t` K, J/(kg·K).
    pub fn specific_heat(&self, t: f64) -> f64 {
        match self.thermo {
            Some(th) => th.cp(t),
            None if self.monatomic => 2.5 * self.gas_constant(),
            None => self.props.specific_heat,
        }
    }

    /// Sensible enthalpy h(T) − h(298.15 K), J/kg.
    pub fn enthalpy(&self, t: f64) -> f64 {
        match self.thermo {
            Some(th) => th.h_sensible(t),
            None => self.specific_heat(t) * (t - thermo::T_STANDARD),
        }
    }

    /// Thermal conductivity at `t` K with viscosity `mu` and specific heat `cp`, W/(m·K): the
    /// modified Eucken relation.
    pub fn conductivity(&self, mu: f64, cp: f64) -> f64 {
        kinetic::modified_eucken(mu, cp, self.gas_constant())
    }
}

/// Binary diffusivity of gases `a` and `b` at `t` K and `p` Pa, m²/s: Chapman–Enskog when both
/// have Lennard-Jones parameters, else Fuller's correlation.
pub fn binary_diffusivity(a: &TransportGas, b: &TransportGas, t: f64, p: f64) -> f64 {
    match (a.lj, b.lj) {
        (Some(la), Some(lb)) => kinetic::binary_diffusivity(la, a.props.molar_mass, lb, b.props.molar_mass, t, p),
        _ => fuller_diffusivity(&a.props, &b.props, t.max(1.0), p),
    }
}

/// Thermal conductivity of a gas mixture, W/(m·K), by the rule of Mathur, Tondon & Saxena
/// (1967), Mol. Phys. 12, 569–579: λ = ½ (Σ X_k λ_k + 1/Σ (X_k/λ_k)).
pub fn mathur_saxena(x: &[f64], lambda: &[f64]) -> f64 {
    let (mut a, mut b) = (0.0, 0.0);
    for (x, l) in x.iter().zip(lambda) {
        let x = x.max(0.0);
        a += x * l;
        b += x / l;
    }
    0.5 * (a + 1.0 / b.max(1e-300))
}

/// Mixture-averaged diffusivities D_k,m = (1 − Y_k)/Σ_{j≠k} X_j/D_jk of every gas of a mixture,
/// m²/s, from its mole fractions `x`, molar masses `m` and binary diffusivities `d` (d[j][k]).
/// A gas alone (all others absent) takes the limit of equal traces of the others.
pub fn mixture_averaged(x: &[f64], m: &[f64], d: &[Vec<f64>], out: &mut [f64]) {
    const TRACE: f64 = 1e-12;
    let n = x.len();
    let mbar: f64 = x.iter().zip(m).map(|(x, m)| (x.max(0.0) + TRACE) * m).sum();
    for k in 0..n {
        let (mut num, mut den) = (0.0, 0.0);
        for j in 0..n {
            if j != k {
                let xj = x[j].max(0.0) + TRACE;
                num += xj * m[j];
                den += xj / d[j][k];
            }
        }
        out[k] = num / (mbar * den);
    }
}

/// The transport of a mixture at one point.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Transport {
    /// Dynamic viscosity, Pa·s.
    pub viscosity: f64,
    /// Thermal conductivity, W/(m·K).
    pub conductivity: f64,
    /// Specific heat, J/(kg·K).
    pub specific_heat: f64,
    /// Every gas's diffusivity through the mixture (the carrier last), m²/s.
    pub diffusivity: Vec<f64>,
    /// Every gas's sensible enthalpy, J/kg.
    pub enthalpy: Vec<f64>,
}

/// The gases of a mixture (its components, then the carrier) with their transport.
#[derive(Clone, Debug, PartialEq)]
pub struct Mixture {
    pub gases: Vec<TransportGas>,
    molar_masses: Vec<f64>,
}

/// Work space of [`Mixture::evaluate`].
#[derive(Clone, Debug, Default)]
pub struct Scratch {
    mu: Vec<f64>,
    lambda: Vec<f64>,
    d: Vec<Vec<f64>>,
}

impl Mixture {
    /// The gases of mixture `sp` (None when one of them has no properties).
    pub fn of(sp: &Species) -> Option<Mixture> {
        let mut gases: Vec<TransportGas> = sp.components.iter().map(|c| TransportGas::new(&c.gas, c.properties)).collect::<Option<_>>()?;
        gases.push(TransportGas::new(&sp.carrier, sp.carrier_properties)?);
        let molar_masses = gases.iter().map(|g| g.props.molar_mass).collect();
        Some(Mixture { gases, molar_masses })
    }

    /// The molar masses of the gases, kg/mol.
    pub fn molar_masses(&self) -> &[f64] {
        &self.molar_masses
    }

    /// The transport at temperature `t` (K), pressure `p` (Pa) and density `rho` (kg/m³) of
    /// the mixture with mass fractions `y` (every gas, the carrier last), with diffusion
    /// `diffusion`; `constant` holds the components' constant diffusivities (for
    /// [`Diffusion::Constant`]).
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate(&self, t: f64, p: f64, rho: f64, y: &[f64], diffusion: Diffusion, constant: &[f64], s: &mut Scratch, out: &mut Transport) {
        let n = self.gases.len();
        let t = t.max(1.0);
        s.mu.resize(n, 0.0);
        s.lambda.resize(n, 0.0);
        out.diffusivity.resize(n, 0.0);
        out.enthalpy.resize(n, 0.0);
        let x = mole_fractions(y, &self.molar_masses);
        let mut cp = 0.0;
        for (k, g) in self.gases.iter().enumerate() {
            let mu = g.viscosity(t);
            let c = g.specific_heat(t);
            s.mu[k] = mu;
            s.lambda[k] = g.conductivity(mu, c);
            out.enthalpy[k] = g.enthalpy(t);
            cp += y[k].max(0.0) * c;
        }
        out.specific_heat = cp;
        out.viscosity = wilke_viscosity(&x, &s.mu, &self.molar_masses);
        out.conductivity = mathur_saxena(&x, &s.lambda);
        match diffusion {
            Diffusion::MixtureAveraged => {
                s.d.resize(n, vec![0.0; n]);
                for j in 0..n {
                    s.d[j].resize(n, 0.0);
                    for k in 0..j {
                        let d = binary_diffusivity(&self.gases[j], &self.gases[k], t, p);
                        s.d[j][k] = d;
                        s.d[k][j] = d;
                    }
                }
                mixture_averaged(&x, &self.molar_masses, &s.d, &mut out.diffusivity);
            }
            Diffusion::Lewis { lewis } => out.diffusivity.iter_mut().for_each(|d| *d = out.conductivity / (rho * cp * lewis)),
            Diffusion::Schmidt { schmidt } => out.diffusivity.iter_mut().for_each(|d| *d = out.viscosity / (rho * schmidt)),
            Diffusion::Constant => {
                for (k, d) in out.diffusivity.iter_mut().enumerate() {
                    *d = constant.get(k).copied().unwrap_or(0.0);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Bird, Stewart & Lightfoot (2002), Example 1.4-2: CO₂, O₂ and N₂ (mole fractions 0.133,
    /// 0.039, 0.828) at 293 K and 1 atm, viscosities 1462, 2031 and 1754 ·10⁻⁷ g/(cm·s): the
    /// mixture has 1714·10⁻⁷ g/(cm·s) by Wilke's rule.
    #[test]
    fn wilke_viscosity_of_the_textbook_example() {
        let x = [0.133, 0.039, 0.828];
        let mu = [1462e-8, 2031e-8, 1754e-8];
        let m = [44.01, 32.00, 28.02];
        let v = wilke_viscosity(&x, &mu, &m);
        assert!((v - 1714e-8).abs() < 0.5e-8, "μ = {v} Pa·s");
    }

    /// Mathur–Saxena: one gas alone has its own conductivity; a mixture lies between its gases.
    #[test]
    fn mathur_saxena_bounds() {
        assert!((mathur_saxena(&[1.0, 0.0], &[0.026, 0.18]) - 0.026).abs() < 1e-15);
        let l = mathur_saxena(&[0.5, 0.5], &[0.026, 0.18]);
        assert!(l > 0.026 && l < 0.18);
    }

    /// Mixture-averaged diffusivity: a trace of a gas in a second one diffuses with their binary
    /// diffusivity; in three gases it lies between its two binaries.
    #[test]
    fn mixture_average_limits() {
        let d = vec![vec![0.0, 2e-5, 6e-5], vec![2e-5, 0.0, 1e-5], vec![6e-5, 1e-5, 0.0]];
        let m = [0.016, 0.028, 0.002];
        let mut out = [0.0; 3];
        mixture_averaged(&[1e-9, 1.0 - 1e-9, 0.0], &m, &d, &mut out);
        assert!((out[0] - 2e-5).abs() < 1e-10, "{}", out[0]);
        mixture_averaged(&[1e-9, 0.5, 0.5 - 1e-9], &m, &d, &mut out);
        assert!(out[0] > 2e-5 && out[0] < 6e-5, "{}", out[0]);
        // a gas alone keeps a finite diffusivity
        mixture_averaged(&[1.0, 0.0, 0.0], &m, &d, &mut out);
        assert!(out[0].is_finite() && out[0] > 0.0);
    }

    /// Methane in nitrogen at 300 K and 1 atm: Chapman–Enskog against Fuller's correlation
    /// (within 5 %), and the mixture-averaged value of a trace equals the binary.
    #[test]
    fn methane_in_nitrogen() {
        let sp = Species { carrier: "n2".into(), components: vec![crate::species::Component::of("ch4")], ..Species::default() };
        let mix = Mixture::of(&sp).unwrap();
        let ce = binary_diffusivity(&mix.gases[0], &mix.gases[1], 300.0, 101_325.0);
        let fu = fuller_diffusivity(&mix.gases[0].props, &mix.gases[1].props, 300.0, 101_325.0);
        assert!((ce - fu).abs() < 0.05 * fu, "C-E {ce}, Fuller {fu}");
        let (mut s, mut out) = (Scratch::default(), Transport::default());
        mix.evaluate(300.0, 101_325.0, 1.14, &[1e-8, 1.0 - 1e-8], Diffusion::MixtureAveraged, &[], &mut s, &mut out);
        assert!((out.diffusivity[0] - ce).abs() < 1e-6 * ce);
        // pure nitrogen: its own viscosity, conductivity and specific heat
        assert!((out.viscosity - mix.gases[1].viscosity(300.0)).abs() < 1e-6 * out.viscosity);
        assert!((out.specific_heat - 1040.0).abs() < 5.0, "c_p {}", out.specific_heat);
        assert!((out.conductivity - 0.0259).abs() < 0.07 * 0.0259, "λ {}", out.conductivity);
        // constant Lewis number: D = λ/(ρ c_p Le)
        mix.evaluate(300.0, 101_325.0, 1.14, &[0.05, 0.95], Diffusion::Lewis { lewis: 1.0 }, &[], &mut s, &mut out);
        assert!((out.diffusivity[0] - out.conductivity / (1.14 * out.specific_heat)).abs() < 1e-15);
    }
}
