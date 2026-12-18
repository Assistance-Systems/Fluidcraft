// SPDX-License-Identifier: AGPL-3.0-or-later
//! Temperature-dependent properties of the two fluids of a free-surface run.
//!
//! Each fluid's viscosity μ(T), conductivity k(T) and specific heat c_p(T) follow the laws of
//! its material (`Material.laws`, [`fluidcraft_case::property_law`]), as in the pressure-based
//! solver ([`crate::properties`]); the densities stay constant per fluid. The mixture takes the
//! fluids' properties by the volume fraction, as it does with constant ones:
//!
//! * momentum: μ = α μ_l(T) + (1 − α) μ_g(T) in the cells and on the boundary faces, and the
//!   wall shear with it;
//! * energy ([`super::heat`]): the conductivity of each fluid in the laminate rule, and the
//!   specific heats through the enthalpy h_k(T) = ∫ c_p,k dT of each fluid's law, so the
//!   energy equation conserves ρ h of the two fluids (see [`super::heat::VofHeat::solve`]);
//! * turbulence ([`crate::local_viscosity`]): the liquid's ν = μ_l(T)/ρ_l in every cell and on
//!   every wall face.
//!
//! The viscosity, conductivity and specific heat each act only when the material has a law for
//! it other than `constant`; the others keep the material's constants. With no law at all there
//! is no [`PhaseLaws`], and nothing changes (bit for bit). The temperature is the heat
//! equation's, so laws need heat; without it the properties stay constant.

use fluidcraft_case::properties::{self as cp, State};
use fluidcraft_case::property_law::{Property, PropertyLaw};
use fluidcraft_case::setup::Material;

/// The laws of the liquid and the gas of a free-surface run.
#[derive(Clone, Debug)]
pub struct PhaseLaws {
    /// The liquid and the gas, with the laws evaluated (a material without a law of the
    /// viscosity keeps its constant one: its Sutherland setting is for the density-based solver).
    mats: [Material; 2],
    /// Which of (viscosity, conductivity, specific heat) follows a law, for the liquid and the gas.
    act: [[bool; 3]; 2],
    /// The temperature the enthalpies count from, K.
    t_ref: f64,
}

fn acts(m: &Material, p: Property) -> bool {
    m.laws.law(p).is_some_and(|l| *l != PropertyLaw::Constant) && m.laws.problem().is_none()
}

impl PhaseLaws {
    /// The laws of `liquid` and `gas`, enthalpies counted from `t_ref` K; None when neither has
    /// a law of the viscosity, the conductivity or the specific heat.
    pub fn new(liquid: &Material, gas: &Material, t_ref: f64) -> Option<PhaseLaws> {
        let eval = |m: &Material| if m.laws.viscosity.is_some() { m.clone() } else { Material { sutherland: None, ..m.clone() } };
        let flags = |m: &Material| [acts(m, Property::Viscosity) && m.non_newtonian.is_none(), acts(m, Property::Conductivity), acts(m, Property::SpecificHeat)];
        let act = [flags(liquid), flags(gas)];
        if !act.iter().flatten().any(|&a| a) {
            return None;
        }
        Some(PhaseLaws { mats: [eval(liquid), eval(gas)], act, t_ref })
    }

    /// Whether fluid `k` (0: liquid, 1: gas)'s viscosity follows a law.
    pub fn viscosity_acts(&self) -> bool {
        self.act[0][0] || self.act[1][0]
    }

    pub fn conductivity_acts(&self) -> bool {
        self.act[0][1] || self.act[1][1]
    }

    pub fn specific_heat_acts(&self) -> bool {
        self.act[0][2] || self.act[1][2]
    }

    /// Dynamic viscosity of fluid `k` at `t` K, Pa·s.
    pub fn viscosity(&self, k: usize, t: f64) -> f64 {
        if self.act[k][0] {
            State::at(&self.mats[k], t).viscosity
        } else {
            self.mats[k].viscosity
        }
    }

    /// Thermal conductivity of fluid `k` at `t` K, W/(m K); `constant` if it has no law.
    pub fn conductivity(&self, k: usize, t: f64, constant: f64) -> f64 {
        if self.act[k][1] {
            State::at(&self.mats[k], t).conductivity
        } else {
            constant
        }
    }

    /// Specific heat of fluid `k` at `t` K, J/(kg K); `constant` if it has no law.
    pub fn specific_heat(&self, k: usize, t: f64, constant: f64) -> f64 {
        if self.act[k][2] {
            State::at(&self.mats[k], t).specific_heat
        } else {
            constant
        }
    }

    /// Sensible enthalpy of fluid `k` at `t` K from `t_ref`, ∫ c_p dT, J/kg; `constant` is the
    /// specific heat of a fluid without a law.
    pub fn enthalpy(&self, k: usize, t: f64, constant: f64) -> f64 {
        if self.act[k][2] {
            cp::enthalpy(&self.mats[k], t) - cp::enthalpy(&self.mats[k], self.t_ref)
        } else {
            constant * (t - self.t_ref)
        }
    }

    /// The specific heat averaged over [t_ref, t]: h/(t − t_ref), c_p(t_ref) at t = t_ref.
    pub fn secant_specific_heat(&self, k: usize, t: f64, constant: f64) -> f64 {
        if !self.act[k][2] {
            return constant;
        }
        let d = t - self.t_ref;
        if d.abs() < 1e-9 {
            self.specific_heat(k, self.t_ref, constant)
        } else {
            self.enthalpy(k, t, constant) / d
        }
    }

    /// The mixture viscosity α μ_l(T) + (1 − α) μ_g(T), Pa·s.
    pub fn mixture_viscosity(&self, alpha: f64, t: f64) -> f64 {
        let a = alpha.clamp(0.0, 1.0);
        a * self.viscosity(0, t) + (1.0 - a) * self.viscosity(1, t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::properties::Fluid;
    use fluidcraft_case::setup::material;

    fn water_with_law() -> Material {
        let mut w = material("Water").unwrap();
        w.laws.viscosity = Some(PropertyLaw::Reference { fluid: Fluid::Water });
        w
    }

    #[test]
    fn no_laws_no_object() {
        assert!(PhaseLaws::new(&material("Water").unwrap(), &material("Air").unwrap(), 293.15).is_none());
    }

    #[test]
    fn the_liquids_viscosity_follows_its_law_and_the_gas_keeps_its_constant() {
        let (w, a) = (water_with_law(), material("Air").unwrap());
        let l = PhaseLaws::new(&w, &a, 293.15).unwrap();
        assert!(l.viscosity_acts() && !l.conductivity_acts() && !l.specific_heat_acts());
        let (cold, hot) = (l.viscosity(0, 293.15), l.viscosity(0, 353.15));
        assert!(cold / hot > 2.0 && cold / hot < 3.0, "{}", cold / hot);
        // air has a Sutherland setting for the density-based solver, which does not act here
        assert_eq!(l.viscosity(1, 400.0), a.viscosity);
        // a mixture of half and half
        let mu = l.mixture_viscosity(0.5, 293.15);
        assert!((mu - 0.5 * (cold + a.viscosity)).abs() < 1e-15);
        // constants for what has no law
        assert_eq!(l.conductivity(0, 350.0, 0.6), 0.6);
        assert!((l.enthalpy(0, 303.15, 4182.0) - 41820.0).abs() < 1e-9);
        assert!((l.secant_specific_heat(0, 303.15, 4182.0) - 4182.0).abs() < 1e-9);
    }

    #[test]
    fn a_specific_heat_law_gives_the_enthalpy_by_integration() {
        let mut w = material("Water").unwrap();
        w.laws.specific_heat = Some(PropertyLaw::Table { points: vec![(300.0, 4000.0), (400.0, 5000.0)] });
        let l = PhaseLaws::new(&w, &material("Air").unwrap(), 300.0).unwrap();
        // c_p rises linearly from 4000 to 5000: ∫ over 300..400 is 4500 * 100
        assert!((l.enthalpy(0, 400.0, 4182.0) - 450_000.0).abs() < 1e-6 * 450_000.0);
        assert!((l.secant_specific_heat(0, 400.0, 4182.0) - 4500.0).abs() < 1e-3);
        assert!((l.secant_specific_heat(0, 300.0, 4182.0) - 4000.0).abs() < 1e-9);
    }
}
