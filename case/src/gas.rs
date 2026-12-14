// SPDX-License-Identifier: AGPL-3.0-or-later
//! Gas properties and the relations of compressible flow: equations of state, viscosity that
//! changes with temperature, isentropic flow, normal and oblique shocks, Prandtl–Meyer expansion
//! and (in [`riemann`]) the exact solution of the shock tube.
//!
//! These are the thermodynamics under FluidCraft's compressible solvers, and the exact answers
//! its validation cases are checked against. Everything is in SI units: pressure in Pa,
//! temperature in K, density in kg/m³, energy per mass in J/kg.
//!
//! Written from textbook relations (Anderson, *Modern Compressible Flow*; Toro, *Riemann Solvers
//! and Numerical Methods for Fluid Dynamics*), not from any CFD code.

pub mod riemann;

use serde::{Deserialize, Serialize};

/// Universal gas constant, J/(mol K).
pub const R_UNIVERSAL: f64 = 8.314_462_618;

/// A calorically perfect ideal gas: p = ρ R T with constant specific heats.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct IdealGas {
    /// Ratio of specific heats c_p/c_v (1.4 for air).
    pub gamma: f64,
    /// Specific gas constant R = R_universal / molar mass, J/(kg K) (287.05 for air).
    pub gas_constant: f64,
}

impl IdealGas {
    /// Dry air: γ 1.4, R 287.05 J/(kg K) (molar mass 28.965 g/mol).
    pub const AIR: IdealGas = IdealGas {
        gamma: 1.4,
        gas_constant: 287.05,
    };

    /// A gas from its molar mass in kg/mol and γ.
    pub fn from_molar_mass(molar_mass: f64, gamma: f64) -> IdealGas {
        IdealGas {
            gamma,
            gas_constant: R_UNIVERSAL / molar_mass,
        }
    }

    /// Specific heat at constant pressure, J/(kg K).
    pub fn cp(&self) -> f64 {
        self.gamma * self.gas_constant / (self.gamma - 1.0)
    }
    /// Specific heat at constant volume, J/(kg K).
    pub fn cv(&self) -> f64 {
        self.gas_constant / (self.gamma - 1.0)
    }
    pub fn density(&self, p: f64, t: f64) -> f64 {
        p / (self.gas_constant * t)
    }
    pub fn pressure(&self, rho: f64, t: f64) -> f64 {
        rho * self.gas_constant * t
    }
    pub fn temperature(&self, p: f64, rho: f64) -> f64 {
        p / (rho * self.gas_constant)
    }
    /// Speed of sound √(γ R T), m/s.
    pub fn sound_speed(&self, t: f64) -> f64 {
        (self.gamma * self.gas_constant * t).sqrt()
    }
    /// Internal energy per mass c_v T, J/kg.
    pub fn internal_energy(&self, t: f64) -> f64 {
        self.cv() * t
    }
    /// Enthalpy per mass c_p T, J/kg.
    pub fn enthalpy(&self, t: f64) -> f64 {
        self.cp() * t
    }
    /// Pressure from density and internal energy per mass: (γ − 1) ρ e.
    pub fn pressure_from_energy(&self, rho: f64, e: f64) -> f64 {
        (self.gamma - 1.0) * rho * e
    }
}

/// The stiffened-gas equation of state, p = (γ − 1) ρ e − γ p∞: a liquid made to behave like a
/// gas squeezed by the extra pressure p∞. With p∞ = 0 it is the ideal gas. The usual choice for
/// liquid water in shock and impact problems is γ 4.4, p∞ 6e8 Pa ([`StiffenedGas::WATER`]).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StiffenedGas {
    pub gamma: f64,
    /// Stiffening pressure p∞, Pa.
    pub p_inf: f64,
}

impl StiffenedGas {
    /// Liquid water: γ 4.4, p∞ 6e8 Pa (Saurel & Abgrall 1999). Gives a speed of sound of about
    /// 1625 m/s at 1000 kg/m³ and 1 bar.
    pub const WATER: StiffenedGas = StiffenedGas {
        gamma: 4.4,
        p_inf: 6.0e8,
    };

    pub fn pressure(&self, rho: f64, e: f64) -> f64 {
        (self.gamma - 1.0) * rho * e - self.gamma * self.p_inf
    }
    pub fn internal_energy(&self, rho: f64, p: f64) -> f64 {
        (p + self.gamma * self.p_inf) / ((self.gamma - 1.0) * rho)
    }
    /// Speed of sound √(γ (p + p∞) / ρ), m/s.
    pub fn sound_speed(&self, rho: f64, p: f64) -> f64 {
        (self.gamma * (p + self.p_inf) / rho).sqrt()
    }
}

/// Dynamic viscosity as a function of temperature.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Viscosity {
    /// The same at every temperature, Pa s.
    Constant { mu: f64 },
    /// Sutherland's law μ = μ_ref (T/T_ref)^{3/2} (T_ref + S)/(T + S).
    Sutherland { mu_ref: f64, t_ref: f64, s: f64 },
    /// A polynomial in T (the first `n` of `coefficients`, ascending powers, kelvin) for T
    /// between `t_min` and `t_max`; the end values hold outside.
    Polynomial { coefficients: [f64; crate::property_law::MAX_COEFFICIENTS], n: usize, t_min: f64, t_max: f64 },
    /// Linear interpolation in the first `n` of `points` (T, μ), clamped at the ends.
    Table { points: [[f64; 2]; crate::property_law::MAX_POINTS], n: usize },
    /// Power law μ = μ_ref (T/T_ref)^n.
    PowerLaw { mu_ref: f64, t_ref: f64, n: f64 },
    /// Chapman–Enskog kinetic theory of a dilute gas: molar mass (kg/mol), Lennard-Jones σ (Å)
    /// and ε/k (K) ([`crate::properties::kinetic`]).
    KineticTheory { molar_mass: f64, sigma: f64, epsilon: f64 },
    /// The reference correlation of a fluid's viscosity ([`crate::properties::Fluid`]).
    Reference { fluid: crate::properties::Fluid },
}

impl Viscosity {
    /// Sutherland's law for air: μ_ref 1.716e-5 Pa s at 273.15 K, S 110.4 K.
    pub const AIR: Viscosity = Viscosity::Sutherland {
        mu_ref: 1.716e-5,
        t_ref: 273.15,
        s: 110.4,
    };

    /// μ at `t` K, Pa s.
    pub fn at(&self, t: f64) -> f64 {
        match *self {
            Viscosity::Constant { mu } => mu,
            Viscosity::Sutherland { mu_ref, t_ref, s } => mu_ref * (t / t_ref).powf(1.5) * (t_ref + s) / (t + s),
            Viscosity::Polynomial { coefficients, n, t_min, t_max } => {
                let t = t.clamp(t_min, t_max);
                coefficients[..n.min(coefficients.len())].iter().rev().fold(0.0, |acc, c| acc * t + c)
            }
            Viscosity::Table { points, n } => {
                let p = &points[..n.min(points.len())];
                match (p.first(), p.last()) {
                    (Some(a), _) if t <= a[0] => a[1],
                    (_, Some(b)) if t >= b[0] => b[1],
                    (Some(_), Some(_)) => {
                        let i = p.partition_point(|q| q[0] <= t);
                        let (a, b) = (p[i - 1], p[i]);
                        a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0])
                    }
                    _ => 0.0,
                }
            }
            Viscosity::PowerLaw { mu_ref, t_ref, n } => mu_ref * (t.max(1.0) / t_ref).powf(n),
            Viscosity::KineticTheory { molar_mass, sigma, epsilon } => crate::properties::kinetic::viscosity(crate::properties::kinetic::LennardJones { sigma, epsilon }, molar_mass, t),
            Viscosity::Reference { fluid } => fluid.value(crate::property_law::Property::Viscosity, t),
        }
    }
}

// ------------------------------------------------------------------ isentropic flow

/// T₀/T at Mach `m`: 1 + (γ − 1)/2 M².
pub fn total_temperature_ratio(gamma: f64, m: f64) -> f64 {
    1.0 + 0.5 * (gamma - 1.0) * m * m
}

/// p₀/p at Mach `m` for isentropic flow.
pub fn total_pressure_ratio(gamma: f64, m: f64) -> f64 {
    total_temperature_ratio(gamma, m).powf(gamma / (gamma - 1.0))
}

/// ρ₀/ρ at Mach `m` for isentropic flow.
pub fn total_density_ratio(gamma: f64, m: f64) -> f64 {
    total_temperature_ratio(gamma, m).powf(1.0 / (gamma - 1.0))
}

/// Mach number from the ratio of static to total pressure p/p₀ (isentropic).
pub fn mach_from_pressure_ratio(gamma: f64, p_over_p0: f64) -> f64 {
    let t0_over_t = p_over_p0.powf(-(gamma - 1.0) / gamma);
    (2.0 * (t0_over_t - 1.0) / (gamma - 1.0)).max(0.0).sqrt()
}

/// Area over the sonic-throat area A/A* at Mach `m` (quasi-one-dimensional isentropic flow).
pub fn area_ratio(gamma: f64, m: f64) -> f64 {
    let e = (gamma + 1.0) / (2.0 * (gamma - 1.0));
    (2.0 / (gamma + 1.0) * total_temperature_ratio(gamma, m)).powf(e) / m
}

/// Mach number at area ratio A/A* ≥ 1, on the subsonic or the supersonic branch.
pub fn mach_from_area_ratio(gamma: f64, a_over_astar: f64, supersonic: bool) -> f64 {
    let (lo, hi) = if supersonic { (1.0, 100.0) } else { (1e-9, 1.0) };
    // A/A* falls towards M = 1 on both branches
    bisect(lo, hi, |m| {
        let r = area_ratio(gamma, m) - a_over_astar;
        if supersonic {
            r
        } else {
            -r
        }
    })
}

// ------------------------------------------------------------------ shocks

/// The state behind a normal shock, as ratios to the state in front.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormalShock {
    /// Mach number behind the shock.
    pub mach: f64,
    pub pressure_ratio: f64,
    pub density_ratio: f64,
    pub temperature_ratio: f64,
    /// Total pressure behind over total pressure in front (the loss).
    pub total_pressure_ratio: f64,
}

/// A normal shock in a flow at Mach `m1` > 1.
pub fn normal_shock(gamma: f64, m1: f64) -> NormalShock {
    let g = gamma;
    let m1s = m1 * m1;
    let m2 = ((1.0 + 0.5 * (g - 1.0) * m1s) / (g * m1s - 0.5 * (g - 1.0))).sqrt();
    let pr = 1.0 + 2.0 * g / (g + 1.0) * (m1s - 1.0);
    let rr = (g + 1.0) * m1s / ((g - 1.0) * m1s + 2.0);
    let tr = pr / rr;
    let p0r = pr * total_pressure_ratio(g, m2) / total_pressure_ratio(g, m1);
    NormalShock {
        mach: m2,
        pressure_ratio: pr,
        density_ratio: rr,
        temperature_ratio: tr,
        total_pressure_ratio: p0r,
    }
}

/// Flow turning angle θ (rad) of an oblique shock at wave angle `beta` (rad) in a flow at Mach `m1`.
pub fn oblique_deflection(gamma: f64, m1: f64, beta: f64) -> f64 {
    let ms = m1 * m1;
    let sb = beta.sin();
    let num = 2.0 / beta.tan() * (ms * sb * sb - 1.0);
    let den = ms * (gamma + (2.0 * beta).cos()) + 2.0;
    (num / den).atan()
}

/// The largest turning angle an attached oblique shock can make at Mach `m1`, and its wave
/// angle: (θ_max, β at θ_max), in radians.
pub fn max_deflection(gamma: f64, m1: f64) -> (f64, f64) {
    let (mut a, mut b) = ((1.0 / m1).asin(), std::f64::consts::FRAC_PI_2);
    let phi = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..200 {
        let c = b - phi * (b - a);
        let d = a + phi * (b - a);
        if oblique_deflection(gamma, m1, c) > oblique_deflection(gamma, m1, d) {
            b = d;
        } else {
            a = c;
        }
    }
    let beta = 0.5 * (a + b);
    (oblique_deflection(gamma, m1, beta), beta)
}

/// The state behind an oblique shock.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ObliqueShock {
    /// Wave angle β, rad.
    pub beta: f64,
    /// Mach number behind the shock.
    pub mach: f64,
    pub pressure_ratio: f64,
    pub density_ratio: f64,
    pub temperature_ratio: f64,
    pub total_pressure_ratio: f64,
}

/// The weak (or, with `strong`, the strong) oblique shock that turns a flow at Mach `m1` by
/// `theta` rad, as on a wedge or a compression ramp. None when θ exceeds the largest turning
/// angle: the shock then stands detached ahead of the body.
pub fn oblique_shock(gamma: f64, m1: f64, theta: f64, strong: bool) -> Option<ObliqueShock> {
    let (theta_max, beta_max) = max_deflection(gamma, m1);
    if theta > theta_max || m1 <= 1.0 {
        return None;
    }
    let beta = if strong {
        bisect(beta_max, std::f64::consts::FRAC_PI_2, |b| {
            theta - oblique_deflection(gamma, m1, b)
        })
    } else {
        bisect((1.0 / m1).asin(), beta_max, |b| {
            oblique_deflection(gamma, m1, b) - theta
        })
    };
    let n = normal_shock(gamma, m1 * beta.sin());
    Some(ObliqueShock {
        beta,
        mach: n.mach / (beta - theta).sin(),
        pressure_ratio: n.pressure_ratio,
        density_ratio: n.density_ratio,
        temperature_ratio: n.temperature_ratio,
        total_pressure_ratio: n.total_pressure_ratio,
    })
}

/// Prandtl–Meyer function ν(M), rad: the angle a supersonic flow at Mach 1 turns through in an
/// isentropic expansion to Mach `m`.
pub fn prandtl_meyer(gamma: f64, m: f64) -> f64 {
    let k = ((gamma + 1.0) / (gamma - 1.0)).sqrt();
    let s = (m * m - 1.0).max(0.0).sqrt();
    k * (s / k).atan() - s.atan()
}

/// Mach number after a supersonic flow at `m1` turns around a convex corner by `theta` rad.
pub fn expansion_mach(gamma: f64, m1: f64, theta: f64) -> f64 {
    let target = prandtl_meyer(gamma, m1) + theta;
    bisect(1.0, 1e3, |m| prandtl_meyer(gamma, m) - target)
}

/// Root of an increasing-through-zero `f` between `lo` (f < 0) and `hi` (f > 0).
fn bisect(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo <= 1e-15 * hi.abs().max(1.0) {
            break;
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * b.abs().max(1e-300)
    }
    const DEG: f64 = std::f64::consts::PI / 180.0;

    #[test]
    fn air_at_sea_level() {
        let air = IdealGas::AIR;
        assert!(close(air.cp(), 1004.675, 1e-6));
        assert!(close(air.sound_speed(288.15), 340.29, 1e-4));
        assert!(close(air.density(101_325.0, 288.15), 1.225, 1e-3));
        // Sutherland: 1.789e-5 Pa s at 288.15 K
        assert!(close(Viscosity::AIR.at(288.15), 1.789e-5, 2e-3));
        assert!(close(
            IdealGas::from_molar_mass(0.028965, 1.4).gas_constant,
            287.05,
            1e-3
        ));
    }

    #[test]
    fn water_as_stiffened_gas() {
        let w = StiffenedGas::WATER;
        let c = w.sound_speed(1000.0, 1e5);
        assert!(c > 1600.0 && c < 1650.0, "{c}");
        let e = w.internal_energy(1000.0, 1e5);
        assert!(close(w.pressure(1000.0, e), 1e5, 1e-9));
    }

    #[test]
    fn isentropic_tables() {
        // Anderson, Modern Compressible Flow, App. A, γ = 1.4
        assert!(close(total_pressure_ratio(1.4, 2.0), 7.824, 1e-3));
        assert!(close(total_temperature_ratio(1.4, 2.0), 1.8, 1e-12));
        assert!(close(total_density_ratio(1.4, 2.0), 4.347, 1e-3));
        assert!(close(area_ratio(1.4, 2.0), 1.6875, 1e-4));
        assert!(close(area_ratio(1.4, 1.0), 1.0, 1e-12));
        assert!(close(mach_from_area_ratio(1.4, 1.6875, true), 2.0, 1e-9));
        assert!(close(mach_from_area_ratio(1.4, 1.6875, false), 0.3722, 1e-3));
        assert!(close(mach_from_pressure_ratio(1.4, 1.0 / 7.824), 2.0, 1e-4));
    }

    #[test]
    fn normal_shock_at_mach_2() {
        let n = normal_shock(1.4, 2.0);
        assert!(close(n.mach, 0.5774, 1e-4));
        assert!(close(n.pressure_ratio, 4.5, 1e-12));
        assert!(close(n.density_ratio, 2.6667, 1e-4));
        assert!(close(n.temperature_ratio, 1.6875, 1e-4));
        assert!(close(n.total_pressure_ratio, 0.7209, 1e-3));
    }

    #[test]
    fn oblique_shock_on_a_wedge() {
        // M 2, θ 10°: β 39.31°, M₂ 1.64 (θ-β-M chart / tables)
        let s = oblique_shock(1.4, 2.0, 10.0 * DEG, false).unwrap();
        assert!(close(s.beta / DEG, 39.31, 1e-3), "{}", s.beta / DEG);
        assert!(close(s.mach, 1.641, 2e-3), "{}", s.mach);
        assert!(close(s.pressure_ratio, 1.707, 2e-3), "{}", s.pressure_ratio);
        assert!(close(oblique_deflection(1.4, 2.0, s.beta), 10.0 * DEG, 1e-9));
        // largest turning at M 2 is about 22.97°
        let (tm, _) = max_deflection(1.4, 2.0);
        assert!(close(tm / DEG, 22.97, 1e-3), "{}", tm / DEG);
        assert!(oblique_shock(1.4, 2.0, 25.0 * DEG, false).is_none());
        let strong = oblique_shock(1.4, 2.0, 10.0 * DEG, true).unwrap();
        assert!(strong.beta > s.beta && strong.mach < 1.0);
    }

    #[test]
    fn prandtl_meyer_expansion() {
        assert!(close(prandtl_meyer(1.4, 2.0) / DEG, 26.38, 1e-3));
        assert!(close(expansion_mach(1.4, 2.0, 0.0), 2.0, 1e-9));
        // 26.38° + 10° = 36.38° -> M ≈ 2.385
        assert!(close(expansion_mach(1.4, 2.0, 10.0 * DEG), 2.385, 2e-3));
    }
}
