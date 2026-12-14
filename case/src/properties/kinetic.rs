// SPDX-License-Identifier: AGPL-3.0-or-later
//! Kinetic theory of dilute gases: the viscosity of a pure gas and the binary diffusivity of a
//! pair from the Chapman–Enskog solution with the Lennard-Jones (12-6) potential, and the
//! thermal conductivity of a polyatomic gas from its viscosity by Eucken's relations.
//!
//! ```text
//! μ    = 2.6693·10⁻⁶ √(M T) / (σ² Ω_μ(T*))                       Pa·s   (BSL eq. 1.4-14)
//! D_AB = 1.8583·10⁻⁷ √(T³ (1/M_A + 1/M_B)) / (p σ_AB² Ω_D(T*_AB)) m²/s  (BSL eq. 17.3-12)
//! σ_AB = (σ_A + σ_B)/2,  ε_AB = √(ε_A ε_B),  T* = k T / ε          (BSL eqs. 17.3-14, -15)
//! λ    = μ (1.32 c_v + 1.77 R/M)       modified Eucken             (Poling et al. 2001, §10-3)
//! λ    = μ (c_p + 5/4 R/M)             Eucken
//! ```
//!
//! with M in g/mol, T in K, σ in Å and p in atm for the numbers above. The collision
//! integrals Ω_μ = Ω^(2,2)* and Ω_D = Ω^(1,1)* are the fits of Neufeld, Janzen & Aziz (1972),
//! J. Chem. Phys. 57, 1100–1102, good to 0.1 % for 0.3 ≤ T* ≤ 100.
//!
//! The Lennard-Jones parameters are those fitted to viscosity data in Bird, Stewart &
//! Lightfoot, *Transport Phenomena*, 2nd ed. (2002), Table E.1 (H₂, He, Ar, air, N₂, O₂, CO,
//! CO₂, CH₄), and for the gases it lacks, those of Svehla (1962), NASA TR R-132, as tabulated
//! in Poling, Prausnitz & O'Connell, *The Properties of Gases and Liquids*, 5th ed. (2001),
//! Appendix B (H₂O, NH₃, C₃H₈). The 12-6 potential suits non-polar gases; for water vapour and
//! ammonia (polar) the viscosity is within about 10 % and the diffusivities within about 20 %.
//!
//! Written from the textbooks and papers cited, not from any CFD or chemistry code.

/// Lennard-Jones (12-6) parameters of a gas.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LennardJones {
    /// Collision diameter σ, Å.
    pub sigma: f64,
    /// Well depth over Boltzmann's constant ε/k, K.
    pub epsilon: f64,
}

/// The Lennard-Jones parameters of the gases of the library, by gas id
/// ([`crate::species::LIBRARY`]), and of argon (for air as N₂, O₂ and Ar).
pub const LENNARD_JONES: [(&str, LennardJones); 12] = [
    ("air", LennardJones { sigma: 3.617, epsilon: 97.0 }),
    ("n2", LennardJones { sigma: 3.667, epsilon: 99.8 }),
    ("o2", LennardJones { sigma: 3.433, epsilon: 113.0 }),
    ("co2", LennardJones { sigma: 3.996, epsilon: 190.0 }),
    ("h2", LennardJones { sigma: 2.915, epsilon: 38.0 }),
    ("he", LennardJones { sigma: 2.576, epsilon: 10.2 }),
    ("ch4", LennardJones { sigma: 3.780, epsilon: 154.0 }),
    ("nh3", LennardJones { sigma: 2.900, epsilon: 558.3 }),
    ("h2o", LennardJones { sigma: 2.641, epsilon: 809.1 }),
    ("c3h8", LennardJones { sigma: 5.118, epsilon: 237.1 }),
    ("co", LennardJones { sigma: 3.590, epsilon: 110.0 }),
    ("ar", LennardJones { sigma: 3.432, epsilon: 122.4 }),
];

/// The Lennard-Jones parameters of library gas `id` (None: not known).
pub fn lennard_jones(id: &str) -> Option<LennardJones> {
    LENNARD_JONES.iter().find(|(g, _)| *g == id).map(|(_, lj)| *lj)
}

/// Where the Lennard-Jones parameters of gas `id` come from.
pub fn lennard_jones_source(id: &str) -> &'static str {
    match id {
        "nh3" | "h2o" | "c3h8" => "Svehla (1962), NASA TR R-132, in Poling, Prausnitz & O'Connell (2001), Appendix B",
        _ => "Bird, Stewart & Lightfoot (2002), Transport Phenomena, Table E.1",
    }
}

/// The collision integral for viscosity Ω_μ = Ω^(2,2)*(T*) (Neufeld, Janzen & Aziz 1972).
pub fn omega_viscosity(t_star: f64) -> f64 {
    let t = t_star.max(1e-3);
    1.16145 * t.powf(-0.14874) + 0.52487 * (-0.77320 * t).exp() + 2.16178 * (-2.43787 * t).exp()
}

/// The collision integral for diffusion Ω_D = Ω^(1,1)*(T*) (Neufeld, Janzen & Aziz 1972).
pub fn omega_diffusion(t_star: f64) -> f64 {
    let t = t_star.max(1e-3);
    1.06036 * t.powf(-0.15610) + 0.19300 * (-0.47635 * t).exp() + 1.03587 * (-1.52996 * t).exp() + 1.76474 * (-3.89411 * t).exp()
}

/// Viscosity of a dilute gas, Pa·s, from Chapman–Enskog theory: molar mass `m` (kg/mol),
/// temperature `t` (K).
pub fn viscosity(lj: LennardJones, m: f64, t: f64) -> f64 {
    let t = t.max(1.0);
    2.6693e-6 * (1000.0 * m * t).sqrt() / (lj.sigma * lj.sigma * omega_viscosity(t / lj.epsilon))
}

/// Binary diffusivity of two dilute gases, m²/s, from Chapman–Enskog theory: their
/// Lennard-Jones parameters and molar masses (kg/mol), at temperature `t` (K) and pressure `p`
/// (Pa).
pub fn binary_diffusivity(a: LennardJones, ma: f64, b: LennardJones, mb: f64, t: f64, p: f64) -> f64 {
    let t = t.max(1.0);
    let sigma = 0.5 * (a.sigma + b.sigma);
    let eps = (a.epsilon * b.epsilon).sqrt();
    let atm = p / 101_325.0;
    1.8583e-7 * (t * t * t * (1.0 / (1000.0 * ma) + 1.0 / (1000.0 * mb))).sqrt() / (atm * sigma * sigma * omega_diffusion(t / eps))
}

/// Thermal conductivity of a dilute gas, W/(m·K), from its viscosity `mu` (Pa·s), specific heat
/// `cp` (J/(kg·K)) and gas constant `r` = R/M (J/(kg·K)) by the modified Eucken relation
/// λ = μ (1.32 c_v + 1.77 R/M) (Poling et al. 2001, §10-3; for monatomic gases it gives
/// λ = 15/4 μ R/M, the exact result).
pub fn modified_eucken(mu: f64, cp: f64, r: f64) -> f64 {
    mu * (1.32 * (cp - r) + 1.77 * r)
}

/// The same by Eucken's own relation λ = μ (c_p + 5/4 R/M) (Poling et al. 2001, §10-3).
pub fn eucken(mu: f64, cp: f64, r: f64) -> f64 {
    mu * (cp + 1.25 * r)
}

/// The temperatures (K) over which the collision-integral fits hold for gas `lj`:
/// 0.3 ≤ T* ≤ 100.
pub fn range(lj: LennardJones) -> (f64, f64) {
    (0.3 * lj.epsilon, 100.0 * lj.epsilon)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs()
    }

    /// The collision integral for diffusion at the T* of Bird, Stewart & Lightfoot (2002),
    /// Example 17.3-2 (κT/ε_AB = 2.048): Ω_D = 1.067 from their Table E.2.
    #[test]
    fn collision_integral_of_the_textbook_example() {
        assert!(near(omega_diffusion(296.1 / (110.0f64 * 190.0).sqrt()), 1.067, 1e-3), "{}", omega_diffusion(2.048));
        // both fall with T* towards the hard-sphere value 1
        assert!(omega_viscosity(1.0) > omega_viscosity(3.0) && omega_viscosity(3.0) > omega_viscosity(30.0));
        assert!(omega_diffusion(1.0) > omega_diffusion(3.0) && omega_diffusion(3.0) > omega_diffusion(30.0));
    }

    /// Bird, Stewart & Lightfoot (2002), Example 17.3-2: CO–CO₂ at 296.1 K and 1 atm,
    /// D_AB = 0.149 cm²/s by Chapman–Enskog (σ_AB = 3.793 Å, ε_AB/k = 144.6 K,
    /// Ω_D = 1.067); measured 0.152 cm²/s.
    #[test]
    fn binary_diffusivity_of_the_textbook_example() {
        let co = lennard_jones("co").unwrap();
        let co2 = lennard_jones("co2").unwrap();
        let d = binary_diffusivity(co, 0.028_01, co2, 0.044_01, 296.1, 101_325.0);
        assert!(near(d, 0.149e-4, 5e-3), "D = {d} m²/s");
        // symmetric, and D ∝ 1/p
        assert_eq!(d, binary_diffusivity(co2, 0.044_01, co, 0.028_01, 296.1, 101_325.0));
        assert!(near(binary_diffusivity(co, 0.028_01, co2, 0.044_01, 296.1, 2.0 * 101_325.0), 0.5 * d, 1e-12));
    }

    /// Viscosities of N₂ and H₂ at 300 K against Incropera & DeWitt, Table A.4 (178.2 and
    /// 89.6 μPa·s): within 2 %.
    #[test]
    fn viscosity_of_nitrogen_and_hydrogen() {
        let n2 = viscosity(lennard_jones("n2").unwrap(), 0.028_013_4, 300.0);
        let h2 = viscosity(lennard_jones("h2").unwrap(), 0.002_015_88, 300.0);
        assert!(near(n2, 1.782e-5, 0.02), "N2 {n2}");
        assert!(near(h2, 8.96e-6, 0.02), "H2 {h2}");
    }

    /// A monatomic gas (c_v = 3/2 R/M): both Eucken relations give 15/4 μ R/M.
    #[test]
    fn eucken_relations_agree_for_a_monatomic_gas() {
        let (mu, r) = (2.0e-5, 208.13);
        let exact = 3.75 * mu * r;
        assert!(near(modified_eucken(mu, 2.5 * r, r), exact, 1e-12));
        assert!(near(eucken(mu, 2.5 * r, r), exact, 1e-12));
    }
}
