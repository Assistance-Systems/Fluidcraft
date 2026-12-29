// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall erosion by particle impacts, and the Grant–Tabakoff rebound.
//!
//! Each law gives the erosion ratio E: the mass a wall loses per mass of particles hitting it
//! (kg/kg), from the impact speed U (m/s) and the impact angle α between the particle's path and
//! the wall (rad; 90° = head on).
//!
//! * DNV-RP-O501 (DNV 2011, "Managing sand production and erosion", Section 7, Eq. 7.1–7.3,
//!   Tables 7-1 and 7-2): E = K U^n F(α) with F(α) = Σ_{i=1..8} (−1)^{i+1} A_i α^i.
//! * Oka, Okamura and Yoshida (2005), Wear 259, 95–101, and Oka and Yoshida (2005), Wear 259,
//!   102–109: E(α) = g(α) E90 with E90 = K Hv^k1 (U/U′)^k2 (D/D′)^k3 in mm³ of wall per kg of
//!   particles, k1 = −0.12, k2 = 2.3 Hv^0.038, k3 = 0.19, U′ = 104 m/s, D′ = 326 µm, and
//!   g(α) = sin(α)^n1 (1 + Hv (1 − sin α))^n2, n1 = 0.71 Hv^0.14, n2 = 2.4 Hv^−0.94 (Hv in GPa).
//! * Finnie (1960), Wear 3, 87–103, ideal cutting with the ratio of vertical to horizontal force
//!   2 and of contact length to cut depth 2: the volume removed per mass of particles is
//!   c U² f(α) / (4 p), with f(α) = sin 2α − 3 sin²α up to tan α = 1/3 and cos²α / 3 above, the
//!   wall's flow stress p (taken as its Vickers hardness) and the share c of ideally cutting
//!   particles.
//!
//! Rebound: Grant and Tabakoff (1975), "Erosion prediction in turbomachinery resulting from
//! environmental solid particles", J. Aircraft 12(5), 471–478: the normal and tangential
//! velocity ratios as cubic polynomials of the impact angle (sand on 2024 aluminium).

use fluidcraft_case::erosion::{ErosionLaw, WallMaterial, SECONDS_PER_YEAR};
use fluidcraft_mesh::geom::{dot, norm, V3};

/// DNV-RP-O501 (2011) Table 7-1: the constants A1 … A8 of the angle function of steel.
pub const DNV_A: [f64; 8] = [9.370, 42.295, 110.864, 175.804, 170.137, 98.398, 31.211, 4.170];

/// The DNV angle function F(α), α in rad (DNV-RP-O501 (2011) Eq. 7.3).
pub fn dnv_angle(alpha: f64) -> f64 {
    let a = alpha.clamp(0.0, std::f64::consts::FRAC_PI_2);
    let mut p = 1.0;
    let mut f = 0.0;
    for (i, c) in DNV_A.iter().enumerate() {
        p *= a;
        f += if i % 2 == 0 { c * p } else { -c * p };
    }
    f.max(0.0)
}

/// Oka's angle function g(α) for a wall of Vickers hardness `hv` (GPa).
pub fn oka_angle(alpha: f64, hv: f64) -> f64 {
    let s = alpha.clamp(0.0, std::f64::consts::FRAC_PI_2).sin();
    let n1 = 0.71 * hv.powf(0.14);
    let n2 = 2.4 * hv.powf(-0.94);
    s.powf(n1) * (1.0 + hv * (1.0 - s)).powf(n2)
}

/// Oka's erosion at normal impact E90, mm³ of wall per kg of particles: speed `u` (m/s),
/// particle diameter `d` (m), wall hardness `hv` (GPa), particle constant `k` (65 for sand).
pub fn oka_normal(u: f64, d: f64, hv: f64, k: f64) -> f64 {
    let k2 = 2.3 * hv.powf(0.038);
    k * hv.powf(-0.12) * (u / 104.0).powf(k2) * (d / 326e-6).powf(0.19)
}

/// Finnie's angle function f(α) (ideal cutting, force ratio 2).
pub fn finnie_angle(alpha: f64) -> f64 {
    let a = alpha.clamp(0.0, std::f64::consts::FRAC_PI_2);
    if a.tan() <= 1.0 / 3.0 {
        (2.0 * a).sin() - 3.0 * a.sin().powi(2)
    } else {
        a.cos().powi(2) / 3.0
    }
}

/// The settings an eroding wall uses: the law, its material and the particle constants.
#[derive(Clone, Debug, PartialEq)]
pub struct WallWear {
    pub law: ErosionLaw,
    pub material: WallMaterial,
    /// Oka's K (mm³/kg).
    pub oka_k: f64,
    /// Finnie's share of ideally cutting particles.
    pub finnie_share: f64,
}

impl WallWear {
    /// The erosion ratio, kg of wall per kg of particles, of a particle of diameter `d` (m)
    /// hitting at speed `u` (m/s) and angle `alpha` (rad from the wall).
    pub fn ratio(&self, u: f64, alpha: f64, d: f64) -> f64 {
        if !(u > 0.0 && u.is_finite()) {
            return 0.0;
        }
        let m = &self.material;
        let e = match self.law {
            ErosionLaw::Dnv => m.k * u.powf(m.n) * dnv_angle(alpha),
            ErosionLaw::Oka => oka_angle(alpha, m.hardness) * oka_normal(u, d, m.hardness, self.oka_k) * 1e-9 * m.density,
            ErosionLaw::Finnie => self.finnie_share * m.density * u * u * finnie_angle(alpha).max(0.0) / (4.0 * m.hardness * 1e9),
        };
        if e.is_finite() {
            e.max(0.0)
        } else {
            0.0
        }
    }
}

/// The angle between velocity `v` and a wall of unit normal `n` (either side), rad.
pub fn impact_angle(v: V3, n: V3) -> f64 {
    let s = norm(v);
    if s <= 0.0 {
        return 0.0;
    }
    (dot(v, n).abs() / s).clamp(0.0, 1.0).asin()
}

/// The Grant–Tabakoff restitution coefficients (normal, tangential) at impact angle `beta` (rad).
pub fn grant_tabakoff(beta: f64) -> (f64, f64) {
    let b = beta.clamp(0.0, std::f64::consts::FRAC_PI_2);
    let en = 0.993 - 1.76 * b + 1.56 * b * b - 0.49 * b * b * b;
    let et = 0.988 - 1.66 * b + 2.11 * b * b - 0.67 * b * b * b;
    (en.clamp(0.0, 1.0), et.clamp(0.0, 1.0))
}

/// Wall thinning rate, mm/year, of an erosion rate `rate` kg/(m² s) on a wall of density `rho`.
pub fn thinning(rate: f64, rho: f64) -> f64 {
    rate / rho.max(1e-300) * 1000.0 * SECONDS_PER_YEAR
}

/// What a wall face has gathered: impacts, eroded mass and the impact statistics.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct FaceWear {
    pub impacts: u32,
    /// Eroded mass, kg (transient) or kg/s (steady).
    pub eroded: f64,
    /// Particle mass that hit, kg or kg/s, and the speed and angle (deg) sums weighted by it.
    pub mass: f64,
    pub speed: f64,
    pub angle: f64,
}

crate::restart::stored!(FaceWear { impacts, eroded, mass, speed, angle });

impl FaceWear {
    pub fn add(&mut self, eroded: f64, mass: f64, speed: f64, angle_deg: f64) {
        self.impacts += 1;
        self.eroded += eroded;
        self.mass += mass;
        self.speed += mass * speed;
        self.angle += mass * angle_deg;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    fn wear(law: ErosionLaw) -> WallWear {
        let material = WallMaterial::preset("stainless_steel_316").unwrap();
        WallWear { law, material, oka_k: 65.0, finnie_share: 0.5 }
    }

    #[test]
    fn dnv_angle_function() {
        // F(0) = 0, F peaks near 1 at about 30° and is about 0.6 head on
        assert_eq!(dnv_angle(0.0), 0.0);
        let peak = (1..90).map(|d| dnv_angle((d as f64).to_radians())).fold(0.0, f64::max);
        assert!((peak - 1.0).abs() < 0.03, "{peak}");
        assert!((dnv_angle(FRAC_PI_2) - 0.58).abs() < 0.02, "{}", dnv_angle(FRAC_PI_2));
    }

    /// One normal and one oblique impact against the formulas written out by hand.
    #[test]
    fn single_impacts_match_the_formulas() {
        let (u, d) = (20.0, 150e-6);
        let a30 = 30f64.to_radians();
        // DNV: K U^n F(α) with K = 2.0e-9, n = 2.6
        let w = wear(ErosionLaw::Dnv);
        let f30: f64 = (0..8).map(|i| if i % 2 == 0 { 1.0 } else { -1.0 } * DNV_A[i] * a30.powi(i as i32 + 1)).sum();
        assert!((w.ratio(u, a30, d) - 2.0e-9 * u.powf(2.6) * f30).abs() < 1e-15);
        assert!((w.ratio(u, FRAC_PI_2, d) / (2.0e-9 * u.powf(2.6) * dnv_angle(FRAC_PI_2)) - 1.0).abs() < 1e-12);
        // Oka on 316 (Hv 1.83 GPa): E90 = 65 Hv^-0.12 (U/104)^(2.3 Hv^0.038) (D/326 µm)^0.19 mm³/kg
        let w = wear(ErosionLaw::Oka);
        let hv: f64 = 1.83;
        let e90 = 65.0 * hv.powf(-0.12) * (u / 104.0).powf(2.3 * hv.powf(0.038)) * (d / 326e-6).powf(0.19);
        assert!((w.ratio(u, FRAC_PI_2, d) - e90 * 1e-9 * 7990.0).abs() < 1e-15);
        let g = a30.sin().powf(0.71 * hv.powf(0.14)) * (1.0 + hv * (1.0 - a30.sin())).powf(2.4 * hv.powf(-0.94));
        assert!((w.ratio(u, a30, d) - g * e90 * 1e-9 * 7990.0).abs() < 1e-15);
        // about 1 mm³ per kg of sand at 20 m/s head on
        assert!((e90 - 1.08).abs() < 0.02, "{e90}");
        // Finnie: none head on, c ρ U² (sin 2α − 3 sin²α) / (4 p) at 15°
        let w = wear(ErosionLaw::Finnie);
        assert!(w.ratio(u, FRAC_PI_2, d).abs() < 1e-20);
        let a15 = 15f64.to_radians();
        let want = 0.5 * 7990.0 * u * u * ((2.0 * a15).sin() - 3.0 * a15.sin().powi(2)) / (4.0 * 1.83e9);
        assert!((w.ratio(u, a15, d) - want).abs() < 1e-15);
        // the two branches of f meet at tan α = 1/3
        let a = (1.0f64 / 3.0).atan();
        assert!((finnie_angle(a - 1e-9) - finnie_angle(a + 1e-9)).abs() < 1e-6);
    }

    #[test]
    fn grant_tabakoff_and_angles() {
        let (en, et) = grant_tabakoff(0.0);
        assert!((en - 0.993).abs() < 1e-12 && (et - 0.988).abs() < 1e-12);
        // head on the normal velocity keeps 18 %; at 45° 34 % of the normal and 66 % of the tangential
        let (en90, _) = grant_tabakoff(FRAC_PI_2);
        assert!((en90 - 0.178).abs() < 1e-3, "{en90}");
        let (en45, et45) = grant_tabakoff(std::f64::consts::FRAC_PI_4);
        assert!((en45 - 0.3356).abs() < 1e-3 && (et45 - 0.6612).abs() < 1e-3, "{en45} {et45}");
        assert!((impact_angle([1.0, 0.0, -1.0], [0.0, 0.0, 1.0]) - std::f64::consts::FRAC_PI_4).abs() < 1e-12);
        // 1e-6 kg/(m² s) on steel: 4.05 mm/year
        assert!((thinning(1e-6, 7800.0) - 4.0459).abs() < 1e-3);
    }
}
