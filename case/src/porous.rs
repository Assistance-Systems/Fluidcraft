// SPDX-License-Identifier: AGPL-3.0-or-later
//! Formulas of porous media and nets, shared by the case check, the solvers, Studio and the
//! advisor: Ergun's packed-bed resistance, the fit of measured pressure drops, the solidity of a
//! net and the force coefficients of screen models.
//!
//! **Porous media** (Darcy–Forchheimer). The pressure falls along principal direction k by
//!
//! ```text
//! −dp/dx_k = μ D_k u_k + ½ ρ C2_k |u| u_k
//! ```
//!
//! with the viscous resistance `D = 1/K` (1/m², K the permeability) and the inertial resistance
//! `C2` (1/m), u the superficial velocity (the flow rate per unit of the whole cross-section,
//! solid included). This is the form of the Fluent theory guide ("Porous media conditions");
//! STAR-CCM+ writes the same law with dimensional coefficients, `P_v = μ D` (kg/m³s) and
//! `P_i = ½ ρ C2` (kg/m⁴).
//!
//! **Nets and screens.** A net is a thin screen of twines: its force per unit of net area is
//! `½ ρ U² (C_D e_D + C_L e_L)`, with drag along the flow and lift across it, the coefficients
//! functions of the net's solidity `Sn` (the share of the outline area the twines cover), the
//! angle θ between the flow and the net's normal, and for the Reynolds-dependent model the twine
//! Reynolds number.

/// Ergun's packed-bed coefficients (viscous 1/K in 1/m², inertial C2 in 1/m) for spheres of
/// diameter `d` (m) at porosity `eps`:
///
/// ```text
/// 1/K = 150 (1 − ε)² / (ε³ d²),   C2 = 3.5 (1 − ε) / (ε³ d)
/// ```
///
/// from Δp/L = 150 μ (1 − ε)² u / (ε³ d²) + 1.75 ρ (1 − ε) u² / (ε³ d), u the superficial
/// velocity. Ergun, S. (1952), Fluid flow through packed columns, Chem. Eng. Prog. 48(2), 89–94.
pub fn ergun(d: f64, eps: f64) -> (f64, f64) {
    let e3 = eps.powi(3);
    (150.0 * (1.0 - eps).powi(2) / (e3 * d * d), 3.5 * (1.0 - eps) / (e3 * d))
}

/// Problems of an Ergun packed bed.
pub fn ergun_problem(d: f64, eps: f64) -> Option<String> {
    if !(d.is_finite() && d > 0.0) {
        return Some("the particle diameter must be above 0 m".into());
    }
    if !(eps.is_finite() && eps > 0.0 && eps < 1.0) {
        return Some("a packed bed needs a porosity above 0 and below 1".into());
    }
    None
}

/// The pressure-drop law `Δp/L = a·u + b·u²` (a in Pa·s/m², b in Pa·s²/m³) through measured
/// points `(velocity m/s, pressure drop Pa)` of a sample `thickness` m thick, by least squares
/// with a, b ≥ 0. Two points give the law through both. A single point, or points that a
/// positive pair cannot follow, give the best one-term law (inertial if it fits better).
pub fn fit_pressure_drop(points: &[[f64; 2]], thickness: f64) -> Result<(f64, f64), String> {
    if !(thickness.is_finite() && thickness > 0.0) {
        return Err("the sample thickness must be above 0 m".into());
    }
    if points.is_empty() {
        return Err("give at least one measured point (velocity, pressure drop)".into());
    }
    if points.iter().any(|p| !(p[0].is_finite() && p[1].is_finite() && p[0] > 0.0 && p[1] > 0.0)) {
        return Err("each measured point needs a velocity and a pressure drop above zero".into());
    }
    let y: Vec<f64> = points.iter().map(|p| p[1] / thickness).collect();
    let u: Vec<f64> = points.iter().map(|p| p[0]).collect();
    // normal equations of min Σ (a u + b u² − y)²
    let s = |f: &dyn Fn(usize) -> f64| (0..u.len()).map(f).sum::<f64>();
    let (s2, s3, s4) = (s(&|i| u[i].powi(2)), s(&|i| u[i].powi(3)), s(&|i| u[i].powi(4)));
    let (sy1, sy2) = (s(&|i| y[i] * u[i]), s(&|i| y[i] * u[i] * u[i]));
    let det = s2 * s4 - s3 * s3;
    let distinct = u.iter().any(|v| (v - u[0]).abs() > 1e-9 * u[0].abs());
    if distinct && det > 1e-12 * s2 * s4 {
        let a = (sy1 * s4 - sy2 * s3) / det;
        let b = (s2 * sy2 - s3 * sy1) / det;
        if a >= 0.0 && b >= 0.0 {
            return Ok((a, b));
        }
    }
    // one term: the better of a pure viscous and a pure inertial law
    let a = sy1 / s2;
    let b = sy2 / s4;
    let err = |a: f64, b: f64| s(&|i| (a * u[i] + b * u[i] * u[i] - y[i]).powi(2));
    Ok(if !distinct || err(0.0, b) <= err(a, 0.0) { (0.0, b) } else { (a, 0.0) })
}

/// The viscous (1/K, 1/m²) and inertial (C2, 1/m) resistances of the law `Δp/L = a u + b u²`
/// in a fluid of kinematic viscosity `nu` (m²/s) and density `rho` (kg/m³): 1/K = a/μ,
/// C2 = 2b/ρ.
pub fn coefficients_of_law(a: f64, b: f64, nu: f64, rho: f64) -> (f64, f64) {
    (a / (nu * rho), 2.0 * b / rho)
}

/// Solidity of a knotless square-mesh net from its twine diameter `d` and mesh bar length `l`
/// (knot to knot, half the stretched mesh size): the share of the outline area the twines
/// cover, `Sn = 2 d/l − (d/l)²` (the two sets of twines, less their overlap). As in Martin,
/// Kamath, Wang & Bihs (2021), Modelling open ocean aquaculture structures using CFD and a
/// simulation-based screen force model, MARINE 2021, eq. 8.
pub fn net_solidity(d: f64, l: f64) -> f64 {
    let r = (d / l).min(1.0);
    2.0 * r - r * r
}

/// The screen models a net's force coefficients come from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ScreenModel {
    /// Løland (1991): drag and lift from the solidity and the angle, fitted to towing tests of
    /// net panels; no Reynolds-number dependence.
    #[default]
    Loland,
    /// The drag at normal incidence from the solidity and the drag of a twine (a circular
    /// cylinder) at the twine Reynolds number, after Kristiansen & Faltinsen (2012); the angle
    /// dependence and the lift of Løland (1991), scaled to that drag.
    KristiansenFaltinsen,
}

impl ScreenModel {
    pub fn label(self) -> &'static str {
        match self {
            ScreenModel::Loland => "Løland (1991)",
            ScreenModel::KristiansenFaltinsen => "Kristiansen & Faltinsen (2012), Reynolds-dependent",
        }
    }
}

/// Løland's drag at normal incidence, `C_D0 = 0.33 Sn + 6.54 Sn² − 4.88 Sn³`, and lift at 45°,
/// `C_L45 = −0.05 Sn + 2.3 Sn² − 1.76 Sn³`. Løland, G. (1991), Current forces on and flow
/// through fish farms, Dr.ing. thesis, Division of Marine Hydrodynamics, Norwegian Institute of
/// Technology (NTH), Trondheim; as quoted by Tylén (2023), eq. 2.19.
pub fn loland_normal(sn: f64) -> (f64, f64) {
    (0.33 * sn + 6.54 * sn * sn - 4.88 * sn.powi(3), -0.05 * sn + 2.3 * sn * sn - 1.76 * sn.powi(3))
}

/// The drag of a net along the flow when the flow runs along it (θ = 90°), Løland (1991).
pub const LOLAND_PARALLEL_DRAG: f64 = 0.04;

/// Drag coefficient of a circular cylinder in cross flow at Reynolds number `re`, the
/// seventh-order fit in log₁₀ Re that Kristiansen & Faltinsen (2012) use for the twines (fitted
/// to the cylinder data in Goldstein, 1965, Modern Developments in Fluid Dynamics). It follows the
/// measured curve from Re ≈ 20 to 2·10⁴ (2.05 at 20, 1.36 at 100, 1.00 at 1000, 1.09 at 10⁴);
/// outside that range Re is clamped to it ([`TWINE_RE_RANGE`]).
pub fn cylinder_drag(re: f64) -> f64 {
    const C: [f64; 8] = [-78.46675, 254.73873, -327.8864, 223.64577, -87.92234, 20.00769, -2.44894, 0.12479];
    let x = re.clamp(TWINE_RE_RANGE.0, TWINE_RE_RANGE.1).log10();
    C.iter().rev().fold(0.0, |acc, c| acc * x + c)
}

/// The twine Reynolds numbers the cylinder drag fit follows ([`cylinder_drag`]).
pub const TWINE_RE_RANGE: (f64, f64) = (20.0, 2.0e4);

/// The twine Reynolds number `Re* = U d / (ν (1 − Sn))`: the flow speeds up between the twines
/// by 1/(1 − Sn) (Kristiansen & Faltinsen, 2012).
pub fn twine_reynolds(speed: f64, d: f64, nu: f64, sn: f64) -> f64 {
    speed * d / (nu * (1.0 - sn).max(1e-6))
}

/// The drag of a net at normal incidence from the drag of its twines, Kristiansen & Faltinsen
/// (2012): `C_D0 = C_d,cyl(Re*) · Sn (2 − Sn) / (2 (1 − Sn)²)`.
pub fn kf_normal_drag(sn: f64, re_star: f64) -> f64 {
    cylinder_drag(re_star) * sn * (2.0 - sn) / (2.0 * (1.0 - sn).powi(2))
}

/// Drag and lift coefficients of a net of solidity `sn` with the flow at angle `theta` (rad)
/// from the net's normal (0: straight through, π/2: along the net), at twine Reynolds number
/// `re_star` (used by the Reynolds-dependent model only):
///
/// ```text
/// C_D(θ) = 0.04 + (C_D0 − 0.04) cos θ,   C_L(θ) = C_L45 sin 2θ
/// ```
///
/// (Løland, 1991). The Reynolds-dependent model takes `C_D0` from [`kf_normal_drag`] and scales
/// Løland's lift by the same factor.
pub fn screen_coefficients(model: ScreenModel, sn: f64, theta: f64, re_star: f64) -> (f64, f64) {
    let (cd0_l, cl45_l) = loland_normal(sn);
    let (cd0, cl45) = match model {
        ScreenModel::Loland => (cd0_l, cl45_l),
        ScreenModel::KristiansenFaltinsen => {
            let cd0 = kf_normal_drag(sn, re_star);
            (cd0, if cd0_l > 0.0 { cl45_l * cd0 / cd0_l } else { cl45_l })
        }
    };
    let theta = theta.clamp(0.0, std::f64::consts::FRAC_PI_2);
    (LOLAND_PARALLEL_DRAG + (cd0 - LOLAND_PARALLEL_DRAG) * theta.cos(), (cl45 * (2.0 * theta).sin()).max(0.0))
}

/// The speed at a net in open water against the speed far upstream, `1 − a`, from actuator-disk
/// momentum theory: a screen with drag coefficient `cd` (on the upstream speed) slows the flow
/// at the screen by `a` with `4 a (1 − a) = C_D`; behind it the wake moves at `1 − 2a`
/// (Løland's velocity reduction factor `r = 1 − 0.46 C_D` agrees to first order). C_D is capped
/// at 1, where the theory ends (a = ½). See e.g. Burton, Jenkins, Sharpe & Bossanyi (2011), Wind
/// Energy Handbook, 2nd ed., Wiley, ch. 3 (the actuator disc concept).
pub fn open_water_speed_ratio(cd: f64) -> f64 {
    let ct = cd.clamp(0.0, 1.0);
    1.0 - 0.5 * (1.0 - (1.0 - ct).sqrt())
}

/// Løland's velocity reduction factor behind a net, `r = 1 − 0.46 C_D` (Løland, 1991).
pub fn loland_velocity_reduction(cd: f64) -> f64 {
    1.0 - 0.46 * cd
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ergun_matches_the_packed_bed_law() {
        // 5 mm spheres at ε = 0.4: 1/K = 150·0.36/(0.064·25e-6) = 3.375e7, C2 = 3.5·0.6/(0.064·5e-3) = 6562.5
        let (d, c2) = ergun(5e-3, 0.4);
        assert!((d - 3.375e7).abs() < 1.0, "{d}");
        assert!((c2 - 6562.5).abs() < 1e-6, "{c2}");
        assert!(ergun_problem(5e-3, 1.0).is_some() && ergun_problem(0.0, 0.4).is_some() && ergun_problem(5e-3, 0.4).is_none());
    }

    #[test]
    fn two_points_fit_the_quadratic_law_exactly() {
        // Δp/L = 20 u + 300 u² over a 0.1 m sample
        let pts = [[1.0, 0.1 * 320.0], [3.0, 0.1 * (60.0 + 2700.0)]];
        let (a, b) = fit_pressure_drop(&pts, 0.1).unwrap();
        assert!((a - 20.0).abs() < 1e-9 && (b - 300.0).abs() < 1e-9, "{a} {b}");
        // water: μ = 1e-3, ρ = 1000 → 1/K = 2e4, C2 = 0.6
        let (v, i) = coefficients_of_law(a, b, 1e-6, 1000.0);
        assert!((v - 2e4).abs() < 1e-6 && (i - 0.6).abs() < 1e-12);
        // one point: inertial only
        let (a, b) = fit_pressure_drop(&[[2.0, 40.0]], 1.0).unwrap();
        assert_eq!(a, 0.0);
        assert!((b - 10.0).abs() < 1e-12);
        // points no positive pair follows (falling Δp/u²): the best single term
        let (a, b) = fit_pressure_drop(&[[1.0, 10.0], [2.0, 12.0]], 1.0).unwrap();
        assert!(a >= 0.0 && b >= 0.0 && (a == 0.0 || b == 0.0));
        assert!(fit_pressure_drop(&[[1.0, -1.0]], 1.0).is_err());
        assert!(fit_pressure_drop(&[], 1.0).is_err());
    }

    #[test]
    fn net_solidity_and_screen_coefficients() {
        // Patursson et al. (2010): 2.8 mm twine, 29 mm bar → Sn ≈ 0.184
        let sn = net_solidity(2.8e-3, 29e-3);
        assert!((sn - (2.0 * 2.8 / 29.0 - (2.8f64 / 29.0).powi(2))).abs() < 1e-12);
        assert!((sn - 0.1838).abs() < 1e-3, "{sn}");
        // Løland at Sn = 0.2: C_D0 = 0.066 + 0.2616 − 0.03904 = 0.28856
        let (cd, cl) = screen_coefficients(ScreenModel::Loland, 0.2, 0.0, 1000.0);
        assert!((cd - 0.28856).abs() < 1e-9 && cl == 0.0);
        let (cd, cl) = screen_coefficients(ScreenModel::Loland, 0.2, std::f64::consts::FRAC_PI_2, 1000.0);
        assert!((cd - 0.04).abs() < 1e-12 && cl.abs() < 1e-12);
        let (_, cl) = screen_coefficients(ScreenModel::Loland, 0.2, std::f64::consts::FRAC_PI_4, 1000.0);
        assert!((cl - (-0.01 + 0.092 - 0.01408)).abs() < 1e-9, "{cl}");
        // the cylinder drag fit follows the measured curve
        for (re, cd) in [(20.0, 2.05), (100.0, 1.36), (1000.0, 1.0), (1e4, 1.09)] {
            assert!((cylinder_drag(re) - cd).abs() < 0.02, "C_d({re}) = {}", cylinder_drag(re));
        }
        assert_eq!(cylinder_drag(1.0), cylinder_drag(20.0));
        // Kristiansen–Faltinsen at Sn = 0.2, Re* = 1000: 1.005 · 0.36/1.28
        let cd = kf_normal_drag(0.2, 1000.0);
        assert!((cd - cylinder_drag(1000.0) * 0.28125).abs() < 1e-12);
        assert!((twine_reynolds(0.5, 2e-3, 1e-6, 0.2) - 1250.0).abs() < 1e-9);
        // momentum theory: C_D = 0.75 → a = 0.25
        assert!((open_water_speed_ratio(0.75) - 0.75).abs() < 1e-12);
        assert!((open_water_speed_ratio(0.0) - 1.0).abs() < 1e-12);
    }
}
