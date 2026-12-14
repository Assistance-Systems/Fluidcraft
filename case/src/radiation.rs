// SPDX-License-Identifier: AGPL-3.0-or-later
//! Thermal radiation in the run model: how heat travels as radiation through the fluid and
//! between walls ("Radiation" in STAR-CCM+ and Fluent), as an option of the energy equation
//! ([`crate::thermal::Energy::radiation`]), and what a boundary does with it
//! ([`SurfaceRadiation`]).
//!
//! The fluid is a gray medium: one absorption coefficient κ and one scattering coefficient σ_s
//! (1/m) for all wavelengths, isotropic scattering, refractive index n (1 for gases). Walls are
//! diffuse gray surfaces of emissivity ε: they emit ε n² σ T⁴ and reflect the share 1 − ε of
//! what reaches them, equally in all directions. Inlets and outlets open onto black
//! surroundings at a radiation temperature. (Modest, *Radiative Heat Transfer*, 3rd ed. 2013,
//! chapters on fundamentals, real surfaces and the radiative transfer equation; Siegel &
//! Howell, *Thermal Radiation Heat Transfer*.)
//!
//! Three models, from cheap to general:
//!
//! * **P-1** (spherical harmonics, first order; Modest, the P_N approximation): one diffusion equation for the
//!   incident radiation G. Good where the fluid is optically thick (τ = κ L above about 1:
//!   flames, furnaces, glass melts); poor in thin media, where it spreads radiation like heat.
//! * **Discrete ordinates** (Fiveland 1984; Modest, the S_N approximation): the radiative transfer equation
//!   along N(N+2) directions of a level-symmetric S_N set (S4: 24, S6: 48, S8: 80). Any optical
//!   thickness, at one transport sweep per direction.
//! * **Surface-to-surface** (Modest, view factors and exchange between gray diffuse
//!   surfaces): radiation between walls through a transparent
//!   fluid, from view factors and the radiosity balance. Air in rooms, ovens, electronics.

use serde::{Deserialize, Serialize};

/// Stefan–Boltzmann constant σ, W/(m²·K⁴) (CODATA 2018, exact in the 2019 SI).
pub const STEFAN_BOLTZMANN: f64 = 5.670374419e-8;

/// How the radiation is computed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RadiationModel {
    /// P-1 (spherical harmonics): one diffusion equation for the incident radiation. Cheap and
    /// good in optically thick media (κ L above about 1), poor in thin ones.
    P1,
    /// Discrete ordinates: the radiative transfer equation along the directions of an S_N set.
    /// Any optical thickness.
    #[default]
    DiscreteOrdinates,
    /// Surface-to-surface: radiation between walls through a transparent fluid (view factors
    /// and radiosity).
    SurfaceToSurface,
}

impl RadiationModel {
    pub const ALL: [RadiationModel; 3] = [RadiationModel::P1, RadiationModel::DiscreteOrdinates, RadiationModel::SurfaceToSurface];

    /// The word in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            RadiationModel::P1 => "p1",
            RadiationModel::DiscreteOrdinates => "discrete_ordinates",
            RadiationModel::SurfaceToSurface => "surface_to_surface",
        }
    }

    /// The plain label.
    pub fn label(self) -> &'static str {
        match self {
            RadiationModel::P1 => "P-1",
            RadiationModel::DiscreteOrdinates => "Discrete ordinates",
            RadiationModel::SurfaceToSurface => "Surface-to-surface",
        }
    }
}

/// Thermal radiation of a physics' heat.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Radiation {
    pub model: RadiationModel,
    /// Order N of the discrete ordinates' level-symmetric S_N set: 4, 6 or 8 (N(N+2)
    /// directions in 3D, half of them in 2D). Higher orders cut the ray effect.
    #[serde(default = "Radiation::default_order")]
    pub order: u32,
    /// Absorption coefficient κ of the fluid, 1/m (gray). 0 for a transparent gas (dry air);
    /// about 0.1 to 1 for hot combustion products, 1 to 10 for sooty flames (orders of
    /// magnitude; Modest, radiative properties of gases and particles).
    #[serde(default)]
    pub absorption: f64,
    /// Scattering coefficient σ_s of the fluid, 1/m (isotropic): particles, droplets, soot
    /// clouds. 0 for a gas.
    #[serde(default)]
    pub scattering: f64,
    /// Refractive index n of the fluid: 1 for gases, about 1.33 for water, 1.5 for glass. Blackbody
    /// emission in the fluid is n² σ T⁴.
    #[serde(default = "Radiation::default_refractive_index")]
    pub refractive_index: f64,
    /// Solve the radiation once every this many outer iterations (None: automatic, every
    /// iteration for P-1, which costs one linear solve, and every 10th for discrete ordinates
    /// and surface-to-surface). A transient run solves it at least once per time step.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub every: Option<u32>,
}

impl Radiation {
    /// The S_N orders discrete ordinates offer.
    pub const ORDERS: [u32; 3] = [4, 6, 8];

    fn default_order() -> u32 {
        4
    }

    fn default_refractive_index() -> f64 {
        1.0
    }

    /// Radiation with `model` through a transparent gas (κ = σ_s = 0, n = 1), S4.
    pub fn new(model: RadiationModel) -> Radiation {
        Radiation { model, order: 4, absorption: 0.0, scattering: 0.0, refractive_index: 1.0, every: None }
    }

    /// P-1 in a medium of absorption coefficient `absorption` (1/m).
    pub fn p1(absorption: f64) -> Radiation {
        Radiation { absorption, ..Radiation::new(RadiationModel::P1) }
    }

    /// Discrete ordinates of order `order` in a medium of absorption coefficient `absorption`.
    pub fn discrete_ordinates(order: u32, absorption: f64) -> Radiation {
        Radiation { order, absorption, ..Radiation::new(RadiationModel::DiscreteOrdinates) }
    }

    /// Outer iterations per radiation solve, the automatic value when not set.
    pub fn every(&self) -> u32 {
        self.every.unwrap_or(match self.model {
            RadiationModel::P1 => 1,
            _ => 10,
        })
    }

    /// Extinction coefficient β = κ + σ_s, 1/m.
    pub fn extinction(&self) -> f64 {
        self.absorption + self.scattering
    }

    /// Directions of the discrete ordinates: N(N+2) in 3D, half of them in 2D (the solution is
    /// symmetric about the plane).
    pub fn directions(&self, two_d: bool) -> usize {
        let n = self.order as usize;
        if two_d {
            n * (n + 2) / 2
        } else {
            n * (n + 2)
        }
    }

    /// What is wrong with the numbers, if anything, in words with the fix.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x >= 0.0;
        if !ok(self.absorption) || !ok(self.scattering) {
            return Some("the absorption and scattering coefficients must be zero or more (1/m; 0 for a transparent gas)".into());
        }
        if !(self.refractive_index.is_finite() && self.refractive_index >= 1.0) {
            return Some("the refractive index must be 1 or more (1 for gases)".into());
        }
        if self.model == RadiationModel::DiscreteOrdinates && !Radiation::ORDERS.contains(&self.order) {
            return Some(format!("discrete ordinates take order 4, 6 or 8 (S4, S6, S8), not {}", self.order));
        }
        if self.every == Some(0) {
            return Some("radiation is solved every 1 or more outer iterations".into());
        }
        if self.model == RadiationModel::P1 && self.extinction() <= 0.0 {
            return Some(
                "P-1 needs a fluid that absorbs or scatters (absorption coefficient above zero): in a transparent gas use surface-to-surface or discrete ordinates".into(),
            );
        }
        None
    }
}

/// What a boundary does with thermal radiation. Walls are diffuse gray surfaces; inlets and
/// outlets open onto black surroundings at the radiation temperature; symmetry planes mirror
/// it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SurfaceRadiation {
    /// Emissivity of a wall, 0 to 1: the share of blackbody radiation it emits and of the
    /// radiation reaching it that it absorbs (it reflects the rest). None: 1, a black surface.
    /// Polished aluminium 0.05, oxidised steel 0.8, paint, brick and glass about 0.9
    /// (Incropera & DeWitt, Table A.11).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emissivity: Option<f64>,
    /// Radiation temperature of an inlet or outlet: the temperature of what is seen through it,
    /// K. None: the boundary's own temperature, else the starting temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
}

impl SurfaceRadiation {
    /// The emissivity of a wall that does not give one: black.
    pub const EMISSIVITY: f64 = 1.0;

    /// A wall of emissivity `e`.
    pub fn wall(e: f64) -> SurfaceRadiation {
        SurfaceRadiation { emissivity: Some(e), temperature: None }
    }

    pub fn emissivity(&self) -> f64 {
        self.emissivity.unwrap_or(SurfaceRadiation::EMISSIVITY)
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        if self.emissivity.is_some_and(|e| !(e.is_finite() && (0.0..=1.0).contains(&e))) {
            return Some("the emissivity is between 0 (a perfect mirror) and 1 (a black surface)".into());
        }
        if self.temperature.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
            return Some("the radiation temperature is in kelvin and must be above zero (20 °C is 293.15 K)".into());
        }
        None
    }
}

/// Mean beam length of an enclosure of volume `volume` and wall area `area`, 3.6 V/A: the
/// length that makes a gas volume's emission to its walls that of a hemisphere (Hottel &
/// Sarofim 1967, *Radiative Transfer*; Incropera & DeWitt, gas radiation), m.
pub fn mean_beam_length(volume: f64, area: f64) -> f64 {
    3.6 * volume / area.max(1e-300)
}

/// Optical thickness τ = (κ + σ_s) L of a path of length `length`. Below about 0.1 a medium is
/// optically thin (nearly transparent), above about 10 thick (radiation diffuses like heat).
pub fn optical_thickness(r: &Radiation, length: f64) -> f64 {
    r.extinction() * length
}

/// Net radiation from a gray surface of emissivity `emissivity` at `t_wall` to large
/// surroundings at `t_far`, ε σ (T_w⁴ − T_∞⁴), W/m² (Incropera & DeWitt, *Fundamentals of
/// Heat and Mass Transfer*, ch. 1).
pub fn exchange(emissivity: f64, t_wall: f64, t_far: f64) -> f64 {
    emissivity * STEFAN_BOLTZMANN * (t_wall.powi(4) - t_far.powi(4))
}

/// Radiation heat transfer coefficient h_r = ε σ (T_w + T_∞)(T_w² + T_∞²), W/(m²·K): the
/// exchange per kelvin of difference, to compare with a convection coefficient (Incropera &
/// DeWitt, ch. 1). About 6 W/(m²·K) at room temperature for a black surface, as large as
/// natural convection in air.
pub fn h_radiation(emissivity: f64, t_wall: f64, t_far: f64) -> f64 {
    emissivity * STEFAN_BOLTZMANN * (t_wall + t_far) * (t_wall * t_wall + t_far * t_far)
}

/// Average natural-convection heat transfer coefficient of a vertical surface of height
/// `length`, from the Churchill & Chu (1975) correlation over all Rayleigh numbers,
/// Nu = {0.825 + 0.387 Ra^{1/6} / [1 + (0.492/Pr)^{9/16}]^{8/27}}², W/(m²·K) (Incropera &
/// DeWitt, §9.6; Churchill & Chu 1975, Int. J. Heat Mass Transfer 18). `k` is the fluid's
/// conductivity, W/(m·K).
pub fn h_natural(ra: f64, pr: f64, k: f64, length: f64) -> f64 {
    let f = (1.0 + (0.492 / pr).powf(9.0 / 16.0)).powf(8.0 / 27.0);
    let nu = (0.825 + 0.387 * ra.max(0.0).powf(1.0 / 6.0) / f).powi(2);
    nu * k / length.max(1e-300)
}

/// Average forced-convection heat transfer coefficient of a flat plate of length `length` at
/// Reynolds number `re`: laminar 0.664 Re^{1/2} Pr^{1/3} below Re = 5·10⁵, turbulent
/// 0.037 Re^{4/5} Pr^{1/3} above (Incropera & DeWitt, §7.2, flat plate in parallel flow),
/// W/(m²·K).
pub fn h_forced(re: f64, pr: f64, k: f64, length: f64) -> f64 {
    let nu = if re < 5e5 { 0.664 * re.max(0.0).sqrt() } else { 0.037 * re.powf(0.8) } * pr.cbrt();
    nu * k / length.max(1e-300)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radiation_reads_with_defaults() {
        let r: Radiation = serde_json::from_str(r#"{"model": "p1", "absorption": 0.5}"#).unwrap();
        assert_eq!(r.model, RadiationModel::P1);
        assert_eq!((r.order, r.scattering, r.refractive_index, r.every()), (4, 0.0, 1.0, 1));
        assert!(r.problem().is_none());
        let d: Radiation = serde_json::from_str(r#"{"model": "discrete_ordinates", "order": 8}"#).unwrap();
        assert_eq!((d.directions(false), d.directions(true), d.every()), (80, 40, 10));
        assert!(Radiation { order: 5, ..d.clone() }.problem().unwrap().contains("4, 6 or 8"));
        assert!(Radiation::p1(0.0).problem().unwrap().contains("surface-to-surface"));
        let s: SurfaceRadiation = serde_json::from_str("{}").unwrap();
        assert_eq!(s.emissivity(), 1.0);
        assert!(SurfaceRadiation::wall(1.2).problem().is_some());
        for m in RadiationModel::ALL {
            assert_eq!(serde_json::to_value(m).unwrap(), m.id());
        }
    }

    #[test]
    fn exchange_and_coefficients() {
        // a black surface at 400 K to surroundings at 300 K: σ (400⁴ − 300⁴) = 992 W/m²
        assert!((exchange(1.0, 400.0, 300.0) - 992.3).abs() < 0.5);
        // h_r ΔT is the same exchange
        assert!((h_radiation(1.0, 400.0, 300.0) * 100.0 - exchange(1.0, 400.0, 300.0)).abs() < 1e-9);
        // a 1 m wall in air 10 K warmer: Ra about 1e9, h about 3.5 W/(m²·K)
        let h = h_natural(1.0e9, 0.71, 0.0253, 1.0);
        assert!(h > 3.0 && h < 4.5, "{h}");
        assert!((mean_beam_length(1.0, 6.0) - 0.6).abs() < 1e-12);
    }
}
