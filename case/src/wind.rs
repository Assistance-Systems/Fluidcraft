// SPDX-License-Identifier: AGPL-3.0-or-later
//! The wind over open sea or land: an atmospheric boundary layer at an inlet ("Atmospheric
//! boundary layer" inlet in STAR-CCM+, the ABL profiles of Fluent's wind tutorials).
//!
//! The profile is the neutral, horizontally homogeneous one of Richards & Hoxey (1993) for
//! k-ε-type models, which the RANS models keep through an empty domain when the ground has
//! the same roughness:
//!
//! * u* = κ U_ref / ln((z_ref + z₀)/z₀), the friction velocity
//! * U(z) = (u*/κ) ln((z + z₀)/z₀)
//! * k = u*² / √C_μ (constant with height)
//! * ε(z) = u*³ / (κ (z + z₀)), ω = ε / (C_μ k) = u* / (√C_μ κ (z + z₀))
//!
//! z is the height above the ground. Typical roughness lengths z₀ (Wieringa 1992; Eurocode 1,
//! EN 1991-1-4): open sea 0.0002 m, flat open land 0.01–0.03 m, farmland with hedges 0.1 m,
//! suburbs 0.5–1 m, city centres 1–2 m.

use serde::{Deserialize, Serialize};

/// von Kármán's constant.
pub const KAPPA: f64 = 0.41;

/// The points of the compass a wind may come from, clockwise from north, 45° apart.
pub const COMPASS: [&str; 8] = ["north", "north-east", "east", "south-east", "south", "south-west", "west", "north-west"];

/// Where a wind comes from in words, for a bearing in degrees clockwise from north: "the
/// south-west", "210°".
pub fn bearing(from: f64) -> String {
    let from = from.rem_euclid(360.0);
    let eighth = from / 45.0;
    if (eighth - eighth.round()).abs() < 1e-6 {
        format!("the {}", COMPASS[eighth.round() as usize % 8])
    } else {
        format!("{}°", (from * 100.0).round() / 100.0)
    }
}

/// The bearing a wind comes from that is given by its name: "south-west", "the North East", "SW".
pub fn named_bearing(name: &str) -> Option<f64> {
    let said = name.trim().to_lowercase();
    let said: String = said.strip_prefix("the ").unwrap_or(&said).chars().filter(|c| c.is_alphabetic()).collect();
    let short = |point: &str| point.split('-').map(|w| &w[..1]).collect::<String>();
    COMPASS.iter().position(|p| p.replace('-', "") == said || short(p) == said).map(|i| 45.0 * i as f64)
}

/// A logarithmic wind profile at an inlet. The inlet's speed is the wind at the reference
/// height.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindProfile {
    /// Height of the given wind speed above the ground, m (10 m is the meteorological
    /// standard).
    #[serde(default = "WindProfile::default_height")]
    pub reference_height: f64,
    /// Aerodynamic roughness length z₀ of the ground or sea upstream, m.
    #[serde(default = "WindProfile::default_roughness")]
    pub roughness_length: f64,
    /// Height of the ground or sea surface, m (None: the bottom of the domain).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ground: Option<f64>,
    /// The gusts the wind carries, for the lattice Boltzmann solver, which follows them through the domain (None: a
    /// steady wind). The finite volumes have them in their turbulence model instead. See [`crate::gusts`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gusts: Option<crate::gusts::Gusts>,
}

impl Default for WindProfile {
    fn default() -> Self {
        WindProfile {
            reference_height: 10.0,
            roughness_length: WindProfile::OPEN_SEA,
            ground: None,
            gusts: None,
        }
    }
}

impl WindProfile {
    /// Roughness length of the open sea, m.
    pub const OPEN_SEA: f64 = 0.0002;

    fn default_height() -> f64 {
        10.0
    }

    fn default_roughness() -> f64 {
        WindProfile::OPEN_SEA
    }

    /// Friction velocity u* for the wind `u_ref` at the reference height, m/s.
    pub fn friction_velocity(&self, u_ref: f64) -> f64 {
        let z0 = self.roughness_length;
        KAPPA * u_ref / ((self.reference_height + z0) / z0).ln()
    }

    /// The same profile over ground at height `z` where it gives none.
    pub fn over(self, z: f64) -> WindProfile {
        WindProfile {
            ground: Some(self.ground.unwrap_or(z)),
            ..self
        }
    }

    fn height(&self, z: f64) -> f64 {
        (z - self.ground.unwrap_or(0.0)).max(0.0)
    }

    /// Wind speed at height `z` (m, in the domain's coordinates).
    pub fn speed(&self, u_ref: f64, z: f64) -> f64 {
        let z0 = self.roughness_length;
        self.friction_velocity(u_ref) / KAPPA * ((self.height(z) + z0) / z0).ln()
    }

    /// Turbulent kinetic energy, m²/s² (the same at every height).
    pub fn k(&self, u_ref: f64) -> f64 {
        self.friction_velocity(u_ref).powi(2) / crate::setup::C_MU.sqrt()
    }

    /// Turbulence intensity u′/U at the reference height (0.1 = 10 %), the same in any wind:
    /// about 6 % over the open sea, 11 % over open land and 22 % over a suburb.
    pub fn intensity(&self) -> f64 {
        (2.0 / 3.0 * self.k(1.0)).sqrt()
    }

    /// Dissipation rate at height `z`, m²/s³.
    pub fn epsilon(&self, u_ref: f64, z: f64) -> f64 {
        self.friction_velocity(u_ref).powi(3) / (KAPPA * (self.height(z) + self.roughness_length))
    }

    /// Specific dissipation rate at height `z`, 1/s.
    pub fn omega(&self, u_ref: f64, z: f64) -> f64 {
        self.epsilon(u_ref, z) / (crate::setup::C_MU * self.k(u_ref))
    }

    /// What is wrong with the profile, in words; None when it is usable.
    pub fn problem(&self) -> Option<String> {
        if !(self.roughness_length > 0.0 && self.roughness_length.is_finite()) {
            return Some("the roughness length must be above zero (open sea: 0.0002 m)".into());
        }
        if !(self.reference_height > 0.0 && self.reference_height.is_finite()) {
            return Some("the reference height must be above zero (usually 10 m)".into());
        }
        if self.ground.is_some_and(|g| !g.is_finite()) {
            return Some("the ground height must be a number".into());
        }
        self.gusts.and_then(|g| g.problem())
    }
}

/// The land or sea a wind blows over, by the roughness length it is usually given (Wieringa 1992; the terrain
/// categories 0 to IV of EN 1991-1-4, 4.3.2).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Land {
    /// Open sea, or a coast that faces it.
    Sea,
    /// Flat land with grass and nothing in the way, as round a weather station.
    Open,
    /// Farmland with hedges, trees and houses far apart.
    Farmland,
    /// A suburb, a village, an industrial area or a wood.
    #[default]
    Suburb,
    /// The middle of a town.
    City,
}

impl Land {
    pub const ALL: [Land; 5] = [Land::Sea, Land::Open, Land::Farmland, Land::Suburb, Land::City];

    /// Its aerodynamic roughness length, m.
    pub fn roughness_length(self) -> f64 {
        match self {
            Land::Sea => WindProfile::OPEN_SEA,
            Land::Open => 0.03,
            Land::Farmland => 0.1,
            Land::Suburb => 0.5,
            Land::City => 1.0,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Land::Sea => "Open sea",
            Land::Open => "Open, flat land",
            Land::Farmland => "Farmland, scattered houses",
            Land::Suburb => "Suburb, village or wood",
            Land::City => "Town centre",
        }
    }

    /// The land whose roughness is nearest to `length` (m), by its logarithm.
    pub fn nearest(length: f64) -> Land {
        let off = |l: &Land| (length.max(1e-9) / l.roughness_length()).ln().abs();
        Land::ALL.into_iter().min_by(|a, b| off(a).total_cmp(&off(b))).unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_wind_is_named_by_where_it_comes_from() {
        let said: Vec<String> = [0.0, 45.0, 270.0, 360.0, -90.0, 210.0, 22.5].map(bearing).to_vec();
        assert_eq!(said, ["the north", "the north-east", "the west", "the north", "the west", "210°", "22.5°"]);
        for (i, point) in COMPASS.iter().enumerate() {
            assert_eq!(named_bearing(point), Some(45.0 * i as f64));
        }
        let known = ["SW", "the South West", " n ", "Nord", "", "south-south-west"].map(named_bearing);
        assert_eq!(known, [Some(225.0), Some(225.0), Some(0.0), None, None, None]);
    }

    #[test]
    fn land_is_known_by_its_roughness() {
        assert!(Land::ALL.windows(2).all(|w| w[0].roughness_length() < w[1].roughness_length()));
        for l in Land::ALL {
            assert_eq!(Land::nearest(l.roughness_length()), l);
        }
        assert_eq!((Land::nearest(0.01), Land::nearest(0.2), Land::nearest(2.0)), (Land::Open, Land::Farmland, Land::City));
        assert_eq!(serde_json::to_value(Land::Farmland).unwrap(), "farmland");
    }

    #[test]
    fn the_profile_meets_its_reference_speed_and_is_consistent() {
        let w = WindProfile::default();
        assert!((w.speed(10.0, 10.0) - 10.0).abs() < 1e-12);
        assert!(w.speed(10.0, 50.0) > 10.0 && w.speed(10.0, 2.0) < 10.0);
        assert_eq!(w.speed(10.0, -1.0), 0.0);
        // ν_t = C_μ k²/ε = κ u* (z + z₀), the mixing length of the log layer
        let (u, z) = (10.0, 30.0);
        let nut = crate::setup::C_MU * w.k(u).powi(2) / w.epsilon(u, z);
        assert!((nut - KAPPA * w.friction_velocity(u) * (z + w.roughness_length)).abs() < 1e-9 * nut);
        assert!((w.k(u) / w.omega(u, z) - nut).abs() < 1e-9 * nut);
        // open sea, 10 m/s: u* about 0.37 m/s (Charnock-range values are 0.3–0.4)
        assert!(
            (w.friction_velocity(10.0) - 0.36).abs() < 0.02,
            "{}",
            w.friction_velocity(10.0)
        );
        // more turbulent over rougher ground: open sea, open land, a suburb
        let intensity = [0.0002, 0.05, 0.7].map(|roughness_length| WindProfile { roughness_length, ..w }.intensity());
        assert_eq!(intensity.map(|i| (1000.0 * i).round() / 10.0), [5.6, 11.5, 22.4]);
        assert!(WindProfile {
            roughness_length: 0.0,
            ..w
        }
        .problem()
        .is_some());
    }
}
