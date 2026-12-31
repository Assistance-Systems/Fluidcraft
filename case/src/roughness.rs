// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wall roughness: how rough a no-slip wall is ("Wall Surface Specification: Rough" with a
//! "Roughness Height" in STAR-CCM+, "Roughness Height" and "Roughness Constant" in Fluent).
//!
//! A rough wall is described by the height k_s of Nikuradse's equivalent sand grain: the sand
//! that would give the same friction in the fully rough regime (Nikuradse 1933; Schlichting &
//! Gersten, *Boundary-Layer Theory*, 9th ed. 2017, ch. 17). The ground under an atmospheric
//! boundary layer is described instead by its aerodynamic roughness length z₀, the height at
//! which the logarithmic wind profile reaches zero (Wieringa 1992).
//!
//! # The rough-wall law of the wall
//!
//! Roughness shifts the logarithmic layer of the velocity profile down by the roughness
//! function ΔB(k_s⁺), k_s⁺ = k_s u_τ/ν:
//!
//! ```text
//! u⁺ = ln(y⁺)/κ + B − ΔB(k_s⁺)
//! ```
//!
//! * [`nikuradse_delta_b`], uniform sand (Cebeci & Bradshaw 1977's fit of Nikuradse's pipes):
//!   ΔB = 0 below k_s⁺ = 2.25 (hydraulically smooth), ΔB = B − 8.5 + ln(k_s⁺)/κ above 90
//!   (fully rough: u⁺ = ln(y/k_s)/κ + 8.5), between them that line times
//!   sin(0.4258 (ln k_s⁺ − 0.811)), which rises from 0 at 2.25 to 1 at 90.
//! * [`colebrook_delta_b`], commercial surfaces with a gradual transition (Colebrook 1939):
//!   ΔB = ln(1 + C_s k_s⁺)/κ. With C_s = e^{κ(B − 8.5)} ≈ 0.26 (κ = 0.41, B = 5.2) its fully
//!   rough limit is Nikuradse's; Fluent's "Roughness Constant" C_KS plays the same part
//!   (default 0.5 there, with its own log-law constant E = 9.793).
//!
//! The finite-volume solver (its `turbulence::rough` module) writes the shifted law as the
//! smooth law of a wall moved down by a virtual origin y₀: u⁺ = U(y⁺ + y₀⁺) − U(y₀⁺) with U(y₀⁺) = ΔB.
//! Fully rough, y₀ → k_s e^{−8.5κ} ≈ 0.031 k_s (Aupoix & Spalart 2003 and Knopp et al. 2009 use
//! 0.03 k_s). A roughness length is always fully rough, ΔB = B + ln(z₀⁺)/κ: the log layer is
//! Richards & Hoxey's (1993) ln(y/z₀)/κ for any z₀⁺, and where z₀⁺ = z₀ u_τ/ν is large (above
//! about 100, any wind over land) y₀ = z₀ and their whole profile
//! U = (u*/κ) ln((z + z₀)/z₀) holds at every cell height.
//!
//! # Roughness length and sand-grain height
//!
//! The two meet in the fully rough regime: ln(y/z₀)/κ = ln(y/k_s)/κ + 8.5 gives
//! k_s = e^{8.5κ} z₀ ≈ 32.6 z₀ ([`sand_grain_from_length`]; ≈ 30 z₀ with κ = 0.40, the
//! textbook rule). Wall functions written as u⁺ = ln(E y⁺/(1 + C_s k_s⁺))/κ (Fluent, CFX) need
//! k_s = E z₀/C_s = 9.793 z₀/C_s instead (Blocken, Stathopoulos & Carmeliet 2007,
//! [`blocken_sand_grain`]), and a first cell centre above k_s; FluidCraft's virtual origin has
//! neither restriction for a ground given by z₀.
//!
//! # Ship hulls
//!
//! Hull roughness is measured as the average hull roughness AHR (Rt50, the mean peak-to-trough
//! height over 50 mm lengths). The ITTC 1978 performance prediction adds it to model-test
//! results as ΔC_F = 0.044 [(AHR/L)^{1/3} − 10 Re^{−1/3}] + 0.000125 (Townsin's formula,
//! recommended by the 17th ITTC in 1984), AHR = 150 μm for a new ship
//! ([`ittc_roughness_allowance`]). Schultz (2007)
//! relates hull conditions to an equivalent sand-grain height ([`HULL_SURFACES`]): a freshly
//! applied antifouling coating of AHR 150 μm has k_s ≈ 30 μm.
//!
//! # Literature
//!
//! * J. Nikuradse, "Strömungsgesetze in rauhen Rohren", VDI-Forschungsheft 361 (1933).
//! * C. F. Colebrook, "Turbulent flow in pipes, with particular reference to the transition
//!   region between the smooth and rough pipe laws", J. Inst. Civil Eng. 11 (1939) 133–156.
//! * T. Cebeci & P. Bradshaw, *Momentum Transfer in Boundary Layers*, Hemisphere (1977).
//! * B. Aupoix & P. R. Spalart, "Extensions of the Spalart–Allmaras turbulence model to
//!   account for wall roughness", Int. J. Heat Fluid Flow 24 (2003) 454–462.
//! * T. Knopp, B. Eisfeld & J. B. Calvo, "A new extension for k-ω turbulence models to account
//!   for wall roughness", Int. J. Heat Fluid Flow 30 (2009) 54–65.
//! * P. J. Richards & R. P. Hoxey, "Appropriate boundary conditions for computational wind
//!   engineering models using the k-ε turbulence model", J. Wind Eng. Ind. Aerodyn. 46–47
//!   (1993) 145–153.
//! * B. Blocken, T. Stathopoulos & J. Carmeliet, "CFD simulation of the atmospheric boundary
//!   layer: wall function problems", Atmos. Environ. 41 (2007) 238–252.
//! * R. L. Townsin's hull roughness allowance as recommended by the 17th ITTC (1984), in ITTC
//!   Recommended Procedure 7.5-02-03-01.4, "1978 ITTC Performance Prediction Method";
//!   R. L. Townsin, D. Byrne, T. E. Svensen & A. Milne, "Estimating the technical and economic
//!   penalties of hull and propeller roughness", Trans. SNAME 89 (1981) 295–318.
//! * M. P. Schultz, "Effects of coating roughness and biofouling on ship resistance and
//!   powering", Biofouling 23(5) (2007) 331–341.

use crate::issue::{Issue, NodePath};
use crate::setup::{Boundary, BoundaryKind, Continuum, Region, Turbulence};
use crate::units::{shown_in, written};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// von Kármán's constant of the wall laws the roughness functions shift.
pub const KAPPA: f64 = 0.41;
/// Log-law intercept B of the smooth wall (u⁺ = ln(y⁺)/κ + B).
pub const B: f64 = 5.2;
/// Nikuradse's fully rough intercept: u⁺ = ln(y/k_s)/κ + 8.5.
pub const B_ROUGH: f64 = 8.5;
/// Below this k_s⁺ a wall is hydraulically smooth (Nikuradse; Cebeci & Bradshaw 1977).
pub const KS_PLUS_SMOOTH: f64 = 2.25;
/// Above this k_s⁺ a wall is fully rough: the friction no longer depends on the viscosity.
pub const KS_PLUS_ROUGH: f64 = 90.0;
/// AHR of a new hull in the ITTC 1978 roughness allowance, m.
pub const ITTC_HULL_ROUGHNESS: f64 = 150e-6;

/// How rough a no-slip wall is (None on the boundary: smooth).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum WallRoughness {
    /// Nikuradse's uniform sand of equivalent sand-grain height k_s (`height`, m): smooth below
    /// k_s⁺ = 2.25, fully rough above 90 (Cebeci & Bradshaw's fit). The usual choice ("Roughness
    /// Height" in STAR-CCM+ and Fluent).
    SandGrain { height: f64 },
    /// Commercial roughness (paint, rolled or cast metal, concrete) of equivalent sand-grain
    /// height k_s (`height`, m), with Colebrook's gradual transition ΔB = ln(1 + C_s k_s⁺)/κ.
    /// `constant` is C_s (None: 0.26, which gives Nikuradse's fully rough limit; Fluent's
    /// "Roughness Constant").
    Colebrook {
        height: f64,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        constant: Option<f64>,
    },
    /// The ground under an atmospheric boundary layer, by its aerodynamic roughness length z₀
    /// (`length`, m): open sea 0.0002, open flat land 0.03, farmland 0.1, suburbs 0.5–1, city
    /// centres 1–2 (Wieringa 1992; EN 1991-1-4). Always fully rough: the log layer is the
    /// wind profile U = (u*/κ) ln(z/z₀), and where z₀ u_τ/ν is large (wind over land) the
    /// profile U = (u*/κ) ln((z + z₀)/z₀) holds at every cell height.
    RoughnessLength { length: f64 },
}

impl WallRoughness {
    /// Nikuradse sand of height `k_s` (m).
    pub fn sand_grain(k_s: f64) -> WallRoughness {
        WallRoughness::SandGrain { height: k_s }
    }

    /// Ground of roughness length `z0` (m).
    pub fn roughness_length(z0: f64) -> WallRoughness {
        WallRoughness::RoughnessLength { length: z0 }
    }

    /// The word in case files and commands.
    pub fn id(&self) -> &'static str {
        match self {
            WallRoughness::SandGrain { .. } => "sand_grain",
            WallRoughness::Colebrook { .. } => "colebrook",
            WallRoughness::RoughnessLength { .. } => "roughness_length",
        }
    }

    /// The plain label.
    pub fn label(&self) -> &'static str {
        match self {
            WallRoughness::SandGrain { .. } => "Sand-grain height",
            WallRoughness::Colebrook { .. } => "Sand-grain height, gradual transition (Colebrook)",
            WallRoughness::RoughnessLength { .. } => "Roughness length z₀ (ground)",
        }
    }

    /// Colebrook's C_s, its automatic value when not given (0 for the other kinds).
    pub fn constant(&self) -> f64 {
        self.constant_for(B)
    }

    /// Colebrook's C_s for a smooth law of intercept `b`: the given one, or e^{κ(b − 8.5)}.
    pub fn constant_for(&self, b: f64) -> f64 {
        match self {
            WallRoughness::Colebrook { constant, .. } => {
                constant.unwrap_or_else(|| colebrook_constant(b))
            }
            _ => 0.0,
        }
    }

    /// Equivalent sand-grain height k_s, m: the given one, or e^{8.5κ} z₀ for a roughness
    /// length ([`sand_grain_from_length`]).
    pub fn sand_grain_height(&self) -> f64 {
        match *self {
            WallRoughness::SandGrain { height } | WallRoughness::Colebrook { height, .. } => height,
            WallRoughness::RoughnessLength { length } => sand_grain_from_length(length),
        }
    }

    /// Aerodynamic roughness length z₀, m: the given one, or the fully rough equivalent of a
    /// sand-grain height, k_s e^{−8.5κ} (Colebrook's law with its own C_s: C_s k_s e^{−κB},
    /// where ΔB → ln(C_s k_s⁺)/κ; the same with the automatic C_s).
    pub fn length(&self) -> f64 {
        match *self {
            WallRoughness::RoughnessLength { length } => length,
            WallRoughness::Colebrook {
                height,
                constant: Some(_),
            } => self.constant() * height * (-KAPPA * B).exp(),
            _ => length_from_sand_grain(self.sand_grain_height()),
        }
    }

    /// The roughness function ΔB at `ks_plus` = k_s u_τ/ν, for the smooth law u⁺ = ln(y⁺)/κ + B
    /// (B = 5.2). A roughness length is fully rough.
    pub fn delta_b(&self, ks_plus: f64) -> f64 {
        self.delta_b_for(ks_plus, B)
    }

    /// The roughness function ΔB at `ks_plus` for a smooth law whose log layer has the
    /// intercept `b` (Spalart–Allmaras' own law has 5.03): the shift that puts the fully rough
    /// log layer at ln(y/k_s)/κ + 8.5 whatever the smooth law.
    pub fn delta_b_for(&self, ks_plus: f64, b: f64) -> f64 {
        match self {
            WallRoughness::SandGrain { .. } => nikuradse_delta_b(ks_plus, b),
            WallRoughness::Colebrook { .. } => colebrook_delta_b(ks_plus, self.constant_for(b)),
            WallRoughness::RoughnessLength { .. } => fully_rough_delta_b(ks_plus, b),
        }
    }

    /// The regime at `ks_plus`: "smooth", "transitional" or "fully rough".
    pub fn regime(ks_plus: f64) -> &'static str {
        if ks_plus < KS_PLUS_SMOOTH {
            "hydraulically smooth"
        } else if ks_plus < KS_PLUS_ROUGH {
            "transitionally rough"
        } else {
            "fully rough"
        }
    }

    /// A short description, "sand grain k_s = 0.1 mm".
    pub fn summary(&self) -> String {
        match *self {
            WallRoughness::SandGrain { height } => {
                format!("sand grain k_s = {}", length_text(height))
            }
            WallRoughness::Colebrook { height, constant } => match constant {
                Some(c) => format!(
                    "sand grain k_s = {}, Colebrook C_s = {c}",
                    length_text(height)
                ),
                None => format!("sand grain k_s = {}, Colebrook", length_text(height)),
            },
            WallRoughness::RoughnessLength { length } => {
                format!("roughness length z₀ = {}", length_text(length))
            }
        }
    }

    /// What is wrong with the numbers, if anything, in words with the fix.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x > 0.0;
        match *self {
            WallRoughness::SandGrain { height } | WallRoughness::Colebrook { height, .. } if !ok(height) => Some(
                "the sand-grain height k_s must be above zero, in metres (new ship paint 30 μm = 3e-5 m, commercial steel pipe 45 μm); for a smooth wall remove the roughness".into(),
            ),
            WallRoughness::Colebrook { constant: Some(c), .. } if !ok(c) => {
                Some(format!("the roughness constant C_s must be above zero (typically 0.2 to 1; leave it out for 0.26, Nikuradse's fully rough limit), not {c}"))
            }
            WallRoughness::RoughnessLength { length } if !ok(length) => Some(
                "the roughness length z₀ must be above zero, in metres (open sea 0.0002, open land 0.03, suburbs 0.5)".into(),
            ),
            _ => None,
        }
    }
}

/// Colebrook's C_s that gives Nikuradse's fully rough line for a smooth law of intercept `b`:
/// e^{κ(b − 8.5)}, 0.2585 for B = 5.2.
pub fn colebrook_constant(b: f64) -> f64 {
    (KAPPA * (b - B_ROUGH)).exp()
}

/// ΔB of the fully rough regime for a smooth law of intercept `b`, b − 8.5 + ln(k_s⁺)/κ (zero
/// or more).
pub fn fully_rough_delta_b(ks_plus: f64, b: f64) -> f64 {
    if ks_plus.is_nan() || ks_plus <= 0.0 {
        return 0.0;
    }
    (b - B_ROUGH + ks_plus.ln() / KAPPA).max(0.0)
}

/// Nikuradse's roughness function of uniform sand, Cebeci & Bradshaw's (1977) fit: 0 below
/// k_s⁺ = 2.25, the fully rough line B − 8.5 + ln(k_s⁺)/κ above 90, between them that line
/// times sin(π/2 · ln(k_s⁺/2.25)/ln(90/2.25)) (= sin(0.4258 (ln k_s⁺ − 0.811))). The line is
/// negative just above k_s⁺ = 2.25 (below 3.9 with κ = 0.41, B = 5.2), where ΔB is held at 0.
/// `b` is the intercept of the smooth law (5.2).
pub fn nikuradse_delta_b(ks_plus: f64, b: f64) -> f64 {
    if ks_plus.is_nan() || ks_plus <= KS_PLUS_SMOOTH {
        return 0.0;
    }
    let line = fully_rough_delta_b(ks_plus, b);
    if ks_plus >= KS_PLUS_ROUGH {
        return line;
    }
    let s = (std::f64::consts::FRAC_PI_2 * (ks_plus / KS_PLUS_SMOOTH).ln()
        / (KS_PLUS_ROUGH / KS_PLUS_SMOOTH).ln())
    .sin();
    (line * s).max(0.0)
}

/// Colebrook's roughness function ΔB = ln(1 + C_s k_s⁺)/κ with roughness constant `cs`.
pub fn colebrook_delta_b(ks_plus: f64, cs: f64) -> f64 {
    if ks_plus.is_nan() || ks_plus <= 0.0 {
        return 0.0;
    }
    (cs * ks_plus).ln_1p() / KAPPA
}

/// Equivalent sand-grain height of a roughness length z₀: k_s = e^{8.5κ} z₀ ≈ 32.6 z₀, where
/// the fully rough log law ln(y/k_s)/κ + 8.5 is the wind profile ln(y/z₀)/κ.
pub fn sand_grain_from_length(z0: f64) -> f64 {
    z0 * (B_ROUGH * KAPPA).exp()
}

/// Roughness length of a fully rough sand-grain height: z₀ = e^{−8.5κ} k_s ≈ k_s/32.6.
pub fn length_from_sand_grain(k_s: f64) -> f64 {
    k_s * (-B_ROUGH * KAPPA).exp()
}

/// The sand-grain height that wall functions of the form u⁺ = ln(E y⁺/(1 + C_s k_s⁺))/κ (Fluent,
/// CFX; E = 9.793) need for a ground of roughness length z₀: k_s = 9.793 z₀/C_s (Blocken,
/// Stathopoulos & Carmeliet 2007, eq. 7). For comparing with runs of those codes;
/// FluidCraft takes z₀ itself ([`WallRoughness::RoughnessLength`]).
pub fn blocken_sand_grain(z0: f64, cs: f64) -> f64 {
    9.793 * z0 / cs
}

/// The ITTC 1978 roughness allowance of a ship hull (Townsin's formula, 17th ITTC 1984):
/// ΔC_F = 0.044 [(AHR/L)^{1/3} − 10 Re^{−1/3}] + 0.000125, with the average hull roughness
/// `ahr` (m; 150 μm for a new hull), the waterline length `length` (m) and the Reynolds number
/// `re` = V L/ν.
pub fn ittc_roughness_allowance(ahr: f64, length: f64, re: f64) -> f64 {
    0.044 * ((ahr / length).cbrt() - 10.0 * re.powf(-1.0 / 3.0)) + 0.000125
}

/// Darcy friction factor of a pipe of diameter D with relative roughness `ks_over_d` = k_s/D
/// at Reynolds number `re` = U D/ν, from the Colebrook–White equation
/// 1/√f = −2 log₁₀(k_s/(3.7 D) + 2.51/(Re √f)) (Colebrook 1939), by fixed-point iteration.
pub fn colebrook_friction_factor(re: f64, ks_over_d: f64) -> f64 {
    let mut x = 8.0f64; // 1/√f
    for _ in 0..200 {
        let next = -2.0 * (ks_over_d / 3.7 + 2.51 * x / re).log10();
        if (next - x).abs() < 1e-14 * x.abs() {
            x = next;
            break;
        }
        x = next;
    }
    1.0 / (x * x)
}

/// Darcy friction factor of a fully rough pipe, 1/√f = 2 log₁₀(3.7 D/k_s) (the fully rough limit
/// of Colebrook's equation, Nikuradse's 1.14 + 2 log₁₀(D/k_s)).
pub fn fully_rough_friction_factor(ks_over_d: f64) -> f64 {
    let x = 2.0 * (3.7 / ks_over_d).log10();
    1.0 / (x * x)
}

/// Hull conditions with their average hull roughness AHR (Rt50) and equivalent sand-grain
/// height k_s, both in μm (Schultz 2007, Table 2).
pub const HULL_SURFACES: [(&str, f64, f64); 7] = [
    ("Hydraulically smooth surface", 0.0, 0.0),
    ("Typical as-applied antifouling coating", 150.0, 30.0),
    ("Deteriorated coating or light slime", 300.0, 100.0),
    ("Heavy slime", 600.0, 300.0),
    ("Small calcareous fouling or weed", 1000.0, 1000.0),
    ("Medium calcareous fouling", 3000.0, 3000.0),
    ("Heavy calcareous fouling", 10000.0, 10000.0),
];

/// A length in m, mm or μm, whichever reads best, or in the unit preferred for lengths.
pub fn length_text(x: f64) -> String {
    if shown_in("m") != "m" {
        written(x, "m", trim)
    } else if x >= 0.1 {
        format!("{} m", trim(x))
    } else if x >= 1e-4 {
        format!("{} mm", trim(x * 1e3))
    } else {
        format!("{} μm", trim(x * 1e6))
    }
}

fn trim(x: f64) -> String {
    let s = format!("{x:.3}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// The case check's findings on the roughness `rough` of boundary `b` of region `r` (tree node
/// `bn`), whose physics is `phys`.
pub fn boundary_issues(
    r: &Region,
    b: &Boundary,
    rough: &WallRoughness,
    phys: Option<&Continuum>,
    bn: &NodePath,
) -> Vec<Issue> {
    let mut v = Vec::new();
    let remove = json!({"region": r.name, "name": b.name, "roughness": null});
    if let Some(p) = rough.problem() {
        v.push(Issue::error(bn.clone(), p).rule("boundary.roughness"));
    }
    match b.kind {
        BoundaryKind::Wall { slip: false } => {}
        BoundaryKind::Wall { slip: true } => v.push(
            Issue::warning(bn.clone(), format!("boundary \"{}\" is a slip wall, which has no friction; its roughness is ignored", b.name))
                .rule("boundary.roughness_kind")
                .fix("Remove the roughness", "boundary.roughness", remove.clone()),
        ),
        _ => v.push(
            Issue::warning(bn.clone(), format!("boundary \"{}\" is not a wall: roughness belongs on a no-slip wall and is ignored here", b.name))
                .rule("boundary.roughness_kind")
                .fix("Remove the roughness", "boundary.roughness", remove.clone()),
        ),
    }
    if let Some(c) = phys {
        if !c.turbulence.uses_wall_treatment() {
            let what = match c.turbulence {
                Turbulence::Laminar | Turbulence::Inviscid => "has no turbulence model",
                _ => "is an LES, whose wall model has no roughness yet",
            };
            let mut issue = Issue::warning(
                bn.clone(),
                format!(
                    "boundary \"{}\" is rough, but physics \"{}\" {what}: the roughness acts through the turbulence model's law of the wall, so it is ignored. Laminar flow over roughness needs the roughness in the geometry",
                    b.name, r.physics
                ),
            )
            .rule("boundary.roughness_unused");
            if matches!(c.turbulence, Turbulence::Laminar) {
                issue = issue.fix(
                    "Use k-ω SST",
                    "physics.set",
                    json!({"name": r.physics, "turbulence": Turbulence::KOmegaSst}),
                );
            }
            v.push(issue);
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roughness_functions() {
        // Cebeci–Bradshaw: smooth, continuous at both ends, fully rough line above 90
        assert_eq!(nikuradse_delta_b(2.0, B), 0.0);
        assert_eq!(nikuradse_delta_b(2.25, B), 0.0);
        let line = |k: f64| B - B_ROUGH + k.ln() / KAPPA;
        assert!((nikuradse_delta_b(90.0 - 1e-9, B) - line(90.0)).abs() < 1e-6);
        assert!((nikuradse_delta_b(500.0, B) - line(500.0)).abs() < 1e-12);
        let mut last = 0.0;
        for i in 0..400 {
            let k = 2.0 * 1.02f64.powi(i);
            let d = nikuradse_delta_b(k, B);
            assert!(
                d >= last - 1e-12 && d.is_finite(),
                "k+ {k}: {d} after {last}"
            );
            last = d;
        }
        // the fully rough law: u+ = ln(y+)/κ + B − ΔB = ln(y/k_s)/κ + 8.5
        let (yp, kp): (f64, f64) = (1000.0, 200.0);
        let up = yp.ln() / KAPPA + B - nikuradse_delta_b(kp, B);
        // with another smooth law the fully rough layer is the same
        let r = WallRoughness::sand_grain(1.0);
        let up_sa = yp.ln() / KAPPA + 5.03 - r.delta_b_for(kp, 5.03);
        assert!((up_sa - up).abs() < 1e-12);
        assert!((up - ((yp / kp).ln() / KAPPA + B_ROUGH)).abs() < 1e-12);
        // Colebrook with its automatic constant has the same fully rough limit
        let c = WallRoughness::Colebrook {
            height: 1e-3,
            constant: None,
        };
        assert!((c.constant() - 0.2585).abs() < 1e-3, "{}", c.constant());
        assert!((c.delta_b(1e7) - line(1e7)).abs() < 1e-5);
        assert!(c.delta_b(1.0) > 0.0 && c.delta_b(1.0) < 0.7);
        // a roughness length is always fully rough
        let z = WallRoughness::roughness_length(0.1);
        assert!(
            (z.sand_grain_height() / 0.1 - 32.6).abs() < 0.1,
            "{}",
            z.sand_grain_height()
        );
        assert!((z.length() - 0.1).abs() < 1e-15);
        assert!((WallRoughness::sand_grain(3.26).length() - 0.1).abs() < 1e-3);
        // Colebrook: its fully rough limit, the sand grain's with the automatic C_s
        let c = |constant| WallRoughness::Colebrook {
            height: 3.26,
            constant,
        };
        assert!((c(None).length() - WallRoughness::sand_grain(3.26).length()).abs() < 1e-15);
        let z = c(Some(0.5)).length();
        let (y, ks_plus): (f64, f64) = (10.0, 1e6);
        let law = (y / 3.26 * ks_plus).ln() / KAPPA + B - c(Some(0.5)).delta_b(ks_plus);
        assert!((law - (y / z).ln() / KAPPA).abs() < 1e-5, "{law} {z}");
        // Blocken et al.'s relation for E/C_s wall functions: k_s = 9.793 z₀ / C_s
        assert!((blocken_sand_grain(0.03, 0.5) - 0.58758).abs() < 1e-9);
    }

    #[test]
    fn pipe_friction_and_hull_allowance() {
        // Colebrook–White against its own equation, and the fully rough limit
        for (re, r) in [(1e5, 1e-3), (1e6, 1e-4), (1e7, 1e-2), (4e4, 0.0)] {
            let f: f64 = colebrook_friction_factor(re, r);
            let x = 1.0 / f.sqrt();
            let rhs = -2.0 * (r / 3.7 + 2.51 * x / re).log10();
            assert!((x - rhs).abs() < 1e-10, "Re {re} k/D {r}: {x} {rhs}");
        }
        // Moody chart: k/D = 0.01 at Re = 10⁸ is fully rough, f = 0.0379
        assert!((fully_rough_friction_factor(0.01) - 0.03785).abs() < 1e-4);
        assert!(
            (colebrook_friction_factor(1e8, 0.01) / fully_rough_friction_factor(0.01) - 1.0).abs()
                < 1e-3
        );
        // ITTC: a 230 m hull at Re = 2·10⁹ with AHR 150 μm: ΔC_F ≈ 0.16·10⁻³
        let dcf = ittc_roughness_allowance(ITTC_HULL_ROUGHNESS, 230.0, 2e9);
        assert!(dcf > 0.1e-3 && dcf < 0.3e-3, "{dcf}");
    }

    #[test]
    fn the_command_and_the_case_check() {
        use crate::setup::templates::wind_tunnel;
        use crate::setup::{material, SetupEdit};
        let mut s = wind_tunnel("car.stl".into(), 1.0, 20.0, material("Air").unwrap());
        let edit = |v: serde_json::Value| serde_json::from_value::<SetupEdit>(v).unwrap();
        s.apply(edit(
            json!({"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_sst"}),
        ))
        .unwrap();
        let rough = |s: &crate::setup::Setup, b: &str| {
            s.regions
                .by_name("Tunnel")
                .unwrap()
                .boundaries
                .by_name(b)
                .unwrap()
                .roughness
        };
        let ours = |s: &crate::setup::Setup| {
            s.issues()
                .into_iter()
                .filter(|i| i.rule.starts_with("boundary.roughness"))
                .collect::<Vec<_>>()
        };
        // smooth by default, and a boundary written before roughness existed loads smooth
        assert_eq!(rough(&s, "Part surface"), None);
        let old: Boundary = serde_json::from_value(
            json!({"name": "Hull", "surfaces": ["Hull/surface"], "type": "wall"}),
        )
        .unwrap();
        assert_eq!(old.roughness, None);
        assert!(!serde_json::to_string(&old).unwrap().contains("roughness"));
        // the command makes a wall rough, refuses other boundaries and bad numbers
        let set = |name: &str, r: serde_json::Value| {
            edit(
                json!({"command": "boundary.roughness", "region": "Tunnel", "name": name, "roughness": r}),
            )
        };
        let e = set(
            "Part surface",
            json!({"type": "sand_grain", "height": 1e-4}),
        );
        assert_eq!(e.id(), "boundary.roughness");
        s.apply(e).unwrap();
        assert_eq!(
            rough(&s, "Part surface"),
            Some(WallRoughness::sand_grain(1e-4))
        );
        assert!(ours(&s).is_empty(), "{:?}", ours(&s));
        assert!(s
            .apply(set("Inlet", json!({"type": "sand_grain", "height": 1e-4})))
            .is_err());
        assert!(s
            .apply(set(
                "Tunnel sides",
                json!({"type": "sand_grain", "height": 1e-4})
            ))
            .is_err());
        assert!(s
            .apply(set(
                "Part surface",
                json!({"type": "sand_grain", "height": 0.0})
            ))
            .is_err());
        // it survives a save and load
        let back: crate::setup::Setup =
            serde_json::from_str(&serde_json::to_string(&s).unwrap()).unwrap();
        assert_eq!(
            rough(&back, "Part surface"),
            Some(WallRoughness::sand_grain(1e-4))
        );
        // a laminar flow ignores it, and the check offers a turbulence model
        s.apply(edit(
            json!({"command": "physics.set", "name": "Fluid", "turbulence": "laminar"}),
        ))
        .unwrap();
        let i = ours(&s);
        assert!(
            i.iter().any(|i| i.rule == "boundary.roughness_unused"
                && i.fix.as_ref().is_some_and(|f| f.command == "physics.set")),
            "{i:?}"
        );
        // roughness written on a slip wall by hand is flagged, with a fix that removes it
        s.apply(edit(
            json!({"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_sst"}),
        ))
        .unwrap();
        let t = s.regions.find("Tunnel").unwrap();
        let r = s.regions.get_mut(t).unwrap();
        let b = r.boundaries.find("Tunnel sides").unwrap();
        r.boundaries.get_mut(b).unwrap().roughness = Some(WallRoughness::roughness_length(0.03));
        let i = ours(&s);
        let kind = i
            .iter()
            .find(|i| i.rule == "boundary.roughness_kind")
            .expect("kind");
        let fix = kind.fix.as_ref().unwrap();
        assert_eq!(fix.command, "boundary.roughness");
        s.apply(serde_json::from_value(json!({"command": "boundary.roughness", "region": "Tunnel", "name": "Tunnel sides", "roughness": null})).unwrap()).unwrap();
        assert!(ours(&s).is_empty());
    }

    #[test]
    fn problems_and_serde() {
        assert!(WallRoughness::sand_grain(1e-4).problem().is_none());
        assert!(WallRoughness::sand_grain(0.0).problem().is_some());
        assert!(WallRoughness::sand_grain(f64::NAN).problem().is_some());
        assert!(WallRoughness::Colebrook {
            height: 1e-4,
            constant: Some(-1.0)
        }
        .problem()
        .is_some());
        assert!(WallRoughness::roughness_length(-0.1).problem().is_some());
        let r: WallRoughness =
            serde_json::from_str(r#"{"type": "roughness_length", "length": 0.03}"#).unwrap();
        assert_eq!(r, WallRoughness::roughness_length(0.03));
        let s = serde_json::to_string(&WallRoughness::Colebrook {
            height: 2e-5,
            constant: None,
        })
        .unwrap();
        assert_eq!(s, r#"{"type":"colebrook","height":0.00002}"#);
        assert_eq!(
            WallRoughness::sand_grain(3e-5).summary(),
            "sand grain k_s = 30 μm"
        );
        assert_eq!(
            WallRoughness::roughness_length(0.5).summary(),
            "roughness length z₀ = 0.5 m"
        );
    }
}
