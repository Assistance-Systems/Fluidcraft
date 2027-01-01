// SPDX-License-Identifier: AGPL-3.0-or-later
//! Which turbulence treatment an external flow needs, from its Reynolds number and the
//! turbulence of the incoming flow: the rule behind FluidCraft's automatic turbulence model and
//! the best-practice advice on it.
//!
//! A boundary layer starts laminar at the front of a body and turns turbulent where its
//! momentum-thickness Reynolds number Re_θ reaches the transition value, which falls as the
//! free-stream turbulence rises. Abu-Ghannam & Shaw (1980) correlated the start of transition
//! on flat plates at zero pressure gradient as
//!
//!   Re_θs = 163 + exp(6.91 − Tu)   (Tu in %),
//!
//! from natural transition in quiet flow (Re_θs ≈ 1170 as Tu → 0) to bypass transition at a
//! few percent. With the laminar (Blasius) growth Re_θ = 0.664 √Re_x the boundary layer stays
//! laminar up to Re_x = (Re_θs / 0.664)²: 6.4e5 at 1 % turbulence, 2.6e6 at 0.1 %. Over a body
//! of length L (along the flow) that is the share Re_xs / Re_L of its length.
//!
//! * Re_L below 1000: the whole flow stays laminar, wake included: no turbulence model.
//! * Laminar share of 5 % or more: a transition model, which predicts where each boundary layer
//!   turns turbulent. A fully turbulent model overstates the friction over the laminar part
//!   (about 7 % of the friction drag of a plate at 6 % laminar share), and on bluff bodies
//!   below the drag crisis it puts separation too far back.
//! * Otherwise transition comes within the first 5 % of the body and a fully turbulent model
//!   (k-ω SST) is enough, as for ships, cars and lifeboats at full scale.
//!
//! Where a wall is rough, as the ground under a wind is, a fully turbulent model takes the place of
//! the transition model, which knows nothing of what roughness does to a boundary layer.
//!
//! The estimate ignores pressure gradients (a favourable one delays transition, an adverse one
//! brings it forward), and takes the turbulence of the inlet for that at the body; a run with the
//! transition model finds the real transition lines.
//!
//! The flow inside the parts (a pipe, a duct, a valve) goes by the Reynolds number of its mean
//! speed and the hydraulic diameter where it is fastest ([`Passage`], [`passage_turbulence`]):
//! laminar below 2300, where a disturbance in a pipe dies out (White, Fluid Mechanics, chapter 6),
//! turbulent above.
//!
//! Where nothing blows, and the fluid rises along parts that make heat, it goes by the Rayleigh number on their height
//! ([`rising_turbulence`]).
//!
//! It also gives the Mach number of a gas flow ([`gas_mach`]) and its range ([`MachRegime`]).
//! The lattice Boltzmann solver and the pressure-based finite-volume solver with a constant
//! density keep the density constant, which holds below Mach 0.3; the pressure-based solver
//! with an ideal gas lets it compress up to about Mach 0.8, and the density-based solver at any
//! speed.

use crate::resolved::{Input, Resolved};
use crate::setup::Turbulence;
use serde::{Deserialize, Serialize};

/// Below this Reynolds number (on the body's length) the whole flow stays laminar.
pub const LAMINAR_BELOW_RE: f64 = 1e3;

/// Below this laminar share of the body, a fully turbulent model is enough.
pub const TURBULENT_BELOW_SHARE: f64 = 0.05;

/// Stable id of the rule, for `Resolved` values, issues and help pages.
pub const RULE: &str = "physics.turbulence.regime";

/// Stable id of the rule for the flow inside the parts ([`passage_turbulence`]).
pub const PASSAGE_RULE: &str = "physics.turbulence.passage";

/// Stable id of the rule for the fluid that only warmth moves ([`rising_turbulence`]).
pub const RISING_RULE: &str = "physics.turbulence.rising";

/// From about this Rayleigh number on, on the height of what is warm, the fluid that rises along it is turbulent (Incropera &
/// DeWitt, chapter 9).
pub const RISING_TURBULENT_FROM_RA: f64 = 1e9;

/// Below this Reynolds number of the mean speed and the hydraulic diameter, the flow through a
/// passage is laminar.
pub const PASSAGE_LAMINAR_BELOW_RE: f64 = 2300.0;

/// From this one on it is turbulent. Between the two it switches back and forth.
pub const PASSAGE_TURBULENT_FROM_RE: f64 = 4000.0;

/// What the boundary layers on a body do.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Regime {
    /// The whole flow is laminar, wake included.
    Laminar,
    /// The boundary layers start laminar and turn turbulent on the body (or separate first).
    Transitional,
    /// Transition comes within the first few percent of the body.
    Turbulent,
}

impl Regime {
    pub fn label(self) -> &'static str {
        match self {
            Regime::Laminar => "laminar",
            Regime::Transitional => "transitional",
            Regime::Turbulent => "turbulent",
        }
    }
}

/// The turbulence treatment a flow needs, with why.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Recommendation {
    pub regime: Regime,
    /// The model for the regime: laminar, k-ω SST with the γ transition model (without rough walls),
    /// or k-ω SST.
    pub model: Turbulence,
    /// Estimated share of the body's length with laminar boundary layers, 0 to 1.
    pub laminar_share: f64,
    /// Estimated Re_x (from the front of the body) where transition starts.
    pub transition_re_x: f64,
    /// Why, in plain words.
    pub reason: String,
}

/// Re_x at the start of transition on a flat plate at zero pressure gradient for a free-stream
/// turbulence intensity `intensity` (u′/U, 0.01 = 1 %): Abu-Ghannam & Shaw (1980) with the
/// Blasius momentum thickness.
pub fn transition_re_x(intensity: f64) -> f64 {
    let tu = 100.0 * intensity.max(0.0);
    let re_theta = 163.0 + (6.91 - tu).exp();
    (re_theta / 0.664).powi(2)
}

/// The turbulence treatment for an external flow with Reynolds number `re` = U L / ν (L the
/// body's length along the flow) and free-stream turbulence intensity `intensity` (0.01 = 1 %).
/// `rough`: the body or another wall in the flow is rough.
pub fn recommend_turbulence(re: f64, intensity: f64, rough: bool) -> Recommendation {
    let re_xs = transition_re_x(intensity);
    let share = if re > 0.0 { (re_xs / re).min(1.0) } else { 1.0 };
    let tu = format!("{} %", round_sig(100.0 * intensity.max(0.0), 2));
    let (regime, model, reason) = if re < LAMINAR_BELOW_RE {
        (
            Regime::Laminar,
            Turbulence::Laminar,
            format!("the Reynolds number {} is below {}: the flow around the body stays laminar, wake included, so it needs no turbulence model", sci(re), sci(LAMINAR_BELOW_RE)),
        )
    } else if share >= TURBULENT_BELOW_SHARE {
        let part = if share >= 1.0 {
            "over the whole body".to_string()
        } else {
            format!("over about {} % of the body", percent(share))
        };
        let on = format!("{part} (transition starts near Re_x {} at {tu} free-stream turbulence)", sci(re_xs));
        let (model, reason) = if rough {
            (
                Turbulence::KOmegaSst,
                format!("on smooth walls the boundary layers would stay laminar {on}, but a wall is rough here, and the transition model knows nothing of what roughness does to them: a fully turbulent model"),
            )
        } else {
            (
                Turbulence::KOmegaSstGamma,
                format!("the boundary layers stay laminar {on}: a transition model predicts where they turn turbulent, while a fully turbulent model overstates the friction there and, on blunt bodies, moves separation"),
            )
        };
        (Regime::Transitional, model, reason)
    } else {
        (
            Regime::Turbulent,
            Turbulence::KOmegaSst,
            format!(
                "transition comes within the first {} % of the body (near Re_x {} at {tu} free-stream turbulence), so a fully turbulent model is enough",
                percent(share).max(1),
                sci(re_xs)
            ),
        )
    };
    Recommendation {
        regime,
        model,
        laminar_share: share,
        transition_re_x: re_xs,
        reason,
    }
}

/// The automatic turbulence model for a flow, as an explainable value (rule [`RULE`]).
pub fn auto_turbulence(re: f64, intensity: f64, rough: bool) -> Resolved<Turbulence> {
    let r = recommend_turbulence(re, intensity, rough);
    Resolved::auto(
        r.model,
        RULE,
        format!("{} flow: {}", r.regime.label(), r.reason),
        vec![
            Input::new("Reynolds number (body length)", sci(re)),
            Input::new(
                "free-stream turbulence intensity",
                format!("{} %", round_sig(100.0 * intensity.max(0.0), 2)),
            ),
            Input::new(
                "laminar share of the body (estimate)",
                format!("{} %", percent(r.laminar_share)),
            ),
        ],
    )
}

/// The flow through the passages inside the parts, where it is fastest.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Passage {
    /// Mean speed there, m/s.
    pub speed: f64,
    /// Kinematic viscosity, m²/s.
    pub nu: f64,
    /// Hydraulic diameter there, m.
    pub diameter: f64,
}

impl Passage {
    /// Reynolds number of the mean speed and the hydraulic diameter.
    pub fn re(&self) -> f64 {
        if self.nu > 0.0 {
            self.speed * self.diameter / self.nu
        } else {
            0.0
        }
    }
}

/// The automatic turbulence model for the flow inside the parts, as an explainable value (rule
/// [`PASSAGE_RULE`]). `passage` is where that flow is fastest, `None` when nothing says how much of
/// it comes in.
pub fn passage_turbulence(passage: Option<Passage>) -> Resolved<Turbulence> {
    let Some(p) = passage.filter(|p| p.re().is_finite() && p.re() > 0.0) else {
        let why = "no opening says how fast the flow inside the parts is, so it counts as turbulent";
        return Resolved::auto(Turbulence::KOmegaSst, PASSAGE_RULE, why, vec![]);
    };
    let re = p.re();
    let (model, why) = if re < PASSAGE_LAMINAR_BELOW_RE {
        (Turbulence::Laminar, format!("laminar flow: the Reynolds number of the passages, {}, is below {PASSAGE_LAMINAR_BELOW_RE}, where disturbances die out", sci(re)))
    } else if re < PASSAGE_TURBULENT_FROM_RE {
        (
            Turbulence::KOmegaSst,
            format!("between laminar and turbulent: the Reynolds number of the passages is {}, where a real flow switches between the two, and the turbulent one has the higher pressure drop", sci(re)),
        )
    } else {
        (Turbulence::KOmegaSst, format!("turbulent flow: the Reynolds number of the passages is {}, above {PASSAGE_TURBULENT_FROM_RE}", sci(re)))
    };
    Resolved::auto(
        model,
        PASSAGE_RULE,
        why,
        vec![
            Input::new("Reynolds number (hydraulic diameter)", sci(re)),
            Input::new("mean speed where the flow is fastest", format!("{} m/s", round_sig(p.speed, 3))),
            Input::new("hydraulic diameter there", format!("{} m", round_sig(p.diameter, 3))),
        ],
    )
}

/// The automatic turbulence model where nothing blows and the fluid rises along parts that make heat, as an explainable value
/// (rule [`RISING_RULE`]), from the Rayleigh number on their height.
pub fn rising_turbulence(rayleigh: f64) -> Resolved<Turbulence> {
    let (model, how) = if rayleigh < RISING_TURBULENT_FROM_RA {
        (
            Turbulence::Laminar,
            format!(
                "laminar flow: what rises along the parts by their warmth has a Rayleigh number of {}, and stays laminar below {}",
                sci(rayleigh),
                sci(RISING_TURBULENT_FROM_RA)
            ),
        )
    } else {
        (
            Turbulence::KOmegaSst,
            format!("turbulent flow: what rises along the parts by their warmth has a Rayleigh number of {}, above {}", sci(rayleigh), sci(RISING_TURBULENT_FROM_RA)),
        )
    };
    Resolved::auto(model, RISING_RULE, how, vec![Input::new("Rayleigh number (height of the parts)", sci(rayleigh))])
}

/// `x` as a whole percentage, at least 1 for a share above zero.
fn percent(share: f64) -> u32 {
    let p = (100.0 * share).round() as u32;
    if p == 0 && share > 0.0 {
        1
    } else {
        p
    }
}

/// `x` with `digits` significant digits, without trailing zeros ("1", "0.87", "3.5").
fn round_sig(x: f64, digits: i32) -> String {
    if x == 0.0 || !x.is_finite() {
        return "0".into();
    }
    let scale = 10f64.powi(digits - 1 - x.abs().log10().floor() as i32);
    let r = (x * scale).round() / scale;
    let s = format!("{r:.6}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// A Reynolds number in short scientific form ("6.7e5"), plain below 10 000.
fn sci(x: f64) -> String {
    if x.abs() < 1e4 {
        return round_sig(x, 3);
    }
    let mut e = x.abs().log10().floor() as i32;
    let mut m = ((x / 10f64.powi(e)) * 10.0).round() / 10.0;
    if m.abs() >= 10.0 {
        m /= 10.0;
        e += 1;
    }
    format!("{}e{e}", round_sig(m, 2))
}

// ------------------------------------------------------------------ Mach number

/// Speed of sound in air at 15 °C, m/s: √(γ R T) with γ = 1.4, R = 287.05 J/(kg K) and
/// T = 288.15 K.
pub const AIR_SOUND_SPEED: f64 = 340.29;

/// A fluid lighter than this, kg/m³, is taken as a gas. No material carries gas data yet, so
/// every gas is taken as air at 15 °C.
pub const GAS_BELOW_DENSITY: f64 = 50.0;

/// Below this Mach number the density of a gas changes by less than about 5 % and the flow
/// counts as incompressible.
pub const INCOMPRESSIBLE_BELOW_MACH: f64 = 0.3;

/// From about this free-stream Mach number the flow reaches the speed of sound somewhere on
/// most bodies, and shock waves can form (the critical Mach number, about 0.6 to 0.85
/// depending on the shape).
pub const SHOCKS_FROM_MACH: f64 = 0.7;

/// Whether a fluid of `density` (kg/m³) is taken as a gas.
pub fn is_gas(density: f64) -> bool {
    density > 0.0 && density < GAS_BELOW_DENSITY
}

/// Mach number of a flow at `speed` (m/s) in a fluid of `density` (kg/m³): the speed over the
/// speed of sound in air at 15 °C when the fluid is a gas. None for a liquid.
pub fn gas_mach(speed: f64, density: f64) -> Option<f64> {
    if is_gas(density) && speed.is_finite() {
        Some(speed.abs() / AIR_SOUND_SPEED)
    } else {
        None
    }
}

/// The speed (m/s) that a difference in pressure (`drop`, Pa) gives a fluid of `density` (kg/m³) at most, when none of it
/// is lost on the way. For a liquid it is Bernoulli's. A gas gets colder as it expands and so ends slower; it is taken as
/// one of two-atom molecules, as air is, that leaves into the pressure of the air around us.
pub fn speed_of_a_drop(drop: f64, density: f64) -> f64 {
    const ATMOSPHERE: f64 = 101_325.0;
    let drop = drop.max(0.0);
    if !is_gas(density) {
        return (2.0 * drop / density).sqrt();
    }
    // from rest: u² = 2 c_p (T₀ − T), with T / T₀ = (p / p₀)^((γ − 1) / γ) and γ = 1.4
    let colder = (ATMOSPHERE / (ATMOSPHERE + drop)).powf(2.0 / 7.0);
    (7.0 * ATMOSPHERE / density * (1.0 - colder)).sqrt()
}

/// The speed range a Mach number is in.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MachRegime {
    /// Below Mach 0.3.
    Incompressible,
    /// Mach 0.3 to 0.8.
    Subsonic,
    /// Mach 0.8 to 1.2.
    Transonic,
    /// Above Mach 1.2.
    Supersonic,
}

impl MachRegime {
    pub fn of(mach: f64) -> MachRegime {
        if mach < INCOMPRESSIBLE_BELOW_MACH {
            MachRegime::Incompressible
        } else if mach < 0.8 {
            MachRegime::Subsonic
        } else if mach <= 1.2 {
            MachRegime::Transonic
        } else {
            MachRegime::Supersonic
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_rises_by_its_warmth_is_laminar_until_it_is_high_or_hot_enough() {
        // a plate 15 cm high, and a wall of 2 m
        for (ra, model, says) in [
            (1.7e7, Turbulence::Laminar, "laminar flow: what rises along the parts by their warmth has a Rayleigh number of 1.7e7, and stays laminar below 1e9"),
            (3e10, Turbulence::KOmegaSst, "turbulent flow: what rises along the parts by their warmth has a Rayleigh number of 3e10, above 1e9"),
        ] {
            let r = rising_turbulence(ra);
            assert_eq!(r.value, model);
            let crate::resolved::Source::Auto { rule, formula, inputs } = &r.source else { panic!("{r:?}") };
            assert_eq!((rule.as_str(), formula.as_str(), inputs.len()), (RISING_RULE, says, 1));
        }
    }

    #[test]
    fn transition_moves_forward_as_the_free_stream_turbulence_rises() {
        // Abu-Ghannam & Shaw at zero pressure gradient, Blasius growth
        assert!(
            (transition_re_x(0.001) / 2.60e6 - 1.0).abs() < 0.01,
            "{}",
            transition_re_x(0.001)
        );
        assert!(
            (transition_re_x(0.01) / 6.41e5 - 1.0).abs() < 0.01,
            "{}",
            transition_re_x(0.01)
        );
        assert!(
            (transition_re_x(0.03) / 1.03e5 - 1.0).abs() < 0.01,
            "{}",
            transition_re_x(0.03)
        );
        // quiet flow: natural transition near Re_x 3e6
        assert!(
            (transition_re_x(0.0) / 3.08e6 - 1.0).abs() < 0.01,
            "{}",
            transition_re_x(0.0)
        );
        let mut last = f64::MAX;
        for i in 0..100 {
            let re = transition_re_x(i as f64 * 1e-3);
            assert!(re < last);
            last = re;
        }
    }

    #[test]
    fn the_regime_follows_reynolds_number_and_turbulence() {
        // a sphere at Re 100: laminar
        let r = recommend_turbulence(100.0, 0.01, false);
        assert_eq!((r.regime, r.model), (Regime::Laminar, Turbulence::Laminar));
        // the Studio's default sphere (1 m at 10 m/s in air, Re 6.7e5, 1 % turbulence): the
        // boundary layer is laminar to about the equator, the drag crisis
        let r = recommend_turbulence(6.7e5, 0.01, false);
        assert_eq!((r.regime, r.model), (Regime::Transitional, Turbulence::KOmegaSstGamma));
        assert!(r.laminar_share > 0.9, "{r:?}");
        // a model-scale hull (KCS, Re 1.4e7 on the length, 1 %): laminar over under 5 %
        let r = recommend_turbulence(1.4e7, 0.01, false);
        assert_eq!(r.regime, Regime::Turbulent, "{r:?}");
        // a lifeboat at full scale (10 m at 10 m/s in water, Re 1e8)
        let r = recommend_turbulence(1e8, 0.01, false);
        assert_eq!((r.regime, r.model), (Regime::Turbulent, Turbulence::KOmegaSst));
        assert!(r.laminar_share < 0.01);
        // the same hull in a quiet flow (0.1 %) has a long laminar run: transitional
        assert_eq!(recommend_turbulence(1.4e7, 0.001, false).regime, Regime::Transitional);
        // the boundary: laminar share exactly 5 %
        let re = transition_re_x(0.01) / TURBULENT_BELOW_SHARE;
        assert_eq!(recommend_turbulence(re * 0.999, 0.01, false).regime, Regime::Transitional);
        assert_eq!(recommend_turbulence(re * 1.001, 0.01, false).regime, Regime::Turbulent);
        // a sign 0.14 m along a wind of 10 m/s: a transition model, but for the rough ground it stands on
        let sign = |rough| recommend_turbulence(9.4e4, 0.13, rough);
        assert_eq!((sign(false).model, sign(true).model), (Turbulence::KOmegaSstGamma, Turbulence::KOmegaSst));
        assert_eq!((sign(true).regime, sign(true).laminar_share), (Regime::Transitional, sign(false).laminar_share));
        for (re, model) in [(100.0, Turbulence::Laminar), (1e8, Turbulence::KOmegaSst)] {
            assert_eq!(recommend_turbulence(re, 0.01, true).model, model);
        }
    }

    #[test]
    fn the_automatic_model_explains_itself() {
        let r = auto_turbulence(6.7e5, 0.01, false);
        assert!(r.is_auto() && !r.locked);
        let why = r.explain("turbulence");
        assert!(why.contains("transitional flow"), "{why}");
        assert!(why.contains("Reynolds number (body length) = 6.7e5"), "{why}");
        assert!(why.contains("free-stream turbulence intensity = 1 %"), "{why}");
        assert!(why.contains("laminar share of the body (estimate) = 96 %"), "{why}");
        let why = auto_turbulence(1e8, 0.01, false).explain("turbulence");
        assert!(why.contains("within the first 1 % of the body"), "{why}");
        let why = auto_turbulence(150.0, 0.008, false).explain("turbulence");
        assert!(why.contains("below 1000"), "{why}");
        assert!(why.contains("0.8 %"), "{why}");
    }

    #[test]
    fn numbers_read_plainly() {
        assert_eq!(sci(6.7e5), "6.7e5");
        assert_eq!(sci(1.14e6), "1.1e6");
        assert_eq!(sci(150.0), "150");
        assert_eq!(sci(9.96e5), "1e6");
        assert_eq!(round_sig(0.874, 2), "0.87");
        assert_eq!(round_sig(1.0, 2), "1");
        assert_eq!(percent(0.004), 1);
        assert_eq!(percent(0.0), 0);
    }

    #[test]
    fn mach_number_of_a_gas_and_its_regime() {
        assert!((AIR_SOUND_SPEED - (1.4f64 * 287.05 * 288.15).sqrt()).abs() < 0.01);
        // air at 400, 150 and 30 m/s
        assert!((gas_mach(400.0, 1.2).unwrap() - 1.1755).abs() < 1e-3);
        assert_eq!(MachRegime::of(gas_mach(400.0, 1.225).unwrap()), MachRegime::Transonic);
        assert_eq!(MachRegime::of(gas_mach(150.0, 1.2).unwrap()), MachRegime::Subsonic);
        assert_eq!(MachRegime::of(gas_mach(30.0, 1.2).unwrap()), MachRegime::Incompressible);
        assert_eq!(MachRegime::of(1.2), MachRegime::Transonic);
        assert_eq!(MachRegime::of(1.21), MachRegime::Supersonic);
        // water is a liquid: no Mach number
        assert!(gas_mach(400.0, 998.2).is_none());
        assert!(gas_mach(400.0, 0.0).is_none());
    }

    #[test]
    fn a_pressure_gives_a_gas_less_speed_than_a_liquid() {
        // water from 2 bar: 20 m/s
        assert!((speed_of_a_drop(2e5, 1000.0) - 20.0).abs() < 1e-9);
        // air from a small pressure goes by Bernoulli too
        assert!((speed_of_a_drop(100.0, 1.225) / (200.0f64 / 1.225).sqrt() - 1.0).abs() < 1e-3);
        // from 3 bar it is at Mach 1.552, where it is 194.5 K: 433.9 m/s, for Bernoulli's 700
        let (p, t0, t) = (1.0 + 3e5 / 101_325.0, 288.15, |m: f64| 1.0 + 0.2 * m * m);
        let mach = (5.0 * (f64::powf(p, 2.0 / 7.0) - 1.0)).sqrt();
        let u = mach * (1.4 * 287.05 * t0 / t(mach)).sqrt();
        assert!((mach - 1.552).abs() < 1e-3 && (speed_of_a_drop(3e5, 1.225) / u - 1.0).abs() < 1e-3, "{mach} {u} {}", speed_of_a_drop(3e5, 1.225));
        // nothing flows against a pressure, and into nothing it reaches a limit
        assert_eq!(speed_of_a_drop(-50.0, 1.2), 0.0);
        assert!(speed_of_a_drop(1e12, 1.225) < 5.0f64.sqrt() * AIR_SOUND_SPEED * 1.001);
    }
}
