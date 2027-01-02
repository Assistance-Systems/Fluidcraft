// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the γ-Re_θ transition model (Langtry & Menter 2009, k-ω SST with the transported
//! intermittency and onset Reynolds number):
//!
//! * `bp.boundary.transition_inlet_decay`: the model takes the onset of transition from the
//!   free-stream turbulence intensity at the body (its R̃e_θt correlation), and between the
//!   inlet and the body that turbulence decays as k-ω SST makes it decay without production:
//!   k/k_in = (1 + β ω_in t)^(−β*/β) after a time t = L/U, with β = 0.0828 and β* = 0.09
//!   (Spalart & Rumsey 2007). The intensity left at the body follows from the inlet's intensity
//!   and eddy-viscosity ratio and the free length upstream of the body: Tu/Tu_in =
//!   (1 + 1.5 β Tu_in² Re_L / r)^(−β*/(2β)) with Re_L = U L/ν and r = ν_t/ν. When less than
//!   80 % is left, the advice is to raise the inlet's eddy-viscosity ratio so that 90 % is
//!   (at most 100, `bp.boundary.inlet_turbulence`'s limit), as Langtry & Menter (2009) set
//!   theirs to match the measured decay of the ERCOFTAC T3 cases.
//! * `bp.physics.transition_moving_frame`: the model's correlations take the local flow speed
//!   (the turbulence intensity 100 √(2k/3)/U, the pressure-gradient parameter, the time scale
//!   500 ν/U² of R̃e_θt's source), so it is not Galilean invariant: in a rotating zone, whose
//!   velocities are absolute, or around a moving body, the speed it sees is not the flow's
//!   speed relative to the walls, and the predicted onset moves. Menter, Smirnov, Liu & Avancha
//!   (2015) built the one-equation γ model on local, Galilean-invariant quantities to remove
//!   this; the advice is that model.
//!
//! The case's own checks of transition models (wall functions, y+) are the generic ones of
//! fluidcraft_case::setup and `bp.mesh.wall_y_plus`.

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::Turbulence;
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use serde_json::json;

/// β of k-ω SST's outer (k-ε) set, the decay rate of ω in a free stream.
const BETA: f64 = 0.0828;
/// β* of k-ω SST.
const BETA_STAR: f64 = 0.09;
/// The share of the inlet's turbulence intensity below which the advice fires.
pub const DECAY_LIMIT: f64 = 0.8;
/// The share the fix keeps.
pub const DECAY_KEPT: f64 = 0.9;
/// The largest eddy-viscosity ratio the fix sets (above it `bp.boundary.inlet_turbulence`
/// warns that the free stream thickens the boundary layers).
pub const RATIO_MAX: f64 = 100.0;

/// The share of the inlet's turbulence intensity `tu` (u′/U) left after a free length with the
/// Reynolds number `re_l` (U L/ν) at the eddy-viscosity ratio `ratio`, as k-ω SST decays it.
pub fn intensity_kept(tu: f64, ratio: f64, re_l: f64) -> f64 {
    (1.0 + 1.5 * BETA * tu * tu * re_l / ratio).powf(-BETA_STAR / (2.0 * BETA))
}

/// The eddy-viscosity ratio that keeps the share `kept` of the inlet's intensity `tu` over a
/// free length with the Reynolds number `re_l`.
pub fn ratio_keeping(tu: f64, re_l: f64, kept: f64) -> f64 {
    1.5 * BETA * tu * tu * re_l / (kept.powf(-2.0 * BETA / BETA_STAR) - 1.0)
}

/// The γ-Re_θ model with a decaying free stream, in a moving frame or around a moving body.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv {
        return;
    }
    let Some(p) = &f.physics else { return };
    if p.turbulence != Turbulence::KOmegaSstGammaReTheta {
        return;
    }
    // the free stream's decay between the inlet and the body
    if let (Some(t), Some(d), Some(fl)) = (&f.inlet, &f.domain, &f.flow) {
        let upstream = d.x_min * d.body;
        if !t.wind && t.intensity > 0.0 && t.viscosity_ratio > 0.0 && fl.nu > 0.0 && upstream > 0.0
        {
            let re_l = fl.speed * upstream / fl.nu;
            let kept = intensity_kept(t.intensity, t.viscosity_ratio, re_l);
            if kept < DECAY_LIMIT {
                let node = NodePath::new(&["regions", &t.region, &t.boundary]);
                let text = format!(
                    "the free-stream turbulence decays from {:.2} % at the inlet to about {:.2} % at the body, {:.3} downstream at an eddy-viscosity ratio of {:.0}: the γ-Reθ model takes the onset of transition from the intensity at the body, so it sees {:.0} % less turbulence than the inlet's",
                    100.0 * t.intensity,
                    100.0 * t.intensity * kept,
                    In(upstream, "m"),
                    t.viscosity_ratio,
                    100.0 * (1.0 - kept)
                );
                let want = ratio_keeping(t.intensity, re_l, DECAY_KEPT);
                let i = Issue::warning(node, text).rule("bp.boundary.transition_inlet_decay");
                v.push(if want <= RATIO_MAX {
                    let want = want.ceil();
                    i.fix(
                        format!("Set the eddy-viscosity ratio to {want:.0}"),
                        "value.set",
                        json!({"node": format!("regions/{}/{}/turbulence", t.region, t.boundary), "field": "viscosity_ratio", "value": want}),
                    )
                } else {
                    i.hint(format!(
                        "keeping 90 % would take an eddy-viscosity ratio of {want:.0}, above the {RATIO_MAX:.0} at which the free stream itself thickens the boundary layers: raise the inlet's intensity so that the decayed one at the body is the one you want, or move the inlet closer"
                    ))
                });
            }
        }
    }
    // a frame that turns or a body that moves
    let turning: Vec<String> = f
        .rotation
        .iter()
        .flat_map(|r| r.zones.iter())
        .filter(|z| z.physics.is_empty() || z.physics == p.name)
        .map(|z| format!("\"{}\"", z.zone.name))
        .collect();
    if !turning.is_empty() || p.moving_body {
        let what = match (turning.len(), p.moving_body) {
            (0, _) => "a body in it moves".to_string(),
            (1, false) => format!("rotating zone {} turns", turning[0]),
            (_, false) => format!("rotating zones {} turn", turning.join(", ")),
            (_, true) => format!(
                "rotating zones {} turn and a body moves",
                turning.join(", ")
            ),
        };
        v.push(
            Issue::warning(
                NodePath::new(&["physics", &p.name]),
                format!(
                    "the {what}, and the γ-Reθ model is not Galilean invariant: its onset correlation takes the turbulence intensity and the pressure gradient from the local flow speed, which there is not the speed of the flow relative to the walls, so the onset moves. The one-equation γ model (Menter et al. 2015) takes only Galilean-invariant quantities"
                ),
            )
            .rule("bp.physics.transition_moving_frame")
            .fix(
                format!("Use {}", Turbulence::KOmegaSstGamma.label()),
                "physics.set",
                json!({"name": p.name, "turbulence": Turbulence::KOmegaSstGamma.id()}),
            ),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, DomainFacts, Flow, InletFacts, Physics};
    use fluidcraft_case::setup::{Time, WallTreatment};

    fn facts(turbulence: Turbulence, ratio: f64) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            flow: Some(Flow {
                speed: 10.0,
                nu: 1.5e-5,
                length: 1.0,
                frontal: 0.2,
                frontal_area: 0.04,
            }),
            physics: Some(Physics {
                name: "Fluid".into(),
                time: Time::Steady,
                turbulence,
                wall_treatment: WallTreatment::LowYPlus,
                free_surface: false,
                moving_body: false,
            }),
            domain: Some(DomainFacts {
                region: "Tunnel".into(),
                x_min: 2.0,
                x_max: 6.0,
                y_min: 2.0,
                y_max: 2.0,
                z_min: 2.0,
                z_max: 2.0,
                body: 1.0,
                cross_section: 36.0,
                size: [1.0, 0.5, 0.5],
            }),
            inlet: Some(InletFacts {
                region: "Tunnel".into(),
                boundary: "Inlet".into(),
                intensity: 0.01,
                viscosity_ratio: ratio,
                wind: false,
            }),
            ..Default::default()
        }
    }

    fn found(f: &Facts, rule: &str) -> Option<Issue> {
        advise(f).into_iter().find(|i| i.rule == rule)
    }

    /// The decay law: none over no length, the closed form of k-ω SST's free-stream decay
    /// otherwise, and the ratio of the fix keeps what it says.
    #[test]
    fn the_free_stream_decays_as_sst_makes_it() {
        assert_eq!(intensity_kept(0.01, 10.0, 0.0), 1.0);
        // 1 % at ν_t/ν = 10 over 2 m at 10 m/s (Re_L 1.33e6): βω t = 1.656, k/k_in = 2.656^(−1.087)
        let kept = intensity_kept(0.01, 10.0, 10.0 * 2.0 / 1.5e-5);
        let k = (1.0f64 + 1.5 * 0.0828 * 1e-4 * 10.0 * 2.0 / 1.5e-5 / 10.0).powf(-0.09 / 0.0828);
        assert!(
            (kept - k.sqrt()).abs() < 1e-12 && (kept - 0.588).abs() < 0.001,
            "{kept}"
        );
        let r = ratio_keeping(0.01, 1.333e6, 0.9);
        assert!(
            (intensity_kept(0.01, r, 1.333e6) - 0.9).abs() < 1e-12,
            "{r}"
        );
        // the T3B inlet of the tests (6.5 %, ν_t/ν = 100, 9.4 m/s): 5.33 % at x = 0.095 m,
        // 0.135 m downstream of the inlet (measured 5.24 %)
        let tu = 6.5 * intensity_kept(0.065, 100.0, 9.4 * 0.135 / 1.5e-5);
        assert!((tu - 5.33).abs() < 0.01, "{tu}");
    }

    /// The γ-Re_θ model 2 body lengths behind an inlet at 1 % and ν_t/ν = 10: 59 % of the
    /// intensity reaches the body, and the fix (ν_t/ν = 78) keeps 90 %; at ν_t/ν = 80 it is
    /// quiet, and the other models are not concerned.
    #[test]
    fn a_decaying_free_stream_gets_a_viscosity_ratio() {
        let f = facts(Turbulence::KOmegaSstGammaReTheta, 10.0);
        let i = found(&f, "bp.boundary.transition_inlet_decay").expect("advice");
        assert_eq!(i.severity, fluidcraft_case::Severity::Warning);
        assert!(
            i.message.contains("1.00 % at the inlet to about 0.59 %"),
            "{}",
            i.message
        );
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "value.set");
        assert_eq!(fix.params["node"], "regions/Tunnel/Inlet/turbulence");
        assert_eq!(fix.params["field"], "viscosity_ratio");
        assert_eq!(fix.params["value"], 78.0);
        assert!(found(
            &facts(Turbulence::KOmegaSstGammaReTheta, 80.0),
            "bp.boundary.transition_inlet_decay"
        )
        .is_none());
        for t in [Turbulence::KOmegaSst, Turbulence::KOmegaSstGamma] {
            assert!(
                found(&facts(t, 10.0), "bp.boundary.transition_inlet_decay").is_none(),
                "{t:?}"
            );
        }
        // 5 % over 2 m would need a ratio far above 100: a hint, no fix
        let mut f = facts(Turbulence::KOmegaSstGammaReTheta, 10.0);
        f.inlet.as_mut().unwrap().intensity = 0.05;
        let i = found(&f, "bp.boundary.transition_inlet_decay").expect("advice");
        assert!(i.fix.is_none() && i.hint.is_some(), "{i:?}");
    }

    /// A rotating zone of the physics or a moving body: the γ model instead.
    #[test]
    fn a_moving_frame_gets_the_galilean_invariant_model() {
        let mut f = facts(Turbulence::KOmegaSstGammaReTheta, 80.0);
        assert!(found(&f, "bp.physics.transition_moving_frame").is_none());
        f.physics.as_mut().unwrap().moving_body = true;
        let i = found(&f, "bp.physics.transition_moving_frame").expect("advice");
        assert!(i.message.contains("a body in it moves"), "{}", i.message);
        assert_eq!(i.fix.unwrap().params["turbulence"], "k_omega_sst_gamma");
        // a fan in a duct: zone Rotor turns with physics Fluid
        let setup: fluidcraft_case::setup::Setup = serde_json::from_value(serde_json::json!({
            "materials": [{"name": "Air", "density": 1.2, "viscosity": 1.8e-5}],
            "physics": [{"name": "Fluid", "phases": {"type": "single", "material": "Air"}, "time": "steady",
                         "turbulence": "k_omega_sst_gamma_re_theta", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Tunnel", "physics": "Fluid",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [{"name": "Blades", "surfaces": ["blades"], "type": "wall", "motion": {"type": "with_zone", "zone": "Rotor"}}],
                         "zones": [{"name": "Rotor",
                                    "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "radius": 0.5, "length": 0.2},
                                    "model": {"type": "rotating", "rpm": 120.0}}]}]
        }))
        .unwrap();
        let mut f = facts(Turbulence::KOmegaSstGammaReTheta, 80.0);
        f.rotation = crate::RotationFacts::of(&setup);
        let i = found(&f, "bp.physics.transition_moving_frame").expect("advice");
        assert!(
            i.message.contains("rotating zone \"Rotor\" turns"),
            "{}",
            i.message
        );
        let mut gamma = f.clone();
        gamma.physics.as_mut().unwrap().turbulence = Turbulence::KOmegaSstGamma;
        assert!(found(&gamma, "bp.physics.transition_moving_frame").is_none());
    }
}
