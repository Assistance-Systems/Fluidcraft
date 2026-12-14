// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the elliptic-blending k-ε model (Billard & Laurence 2012), a k-ε model resolved to
//! the wall through the reduced wall-normal stress φ = v²/k and the elliptic blending
//! coefficient α:
//!
//! * `bp.physics.ebke_rough_wall`: the model has no rough-wall form. FluidCraft gives a rough
//!   wall the shear of the rough law of the wall whatever the model ([`fluidcraft_case::roughness`]),
//!   but the model's own wall conditions (k = 0, φ = 0, α = 0, ε from the wall cell's k) are
//!   those of a smooth wall, so next to rough walls its turbulence is that of a smooth wall.
//!   k-ω SST and the realizable k-ε model move their near-wall values to a virtual origin below
//!   the wall (Knopp, Eisfeld & Calvo 2009; Aupoix & Spalart 2003); the advice is SST.
//! * `bp.boundary.ebke_free_stream`: with little free-stream turbulence (an inlet eddy-viscosity
//!   ratio below 1) the model, like the other models resolved to the wall, can keep a boundary
//!   layer laminar far downstream and then turn it turbulent wherever its equations let the
//!   turbulence grow (Rumsey 2007, "apparent transition"). On the NASA flat plate
//!   (fv/tests/ebke.rs) it stays laminar to Re_x = 10⁷ with TMR's free stream for the k-ω
//!   models (ν_t/ν = 0.009) and turns turbulent at Re_x ≈ 3·10⁵ with 1 % at ν_t/ν = 10. The
//!   advice is a ratio of 10, unless a laminar boundary layer is what is wanted.
//!
//! The model needs the first cell at y+ of about 1: the case runs it with the low-y+ wall
//! treatment whatever is asked (fluidcraft_case::setup), and `bp.mesh.wall_y_plus` checks the
//! mesh.

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::Turbulence;
use fluidcraft_case::{Issue, NodePath};
use serde_json::json;

/// The inlet eddy-viscosity ratio below which `bp.boundary.ebke_free_stream` fires.
pub const RATIO_LOW: f64 = 1.0;
/// The ratio its fix sets.
pub const RATIO_FIX: f64 = 10.0;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv {
        return;
    }
    rough_walls(f, v);
    let Some(p) = &f.physics else { return };
    if p.turbulence != Turbulence::EllipticBlendingKEpsilon {
        return;
    }
    if let Some(t) = &f.inlet {
        if !t.wind && t.viscosity_ratio > 0.0 && t.viscosity_ratio < RATIO_LOW {
            let node = NodePath::new(&["regions", &t.region, &t.boundary]);
            let text = format!(
                "the inlet's eddy-viscosity ratio is {:.3}: with so little free-stream turbulence the elliptic-blending k-ε model can keep the boundary layers laminar far downstream and turn them turbulent wherever its equations let the turbulence grow, not where the flow does (an apparent transition, as other models resolved to the wall show). On a flat plate it stays laminar to Re_x = 10⁷ at a ratio of 0.009 and turns turbulent by Re_x ≈ 3·10⁵ at 10",
                t.viscosity_ratio
            );
            v.push(
                Issue::warning(node, text)
                    .rule("bp.boundary.ebke_free_stream")
                    .fix(
                        format!("Set the eddy-viscosity ratio to {RATIO_FIX:.0}"),
                        "value.set",
                        json!({"node": format!("regions/{}/{}/turbulence", t.region, t.boundary), "field": "viscosity_ratio", "value": RATIO_FIX}),
                    ),
            );
        }
    }
}

/// Rough walls in a physics that runs the elliptic-blending k-ε model, physics by physics.
fn rough_walls(f: &Facts, v: &mut Vec<Issue>) {
    let Some(r) = &f.roughness else { return };
    let mut done: Vec<&str> = vec![];
    for w in &r.walls {
        if w.turbulence != Turbulence::EllipticBlendingKEpsilon
            || done.contains(&w.physics.as_str())
        {
            continue;
        }
        done.push(&w.physics);
        let mine: Vec<String> = r
            .walls
            .iter()
            .filter(|x| x.physics == w.physics)
            .map(|x| format!("\"{}\"", x.boundary))
            .collect();
        let (walls, is) = if mine.len() == 1 {
            (format!("wall {}", mine[0]), "is")
        } else {
            (format!("walls {}", mine.join(", ")), "are")
        };
        v.push(
            Issue::warning(
                NodePath::new(&["physics", &w.physics]),
                format!(
                    "{walls} {is} rough, and physics \"{}\" runs the elliptic-blending k-ε model, which has no rough-wall form: the wall shear follows the rough law of the wall, but the model's k, ε and v²/k next to the wall are those of a smooth wall, so the turbulence there, and with it the friction and heat transfer downstream, come out too low. k-ω SST moves its near-wall values to a virtual origin below the rough wall",
                    w.physics
                ),
            )
            .rule("bp.physics.ebke_rough_wall")
            .fix(
                "Use k-ω SST",
                "physics.set",
                json!({"name": w.physics, "turbulence": Turbulence::KOmegaSst.id()}),
            ),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, Flow, InletFacts, Physics, RoughWall, RoughnessFacts};
    use fluidcraft_case::roughness::WallRoughness;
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

    /// A low inlet eddy-viscosity ratio with the model: a warning on the inlet whose fix sets
    /// the ratio to 10; none at 10, none for other models, none for a wind profile.
    #[test]
    fn a_quiet_free_stream_gets_the_ratio_of_ten() {
        let f = facts(Turbulence::EllipticBlendingKEpsilon, 0.009);
        let i = found(&f, "bp.boundary.ebke_free_stream").expect("advice");
        assert!(
            i.message.contains("0.009") && i.message.contains("apparent transition"),
            "{}",
            i.message
        );
        let fix = i.fix.expect("a fix");
        assert_eq!(fix.command, "value.set");
        assert_eq!(fix.params["node"], json!("regions/Tunnel/Inlet/turbulence"));
        assert_eq!(fix.params["value"], json!(RATIO_FIX));
        assert!(found(
            &facts(Turbulence::EllipticBlendingKEpsilon, 10.0),
            "bp.boundary.ebke_free_stream"
        )
        .is_none());
        assert!(found(
            &facts(Turbulence::KOmegaSst, 0.009),
            "bp.boundary.ebke_free_stream"
        )
        .is_none());
        let mut wind = facts(Turbulence::EllipticBlendingKEpsilon, 0.009);
        wind.inlet.as_mut().unwrap().wind = true;
        assert!(found(&wind, "bp.boundary.ebke_free_stream").is_none());
    }

    fn rough(physics: &str, boundary: &str, turbulence: Turbulence) -> RoughWall {
        RoughWall {
            region: "Tunnel".into(),
            boundary: boundary.into(),
            surfaces: vec![],
            roughness: WallRoughness::SandGrain { height: 1e-3 },
            physics: physics.into(),
            turbulence,
            wall_treatment: WallTreatment::LowYPlus,
            first_cells: None,
        }
    }

    /// Rough walls with the model: one warning per physics, naming its walls, with SST as the
    /// fix, and not the low-y+ advice that the fine mesh works for them; none for SST.
    #[test]
    fn rough_walls_get_sst() {
        let mut f = facts(Turbulence::EllipticBlendingKEpsilon, 10.0);
        f.roughness = Some(RoughnessFacts {
            walls: vec![
                rough("Fluid", "Floor", Turbulence::EllipticBlendingKEpsilon),
                rough("Fluid", "Roof", Turbulence::EllipticBlendingKEpsilon),
            ],
            ..Default::default()
        });
        let all: Vec<Issue> = advise(&f)
            .into_iter()
            .filter(|i| i.rule == "bp.physics.ebke_rough_wall")
            .collect();
        assert_eq!(all.len(), 1);
        assert!(
            all[0].message.contains("\"Floor\", \"Roof\""),
            "{}",
            all[0].message
        );
        let fix = all[0].fix.clone().expect("a fix");
        assert_eq!(fix.params["turbulence"], json!(Turbulence::KOmegaSst.id()));
        assert!(found(&f, "bp.physics.roughness_low_y_plus").is_none());
        let mut sst = facts(Turbulence::KOmegaSst, 10.0);
        sst.roughness = Some(RoughnessFacts {
            walls: vec![rough("Fluid", "Floor", Turbulence::KOmegaSst)],
            ..Default::default()
        });
        assert!(found(&sst, "bp.physics.ebke_rough_wall").is_none());
        assert!(found(&sst, "bp.physics.roughness_low_y_plus").is_some());
    }

    /// A wall too coarse for the model: the y+ advice says so, but does not offer all y+, which
    /// the model does not take; SST at low y+ still gets that fix.
    #[test]
    fn a_coarse_wall_is_not_sent_to_all_y_plus() {
        let after_run = |t: Turbulence| {
            let mut f = facts(t, 10.0);
            f.run = Some(crate::RunFacts {
                finished: true,
                steady: true,
                wall_y_plus: crate::YPlus::of(
                    &[5.0, 8.0, 12.0],
                    WallTreatment::LowYPlus.y_plus_range(),
                ),
                ..Default::default()
            });
            f
        };
        let i = found(
            &after_run(Turbulence::EllipticBlendingKEpsilon),
            "bp.mesh.wall_y_plus",
        )
        .expect("advice on the coarse wall");
        assert!(i.fix.is_none(), "{:?}", i.fix);
        assert!(
            i.hint.as_deref().is_some_and(|h| h.contains("no wall law")),
            "{:?}",
            i.hint
        );
        let i = found(&after_run(Turbulence::KOmegaSst), "bp.mesh.wall_y_plus")
            .expect("advice on the coarse wall");
        assert_eq!(
            i.fix.expect("a fix").params["wall_treatment"],
            json!(WallTreatment::AllYPlus.id())
        );
    }
}
