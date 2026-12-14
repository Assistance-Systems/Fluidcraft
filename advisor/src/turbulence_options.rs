// SPDX-License-Identifier: AGPL-3.0-or-later
//! Known limits of eddy-viscosity models that an option of the model addresses, as advice:
//!
//! * `bp.physics.ke_stagnation`: the standard and RNG k-ε models take their production from the
//!   strain rate alone and make far too much turbulence where the flow runs into a body (the
//!   stagnation-point anomaly; Durbin 1996). With a part in the flow and the Kato–Launder
//!   production off, the advice is to switch it on (Kato & Launder 1993).
//! * `bp.physics.qcr_corners`: a linear eddy-viscosity model makes the turbulent normal
//!   stresses across a shear flow equal, so it gives no secondary flow in the corners of a
//!   straight duct (Bradshaw 1987). Where the no-slip walls of the domain's box meet in corners
//!   along the flow and Spalart–Allmaras or k-ω SST runs without the quadratic constitutive
//!   relation, the advice is to switch it on (Spalart 2000).
//!
//! The facts come from the setup alone, so a duct read from a mesh file, a wing on a wall or a
//! jet that strikes a plate does not show in them; the user page
//! (docs/models/turbulence-models.md) says when to use the options for those. An option the run
//! would not apply is the case check's (`physics.qcr_unused`, `physics.kato_launder_unused`).

use crate::{Facts, SolverKind};
use fluidcraft_case::setup::{BoundaryKind, Setup, Turbulence};
use fluidcraft_case::turbulence_options::{kato_launder_applies, qcr_applies};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The turbulence model options of the physics of the first region, and the corners its walls
/// make along the flow.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TurbulenceOptionFacts {
    /// The physics (tree node `physics/<name>`).
    pub physics: String,
    pub turbulence: Turbulence,
    /// The Kato–Launder production of the standard and RNG k-ε models is on.
    pub kato_launder: bool,
    /// The quadratic constitutive relation (QCR) is on.
    pub qcr: bool,
    /// The run goes to the solver that applies these options: one fluid of constant density
    /// (no free surface, not the density-based solver).
    pub applied: bool,
    /// The no-slip walls of the domain's box that meet in corners along the flow (walls on a
    /// side across y and on a side across z, with the flow along x), by name; empty without
    /// such corners.
    pub corner_walls: Vec<String>,
}

impl TurbulenceOptionFacts {
    /// The facts of `setup`'s first region; None without a region or its physics.
    pub fn of(setup: &Setup) -> Option<TurbulenceOptionFacts> {
        let region = setup.regions.get(0)?;
        let p = setup.physics.by_name(&region.physics)?;
        let covers = |b: &fluidcraft_case::setup::Boundary, sides: [&str; 2]| {
            b.surfaces.iter().any(|s| sides.contains(&s.as_str()))
        };
        let walls: Vec<(&str, bool, bool)> = region
            .boundaries
            .iter()
            .filter(|b| matches!(b.kind, BoundaryKind::Wall { slip: false }))
            .map(|b| {
                (
                    b.name.as_str(),
                    covers(b, ["domain/y-", "domain/y+"]),
                    covers(b, ["domain/z-", "domain/z+"]),
                )
            })
            .filter(|(_, y, z)| *y || *z)
            .collect();
        let corners = walls.iter().any(|w| w.1) && walls.iter().any(|w| w.2);
        Some(TurbulenceOptionFacts {
            physics: p.name.clone(),
            turbulence: p.turbulence,
            kato_launder: p.kato_launder,
            qcr: p.qcr.is_some(),
            applied: !p.free_surface() && p.equation_of_state.is_constant_density(),
            corner_walls: if corners {
                walls.iter().map(|w| w.0.to_string()).collect()
            } else {
                vec![]
            },
        })
    }
}

/// Suggest the Kato–Launder production for k-ε with a body in the flow, and QCR where the walls
/// meet in corners along the flow of an internal flow.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(t) = &f.turbulence_options else {
        return;
    };
    let density_based = f.stream.as_ref().is_some_and(|s| s.mach.is_some());
    if f.solver != SolverKind::Fv || !t.applied || density_based {
        return;
    }
    let node = NodePath::new(&["physics", &t.physics]);
    if kato_launder_applies(t.turbulence) && !t.kato_launder && f.flow.is_some() {
        v.push(
            Issue::info(
                node.clone(),
                format!(
                    "{} makes far too much turbulence where the flow runs into the part (strong strain with little rotation, at the stagnation point); the excess is carried along the body, thickens its boundary layers and blurs the separation at its front edges. The Kato–Launder production leaves shear layers as they are and removes that excess",
                    t.turbulence.label()
                ),
            )
            .rule("bp.physics.ke_stagnation")
            .fix("Switch Kato–Launder production on", "kato_launder.set", json!({"physics": t.physics, "on": true})),
        );
    }
    // a duct: walls meeting along the flow and no part in it
    if qcr_applies(t.turbulence) && !t.qcr && !t.corner_walls.is_empty() && f.flow.is_none() {
        let walls = match t.corner_walls.as_slice() {
            [one] => format!("the no-slip walls \"{one}\" meet"),
            many => format!(
                "the no-slip walls {} meet",
                many.iter()
                    .map(|w| format!("\"{w}\""))
                    .collect::<Vec<_>>()
                    .join(" and ")
            ),
        };
        v.push(
            Issue::info(
                node,
                format!(
                    "{walls} in corners along the flow: there the turbulence drives a secondary flow into the corners and back along the walls, which the linear eddy viscosity of {} cannot give. The quadratic constitutive relation (QCR) gives it, and with it the friction along the walls and the corner separation",
                    t.turbulence.label()
                ),
            )
            .rule("bp.physics.qcr_corners")
            .fix("Switch QCR on", "qcr.set", json!({"physics": t.physics, "on": true})),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Flow, StreamFacts};
    use fluidcraft_case::setup::{material, templates::wind_tunnel, BoundaryKind, SetupEdit};

    /// Air in a wind tunnel (region "Tunnel", physics "Fluid") with turbulence `t`; the tunnel's
    /// sides are no-slip walls when `duct`.
    fn setup(t: Turbulence, duct: bool) -> Setup {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 20.0, material("Air").unwrap());
        s.physics.0[0].turbulence = t;
        if duct {
            s.apply(SetupEdit::SetBoundary {
                region: "Tunnel".into(),
                name: "Tunnel sides".into(),
                kind: Some(BoundaryKind::Wall { slip: false }),
                surfaces: None,
                damping: None,
            })
            .unwrap();
        }
        s
    }

    /// The facts of `s` on the finite-volume solver, with a 1 m part in a 20 m/s flow when `part`.
    fn facts(s: &Setup, part: bool) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            flow: part.then(|| Flow {
                speed: 20.0,
                nu: 1.5e-5,
                length: 1.0,
                frontal: 1.0,
                frontal_area: 1.0,
            }),
            turbulence_options: TurbulenceOptionFacts::of(s),
            ..Default::default()
        }
    }

    /// The finding of rule `id`, checked to be in the catalog.
    fn mine(f: &Facts, id: &str) -> Option<Issue> {
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| i.rule == id).collect();
        assert!(
            v.len() <= 1 && v.iter().all(|i| rule(&i.rule).is_some()),
            "{v:?}"
        );
        v.into_iter().next()
    }

    /// Apply the fix of issue `i` to `s`.
    fn take(s: &mut Setup, i: Issue) {
        let fix = i.fix.unwrap();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        s.apply(serde_json::from_value(p).unwrap()).unwrap();
    }

    #[test]
    fn k_epsilon_around_a_part_gets_kato_launder_and_its_fix_takes_it_away() {
        for t in [Turbulence::StandardKEpsilon, Turbulence::RngKEpsilon] {
            let mut s = setup(t, false);
            let i =
                mine(&facts(&s, true), "bp.physics.ke_stagnation").expect("advice for the part");
            assert!(
                i.message.contains(t.label()) && i.message.contains("stagnation"),
                "{}",
                i.message
            );
            assert_eq!(i.node.to_string(), "physics/Fluid");
            take(&mut s, i);
            assert!(s.physics.0[0].kato_launder);
            assert!(mine(&facts(&s, true), "bp.physics.ke_stagnation").is_none());
        }
        // without a part (no stagnation point it knows of) and for the other models: nothing
        assert!(mine(
            &facts(&setup(Turbulence::StandardKEpsilon, false), false),
            "bp.physics.ke_stagnation"
        )
        .is_none());
        for t in [
            Turbulence::RealizableKEpsilon,
            Turbulence::KOmegaSst,
            Turbulence::SpalartAllmaras,
        ] {
            assert!(
                mine(&facts(&setup(t, false), true), "bp.physics.ke_stagnation").is_none(),
                "{t}"
            );
        }
    }

    #[test]
    fn a_duct_with_sst_or_sa_gets_qcr_and_its_fix_takes_it_away() {
        for t in [
            Turbulence::KOmegaSst,
            Turbulence::SpalartAllmaras,
            Turbulence::KOmegaSstSas,
        ] {
            let mut s = setup(t, true);
            let i = mine(&facts(&s, false), "bp.physics.qcr_corners").expect("advice for the duct");
            assert!(
                i.message.contains("\"Tunnel sides\" meet in corners")
                    && i.message.contains(t.label()),
                "{}",
                i.message
            );
            take(&mut s, i);
            assert!(s.physics.0[0].qcr.is_some());
            assert!(mine(&facts(&s, false), "bp.physics.qcr_corners").is_none());
        }
        // slip sides (the tunnel as it comes), a part in the flow, models without QCR: nothing
        assert!(mine(
            &facts(&setup(Turbulence::KOmegaSst, false), false),
            "bp.physics.qcr_corners"
        )
        .is_none());
        assert!(mine(
            &facts(&setup(Turbulence::KOmegaSst, true), true),
            "bp.physics.qcr_corners"
        )
        .is_none());
        for t in [
            Turbulence::RealizableKEpsilon,
            Turbulence::StandardKEpsilon,
            Turbulence::KOmega,
            Turbulence::Les,
        ] {
            assert!(
                mine(&facts(&setup(t, true), false), "bp.physics.qcr_corners").is_none(),
                "{t}"
            );
        }
    }

    #[test]
    fn walls_on_one_pair_of_sides_make_no_corner() {
        // a channel between two plates: walls on y- and y+ only
        let mut s = setup(Turbulence::KOmegaSst, false);
        s.apply(SetupEdit::SetBoundary {
            region: "Tunnel".into(),
            name: "Tunnel sides".into(),
            kind: None,
            surfaces: Some(vec!["domain/z-".into(), "domain/z+".into()]),
            damping: None,
        })
        .unwrap();
        let plates = serde_json::from_value(
            json!({"name": "Plates", "surfaces": ["domain/y-", "domain/y+"], "type": "wall"}),
        )
        .unwrap();
        s.apply(SetupEdit::AddBoundary {
            region: "Tunnel".into(),
            boundary: plates,
        })
        .unwrap();
        let f = TurbulenceOptionFacts::of(&s).unwrap();
        assert!(f.corner_walls.is_empty(), "{f:?}");
        // the plates with no-slip floor and ceiling: corners, named by both walls
        s.apply(SetupEdit::SetBoundary {
            region: "Tunnel".into(),
            name: "Tunnel sides".into(),
            kind: Some(BoundaryKind::Wall { slip: false }),
            surfaces: None,
            damping: None,
        })
        .unwrap();
        let f = TurbulenceOptionFacts::of(&s).unwrap();
        assert_eq!(f.corner_walls.len(), 2, "{f:?}");
        let i = mine(&facts(&s, false), "bp.physics.qcr_corners").unwrap();
        assert!(i.message.contains("\" and \""), "{}", i.message);
    }

    #[test]
    fn no_advice_where_the_run_would_not_take_the_options() {
        let s = setup(Turbulence::StandardKEpsilon, false);
        let mut f = facts(&s, true);
        f.solver = SolverKind::Lbm;
        assert!(mine(&f, "bp.physics.ke_stagnation").is_none());
        let mut f = facts(&s, true);
        f.turbulence_options.as_mut().unwrap().applied = false;
        assert!(mine(&f, "bp.physics.ke_stagnation").is_none());
        let mut f = facts(&s, true);
        f.stream = Some(StreamFacts {
            physics: "Fluid".into(),
            fluid: "Air".into(),
            speed: 270.0,
            density: 1.2,
            mach: Some(0.8),
            reflecting_sides: vec![],
            free_stream: None,
            constant_viscosity: None,
            laminar_flux: None,
        });
        assert!(mine(&f, "bp.physics.ke_stagnation").is_none());
    }
}
