// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the Reynolds stress models (the EARSM and the SSG/LRR-ω Reynolds stress model):
//!
//! * `bp.physics.rsm_wall_y_plus`: the SSG/LRR-ω model is formulated and calibrated with the
//!   viscous sublayer resolved, its ω wall condition that of Menter's k-ω models at a wall
//!   cell of y+ about 1 (Eisfeld, Rumsey & Togiti 2016, who verify it on NASA TMR grids with
//!   y+ below 1; Cécora, Radespiel, Eisfeld & Probst 2015). After a run whose first cells sat
//!   at a median y+ above 5 with the all y+ or wall-function treatment, the advice is to make
//!   the first prism layer thinner or to use the EARSM, whose k-ω wall treatment works at any
//!   y+. (With the low-y+ treatment, `bp.mesh.wall_y_plus` already says so.)
//! * `bp.physics.earsm_corners`: a linear eddy-viscosity model makes the turbulent normal
//!   stresses across a shear flow equal, so it gives no secondary flow in the corners of a
//!   straight duct (Bradshaw 1987). Where the no-slip walls of the domain's box meet in corners
//!   along the flow and a k-ε or Wilcox k-ω model runs, which take no quadratic constitutive
//!   relation (`bp.physics.qcr_corners` covers Spalart–Allmaras and k-ω SST), the advice is the
//!   EARSM, whose normal stresses differ (Wallin & Johansson 2000; Hellsten 2005).
//!
//! The facts are those of the physics and the run ([`crate::Physics`], [`crate::RunFacts`])
//! and the corners of [`crate::TurbulenceOptionFacts`]. The case's own checks of the models
//! (free surface, wall functions, rotational periodic pairs, rotating frames) are in
//! fluidcraft_case::reynolds_stress.

use crate::{Facts, SolverKind};
use fluidcraft_case::reynolds_stress::is_reynolds_stress;
use fluidcraft_case::setup::{Turbulence, WallTreatment};
use fluidcraft_case::turbulence_options::qcr_applies;
use fluidcraft_case::{Issue, NodePath};
use serde_json::json;

/// The median wall y+ of the first cells above which the Reynolds stress model's wall cells
/// have left the viscous sublayer (u+ = y+ to within 10 % up to y+ of about 5).
pub const RSM_MEDIAN_Y_PLUS: f64 = 5.0;

/// The Reynolds stress model on a coarse wall after a run, and a duct with a linear model that
/// takes no QCR.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    if f.solver != SolverKind::Fv {
        return;
    }
    if let (Some(p), Some(y)) = (
        &f.physics,
        f.run.as_ref().and_then(|r| r.wall_y_plus.as_ref()),
    ) {
        if p.turbulence == Turbulence::SsgLrrRsm
            && p.wall_treatment != WallTreatment::LowYPlus
            && y.median > RSM_MEDIAN_Y_PLUS
        {
            v.push(
                Issue::warning(
                    NodePath::new(&["physics", &p.name]),
                    format!(
                        "the wall y+ was {:.1}–{:.1} (median {:.1}): the Reynolds stress model is made and calibrated with its first cells in the viscous sublayer, at y+ of about 1, and above it its wall treatment is a plain approximation of the log layer. Make the first prism layer thinner, or use the EARSM, whose k-ω wall treatment works at any y+",
                        y.min, y.max, y.median
                    ),
                )
                .rule("bp.physics.rsm_wall_y_plus")
                .fix(
                    "Use the EARSM",
                    "physics.set",
                    json!({"name": p.name, "turbulence": Turbulence::KOmegaEarsm.id()}),
                ),
            );
        }
    }
    // a duct (walls meeting along the flow, no part in it) with a k-ε or k-ω model
    let Some(t) = &f.turbulence_options else {
        return;
    };
    let density_based = f.stream.as_ref().is_some_and(|s| s.mach.is_some());
    if !t.applied || density_based || f.flow.is_some() || t.corner_walls.is_empty() {
        return;
    }
    if t.turbulence.is_rans() && !qcr_applies(t.turbulence) && !is_reynolds_stress(t.turbulence) {
        let walls = t
            .corner_walls
            .iter()
            .map(|w| format!("\"{w}\""))
            .collect::<Vec<_>>()
            .join(" and ");
        v.push(
            Issue::info(
                NodePath::new(&["physics", &t.physics]),
                format!(
                    "the no-slip walls {walls} meet in corners along the flow: there the turbulence drives a secondary flow into the corners and back along the walls, which the linear eddy viscosity of {} cannot give. The EARSM gives it from the differences between its normal stresses, at the cost of a two-equation model",
                    t.turbulence.label()
                ),
            )
            .rule("bp.physics.earsm_corners")
            .fix(
                "Use the EARSM",
                "physics.set",
                json!({"name": t.physics, "turbulence": Turbulence::KOmegaEarsm.id()}),
            ),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Physics, RunFacts, TurbulenceOptionFacts, YPlus};
    use fluidcraft_case::setup::{
        material, templates::wind_tunnel, BoundaryKind, Setup, SetupEdit, Time,
    };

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

    /// Air in a wind tunnel (physics "Fluid") with turbulence `t`, its sides no-slip walls.
    fn duct(t: Turbulence) -> Setup {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 20.0, material("Air").unwrap());
        s.physics.0[0].turbulence = t;
        s.apply(SetupEdit::SetBoundary {
            region: "Tunnel".into(),
            name: "Tunnel sides".into(),
            kind: Some(BoundaryKind::Wall { slip: false }),
            surfaces: None,
            damping: None,
        })
        .unwrap();
        s
    }

    /// A finished run of `t` with `treatment` whose first cells sat at y+ `y`.
    fn after_run(t: Turbulence, treatment: WallTreatment, y: &[f64]) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Fluid".into(),
                time: Time::Steady,
                turbulence: t,
                wall_treatment: treatment,
                free_surface: false,
                moving_body: false,
            }),
            run: Some(RunFacts {
                finished: true,
                steady: true,
                wall_y_plus: YPlus::of(y, treatment.y_plus_range()),
                ..Default::default()
            }),
            ..Default::default()
        }
    }

    #[test]
    fn the_reynolds_stress_model_on_a_coarse_wall_points_to_the_earsm() {
        let coarse = [20.0, 35.0, 60.0];
        for treatment in [WallTreatment::AllYPlus, WallTreatment::WallFunctions] {
            let f = after_run(Turbulence::SsgLrrRsm, treatment, &coarse);
            let i = mine(&f, "bp.physics.rsm_wall_y_plus").expect("advice on the coarse wall");
            assert!(i.message.contains("median 35.0"), "{}", i.message);
            let mut s = duct(Turbulence::SsgLrrRsm);
            take(&mut s, i);
            assert_eq!(s.physics.0[0].turbulence, Turbulence::KOmegaEarsm);
        }
        // a resolved sublayer, the low-y+ treatment (whose own y+ rule speaks), another model
        let f = after_run(
            Turbulence::SsgLrrRsm,
            WallTreatment::AllYPlus,
            &[0.4, 0.9, 2.0],
        );
        assert!(mine(&f, "bp.physics.rsm_wall_y_plus").is_none());
        let f = after_run(Turbulence::SsgLrrRsm, WallTreatment::LowYPlus, &coarse);
        assert!(mine(&f, "bp.physics.rsm_wall_y_plus").is_none());
        let f = after_run(Turbulence::KOmegaEarsm, WallTreatment::AllYPlus, &coarse);
        assert!(mine(&f, "bp.physics.rsm_wall_y_plus").is_none());
    }

    #[test]
    fn a_duct_with_a_model_without_qcr_gets_the_earsm() {
        let facts = |s: &Setup| Facts {
            solver: SolverKind::Fv,
            turbulence_options: TurbulenceOptionFacts::of(s),
            ..Default::default()
        };
        for t in [
            Turbulence::RealizableKEpsilon,
            Turbulence::StandardKEpsilon,
            Turbulence::RngKEpsilon,
            Turbulence::KOmega,
        ] {
            let mut s = duct(t);
            let i = mine(&facts(&s), "bp.physics.earsm_corners").expect("advice for the duct");
            assert!(i.message.contains(t.label()), "{}", i.message);
            take(&mut s, i);
            assert_eq!(s.physics.0[0].turbulence, Turbulence::KOmegaEarsm);
            assert!(mine(&facts(&s), "bp.physics.earsm_corners").is_none());
        }
        // QCR's models get QCR's advice; the stress models and laminar flow none; no corners,
        // no advice
        for t in [
            Turbulence::KOmegaSst,
            Turbulence::SpalartAllmaras,
            Turbulence::SsgLrrRsm,
            Turbulence::Laminar,
        ] {
            assert!(
                mine(&facts(&duct(t)), "bp.physics.earsm_corners").is_none(),
                "{t}"
            );
        }
        let mut open = wind_tunnel("part.stl".into(), 1.0, 20.0, material("Air").unwrap());
        open.physics.0[0].turbulence = Turbulence::RealizableKEpsilon;
        assert!(mine(&facts(&open), "bp.physics.earsm_corners").is_none());
    }
}
