// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the prism layers before a run, by turbulence model and kind of problem:
//!
//! * `bp.mesh.prism_layers`: a RANS model on a mesh with no prism layers at the walls. The
//!   first cells are then the surface cells, far above the y+ any wall treatment is made for,
//!   and the skin friction comes out wrong: on the KCS hull (Tokyo 2015 Case 2.1) FluidCraft's
//!   sea mesh without layers had its first cells at y+ of about 2000 and gave half the ITTC-57
//!   friction, C_T 33 % low. The automated mesh's layers can be switched back on; the sea mesh
//!   of a ship or lifeboat case makes none yet, so that one gets a hint.
//! * `bp.mesh.mesher_layers`: the same for a tetrahedral or polyhedral automated mesh, which makes
//!   no prism layers yet; the fix is the trimmed mesher.
//! * `bp.mesh.planned_y_plus`: a first layer you size yourself (its y+ or its thickness) that
//!   misses what the model and the wall treatment are made for. The transition models, the
//!   elliptic-blending k-ε model and the low-y+ treatment resolve the viscous sublayer: y+ of
//!   about 1, at most 2. Wall functions need the first cells in the log layer, y+ 30–300; for
//!   a hull in a free surface (ship resistance) the ITTC guideline narrows that to 30–100.
//!   All y+ blends the two and works anywhere but is least accurate in the buffer layer
//!   (y+ 5–30).
//!
//! After a run, `bp.mesh.wall_y_plus` checks the y+ the first cells actually had.

use crate::{Facts, Physics, SolverKind};
use fluidcraft_case::setup::{Turbulence, WallTreatment};
use fluidcraft_case::Issue;
use serde_json::json;

/// The highest y+ of the first cells for wall functions on a hull in a free surface (ITTC
/// 7.5-03-02-03, Practical Guidelines for Ship CFD Applications).
pub const SHIP_MAX_Y_PLUS: f64 = 100.0;

/// The y+ range of the first cells that the physics is made for, and what makes it so.
pub(crate) fn wanted(p: &Physics) -> (f64, f64, &'static str) {
    if p.turbulence.resolves_transition() {
        (
            0.0,
            2.0,
            "the transition model resolves the laminar boundary layer, which needs the first cells at y+ about 1",
        )
    } else if p.turbulence == Turbulence::EllipticBlendingKEpsilon {
        (
            0.0,
            2.0,
            "the elliptic-blending k-ε model has no wall law and needs the first cells at y+ about 1",
        )
    } else {
        let ship = p.free_surface;
        match p.wall_treatment {
            WallTreatment::LowYPlus => (
                0.0,
                2.0,
                "the low-y+ treatment resolves the viscous sublayer, which needs the first cells at y+ about 1",
            ),
            WallTreatment::WallFunctions if ship => (
                30.0,
                SHIP_MAX_Y_PLUS,
                "for a hull in a free surface with wall functions the ITTC guideline asks for y+ 30–100",
            ),
            WallTreatment::WallFunctions => (30.0, 300.0, "wall functions need the first cells in the log layer, y+ 30–300"),
            WallTreatment::AllYPlus if ship => (
                0.0,
                SHIP_MAX_Y_PLUS,
                "for a hull in a free surface the ITTC guideline asks for y+ about 1, or 30–100 on a wall law",
            ),
            WallTreatment::AllYPlus => (0.0, 300.0, "all y+ works from y+ about 1 up to the top of the log layer, about 300"),
        }
    }
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(p) = &f.physics else { return };
    if f.solver != SolverKind::Fv || !p.turbulence.is_rans() {
        return;
    }
    // the sea mesh of a ship or lifeboat case: no prism layers on the hull yet
    if let Some(sea) = &f.sea {
        v.push(
            Issue::warning(
                format!("regions/{}/sea_mesh", sea.region).as_str(),
                format!(
                    "the sea mesh puts no prism layers on the hull, so its first cells sit far above the y+ the {} model's wall treatment is made for: skin friction and resistance come out low (on the KCS hull, friction was half and C_T 33 % low). Read pressure loads, motions and the wave pattern from it, not friction",
                    p.turbulence.label()
                ),
            )
            .rule("bp.mesh.prism_layers")
            .hint("prism layers on the hull of a sea mesh are not in FluidCraft yet"),
        );
        return;
    }
    let Some(m) = &f.fv_mesh else { return };
    let Some(l) = &m.layers else { return };
    let node = format!("meshes/{}", m.mesh);
    if let Some(kind) = &l.mesher {
        let what = if kind == "tet" { "tetrahedral" } else { "polyhedral" };
        v.push(
            Issue::warning(
                node.as_str(),
                format!(
                    "the {what} mesh has no prism layers (they are made on the trimmed mesh only so far), so the first cells at the walls are the surface cells, far above the y+ the {} model's wall treatment is made for: skin friction, separation and drag come out wrong",
                    p.turbulence.label()
                ),
            )
            .rule("bp.mesh.mesher_layers")
            .fix("Use the trimmed mesher", "value.set", json!({"node": node, "field": "mesher", "value": "trimmed"})),
        );
        return;
    }
    if l.none {
        v.push(
            Issue::warning(
                node.as_str(),
                format!(
                    "the mesh has no prism layers, so the first cells at the walls are the surface cells, far above the y+ the {} model's wall treatment is made for: skin friction, separation and drag come out wrong",
                    p.turbulence.label()
                ),
            )
            .rule("bp.mesh.prism_layers")
            .fix("Put prism layers back", "value.reset", json!({"node": node, "field": "prism_layers"})),
        );
        return;
    }
    let (Some(y), Some(field)) = (l.y_plus, &l.set_by) else { return };
    let (lo, hi, why) = wanted(p);
    let what = if field == "first_layer" {
        format!("the first layer you set is at y+ about {y:.1}")
    } else {
        format!("the first layer is sized for y+ {y:.1}")
    };
    let issue = if y > hi {
        Some(Issue::warning(
            node.as_str(),
            format!("{what}, above {hi:.0}: {why}; make the first layer thinner"),
        ))
    } else if y < lo {
        Some(Issue::warning(
            node.as_str(),
            format!("{what}, below {lo:.0}, in the buffer layer where wall functions are inaccurate: {why}; make the first layer thicker, or use all y+"),
        ))
    } else if p.wall_treatment == WallTreatment::AllYPlus && hi > 2.0 && (5.0..30.0).contains(&y) {
        Some(Issue::info(node.as_str(), format!("{what}, in the buffer layer (y+ 5–30), where all y+ blends the sublayer and the log law and is least accurate; aim for about 1, or 30 and more")))
    } else {
        None
    };
    if let Some(i) = issue {
        v.push(
            i.rule("bp.mesh.planned_y_plus")
                .fix("Let FluidCraft size the first layer", "value.reset", json!({"node": node, "field": field})),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, FvMesh, FvSource, PlannedLayers, SeaFacts};
    use fluidcraft_case::setup::Time;

    fn mine(f: &Facts, id: &str) -> Option<Issue> {
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| i.rule == id).collect();
        assert!(v.len() <= 1 && v.iter().all(|i| rule(&i.rule).is_some()), "{v:?}");
        v.into_iter().next()
    }

    fn facts(t: Turbulence, w: WallTreatment, free_surface: bool, layers: PlannedLayers) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Fluid".into(),
                time: Time::Steady,
                turbulence: t,
                wall_treatment: w,
                free_surface,
                moving_body: false,
            }),
            fv_mesh: Some(FvMesh {
                mesh: "Automated mesh".into(),
                source: FvSource::Automated,
                automated_alternative: None,
                layers: Some(layers),
            }),
            ..Default::default()
        }
    }

    fn set(y: f64) -> PlannedLayers {
        PlannedLayers {
            none: false,
            y_plus: Some(y),
            set_by: Some("y_plus".into()),
            mesher: None,
        }
    }

    #[test]
    fn rans_without_prism_layers_gets_them_back() {
        let f = facts(
            Turbulence::KOmegaSst,
            WallTreatment::AllYPlus,
            false,
            PlannedLayers {
                none: true,
                ..Default::default()
            },
        );
        let i = mine(&f, "bp.mesh.prism_layers").expect("no layers");
        let fix = i.fix.unwrap();
        assert_eq!(fix.command, "value.reset");
        assert_eq!(fix.params["field"], "prism_layers");
        // laminar flow is not judged here, nor automatic layers
        assert!(mine(
            &facts(
                Turbulence::Laminar,
                WallTreatment::AllYPlus,
                false,
                PlannedLayers {
                    none: true,
                    ..Default::default()
                }
            ),
            "bp.mesh.prism_layers"
        )
        .is_none());
        assert!(mine(
            &facts(Turbulence::KOmegaSst, WallTreatment::AllYPlus, false, PlannedLayers::default()),
            "bp.mesh.prism_layers"
        )
        .is_none());
    }

    #[test]
    fn a_tetrahedral_or_polyhedral_mesh_warns_that_it_has_no_layers_and_offers_the_trimmed_mesher() {
        let l = |m: &str| PlannedLayers { mesher: Some(m.into()), ..Default::default() };
        for (kind, word) in [("tet", "tetrahedral"), ("polyhedral", "polyhedral")] {
            let i = mine(&facts(Turbulence::KOmegaSst, WallTreatment::AllYPlus, false, l(kind)), "bp.mesh.mesher_layers").expect(kind);
            assert!(i.message.contains(word), "{}", i.message);
            let fix = i.fix.unwrap();
            assert_eq!((fix.command.as_str(), fix.params["field"].as_str(), fix.params["value"].as_str()), ("value.set", Some("mesher"), Some("trimmed")));
        }
        // it is the one warning: not also "no prism layers" with a fix that would not bring them back
        let f = facts(Turbulence::KOmegaSst, WallTreatment::AllYPlus, false, PlannedLayers { none: true, mesher: Some("tet".into()), ..Default::default() });
        assert!(mine(&f, "bp.mesh.prism_layers").is_none());
        // laminar flow is not judged
        assert!(mine(&facts(Turbulence::Laminar, WallTreatment::AllYPlus, false, l("tet")), "bp.mesh.mesher_layers").is_none());
    }

    #[test]
    fn a_sea_mesh_warns_that_friction_is_not_resolved() {
        let mut f = facts(Turbulence::KOmegaSst, WallTreatment::AllYPlus, true, PlannedLayers::default());
        f.fv_mesh = None;
        f.sea = Some(SeaFacts {
            region: "Sea".into(),
            mesh: fluidcraft_case::setup::SeaMesh::new(7.0, 0.0, false, fluidcraft_case::setup::MeshLevel::Standard),
        });
        let i = mine(&f, "bp.mesh.prism_layers").expect("sea mesh");
        assert!(i.message.contains("friction"), "{}", i.message);
    }

    #[test]
    fn the_planned_y_plus_is_judged_by_model_and_problem() {
        let warn = |t, w, fs, y| mine(&facts(t, w, fs, set(y)), "bp.mesh.planned_y_plus");
        // resolved wall: about 1
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::LowYPlus, false, 1.0).is_none());
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::LowYPlus, false, 10.0).is_some());
        assert!(warn(Turbulence::KOmegaSstGamma, WallTreatment::AllYPlus, false, 5.0).is_some());
        // wall functions: 30–300, a hull in a free surface 30–100
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::WallFunctions, false, 10.0).is_some());
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::WallFunctions, false, 200.0).is_none());
        let ship = warn(Turbulence::KOmegaSst, WallTreatment::WallFunctions, true, 200.0).expect("ITTC 30–100");
        assert!(ship.message.contains("ITTC"), "{}", ship.message);
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::WallFunctions, true, 60.0).is_none());
        // all y+: anywhere, but the buffer layer is noted
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::AllYPlus, false, 1.0).is_none());
        let i = warn(Turbulence::KOmegaSst, WallTreatment::AllYPlus, false, 12.0).expect("buffer layer");
        assert_eq!(i.severity, fluidcraft_case::Severity::Info);
        assert!(warn(Turbulence::KOmegaSst, WallTreatment::AllYPlus, true, 150.0).is_some());
        // the fix resets the control that set it
        let mut l = set(400.0);
        l.set_by = Some("first_layer".into());
        let i = mine(&facts(Turbulence::KOmegaSst, WallTreatment::WallFunctions, false, l), "bp.mesh.planned_y_plus").unwrap();
        assert_eq!(i.fix.unwrap().params["field"], "first_layer");
    }
}
