// SPDX-License-Identifier: AGPL-3.0-or-later
//! The case checks of the Reynolds stress models ([`crate::setup::Turbulence::KOmegaEarsm`],
//! the explicit algebraic Reynolds stress model of Hellsten 2005, and
//! [`crate::setup::Turbulence::SsgLrrRsm`], the SSG/LRR-ω Reynolds stress transport model of
//! Eisfeld, Rumsey & Togiti 2016), each with a fix:
//!
//! * either model with a free surface: the free-surface solver runs the RANS models of the k-ω, k-ε and Spalart–Allmaras families, LES, DES and SST-SAS
//!   (`physics.reynolds_stress_free_surface`, an error; fix: k-ω SST);
//! * the Reynolds stress model with wall functions: it is made and calibrated for a resolved
//!   sublayer, the first cell at y+ of about 1, and its wall-function form is a plain
//!   approximation (`physics.rsm_wall_functions`, a warning; fix: the low-y+ treatment);
//! * the Reynolds stress model in a region with a rotational periodic pair: the stresses are
//!   carried as six scalars and not turned across the period (`physics.rsm_rotational_periodic`,
//!   a warning; fix: the EARSM, whose stresses follow from the velocity);
//! * the Reynolds stress model is experimental (`physics.rsm_experimental`, a note: what it is
//!   for and that it is not validated yet);
//! * either model in a region with a frozen-rotor zone: the flow there is solved in a turning
//!   frame, whose rotation the stress tensor's transport (and the EARSM's rotation rate,
//!   Wallin & Johansson 2000) does not take yet (`physics.reynolds_stress_rotating_frame`, a
//!   warning; fix: k-ω SST, whose curvature correction takes the frame's rotation).
//!
//! Sources: B. Eisfeld, C. Rumsey, V. Togiti (2016), "Verification and validation of a
//! second-moment closure model", AIAA J. 54(5), 1524–1541 (the model integrates to the wall);
//! T. Cécora, R. Radespiel, B. Eisfeld, A. Probst (2015), "Differential Reynolds-stress
//! modeling for aeronautics", AIAA J. 53(3), 739–755; A. Hellsten (2005), "New advanced k-ω
//! turbulence model for high-lift aerodynamics", AIAA J. 43(9), 1857–1869.

use crate::issue::{Issue, NodePath};
use crate::rotation::RotatingMode;
use crate::setup::{Continuum, Setup, Turbulence, WallTreatment};
use crate::zones::ZoneModel;
use serde_json::json;

/// Whether `t` is one of the Reynolds stress models.
pub fn is_reynolds_stress(t: Turbulence) -> bool {
    matches!(t, Turbulence::KOmegaEarsm | Turbulence::SsgLrrRsm)
}

/// The case checks of physics `c` (`node`: its tree node) in `setup`.
pub fn issues(setup: &Setup, c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    if !is_reynolds_stress(c.turbulence) {
        return v;
    }
    if c.free_surface() {
        v.push(
            Issue::error(
                node.clone(),
                format!("{} runs in the single-phase finite-volume solver; the free-surface solver runs {}", c.turbulence.label(), crate::turbulence_options::FREE_SURFACE_MODELS),
            )
            .rule("physics.reynolds_stress_free_surface")
            .fix("Use k-ω SST", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()})),
        );
    }
    let frozen: Vec<String> = setup
        .regions
        .0
        .iter()
        .filter(|r| r.physics == c.name)
        .flat_map(|r| r.zones.0.iter())
        .filter(
            |z| matches!(&z.model, ZoneModel::Rotating(m) if m.mode == RotatingMode::FrozenRotor),
        )
        .map(|z| format!("\"{}\"", z.name))
        .collect();
    if !frozen.is_empty() {
        let zones = match frozen.len() {
            1 => format!("frozen-rotor zone {}", frozen[0]),
            _ => format!("frozen-rotor zones {}", frozen.join(", ")),
        };
        v.push(
            Issue::warning(
                node.clone(),
                format!("{} takes the rotation of the flow from its velocity gradient, but not yet the rotation of the frame in which the {zones} is solved: what the rotor's turning does to the turbulence there is missing from its stresses. k-ω SST with the curvature correction takes the frame's rotation", c.turbulence.label()),
            )
            .rule("physics.reynolds_stress_rotating_frame")
            .fix("Use k-ω SST", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()})),
        );
    }
    if c.turbulence != Turbulence::SsgLrrRsm {
        return v;
    }
    if c.wall_treatment == WallTreatment::WallFunctions {
        v.push(
            Issue::warning(
                node.child("wall_treatment"),
                "the Reynolds stress model is made for a resolved sublayer, the first cell at y+ of about 1 (Eisfeld et al. 2016); with wall functions its wall cells take a plain approximation of the log layer",
            )
            .rule("physics.rsm_wall_functions")
            .fix("Resolve the sublayer (low y+)", "physics.set", json!({"name": c.name, "wall_treatment": WallTreatment::LowYPlus.id()})),
        );
    }
    let rotational = setup
        .regions
        .0
        .iter()
        .filter(|r| r.physics == c.name)
        .flat_map(|r| r.periodic.0.iter())
        .any(|p| p.is_rotational());
    if rotational {
        v.push(
            Issue::warning(node.clone(), "the Reynolds stress model carries its six stresses as separate fields and does not turn them across a rotational period yet, so the stresses there are wrong")
                .rule("physics.rsm_rotational_periodic")
                .fix("Use the EARSM", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaEarsm.id()})),
        );
    }
    v.push(
        Issue::info(
            node.clone(),
            "the Reynolds stress model (SSG/LRR-ω) is experimental: it transports the six stresses for swirl, curvature, rotation and secondary flows, converges slower than the two-equation models and is not validated yet; compare with k-ω SST or the EARSM",
        )
        .rule("physics.rsm_experimental"),
    );
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Setup, SetupEdit};

    fn tunnel(t: Turbulence) -> Setup {
        let air = crate::setup::material("Air").unwrap();
        let mut s = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        s.physics.0[0].turbulence = t;
        s
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues()
            .into_iter()
            .filter(|i| {
                i.rule.starts_with("physics.rsm") || i.rule.starts_with("physics.reynolds_stress")
            })
            .map(|i| i.rule)
            .collect()
    }

    /// The models by their names in case files and commands, as RANS models with a wall
    /// treatment, and their variables.
    #[test]
    fn the_models_by_name() {
        for (t, id, vars) in [
            (
                Turbulence::KOmegaEarsm,
                "k_omega_earsm",
                &["k", "omega"][..],
            ),
            (
                Turbulence::SsgLrrRsm,
                "ssg_lrr_rsm",
                &["Rxx", "Ryy", "Rzz", "Rxy", "Rxz", "Ryz", "omega"][..],
            ),
        ] {
            assert_eq!(serde_json::to_value(t).unwrap(), json!(id));
            assert_eq!(serde_json::from_value::<Turbulence>(json!(id)).unwrap(), t);
            assert_eq!(t.id(), id);
            assert!(Turbulence::ALL.contains(&t));
            assert!(
                t.is_rans()
                    && t.uses_wall_treatment()
                    && !t.is_scale_resolving()
                    && !t.resolves_transition()
            );
            assert_eq!(t.variables(), vars);
        }
        let mut s = tunnel(Turbulence::KOmegaSst);
        let e: SetupEdit = serde_json::from_value(
            json!({"command": "physics.set", "name": "Fluid", "turbulence": "k_omega_earsm"}),
        )
        .unwrap();
        s.apply(e).unwrap();
        assert_eq!(s.physics.0[0].turbulence, Turbulence::KOmegaEarsm);
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
    }

    #[test]
    fn the_checks_say_what_to_do() {
        // the RSM: a note that it is experimental, and a warning with wall functions
        let mut s = tunnel(Turbulence::SsgLrrRsm);
        assert_eq!(rules(&s), ["physics.rsm_experimental"]);
        s.physics.0[0].wall_treatment = WallTreatment::WallFunctions;
        let i = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "physics.rsm_wall_functions")
            .unwrap();
        assert_eq!(i.fix.unwrap().params["wall_treatment"], json!("low_y_plus"));
        // a rotational periodic pair
        let mut p = crate::periodic::PeriodicPair::translation("Sector", &["a"], &["b"]);
        p.transform = crate::periodic::PeriodicTransform::Rotation {
            axis: [0.0, 0.0, 1.0],
            origin: [0.0; 3],
            angle: Some(30.0),
        };
        s.regions.0[0].periodic.add(p);
        assert!(
            rules(&s).contains(&"physics.rsm_rotational_periodic".to_string()),
            "{:?}",
            rules(&s)
        );
        // either model with a frozen-rotor zone: a warning whose fix is k-ω SST; a sliding
        // mesh, solved in the fixed frame, is fine
        for t in [Turbulence::KOmegaEarsm, Turbulence::SsgLrrRsm] {
            let mut s = tunnel(t);
            let zone = |mode: RotatingMode| crate::zones::PhysicsZone {
                name: "Rotor".into(),
                shape: crate::setup::ZoneShape::Cylinder {
                    centre: [0.0; 3],
                    axis: [1.0, 0.0, 0.0],
                    radius: 0.5,
                    length: 0.2,
                },
                model: ZoneModel::Rotating(crate::zones::Rotating {
                    rpm: 600.0,
                    origin: None,
                    axis: None,
                    mode,
                }),
                refine: Default::default(),
                provenance: Default::default(),
            };
            s.regions.0[0].zones.0.push(zone(RotatingMode::SlidingMesh));
            assert!(!rules(&s).contains(&"physics.reynolds_stress_rotating_frame".to_string()));
            s.regions.0[0].zones.0[0] = zone(RotatingMode::FrozenRotor);
            let i = s
                .issues()
                .into_iter()
                .find(|i| i.rule == "physics.reynolds_stress_rotating_frame")
                .unwrap();
            assert!(
                i.message.contains("\"Rotor\"") && i.message.contains(t.label()),
                "{}",
                i.message
            );
            assert_eq!(i.fix.unwrap().params["turbulence"], json!("k_omega_sst"));
        }
        // either model with a free surface: an error whose fix is k-ω SST
        for t in [Turbulence::KOmegaEarsm, Turbulence::SsgLrrRsm] {
            let mut s = tunnel(t);
            s.physics.0[0].phases = crate::setup::Phases::FreeSurface {
                liquid: "Water".into(),
                gas: "Air".into(),
                compressible_gas: false,
            };
            let i = s
                .issues()
                .into_iter()
                .find(|i| i.rule == "physics.reynolds_stress_free_surface")
                .unwrap();
            assert_eq!(i.fix.unwrap().params["turbulence"], json!("k_omega_sst"));
        }
        // the other models are left alone
        for t in Turbulence::ALL
            .into_iter()
            .filter(|t| !is_reynolds_stress(*t))
        {
            assert!(rules(&tunnel(t)).is_empty(), "{t}");
        }
    }
}
