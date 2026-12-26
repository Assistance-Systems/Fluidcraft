// SPDX-License-Identifier: AGPL-3.0-or-later
//! Options of the RANS models and the case checks of the models added with them: the standard
//! and RNG k-ε models and SST-SAS ([`crate::setup::Turbulence`]).
//!
//! * **Quadratic constitutive relation (QCR)** ([`Qcr`], command `qcr.set`): the Reynolds
//!   stresses of an eddy-viscosity model get a term quadratic in the velocity gradient,
//!   τ_ij,QCR = τ_ij − C_cr1 (O_ik τ_jk + O_jk τ_ik), O_ik = 2 W_ik / √(∂u_m/∂x_n ∂u_m/∂x_n),
//!   C_cr1 = 0.3 (Spalart 2000). The linear (Boussinesq) relation makes the normal stresses
//!   equal in a shear flow, so it misses the secondary flows of the second kind that those
//!   differences drive in the corners of ducts and at wing–body junctions; QCR gives them, and
//!   with them the corner separation. QCR2013 (Mani et al. 2013) adds the isotropic stress
//!   −C_cr2 μ_t √(2 S*_mn S*_mn) δ_ij, C_cr2 = 2.5, for models without k; QCR2013-V (Rumsey,
//!   Lee & Pulliam 2020) takes the vorticity in place of the strain there. STAR-CCM+:
//!   *Constitutive Relation: Quadratic*; Fluent: *Corner Flow Correction*. For
//!   Spalart–Allmaras and k-ω SST (also under DES and SAS), off by default.
//! * **Kato–Launder production** (`kato_launder`, command `kato_launder.set`): the production
//!   of the standard and RNG k-ε models from strain times vorticity, ν_t S Ω, instead of ν_t S²
//!   (Kato & Launder 1993). In pure shear the two are the same; where the flow stagnates
//!   (the front of a bluff body, an impinging jet) the strain is large and the vorticity small,
//!   and the plain models produce far too much turbulence there (Durbin 1996). Fluent:
//!   *Production Kato-Launder*. Off by default.
//!
//! The checks: an option the run would not apply (another model or the density-based solver),
//! and the models the free-surface solver does not run ([`free_surface_turbulence_supported`]),
//! each with a fix. With a free surface the options run: QCR and the Kato–Launder production
//! switch the RANS model on there ([`crate::free_surface_turbulence`]).
//!
//! Sources:
//! * P. R. Spalart (2000), "Strategies for turbulence modelling and simulations", *Int. J. Heat
//!   Fluid Flow* 21(3), 252–263 (QCR2000).
//! * M. Mani, D. A. Babcock, C. M. Winkler, P. R. Spalart (2013), "Predictions of a supersonic
//!   turbulent flow in a square duct", AIAA Paper 2013-0860 (QCR2013).
//! * C. L. Rumsey, H. C. Lee, T. H. Pulliam (2020), "Reynolds-averaged Navier–Stokes
//!   computations of the NASA juncture flow model using FUN3D and OVERFLOW", AIAA Paper
//!   2020-1304 (QCR2013-V).
//! * NASA Turbulence Modeling Resource, the Spalart–Allmaras page: SA-QCR2000, SA-QCR2013,
//!   SA-QCR2013-V (equations and constants).
//! * M. Kato, B. E. Launder (1993), "The modelling of turbulent flow around stationary and
//!   vibrating square cylinders", Proc. 9th Symposium on Turbulent Shear Flows, Kyoto, 10.4.
//! * P. A. Durbin (1996), "On the k-ε stagnation point anomaly", *Int. J. Heat Fluid Flow*
//!   17(1), 89–90.

use crate::issue::{Issue, NodePath};
use crate::setup::{BodyMeshMotion, Continuum, Setup, Turbulence};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The form of the quadratic constitutive relation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum QcrVariant {
    /// Spalart (2000): the quadratic term alone, C_cr1 = 0.3. The usual form.
    #[default]
    Qcr2000,
    /// Mani et al. (2013): QCR2000 and the isotropic stress −C_cr2 ν_t √(2 S*_mn S*_mn) δ_ij,
    /// C_cr2 = 2.5, in place of the −⅔ k δ_ij a model without k lacks.
    Qcr2013,
    /// Rumsey, Lee & Pulliam (2020): QCR2013 with the vorticity √(2 W_mn W_mn) in the isotropic
    /// stress, which behaves better in wakes.
    #[serde(rename = "qcr2013_v")]
    Qcr2013V,
}

impl QcrVariant {
    pub const ALL: [QcrVariant; 3] = [
        QcrVariant::Qcr2000,
        QcrVariant::Qcr2013,
        QcrVariant::Qcr2013V,
    ];

    /// The name in case files and commands ("qcr2000").
    pub fn id(self) -> &'static str {
        match self {
            QcrVariant::Qcr2000 => "qcr2000",
            QcrVariant::Qcr2013 => "qcr2013",
            QcrVariant::Qcr2013V => "qcr2013_v",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            QcrVariant::Qcr2000 => "QCR2000 (Spalart 2000)",
            QcrVariant::Qcr2013 => "QCR2013 (Mani et al. 2013)",
            QcrVariant::Qcr2013V => "QCR2013-V (Rumsey et al. 2020)",
        }
    }

    /// C_cr1 of the quadratic term.
    pub fn c_cr1(self) -> f64 {
        0.3
    }

    /// C_cr2 of the isotropic term (0 for QCR2000).
    pub fn c_cr2(self) -> f64 {
        match self {
            QcrVariant::Qcr2000 => 0.0,
            QcrVariant::Qcr2013 | QcrVariant::Qcr2013V => 2.5,
        }
    }
}

/// The quadratic constitutive relation of a physics' RANS model.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Qcr {
    /// The form; automatic: QCR2000.
    #[serde(default)]
    pub variant: QcrVariant,
}

/// Whether turbulence model `t` takes QCR: Spalart–Allmaras and k-ω SST (with the transition
/// model, under a DES and as SST-SAS), the models it was made and tested for.
pub fn qcr_applies(t: Turbulence) -> bool {
    matches!(
        t,
        Turbulence::SpalartAllmaras
            | Turbulence::KOmegaSst
            | Turbulence::KOmegaSstGamma
            | Turbulence::KOmegaSstGammaReTheta
            | Turbulence::Des
            | Turbulence::KOmegaSstSas
    )
}

/// Whether turbulence model `t` takes the Kato–Launder production: the standard and RNG k-ε
/// models (realizable k-ε keeps its production bounded by its variable C_μ).
pub fn kato_launder_applies(t: Turbulence) -> bool {
    matches!(t, Turbulence::StandardKEpsilon | Turbulence::RngKEpsilon)
}

/// What the free-surface solver runs, in words, for the messages that say it does not run a model.
pub const FREE_SURFACE_MODELS: &str = "laminar flow, k-ω SST, Spalart–Allmaras, the k-ε and k-ω models, LES, DES or SST-SAS";

/// Whether the free-surface (VOF) solver runs turbulence model `t`: laminar flow and the models
/// it takes ([`crate::free_surface_turbulence::takes`]: the RANS models of the k-ω, k-ε and
/// Spalart–Allmaras families, LES, DES and SST-SAS). The Reynolds stress, algebraic stress,
/// elliptic-blending and transition models need what the solver does not have (the stresses in
/// the momentum equation, more transport equations). The case checks and the free-surface run
/// builder both read this.
pub fn free_surface_turbulence_supported(t: Turbulence) -> bool {
    t == Turbulence::Laminar || crate::free_surface_turbulence::takes(t)
}

/// Switch QCR of physics `c` on or off (`on`) and pick its form (`variant`; a form switches it
/// on). Fields left out stay as they are.
pub(crate) fn set_qcr(c: &mut Continuum, on: Option<bool>, variant: Option<QcrVariant>) {
    if on == Some(false) {
        c.qcr = None;
        return;
    }
    if on == Some(true) || variant.is_some() {
        let q = c.qcr.get_or_insert_with(Qcr::default);
        if let Some(v) = variant {
            q.variant = v;
        }
    }
}

/// Why the run would go without an option of physics `c` that `applies` to some models, if it
/// would: the free-surface or the two-fluid solver, a compressible gas, or a model it is not made for.
fn unused(c: &Continuum, applies: fn(Turbulence) -> bool, made_for: &str) -> Option<String> {
    if c.free_surface() && !crate::free_surface_turbulence::takes(c.turbulence) {
        Some(format!("the free-surface (VOF) solver does not take {}", c.turbulence.label()))
    } else if c.eulerian.is_some() {
        Some("the two-fluid (Eulerian) solver does not apply it".to_string())
    } else if !c.equation_of_state.is_constant_density() {
        Some("a run of a compressible gas does not apply it yet".to_string())
    } else if !applies(c.turbulence) {
        Some(format!(
            "it is made for {made_for}, and {} does not take it",
            c.turbulence.label()
        ))
    } else {
        None
    }
}

/// The case checks of physics `c`'s turbulence options and new models (`node`: the physics'
/// tree node).
pub fn issues(c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    if c.qcr.is_some() {
        if let Some(why) = unused(
            c,
            qcr_applies,
            "Spalart–Allmaras and k-ω SST (also under DES and SAS)",
        ) {
            v.push(
                Issue::warning(node.child("qcr"), format!("the quadratic constitutive relation (QCR) is on, but {why}: the run goes without it"))
                    .rule("physics.qcr_unused")
                    .fix("Switch it off", "qcr.set", json!({"physics": c.name, "on": false})),
            );
        }
    }
    if c.kato_launder {
        if let Some(why) = unused(c, kato_launder_applies, "the standard and RNG k-ε models") {
            v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "the Kato–Launder production is on, but {why}: the run goes without it"
                    ),
                )
                .rule("physics.kato_launder_unused")
                .fix(
                    "Switch it off",
                    "kato_launder.set",
                    json!({"physics": c.name, "on": false}),
                ),
            );
        }
    }
    v
}

/// The case checks of the turbulence model of a free-surface physics `c` (`node`: its tree
/// node) in `setup`: a model the free-surface solver does not run (an error, with k-ω SST as the
/// fix; the Reynolds stress models have a rule of their own), and a model on an overset sea,
/// which runs laminar for now (a warning, with laminar as the fix).
pub fn free_surface_issues(setup: &Setup, c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    if !c.free_surface() {
        return v;
    }
    let t = c.turbulence;
    let own_rule = crate::reynolds_stress::is_reynolds_stress(t);
    if !free_surface_turbulence_supported(t) && !own_rule {
        v.push(
            Issue::error(node.clone(), format!("the free-surface solver runs {FREE_SURFACE_MODELS}, not {}", t.label()))
                .rule("physics.free_surface_turbulence")
                .fix("Use k-ω SST", "physics.set", json!({"name": c.name, "turbulence": Turbulence::KOmegaSst.id()})),
        );
    }
    let overset = setup
        .regions
        .iter()
        .any(|r| r.physics == c.name && r.sea_mesh.as_ref().is_some_and(|s| s.body_mesh_motion.value == BodyMeshMotion::Overset));
    if overset && t != Turbulence::Laminar && free_surface_turbulence_supported(t) {
        v.push(
            Issue::warning(
                node.clone(),
                format!("{} is on, but a run on an overset sea goes without it for now: the wall distance it needs is not measured across the overset meshes, so the run is laminar", t.label()),
            )
            .rule("physics.free_surface_overset_turbulence")
            .fix("Set laminar", "physics.set", json!({"name": c.name, "turbulence": Turbulence::Laminar.id()})),
        );
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Setup, SetupEdit, Time};

    fn tunnel(t: Turbulence) -> Setup {
        let air = crate::setup::material("Air").unwrap();
        let mut s = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        s.physics.0[0].turbulence = t;
        s
    }

    fn edit(s: &mut Setup, command: &str, p: serde_json::Value) -> Result<(), String> {
        let mut p = p;
        p["command"] = json!(command);
        let e: SetupEdit = serde_json::from_value(p).unwrap();
        assert_eq!(e.id(), command);
        s.apply(e).map(|_| ())
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues()
            .into_iter()
            .filter(|i| {
                i.rule.starts_with("physics.qcr")
                    || i.rule.starts_with("physics.kato")
                    || i.rule.starts_with("physics.sas")
            })
            .map(|i| i.rule)
            .collect()
    }

    #[test]
    fn off_by_default_and_old_files_load() {
        let s = tunnel(Turbulence::KOmegaSst);
        let c = &s.physics.0[0];
        assert!(c.qcr.is_none() && !c.kato_launder);
        let j = serde_json::to_value(c).unwrap();
        assert!(
            j.get("qcr").is_none() && j.get("kato_launder").is_none(),
            "{j}"
        );
        let back: Continuum = serde_json::from_value(j.clone()).unwrap();
        assert_eq!(&back, c);
        // on with the automatic form, or a form as written
        let mut on = j.clone();
        on["qcr"] = json!({});
        on["kato_launder"] = json!(true);
        let c: Continuum = serde_json::from_value(on).unwrap();
        assert_eq!(
            (c.qcr.unwrap().variant, c.kato_launder),
            (QcrVariant::Qcr2000, true)
        );
        let mut v = j;
        v["qcr"] = json!({"variant": "qcr2013_v"});
        let c: Continuum = serde_json::from_value(v).unwrap();
        assert_eq!(c.qcr.clone().unwrap().variant, QcrVariant::Qcr2013V);
        let round: Continuum = serde_json::from_value(serde_json::to_value(&c).unwrap()).unwrap();
        assert_eq!(round, c);
        // the new models by their names in case files
        for (t, id) in [
            (Turbulence::StandardKEpsilon, "standard_k_epsilon"),
            (Turbulence::RngKEpsilon, "rng_k_epsilon"),
            (Turbulence::KOmegaSstSas, "k_omega_sst_sas"),
        ] {
            assert_eq!(serde_json::to_value(t).unwrap(), json!(id));
            assert_eq!(t.id(), id);
            assert!(Turbulence::ALL.contains(&t));
        }
        for v in QcrVariant::ALL {
            assert_eq!(serde_json::to_value(v).unwrap(), json!(v.id()));
        }
    }

    #[test]
    fn the_commands_switch_the_options() {
        let mut s = tunnel(Turbulence::SpalartAllmaras);
        let q = |s: &Setup| s.physics.0[0].qcr.clone();
        edit(&mut s, "qcr.set", json!({"physics": "Fluid", "on": true})).unwrap();
        assert_eq!(q(&s), Some(Qcr::default()));
        edit(
            &mut s,
            "qcr.set",
            json!({"physics": "Fluid", "variant": "qcr2013"}),
        )
        .unwrap();
        assert_eq!(q(&s).unwrap().variant, QcrVariant::Qcr2013);
        // nothing given changes nothing
        edit(&mut s, "qcr.set", json!({"physics": "Fluid"})).unwrap();
        assert_eq!(q(&s).unwrap().variant, QcrVariant::Qcr2013);
        edit(&mut s, "qcr.set", json!({"physics": "Fluid", "on": false})).unwrap();
        assert_eq!(q(&s), None);
        // a form switches it on
        edit(
            &mut s,
            "qcr.set",
            json!({"physics": "Fluid", "variant": "qcr2013_v"}),
        )
        .unwrap();
        assert_eq!(q(&s).unwrap().variant, QcrVariant::Qcr2013V);
        assert!(edit(&mut s, "qcr.set", json!({"physics": "Nothing", "on": true})).is_err());
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));

        let mut s = tunnel(Turbulence::StandardKEpsilon);
        edit(
            &mut s,
            "kato_launder.set",
            json!({"physics": "Fluid", "on": true}),
        )
        .unwrap();
        assert!(s.physics.0[0].kato_launder);
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        edit(
            &mut s,
            "kato_launder.set",
            json!({"physics": "Fluid", "on": false}),
        )
        .unwrap();
        assert!(!s.physics.0[0].kato_launder);
    }

    #[test]
    fn the_case_check_says_when_the_run_goes_without_them() {
        for t in Turbulence::ALL {
            let mut s = tunnel(t);
            edit(&mut s, "qcr.set", json!({"physics": "Fluid", "on": true})).unwrap();
            edit(
                &mut s,
                "kato_launder.set",
                json!({"physics": "Fluid", "on": true}),
            )
            .unwrap();
            let r = rules(&s);
            assert_eq!(
                r.contains(&"physics.qcr_unused".to_string()),
                !qcr_applies(t),
                "{t}: {r:?}"
            );
            assert_eq!(
                r.contains(&"physics.kato_launder_unused".to_string()),
                !kato_launder_applies(t),
                "{t}: {r:?}"
            );
        }
        let mut s = tunnel(Turbulence::RealizableKEpsilon);
        edit(&mut s, "qcr.set", json!({"physics": "Fluid", "on": true})).unwrap();
        let i = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "physics.qcr_unused")
            .unwrap();
        assert!(i.message.contains("Realizable k-ε"), "{}", i.message);
        assert_eq!(i.node.to_string(), "physics/Fluid/qcr");
        let fix = i.fix.unwrap();
        assert_eq!(
            (fix.command.as_str(), &fix.params),
            ("qcr.set", &json!({"physics": "Fluid", "on": false}))
        );
        let mut s = tunnel(Turbulence::KOmegaSst);
        edit(
            &mut s,
            "kato_launder.set",
            json!({"physics": "Fluid", "on": true}),
        )
        .unwrap();
        let i = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "physics.kato_launder_unused")
            .unwrap();
        assert_eq!(i.fix.unwrap().command, "kato_launder.set");
    }

    #[test]
    fn sas_needs_a_transient_run() {
        let mut s = tunnel(Turbulence::KOmegaSst);
        let e: SetupEdit = serde_json::from_value(json!({"command": "physics.set", "name": "Fluid", "time": "steady", "turbulence": "k_omega_sst_sas"})).unwrap();
        s.apply(e).unwrap();
        let c = &s.physics.0[0];
        assert_eq!(
            (c.turbulence, c.time),
            (Turbulence::KOmegaSstSas, Time::Transient)
        );
        assert!(
            c.turbulence.is_scale_resolving()
                && c.turbulence.uses_wall_treatment()
                && !c.turbulence.is_rans()
        );
        assert_eq!(c.turbulence_variables(), &["k", "omega"]);
        let ch = c.choices(false);
        let steady = ch
            .iter()
            .find(|x| x.field == "time" && x.value == "steady")
            .unwrap();
        assert!(
            !steady.allowed && steady.why_not.as_deref().unwrap().contains("SAS"),
            "{steady:?}"
        );
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // with a free surface SAS runs too (the free-surface solver takes it)
        s.physics.0[0].phases = crate::setup::Phases::FreeSurface {
            liquid: "Water".into(),
            gas: "Air".into(),
            compressible_gas: false,
        };
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // the k-ε models are RANS models with a wall treatment and carry k and ε
        for t in [Turbulence::StandardKEpsilon, Turbulence::RngKEpsilon] {
            assert!(t.is_rans() && t.uses_wall_treatment() && !t.is_scale_resolving());
            assert_eq!(t.variables(), &["k", "epsilon"]);
        }
    }

    /// The free-fall lifeboat template (free surface, k-ω SST) with turbulence model `t`.
    fn lifeboat(t: Turbulence) -> Setup {
        use crate::setup::templates::{free_fall_lifeboat, Lifeboat};
        let mut s = free_fall_lifeboat(&Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [0.0, 0.0, 6.0],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 20.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: None,
        });
        s.physics.0[0].turbulence = t;
        s
    }

    /// The rules of the free-surface solver's turbulence, by name, as they stand.
    fn free_surface_rules(s: &Setup) -> Vec<String> {
        const RULES: [&str; 5] = [
            "physics.free_surface_turbulence",
            "physics.free_surface_overset_turbulence",
            "physics.des_free_surface",
            "physics.sas_free_surface",
            "physics.reynolds_stress_free_surface",
        ];
        s.issues().into_iter().filter(|i| RULES.contains(&i.rule.as_str())).map(|i| i.rule).collect()
    }

    #[test]
    fn the_free_surface_solver_refuses_the_models_it_does_not_run() {
        for t in Turbulence::ALL {
            let s = lifeboat(t);
            let issues: Vec<_> = s.issues().into_iter().filter(|i| free_surface_rules(&s).contains(&i.rule)).collect();
            if free_surface_turbulence_supported(t) {
                assert!(issues.is_empty(), "{t}: {issues:?}");
                continue;
            }
            // one error for every other model: its own rule for the Reynolds stress models, the
            // free-surface rule for the rest, never two
            assert_eq!(issues.len(), 1, "{t}: {issues:?}");
            let i = &issues[0];
            let own = matches!(t, Turbulence::KOmegaEarsm | Turbulence::SsgLrrRsm);
            assert_eq!(i.rule == "physics.free_surface_turbulence", !own, "{t}: {}", i.rule);
            assert!(i.is_error(), "{t}");
            assert!(i.message.contains(FREE_SURFACE_MODELS), "{t}: {}", i.message);
            assert_eq!(i.node.to_string(), "physics/Water and air", "{t}");
            let fix = i.fix.clone().unwrap();
            assert_eq!((fix.label.as_str(), fix.command.as_str()), ("Use k-ω SST", "physics.set"), "{t}");
            assert_eq!(fix.params["turbulence"], json!("k_omega_sst"), "{t}");
            // the fix takes the error away
            let mut fixed = lifeboat(t);
            let e: SetupEdit = serde_json::from_value(json!({"command": fix.command, "name": fix.params["name"], "turbulence": fix.params["turbulence"]})).unwrap();
            fixed.apply(e).unwrap();
            assert!(free_surface_rules(&fixed).is_empty(), "{t}: {:?}", free_surface_rules(&fixed));
        }
        // one fluid: every model stays allowed, and no rule
        for t in Turbulence::ALL {
            let mut s = lifeboat(t);
            s.physics.0[0].phases = crate::setup::Phases::Single { material: "Air".into() };
            assert!(free_surface_rules(&s).is_empty(), "{t}: {:?}", free_surface_rules(&s));
            assert!(s.physics.0[0].choices(false).iter().filter(|c| c.field == "turbulence").all(|c| c.allowed), "{t}");
        }
    }

    #[test]
    fn the_picker_greys_out_the_models_the_free_surface_solver_does_not_run() {
        let s = lifeboat(Turbulence::KOmegaSst);
        let ch = s.physics.0[0].choices(false);
        for t in Turbulence::ALL {
            let c = ch.iter().find(|c| c.field == "turbulence" && c.value == t.id()).unwrap();
            assert_eq!(c.allowed, free_surface_turbulence_supported(t), "{t}: {c:?}");
            assert_eq!(c.why_not.is_some(), !c.allowed, "{t}: {c:?}");
            if let Some(why) = &c.why_not {
                assert!(why.contains("laminar flow"), "{t}: {why}");
            }
        }
    }

    #[test]
    fn an_overset_sea_runs_laminar_for_now_and_says_so() {
        use crate::setup::BodyMeshMotion;
        let overset = |t| {
            let mut s = lifeboat(t);
            let m = s.regions.0.iter_mut().find_map(|r| r.sea_mesh.as_mut()).expect("the template has a sea mesh");
            m.body_mesh_motion.value = BodyMeshMotion::Overset;
            m.body_mesh_motion.locked = true;
            s
        };
        // k-ω SST: a warning, whose fix is laminar
        let s = overset(Turbulence::KOmegaSst);
        assert_eq!(free_surface_rules(&s), ["physics.free_surface_overset_turbulence"]);
        let i = s.issues().into_iter().find(|i| i.rule == "physics.free_surface_overset_turbulence").unwrap();
        assert!(!i.is_error(), "{i:?}");
        let fix = i.fix.unwrap();
        assert_eq!((fix.command.as_str(), &fix.params["turbulence"]), ("physics.set", &json!("laminar")));
        // laminar is what it runs: nothing to say; whole-domain motion runs k-ω SST: nothing either
        assert!(free_surface_rules(&overset(Turbulence::Laminar)).is_empty());
        let mut whole = overset(Turbulence::KOmegaSst);
        whole.regions.0.iter_mut().find_map(|r| r.sea_mesh.as_mut()).unwrap().body_mesh_motion.value = BodyMeshMotion::WholeDomain;
        assert!(free_surface_rules(&whole).is_empty());
        // a model it does not run at all has the error, not this warning too
        assert_eq!(free_surface_rules(&overset(Turbulence::KOmegaSstGammaReTheta)), ["physics.free_surface_turbulence"]);
    }
}
