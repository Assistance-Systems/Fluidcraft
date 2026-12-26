// SPDX-License-Identifier: AGPL-3.0-or-later
//! Curvature correction of RANS models ("rotation/curvature correction"; *Curvature
//! Correction* in STAR-CCM+ and Fluent).
//!
//! Eddy-viscosity models such as k-ω SST and Spalart–Allmaras take the production of turbulence
//! from the strain rate alone, so they do not feel that rotation and streamline curvature damp
//! turbulence where they are stable (a convex wall, the suction side of a rotating passage, the
//! core of a vortex or a cyclone) and stir it up where they are not (a concave wall, the
//! pressure side of a rotating passage). The correction of Spalart & Shur (1997) multiplies the
//! model's production by a factor f_r1 from how fast the principal axes of the strain rate turn
//! relative to the vorticity: 1 in a plane shear flow, down to 0 where rotation or curvature
//! stabilises the flow, up to 1.25 where it destabilises it. Shur et al. (2000) calibrated it
//! for Spalart–Allmaras (SA-RC), Smirnov & Menter (2009) for k-ω SST (SST-CC). The solver's
//! side is `fluidcraft_fv::turbulence::curvature`.
//!
//! In a case the correction is a setting of the physics, off by default
//! ([`Continuum::curvature_correction`](crate::setup::Continuum::curvature_correction), command
//! `curvature_correction.set`). Its strength C_scale (Fluent's *Curvature Correction
//! Coefficient*) scales the departure of the factor from 1 and is 1, the published correction,
//! unless set.
//!
//! Sources:
//! * P. R. Spalart, M. L. Shur (1997), "On the sensitization of turbulence models to rotation
//!   and curvature", *Aerospace Science and Technology* 1(5), 297–302.
//! * M. L. Shur, M. K. Strelets, A. K. Travin, P. R. Spalart (2000), "Turbulence modeling in
//!   rotating and curved channels: assessing the Spalart–Shur correction", *AIAA Journal*
//!   38(5), 784–792.
//! * P. E. Smirnov, F. R. Menter (2009), "Sensitization of the SST turbulence model to rotation
//!   and curvature by applying the Spalart–Shur correction term", *ASME Journal of
//!   Turbomachinery* 131(4), 041010.

use crate::issue::{Issue, NodePath};
use crate::resolved::Resolved;
use crate::scale_resolving::DesBase;
use crate::setup::{Continuum, Turbulence};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The curvature correction of a physics' RANS model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CurvatureCorrection {
    /// Strength C_scale: the production is multiplied by 1 + C_scale (f_r1 − 1), kept within
    /// the published limits 0 and 1.25, so 1 is the correction as published and smaller values
    /// a milder one. Automatic: 1.
    #[serde(default = "CurvatureCorrection::auto_scale")]
    pub scale: Resolved<f64>,
}

impl Default for CurvatureCorrection {
    fn default() -> CurvatureCorrection {
        CurvatureCorrection {
            scale: CurvatureCorrection::auto_scale(),
        }
    }
}

impl CurvatureCorrection {
    /// The published strength.
    pub const SCALE: f64 = 1.0;

    fn auto_scale() -> Resolved<f64> {
        Resolved::auto(
            CurvatureCorrection::SCALE,
            "curvature.scale",
            "1, the correction as published (Spalart & Shur 1997; Shur et al. 2000; Smirnov & Menter 2009)",
            vec![],
        )
    }

    /// The strength the solver uses: the case's, or 1 where that is not a number above zero
    /// (which the case check reports).
    pub fn scale(&self) -> f64 {
        let s = self.scale.value;
        if s.is_finite() && s > 0.0 {
            s
        } else {
            CurvatureCorrection::SCALE
        }
    }

    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        scale_problem(self.scale.value)
    }

    /// Bring the automatic strength up to date: back to 1 once the user's is unlocked
    /// (`value.reset`).
    pub fn refresh(&mut self) {
        self.scale.refresh(CurvatureCorrection::auto_scale());
    }
}

/// What is wrong with a strength `s`, if anything.
pub fn scale_problem(s: f64) -> Option<String> {
    (!(s.is_finite() && s > 0.0)).then(|| {
        format!("the curvature correction's strength must be a number above zero (1: the correction as published), not {s}")
    })
}

/// Whether turbulence model `t` takes the correction: k-ω SST (with or without the γ or γ-Re_θ
/// transition model), Spalart–Allmaras, and DES, whose RANS model is one of them.
pub fn applies(t: Turbulence) -> bool {
    matches!(
        t,
        Turbulence::KOmegaSst
            | Turbulence::KOmegaSstGamma
            | Turbulence::KOmegaSstGammaReTheta
            | Turbulence::SpalartAllmaras
            | Turbulence::Des
    )
}

/// The form of the correction model `t` runs (`des_base`: the RANS model under a DES), by its
/// usual name; None for a model without it.
pub fn variant(t: Turbulence, des_base: DesBase) -> Option<&'static str> {
    const SST: &str = "SST-CC (Smirnov & Menter 2009)";
    const SA: &str = "SA-RC (Shur et al. 2000)";
    match t {
        Turbulence::KOmegaSst | Turbulence::KOmegaSstGamma | Turbulence::KOmegaSstGammaReTheta => {
            Some(SST)
        }
        Turbulence::SpalartAllmaras => Some(SA),
        Turbulence::Des => Some(match des_base {
            DesBase::KOmegaSst => SST,
            DesBase::SpalartAllmaras => SA,
        }),
        _ => None,
    }
}

/// Switch the correction of physics `c` on or off (`on`) and set its strength (`scale`; a
/// strength switches it on). Fields left out stay as they are.
pub(crate) fn set(c: &mut Continuum, on: Option<bool>, scale: Option<f64>) -> Result<(), String> {
    if let Some(p) = scale.and_then(scale_problem) {
        return Err(p);
    }
    if on == Some(false) {
        c.curvature_correction = None;
        return Ok(());
    }
    if on == Some(true) || scale.is_some() {
        let cc = c
            .curvature_correction
            .get_or_insert_with(CurvatureCorrection::default);
        if let Some(s) = scale {
            cc.scale.set(s);
        }
    }
    Ok(())
}

/// The case checks of physics `c`'s correction (`node`: the physics' tree node): a strength
/// that is not a number above zero, and a correction that the run would not apply.
pub fn issues(c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let Some(cc) = &c.curvature_correction else {
        return vec![];
    };
    let at = node.child("curvature_correction");
    let mut v = vec![];
    if let Some(p) = cc.problem() {
        v.push(
            Issue::error(at.clone(), p)
                .rule("physics.curvature_correction_scale")
                .fix(
                    "Use the published strength (1)",
                    "value.reset",
                    json!({"node": at.to_string(), "field": "scale"}),
                ),
        );
    }
    let unused = if c.free_surface() {
        Some("the free-surface (VOF) solver does not apply it yet".to_string())
    } else if c.eulerian.is_some() {
        Some("the two-fluid (Eulerian) solver does not apply it".to_string())
    } else if !c.equation_of_state.is_constant_density() {
        Some("a run of a compressible gas does not apply it yet".to_string())
    } else if !applies(c.turbulence) {
        Some(format!(
            "it is made for k-ω SST and Spalart–Allmaras (also under a DES), and {} does not take it",
            c.turbulence.label()
        ))
    } else {
        None
    };
    if let Some(why) = unused {
        v.push(
            Issue::warning(
                at,
                format!("the curvature correction is on, but {why}: the run goes without it"),
            )
            .rule("physics.curvature_correction_unused")
            .fix(
                "Switch it off",
                "curvature_correction.set",
                json!({"physics": c.name, "on": false}),
            ),
        );
    }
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

    fn edit(s: &mut Setup, p: serde_json::Value) -> Result<(), String> {
        let mut p = p;
        p["command"] = json!("curvature_correction.set");
        let e: SetupEdit = serde_json::from_value(p).unwrap();
        assert_eq!(e.id(), "curvature_correction.set");
        s.apply(e).map(|_| ())
    }

    fn rules(s: &Setup) -> Vec<String> {
        s.issues()
            .into_iter()
            .filter(|i| i.rule.starts_with("physics.curvature_correction"))
            .map(|i| i.rule)
            .collect()
    }

    #[test]
    fn off_by_default_and_old_files_load() {
        let s = tunnel(Turbulence::KOmegaSst);
        let c = &s.physics.0[0];
        assert!(c.curvature_correction.is_none());
        // a physics without it writes no key, and reads back without it
        let j = serde_json::to_value(c).unwrap();
        assert!(j.get("curvature_correction").is_none(), "{j}");
        let back: Continuum = serde_json::from_value(j.clone()).unwrap();
        assert!(back.curvature_correction.is_none());
        // on with the automatic strength, or a bare number as the user's
        let mut on = j.clone();
        on["curvature_correction"] = json!({});
        let c: Continuum = serde_json::from_value(on).unwrap();
        let cc = c.curvature_correction.unwrap();
        assert_eq!((cc.scale(), cc.scale.is_auto()), (1.0, true));
        let mut half = j;
        half["curvature_correction"] = json!({"scale": 0.5});
        let c: Continuum = serde_json::from_value(half).unwrap();
        let cc = c.curvature_correction.unwrap();
        assert_eq!((cc.scale(), cc.scale.locked), (0.5, true));
        let round: CurvatureCorrection =
            serde_json::from_value(serde_json::to_value(&cc).unwrap()).unwrap();
        assert_eq!(round, cc);
    }

    #[test]
    fn the_command_switches_it_and_sets_the_strength() {
        let mut s = tunnel(Turbulence::KOmegaSst);
        let cc = |s: &Setup| s.physics.0[0].curvature_correction.clone();
        edit(&mut s, json!({"physics": "Fluid", "on": true})).unwrap();
        assert_eq!(cc(&s), Some(CurvatureCorrection::default()));
        edit(&mut s, json!({"physics": "Fluid", "scale": 0.5})).unwrap();
        assert_eq!(cc(&s).unwrap().scale(), 0.5);
        // nothing given changes nothing
        edit(&mut s, json!({"physics": "Fluid"})).unwrap();
        assert_eq!(cc(&s).unwrap().scale(), 0.5);
        edit(&mut s, json!({"physics": "Fluid", "on": false})).unwrap();
        assert_eq!(cc(&s), None);
        // a strength switches it on; a bad one is refused and changes nothing
        edit(&mut s, json!({"physics": "Fluid", "scale": 2.0})).unwrap();
        assert_eq!(cc(&s).unwrap().scale(), 2.0);
        let e = edit(&mut s, json!({"physics": "Fluid", "scale": -1.0})).unwrap_err();
        assert!(e.contains("above zero"), "{e}");
        assert_eq!(cc(&s).unwrap().scale(), 2.0);
        assert!(edit(&mut s, json!({"physics": "Nothing", "on": true})).is_err());
        assert!(rules(&s).is_empty(), "{:?}", rules(&s));
        // unlocked (value.reset), the strength goes back to the published 1
        s.physics.0[0]
            .curvature_correction
            .as_mut()
            .unwrap()
            .scale
            .locked = false;
        s.refresh_auto();
        let back = cc(&s).unwrap();
        assert_eq!((back.scale(), back.scale.is_auto()), (1.0, true));
    }

    #[test]
    fn the_case_check_says_when_the_run_goes_without_it() {
        for t in Turbulence::ALL {
            let mut s = tunnel(t);
            edit(&mut s, json!({"physics": "Fluid", "on": true})).unwrap();
            let r = rules(&s);
            assert_eq!(r.is_empty(), applies(t), "{t}: {r:?}");
            assert_eq!(variant(t, DesBase::default()).is_some(), applies(t), "{t}");
        }
        let mut s = tunnel(Turbulence::RealizableKEpsilon);
        edit(&mut s, json!({"physics": "Fluid", "on": true})).unwrap();
        let i = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "physics.curvature_correction_unused")
            .unwrap();
        assert!(i.message.contains("Realizable k-ε"), "{}", i.message);
        let fix = i.fix.unwrap();
        assert_eq!(
            (fix.command.as_str(), &fix.params),
            (
                "curvature_correction.set",
                &json!({"physics": "Fluid", "on": false})
            )
        );
        // a strength below zero from a file: an error, fixed by the automatic strength
        let mut s = tunnel(Turbulence::SpalartAllmaras);
        s.physics.0[0].curvature_correction = Some(CurvatureCorrection {
            scale: Resolved::user(-1.0),
        });
        assert_eq!(
            s.physics.0[0]
                .curvature_correction
                .as_ref()
                .unwrap()
                .scale(),
            1.0
        );
        let i = s
            .issues()
            .into_iter()
            .find(|i| i.rule == "physics.curvature_correction_scale")
            .unwrap();
        assert_eq!(i.node.to_string(), "physics/Fluid/curvature_correction");
        assert_eq!(i.fix.unwrap().command, "value.reset");
        assert_eq!(
            variant(Turbulence::Des, DesBase::SpalartAllmaras),
            variant(Turbulence::SpalartAllmaras, DesBase::default())
        );
    }
}
