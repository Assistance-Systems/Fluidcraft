// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice for turbulence with a free surface (LES, DES and SAS in VOF runs, and damping of
//! turbulence at the interface), from the setup alone:
//!
//! * `bp.vof_scale.courant`: a scale-resolving model with a free surface whose time stepping
//!   allows a flow Courant number above 1 (Menter 2012: about 1 in the region where the eddies
//!   are resolved, less for LES; the free-surface solver's own default is 0.5);
//! * `bp.vof_damping.stratified`: a RANS or SAS model of the k-ω family running under a free
//!   surface with an inflow along it and no interface damping: in a stratified flow with strong
//!   shear the large velocity gradient at the interface produces turbulence that the surface
//!   suppresses (Egorov 2004; Frederix et al. 2018).
//!
//! The case checks say what the free-surface solver does not take
//! (`fluidcraft_case::free_surface_turbulence`).

use crate::{Facts, SolverKind};
use fluidcraft_case::free_surface_turbulence as fst;
use fluidcraft_case::setup::{BoundaryKind, Setup, TimeStepping, Turbulence};
use fluidcraft_case::units::In;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The turbulence settings of the free-surface physics of the first region.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FreeSurfaceScaleFacts {
    /// The physics (tree node `physics/<name>`).
    pub physics: String,
    pub turbulence: Turbulence,
    /// The free-surface solver runs the physics' turbulence model.
    pub model_runs: bool,
    /// LES, DES or SAS.
    pub scale_resolving: bool,
    /// Interface damping is on.
    pub damping: bool,
    /// The model takes interface damping (k-ω SST and the DES and SAS built on it).
    pub damping_applies: bool,
    /// The largest flow Courant number the time stepping allows (None: the solver's own default).
    pub courant_limit: Option<f64>,
    /// The fastest inflow along the surface, m/s (0 without a velocity inlet).
    pub inlet_speed: f64,
}

impl FreeSurfaceScaleFacts {
    /// The facts of `setup`'s first region; None without a free surface or a turbulence model
    /// that runs.
    pub fn of(setup: &Setup) -> Option<FreeSurfaceScaleFacts> {
        let region = setup.regions.get(0)?;
        let p = setup.physics.by_name(&region.physics)?;
        if !p.free_surface() || !fst::model_runs(p) {
            return None;
        }
        let courant_limit = match p.time_stepping.value {
            TimeStepping::Adaptive { target_max_courant, .. } if p.time_stepping.locked => Some(target_max_courant),
            _ => None,
        };
        let inlet_speed = region
            .boundaries
            .iter()
            .filter_map(|b| match b.kind {
                BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
                _ => None,
            })
            .fold(0.0, f64::max);
        Some(FreeSurfaceScaleFacts {
            physics: p.name.clone(),
            turbulence: p.turbulence,
            model_runs: true,
            scale_resolving: p.turbulence.is_scale_resolving(),
            damping: p.free_surface_turbulence.as_ref().is_some_and(|b| b.interface_damping.is_some()),
            damping_applies: fst::damping_applies(p),
            courant_limit,
            inlet_speed,
        })
    }
}

/// An inflow along the surface at least this fast (m/s) counts as strong shear for the damping
/// advice: the air above a stream at rest then moves at a speed that makes the surface's own
/// shear layer, not the stream's, the source of the turbulence worth damping.
pub const SHEAR_SPEED: f64 = 1.0;

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(x) = &f.free_surface_scale else { return };
    if f.solver != SolverKind::Fv || !x.model_runs {
        return;
    }
    let node = NodePath::new(&["physics", &x.physics]);
    if let Some(co) = x.courant_limit.filter(|c| x.scale_resolving && *c > 1.0) {
        v.push(
            Issue::warning(
                node.child("time_stepping"),
                format!("the time step may take the flow Courant number up to {co}: a scale-resolving model resolves its eddies in time and wants a Courant number of about 1 or less where they live (the free surface asks for less still)"),
            )
            .rule("bp.vof_scale.courant")
            .fix("Limit the Courant number to 0.5", "value.set", json!({"node": node.to_string(), "field": "time_stepping", "value": {"type": "adaptive", "target_mean_courant": 0.5, "target_max_courant": 0.5, "max_dt": 0.01, "max_change_factor": 1.2}})),
        );
    }
    if !x.damping && x.damping_applies && x.inlet_speed >= SHEAR_SPEED {
        v.push(
            Issue::info(
                node.child("free_surface_turbulence"),
                format!("{} runs under a free surface with an inflow of {:.1} along it. Where the layers above and below the surface slide over each other (stratified flow, a calm surface under wind or in a channel) the velocity gradient at the interface makes the model produce turbulence there that the real surface suppresses, which thickens the interface layer and drags the surface down. Damping at the interface adds the source in ω that stops it; leave it off for breaking waves and flows where the surface is torn up", x.turbulence.label(), In(x.inlet_speed, "m/s")),
            )
            .rule("bp.vof_damping.stratified")
            .fix("Switch interface damping on", "free_surface_turbulence.set", json!({"physics": x.physics, "interface_damping": true})),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule};
    use fluidcraft_case::setup::{material, templates::wind_tunnel, Phases, SetupEdit, Time};

    fn setup(t: Turbulence) -> Setup {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 2.0, material("Air").unwrap());
        let c = &mut s.physics.0[0];
        c.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        c.time = Time::Transient;
        c.gravity = Some(fluidcraft_case::setup::STANDARD_GRAVITY);
        c.turbulence = t;
        s
    }

    fn facts(s: &Setup) -> Facts {
        Facts { solver: SolverKind::Fv, free_surface_scale: FreeSurfaceScaleFacts::of(s), ..Default::default() }
    }

    fn mine(f: &Facts, id: &str) -> Option<Issue> {
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| i.rule == id).collect();
        assert!(v.len() <= 1 && v.iter().all(|i| rule(&i.rule).is_some()), "{v:?}");
        v.into_iter().next()
    }

    fn take(s: &mut Setup, i: Issue) {
        let fix = i.fix.unwrap();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        s.apply(serde_json::from_value::<SetupEdit>(p).unwrap()).unwrap();
    }

    #[test]
    fn a_courant_number_above_one_with_des_is_flagged_and_the_fix_takes_it_away() {
        let mut s = setup(Turbulence::Des);
        assert!(mine(&facts(&s), "bp.vof_scale.courant").is_none(), "the free-surface default is 0.5");
        s.physics.0[0].time_stepping =
            fluidcraft_case::Resolved::user(TimeStepping::Adaptive { target_mean_courant: 1.0, target_max_courant: 2.0, min_dt: 0.0, max_dt: 0.01, max_change_factor: 1.2, max_alpha_substeps: 1 });
        let i = mine(&facts(&s), "bp.vof_scale.courant").expect("advice at Courant 2");
        assert!(i.message.contains("2"), "{}", i.message);
        let fix = i.fix.unwrap();
        assert_eq!((fix.command.as_str(), fix.params["field"].as_str()), ("value.set", Some("time_stepping")));
        // the fix's value is a time stepping the case takes, and at 0.5 the rule is quiet
        let value: TimeStepping = serde_json::from_value(fix.params["value"].clone()).unwrap();
        s.physics.0[0].time_stepping = fluidcraft_case::Resolved::user(value);
        assert!(mine(&facts(&s), "bp.vof_scale.courant").is_none());
        // RANS with a free surface: not scale-resolving, no advice
        let mut r = setup(Turbulence::KOmegaSst);
        r.physics.0[0].free_surface_turbulence = Some(Default::default());
        r.physics.0[0].time_stepping =
            fluidcraft_case::Resolved::user(TimeStepping::Adaptive { target_mean_courant: 1.0, target_max_courant: 2.0, min_dt: 0.0, max_dt: 0.01, max_change_factor: 1.2, max_alpha_substeps: 1 });
        assert!(mine(&facts(&r), "bp.vof_scale.courant").is_none());
    }

    #[test]
    fn damping_is_suggested_for_a_model_under_a_sheared_surface() {
        let mut s = setup(Turbulence::KOmegaSst);
        // laminar flow has no model to damp
        let l = setup(Turbulence::Laminar);
        assert!(mine(&facts(&l), "bp.vof_damping.stratified").is_none(), "the model does not run");
        // the tunnel's inlet is a velocity inlet of 2 m/s
        let i = mine(&facts(&s), "bp.vof_damping.stratified").expect("advice");
        assert_eq!(i.node.to_string(), "physics/Fluid/free_surface_turbulence");
        take(&mut s, i);
        assert!(mine(&facts(&s), "bp.vof_damping.stratified").is_none());
        // a model without ω: nothing to damp
        let mut a = setup(Turbulence::SpalartAllmaras);
        a.physics.0[0].free_surface_turbulence = Some(Default::default());
        assert!(mine(&facts(&a), "bp.vof_damping.stratified").is_none());
    }
}
