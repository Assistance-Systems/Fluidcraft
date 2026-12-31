// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow through passages, where the fluid is inside the parts (a pipe, a duct, a valve, a
//! tank): laminar or turbulent by the Reynolds number of the mean speed and the hydraulic diameter
//! where the flow is fastest, as the flow around a body is by that of its length.
//!
//! * `bp.physics.passage_regime`: a laminar run of a turbulent passage, a turbulence model in a
//!   laminar one, and passages between the two.

use crate::rules::set_turbulence;
use crate::{Facts, SolverKind};
use fluidcraft_case::regime::{PASSAGE_LAMINAR_BELOW_RE, PASSAGE_TURBULENT_FROM_RE};
use fluidcraft_case::setup::Turbulence;
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let (Some(p), Some(passage)) = (&f.physics, &f.passage) else { return };
    let re = passage.re();
    if f.solver != SolverKind::Fv || p.free_surface || !re.is_finite() || re <= 0.0 {
        return;
    }
    let node = NodePath::new(&["physics", &p.name]);
    let about = format!(
        "the flow in the passages has a Reynolds number of about {} (mean speed {}, hydraulic diameter {})",
        crate::rules::sci(re),
        written(passage.speed, "m/s", crate::rules::short),
        written(passage.diameter, "m", crate::rules::short)
    );
    let issue = if p.turbulence == Turbulence::Laminar && re >= PASSAGE_TURBULENT_FROM_RE {
        Issue::warning(node, format!("{about}, which is turbulent, but the physics is laminar: the pressure drop comes out far too low"))
            .fix("Use k-ω SST", "physics.set", set_turbulence(&p.name, Turbulence::KOmegaSst))
    } else if p.turbulence.is_rans() && re < PASSAGE_LAMINAR_BELOW_RE {
        Issue::warning(node, format!("{about}, which is laminar: {} adds friction and mixing that are not there", p.turbulence.label()))
            .fix("Use laminar", "physics.set", set_turbulence(&p.name, Turbulence::Laminar))
    } else if (PASSAGE_LAMINAR_BELOW_RE..PASSAGE_TURBULENT_FROM_RE).contains(&re) {
        Issue::info(node, format!("{about}, between laminar and turbulent: a real flow switches between the two there, and the pressure drop of either model can be off by half"))
            .hint("compare a laminar run with a turbulent one: the real pressure drop lies between them")
    } else {
        return;
    };
    v.push(issue.rule("bp.physics.passage_regime"));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::advise;
    use fluidcraft_case::regime::Passage;
    use fluidcraft_case::setup::{Time, WallTreatment};
    use fluidcraft_case::Severity;

    fn found(turbulence: Turbulence, speed: f64) -> Option<Issue> {
        let f = Facts {
            solver: SolverKind::Fv,
            passage: Some(Passage { speed, nu: 1e-6, diameter: 0.05 }),
            physics: Some(crate::Physics { name: "Water".into(), time: Time::Steady, turbulence, wall_treatment: WallTreatment::AllYPlus, free_surface: false, moving_body: false }),
            ..Default::default()
        };
        advise(&f).into_iter().find(|i| i.rule == "bp.physics.passage_regime")
    }

    #[test]
    fn the_reynolds_number_of_a_passage_picks_laminar_or_turbulent() {
        // 1 m/s of water through 50 mm: Re 50 000
        let i = found(Turbulence::Laminar, 1.0).unwrap();
        assert_eq!((i.severity, i.fix.unwrap().params["turbulence"].as_str()), (Severity::Warning, Some("k_omega_sst")));
        assert!(found(Turbulence::KOmegaSst, 1.0).is_none());
        // 20 mm/s: Re 1000
        let i = found(Turbulence::KOmegaSst, 0.02).unwrap();
        assert_eq!((i.severity, i.fix.unwrap().params["turbulence"].as_str()), (Severity::Warning, Some("laminar")));
        assert!(found(Turbulence::Laminar, 0.02).is_none());
        // 60 mm/s: Re 3000, either way
        for t in [Turbulence::Laminar, Turbulence::KOmegaSst] {
            assert_eq!(found(t, 0.06).unwrap().severity, Severity::Info);
        }
    }
}
