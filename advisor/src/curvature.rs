// SPDX-License-Identifier: AGPL-3.0-or-later
//! The curvature correction of k-ω SST and Spalart–Allmaras (Spalart & Shur 1997; Shur et al.
//! 2000; Smirnov & Menter 2009): advice to switch it on where something in the setup turns the
//! flow (a rotating zone, a wall that turns, the swirl of a propeller disk, a rotational periodic
//! sector of blade passages or a swirler) and the physics runs one of those models without it.
//! The facts come from the setup alone, so a strongly curved duct or a cyclone with a tangential
//! inlet does not show in them; the user page says when to switch the correction on for those.
//! A correction that the run would not apply (another model, the free-surface or the
//! density-based solver) is the case check's (`physics.curvature_correction_unused`).

use crate::{Facts, SolverKind};
use fluidcraft_case::curvature::applies;
use fluidcraft_case::rotation::WallMotion;
use fluidcraft_case::setup::{Boundary, Setup, Turbulence};
use fluidcraft_case::zones::ZoneModel;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The curvature correction of the physics of the first region, and what turns its flow.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CurvatureFacts {
    /// The physics (tree node `physics/<name>`).
    pub physics: String,
    pub turbulence: Turbulence,
    /// The correction is on.
    pub on: bool,
    pub free_surface: bool,
    /// What turns the flow, in words ("the rotating zone \"Rotor\""): rotating zones, walls that
    /// turn, propeller disks with a torque (their swirl), rotational periodic pairs.
    pub turning: Vec<String>,
}

impl CurvatureFacts {
    /// The facts of `setup`'s first region; None without a region or its physics.
    pub fn of(setup: &Setup) -> Option<CurvatureFacts> {
        let region = setup.regions.get(0)?;
        let p = setup.physics.by_name(&region.physics)?;
        let mut turning = vec![];
        for z in region.zones.iter() {
            match &z.model {
                ZoneModel::Rotating(_) => turning.push(format!("the rotating zone \"{}\"", z.name)),
                ZoneModel::ActuatorDisk(d) if d.torque != 0.0 => {
                    turning.push(format!("the swirl of propeller disk \"{}\"", z.name))
                }
                _ => {}
            }
        }
        // a wall that turns with a rotating zone is that zone's
        let spins = |b: &&Boundary| matches!(b.motion, Some(WallMotion::Rotating { .. }));
        for b in region.boundaries.iter().filter(spins) {
            turning.push(format!("the turning wall \"{}\"", b.name));
        }
        for pair in region.periodic.iter().filter(|pair| pair.is_rotational()) {
            turning.push(format!("the rotational periodic pair \"{}\"", pair.name));
        }
        Some(CurvatureFacts {
            physics: p.name.clone(),
            turbulence: p.turbulence,
            on: p.curvature_correction.is_some(),
            free_surface: p.free_surface(),
            turning,
        })
    }
}

/// Suggest the correction where the flow turns and the run would take it.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(c) = &f.curvature else { return };
    // only the pressure-based finite-volume solver runs RANS models with the correction
    let density_based = f.stream.as_ref().is_some_and(|s| s.mach.is_some());
    if c.on
        || c.turning.is_empty()
        || !applies(c.turbulence)
        || f.solver == SolverKind::Lbm
        || c.free_surface
        || density_based
    {
        return;
    }
    let (what, turn) = match c.turning.as_slice() {
        [one] => (one.clone(), "turns"),
        [first @ .., last] => (format!("{} and {last}", first.join(", ")), "turn"),
        [] => return,
    };
    v.push(
        Issue::info(
            NodePath::new(&["physics", &c.physics]),
            format!(
                "{what} {turn} the flow, and {} does not feel how rotation and curved streamlines damp turbulence where they stabilise the flow and stir it up where they do not; the curvature correction adds that, at little cost",
                c.turbulence.label()
            ),
        )
        .rule("bp.physics.curvature_correction")
        .fix(
            "Switch the curvature correction on",
            "curvature_correction.set",
            json!({"physics": c.physics, "on": true}),
        ),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, StreamFacts};
    use fluidcraft_case::setup::{material, templates::wind_tunnel, SetupEdit};
    use fluidcraft_case::zones::PhysicsZone;

    /// A part in air in a wind tunnel (region "Tunnel", physics "Fluid") with turbulence `t`
    /// and a rotating zone around it when `rotor`.
    fn setup(t: Turbulence, rotor: bool) -> Setup {
        let mut s = wind_tunnel("fan.stl".into(), 1.0, 20.0, material("Air").unwrap());
        s.physics.0[0].turbulence = t;
        if rotor {
            let zone: PhysicsZone = serde_json::from_value(json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.8, "length": 0.5},
                                                                  "model": {"type": "rotating", "rpm": 600.0}}))
            .unwrap();
            s.apply(SetupEdit::AddZone {
                region: "Tunnel".into(),
                zone,
            })
            .unwrap();
        }
        s
    }

    fn facts(s: &Setup, solver: SolverKind) -> Facts {
        Facts {
            solver,
            curvature: CurvatureFacts::of(s),
            ..Default::default()
        }
    }

    /// The finding of the rule, checked to be in the catalog.
    fn mine(f: &Facts) -> Option<Issue> {
        let v: Vec<Issue> = advise(f)
            .into_iter()
            .filter(|i| i.rule == "bp.physics.curvature_correction")
            .collect();
        assert!(
            v.len() <= 1 && v.iter().all(|i| rule(&i.rule).is_some()),
            "{v:?}"
        );
        v.into_iter().next()
    }

    #[test]
    fn a_rotor_with_sst_gets_the_suggestion_and_its_fix_takes_it_away() {
        let mut s = setup(Turbulence::KOmegaSst, true);
        let i = mine(&facts(&s, SolverKind::Fv)).expect("advice for the rotor");
        assert!(
            i.message.contains("rotating zone \"Rotor\"") && i.message.contains("k-ω SST"),
            "{}",
            i.message
        );
        assert_eq!(i.node.to_string(), "physics/Fluid");
        let fix = i.fix.unwrap();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        s.apply(serde_json::from_value(p).unwrap()).unwrap();
        assert!(s.physics.0[0].curvature_correction.is_some());
        assert!(mine(&facts(&s, SolverKind::Fv)).is_none());
    }

    #[test]
    fn walls_that_turn_and_swirl_count_too() {
        let mut s = setup(Turbulence::SpalartAllmaras, false);
        assert!(mine(&facts(&s, SolverKind::Fv)).is_none(), "nothing turns");
        let b = s.regions.0[0]
            .boundaries
            .0
            .iter_mut()
            .find(|b| b.name == "Part surface")
            .unwrap();
        b.motion = serde_json::from_value(
            json!({"type": "rotating", "rpm": 100.0, "origin": [0.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0]}),
        )
        .unwrap();
        let disk: PhysicsZone = serde_json::from_value(json!({"name": "Prop", "shape": {"type": "cylinder", "centre": [2.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.5, "length": 0.1},
                                                              "model": {"type": "actuator_disk", "thrust": 10.0, "torque": 2.0}}))
        .unwrap();
        s.apply(SetupEdit::AddZone {
            region: "Tunnel".into(),
            zone: disk,
        })
        .unwrap();
        let i = mine(&facts(&s, SolverKind::Fv)).unwrap();
        assert!(
            i.message.contains(
                "propeller disk \"Prop\" and the turning wall \"Part surface\" turn the flow"
            ),
            "{}",
            i.message
        );
        assert!(i.message.contains("Spalart–Allmaras"), "{}", i.message);
    }

    #[test]
    fn no_suggestion_where_the_run_would_not_take_it() {
        // models without the correction, the lattice Boltzmann method, the density-based solver
        for t in [
            Turbulence::RealizableKEpsilon,
            Turbulence::KOmega,
            Turbulence::Les,
            Turbulence::Laminar,
        ] {
            assert!(
                mine(&facts(&setup(t, true), SolverKind::Fv)).is_none(),
                "{t}"
            );
        }
        for t in [Turbulence::KOmegaSstGamma, Turbulence::Des] {
            assert!(
                mine(&facts(&setup(t, true), SolverKind::Fv)).is_some(),
                "{t}"
            );
        }
        let s = setup(Turbulence::KOmegaSst, true);
        assert!(mine(&facts(&s, SolverKind::Lbm)).is_none());
        let mut f = facts(&s, SolverKind::Fv);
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
        assert!(mine(&f).is_none());
        let mut f = facts(&s, SolverKind::Fv);
        f.curvature.as_mut().unwrap().free_surface = true;
        assert!(mine(&f).is_none());
    }
}
