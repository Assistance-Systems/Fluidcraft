// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mixing planes between blade rows ([`fluidcraft_case::mixing`]): what the model leaves out (the
//! rotor–stator interaction), where the plane lies between the rows, how many bands it has across
//! the passage, and whether mass crossed it in balance at the end of the run. The facts come from
//! the setup and from the latest run's notes, where the finite-volume solver reports each plane
//! (`fluidcraft_fv::mixing::Summary::line`); what is wrong outright (a run through time, a
//! sliding mesh beside the plane, no rotating zone) is the set-up check's
//! (`interface.mixing_plane_*`). A frozen rotor beside a mixing plane is the usual steady set-up
//! of a stage and raises nothing.

use crate::{Facts, SolverKind};
use fluidcraft_case::mixing::{mixing_planes, MixingAveraging, MixingPlane, MIN_BANDS};
use fluidcraft_case::setup::{Setup, Time};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The most mass imbalance across a mixing plane at the end of a run, % (FluidCraft's choice).
pub const MAX_IMBALANCE: f64 = 0.5;

/// The middle of the gap between the rows where a mixing plane should lie: from 25 % to 75 % of
/// the way from the upstream row's blades to the downstream row's (FluidCraft's band around
/// midway).
pub const MIDWAY: (f64, f64) = (0.25, 0.75);

/// The mixing planes of a setup, and what the latest run found at them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MixingFacts {
    pub planes: Vec<MixingPlaneFacts>,
}

/// One mixing plane.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MixingPlaneFacts {
    /// The region (tree node `regions/<region>/interfaces/<name>`).
    pub region: String,
    pub name: String,
    /// The plane's settings.
    pub settings: MixingPlane,
    /// The region's physics runs through time (the set-up check refuses it).
    pub transient: bool,
    /// What the latest run of the setup reported at the plane.
    #[serde(default)]
    pub run: Option<MixingRunFacts>,
}

/// What a run reported at a mixing plane.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MixingRunFacts {
    /// The difference between the mass flows through its two sides, over the larger, %.
    pub imbalance: f64,
    /// The bands it used across the passage.
    pub bands: u32,
    /// Where it lies between the blades of its rows, 0 at the upstream row's and 1 at the
    /// downstream row's (None when a row has no blades).
    pub gap_position: Option<f64>,
    /// Bands whose flow turned back at the last iteration.
    pub reversed: u32,
}

impl MixingFacts {
    /// The mixing planes of `setup`; None without any.
    pub fn of(setup: &Setup) -> Option<MixingFacts> {
        let mut planes = vec![];
        for r in setup.regions.iter() {
            let transient = setup.physics.by_name(&r.physics).is_some_and(|p| p.time == Time::Transient);
            for (i, m) in mixing_planes(r) {
                planes.push(MixingPlaneFacts { region: r.name.clone(), name: i.name.clone(), settings: m.clone(), transient, run: None });
            }
        }
        (!planes.is_empty()).then_some(MixingFacts { planes })
    }

    /// These facts with what the latest run's notes `notes` say about the planes.
    pub fn with_notes(mut self, notes: &[String]) -> MixingFacts {
        for (name, run) in notes.iter().filter_map(|n| parse_note(n)) {
            if let Some(p) = self.planes.iter_mut().find(|p| p.name == name) {
                p.run = Some(run);
            }
        }
        self
    }
}

/// A run's note about a mixing plane: its name and what it reported. The note reads "mixing
/// plane <name>: … (mass imbalance <x> %); …; <n> <radial|axial|conical> bands, <averaging>[; it
/// lies <p> % of the way from the upstream row's blades to the downstream row's][; the flow
/// turned back in <k> bands]".
pub fn parse_note(line: &str) -> Option<(String, MixingRunFacts)> {
    let rest = line.strip_prefix("mixing plane ")?;
    let (name, rest) = rest.split_once(": ")?;
    let imbalance = rest.split_once("(mass imbalance ")?.1.split(' ').next()?.parse().ok()?;
    let first_number = |s: &str| s.split(' ').next().and_then(|t| t.parse::<f64>().ok());
    let mut run = MixingRunFacts { imbalance, ..Default::default() };
    for part in rest.split("; ") {
        if part.ends_with("-averaged") && part.contains(" band") {
            run.bands = first_number(part)? as u32;
        } else if let Some(p) = part.strip_prefix("it lies ") {
            run.gap_position = first_number(p).map(|v| v / 100.0);
        } else if let Some(k) = part.strip_prefix("the flow turned back in ") {
            run.reversed = first_number(k).unwrap_or(0.0) as u32;
        }
    }
    (run.bands > 0).then(|| (name.to_string(), run))
}

/// The mixing-plane rules' findings.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(m) = &f.mixing else { return };
    if f.solver != SolverKind::Fv {
        return;
    }
    for p in m.planes.iter().filter(|p| !p.transient) {
        let node = NodePath::new(&["regions", &p.region, "interfaces", &p.name]);
        interaction(f, p, &node, v);
        bands(p, &node, v);
        if let Some(r) = &p.run {
            position(p, r, &node, v);
            imbalance(f, p, r, &node, v);
        }
    }
}

/// The `interface.mixing_plane` parameters that set plane `p` to `settings`.
fn set(p: &MixingPlaneFacts, settings: MixingPlane) -> serde_json::Value {
    json!({"region": p.region, "name": p.name, "mixing_plane": settings})
}

/// What the plane averages out, and a steady run that keeps swinging with it.
fn interaction(f: &Facts, p: &MixingPlaneFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let rule = "bp.physics.mixing_plane_interaction";
    let sliding = "glue the interface (interface.mixing_plane with mixing_plane null), set the rotor's zone to sliding mesh and the physics to transient: the rotor then turns past the stator every time step";
    let swinging = f.run.as_ref().filter(|r| r.steady && r.finished && r.failed.is_none()).and_then(|r| r.settled.iter().find(|s| s.swings()));
    v.push(match swinging {
        Some(s) => Issue::warning(
            node.clone(),
            format!(
                "{} keeps swinging by {:.0} % with mixing plane \"{}\": the flow is probably unsteady (rotor–stator interaction, separation), and a steady run with the rows' interaction averaged out cannot settle on it",
                s.report,
                100.0 * s.spread,
                p.name
            ),
        )
        .rule(rule)
        .hint(sliding),
        None => Issue::info(
            node.clone(),
            format!(
                "interface \"{}\" is a mixing plane: the run gives the stage's steady performance with the flow averaged round the circumference between the rows, so the wakes and the rotor–stator interaction (pressure pulsations, unsteady blade forces, blade-passing tones) are not in it; where they are the question, use a sliding mesh",
                p.name
            ),
        )
        .rule(rule)
        .hint(sliding),
    });
}

/// Bands enough to keep the profile across the passage.
fn bands(p: &MixingPlaneFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let rule = "bp.mesh.mixing_plane_bands";
    if let Some(n) = p.settings.bands.filter(|n| *n < MIN_BANDS) {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "mixing plane \"{}\" has {n} band{} across the passage: the hub and tip flows are averaged with the mid-span flow; about {MIN_BANDS} or more keep the profile",
                    p.name,
                    if n == 1 { "" } else { "s" }
                ),
            )
            .rule(rule)
            .fix("Count the bands from the mesh", "interface.mixing_plane", set(p, MixingPlane { bands: None, ..p.settings.clone() })),
        );
        return;
    }
    if let Some(r) = p.run.as_ref().filter(|r| r.bands < MIN_BANDS) {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "mixing plane \"{}\" made only {} band{} across the passage: one of its sides has fewer faces across the passage, and a band needs faces on both sides",
                    p.name,
                    r.bands,
                    if r.bands == 1 { "" } else { "s" }
                ),
            )
            .rule(rule)
            .hint(format!("refine the mesh across the passage at the plane, to about {MIN_BANDS} faces or more on both sides")),
        );
    }
}

/// About midway between the rows.
fn position(p: &MixingPlaneFacts, r: &MixingRunFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(g) = r.gap_position.filter(|g| g.is_finite()) else { return };
    let near = if g < MIDWAY.0 {
        "the upstream row's trailing edges, where the wakes have not begun to mix"
    } else if g > MIDWAY.1 {
        "the downstream row's leading edges, where that row's pressure field reaches round the circumference"
    } else {
        return;
    };
    v.push(
        Issue::warning(
            node.clone(),
            format!("mixing plane \"{}\" lies {:.0} % of the way from the upstream row's blades to the downstream row's: close to {near}, the uniform flow it hands on is far from the flow there", p.name, 100.0 * g),
        )
        .rule("bp.mesh.mixing_plane_position")
        .hint("mesh the rows with the interface about midway across the gap between them"),
    );
}

/// Mass in balance across the plane at the end of the run.
fn imbalance(f: &Facts, p: &MixingPlaneFacts, r: &MixingRunFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if r.imbalance <= MAX_IMBALANCE || !f.run.as_ref().is_some_and(|x| x.finished && x.failed.is_none()) {
        return;
    }
    let back = match r.reversed {
        0 => String::new(),
        1 => ", and the flow turned back through one of its bands".into(),
        k => format!(", and the flow turned back through {k} of its bands"),
    };
    let i = Issue::warning(
        node.clone(),
        format!(
            "the mass flow through mixing plane \"{}\" differs by {:.2} % between its sides at the end of the run{back}: the run has not settled at the plane",
            p.name, r.imbalance
        ),
    )
    .rule("bp.run.mixing_plane_imbalance");
    v.push(if r.reversed > 0 && p.settings.averaging == MixingAveraging::Mass {
        i.fix("Average by area while the flow turns back", "interface.mixing_plane", set(p, MixingPlane { averaging: MixingAveraging::Area, ..p.settings.clone() }))
            .hint("switch back to mass averaging once the flow goes one way through the plane")
    } else {
        i.hint("run on until the imbalance falls below 0.5 %")
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Physics, RotationFacts, RunFacts, Settling, Severity};
    use fluidcraft_case::setup::{SetupEdit, Turbulence, WallTreatment};

    const MINE: [&str; 4] = ["bp.physics.mixing_plane_interaction", "bp.mesh.mixing_plane_bands", "bp.mesh.mixing_plane_position", "bp.run.mixing_plane_imbalance"];

    /// A note as the finite-volume solver writes it (`fluidcraft_fv::mixing::Summary::line`).
    const NOTE: &str = "mixing plane Stage: 9317 kg/s upstream, 9317 kg/s downstream (mass imbalance 0.812 %); total pressure 1413 Pa upstream (mixed out 1410 Pa), 1406 Pa downstream (mixing loss 7.141 Pa); 6 radial bands, mass-averaged; it lies 12 % of the way from the upstream row's blades to the downstream row's; the flow turned back in 2 bands";

    /// A pump stage: the impeller a frozen rotor, the diffuser at rest, the mixing plane
    /// "Stage" between them with `plane`.
    fn stage(plane: serde_json::Value) -> Setup {
        serde_json::from_value(json!({
            "materials": [{"name": "Water", "density": 998.0, "viscosity": 1e-3}],
            "physics": [{"name": "Water", "phases": {"type": "single", "material": "Water"}, "time": "steady",
                         "turbulence": "k_omega_sst", "gravity": null, "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Pump", "physics": "Water",
                         "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Blades", "surfaces": ["blades"], "type": "wall", "motion": {"type": "with_zone", "zone": "Impeller"}},
                            {"name": "Inlet", "surfaces": ["inlet"], "type": "inlet", "speed": 2.0, "direction": [0.0, 0.0, 1.0]},
                            {"name": "Outlet", "surfaces": ["outlet"], "type": "outlet", "pressure": 0.0},
                            {"name": "Vanes", "surfaces": ["vanes"], "type": "wall"}],
                         "interfaces": [{"name": "Stage", "side_a": ["outer"], "side_b": ["inner"], "kind": plane}],
                         "zones": [{"name": "Impeller", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.1, "length": 0.1},
                                    "model": {"type": "rotating", "rpm": 1450.0, "mode": "frozen_rotor"}}]}]
        }))
        .unwrap()
    }

    fn facts(s: &Setup, run: Option<RunFacts>, notes: &[&str]) -> Facts {
        let notes: Vec<String> = notes.iter().map(|n| n.to_string()).collect();
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Water".into(),
                time: Time::Steady,
                turbulence: Turbulence::KOmegaSst,
                wall_treatment: WallTreatment::AllYPlus,
                free_surface: false,
                moving_body: false,
            }),
            rotation: RotationFacts::of(s),
            mixing: MixingFacts::of(s).map(|m| m.with_notes(&notes)),
            run,
            ..Default::default()
        }
    }

    fn finished() -> Option<RunFacts> {
        Some(RunFacts { finished: true, steady: true, ..Default::default() })
    }

    /// The findings of the mixing-plane and rotating-machinery rules, each in the catalog.
    fn found(f: &Facts) -> Vec<Issue> {
        let rotation = [
            "bp.physics.rotating_zone_shape",
            "bp.boundary.rotor_walls_still",
            "bp.physics.frozen_rotor_unsteady",
            "bp.physics.rotation_axis",
            "bp.physics.rotation_solver",
            "bp.mesh.sliding_interface",
            "bp.time.sliding_step",
            "bp.run.sliding_revolutions",
            "bp.physics.sliding_start",
        ];
        let v: Vec<Issue> = advise(f).into_iter().filter(|i| MINE.contains(&i.rule.as_str()) || rotation.contains(&i.rule.as_str())).collect();
        assert!(v.iter().all(|i| rule(&i.rule).is_some()), "{v:?}");
        v
    }

    /// Run issue `i`'s fix as a setup command.
    fn command(i: &Issue) -> SetupEdit {
        let fix = i.fix.as_ref().expect("a fix");
        let mut params = fix.params.clone();
        params["command"] = json!(fix.command);
        serde_json::from_value(params).unwrap()
    }

    #[test]
    fn the_solvers_note_is_read() {
        let (name, r) = parse_note(NOTE).unwrap();
        assert_eq!(name, "Stage");
        assert_eq!(r, MixingRunFacts { imbalance: 0.812, bands: 6, gap_position: Some(0.12), reversed: 2 });
        let plain = "mixing plane Gap 2: 1.2 kg/s upstream, 1.2 kg/s downstream (mass imbalance 0.000 %); total pressure 10.0 Pa upstream (mixed out 9.0 Pa), 8.0 Pa downstream (mixing loss 2.0 Pa); 1 axial band, area-averaged";
        assert_eq!(parse_note(plain).unwrap(), ("Gap 2".into(), MixingRunFacts { bands: 1, ..Default::default() }));
        // the solver's other notes about a plane are not its summary
        assert!(parse_note("mixing plane Stage: the flow turned back through 2 of its 8 bands").is_none());
    }

    #[test]
    fn a_frozen_rotor_beside_a_mixing_plane_is_the_usual_set_up() {
        let s = stage(json!({"type": "mixing_plane"}));
        let v = found(&facts(&s, None, &[]));
        // only the reminder of what the plane leaves out
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.mixing_plane_interaction", Severity::Info));
        assert!(v[0].message.contains("sliding mesh") && v[0].node.0 == "regions/Pump/interfaces/Stage", "{}", v[0].message);
        // and after a run in balance, midway, with bands enough
        let note = "mixing plane Stage: 1 kg/s upstream, 1 kg/s downstream (mass imbalance 0.010 %); total pressure 5 Pa upstream (mixed out 4 Pa), 3 Pa downstream (mixing loss 2 Pa); 24 radial bands, mass-averaged; it lies 48 % of the way from the upstream row's blades to the downstream row's";
        assert_eq!(found(&facts(&s, finished(), &[note])).len(), 1);
        // a glued interface is no mixing plane
        let s = stage(json!({"type": "glued"}));
        assert!(MixingFacts::of(&s).is_none());
    }

    #[test]
    fn a_steady_run_that_keeps_swinging_with_a_mixing_plane_asks_for_a_sliding_mesh() {
        let s = stage(json!({"type": "mixing_plane"}));
        let run = RunFacts {
            settled: vec![Settling { report: "Torque".into(), mean: 10.0, spread: 0.2, drift: 0.01, scale: None, of_largest: None, change: None, over: None, rest: None }],
            ..finished().unwrap()
        };
        let v = found(&facts(&s, Some(run), &[]));
        // the plane's rule says it, not the frozen rotor's (whose position no longer matters)
        assert_eq!(v.len(), 1, "{v:?}");
        assert_eq!((v[0].rule.as_str(), v[0].severity), ("bp.physics.mixing_plane_interaction", Severity::Warning));
        assert!(v[0].message.contains("Torque keeps swinging by 20 %") && v[0].hint.as_ref().unwrap().contains("sliding mesh"), "{v:?}");
    }

    #[test]
    fn too_few_bands_are_flagged_before_and_after_the_run() {
        let s = stage(json!({"type": "mixing_plane", "bands": 4}));
        let v: Vec<Issue> = found(&facts(&s, None, &[])).into_iter().filter(|i| i.rule == "bp.mesh.mixing_plane_bands").collect();
        assert_eq!(v[0].severity, Severity::Warning);
        let mut fixed = s.clone();
        fixed.apply(command(&v[0])).unwrap();
        assert_eq!(fixed.regions.0[0].interfaces.0[0].kind.mixing_plane().unwrap().bands, None);
        // automatic, but the mesh made only 6
        let v = found(&facts(&fixed, finished(), &[NOTE]));
        let b = v.iter().find(|i| i.rule == "bp.mesh.mixing_plane_bands").expect("too few bands");
        assert!(b.message.contains("only 6 bands") && b.hint.as_ref().unwrap().contains("refine"), "{b:?}");
    }

    #[test]
    fn a_plane_near_a_row_or_out_of_balance_after_the_run_is_flagged() {
        let s = stage(json!({"type": "mixing_plane"}));
        let v = found(&facts(&s, finished(), &[NOTE]));
        let p = v.iter().find(|i| i.rule == "bp.mesh.mixing_plane_position").expect("too near the rotor");
        assert!(p.message.contains("12 %") && p.message.contains("trailing edges"), "{}", p.message);
        let i = v.iter().find(|i| i.rule == "bp.run.mixing_plane_imbalance").expect("out of balance");
        assert!(i.message.contains("0.81 %") && i.message.contains("turned back through 2"), "{}", i.message);
        // the flow turns back: area averaging until it goes one way
        let mut fixed = s.clone();
        fixed.apply(command(i)).unwrap();
        assert_eq!(fixed.regions.0[0].interfaces.0[0].kind.mixing_plane().unwrap().averaging, MixingAveraging::Area);
        // near the downstream row, and in balance
        let near = NOTE.replace("it lies 12 %", "it lies 90 %").replace("0.812", "0.200");
        let v = found(&facts(&s, finished(), &[&near]));
        assert!(v.iter().any(|i| i.rule == "bp.mesh.mixing_plane_position" && i.message.contains("leading edges")));
        assert!(v.iter().all(|i| i.rule != "bp.run.mixing_plane_imbalance"));
        // a run that has not finished says nothing about the balance yet
        let running = RunFacts { finished: false, ..finished().unwrap() };
        assert!(found(&facts(&s, Some(running), &[NOTE])).iter().all(|i| i.rule != "bp.run.mixing_plane_imbalance"));
    }
}
