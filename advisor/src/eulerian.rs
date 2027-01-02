// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the Eulerian multiphase (two-fluid) model: a solver that carries it, a drag law for
//! bubbles and drops that deform, the bubble size at which the lift turns over, the forces that
//! spread a bubble plume and keep bubbles off the walls (turbulent dispersion, wall
//! lubrication), virtual mass and bubble-induced turbulence for bubbles, volume fractions beyond
//! dispersed flow, bubbles larger than the cells, and particles for which another model is the
//! better choice (the mixture model when they follow the flow at once, Lagrangian tracking when
//! they cross each other's paths). The catalog entries are in `rules.rs` (`bp.eulerian.*`).

use crate::mixture::{BUBBLY_LIMIT, DENSE_LIMIT, RANDOM_CLOSE_PACKING, ROUND_EOTVOS};
use crate::{Facts, SingleParticle, SolverKind};
use fluidcraft_case::eulerian::{BubbleInducedTurbulence, DragLaw, Eulerian, Interaction, LiftModel, TurbulentDispersion, WallLubrication, PACKING_LIMIT, VIRTUAL_MASS};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The Eulerian multiphase model of the physics the flow is in, as the advisor sees it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct EulerianFacts {
    /// Physics name (tree node `physics/<name>/eulerian`).
    pub physics: String,
    /// The model as set, for fixes that change it (`eulerian.set`, `eulerian.interaction`).
    pub model: Eulerian,
    /// What the dispersed phase is, in words: "bubbles", "drops" or "particles".
    pub what: String,
    /// Gas bubbles in a liquid.
    pub bubbles: bool,
    /// The continuous phase is a gas (drops or particles in air).
    pub in_gas: bool,
    /// The continuous phase has a turbulence model.
    pub turbulent: bool,
    /// One bubble, drop or particle alone in the still continuous phase under gravity (None:
    /// gravity off, or phases the case check says are missing).
    pub single: Option<SingleParticle>,
    /// The bubble diameter at which Tomiyama's lift changes sign, m (bubbles in a liquid).
    pub lift_reversal: Option<f64>,
    /// The flow's speed (m/s) and size (m) for its time scale: the fastest inlet, or the
    /// terminal velocity when that is faster, and the part's largest size. None when they are
    /// not known.
    pub flow: Option<(f64, f64)>,
    /// The dispersed phase's volume fractions as set, as (where, fraction): the starting value,
    /// the start regions and the inlets.
    pub fractions: Vec<(String, f64)>,
    /// The region has walls the continuous phase sticks to.
    pub no_slip_walls: bool,
    /// The cells' size, m, when the mesh says (an automated mesh's base size).
    pub cell: Option<f64>,
    /// The solver of the case when it does not carry the model ("the lattice Boltzmann
    /// solver"); None when the model runs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ignored_by: Option<String>,
    /// The liquid's hydrostatic pressure over the part's size, ρ_c g L, Pa (None: no gravity or
    /// not known), and the physics' reference pressure, Pa (0: not known, the atmosphere).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub head: Option<f64>,
    #[serde(default)]
    pub reference_pressure: f64,
}

/// Below this Stokes number the dispersed phase follows the flow at once: the mixture model's
/// local equilibrium of the slip holds (Manninen et al. 1996).
pub const MIXTURE_STOKES: f64 = 0.01;

/// Above this Stokes number particles cross each other's paths, which one velocity per cell
/// cannot describe (Crowe et al. 2012).
pub const CROSSING_STOKES: f64 = 10.0;

/// Within this share of the lift's turn-over diameter, where bubbles gather depends on their
/// diameter more than on anything else.
pub const LIFT_REVERSAL_BAND: f64 = 0.15;

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.1e}")
    } else if x.abs() >= 10.0 {
        format!("{x:.0}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every finding on the Eulerian model.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(e) = &f.eulerian else { return };
    let node = NodePath::new(&["physics", &e.physics, "eulerian"]);
    // the check of the case stops a lattice Boltzmann run of two fluids (`eulerian.not_run`)
    if f.solver == SolverKind::Lbm {
        return;
    }
    if let Some(who) = &e.ignored_by {
        v.push(
            Issue::warning(node, format!("{who} does not carry the Eulerian multiphase model: it runs on the pressure-based finite-volume solver, in time"))
                .rule("bp.eulerian.solver")
                .fix("Use the finite-volume method", "solver.set", json!({"method": {"method": "fv_rans", "time": "transient"}})),
        );
        return;
    }
    let Some(phase) = e.model.phases.first() else { return };
    let it = &phase.interaction;
    let interaction = |change: &dyn Fn(&mut Interaction)| {
        let mut x = it.clone();
        change(&mut x);
        json!({"physics": e.physics, "phase": phase.name, "interaction": x})
    };
    let what = e.what.as_str();
    let d_mm = phase.diameter * 1e3;
    // bubbles and drops that are no longer round
    if let Some(s) = e.single.filter(|s| what != "particles" && s.eotvos > ROUND_EOTVOS && it.drag.value == DragLaw::SchillerNaumann) {
        let (label, law) = if e.bubbles { ("Use Tomiyama drag", DragLaw::Tomiyama { contamination: Default::default() }) } else { ("Use Ishii–Zuber drag", DragLaw::IshiiZuber) };
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "{what} of {} have an Eötvös number of {}: they flatten and wobble, and rigid-sphere drag (Schiller–Naumann) lets them rise or fall too fast (it gives {})",
                    written(d_mm, "mm", short),
                    short(s.eotvos),
                    written(s.terminal, "m/s", short)
                ),
            )
            .rule("bp.eulerian.deformed_drag")
            .fix(label, "eulerian.interaction", interaction(&|x| x.drag.set(law))),
        );
    }
    // the bubble size at which the lift turns over
    if let Some(dr) = e.lift_reversal.filter(|d| *d > 0.0) {
        let ratio = phase.diameter / dr;
        match it.lift.value {
            LiftModel::Tomiyama if (ratio - 1.0).abs() <= LIFT_REVERSAL_BAND => v.push(
                Issue::info(
                    node.clone(),
                    format!(
                        "bubbles of {} are close to {}, the size at which Tomiyama's lift turns over (in a pipe with upflow it pushes smaller bubbles towards the wall, larger ones towards the middle): where they gather follows the diameter you set more than anything else",
                        written(d_mm, "mm", short),
                        written(dr * 1e3, "mm", short)
                    ),
                )
                .rule("bp.eulerian.lift_reversal"),
            ),
            LiftModel::Constant { coefficient } if (ratio < 1.0 - LIFT_REVERSAL_BAND && coefficient < 0.0) || (ratio > 1.0 + LIFT_REVERSAL_BAND && coefficient > 0.0) => v.push(
                Issue::warning(
                    node.clone(),
                    format!(
                        "a lift coefficient of {} for bubbles of {}: measured bubbles of this size take a {} one (it changes sign at about {}), so the lift pushes them the wrong way across the flow",
                        short(coefficient),
                        written(d_mm, "mm", short),
                        if ratio < 1.0 { "positive" } else { "negative" },
                        written(dr * 1e3, "mm", short)
                    ),
                )
                .rule("bp.eulerian.lift_reversal")
                .fix("Use Tomiyama's lift", "eulerian.interaction", interaction(&|x| x.lift.set(LiftModel::Tomiyama))),
            ),
            _ => {}
        }
    }
    // turbulent eddies spread the dispersed phase
    if e.turbulent && it.turbulent_dispersion.value == TurbulentDispersion::None {
        v.push(
            Issue::warning(
                node.clone(),
                format!("the continuous phase is turbulent but the {what} feel no turbulent dispersion: its eddies do not spread them, so a plume stays as narrow as its source and the {what} gather in streaks"),
            )
            .rule("bp.eulerian.turbulent_dispersion")
            .fix("Use Burns et al.'s turbulent dispersion", "eulerian.interaction", interaction(&|x| x.turbulent_dispersion.set(TurbulentDispersion::burns()))),
        );
    }
    // small bubbles that the lift drives to the walls
    let to_walls = match it.lift.value {
        LiftModel::Tomiyama => e.lift_reversal.is_none_or(|dr| phase.diameter < dr),
        LiftModel::Constant { coefficient } => coefficient > 0.0,
        LiftModel::None => false,
    };
    if e.bubbles && e.no_slip_walls && to_walls && it.wall_lubrication.value == WallLubrication::None {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "where the liquid rises, the lift drives bubbles of {} towards the walls, and no wall lubrication keeps them off: they pile up in the cells next to the wall instead of a short distance from it",
                    written(d_mm, "mm", short)
                ),
            )
            .rule("bp.eulerian.wall_lubrication")
            .fix("Use Antal's wall lubrication", "eulerian.interaction", interaction(&|x| x.wall_lubrication.set(WallLubrication::antal()))),
        );
    }
    // the liquid a bubble drags along is most of its inertia
    if e.bubbles && it.virtual_mass.value <= 0.0 {
        v.push(
            Issue::warning(
                node.clone(),
                "bubbles without virtual mass: a bubble is about a thousand times lighter than the liquid it pushes aside, and the liquid it drags along (half its volume for a sphere) is nearly all of its inertia",
            )
            .rule("bp.eulerian.virtual_mass")
            .fix(format!("Use C_vm = {VIRTUAL_MASS}"), "eulerian.interaction", interaction(&|x| x.virtual_mass.set(VIRTUAL_MASS))),
        );
    }
    // bubbles stir a turbulent liquid
    if e.bubbles && e.turbulent && e.model.bubble_induced_turbulence.value == BubbleInducedTurbulence::None {
        let mut m = e.model.clone();
        m.bubble_induced_turbulence.set(BubbleInducedTurbulence::sato());
        v.push(
            Issue::info(
                node.clone(),
                "rising bubbles stir the liquid beyond the turbulence its shear makes, and no bubble-induced turbulence is on: the liquid's eddy viscosity in a bubble column comes out too low and its circulation too strong",
            )
            .rule("bp.eulerian.bubble_induced_turbulence")
            .fix("Use Sato's bubble-induced turbulence", "eulerian.set", json!({"physics": e.physics, "eulerian": m})),
        );
    }
    // dispersed flow: bubbles below slug flow, grains below a packed bed
    let limit = if e.bubbles { BUBBLY_LIMIT } else { DENSE_LIMIT };
    if let Some((place, x)) = e.fractions.iter().filter(|(_, x)| *x >= limit).max_by(|a, b| a.1.total_cmp(&b.1)) {
        let text = if e.bubbles {
            format!(
                "{place} has a gas fraction of {}: above about {BUBBLY_LIMIT} bubbles crowd into slugs and churn, which one size of separate bubbles does not describe",
                short(*x)
            )
        } else {
            format!(
                "{place} has a volume fraction of {}: from about {DENSE_LIMIT} the {what} touch each other, and a bed carries its weight through contacts the model leaves out (it only holds the {what} below the packing limit)",
                short(*x)
            )
        };
        v.push(Issue::warning(node.clone(), text).rule("bp.eulerian.fraction_range"));
    }
    if phase.packing_limit.value > RANDOM_CLOSE_PACKING && what == "particles" {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "the packing limit is {}, above the {RANDOM_CLOSE_PACKING} at which equal spheres pack at random: the particles can crowd closer than grains can",
                    short(phase.packing_limit.value)
                ),
            )
            .rule("bp.eulerian.fraction_range")
            .fix(format!("Use {PACKING_LIMIT}"), "eulerian.phase", {
                let mut p = phase.clone();
                p.packing_limit.set(PACKING_LIMIT);
                json!({"physics": e.physics, "phase": p})
            }),
        );
    }
    // the averages need many bubbles in a cell
    if let Some(h) = e.cell.filter(|h| h.is_finite() && *h > 0.0 && phase.diameter > *h) {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "the {what} of {} are larger than the cells ({}): the two-fluid model averages over many {what} in a cell, and in cells smaller than one the volume fraction and the forces between the phases lose their meaning; use cells a few diameters across, or the volume of fluid to resolve large bubbles",
                    written(d_mm, "mm", short),
                    written(h * 1e3, "mm", short)
                ),
            )
            .rule("bp.eulerian.bubbles_and_cells"),
        );
    }
    // the right model for particles: how fast they follow the flow (Stokes number)
    if let (false, Some(s), Some((u, l))) = (e.bubbles, &e.single, e.flow) {
        let flow_time = l / u;
        let st = s.relaxation_time / flow_time;
        let text = || {
            format!(
                "the {what} of {} take about {} s to follow a change of the flow, which changes over about {} s ({} at {}): a Stokes number of about {}",
                written(d_mm, "mm", short),
                short(s.relaxation_time),
                short(flow_time),
                written(l, "m", short),
                written(u, "m/s", short),
                short(st)
            )
        };
        if st.is_finite() && st < MIXTURE_STOKES {
            v.push(
                Issue::info(
                    node.clone(),
                    format!("{}. Their slip settles at once, as the mixture model assumes: it gives the same with one momentum equation instead of two", text()),
                )
                .rule("bp.eulerian.mixture_would_do"),
            );
        } else if st.is_finite() && st > CROSSING_STOKES && e.in_gas {
            v.push(
                Issue::info(
                    node,
                    format!("{}. Such {what} keep their own way through the gas and cross each other's paths, which one velocity per cell cannot describe: track them as Lagrangian particles", text()),
                )
                .rule("bp.eulerian.crossing_trajectories"),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::RULES;
    use fluidcraft_case::eulerian::{DispersedPhase, Eulerian};

    /// 3 mm air bubbles in a turbulent water column with walls, as the api builds them.
    fn column() -> EulerianFacts {
        EulerianFacts {
            physics: "Water".into(),
            model: Eulerian::air_bubbles(),
            what: "bubbles".into(),
            bubbles: true,
            in_gas: false,
            turbulent: true,
            single: Some(SingleParticle { terminal: 0.23, reynolds: 690.0, eotvos: 1.2, relaxation_time: 0.02 }),
            lift_reversal: Some(5.8e-3),
            flow: Some((0.23, 1.0)),
            fractions: vec![("start region 1".into(), 0.02)],
            no_slip_walls: true,
            cell: Some(0.01),
            ignored_by: None,
            head: None,
            reference_pressure: 0.0,
        }
    }

    fn found(e: EulerianFacts, solver: SolverKind) -> Vec<Issue> {
        let f = Facts { solver, eulerian: Some(e), ..Default::default() };
        let mut v = vec![];
        rules(&f, &mut v);
        for i in &v {
            assert!(RULES.iter().any(|r| r.id == i.rule), "{} is not in the catalog", i.rule);
        }
        v
    }

    fn ids(v: &[Issue]) -> Vec<&str> {
        v.iter().map(|i| i.rule.as_str()).collect()
    }

    #[test]
    fn a_bubble_column_with_the_automatic_models_is_quiet() {
        let mut e = column();
        // the automatic models as the case refreshes them: Sato's turbulence for bubbles in a turbulent liquid
        e.model.bubble_induced_turbulence.value = BubbleInducedTurbulence::sato();
        let phase = &mut e.model.phases[0];
        phase.interaction = Interaction::auto(fluidcraft_case::eulerian::PairKind::BubblesInLiquid, true);
        assert!(found(e, SolverKind::Fv).is_empty());
    }

    #[test]
    fn a_solver_without_the_model_is_told_first() {
        let v = found(EulerianFacts { ignored_by: Some("the density-based solver".into()), ..column() }, SolverKind::Fv);
        assert_eq!(ids(&v), ["bp.eulerian.solver"]);
        assert_eq!(v[0].fix.as_ref().unwrap().command, "solver.set");
        // the lattice Boltzmann solver does not start at all, which the check of the case says
        assert!(found(column(), SolverKind::Lbm).is_empty());
    }

    #[test]
    fn forces_left_out_are_found_with_fixes() {
        let mut e = column();
        let it = &mut e.model.phases[0].interaction;
        it.drag.set(DragLaw::SchillerNaumann);
        it.turbulent_dispersion.set(TurbulentDispersion::None);
        it.wall_lubrication.set(WallLubrication::None);
        it.virtual_mass.set(0.0);
        it.lift.set(LiftModel::Tomiyama);
        e.model.bubble_induced_turbulence.set(BubbleInducedTurbulence::None);
        let v = found(e, SolverKind::Fv);
        let got = ids(&v);
        for id in
            ["bp.eulerian.deformed_drag", "bp.eulerian.turbulent_dispersion", "bp.eulerian.wall_lubrication", "bp.eulerian.virtual_mass", "bp.eulerian.bubble_induced_turbulence"]
        {
            assert!(got.contains(&id), "{id} missing from {got:?}");
        }
        // each fix puts its force back
        let fix = |id: &str| v.iter().find(|i| i.rule == id).unwrap().fix.clone().unwrap();
        let drag = fix("bp.eulerian.deformed_drag");
        assert_eq!(drag.command, "eulerian.interaction");
        let x: Interaction = serde_json::from_value(drag.params["interaction"].clone()).unwrap();
        assert!(matches!(x.drag.value, DragLaw::Tomiyama { .. }));
        let x: Interaction = serde_json::from_value(fix("bp.eulerian.virtual_mass").params["interaction"].clone()).unwrap();
        assert_eq!(x.virtual_mass.value, VIRTUAL_MASS);
        let m: Eulerian = serde_json::from_value(fix("bp.eulerian.bubble_induced_turbulence").params["eulerian"].clone()).unwrap();
        assert_eq!(m.bubble_induced_turbulence.value, BubbleInducedTurbulence::sato());
    }

    #[test]
    fn the_lift_turns_over_near_six_millimetres() {
        let mut e = column();
        e.model.phases[0].diameter = 5.5e-3;
        e.model.phases[0].interaction.lift.set(LiftModel::Tomiyama);
        assert!(ids(&found(e.clone(), SolverKind::Fv)).contains(&"bp.eulerian.lift_reversal"));
        // a constant of the wrong sign for large bubbles
        e.model.phases[0].diameter = 8e-3;
        e.model.phases[0].interaction.lift.set(LiftModel::Constant { coefficient: 0.288 });
        let v = found(e.clone(), SolverKind::Fv);
        let i = v.iter().find(|i| i.rule == "bp.eulerian.lift_reversal").unwrap();
        assert!(i.message.contains("negative"), "{}", i.message);
        // and the right sign is fine
        e.model.phases[0].interaction.lift.set(LiftModel::Constant { coefficient: -0.2 });
        assert!(!ids(&found(e, SolverKind::Fv)).contains(&"bp.eulerian.lift_reversal"));
    }

    #[test]
    fn crowds_large_bubbles_and_the_choice_of_model() {
        let mut e = column();
        e.fractions.push(("inlet \"Sparger\"".into(), 1.0));
        e.cell = Some(2e-3);
        let got = found(e, SolverKind::Fv);
        assert!(ids(&got).contains(&"bp.eulerian.fraction_range") && ids(&got).contains(&"bp.eulerian.bubbles_and_cells"), "{:?}", ids(&got));
        // fine sand in water follows the flow at once: the mixture model would do
        let mut sand = column();
        sand.model = Eulerian::sand();
        (sand.what, sand.bubbles, sand.lift_reversal) = ("particles".into(), false, None);
        sand.single = Some(SingleParticle { terminal: 0.02, reynolds: 4.0, eotvos: 0.0, relaxation_time: 5e-3 });
        sand.flow = Some((0.5, 2.0));
        assert!(ids(&found(sand.clone(), SolverKind::Fv)).contains(&"bp.eulerian.mixture_would_do"));
        // heavy drops in air cross each other's paths
        let mut drops = sand;
        drops.model = Eulerian::with(DispersedPhase::new("Water", fluidcraft_case::mixture::Dispersed::Material { material: "Water".into() }, 1e-3));
        (drops.what, drops.in_gas) = ("drops".into(), true);
        drops.single = Some(SingleParticle { terminal: 4.0, reynolds: 260.0, eotvos: 0.13, relaxation_time: 0.4 });
        drops.flow = Some((1.0, 0.02));
        assert!(ids(&found(drops, SolverKind::Fv)).contains(&"bp.eulerian.crossing_trajectories"));
    }
}
