// SPDX-License-Identifier: AGPL-3.0-or-later
//! Advice on the mixture (drift-flux) model: whether the particles or bubbles follow the flow
//! closely enough for it (Stokes number), volume fractions beyond dispersed flow, the drag of
//! bubbles that are no longer round, a way out for rising bubbles, transient runs for bubble
//! plumes, gravity, and solvers that do not carry the model. The catalog entries are in
//! `rules.rs` (`bp.mixture.*`).

use crate::{Facts, SolverKind};
use fluidcraft_case::mixture::{Mixture, SlipLaw, PACKING_LIMIT};
use fluidcraft_case::units::written;
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The mixture model of the physics the flow is in, as the advisor sees it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MixtureFacts {
    /// Physics name (tree node `physics/<name>/mixture`).
    pub physics: String,
    /// The mixture as set, for fixes that change one of its settings (`mixture.set`).
    pub mixture: Mixture,
    /// The dispersed phase is lighter than the fluid: bubbles or drops that rise.
    pub rises: bool,
    /// Gravity's magnitude, m/s² (None: gravity off).
    pub g: Option<f64>,
    pub transient: bool,
    /// One bubble or particle alone in the still fluid under gravity (None: gravity off, or a
    /// phase the case check says is missing).
    pub single: Option<SingleParticle>,
    /// The flow's speed (m/s) and size (m) for its time scale: the fastest inlet, or the
    /// terminal velocity when that is faster (a plume the bubbles drive themselves), and the
    /// part's largest size. None when they are not known.
    pub flow: Option<(f64, f64)>,
    /// The volume fractions set, as (where, fraction): the starting value, the start regions
    /// and the inlets.
    pub fractions: Vec<(String, f64)>,
    /// The dispersed phase keeps coming in: an injection, or an inlet with a fraction above 0.
    pub fed: bool,
    /// The boundaries the dispersed phase can leave by: outlets and degassing boundaries.
    pub exits: Vec<String>,
    /// A wall or symmetry plane named like the water surface or the top, as (region, boundary),
    /// to offer degassing on.
    pub surface: Option<(String, String)>,
    /// The solver of the case when it does not carry the mixture model ("the lattice Boltzmann
    /// solver"); None when the model runs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ignored_by: Option<String>,
}

/// One bubble or particle alone in the still fluid under gravity.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SingleParticle {
    /// Its terminal velocity, m/s.
    pub terminal: f64,
    /// Its Reynolds number ρ_c u_t d / μ_c at that velocity.
    pub reynolds: f64,
    /// Its Eötvös number g Δρ d² / σ (0 for solid particles).
    pub eotvos: f64,
    /// The time it takes to reach its terminal velocity, s.
    pub relaxation_time: f64,
}

/// Above this Stokes number the particles lag the flow: the local equilibrium of the slip does
/// not hold (Manninen et al. 1996).
pub const STOKES_LIMIT: f64 = 1.0;

/// From this Stokes number on the lag is worth a hint.
pub const STOKES_HINT: f64 = 0.1;

/// Bubbles crowd into slugs and churn above about this gas fraction (Mishima & Ishii 1984:
/// the bubbly-to-slug transition at α ≈ 0.3).
pub const BUBBLY_LIMIT: f64 = 0.3;

/// Grains touch each other from about this fraction on: a bed, not a suspension.
pub const DENSE_LIMIT: f64 = 0.6;

/// Random close packing of equal spheres (Scott & Kilgour 1969): no packing limit above it.
pub const RANDOM_CLOSE_PACKING: f64 = 0.64;

/// Above this Eötvös number a bubble or drop is no longer round (Clift, Grace & Weber 1978).
pub const ROUND_EOTVOS: f64 = 1.0;

fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e4 || x.abs() < 1e-2) {
        format!("{x:.1e}")
    } else if x.abs() >= 10.0 {
        format!("{x:.0}")
    } else {
        format!("{}", (x * 100.0).round() / 100.0)
    }
}

/// Every finding on the mixture model.
pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    let Some(m) = &f.mixture else { return };
    let node = NodePath::new(&["physics", &m.physics, "mixture"]);
    let time = if m.transient { "transient" } else { "steady" };
    if let Some(solver) = m.ignored_by.as_ref().or((f.solver == SolverKind::Lbm).then_some(&String::new())) {
        let who = if solver.is_empty() { "the lattice Boltzmann solver" } else { solver.as_str() };
        v.push(
            Issue::warning(node, format!("{who} does not carry the mixture model: the run computes the fluid alone, without the dispersed phase")).rule("bp.mixture.solver").fix(
                "Use the finite-volume method",
                "solver.set",
                json!({"method": {"method": "fv_rans", "time": time}}),
            ),
        );
        return;
    }
    let set = |change: &dyn Fn(&mut Mixture)| {
        let mut x = m.mixture.clone();
        change(&mut x);
        json!({"physics": m.physics, "mixture": x})
    };
    let what = if m.mixture.dispersed.is_gas() {
        "bubbles"
    } else if m.mixture.dispersed.is_fluid() {
        "drops"
    } else {
        "particles"
    };
    let d_mm = m.mixture.diameter * 1e3;
    // the particles follow the flow: relaxation time against the flow's time scale
    if let (Some(s), Some((u, l))) = (&m.single, m.flow) {
        let flow_time = l / u;
        let st = s.relaxation_time / flow_time;
        if st.is_finite() && st > STOKES_HINT {
            let text = format!(
                "the {what} of {} take about {} s to follow a change of the flow; the flow changes over about {} s ({} at {}): a Stokes number of about {}",
                written(d_mm, "mm", short),
                short(s.relaxation_time),
                short(flow_time),
                written(l, "m", short),
                written(u, "m/s", short),
                short(st)
            );
            if st > STOKES_LIMIT {
                v.push(
                    Issue::warning(
                        node.clone(),
                        format!("{text}. The mixture model needs it well below 1: these {what} lag the flow and cross its streamlines; track them as Lagrangian particles instead"),
                    )
                    .rule("bp.mixture.stokes_number"),
                );
            } else {
                v.push(
                    Issue::info(node.clone(), format!("{text}: the slip lags the flow's changes a little; the mixture model takes it as settled at once"))
                        .rule("bp.mixture.stokes_number"),
                );
            }
        }
    }
    // dispersed flow: bubbles below slug flow, grains below a packed bed
    let limit = if m.rises && m.mixture.dispersed.is_gas() { BUBBLY_LIMIT } else { DENSE_LIMIT };
    if let Some((place, x)) = m.fractions.iter().filter(|(_, x)| *x >= limit).max_by(|a, b| a.1.total_cmp(&b.1)) {
        let text = if limit == BUBBLY_LIMIT {
            format!(
                "{place} has a gas fraction of {}: above about {BUBBLY_LIMIT} bubbles crowd into slugs and churn, which the mixture model of separate bubbles does not describe",
                short(*x)
            )
        } else {
            format!("{place} has a volume fraction of {}: from about {DENSE_LIMIT} the grains touch each other, and a bed carries its weight through contacts the mixture model leaves out", short(*x))
        };
        v.push(Issue::warning(node.clone(), text).rule("bp.mixture.fraction_range"));
    }
    if m.mixture.packing_limit > RANDOM_CLOSE_PACKING {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "the packing limit is {}, above the {RANDOM_CLOSE_PACKING} at which equal spheres pack at random: the dispersed phase can crowd closer than grains can",
                    short(m.mixture.packing_limit)
                ),
            )
            .rule("bp.mixture.fraction_range")
            .fix(format!("Use {PACKING_LIMIT}"), "mixture.set", set(&|x| x.packing_limit = PACKING_LIMIT)),
        );
    }
    // bubbles and drops that are no longer round
    if let Some(s) = m.single.filter(|s| m.mixture.dispersed.is_fluid() && m.mixture.drag == SlipLaw::SchillerNaumann && s.eotvos > ROUND_EOTVOS) {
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
            .rule("bp.mixture.distorted_bubbles")
            .fix("Use Ishii–Zuber drag", "mixture.set", set(&|x| x.drag = SlipLaw::IshiiZuber)),
        );
    }
    // rising bubbles need a way out at the top
    if m.rises && m.fed && m.exits.is_empty() {
        let mut i = Issue::warning(
            node.clone(),
            format!(
                "{what} keep coming in and rise, but no boundary lets them out: they gather under the top up to the packing limit; make the water surface a degassing boundary"
            ),
        )
        .rule("bp.mixture.degassing");
        if let Some((region, b)) = &m.surface {
            i = i.fix(format!("Degas at \"{b}\""), "boundary.dispersed", json!({"region": region, "name": b, "dispersed": {"type": "degassing"}}));
        }
        v.push(i);
    }
    // bubble plumes wander
    if m.rises && m.fed && !m.transient {
        v.push(
            Issue::warning(node.clone(), format!("a plume of rising {what} sways and wanders: a steady run does not settle on it; run it transient and average over time"))
                .rule("bp.mixture.transient_plume")
                .fix("Make the run transient", "physics.set", json!({"name": m.physics, "time": "transient"})),
        );
    }
    if m.g.is_none() {
        v.push(
            Issue::warning(node, format!("gravity is off: the {what} neither settle nor rise, and only the mixture's own acceleration moves them through the fluid"))
                .rule("bp.mixture.gravity_off")
                .fix("Switch gravity on", "physics.set", json!({"name": m.physics, "gravity": fluidcraft_case::setup::STANDARD_GRAVITY})),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Physics};
    use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};
    use fluidcraft_case::Severity;

    /// Air bubbles of 4 mm from an aerator in a 2 m tank, transient, with a degassing top.
    fn tank() -> Facts {
        let mut x = Mixture::air_bubbles();
        x.diameter = 0.004;
        x.drag = SlipLaw::IshiiZuber;
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Water".into(),
                time: Time::Transient,
                turbulence: Turbulence::KOmegaSst,
                wall_treatment: WallTreatment::AllYPlus,
                free_surface: false,
                moving_body: false,
            }),
            mixture: Some(MixtureFacts {
                physics: "Water".into(),
                mixture: x,
                rises: true,
                g: Some(9.81),
                transient: true,
                single: Some(SingleParticle { terminal: 0.23, reynolds: 900.0, eotvos: 2.2, relaxation_time: 0.012 }),
                flow: Some((0.23, 2.0)),
                fractions: vec![],
                fed: true,
                exits: vec!["Surface".into()],
                surface: Some(("Tank".into(), "Surface".into())),
                ignored_by: None,
            }),
            ..Default::default()
        }
    }

    fn mixture_rules(f: &Facts) -> Vec<String> {
        advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.mixture.")).collect()
    }

    fn found(f: &Facts, id: &str) -> Issue {
        advise(f).into_iter().find(|i| i.rule == id).unwrap_or_else(|| panic!("no {id}"))
    }

    fn with(change: impl Fn(&mut MixtureFacts)) -> Facts {
        let mut f = tank();
        change(f.mixture.as_mut().unwrap());
        f
    }

    #[test]
    fn a_well_set_bubble_plume_has_nothing_to_hear() {
        assert!(mixture_rules(&tank()).is_empty(), "{:?}", mixture_rules(&tank()));
    }

    #[test]
    fn particles_that_lag_the_flow_are_sent_to_lagrangian_tracking() {
        // 1 mm sand in air at 10 m/s round a 1 m body: τ ≈ 0.7 s against 0.1 s
        let f = with(|m| {
            m.single = Some(SingleParticle { terminal: 7.0, reynolds: 450.0, eotvos: 0.0, relaxation_time: 0.7 });
            m.flow = Some((10.0, 1.0));
        });
        let i = found(&f, "bp.mixture.stokes_number");
        assert_eq!(i.severity, Severity::Warning);
        assert!(i.message.contains("Stokes number of about 7") && i.message.contains("Lagrangian"), "{}", i.message);
        // a tenth to one: a hint; well below: nothing
        let f = with(|m| m.single.as_mut().unwrap().relaxation_time = 2.0);
        assert_eq!(found(&f, "bp.mixture.stokes_number").severity, Severity::Info);
        let f = with(|m| m.flow = None);
        assert!(mixture_rules(&f).is_empty());
    }

    #[test]
    fn fractions_beyond_dispersed_flow_are_out_of_range() {
        // bubbles above about 0.3 make slugs
        let f = with(|m| m.fractions = vec![("inlet \"Sparger\"".into(), 0.4)]);
        assert!(found(&f, "bp.mixture.fraction_range").message.contains("slugs"));
        // grains up to 0.6 are a suspension; from 0.6 a bed
        let sand = |x: f64| {
            with(|m| {
                m.mixture = Mixture::sand();
                m.rises = false;
                m.fed = false;
                m.fractions = vec![("start region 1".into(), x)];
            })
        };
        assert!(mixture_rules(&sand(0.4)).is_empty());
        assert!(found(&sand(0.61), "bp.mixture.fraction_range").message.contains("contacts"));
        // a packing limit above random close packing, with a fix back to 0.62
        let f = with(|m| m.mixture.packing_limit = 0.74);
        let fix = found(&f, "bp.mixture.fraction_range").fix.unwrap();
        assert_eq!((fix.command.as_str(), fix.params["mixture"]["packing_limit"].as_f64()), ("mixture.set", Some(PACKING_LIMIT)));
    }

    #[test]
    fn distorted_bubbles_need_their_own_drag() {
        let f = with(|m| m.mixture.drag = SlipLaw::SchillerNaumann);
        let i = found(&f, "bp.mixture.distorted_bubbles");
        assert_eq!(i.fix.unwrap().params["mixture"]["drag"]["type"], "ishii_zuber");
        // small round bubbles and solid grains are spheres
        let f = with(|m| {
            m.mixture.drag = SlipLaw::SchillerNaumann;
            m.single.as_mut().unwrap().eotvos = 0.3;
        });
        assert!(mixture_rules(&f).is_empty());
    }

    #[test]
    fn rising_bubbles_need_a_way_out_and_a_transient_run() {
        let f = with(|m| m.exits.clear());
        let fix = found(&f, "bp.mixture.degassing").fix.unwrap();
        assert_eq!((fix.command.as_str(), fix.params["name"].as_str(), fix.params["dispersed"]["type"].as_str()), ("boundary.dispersed", Some("Surface"), Some("degassing")));
        // nothing comes in: bubbles left in a closed box rise and stay, which is no mistake
        let f = with(|m| {
            m.exits.clear();
            m.fed = false;
        });
        assert!(mixture_rules(&f).is_empty());
        let f = with(|m| m.transient = false);
        assert_eq!(found(&f, "bp.mixture.transient_plume").fix.unwrap().params["time"], "transient");
        // settling sand fed in a steady run is fine
        let f = with(|m| {
            m.mixture = Mixture::sand();
            m.rises = false;
            m.transient = false;
            m.exits.clear();
        });
        assert!(mixture_rules(&f).is_empty());
    }

    #[test]
    fn gravity_and_the_solver() {
        let f = with(|m| m.g = None);
        assert_eq!(found(&f, "bp.mixture.gravity_off").fix.unwrap().command, "physics.set");
        let mut f = tank();
        f.solver = SolverKind::Lbm;
        assert_eq!(mixture_rules(&f), ["bp.mixture.solver"]);
        let f = with(|m| m.ignored_by = Some("the density-based solver".into()));
        assert!(found(&f, "bp.mixture.solver").message.starts_with("the density-based solver"));
        // every finding is in the catalog
        for f in [with(|m| m.exits.clear()), with(|m| m.transient = false), with(|m| m.mixture.drag = SlipLaw::SchillerNaumann), f] {
            for i in advise(&f) {
                assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
            }
        }
    }
}
