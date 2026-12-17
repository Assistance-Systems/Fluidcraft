// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for mooring lines and spring couplings of a body (`bp.mooring.*`): a solver that
//! leaves them out, the time step against the period of the body on its lines, the tension
//! against the breaking load with the safety factors of DNV-OS-E301, lines that go slack and
//! snap taut again, and quasi-static lines on a fairlead that moves fast. The command layer
//! fills [`MooringFacts`] from the case (the lines at the start, without a run) and from the
//! latest run's `mooring.csv`.

use crate::{Facts, SolverKind};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// DNV-OS-E301 (2013), Ch. 2 Sec. 2, ULS: the partial safety factor on the tension of a
/// quasi-static analysis, consequence class 1 and 2 (as reproduced in Bergdahl & Kofoed 2015,
/// DCE Technical Report 172, table 2-1).
pub const GAMMA_QUASI_STATIC: [f64; 2] = [1.70, 2.50];
/// The characteristic strength as a share of the minimum breaking strength, when the breaking
/// strength of the component has no statistics of its own (ibid., eq. 2-2).
pub const STRENGTH_SHARE: f64 = 0.95;
/// Time steps per period that keep the trapezoidal rule's period error under 1 %: it lengthens
/// a period by about (ω Δt)²/12 (Hughes 1987, ch. 9), 0.8 % at 20 steps.
pub const STEPS_PER_PERIOD: f64 = 20.0;
/// The share of gravity a fairlead may accelerate at before the line's own inertia, which a
/// quasi-static line leaves out, is a tenth of the weight that shapes it.
pub const QUASI_STATIC_ACCELERATION: f64 = 0.1;

/// A body's mooring lines, as the `bp.mooring.*` rules see them.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MooringFacts {
    /// The body (tree node `bodies/<body>`).
    pub body: String,
    /// The physics the body moves in (for the time step), when there is one.
    pub physics: Option<String>,
    pub lines: Vec<MooringLineFacts>,
    /// The shortest period of the body's mass on its lines alone, s, and its axis ("x", "y" or
    /// "z"); None when the lines hold it in no direction.
    pub period: Option<(f64, String)>,
    /// Waves on the free surface the body floats in.
    pub waves: bool,
    /// The latest run of this setup, when it recorded the lines.
    pub run: Option<MooringRunFacts>,
}

/// One line.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MooringLineFacts {
    pub name: String,
    /// "catenary", "spring" or "taut": the case's line type.
    pub kind: String,
    /// Minimum breaking load, N.
    pub mbl: Option<f64>,
    /// Tension with the body where it starts, at rest, N.
    pub pretension: f64,
    /// From the latest run: the largest and the mean tension, N.
    pub max_tension: Option<f64>,
    pub mean_tension: Option<f64>,
    /// Time steps of the run, and those in which the line was slack or (a catenary) pulled
    /// straight; times it took up its load again after being slack.
    pub steps: usize,
    pub slack_steps: usize,
    pub taut_steps: usize,
    pub reengaged: usize,
    /// The largest acceleration of its fairlead in the run, m/s².
    pub fairlead_acceleration: Option<f64>,
    /// A dynamic (lumped-mass) line's settings, for the `bp.mooring.dynamic_*` rules.
    pub dynamic: Option<crate::DynamicLineFacts>,
}

/// What the latest run says about the time steps.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MooringRunFacts {
    /// Recorded time steps.
    pub steps: usize,
    /// The largest time step, s.
    pub max_dt: f64,
    /// The size of gravity in the run, m/s².
    pub gravity: f64,
}

fn short(x: f64) -> String {
    if x.abs() >= 0.1 {
        format!("{x:.2}")
    } else {
        format!("{x:.2e}")
    }
}

/// A force in N, kN or MN.
fn force(n: f64) -> String {
    match n.abs() {
        a if a >= 1e6 => format!("{:.3} MN", n / 1e6),
        a if a >= 1e3 => format!("{:.2} kN", n / 1e3),
        _ => format!("{n:.1} N"),
    }
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    for m in f.mooring.iter().filter(|m| !m.lines.is_empty()) {
        let node = NodePath::new(&["bodies", &m.body]);
        if f.solver == SolverKind::Lbm {
            v.push(
                Issue::warning(node, format!("the lattice Boltzmann solver does not move bodies: the mooring lines of \"{}\" are left out of its run; a free-surface run on the finite-volume solver moves the body on its lines", m.body))
                    .rule("bp.mooring.solver")
                    .fix("Use the finite-volume method, transient", "solver.set", json!({"method": {"method": "fv_rans", "time": "transient", "turbulence": "k_omega_sst"}})),
            );
            continue;
        }
        time_step(f, m, &node, v);
        for l in &m.lines {
            let ln = NodePath::new(&["bodies", &m.body, "mooring", &l.name]);
            breaking_load(l, &ln, v);
            snap(l, &ln, v);
            quasi_static(m, l, &ln, v);
        }
    }
}

/// The time step against the shortest period of the body on its lines.
fn time_step(f: &Facts, m: &MooringFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some((period, axis)) = m.period.as_ref().filter(|p| p.0 > 0.0 && p.0.is_finite()) else { return };
    let (dt, how) = match (f.time.user_dt, m.run.as_ref().filter(|r| r.steps > 0 && r.max_dt > 0.0)) {
        (Some(dt), _) => (dt, "the time step"),
        (None, Some(r)) => (r.max_dt, "the latest run's largest time step"),
        _ => return,
    };
    let steps = period / dt;
    if steps >= STEPS_PER_PERIOD {
        return;
    }
    let better = period / (2.0 * STEPS_PER_PERIOD);
    let mut i = Issue::warning(
        node.clone(),
        format!(
            "{how}, {} s, resolves the {} s period of \"{}\" on its mooring lines (along {axis}, its mass on the lines alone) with only {steps:.0} steps; at least {STEPS_PER_PERIOD:.0} keep the error of that period under 1 %",
            short(dt),
            short(*period),
            m.body
        ),
    )
    .rule("bp.mooring.time_step");
    if let Some(p) = &m.physics {
        i = i.fix(
            format!("Use {} s ({} steps per period)", short(better), 2.0 * STEPS_PER_PERIOD),
            "value.set",
            json!({"node": format!("physics/{p}"), "field": "time_step", "value": better}),
        );
    }
    v.push(i);
}

/// The largest tension (the run's, else the pretension) against the minimum breaking load with
/// DNV-OS-E301's safety factors for a quasi-static analysis.
fn breaking_load(l: &MooringLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(mbl) = l.mbl.filter(|b| *b > 0.0) else { return };
    // a dynamic line's run is judged with the dynamic analysis's factors (`bp.mooring.dynamic_mbl`)
    if l.dynamic.is_some() && l.max_tension.is_some() && l.mean_tension.is_some() {
        return;
    }
    let (t, what) = match l.max_tension {
        Some(t) => (t, "its largest tension in the latest run"),
        None => (l.pretension, "its pretension"),
    };
    if !(t.is_finite() && t > 0.0) {
        return;
    }
    let capacity = STRENGTH_SHARE * mbl;
    let u = GAMMA_QUASI_STATIC.map(|g| g * t / capacity);
    let base = format!(
        "mooring line \"{}\": {what} is {} against a breaking load of {}; with DNV-OS-E301's safety factor for a quasi-static analysis that uses {:.0} % of its strength (0.95 × MBL) in consequence class 1",
        l.name,
        force(t),
        force(mbl),
        100.0 * u[0]
    );
    let run_note = if l.max_tension.is_some() { "; a short CFD run's largest tension is not yet the extreme of a design storm" } else { "" };
    if u[0] > 1.0 {
        v.push(Issue::warning(node.clone(), format!("{base}, more than it has{run_note}")).rule("bp.mooring.mbl").hint("use a stronger line, more lines, or less pretension"));
    } else if u[1] > 1.0 {
        v.push(
            Issue::info(
                node.clone(),
                format!("{base} and {:.0} % in class 2 (where a failure could cost lives or sink the unit): enough for class 1 only{run_note}", 100.0 * u[1]),
            )
            .rule("bp.mooring.mbl"),
        );
    }
}

/// A line that went slack and took up its load again, or a catenary pulled straight.
fn snap(l: &MooringLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if l.steps == 0 {
        return;
    }
    let pct = |n: usize| 100.0 * n as f64 / l.steps as f64;
    if l.reengaged > 0 {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "mooring line \"{}\" went slack in {:.0} % of the latest run's time steps and took up its load again {} time{}: each time it snaps taut its tension can peak far above what a quasi-static line gives (snap loads)",
                    l.name,
                    pct(l.slack_steps),
                    l.reengaged,
                    if l.reengaged == 1 { "" } else { "s" }
                ),
            )
            .rule("bp.mooring.snap")
            .hint("more pretension or a heavier line keeps it from going slack; the peak tensions need a dynamic line model"),
        );
    } else if l.taut_steps > 0 && l.kind == "catenary" {
        v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "catenary line \"{}\" was pulled straight in {:.0} % of the latest run's time steps: no part of it hung any more, so its tension rose with the stretch of the steel alone and the catenary's give was gone; such a line snaps from slack to taut in waves",
                    l.name,
                    pct(l.taut_steps)
                ),
            )
            .rule("bp.mooring.snap")
            .hint("lengthen the line, or model it as a taut line if it is meant to be one"),
        );
    }
}

/// A quasi-static catenary on a fairlead that accelerates fast, or in waves.
fn quasi_static(m: &MooringFacts, l: &MooringLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if l.kind != "catenary" {
        return;
    }
    let g = m.run.as_ref().map_or(9.80665, |r| r.gravity).max(1e-9);
    match l.fairlead_acceleration {
        Some(a) if a > QUASI_STATIC_ACCELERATION * g => v.push(
            Issue::warning(
                node.clone(),
                format!(
                    "the fairlead of catenary line \"{}\" accelerated at up to {} m/s² in the latest run, {:.0} % of gravity: the line's own inertia and the water's drag on it then change its shape and tension, which the quasi-static catenary leaves out; its peak tensions need a dynamic (lumped-mass) line model",
                    l.name,
                    short(a),
                    100.0 * a / g
                ),
            )
            .rule("bp.mooring.quasi_static")
            .fix("Make it a dynamic line", "body.mooring_make_dynamic", json!({"body": m.body, "line": l.name})),
        ),
        None if m.waves && m.run.is_none() => v.push(
            Issue::info(
                node.clone(),
                format!("catenary line \"{}\" is quasi-static: in waves it gives the mean and slowly varying tension well, but leaves out the line's inertia and drag, which raise the peak tensions at the wave period", l.name),
            )
            .rule("bp.mooring.quasi_static")
            .fix("Make it a dynamic line", "body.mooring_make_dynamic", json!({"body": m.body, "line": l.name})),
        ),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, Physics, TimeFacts};
    use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};

    fn moored(lines: Vec<MooringLineFacts>) -> Facts {
        Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics {
                name: "Sea".into(),
                time: Time::Transient,
                turbulence: Turbulence::Laminar,
                wall_treatment: WallTreatment::AllYPlus,
                free_surface: true,
                moving_body: true,
            }),
            mooring: vec![MooringFacts { body: "Buoy".into(), physics: Some("Sea".into()), lines, period: Some((8.0, "x".into())), waves: false, run: None }],
            ..Default::default()
        }
    }

    fn chain(name: &str) -> MooringLineFacts {
        MooringLineFacts { name: name.into(), kind: "catenary".into(), mbl: Some(6.0e6), pretension: 1.0e6, ..Default::default() }
    }

    fn rules_of(f: &Facts) -> Vec<String> {
        advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.mooring")).collect()
    }

    #[test]
    fn a_sound_mooring_raises_nothing_and_lbm_leaves_it_out() {
        let mut f = moored(vec![chain("L1")]);
        f.time = TimeFacts { user_dt: Some(0.01), ..Default::default() };
        assert!(rules_of(&f).is_empty(), "{:?}", rules_of(&f));
        f.solver = SolverKind::Lbm;
        let v = advise(&f);
        let i = v.iter().find(|i| i.rule == "bp.mooring.solver").expect("LBM leaves the lines out");
        assert_eq!(i.fix.as_ref().unwrap().command, "solver.set");
        assert_eq!(rules_of(&f), ["bp.mooring.solver"], "nothing else on a run that leaves the lines out");
    }

    #[test]
    fn time_step_against_the_period_on_the_lines() {
        let mut f = moored(vec![chain("L1")]);
        // 8 s on 0.5 s steps: 16 steps
        f.time.user_dt = Some(0.5);
        let v = advise(&f);
        let i = v.iter().find(|i| i.rule == "bp.mooring.time_step").expect("too few steps");
        assert!(i.message.contains("16 steps"), "{}", i.message);
        assert_eq!(i.fix.as_ref().unwrap().params["value"], 0.2);
        // the automatic step of the latest run counts when none is set
        f.time.user_dt = None;
        assert!(rules_of(&f).is_empty(), "no time step known before a run");
        f.mooring[0].run = Some(MooringRunFacts { steps: 100, max_dt: 0.1, gravity: 9.81 });
        assert!(rules_of(&f).is_empty(), "80 steps per period");
    }

    #[test]
    fn tension_against_the_breaking_load_with_dnv_factors() {
        // pretension 1 MN of a 6 MN line: 1.7 × 1 / (0.95 × 6) = 30 %: fine
        let mut f = moored(vec![chain("L1")]);
        assert!(rules_of(&f).is_empty());
        // 2.5 MN in the run: 75 % in class 1, 110 % in class 2: information
        f.mooring[0].lines[0].max_tension = Some(2.5e6);
        let v = advise(&f);
        let i = v.iter().find(|i| i.rule == "bp.mooring.mbl").expect("class 2 fails");
        assert_eq!(i.severity, fluidcraft_case::Severity::Info);
        assert!(i.message.contains("75 %") && i.message.contains("110 %"), "{}", i.message);
        // 3.5 MN: 104 % in class 1: a warning
        f.mooring[0].lines[0].max_tension = Some(3.5e6);
        let v = advise(&f);
        let i = v.iter().find(|i| i.rule == "bp.mooring.mbl").unwrap();
        assert_eq!(i.severity, fluidcraft_case::Severity::Warning);
        assert!(i.message.contains("104 %"), "{}", i.message);
    }

    #[test]
    fn slack_lines_snap_and_fast_fairleads_need_a_dynamic_line() {
        let mut f = moored(vec![chain("L1"), chain("L2"), chain("L3")]);
        f.mooring[0].run = Some(MooringRunFacts { steps: 200, max_dt: 0.01, gravity: 9.81 });
        f.mooring[0].lines[0] = MooringLineFacts { steps: 200, slack_steps: 30, reengaged: 3, ..chain("L1") };
        f.mooring[0].lines[1] = MooringLineFacts { steps: 200, taut_steps: 10, ..chain("L2") };
        f.mooring[0].lines[2] = MooringLineFacts { steps: 200, fairlead_acceleration: Some(2.0), ..chain("L3") };
        let v = advise(&f);
        let at = |r: &str| v.iter().filter(|i| i.rule == r).map(|i| i.node.to_string()).collect::<Vec<_>>();
        assert_eq!(at("bp.mooring.snap"), ["bodies/Buoy/mooring/L1", "bodies/Buoy/mooring/L2"]);
        assert_eq!(at("bp.mooring.quasi_static"), ["bodies/Buoy/mooring/L3"]);
        assert!(v.iter().any(|i| i.message.contains("15 %") && i.message.contains("3 times")));
        // in waves before a run: a word on what a quasi-static line leaves out
        let mut w = moored(vec![chain("L1")]);
        w.mooring[0].waves = true;
        assert_eq!(rules_of(&w), ["bp.mooring.quasi_static"]);
        // springs are no catenaries
        w.mooring[0].lines[0].kind = "spring".into();
        assert!(rules_of(&w).is_empty());
        for i in advise(&f) {
            assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
    }
}
