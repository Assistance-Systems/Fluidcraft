// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rules for dynamic (lumped-mass) mooring lines (`bp.mooring.dynamic_*`): the number of
//! segments, a line without drag, segments too long for the waves the line carries, and the
//! largest tension of a run against the breaking load with DNV-OS-E301's safety factors for a
//! dynamic analysis. The command layer fills [`DynamicLineFacts`] from the case and the latest
//! run's `mooring.csv`.

use crate::{Facts, MooringFacts, MooringLineFacts};
use fluidcraft_case::{Issue, NodePath};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// Segments of the OC4 DeepCwind lines of a lumped-mass model, chosen from a convergence study
/// of the fairlead loads (Wendt, Andersen, Robertson & Jonkman 2016, ISOPE, NREL/CP-5000-65822,
/// table 3).
pub const SEGMENTS_REFERENCE: usize = 20;
/// Fewer segments than this follow neither the line's shape nor its motion.
pub const SEGMENTS_MINIMUM: usize = 10;
/// Elements per wavelength a dynamic model resolves a travelling wave with, as a rule of thumb
/// (Cook, Malkus, Plesha & Witt 2002, *Concepts and Applications of Finite Element Analysis*,
/// 4th ed., Wiley: structural dynamics, element size against the wavelength).
pub const SEGMENTS_PER_WAVELENGTH: f64 = 10.0;
/// DNV-OS-E301 (2013), Ch. 2 Sec. 2, ULS, dynamic analysis: partial safety factors on the mean
/// and the dynamic tension, consequence class 1 and 2 (as reproduced in Bergdahl & Kofoed 2015,
/// DCE Technical Report 172, table 2-1): mean 1.10 and 1.40, dynamic 1.50 and 2.10.
pub const GAMMA_MEAN: [f64; 2] = [1.10, 1.40];
pub const GAMMA_DYNAMIC: [f64; 2] = [1.50, 2.10];
/// The characteristic strength as a share of the minimum breaking strength (ibid., eq. 2-2).
pub const STRENGTH_SHARE: f64 = 0.95;

/// What the rules need about a dynamic line.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct DynamicLineFacts {
    pub segments: usize,
    /// Length of a segment, m.
    pub segment_length: f64,
    /// Mass per metre in air, kg/m.
    pub mass_per_length: f64,
    /// Drag coefficients, normal and along the line.
    pub drag_normal: f64,
    pub drag_tangential: f64,
    /// The line's diameter for the water's loads, m.
    pub diameter: f64,
    /// Period of the waves the body floats in, s.
    pub wave_period: Option<f64>,
    /// The largest rate of rise of the tension in the latest run, N/s.
    pub max_rise_rate: Option<f64>,
}

fn force(n: f64) -> String {
    match n.abs() {
        a if a >= 1e6 => format!("{:.3} MN", n / 1e6),
        a if a >= 1e3 => format!("{:.2} kN", n / 1e3),
        _ => format!("{n:.1} N"),
    }
}

pub(crate) fn rules(f: &Facts, v: &mut Vec<Issue>) {
    for m in f.mooring.iter() {
        for l in m.lines.iter().filter(|l| l.dynamic.is_some()) {
            let d = l.dynamic.as_ref().expect("filtered");
            let ln = NodePath::new(&["bodies", &m.body, "mooring", &l.name]);
            segments(m, l, d, &ln, v);
            drag(m, l, d, &ln, v);
            wavelength(m, l, d, &ln, v);
            breaking_load(l, &ln, v);
        }
    }
}

fn segments(m: &MooringFacts, l: &MooringLineFacts, d: &DynamicLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if d.segments >= SEGMENTS_REFERENCE {
        return;
    }
    let fix = |i: Issue| i.fix(format!("Use {SEGMENTS_REFERENCE} segments"), "body.mooring_make_dynamic", json!({"body": m.body, "line": l.name, "segments": SEGMENTS_REFERENCE}));
    if d.segments < SEGMENTS_MINIMUM {
        v.push(fix(
            Issue::warning(
                node.clone(),
                format!(
                    "dynamic line \"{}\" has {} segments of {:.1} m: too few to follow its shape and motion; the OC4 DeepCwind chains of a published lumped-mass model use {SEGMENTS_REFERENCE}, chosen from a convergence study of the fairlead loads",
                    l.name, d.segments, d.segment_length
                ),
            )
            .rule("bp.mooring.dynamic_segments"),
        ));
    } else {
        v.push(fix(
            Issue::info(
                node.clone(),
                format!(
                    "dynamic line \"{}\" has {} segments: a lumped-mass model of the OC4 DeepCwind chains uses {SEGMENTS_REFERENCE}, chosen from a convergence study; check that the fairlead tension does not change with more",
                    l.name, d.segments
                ),
            )
            .rule("bp.mooring.dynamic_segments"),
        ));
    }
}

fn drag(m: &MooringFacts, l: &MooringLineFacts, d: &DynamicLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    if !(d.drag_normal <= 0.0 && d.drag_tangential <= 0.0) && d.diameter > 0.0 {
        return;
    }
    if !m.waves && m.run.is_none() {
        return;
    }
    v.push(
        Issue::warning(
            node.clone(),
            format!(
                "dynamic line \"{}\" has no drag from the water (a drag coefficient of 0, or no diameter): the drag of the water on the line is its main damping in waves, so its tension peaks come out too high; chain takes about 2.4 across and 1.15 along it on its nominal diameter",
                l.name
            ),
        )
        .rule("bp.mooring.dynamic_drag"),
    );
}

/// Segments against the wavelength of the transverse waves the fairlead makes: λ = T_w √(T/μ).
fn wavelength(m: &MooringFacts, l: &MooringLineFacts, d: &DynamicLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let Some(tw) = d.wave_period.filter(|t| *t > 0.0) else { return };
    let t = l.mean_tension.unwrap_or(l.pretension);
    if !(t > 0.0 && d.mass_per_length > 0.0 && d.segment_length > 0.0) {
        return;
    }
    let lambda = tw * (t / d.mass_per_length).sqrt();
    let per = lambda / d.segment_length;
    if per >= SEGMENTS_PER_WAVELENGTH {
        return;
    }
    let need = (d_total(l, d) * SEGMENTS_PER_WAVELENGTH / lambda).ceil() as usize;
    let mut i = Issue::warning(
        node.clone(),
        format!(
            "dynamic line \"{}\": a wave on it at the waves' {tw:.1} s period is about {lambda:.0} m long (T_w √(T/μ) for a tension of {} and {:.0} kg/m), only {per:.1} segments of {:.1} m; a travelling wave needs about {SEGMENTS_PER_WAVELENGTH:.0}",
            l.name,
            force(t),
            d.mass_per_length,
            d.segment_length
        ),
    )
    .rule("bp.mooring.dynamic_wavelength");
    if need > d.segments && need <= 200 {
        i = i.fix(format!("Use {need} segments"), "body.mooring_make_dynamic", json!({"body": m.body, "line": l.name, "segments": need}));
    }
    v.push(i);
}

/// The line's length, m, from its segments.
fn d_total(_l: &MooringLineFacts, d: &DynamicLineFacts) -> f64 {
    d.segments as f64 * d.segment_length
}

/// The run's largest tension against the breaking load, the mean and the dynamic part with
/// their own safety factors.
fn breaking_load(l: &MooringLineFacts, node: &NodePath, v: &mut Vec<Issue>) {
    let (Some(mbl), Some(max), Some(mean)) = (l.mbl.filter(|b| *b > 0.0), l.max_tension, l.mean_tension) else { return };
    if !(max.is_finite() && mean.is_finite() && max > 0.0) {
        return;
    }
    let dynamic = (max - mean).max(0.0);
    let capacity = STRENGTH_SHARE * mbl;
    let u = [0, 1].map(|k| (GAMMA_MEAN[k] * mean + GAMMA_DYNAMIC[k] * dynamic) / capacity);
    let base = format!(
        "dynamic line \"{}\": its mean tension in the latest run is {} and its largest {} against a breaking load of {}; with DNV-OS-E301's factors for a dynamic analysis (mean 1.10, dynamic 1.50) that uses {:.0} % of its strength (0.95 × MBL) in consequence class 1 and {:.0} % in class 2",
        l.name,
        force(mean),
        force(max),
        force(mbl),
        100.0 * u[0],
        100.0 * u[1]
    );
    if u[0] > 1.0 {
        v.push(
            Issue::warning(node.clone(), format!("{base}: more than it has; a short CFD run's largest tension is not yet the extreme of a design storm"))
                .rule("bp.mooring.dynamic_mbl")
                .hint("use a stronger line, more lines, or less pretension"),
        );
    } else if u[1] > 1.0 {
        v.push(Issue::info(node.clone(), format!("{base}: enough for class 1 only")).rule("bp.mooring.dynamic_mbl"));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{advise, rule, MooringRunFacts, Physics, SolverKind, TimeFacts};
    use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};

    fn dynamic_line(segments: usize) -> MooringLineFacts {
        MooringLineFacts {
            name: "D".into(),
            kind: "dynamic".into(),
            mbl: Some(6.0e6),
            pretension: 1.0e6,
            dynamic: Some(DynamicLineFacts {
                segments,
                segment_length: 835.0 / segments as f64,
                mass_per_length: 113.0,
                drag_normal: 2.4,
                drag_tangential: 1.15,
                diameter: 0.0766,
                wave_period: None,
                max_rise_rate: None,
            }),
            ..Default::default()
        }
    }

    fn facts(l: MooringLineFacts, waves: bool) -> Facts {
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
            time: TimeFacts { user_dt: Some(0.01), ..Default::default() },
            mooring: vec![MooringFacts { body: "Buoy".into(), physics: Some("Sea".into()), lines: vec![l], period: Some((30.0, "x".into())), waves, run: None }],
            ..Default::default()
        }
    }

    fn rules_of(f: &Facts) -> Vec<String> {
        advise(f).into_iter().map(|i| i.rule).filter(|r| r.starts_with("bp.mooring.dynamic")).collect()
    }

    #[test]
    fn a_sound_dynamic_line_raises_nothing() {
        let f = facts(dynamic_line(40), false);
        assert!(rules_of(&f).is_empty(), "{:?}", advise(&f));
    }

    #[test]
    fn too_few_segments_say_what_a_published_model_uses_and_have_a_fix() {
        let v = advise(&facts(dynamic_line(6), false));
        let i = v.iter().find(|i| i.rule == "bp.mooring.dynamic_segments").expect("too few");
        assert_eq!(i.severity, fluidcraft_case::Severity::Warning);
        assert_eq!(i.fix.as_ref().unwrap().command, "body.mooring_make_dynamic");
        assert_eq!(i.fix.as_ref().unwrap().params["segments"], 20);
        let v = advise(&facts(dynamic_line(15), false));
        assert_eq!(v.iter().find(|i| i.rule == "bp.mooring.dynamic_segments").unwrap().severity, fluidcraft_case::Severity::Info);
    }

    #[test]
    fn no_drag_in_waves_and_segments_longer_than_the_waves_on_the_line() {
        let mut l = dynamic_line(40);
        l.dynamic.as_mut().unwrap().drag_normal = 0.0;
        l.dynamic.as_mut().unwrap().drag_tangential = 0.0;
        assert!(rules_of(&facts(l.clone(), false)).is_empty(), "calm water, no run: nothing to damp");
        assert_eq!(rules_of(&facts(l, true)), ["bp.mooring.dynamic_drag"]);
        // 1 MN on 113 kg/m: waves at 2 s are 2 √(1e6/113) = 188 m long: 9 segments of 20.9 m make 9 per wavelength
        let mut l = dynamic_line(40);
        l.dynamic.as_mut().unwrap().wave_period = Some(2.0);
        let v = advise(&facts(l.clone(), true));
        let i = v.iter().find(|i| i.rule == "bp.mooring.dynamic_wavelength").expect("9 per wavelength");
        assert!(i.message.contains("188 m"), "{}", i.message);
        assert!(i.fix.is_some());
        l.dynamic.as_mut().unwrap().wave_period = Some(8.0);
        assert!(!rules_of(&facts(l, true)).contains(&"bp.mooring.dynamic_wavelength".to_string()));
    }

    #[test]
    fn largest_tension_against_the_breaking_load_with_the_dynamic_factors() {
        let mut l = dynamic_line(40);
        // mean 1 MN, largest 3 MN: (1.1 × 1 + 1.5 × 2) / (0.95 × 6) = 72 %, class 2 (1.4 + 4.2) / 5.7 = 98 %
        l.mean_tension = Some(1.0e6);
        l.max_tension = Some(3.0e6);
        let f = facts(l.clone(), true);
        assert!(rules_of(&f).is_empty(), "{:?}", rules_of(&f));
        l.max_tension = Some(3.5e6);
        let v = advise(&facts(l.clone(), true));
        let i = v.iter().find(|i| i.rule == "bp.mooring.dynamic_mbl").expect("class 2 fails");
        assert_eq!(i.severity, fluidcraft_case::Severity::Info);
        assert!(i.message.contains("85 %") && i.message.contains("117 %"), "{}", i.message);
        l.max_tension = Some(5.0e6);
        let v = advise(&facts(l, true));
        assert_eq!(v.iter().find(|i| i.rule == "bp.mooring.dynamic_mbl").unwrap().severity, fluidcraft_case::Severity::Warning);
        for i in v {
            assert!(rule(&i.rule).is_some(), "{} is not in the catalog", i.rule);
        }
        let _ = MooringRunFacts::default();
    }
}
