// SPDX-License-Identifier: AGPL-3.0-or-later
//! How the reports of a run settle, for the advisor's `bp.convergence.settled`: each report's
//! spread and drift at the end of the run ([`Ended`]). A force or moment whose mean is about zero
//! (the lift of a symmetric body, a mean of 1e-6 N beside a drag of 1e-4 N) never settles
//! against its own mean, so it is judged against the largest force or moment of its kind in the
//! case ([`Settling::of_scaled`]); every other report keeps its own mean, and so does a force or
//! moment taken on named surfaces or on the pressure or shear alone (the breakdowns "Drag force:
//! Hull", a part of a load that is small for a reason of its own). A load that is small beside the
//! largest one, but not about zero, keeps its own mean too and says how small it is
//! ([`Settling::of_largest`]). A temperature counts from absolute zero, so it is judged against how
//! far it has gone from the one the flow starts at ([`Settling::of_temperature`]).

use fluidcraft::case::{Case, Report, ReportKind};
use fluidcraft::tunnel::Sample;
use fluidcraft_advisor::{rest_on_its_way, Ended, Settling};

/// The kinds of load whose reports share a scale: a force is compared with the case's largest
/// force, a coefficient with its largest coefficient of that kind.
#[derive(Clone, Copy, PartialEq)]
enum Load {
    Force,
    ForceCoefficient,
    Moment,
    MomentCoefficient,
}

/// The kind of load a report is, when it is the load on the whole part (the total force or
/// moment); a report on named surfaces or on the pressure or shear alone has no scale of the case.
fn load_of(r: &Report) -> Option<Load> {
    if !r.surfaces.is_empty() || !r.part.is_total() {
        return None;
    }
    match &r.kind {
        ReportKind::Force { .. } => Some(Load::Force),
        ReportKind::ForceCoefficient { .. } => Some(Load::ForceCoefficient),
        ReportKind::Moment { .. } => Some(Load::Moment),
        ReportKind::MomentCoefficient { .. } => Some(Load::MomentCoefficient),
        _ => None,
    }
}

/// How each report settles; `values` holds the series `(time or step, value)` of each of
/// `reports`, in their order, and `start` is the temperature the flow starts at, K. A report with
/// too few values or a mean of zero has no entry, nor has one of the run itself (its elapsed time
/// grows to the end). `ended`: how the run they are of did ([`crate::report_table::End`]).
pub(crate) fn settling(reports: &[Report], values: &[Vec<(f64, f64)>], ended: Ended, start: Option<f64>) -> Vec<Settling> {
    let own: Vec<Option<Settling>> = reports
        .iter()
        .zip(values)
        .map(|(r, v)| match start.filter(|_| fluidcraft::reports::gives_temperatures(reports, r)) {
            _ if r.of_the_run() => None,
            Some(t) => Settling::of_temperature(&r.name, v, ended, t),
            None => Settling::of(&r.name, v, ended),
        })
        .collect();
    // the largest |mean| of each kind of load, with the report that has it
    let largest = |kind: Load| {
        // a mean that is not a number (a column the solver does not give) sets no scale
        let means = reports.iter().zip(&own).filter(|(r, _)| load_of(r) == Some(kind)).filter_map(|(r, s)| Some((r.name.as_str(), s.as_ref()?.mean.abs()))).filter(|(_, m)| m.is_finite());
        means.fold(None, |best: Option<(&str, f64)>, x| match best {
            Some(b) if b.1 >= x.1 => Some(b),
            _ => Some(x),
        })
    };
    reports
        .iter()
        .zip(values)
        .zip(&own)
        .filter_map(|((r, v), s)| match load_of(r).and_then(&largest) {
            Some(load) => {
                let mut s = Settling::of_scaled(&r.name, v, ended, Some(load))?;
                let share = s.mean.abs() / load.1;
                s.of_largest = (s.scale.is_none() && share < 1.0 && !is_drag(r)).then_some(share);
                Some(s)
            }
            None => s.clone(),
        })
        .collect()
}

/// [`settling`] of the reports of a run with these `samples`. The force on the whole part has settled in a
/// steady run when the rest of it stands still too ([`Settling::rest`]).
pub(crate) fn settling_of(reports: &[Report], samples: &[Sample], values: &[Vec<(f64, f64)>], ended: Ended, start: Option<f64>) -> Vec<Settling> {
    let force: Vec<(f64, [f64; 3])> = samples.iter().map(|s| (s.time, s.force)).collect();
    let rest = rest_on_its_way(&force, ended);
    let whole = |s: &Settling| reports.iter().any(|r| r.name == s.report && r.is_whole_force());
    settling(reports, values, ended, start).into_iter().map(|s| Settling { rest: rest.filter(|_| whole(&s)), ..s }).collect()
}

/// Those of `settled` that are of the reports of `case` itself, which the advice goes by. What one
/// surface of a breakdown carries ([`Case::with_breakdowns`], "Drag force: Part/Mirror") says nothing
/// of whether the total has settled; the table of values tells how each of them stands.
pub(crate) fn of_its_own(case: &Case, settled: Vec<Settling>) -> Vec<Settling> {
    settled.into_iter().filter(|s| case.reports.find(&s.report).is_some()).collect()
}

/// A load along the flow: small beside the lift of a wing, it is still what the wing was run for.
fn is_drag(r: &Report) -> bool {
    matches!(r.kind, ReportKind::Force { direction, .. } | ReportKind::ForceCoefficient { direction, .. } if direction[0].abs() > 0.9)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_advisor::{advise, Facts, Physics, RunFacts, SolverKind};
    use fluidcraft_case::setup::{Time, Turbulence, WallTreatment};

    /// `n` samples, one per step: `mean` and a small deterministic wobble of `wobble` around it,
    /// and a slope of `slope` per step.
    fn series(n: usize, mean: f64, wobble: f64, slope: f64) -> Vec<(f64, f64)> {
        (0..n).map(|i| (i as f64, mean + slope * i as f64 + wobble * (((i * 7919) % 13) as f64 / 13.0 - 0.5))).collect()
    }

    fn settled_warnings(steady: bool, settled: Vec<Settling>) -> Vec<String> {
        let f = Facts {
            solver: SolverKind::Fv,
            physics: Some(Physics { name: "Fluid".into(), time: if steady { Time::Steady } else { Time::Transient }, turbulence: Turbulence::KOmegaSst, wall_treatment: WallTreatment::AllYPlus, free_surface: false, moving_body: false }),
            run: Some(RunFacts { finished: true, steady, steps: 500, residual_drop: Some(("p".into(), 4.0)), settled, ..Default::default() }),
            ..Default::default()
        };
        advise(&f).into_iter().filter(|i| i.rule == "bp.convergence.settled" && i.severity == fluidcraft::case::Severity::Warning).map(|i| i.node.0).collect()
    }

    #[test]
    fn the_lift_of_a_symmetric_body_is_judged_against_its_drag() {
        // a sphere's drag settled at 1e-4 N; its lift is noise of a millionth of a newton around
        // a mean of 1e-6: against its own mean that is 40 %, against the drag a third of a percent
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), Report::force("Lift force", [0.0, 0.0, 1.0])];
        let values = [series(100, 1e-4, 1e-7, 0.0), series(100, 1e-6, 4e-7, 0.0)];
        let own = Settling::of("Lift force", &values[1], Ended::InTime).unwrap();
        assert!(own.spread > 0.2, "against its own mean the lift looks unsettled: {own:?}");
        let s = settling(&reports, &values, Ended::InTime, None);
        assert_eq!(s.len(), 2);
        assert!(s[0].scale.is_none(), "the drag is the largest load: {:?}", s[0]);
        let lift = &s[1];
        assert_eq!(lift.scale.as_ref().map(|(r, _)| r.as_str()), Some("Drag force"), "{lift:?}");
        assert!(lift.spread < 0.01 && lift.drift < 0.01, "{lift:?}");
        // so neither a steady nor a transient run is told to run longer
        assert!(settled_warnings(true, s.clone()).is_empty(), "{s:?}");
        assert!(settled_warnings(false, s).is_empty());
    }

    #[test]
    fn what_one_surface_carries_does_not_hold_the_result_back() {
        // the drag of a car is flat, and one of its mirrors still moves by a quarter of the little it has
        let case = Case { reports: [Report::force("Drag force", [1.0, 0.0, 0.0])].into_iter().collect(), ..Case::default() };
        let mut mirror = Report::force("Drag force: Part/Mirror", [1.0, 0.0, 0.0]);
        mirror.surfaces = vec!["Part/Mirror".into()];
        let s = settling(&[case.reports.0[0].clone(), mirror], &[series(100, 758.0, 0.5, 0.0), series(100, 2.0, 0.01, 0.025)], Ended::AtRest, None);
        assert_eq!(settled_warnings(true, s.clone()), vec!["reports/Drag force: Part/Mirror".to_string()]);
        assert!(settled_warnings(true, of_its_own(&case, s)).is_empty());
    }

    #[test]
    fn the_time_a_run_takes_has_nothing_to_settle() {
        let elapsed = Report::new("Elapsed time", ReportKind::System { quantity: fluidcraft::reports::SystemQuantity::ElapsedTime });
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), elapsed];
        let s = settling(&reports, &[series(100, 1e-4, 1e-7, 0.0), series(100, 0.0, 0.0, 0.25)], Ended::InTime, None);
        assert_eq!(s.iter().map(|s| s.report.as_str()).collect::<Vec<_>>(), ["Drag force"]);
        assert!(settled_warnings(true, s).is_empty(), "nobody is told to run longer until the clock stops");
    }

    #[test]
    fn a_drag_that_still_drifts_is_still_caught() {
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), Report::force("Lift force", [0.0, 0.0, 1.0])];
        // a ramp of 5e-7 a step, about 7 % over the last fifth of the run, with the lift as quiet as before
        let values = [series(100, 1e-4, 1e-7, 1e-4 * 0.1 / 20.0), series(100, 1e-6, 4e-7, 0.0)];
        let s = settling(&reports, &values, Ended::InTime, None);
        assert!(s[0].drift > 0.05 && s[0].scale.is_none(), "{:?}", s[0]);
        assert_eq!(settled_warnings(false, s.clone()), vec!["reports/Drag force".to_string()]);
        assert_eq!(settled_warnings(true, s), vec!["reports/Drag force".to_string()]);
    }

    #[test]
    fn a_small_force_that_is_not_about_zero_keeps_its_own_mean() {
        // a wing's drag at 3 % to 6 % of its lift is a number of its own: drifting by a tenth of
        // itself is a tenth, not the hundredth it is of the lift
        let reports = [Report::force("Lift force", [0.0, 0.0, 1.0]), Report::force("Drag force", [1.0, 0.0, 0.0])];
        let values = [series(100, 100.0, 0.01, 0.0), series(100, 3.0, 0.01, 0.03)];
        let s = settling(&reports, &values, Ended::InTime, None);
        assert!(s[1].scale.is_none() && s[1].drift > 0.05, "{:?}", s[1]);
        assert!(s[1].of_largest.is_none(), "the drag counts, however large the lift is: {:?}", s[1]);
        assert_eq!(settled_warnings(true, s), vec!["reports/Drag force".to_string()]);
    }

    #[test]
    fn a_side_force_that_hardly_counts_beside_the_drag_does_not_hold_the_result_back() {
        // a bracket at 10 m/s: the drag is flat, and the side force, a twentieth of it, still moves
        // by 4 % of itself, which is 0.2 % of the drag
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), Report::force("Side force", [0.0, 1.0, 0.0])];
        let run = |slope: f64| settling(&reports, &[series(100, 0.336, 1e-4, 0.0), series(100, 0.0154, 1e-6, slope)], Ended::InTime, None);
        let s = run(0.0154 * 0.04 / 20.0);
        assert!(s[0].of_largest.is_none() && s[1].scale.is_none() && s[1].drift > 0.03, "{s:?}");
        assert!((s[1].of_largest.unwrap() - 0.0154 / 0.336).abs() < 0.01, "{:?}", s[1]);
        assert!(settled_warnings(true, s).is_empty());
        // moving by 2 % of the drag it does
        assert_eq!(settled_warnings(true, run(0.336 * 0.02 / 20.0)), vec!["reports/Side force".to_string()]);
    }

    #[test]
    fn each_kind_of_load_has_its_own_scale_and_other_reports_keep_their_mean() {
        let reports = [
            Report::coefficient("Drag coefficient", [1.0, 0.0, 0.0]),
            Report::coefficient("Lift coefficient", [0.0, 0.0, 1.0]),
            Report::force("Lift force", [0.0, 0.0, 1.0]),
            Report::new("Probe", ReportKind::Probe { at: [0.0; 3], quantity: Default::default(), field: None, at_part: None, field_unit: String::new() }),
        ];
        let values = [series(100, 0.5, 1e-4, 0.0), series(100, 1e-4, 5e-5, 0.0), series(100, 1e-3, 5e-4, 0.0), series(100, 1e-6, 4e-7, 0.0)];
        let s = settling(&reports, &values, Ended::InTime, None);
        // the lift coefficient against the drag coefficient; the lift force is the only force, so
        // it is its own scale; the probe is no force, however small
        assert_eq!(s[1].scale.as_ref().map(|(r, _)| r.as_str()), Some("Drag coefficient"));
        assert!(s[2].scale.is_none() && s[2].spread > 0.2, "{:?}", s[2]);
        assert!(s[3].scale.is_none() && s[3].spread > 0.2, "{:?}", s[3]);
    }

    #[test]
    fn a_column_that_is_not_a_number_sets_no_scale_wherever_it_stands() {
        let force = |name: &str, d: [f64; 3]| Report::force(name, d);
        let nan: Vec<(f64, f64)> = (0..100).map(|i| (i as f64, f64::NAN)).collect();
        for order in [[0, 1, 2], [1, 0, 2], [1, 2, 0]] {
            let all = [(force("Drag force", [1.0, 0.0, 0.0]), series(100, 1e-4, 1e-7, 0.0)), (force("Side force", [0.0, 1.0, 0.0]), nan.clone()), (force("Lift force", [0.0, 0.0, 1.0]), series(100, 1e-6, 4e-7, 0.0))];
            let reports: Vec<Report> = order.iter().map(|&i| all[i].0.clone()).collect();
            let values: Vec<Vec<(f64, f64)>> = order.iter().map(|&i| all[i].1.clone()).collect();
            let s = settling(&reports, &values, Ended::InTime, None);
            let lift = s.iter().find(|x| x.report == "Lift force").unwrap();
            assert_eq!(lift.scale.as_ref().map(|(r, _)| r.as_str()), Some("Drag force"), "{order:?}: {lift:?}");
        }
    }

    #[test]
    fn the_sign_of_the_mean_does_not_matter_and_the_edge_is_two_percent_of_the_load() {
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), Report::force("Lift force", [0.0, 0.0, 1.0])];
        // a lift of -1e-6 is as much about zero as one of +1e-6; the drag may point either way
        let s = settling(&reports, &[series(100, -1e-4, 1e-7, 0.0), series(100, -1e-6, 4e-7, 0.0)], Ended::InTime, None);
        assert_eq!(s[1].scale.as_ref().map(|(r, _)| r.as_str()), Some("Drag force"), "{:?}", s[1]);
        // just under 2 % of the load: about zero; just over: a number of its own
        let under = settling(&reports, &[series(100, 1e-4, 1e-8, 0.0), series(100, 1.9e-6, 1e-8, 0.0)], Ended::InTime, None);
        let over = settling(&reports, &[series(100, 1e-4, 1e-8, 0.0), series(100, 2.1e-6, 1e-8, 0.0)], Ended::InTime, None);
        assert!(under[1].scale.is_some() && over[1].scale.is_none(), "{:?} {:?}", under[1], over[1]);
    }

    #[test]
    fn a_force_on_named_surfaces_or_on_the_pressure_alone_keeps_its_own_mean() {
        // "Drag force: Hull" and a pressure-only force are parts of a load, small for a reason of
        // their own: they neither take the total's scale nor set one
        let mut hull = Report::force("Lift force: Hull", [0.0, 0.0, 1.0]);
        hull.surfaces = vec!["Hull/*".into()];
        let mut pressure = Report::force("Pressure lift", [0.0, 0.0, 1.0]);
        pressure.part = fluidcraft::reports::ForcePart::Pressure;
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), hull, pressure];
        let values = [series(100, 1e-4, 1e-7, 0.0), series(100, 1e-6, 4e-7, 0.0), series(100, 1e-6, 4e-7, 0.0)];
        let s = settling(&reports, &values, Ended::InTime, None);
        assert!(s[1].scale.is_none() && s[1].spread > 0.2, "{:?}", s[1]);
        assert!(s[2].scale.is_none() && s[2].spread > 0.2, "{:?}", s[2]);
        // and a restricted force does not become the scale of the whole part's
        let reports = [Report::force("Drag force", [1.0, 0.0, 0.0]), reports[1].clone()];
        let big_hull = [series(100, 1e-6, 4e-7, 0.0), series(100, 1e-4, 1e-7, 0.0)];
        let s = settling(&reports, &big_hull, Ended::InTime, None);
        assert!(s[0].scale.is_none(), "{:?}", s[0]);
    }
}
