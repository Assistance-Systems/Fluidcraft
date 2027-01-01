// SPDX-License-Identifier: AGPL-3.0-or-later
//! The plots of a case (its monitors) as data: each series a plot draws, with its unit, and the
//! plot's style. Studio's plot tabs (and their Copy data and data table), plot.render,
//! plot.export and the HTML report all take a plot from here and draw it through
//! [`fluidcraft_report::plot`], so a plot looks the same wherever it is shown.

use crate::report_table::context_for;
use crate::run::ResidualRow;
use crate::session::Session;
use fluidcraft::case::{Case, Monitor, Normalisation, ReportContext, RunKind, XAxis};
use fluidcraft::tunnel::Sample;
use fluidcraft_report::model::{Plot, Series};

/// The horizontal axis's title for a run of `kind`. A steady run has no time: its plots count
/// iterations whatever the plot's axis says.
pub fn x_label(x: XAxis, kind: RunKind) -> &'static str {
    match x {
        _ if kind == RunKind::Steady => "Iteration",
        XAxis::Time => "Physical time [s]",
        XAxis::Step => "Step",
    }
}

/// The kind of run a session's plots show: the run's own once it has samples (a finite-volume
/// run's status says whether it is steady; the lattice's run has none), else the case's.
pub fn plotted_kind(case: &Case, samples: bool, status: Option<&crate::run::StepStatus>) -> RunKind {
    match (samples, status) {
        (false, _) => case.solver.method.run_kind(),
        (true, Some(s)) if s.steady() => RunKind::Steady,
        (true, Some(_)) => RunKind::Transient,
        (true, None) => RunKind::Lattice,
    }
}

/// The first axis's title of a residual plot normalised by `n`.
pub fn residual_label(n: Normalisation) -> &'static str {
    match n {
        Normalisation::Solver => "Residual (as the solver scales it)",
        Normalisation::First5 => "Residual (over its largest of the first 5)",
        Normalisation::Off => "Residual (not normalised)",
    }
}

/// The most points a series keeps: a plot of a long run keeps the extremes of each stretch.
const MAX_POINTS: usize = 2000;

/// `s` with at most about [`MAX_POINTS`] points, the first, last and the lowest and highest of
/// each stretch.
fn thinned(s: Series) -> Series {
    if s.x.len().min(s.y.len()) <= MAX_POINTS {
        return s;
    }
    let (x, y) = fluidcraft_report::plot::thin(&s, MAX_POINTS / 2).into_iter().unzip();
    Series { x, y, ..s }
}

/// Monitor `m` of `case` as a plot of a run of `kind`: its reports from `samples` (oldest
/// first) with report context `ctx`, or for a residual plot the `residuals` on a log scale, in
/// the plot's normalisation. A steady run's plots count iterations ([`x_label`]).
pub fn monitor_plot(case: &Case, m: &Monitor, kind: RunKind, samples: &[Sample], ctx: Option<&ReportContext>, residuals: &[ResidualRow]) -> Plot {
    let time = m.x_axis == XAxis::Time && kind != RunKind::Steady;
    let mut style = m.style.clone();
    let series: Vec<Series> = if m.residuals {
        // a series per equation, in the order the solver gives them
        let mut names: Vec<String> = vec![];
        for row in residuals {
            for r in &row.values {
                if !names.contains(&r.field) {
                    names.push(r.field.clone());
                }
            }
        }
        // only the equations ticked in the plot's panel
        if let Some(only) = &m.equations {
            names.retain(|n| only.contains(n));
        }
        style.y.log = true;
        if style.y.label.is_empty() {
            style.y.label = residual_label(m.normalisation).into();
        }
        names
            .iter()
            .map(|n| {
                let at = |row: &ResidualRow| row.values.iter().position(|r| &r.field == n).and_then(|k| row.value(k, m.normalisation));
                let (x, y) = residuals.iter().filter_map(|row| at(row).map(|v| (if time { row.time } else { row.step as f64 }, v))).unzip();
                Series { name: n.clone(), x, y, unit: String::new() }
            })
            .collect()
    } else {
        // the samples the plot draws: every Nth, from a step or a time on
        let picked = m.sampling.pick(samples);
        let x: Vec<f64> = picked.iter().map(|&i| if time { samples[i].time } else { samples[i].step as f64 }).collect();
        let reports = case.reports_with_parameters();
        let values = ctx.map(|c| fluidcraft::reports::Series::new(&reports, samples, c));
        // the reports named, each followed by its surfaces when the plot shows them
        let mut names: Vec<&str> = vec![];
        for n in &m.reports {
            if reports.by_name(n).is_some() {
                names.push(n);
                if m.show_each_surface {
                    if let Some(parent) = case.reports.by_name(n) {
                        for surface in case.breakdown_surfaces(parent) {
                            if let Some(b) = reports.by_name(&format!("{n}: {surface}")) {
                                names.push(&b.name);
                            }
                        }
                    }
                }
            }
        }
        let mut out: Vec<Series> = vec![];
        for n in names {
            let Some(r) = reports.by_name(n) else { continue };
            // in the report's display unit
            let shown = fluidcraft::case::shown_as(&reports, r);
            let all: Vec<f64> = values.as_ref().and_then(|v| v.of(&r.name)).map(|y| y.iter().map(|v| shown.of(*v)).collect()).unwrap_or_default();
            let y: Vec<f64> = if all.len() == samples.len() { picked.iter().map(|&i| all[i]).collect() } else { all };
            let xs = if ctx.is_some() && y.len() == x.len() { x.clone() } else { vec![] };
            if let (Some(w), false) = (&m.show_mean, xs.is_empty()) {
                // its running mean over the window, dashed in its colour
                let from_all: Vec<f64> = values.as_ref().and_then(|v| v.of(&r.name)).map(|y| y.iter().map(|v| shown.of(*v)).collect()).unwrap_or_default();
                let mean_all = fluidcraft::reports::running(fluidcraft::reports::SampleStat::Mean, w, samples, &from_all);
                let mean: Vec<f64> = picked.iter().filter_map(|&i| mean_all.get(i).copied()).collect();
                let at = out.len();
                let own = format!("{} (mean of {})", r.name, w.describe());
                let colour = style.series.get(&r.name).and_then(|s| s.colour.clone()).unwrap_or_else(|| fluidcraft_case::plotstyle::colour_hex(fluidcraft_report::plot::PALETTE[at % fluidcraft_report::plot::PALETTE.len()]));
                style.series.entry(r.name.clone()).or_default().colour.get_or_insert(colour.clone());
                let st = style.series.entry(own.clone()).or_default();
                st.dashed = true;
                st.colour.get_or_insert(colour);
                out.push(Series { name: r.name.clone(), x: xs.clone(), y, unit: shown.unit.clone() });
                out.push(Series { name: own, x: xs, y: mean, unit: shown.unit });
            } else {
                out.push(Series { name: r.name.clone(), x: xs, y, unit: shown.unit });
            }
        }
        out
    };
    let mut series: Vec<Series> = series.into_iter().map(thinned).collect();
    series.extend(table_series(case, m));
    Plot { title: m.name.clone(), x_label: x_label(m.x_axis, kind).into(), y_label: String::new(), series, history: true, style }
}

/// The column pairs of file tables a plot draws, as series: measured data beside the results. A row with
/// an empty cell in either column is left out; a series whose table or column has gone is left out too
/// (case.check says so).
pub fn table_series(case: &Case, m: &Monitor) -> Vec<Series> {
    if m.residuals {
        return vec![];
    }
    m.tables
        .iter()
        .filter_map(|ts| {
            let t = case.tables.by_name(&ts.table)?;
            let (kx, ky) = (t.column(&ts.x)?, t.column(&ts.y)?);
            let (x, y) = t.rows.iter().filter_map(|r| Some((*r.get(kx)?, *r.get(ky)?)).filter(|(a, b)| a.is_finite() && b.is_finite())).unzip();
            Some(Series { name: ts.label(), x, y, unit: t.columns[ky].unit.clone() })
        })
        .collect()
}

/// The plot called `name`: the exact name, else the one plot whose name starts with it or that draws
/// only the report of that name (both ignoring case), so "Drag coefficient" finds
/// "Drag coefficient monitor". Several matches are an error that lists them.
fn monitor_named<'a>(s: &'a Session, name: &str) -> Result<&'a Monitor, String> {
    if let Some(m) = s.case.monitors.by_name(name) {
        return Ok(m);
    }
    let q = name.trim().to_lowercase();
    let near: Vec<&Monitor> = if q.is_empty() {
        Vec::new()
    } else {
        s.case.monitors.iter().filter(|m| m.name.to_lowercase().starts_with(&q) || (m.reports.len() == 1 && m.reports[0].to_lowercase() == q)).collect()
    };
    let names = |v: Vec<&str>| if v.is_empty() { "none".to_string() } else { v.join(", ") };
    match near.as_slice() {
        [m] => Ok(*m),
        [] => Err(format!("no plot named \"{name}\"; the case's plots are {}", names(s.case.monitors.iter().map(|m| m.name.as_str()).collect()))),
        many => Err(format!("\"{name}\" fits more than one plot: {}; give the whole name", names(many.iter().map(|m| m.name.as_str()).collect()))),
    }
}

/// Plot `name` of the session's case, from the session's run (as far as it has gone) or, with
/// `run`, from a stored run of the output folder (results.list); in a case opened again that has
/// not run since, from its newest stored run ([`Session::stored_run`]).
pub fn plot_of(s: &Session, name: &str, run: Option<u32>) -> Result<Plot, String> {
    let m = monitor_named(s, name)?;
    // fields on parts, from the flow or saved steps
    if let Some(xy) = &m.xy {
        let sets = crate::xyplot::sources(s, xy, run)?;
        return crate::xyplot::plot(&s.case, m, &sets).map(|(p, _)| p);
    }
    // how a field's values spread, in bins
    if let Some(h) = &m.histogram {
        let set = crate::histogram::source(s, &fluidcraft::reports::Histogram { run: run.or(h.run), ..h.clone() })?;
        return crate::histogram::plot(&s.case, m, &set).map(|(p, ..)| p);
    }
    s.await_reports();
    let now = s.report_context();
    match s.stored_run(run)? {
        Some(st) => {
            let ctx = context_for(&s.case.reports, st.ctx, now);
            // the kind of run it was, from the case as it ran
            Ok(monitor_plot(&s.case.as_run(&st.case), m, st.case.solver.method.run_kind(), &st.samples, ctx.as_ref(), &st.residuals))
        }
        None => match s.run.as_ref() {
            Some(r) => Ok(r.progress(|p| {
                let ctx = context_for(&s.case.reports, p.ctx, now);
                let kind = plotted_kind(&s.case, !p.samples.is_empty(), p.status.as_ref());
                monitor_plot(&s.case_of_run(), m, kind, &p.samples, ctx.as_ref(), &p.residuals)
            })),
            None => Ok(monitor_plot(&s.case, m, s.case.solver.method.run_kind(), &[], now.as_ref(), &[])),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::plotstyle::Axis;
    use fluidcraft_case::Residual;

    #[test]
    fn a_plot_is_found_by_a_unique_prefix_or_its_only_report() {
        let mut s = Session::default();
        let names: Vec<String> = s.case.monitors.iter().map(|m| m.name.clone()).collect();
        assert!(!names.is_empty());
        // the exact name
        assert_eq!(monitor_named(&s, &names[0]).unwrap().name, names[0]);
        // a prefix of it, in other case
        let prefix = names[0][..names[0].len() - 1].to_uppercase();
        if names.iter().filter(|n| n.to_lowercase().starts_with(&prefix.to_lowercase())).count() == 1 {
            assert_eq!(monitor_named(&s, &prefix).unwrap().name, names[0]);
        }
        // several plots that fit: an error naming them
        s.case.monitors.0.push(Monitor::of("Drag coefficient history", &["Drag coefficient", "Lift coefficient"]));
        assert_eq!(monitor_named(&s, "drag coefficient m").unwrap().name, "Drag coefficient monitor");
        assert!(monitor_named(&s, "Drag coefficient").unwrap_err().contains("more than one plot"));
        assert!(monitor_named(&s, "nothing like it").unwrap_err().contains("no plot named"));
    }

    #[test]
    fn a_plot_draws_every_nth_sample_from_a_step_with_a_running_mean_and_keeps_two_thousand_points() {
        use fluidcraft::reports::{SampleEvery, SampleStart, Window};
        let case = Case::default();
        let samples: Vec<Sample> = (1..=10).map(|k| Sample { step: k * 10, time: k as f64 * 0.1, force: [k as f64, 0.0, 0.0], ..crate::report_table::EMPTY }).collect();
        let ctx = ReportContext::new(1.0, 1.0, 1.0, 1.0);
        let mut m = Monitor::of("Drag", &["Drag force"]);
        m.sampling.every = SampleEvery::Steps(3);
        m.sampling.start = Some(SampleStart::Step(20));
        let p = monitor_plot(&case, &m, RunKind::Transient, &samples, Some(&ctx), &[]);
        // steps 20, 50, 80 and the last, 100, which always shows
        assert_eq!((p.series[0].x.clone(), p.series[0].y.clone()), (vec![0.2, 0.5, 0.8, 1.0], vec![2.0, 5.0, 8.0, 10.0]));
        // the mean over the last 2 samples, taken on every sample and drawn where the plot is
        m.sampling = Default::default();
        m.show_mean = Some(Window::LastSamples(2));
        let p = monitor_plot(&case, &m, RunKind::Transient, &samples, Some(&ctx), &[]);
        assert_eq!(p.series.len(), 2);
        assert_eq!(p.series[1].y[..3], [1.0, 1.5, 2.5]);
        // dashed, in the colour of its report
        let own = &p.series[1].name;
        let (base, dashed) = (&p.style.series["Drag force"], &p.style.series[own]);
        assert!(dashed.dashed && base.colour.is_some() && base.colour == dashed.colour, "{base:?} {dashed:?}");
        // a long run keeps about two thousand points with its extremes
        let long: Vec<Sample> = (1..=20_000).map(|k| Sample { step: k, time: k as f64, force: [if k == 7_777 { 1e6 } else { (k % 7) as f64 }, 0.0, 0.0], ..crate::report_table::EMPTY }).collect();
        let p = monitor_plot(&case, &Monitor::of("Long", &["Drag force"]), RunKind::Transient, &long, Some(&ctx), &[]);
        assert!(p.series[0].x.len() <= 2100 && p.series[0].y.contains(&1e6) && *p.series[0].x.last().unwrap() == 20_000.0);
        // the equations of a residual plot that are ticked
        let row = |step, v: &[(&str, f64)]| ResidualRow {
            step,
            time: step as f64,
            values: v.iter().map(|(f, x)| Residual { field: f.to_string(), value: *x }).collect(),
            first: vec![1.0; v.len()],
            off: vec![1.0; v.len()],
            read: Normalisation::Solver,
        };
        let res = vec![row(1, &[("Ux", 1.0), ("p", 0.5), ("k", 0.2)])];
        let mut r = Monitor::residual_plot();
        r.equations = Some(vec!["p".into(), "k".into()]);
        let p = monitor_plot(&case, &r, RunKind::Transient, &[], None, &res);
        assert_eq!(p.series.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(), ["p", "k"]);
    }

    #[test]
    fn a_monitor_becomes_a_plot_with_units() {
        let case = Case::default();
        let m = Monitor::of("Forces", &["Drag force", "Drag coefficient", "Nope"]);
        let samples: Vec<Sample> = (1..=4).map(|k| Sample { step: k * 10, time: k as f64 * 0.1, force: [k as f64, 0.0, 0.0], ..crate::report_table::EMPTY }).collect();
        let ctx = ReportContext::new(1.0, 1.0, 1.0, 1.0);
        let p = monitor_plot(&case, &m, RunKind::Lattice, &samples, Some(&ctx), &[]);
        assert_eq!(p.series.iter().map(|s| (s.name.as_str(), s.unit.as_str())).collect::<Vec<_>>(), [("Drag force", "N"), ("Drag coefficient", "")]);
        assert_eq!(p.series[0].y, [1.0, 2.0, 3.0, 4.0]);
        assert_eq!(p.x_label, "Physical time [s]");
        // the coefficient, a number without a unit, is on the second axis
        assert_eq!(fluidcraft_report::plot::drawn(&p)[1].axis, Axis::Second);
        // a steady run has no time: its plots count iterations, whatever the plot's axis says
        let p = monitor_plot(&case, &m, RunKind::Steady, &samples, Some(&ctx), &[]);
        assert_eq!((p.x_label.as_str(), p.series[0].x.clone()), ("Iteration", vec![10.0, 20.0, 30.0, 40.0]));
        // residuals: a series per equation, on a log scale, in the plot's normalisation
        let row = |step, time, v: &[(&str, f64)], first: &[f64], off: &[f64]| ResidualRow {
            step,
            time,
            values: v.iter().map(|(f, x)| Residual { field: f.to_string(), value: *x }).collect(),
            first: first.to_vec(),
            off: off.to_vec(),
            read: Normalisation::Solver,
        };
        let res = vec![row(10, 0.1, &[("Ux", 1.0), ("p", 0.5)], &[1.0, 1.0], &[3.0, 2.0]), row(20, 0.2, &[("Ux", 0.1)], &[0.1], &[0.3])];
        let mut m = Monitor::residual_plot();
        let p = monitor_plot(&case, &m, RunKind::Transient, &[], None, &res);
        assert_eq!((p.series.len(), p.series[0].x.clone(), p.style.y.log), (2, vec![10.0, 20.0], true));
        assert_eq!((p.series[0].y.clone(), p.style.y.label.as_str()), (vec![1.0, 0.1], "Residual (as the solver scales it)"));
        m.normalisation = Normalisation::Off;
        let p = monitor_plot(&case, &m, RunKind::Transient, &[], None, &res);
        assert_eq!((p.series[0].y.clone(), p.series[1].y.clone(), p.style.y.label.as_str()), (vec![3.0, 0.3], vec![2.0], "Residual (not normalised)"));
    }
}
