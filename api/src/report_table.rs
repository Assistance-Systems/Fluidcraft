// SPDX-License-Identifier: AGPL-3.0-or-later
//! The values of a case's reports as one table, a row per report: its latest value, the mean,
//! minimum and maximum over the last quarter of the run (or the report's averaging window), its unit, the number of samples and
//! where the values come from, with the reference values a coefficient divided by, and whether it
//! has settled. Studio's Report values tab, `report.get`, `run.status`, `report.compute` and
//! `report.export` all take it from here, so they show the same numbers. [`answer`] is what a run
//! found in a line or two, from the same rows.

use crate::run::{Progress, RunSpec};
use crate::session::Session;
use crate::surface_reports::Slot;
use fluidcraft::case::{Case, Logic, ObjectList, ReferenceValues, Report, ReportContext, ReportKind, RunKind, StopCriterion, StopKind};
use fluidcraft::reports::SurfaceStat;
use fluidcraft::tunnel::Sample;
pub use fluidcraft_advisor::Trend;
use fluidcraft_advisor::{Ended, Settling};
use fluidcraft_case::setup::HeatSource;
use fluidcraft_case::solver::EnergySpot;
use fluidcraft_case::thermal::ThermalBc;
use fluidcraft_case::units::written;
use serde::Serialize;

/// Where values that need no run come from.
pub const GEOMETRY: &str = "geometry";

/// One report's values.
#[derive(Clone, Debug, Default, Serialize, PartialEq)]
pub struct Row {
    pub name: String,
    /// "N", "N m", "m²", … ("" for a number without one).
    pub unit: String,
    /// The latest value; None when there is none (no run yet, or no value for this report).
    pub latest: Option<f64>,
    /// Mean, minimum and maximum over the last quarter of the samples, or over the report's
    /// averaging window (`average_over`) when it has one.
    pub mean: Option<f64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    /// How many samples the mean, minimum and maximum are over.
    pub samples: usize,
    /// What its values are means over, for a report that averages them (`average_over`): "the last 10 s".
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mean_over: Option<String>,
    /// Step and physical time (s) of the latest value.
    pub step: Option<usize>,
    pub time: Option<f64>,
    /// Where the values come from: "run 3", "this run" (one not saved), "geometry" (a report
    /// that needs no run), or "" (no values yet).
    pub source: String,
    /// The reference values a coefficient divides by, with where each comes from.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference: Option<ReferenceValues>,
    /// Where the value stands at the end of the run, over its last fifth, as the advisor judges
    /// it: None with too few samples to tell, and for a report that needs no run.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub trend: Option<Trend>,
    /// How many of the run's last iterations that is over, where it is more than its last fifth.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub over: Option<usize>,
    /// How far apart its largest and smallest value there are, as a share of its mean (of the
    /// case's largest load for a force about zero, such as the lift of a symmetric body; for a
    /// temperature, of how far it has gone from the one the flow starts at).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub moves: Option<f64>,
    /// The same for a temperature, in steps of its unit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub moved: Option<f64>,
    /// The case's largest load of its kind, for a force or moment that is about zero beside it:
    /// `moves` is a share of that one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub about_zero_beside: Option<String>,
    /// A value of it under this is what the arithmetic leaves of nothing beside that load ([`Row::read`]).
    #[serde(skip)]
    pub nothing: f64,
    /// The force stands still, but the rest of the force on the part is on its way: "the force along Z
    /// moved by 7.1 % of the whole force". It has not settled then ([`Settling::rest`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rest: Option<String>,
    /// What the trend was judged by.
    #[serde(skip)]
    pub settling: Option<Settling>,
    /// Made or changed after the run: its one value is that of the flow the run ended with.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub made_after: bool,
    /// When a report the run does not sample yet gets values: [`NEXT_SAMPLE`], [`FROM_SOLUTION`]
    /// or [`NEXT_RUN`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pending: Option<&'static str>,
}

/// How small a force is beside the case's largest load when it is nothing: half of the last of the four
/// digits that one is written with.
const NOTHING: f64 = 5e-5;

impl Row {
    /// A value of the row as it is read: 0 for the lift of a ball that came out as -5.315e-7 N beside its drag.
    pub fn read(&self, v: f64) -> f64 {
        if v.abs() < self.nothing {
            0.0
        } else {
            v
        }
    }
}

/// When a report added or changed while the run goes gets values: the run samples it from its next
/// sample on, and its plots start there.
pub const NEXT_SAMPLE: &str = "starts at the next sample";
/// … one added or changed after a finite-volume run has ended: at once, from the solution the run
/// keeps, which takes a moment on a large mesh.
pub const FROM_SOLUTION: &str = "being worked out from the run's solution";
/// … or, what the run's solver cannot take as it goes (a force on named surfaces in a lattice
/// run that started without any), once the case runs again.
pub const NEXT_RUN: &str = "takes effect when the run restarts or resumes";

/// What [`Row::pending`] says of a report that a run which is over has no value of, and the fields
/// it saved cannot give.
pub const ANOTHER_RUN: &str = "gets a value from the next run";

fn finite(v: f64) -> Option<f64> {
    v.is_finite().then_some(v)
}

/// The rows of `reports` from `samples` (oldest first) of a run of `kind` with context `ctx`, the
/// values coming from `source` ("run 3"). Reports that need no run take their value from `ctx`,
/// whatever the samples.
pub fn rows(reports: &ObjectList<Report>, samples: &[Sample], ctx: Option<&ReportContext>, source: &str, end: impl Into<End>) -> Vec<Row> {
    let End { kind, ended } = end.into();
    let q = samples.len() * 3 / 4;
    let slots = crate::surface_reports::slots(reports);
    // every report's values through the run: statistics and running averages need them all
    let series = ctx.map(|c| fluidcraft::reports::Series::new(reports, samples, c));
    let settled = series.as_ref().map(|all| {
        let values: Vec<Vec<(f64, f64)>> = (0..reports.len()).map(|i| samples.iter().zip(all.at(i).iter()).map(|(x, v)| (x.time, *v)).collect()).collect();
        crate::advice::settling::settling_of(&reports.0, samples, &values, ended, ctx.and_then(|c| c.start))
    });
    reports
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let reference = ctx.and_then(|c| r.reference(c));
            // in the report's display unit
            let shown = fluidcraft::case::shown_as(reports, r);
            let value = |s: &Sample, c: &ReportContext| shown.of(r.value(s, c));
            let base = Row {
                name: r.name.clone(),
                unit: shown.unit.clone(),
                latest: None,
                mean: None,
                min: None,
                max: None,
                samples: 0,
                mean_over: r.average_over.as_ref().map(|w| w.describe()),
                step: None,
                time: None,
                source: String::new(),
                reference,
                trend: None,
                over: None,
                moves: None,
                moved: None,
                about_zero_beside: None,
                nothing: 0.0,
                rest: None,
                settling: None,
                made_after: false,
                pending: None,
            };
            match ctx {
                Some(c) if !r.needs_run() => {
                    let v = finite(value(&EMPTY, c));
                    Row { latest: v, mean: v, min: v, max: v, source: GEOMETRY.into(), ..base }
                }
                Some(_) if !samples.is_empty() => {
                    let last = samples.last().unwrap();
                    let series = series.as_ref().expect("with a context");
                    let all = series.at(i);
                    // over the report's averaging window, of its values before they are
                    // averaged; over the last quarter of the run without one
                    let window = match &r.average_over {
                        Some(w) => series.of_report(&Report { average_over: None, ..r.clone() })[w.first(samples)..].to_vec(),
                        None => all[q..].to_vec(),
                    };
                    let values: Vec<f64> = window.iter().map(|v| shown.of(*v)).filter(|v| v.is_finite()).collect();
                    let n = values.len();
                    let stat = |f: fn(f64, f64) -> f64, init: f64| (n > 0).then(|| values.iter().copied().fold(init, f));
                    let end = settled.iter().flatten().find(|s| s.report == r.name).filter(|s| s.spread.is_finite() && s.drift.is_finite());
                    Row {
                        latest: all.last().and_then(|v| finite(shown.of(*v))),
                        mean: (n > 0).then(|| values.iter().sum::<f64>() / n as f64),
                        min: stat(f64::min, f64::INFINITY),
                        max: stat(f64::max, f64::NEG_INFINITY),
                        samples: n,
                        step: Some(last.step),
                        time: Some(last.time),
                        source: source.into(),
                        trend: end.map(|s| s.trend(kind == RunKind::Steady)),
                        over: end.and_then(|s| s.over),
                        moves: end.map(|s| s.spread),
                        moved: end.and_then(|s| Some(shown.of(s.spread * s.change?) - shown.of(0.0))),
                        about_zero_beside: end.and_then(|s| Some(s.scale.as_ref()?.0.clone())),
                        nothing: end.and_then(|s| s.scale.as_ref()).map_or(0.0, |load| NOTHING * shown.of(load.1).abs()),
                        rest: end.filter(|s| s.own_trend(kind == RunKind::Steady) == Trend::Settled).and_then(Settling::rest_in_words),
                        settling: end.cloned(),
                        made_after: made_after(reports, &slots, i, samples, 0),
                        ..base
                    }
                }
                _ => base,
            }
        })
        .collect()
}

/// Whether report `i` was made or changed after the run that `samples` are of: of all of them, only
/// the last was taken for it, or for one that it uses.
fn made_after(reports: &ObjectList<Report>, slots: &[Option<Slot>], i: usize, samples: &[Sample], depth: usize) -> bool {
    // a loop of reports has no values at all; the case check says why
    let Some((last, before)) = samples.split_last().filter(|(_, before)| !before.is_empty() && depth < 16) else { return false };
    let r = &reports.0[i];
    if matches!(r.kind, ReportKind::Statistic { .. } | ReportKind::Expression { .. }) {
        return fluidcraft::reports::needs(r).iter().filter_map(|n| reports.find(n)).any(|o| made_after(reports, slots, o, samples, depth + 1));
    }
    slots[i].is_some_and(|s| s.held(last).is_some_and(f64::is_finite) && before.iter().all(|x| s.held(x).is_none()))
}

/// A sample with nothing in it, for reports that need none.
pub(crate) const EMPTY: Sample = Sample { step: 0, time: 0.0, force: [f64::NAN; 3], moment: [f64::NAN; 3], cd: f64::NAN, probes: [(0, f64::NAN); fluidcraft::case::MAX_PROBES], loads: [(0, f64::NAN); fluidcraft::case::MAX_SURFACE_REPORTS], courant: [f64::NAN; 2], surface_stats: Vec::new() };

/// What the session's run is called in the table: "run 3" for a run saved in the output
/// folder, "this run" otherwise.
pub fn run_label(s: &Session) -> String {
    if s.run_dir.is_some() {
        format!("run {}", s.run_number())
    } else {
        "this run".into()
    }
}

/// A run's reference values `run` with the values of the reports that need no run: the run's
/// own where it has them, else those of the part as it is now (`now`, a report added since the
/// run started); `now` alone without a run.
pub fn context_for(reports: &ObjectList<Report>, run: Option<ReportContext>, now: Option<ReportContext>) -> Option<ReportContext> {
    match (run, now) {
        (Some(c), Some(n)) => {
            let values: Vec<(&str, f64)> = reports.iter().filter(|r| !r.needs_run()).filter_map(|r| c.statics.get(&r.name).or(n.statics.get(&r.name)).map(|v| (r.name.as_str(), v))).collect();
            Some(c.with_statics(values))
        }
        (c, n) => c.or(n),
    }
}

/// The table of the session's case: from its run as far as it has gone, and reports that need
/// no run from the part's geometry, also before any run.
pub fn table(s: &Session) -> Vec<Row> {
    let Some(run) = s.run.as_ref() else { return rows(&s.case.reports_with_parameters(), &[], s.report_context().as_ref(), &run_label(s), s.case.solver.method.run_kind()) };
    run.progress(|p| run_rows(s, &run.spec, p))
}

/// The table of the session's case from a stored run `st` (its reports as they are now), "run 3"
/// the source of its values.
pub fn stored_rows(s: &Session, st: &crate::report::StoredRun) -> Vec<Row> {
    rows_for(&s.case, s.report_context(), st)
}

/// [`stored_rows`] for the reports of `case`. `now` has the values of those that need no run, where the run has not kept them.
pub(crate) fn rows_for(case: &Case, now: Option<ReportContext>, st: &crate::report::StoredRun) -> Vec<Row> {
    let ctx = context_for(&case.reports, st.ctx, now);
    let reports = case.as_run(&st.case).reports_with_parameters();
    let mut v = rows(&reports, &st.samples, ctx.as_ref(), &format!("run {}", st.manifest.run), End::of_stored(&st.case, &st.manifest));
    if let Some(last) = st.samples.last().filter(|_| v.iter().any(|r| r.latest.is_none())) {
        let (slots, lacking) = (crate::surface_reports::slots(&reports), st.lacking(case));
        for (row, slot) in v.iter_mut().zip(&slots).filter(|(row, _)| row.latest.is_none()) {
            let Some(slot) = slot.filter(|x| x.held(last).is_none()) else { continue };
            row.pending = Some(if lacking.as_ref().is_some_and(|(l, _)| l.has(slot)) { FROM_SOLUTION } else { ANOTHER_RUN });
        }
    }
    v
}

/// How the run that values are of ended, which decides what it takes for them to have settled.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct End {
    pub kind: RunKind,
    pub ended: Ended,
}

impl End {
    /// `reason` is what the run says ended it: a criterion of `stopping`, or several of them.
    pub fn of(kind: RunKind, stopping: &ObjectList<StopCriterion>, reason: Option<&str>) -> End {
        let limit = |c: &StopCriterion| matches!(c.kind, StopKind::Steps { .. } | StopKind::WallTime { .. });
        let met = |c: &StopCriterion| reason.is_some_and(|r| r == c.name || c.logic == Logic::And && r.contains(&c.name));
        let ended = match kind {
            RunKind::Steady if stopping.iter().any(|c| !limit(c) && met(c)) => Ended::AtRest,
            RunKind::Steady => Ended::Cut,
            RunKind::Transient | RunKind::Lattice => Ended::InTime,
        };
        End { kind, ended }
    }

    /// Of the stored run of `case` that `run` tells of.
    pub fn of_stored(case: &Case, run: &fluidcraft_case::results::RunManifest) -> End {
        End::of(case.solver.method.run_kind(), &case.stopping, run.reason.as_deref())
    }
}

impl From<RunKind> for End {
    /// Of a run that ended by itself.
    fn from(kind: RunKind) -> End {
        End { kind, ended: if kind == RunKind::Steady { Ended::AtRest } else { Ended::InTime } }
    }
}

/// How the run `spec` counts: iterations of a steady run, or steps in time.
pub fn kind_of(spec: &RunSpec) -> RunKind {
    spec.fv.as_ref().map_or(RunKind::Lattice, |f| f.case.solver.method.run_kind())
}

/// The rows of the session's reports from its run (`spec`, as far as `p` has gone), each that
/// has no value yet saying when it gets one ([`Waiting::pending`]).
pub fn run_rows(s: &Session, spec: &RunSpec, p: &Progress) -> Vec<Row> {
    let reports = s.case_of_run().reports_with_parameters();
    let ctx = context_for(&s.case.reports, p.ctx, s.report_context());
    let mut v = rows(&reports, &p.samples, ctx.as_ref(), &run_label(s), End::of(kind_of(spec), &s.case.stopping, p.reason.as_deref()));
    let waiting = Waiting { slots: crate::surface_reports::slots(&reports), reports: &reports, spec, p };
    for (i, row) in v.iter_mut().enumerate() {
        if row.latest.is_none() {
            row.pending = waiting.pending(i, 0);
        }
        // while the run goes, it is the first sample of a report added now
        row.made_after &= !p.state.active();
    }
    v
}

/// The reports of the session's run that have no value yet.
struct Waiting<'a> {
    reports: &'a ObjectList<Report>,
    /// Where a sample keeps the value of each.
    slots: Vec<Option<Slot>>,
    spec: &'a RunSpec,
    p: &'a Progress,
}

impl Waiting<'_> {
    /// When report `i` gets values from the run, while its latest sample was not taken for it: it
    /// was added or changed since ([`NEXT_SAMPLE`], or [`FROM_SOLUTION`] once the run has ended), or
    /// the run's solver cannot take it as it goes ([`NEXT_RUN`]). A statistic or an expression waits
    /// for what it uses. None when the run samples it, or needs not (a force on the whole part,
    /// worked out from the force the run samples at every step), or has no solution.
    fn pending(&self, i: usize, depth: usize) -> Option<&'static str> {
        let (p, r) = (self.p, self.reports.get(i)?);
        // a loop of reports has no values at all; the case check says why
        let last = p.samples.last().filter(|_| depth < 16 && (p.state.active() || p.can_go_on()))?;
        if matches!(r.kind, ReportKind::Statistic { .. } | ReportKind::Expression { .. }) {
            let waits: Vec<&str> = fluidcraft::reports::needs(r).iter().filter_map(|n| self.reports.find(n)).filter_map(|o| self.pending(o, depth + 1)).collect();
            return waits.iter().find(|w| **w == NEXT_RUN).or(waits.first()).copied();
        }
        let slot = self.slots[i]?;
        match &self.spec.fv {
            // the lattice gives no values on boundary faces (the report's panel says so), and finds
            // the part's named surfaces as a run starts that has reports on them
            None if r.needs_finite_volume(&self.spec.opts.carries.at_points()) => return None,
            None if r.surface_load().is_some() && fluidcraft::case::surface_load_specs(&self.spec.reports).is_empty() => return Some(NEXT_RUN),
            _ => {}
        }
        match slot.held(last) {
            Some(_) => None,
            None if p.can_go_on() && p.reports_taken < p.reports_given => Some(FROM_SOLUTION),
            None => Some(NEXT_SAMPLE),
        }
    }
}

/// A number as the table shows it: four significant digits, in powers of ten when very large or
/// small ("12.31", "0.002345", "1.234e-6").
pub fn number(v: f64) -> String {
    let a = v.abs();
    if a == 0.0 || !v.is_finite() {
        // (and no "-0")
        return format!("{}", v + 0.0);
    }
    if !(1e-3..1e6).contains(&a) {
        return format!("{v:.3e}");
    }
    let digits = (3 - a.log10().floor() as i32).max(0) as usize;
    format!("{v:.digits$}")
}

/// One report's value in words, for the output: "Drag force = 12.31 N (run 3, step 4000)".
pub fn line(r: &Row) -> String {
    let unit = if r.unit.is_empty() { String::new() } else { format!(" {}", r.unit) };
    match (r.latest, r.step) {
        (Some(v), Some(step)) => format!("{} = {}{unit} ({}, step {step})", r.name, number(r.read(v)), r.source),
        (Some(v), None) => format!("{} = {}{unit} (from the {})", r.name, number(v), r.source),
        _ if r.source.is_empty() => format!("{}: no value yet (run the case)", r.name),
        _ => format!("{}: no value ({})", r.name, r.source),
    }
}

/// A share as a percentage to read: "0.4 %", "9 %".
fn percent(x: f64) -> String {
    let p = 100.0 * x;
    match p {
        _ if p < 0.1 => "less than 0.1 %".into(),
        _ if p < 9.95 => format!("{p:.1} %"),
        _ => format!("{p:.0} %"),
    }
}

/// The load that `r` is about zero beside, when it moves by little of that one: it is on its way to
/// no other value, so there is nothing to wait for.
pub(crate) fn about_zero(r: &Row) -> Option<&str> {
    let moves = r.trend.is_some_and(|t| t != Trend::Settled) && r.moves.is_some_and(|m| m < fluidcraft_advisor::SWINGS_BESIDE_THE_ANSWER);
    r.about_zero_beside.as_deref().filter(|_| moves)
}

/// Its value is not final: it was on its way to another one when the run ended.
pub fn on_its_way(r: &Row) -> bool {
    r.trend == Some(Trend::Changing) && about_zero(r).is_none()
}

/// Where a report stands, in a word or two: "settled", "swings by 9 %", "about zero", "still
/// changing", "made after the run"; empty when there is nothing to judge by.
pub fn trend_words(r: &Row) -> String {
    match (r.trend, moves_by(r)) {
        (Some(Trend::Settled), _) => "settled".into(),
        (Some(Trend::Swings), Some(by)) if r.mean_over.is_some() => format!("moves by {by}"),
        _ if about_zero(r).is_some() => "about zero".into(),
        (Some(Trend::Swings), Some(by)) => format!("swings by {by}"),
        (Some(Trend::Swings), None) => "swings".into(),
        (Some(Trend::Changing), _) => "still changing".into(),
        (None, _) if r.made_after => "made after the run".into(),
        (None, _) => String::new(),
    }
}

/// How much a report still moves at the end of the run: "1.2 %", for a temperature "0.93 K".
pub(crate) fn moves_by(r: &Row) -> Option<String> {
    r.moved.map(|step| fluidcraft_advisor::degrees(step, &r.unit)).or_else(|| r.moves.map(percent))
}

/// A report's value to read at a glance: "1.139", "12.31 N"; for one that swings its mean with how
/// far it goes to either side, "1.139 ± 0.052" (one that averages its values is a mean already).
pub fn at_a_glance(r: &Row) -> Option<String> {
    let unit = if r.unit.is_empty() { String::new() } else { format!(" {}", r.unit) };
    match (r.trend, r.mean, r.min.zip(r.max)) {
        (Some(Trend::Swings), Some(mean), Some((lo, hi))) if r.mean_over.is_none() && (r.read(mean) != 0.0 || r.read(0.5 * (hi - lo)) != 0.0) => {
            let (mean, (half, digits)) = (r.read(mean), two_digits(0.5 * (hi - lo)));
            // the mean to the digit the swing is given to
            let mean = digits.filter(|_| mean.abs() < 1e6).map_or_else(|| number(mean), |d| format!("{mean:.d$}"));
            Some(format!("{mean} ± {half}{unit}"))
        }
        _ => r.latest.map(|v| format!("{}{unit}", number(r.read(v)))),
    }
}

/// `v` with two significant digits, "0.052", "1.3", "120", "0.00062", and how many decimals that has
/// (none for a number too small or too large to write out).
fn two_digits(v: f64) -> (String, Option<usize>) {
    if !(1e-5..1e6).contains(&v.abs()) {
        return (format!("{v:.1e}"), None);
    }
    let v: f64 = format!("{v:.1e}").parse().unwrap_or(v);
    let decimals = (1 - v.abs().log10().floor() as i32).max(0) as usize;
    (format!("{v:.decimals$}"), Some(decimals))
}

/// Exactly the same at every step, as the side force of a flow in two dimensions is: 0. (With no
/// size of its own to judge it by, it has no trend.)
pub(crate) fn constant(r: &Row) -> bool {
    r.samples >= 10 && r.min == r.max
}

/// Where a report stands at the end of the run, in a sentence; `going`: the run is not there yet.
pub fn in_words(r: &Row, going: bool) -> String {
    let moves = moves_by(r).unwrap_or_else(|| percent(0.0));
    let over = fluidcraft_advisor::judged_over(r.over);
    let swings = r.trend == Some(Trend::Swings);
    match r.trend {
        _ if going => "So far: the run is not at its end yet.".into(),
        Some(_) if swings && r.mean_over.is_some() => format!("Its mean over {} moved by {moves} over {over}.", r.mean_over.as_deref().unwrap_or_default()),
        Some(Trend::Settled) => match &r.about_zero_beside {
            // (a share of the load it is judged beside, of which it is next to nothing itself)
            Some(load) => format!("Settled, about zero: over {over} it moved by {moves} of \"{load}\"."),
            None => format!("Settled: it moved by {moves} over {over}."),
        },
        Some(_) if about_zero(r).is_some() => format!("About zero: over {over} it moved by {moves} of \"{}\".", about_zero(r).unwrap_or_default()),
        Some(Trend::Swings) => format!("It swings by {moves} and does not settle on one value: this is its mean."),
        Some(Trend::Changing) if r.rest.is_some() => format!("Not settled: it stands still, but {} over {over}.", r.rest.as_deref().unwrap_or_default()),
        Some(Trend::Changing) => format!("Not settled: it still moved by {moves} over {over}."),
        None if constant(r) => "The same at every step.".into(),
        None if r.made_after => "Made or changed after the run: this is its value in the flow the run ended with.".into(),
        None => "Too few steps to tell whether it has settled.".into(),
    }
}

/// A report's name and its value at a glance: "Drag coefficient", "1.139".
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct Found {
    pub report: String,
    pub value: String,
}

/// What a run found, to read at a glance.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Answer {
    /// What the flow is asked for ([`Case::flow_report`]), then the force behind it: the drag
    /// coefficient and the drag force; or how warm the fluid inside the parts leaves, beside the
    /// pressure it loses. Then how warm the solids are, or first of all when one of them
    /// makes heat ([`Case::solid_temperatures`]): the first of these is [`Case::headline_report`].
    /// Of a fire in still air what is measured in the flow, in place of the forces.
    pub values: Vec<Found>,
    /// How far the solid that makes heat is over the flow that comes in ([`Over`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub over: Option<String>,
    /// How the flow divides between the openings it leaves through ([`divided`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub divided: Option<String>,
    /// Where the first of them stands at the end of the run; none when the flow is wrong.
    pub trend: Option<Trend>,
    /// The same in a sentence, or that the flow is wrong.
    pub in_words: String,
    /// The solver found that the flow behind the values cannot be ([`EnergySpot`]): they are no answer
    /// to use, however still they stand.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub wrong: bool,
}

impl Answer {
    /// The values in a line: "Drag coefficient 1.139, Drag force 12.31 N".
    pub fn line(&self) -> String {
        self.values.iter().map(|f| format!("{} {}", f.report, f.value)).collect::<Vec<_>>().join(", ")
    }
}

/// What is wrong with a flow that holds more energy at `e` than it can: "the flow is wrong in 12 cells,
/// which hold up to 246 times more energy than what drives it", or that it leaves with more than it came
/// in with; in Norwegian with `nb`.
pub fn wrong_in_words(e: &EnergySpot, nb: bool) -> String {
    if let (0, Some(g)) = (e.cells, e.gained) {
        let share = format!("{:.0} %", 100.0 * g);
        return match nb {
            false => format!("the flow leaves with more energy than it came in with, by {share} of what drives it"),
            true => format!("strømmen går ut med mer energi enn den kom inn med, {share} av det som driver den"),
        };
    }
    let times = format!("{:.0}", e.times);
    match (e.cells, nb) {
        (0 | 1, false) => format!("the flow is wrong in one cell, which holds {times} times more energy than what drives it"),
        (n, false) => format!("the flow is wrong in {n} cells, which hold up to {times} times more energy than what drives it"),
        (0 | 1, true) => format!("strømmen er feil i én celle, som har {times} ganger mer energi enn det som driver den"),
        (n, true) => format!("strømmen er feil i {n} celler, som har opptil {times} ganger mer energi enn det som driver den"),
    }
}

/// What the run behind `rows` (of `case`'s reports) found; `going`: it is not at its end yet, and
/// `wrong`: where the flow it ended with cannot be as it is. None before it has a value.
pub fn answer(case: &Case, rows: &[Row], going: bool, wrong: Option<&EnergySpot>) -> Option<Answer> {
    const TEMPERATURES: usize = 2;
    const MEASURED: usize = 3;
    let mut names: Vec<&str> = crate::still_air::measured(case).into_iter().take(MEASURED).map(|r| r.name.as_str()).collect();
    if let Some(head) = case.flow_report().filter(|_| names.is_empty()) {
        names.push(&head.name);
        // the force a coefficient stands for: the same load on the same surfaces, in newtons
        if let ReportKind::ForceCoefficient { direction, .. } = &head.kind {
            let same = |r: &&Report| matches!(&r.kind, ReportKind::Force { direction: d, .. } if d == direction) && r.surfaces == head.surfaces && r.part == head.part;
            names.extend(case.reports.iter().find(same).map(|r| r.name.as_str()));
        }
    }
    names.extend(case.outlet_temperature().map(|r| r.name.as_str()));
    let warm = case.solid_temperatures();
    let hot: Vec<&str> = warm.iter().filter(|w| w.1).chain(warm.iter().filter(|w| !w.1)).take(TEMPERATURES).map(|w| w.0.name.as_str()).collect();
    names.retain(|n| !hot.contains(n));
    let at = if warm.iter().any(|w| w.1) { 0 } else { names.len() };
    names.splice(at..at, hot);
    if names.is_empty() {
        names.extend(case.reports.iter().find(|r| r.needs_run()).map(|r| r.name.as_str()));
    }
    let mut found = names.iter().filter_map(|n| rows.iter().find(|r| r.name == *n)).filter_map(|r| Some((r, Found { report: r.name.clone(), value: at_a_glance(r)? }))).peekable();
    let first = found.peek()?.0;
    let wrong = wrong.filter(|_| !going);
    let (trend, in_words) = match wrong {
        Some(e) => (None, format!("Do not use this answer: {}.", wrong_in_words(e, false))),
        None => (first.trend, in_words(first, going)),
    };
    let divided = divided(case, rows).map(|d| divided_in_words(&d, false));
    Some(Answer { trend, in_words, wrong: wrong.is_some(), over: over(case, first).map(|o| o.in_words(false)), divided, values: found.map(|f| f.1).collect() })
}

/// How the flow inside the parts divides between the openings it leaves through, where there are several and each has a
/// report of how much goes through it: their names, each with its share. None where one of them draws fluid in.
pub fn divided(case: &Case, rows: &[Row]) -> Option<Vec<(String, f64)>> {
    let outlets = case.fluid_inside().then(|| case.outlets()).filter(|o| o.len() > 1)?;
    let of_all = |stat: SurfaceStat| {
        let through = |o: &String| {
            let of = |r: &&Report| matches!(&r.kind, ReportKind::Surface { statistic, parts, .. } if *statistic == stat && parts.as_slice() == std::slice::from_ref(o));
            let r = case.reports.iter().find(of)?;
            let row = rows.iter().find(|x| x.name == r.name)?;
            let v = if row.trend == Some(Trend::Swings) { row.mean } else { row.latest }?;
            Some((fluidcraft::model::short_name(o).to_string(), fluidcraft::case::shown_as(&case.reports, r).si(v)))
        };
        outlets.iter().map(through).collect::<Option<Vec<_>>>()
    };
    let flows = of_all(SurfaceStat::VolumeFlow).or_else(|| of_all(SurfaceStat::MassFlow))?;
    let all: f64 = flows.iter().map(|f| f.1).sum();
    (all > 0.0 && flows.iter().all(|f| f.1 >= 0.0)).then(|| flows.into_iter().map(|(name, v)| (name, v / all)).collect())
}

/// [`divided`] in words: "28 % leaves through Opening 2, 26 % through Opening 3 and 46 % through Opening 4"; of many only
/// the least and the most. In Norwegian with `nb`.
pub fn divided_in_words(shares: &[(String, f64)], nb: bool) -> String {
    const EACH: usize = 6;
    let percent = |x: f64| format!("{:.0} %", 100.0 * x);
    let by = |a: &&(String, f64), b: &&(String, f64)| a.1.total_cmp(&b.1);
    if let (true, Some(least), Some(most)) = (shares.len() > EACH, shares.iter().min_by(by), shares.iter().max_by(by)) {
        let (least, most, n) = (format!("{} ({})", percent(least.1), least.0), format!("{} ({})", percent(most.1), most.0), shares.len());
        return if nb { format!("{least} til {most} går ut gjennom hver av de {n} åpningene") } else { format!("{least} to {most} leaves through each of the {n} openings") };
    }
    let (leaves, through, and) = if nb { ("går ut gjennom", "gjennom", "og") } else { ("leaves through", "through", "and") };
    let each: Vec<String> = shares.iter().enumerate().map(|(i, (name, x))| format!("{} {} {name}", percent(*x), if i == 0 { leaves } else { through })).collect();
    match each.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} {and} {last}", rest.join(", ")),
        _ => each.concat(),
    }
}

/// How far the solid that makes heat is over the flow that comes in, as a heat sink's data sheet gives
/// it, in steps of the unit the temperature is shown in.
#[derive(Clone, Debug, PartialEq)]
pub struct Over {
    pub rise: f64,
    /// For each watt, when the solid makes all the heat there is.
    pub each: Option<f64>,
    pub unit: String,
}

impl Over {
    /// "32.4 °C over the flow that comes in (3.24 °C/W)", in Norwegian with `nb`.
    pub fn in_words(&self, nb: bool) -> String {
        let number = |v: f64| if nb { number(v).replace('.', ",") } else { number(v) };
        let each = self.each.map_or_else(String::new, |v| format!(" ({} {}/W)", number(v), self.unit));
        format!("{} {} over {}{each}", number(self.rise), self.unit, if nb { "strømmen som kommer inn" } else { "the flow that comes in" })
    }
}

/// [`Over`] for the report `row` of how hot a solid that makes heat gets; None for any other report.
pub fn over(case: &Case, row: &Row) -> Option<Over> {
    let hot = case.solid_temperatures().into_iter().find(|t| t.1 && t.0.name == row.name)?.0;
    let given = case.setup.regions.get(0).and_then(|r| r.main_inlet()).and_then(|b| match b.thermal {
        Some(ThermalBc::Temperature { value }) => Some(value),
        _ => None,
    });
    let shown = fluidcraft::case::shown_as(&case.reports, hot);
    let value = if row.trend == Some(Trend::Swings) { row.mean } else { row.latest }?;
    let rise = value - shown.of(given.or_else(|| case.start_temperature())?);
    let mut heat = case.setup.solids.iter().filter(|s| s.makes_heat()).map(|s| s.heat_source);
    let each = match (heat.next().flatten(), heat.next()) {
        (Some(HeatSource::Total { value }), None) => Some(rise / value),
        _ => None,
    };
    (rise > 0.0).then_some(Over { rise, each, unit: shown.unit })
}

/// [`answer`] for the session's run as far as it has gone.
pub fn run_answer(s: &Session) -> Option<Answer> {
    s.run.as_ref()?.progress(|p| answer(&s.case, &run_rows(s, &s.run.as_ref()?.spec, p), p.state.active(), p.energy_spot.as_ref()))
}

/// The column headings of [`text`].
pub const HEADINGS: [&str; 10] = ["Report", "Latest", "Mean", "Minimum", "Maximum", "Unit", "Samples", "Source", "Reference values", "At the end of the run"];

/// A coefficient's reference values in words: "A = 0.785 m² (frontal area along X), U = 10 m/s
/// (inlet), ρ = 1.2 kg/m³ (fluid)".
pub fn reference_words(r: &ReferenceValues) -> String {
    let mut s = format!("A = {} ({})", written(r.area, "m²", number), r.area_from);
    if let (Some(l), Some(from)) = (r.length, &r.length_from) {
        s += &format!(", L = {} ({from})", written(l, "m", number));
    }
    s += &format!(", U = {} ({}), ρ = {} kg/m³ ({})", written(r.speed, "m/s", number), r.speed_from, number(r.density), r.density_from);
    s
}

/// The table as text, a line per report under [`HEADINGS`], the fields joined by `sep`: a tab
/// for the clipboard (pastes into a spreadsheet), a comma for a CSV file (fields with a comma
/// or a quote quoted). Numbers in full precision.
pub fn text(rows: &[Row], sep: char) -> String {
    let field = |s: String| if sep == ',' && (s.contains(',') || s.contains('"')) { format!("\"{}\"", s.replace('"', "\"\"")) } else { s };
    let num = |v: Option<f64>| v.map(|v| format!("{v}")).unwrap_or_default();
    let mut out = HEADINGS.join(&sep.to_string());
    out.push('\n');
    for r in rows {
        let cells = [
            r.name.clone(),
            num(r.latest),
            num(r.mean),
            num(r.min),
            num(r.max),
            r.unit.clone(),
            r.samples.to_string(),
            r.source.clone(),
            r.reference.as_ref().map(reference_words).unwrap_or_default(),
            trend_words(r),
        ];
        out += &cells.into_iter().map(field).collect::<Vec<_>>().join(&sep.to_string());
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::{Report, ReportKind};

    fn sample(step: usize, fx: f64) -> Sample {
        Sample { step, time: step as f64 * 0.1, force: [fx, 0.0, 0.0], ..EMPTY }
    }

    #[test]
    fn a_hot_part_is_told_over_the_flow_that_comes_in() {
        let sink = Over { rise: 32.42, each: Some(3.242), unit: "°C".into() };
        assert_eq!(sink.in_words(false), "32.42 °C over the flow that comes in (3.242 °C/W)");
        assert_eq!(sink.in_words(true), "32,42 °C over strømmen som kommer inn (3,242 °C/W)");
        assert_eq!(Over { each: None, ..sink }.in_words(false), "32.42 °C over the flow that comes in");
    }

    /// A steady run that ended by what it came to is judged by its last fifth, or by the stretch such a
    /// criterion watches where the fifth is longer; one that you or its limit ended has to have stood
    /// still for as long as that.
    #[test]
    fn a_run_that_was_cut_short_is_judged_over_more_of_it() {
        let mut stopping = ObjectList::default();
        for (name, logic, kind) in [
            ("Maximum steps", Logic::Or, StopKind::Steps { steps: 60 }),
            ("Residual limit", Logic::Or, StopKind::Residual { equations: vec![], below: 1e-5 }),
            ("An hour", Logic::And, StopKind::WallTime { seconds: 3600.0 }),
            ("Low residuals", Logic::And, StopKind::Residual { equations: vec![], below: 1e-3 }),
        ] {
            stopping.add(StopCriterion { name: name.into(), logic, ..StopCriterion::new(kind) });
        }
        let ended = |kind: RunKind, reason: Option<&str>| End::of(kind, &stopping, reason).ended;
        for (reason, so) in [("Maximum steps", Ended::Cut), ("Residual limit", Ended::AtRest), ("An hour and Low residuals", Ended::AtRest), ("stopped by the user", Ended::Cut)] {
            assert_eq!((ended(RunKind::Steady, Some(reason)), ended(RunKind::Lattice, Some(reason))), (so, Ended::InTime), "{reason}");
        }
        assert_eq!(ended(RunKind::Steady, None), Ended::Cut);
        // a drag that rests for its last fifth only
        let mut reports = ObjectList::default();
        reports.add(Report::force("Drag force", [1.0, 0.0, 0.0]));
        let samples: Vec<Sample> = (1..=60).map(|k| sample(k, 10.0 + 0.5 * (45_usize.saturating_sub(k)) as f64)).collect();
        let ctx = ReportContext::new(2.0, 1.0, 0.5, 1.0);
        let row = |end: End| rows(&reports, &samples, Some(&ctx), "run 3", end).remove(0);
        let (whole, short) = (row(RunKind::Steady.into()), row(End::of(RunKind::Steady, &stopping, Some("Maximum steps"))));
        assert_eq!((trend_words(&whole).as_str(), whole.over), ("settled", None));
        assert_eq!((trend_words(&short).as_str(), short.over), ("still changing", Some(30)));
        assert!(in_words(&short, false).ends_with("over the last 30 iterations."), "{}", in_words(&short, false));
        // a car's drag that went off once more and came back, 130 iterations before a criterion on it
        // ended the run: the last fifth has the end of that too
        let samples: Vec<Sample> = (1..=850).map(|k| sample(k, 750.0 + 0.3 * (720_usize.saturating_sub(k)) as f64)).collect();
        let row = |reason: &str| rows(&reports, &samples, Some(&ctx), "run 1", End::of(RunKind::Steady, &stopping, Some(reason))).remove(0);
        assert_eq!(in_words(&row("Residual limit"), false), "Settled: it moved by less than 0.1 % over the last 100 iterations.");
        assert_eq!(in_words(&row("Maximum steps"), false), "Not settled: it still moved by 1.6 % over the last fifth of the run.");
    }

    #[test]
    fn rows_have_the_last_quarters_statistics() {
        let mut reports = ObjectList::default();
        reports.add(Report::force("Drag force", [1.0, 0.0, 0.0]));
        reports.add(Report::coefficient("Drag coefficient", [1.0, 0.0, 0.0]));
        reports.add(Report::frontal_area("Frontal area X", [1.0, 0.0, 0.0]));
        let samples: Vec<Sample> = (1..=8).map(|k| sample(k * 10, k as f64)).collect();
        let ctx = ReportContext::new(2.0, 1.0, 0.5, 1.0).with_statics([("Frontal area X", 0.5)]);
        let rows = rows(&reports, &samples, Some(&ctx), "run 3", RunKind::Lattice);
        let f = &rows[0];
        assert_eq!((f.latest, f.mean, f.min, f.max, f.samples, f.step), (Some(8.0), Some(7.5), Some(7.0), Some(8.0), 2, Some(80)));
        assert_eq!(line(f), "Drag force = 8.000 N (run 3, step 80)");
        // q A = ½ · 2 · 1² · 0.5
        assert_eq!(rows[1].latest, Some(16.0));
        assert_eq!(rows[1].reference.as_ref().unwrap().area_from, "frontal area along X");
        assert_eq!(line(&rows[2]), "Frontal area X = 0.5000 m² (from the geometry)");
        assert!(matches!(reports.by_name("Frontal area X").unwrap().kind, ReportKind::FrontalArea { .. }));
        // without samples only what needs no run has a value
        let none = super::rows(&reports, &[], Some(&ctx), "run 3", RunKind::Lattice);
        assert_eq!((none[0].latest, none[0].source.as_str()), (None, ""));
        assert_eq!(none[2].latest, Some(0.5));
        assert_eq!(line(&none[0]), "Drag force: no value yet (run the case)");
    }

    #[test]
    fn text_is_tab_separated_or_csv() {
        let mut reports = ObjectList::default();
        reports.add(Report::force("Drag, total", [1.0, 0.0, 0.0]));
        let rows = rows(&reports, &[sample(1, 2.5)], Some(&ReportContext::new(1.0, 1.0, 1.0, 1.0)), "this run", RunKind::Lattice);
        let tsv = text(&rows, '\t');
        assert!(tsv.starts_with("Report\tLatest\tMean"), "{tsv}");
        assert!(tsv.contains("Drag, total\t2.5\t2.5\t2.5\t2.5\tN\t1\tthis run\t\t\n"), "{tsv}");
        assert!(text(&rows, ',').contains("\"Drag, total\",2.5"));
    }

    /// The rows of a new case's reports after `n` iterations with the force `fx` at each.
    fn after(n: usize, fx: impl Fn(usize) -> f64) -> (Case, Vec<Row>) {
        let case = Case::starting(Default::default());
        let samples: Vec<Sample> = (1..=n).map(|k| Sample { step: k, time: k as f64, force: [fx(k), 0.0, 0.0], ..EMPTY }).collect();
        // ½ ρ U² A = 10 N
        let ctx = ReportContext::new(2.0, 1.0, 10.0, 1.0);
        let v = rows(&case.reports, &samples, Some(&ctx), "run 1", RunKind::Steady);
        (case, v)
    }

    #[test]
    fn the_answer_of_a_run_says_the_drag_and_whether_it_has_settled() {
        let get = |(case, rows): (Case, Vec<Row>), going: bool| answer(&case, &rows, going, None);
        let settled = |k: usize| 11.39 * (1.0 + (-(k as f64) / 20.0).exp());
        let a = get(after(300, settled), false).unwrap();
        assert_eq!((a.line().as_str(), a.trend), ("Drag coefficient 1.139, Drag force 11.39 N", Some(Trend::Settled)));
        assert_eq!(a.in_words, "Settled: it moved by less than 0.1 % over the last fifth of the run.");
        // a flow that sheds vortices: the mean, and how far it goes to either side
        let a = get(after(300, |k| 10.0 + 0.5 * (k as f64 * 0.9).sin()), false).unwrap();
        assert_eq!((a.values[0].value.as_str(), a.trend), ("0.999 ± 0.049", Some(Trend::Swings)), "{a:?}");
        assert_eq!(a.in_words, "It swings by 9.7 % and does not settle on one value: this is its mean.");
        // on its way: the latest value, and a warning
        let a = get(after(300, |k| 10.0 + 0.01 * k as f64), false).unwrap();
        assert_eq!((a.values[0].value.as_str(), a.trend), ("1.300", Some(Trend::Changing)));
        assert!(a.in_words.starts_with("Not settled: it still moved by 4.6 %"), "{a:?}");
        // a few steps tell nothing, and a run that goes on is not at its end
        let a = get(after(20, settled), false).unwrap();
        assert_eq!((a.trend, a.in_words.as_str()), (None, "Too few steps to tell whether it has settled."));
        assert!(get(after(300, settled), true).unwrap().in_words.starts_with("So far"));
        assert!(get(after(0, settled), false).is_none(), "no value before the first step");
    }

    /// A fire in still air: how warm it is over it and how fast the air rises lead what the run found, as the means that they are, and the
    /// forces on the part are not told. In a wind they are.
    #[test]
    fn a_fire_in_still_air_is_told_by_what_rises() {
        let mut s = crate::Session::default();
        let shape = serde_json::json!({"type": "box", "min": [-0.3, -0.3, 1.1], "max": [0.3, 0.3, 1.9]});
        for (id, p) in [
            ("parts.add", serde_json::json!({"name": "Bin", "source": {"type": "box", "size": [1.0, 1.0, 1.0]}})),
            ("fire.set", serde_json::json!({"physics": "Fluid", "fire": {"name": "Bin", "shape": shape, "hrr": {"type": "constant", "hrr": 1e5}}})),
            ("case.still_air", serde_json::json!({"ground": true, "seconds": 20.0})),
        ] {
            crate::execute(&mut s, id, p).unwrap_or_else(|e| panic!("{id}: {e:?}"));
        }
        let case = &s.case;
        let key = |name: &str| case.reports.by_name(name).and_then(Report::solver_key).unwrap();
        let (warm, fast) = (key("Temperature over the fire"), key("Upward speed over the fire"));
        // it puffs twice in a second, by a third to either side, and its mean gets less by 0.25 % in each
        let puff = |t: f64| 1.0 + (4.0 * std::f64::consts::PI * t).sin() / 3.0 - 0.0025 * t;
        let sample = |k: usize| {
            let t = 0.05 * k as f64;
            Sample { step: k, time: t, force: [1e-3 * (7.0 * t).sin(), 0.0, 1e-4 * t], surface_stats: vec![(warm, 300.0 + 200.0 * puff(t)), (fast, 4.0 * puff(t))], ..EMPTY }
        };
        let samples: Vec<Sample> = (1..=400).map(sample).collect();
        let ctx = ReportContext::new(1.2, 1.0, 1.0, 1.0).starting_at(Some(293.15));
        let rows = rows(&case.reports, &samples, Some(&ctx), "run 1", RunKind::Transient);
        let row = |name: &str| rows.iter().find(|r| r.name == name).unwrap();
        assert_eq!((row("Temperature over the fire").mean_over.as_deref(), row("Drag force").mean_over.as_deref()), (Some("the last 10 s"), None));
        let a = answer(case, &rows, false, None).unwrap();
        assert_eq!(a.line(), "Temperature over the fire 492.5 K, Upward speed over the fire 3.850 m/s");
        assert_eq!((a.trend, a.in_words.as_str()), (Some(Trend::Swings), "Its mean over the last 10 s moved by 2.5 K over the last fifth of the run."));
        assert_eq!(trend_words(row("Temperature over the fire")), "moves by 2.5 K");
        // the same reports in a wind
        let inlet = serde_json::json!({"region": "Tunnel", "name": "Inlet", "kind": {"type": "inlet", "speed": 2.0, "direction": [1.0, 0.0, 0.0]}});
        crate::execute(&mut s, "boundary.set", inlet).unwrap();
        assert!(answer(&s.case, &rows, false, None).unwrap().line().starts_with("Drag coefficient "));
    }

    /// A chip in the wind: how hot it gets leads what the run found, and is told in kelvin; without
    /// heat of its own the solid's temperature follows the drag.
    #[test]
    fn a_solid_that_makes_heat_is_what_the_run_is_for() {
        let mut case = Case::starting(Default::default());
        case.setup.physics.0[0].energy = Some(serde_json::from_value(serde_json::json!({"initial_temperature": 293.15})).unwrap());
        case.setup.solids.add(
            serde_json::from_value(
                serde_json::json!({"name": "Chip", "shape": {"type": "part", "part": "Chip"}, "material": "Copper", "heat_source": {"type": "total", "value": 5.0}}),
            )
            .unwrap(),
        );
        case.reports.add(Report::highest_temperature("Chip"));
        let key = case.reports.by_name("Highest temperature of Chip").and_then(Report::solver_key).unwrap();
        // it warms up from 20 °C, by 30 K for a time constant of 25 iterations
        let warm = |k: usize| 325.0 - 31.85 * (-(k as f64) / 25.0).exp();
        let ctx = ReportContext::new(2.0, 1.0, 10.0, 1.0).starting_at(Some(293.15));
        let at = |case: &Case, n: usize| {
            let samples: Vec<Sample> = (1..=n).map(|k| Sample { step: k, time: k as f64, force: [11.39, 0.0, 0.0], surface_stats: vec![(key, warm(k))], ..EMPTY }).collect();
            answer(case, &rows(&case.reports, &samples, Some(&ctx), "run 1", RunKind::Steady), false, None).unwrap()
        };
        let names = |a: &Answer| a.values.iter().map(|f| f.report.clone()).collect::<Vec<_>>();
        let a = at(&case, 80);
        assert_eq!((names(&a), a.values[0].value.as_str()), (vec!["Highest temperature of Chip".to_string(), "Drag coefficient".into(), "Drag force".into()], "323.7 K"));
        assert_eq!((a.trend, a.in_words.as_str()), (Some(Trend::Changing), "Not settled: it still moved by 1.1 K over the last fifth of the run."));
        let a = at(&case, 200);
        assert_eq!((a.trend, a.in_words.as_str()), (Some(Trend::Settled), "Settled: it moved by 0.04 K over the last fifth of the run."));
        // with how far it is over the air, and that for each of its 5 W while it makes all the heat
        assert_eq!(a.over.as_deref(), Some("31.84 K over the flow that comes in (6.368 K/W)"));
        let second = fluidcraft_case::solid::Solid { name: "Board".into(), ..case.setup.solids.0[0].clone() };
        case.setup.solids.add(second);
        assert_eq!(at(&case, 200).over.as_deref(), Some("31.84 K over the flow that comes in"));
        case.setup.solids.0.pop();
        // not heated: the drag leads
        case.setup.solids.0[0].heat_source = None;
        assert_eq!(names(&at(&case, 200)), ["Drag coefficient", "Drag force", "Highest temperature of Chip"]);
        assert_eq!(at(&case, 200).over, None);
        // a report of something else in the solid, or of a temperature in the air, is not among them
        case.reports.0.last_mut().unwrap().kind = Report::highest_temperature("Tunnel").kind;
        assert_eq!(names(&at(&case, 200)), ["Drag coefficient", "Drag force"]);
    }

    /// The drag of a car with a steep rear stood still for 100 iterations with the lift on its way down: it had not
    /// settled, and went on to another value.
    #[test]
    fn a_drag_has_not_settled_while_the_lift_is_on_its_way() {
        let case = Case::starting(Default::default());
        let ctx = ReportContext::new(2.0, 1.0, 10.0, 1.0);
        let at_the_end = |lift: &dyn Fn(f64) -> f64, kind: RunKind| {
            let samples: Vec<Sample> = (1..=400).map(|k| Sample { step: k, time: k as f64, force: [10.0 + 0.001 * (k % 3) as f64, 0.0, lift(k as f64)], ..EMPTY }).collect();
            let v = rows(&case.reports, &samples, Some(&ctx), "run 1", kind);
            (answer(&case, &v, false, None).unwrap(), v)
        };
        let (a, v) = at_the_end(&|k| 12.0 - 0.01 * k, RunKind::Steady);
        assert_eq!(a.trend, Some(Trend::Changing));
        // 0.79 N of the 13.1 N it all is
        assert_eq!(a.in_words, "Not settled: it stands still, but the force along Z moved by 6.0 % of the whole force over the last fifth of the run.");
        let drag = v.iter().find(|r| r.name == "Drag force").unwrap();
        assert!(on_its_way(drag) && trend_words(drag) == "still changing" && drag.moves.unwrap() < 0.001, "{drag:?}");
        // one that swings about a mean leaves the drag as it is, and so does one that moves a little
        for lift in [&(|k: f64| 4.0 + (0.4 * k).sin()) as &dyn Fn(f64) -> f64, &|k| 8.0 - 0.001 * k] {
            assert_eq!(at_the_end(lift, RunKind::Steady).0.trend, Some(Trend::Settled));
        }
        // a run in time is judged by the mean of each load alone
        assert_eq!(at_the_end(&|k| 12.0 - 0.01 * k, RunKind::Transient).0.trend, Some(Trend::Settled));
    }

    #[test]
    fn a_lift_about_zero_is_judged_beside_the_drag() {
        let (_, rows) = after(300, |_| 10.0);
        let lift = rows.iter().find(|r| r.name == "Lift force").unwrap();
        assert_eq!((lift.latest, lift.trend), (Some(0.0), None), "{lift:?}");
        assert_eq!(in_words(lift, false), "The same at every step.", "300 steps are not too few");
        let words = |trend, moves| trend_words(&Row { trend, moves, ..lift.clone() });
        assert_eq!(
            [words(Some(Trend::Settled), Some(0.001)), words(Some(Trend::Swings), Some(0.094)), words(Some(Trend::Changing), Some(0.2)), words(None, None)],
            ["settled", "swings by 9.4 %", "still changing", ""]
        );
        // beside the drag it is nothing, unless it swings by much of that
        let beside = |moves| Row { trend: Some(Trend::Changing), moves: Some(moves), about_zero_beside: Some("Drag force".into()), ..lift.clone() };
        assert_eq!((trend_words(&beside(0.013)), on_its_way(&beside(0.013))), ("about zero".into(), false));
        assert_eq!(in_words(&beside(0.013), false), "About zero: over the last fifth of the run it moved by 1.3 % of \"Drag force\".");
        assert_eq!((trend_words(&beside(0.3)), on_its_way(&beside(0.3))), ("still changing".into(), true));
        // (0.1 % of the drag can be several times what it is itself)
        let still = Row { trend: Some(Trend::Settled), ..beside(0.001) };
        assert_eq!(in_words(&still, false), "Settled, about zero: over the last fifth of the run it moved by 0.1 % of \"Drag force\".");
        assert_eq!((trend_words(&still), on_its_way(&still)), ("settled".into(), false));
    }

    /// The lift of a ball is 0 to read, not the -5.315e-7 N that the arithmetic leaves of it, and the values
    /// themselves are kept as they are.
    #[test]
    fn what_the_arithmetic_leaves_of_nothing_is_read_as_0() {
        let lift = |of: &dyn Fn(f64) -> f64| {
            let samples: Vec<Sample> = (1..=300).map(|k| Sample { force: [10.0, 0.0, of(k as f64)], ..sample(k, 0.0) }).collect();
            let reports = ObjectList(vec![Report::force("Drag force", [1.0, 0.0, 0.0]), Report::force("Lift force", [0.0, 0.0, 1.0])]);
            rows(&reports, &samples, Some(&ReportContext::new(2.0, 1.0, 10.0, 1.0)), "run 1", RunKind::Transient).remove(1)
        };
        for of in [&(|k: f64| -5.3e-7 * (1.0 + 0.1 * k.sin())) as &dyn Fn(f64) -> f64, &|k| 1e-6 * k.sin()] {
            let r = lift(of);
            assert_eq!((at_a_glance(&r).as_deref(), line(&r).as_str()), (Some("0 N"), "Lift force = 0 N (run 1, step 300)"), "{r:?}");
            assert_eq!((r.latest, r.about_zero_beside.as_deref()), (Some(of(300.0)), Some("Drag force")));
        }
        // a wake that swings to both sides alike, and a lift that is small but there
        assert_eq!(at_a_glance(&lift(&|k| 0.5 * (std::f64::consts::TAU * k / 25.0).sin() - 1e-5)).unwrap(), "0.00 ± 0.50 N");
        assert_eq!(at_a_glance(&lift(&|_| 0.0123)).unwrap(), "0.01230 N");
        assert_eq!([number(-0.0), number(0.0), number(f64::NAN)], ["0", "0", "NaN"]);
    }

    /// A report whose values are of the last sample alone was made after the run; one that needs a
    /// number of samples before it has a value was not.
    #[test]
    fn a_report_made_after_the_run_says_so() {
        let probe = |name: &str, x: f64| serde_json::from_value::<Report>(serde_json::json!({"name": name, "type": "probe", "at": [x, 0.0, 0.0], "quantity": "speed"})).unwrap();
        let of = |name: &str, of: &str, from: usize| {
            serde_json::from_value::<Report>(serde_json::json!({"name": name, "type": "statistic", "of": of, "statistic": "mean", "window": {"since_step": from}})).unwrap()
        };
        let reports = ObjectList(vec![
            probe("Before", 1.0),
            probe("After", 2.0),
            probe("Outside", 3.0),
            of("Mean of it", "After", 1),
            of("Mean at the end", "Before", 5),
            serde_json::from_value(serde_json::json!({"name": "Ratio", "type": "expression", "expression": "${After} / ${Before}"})).unwrap(),
        ]);
        let keys: Vec<u64> = reports.iter().take(3).map(|r| Slot::of(r).unwrap().key()).collect();
        let samples: Vec<Sample> = (1..=5)
            .map(|k| {
                let mut s = sample(k, 1.0);
                (s.probes[0], s.probes[1]) = ((keys[0], 2.0), (keys[2], f64::NAN));
                if k == 5 {
                    s.probes[2] = (keys[1], 3.0);
                }
                s
            })
            .collect();
        let ctx = ReportContext::new(2.0, 1.0, 10.0, 1.0);
        let v = rows(&reports, &samples, Some(&ctx), "run 1", RunKind::Steady);
        assert_eq!(
            v.iter().map(|r| (r.name.as_str(), r.latest, r.made_after)).collect::<Vec<_>>(),
            [
                ("Before", Some(2.0), false),
                ("After", Some(3.0), true),
                ("Outside", None, false),
                ("Mean of it", Some(3.0), true),
                ("Mean at the end", Some(2.0), false),
                ("Ratio", Some(1.5), true),
            ]
        );
        assert!(in_words(&v[1], false).starts_with("Made or changed after the run"), "{:?}", v[1]);
        assert_eq!((trend_words(&v[1]).as_str(), trend_words(&v[0]).as_str()), ("made after the run", ""));
        // told to agents only where it is so
        let told = |r: &Row| serde_json::to_value(r).unwrap().get("made_after").cloned();
        assert_eq!((told(&v[0]), told(&v[1])), (None, Some(true.into())));
        // the run's only sample: it says nothing of when the report was made
        assert!(rows(&reports, &samples[4..], Some(&ctx), "run 1", RunKind::Steady).iter().all(|r| !r.made_after));
    }

    #[test]
    fn half_a_swing_has_two_digits() {
        assert_eq!([0.0517, 1.26, 12.6, 126.0, 0.00996, 6.2e-4, 3e-7, 0.0].map(|v| two_digits(v).0), ["0.052", "1.3", "13", "130", "0.010", "0.00062", "3.0e-7", "0.0e0"]);
    }

    #[test]
    fn how_the_flow_divides_is_told_in_words() {
        let of = |shares: &[f64]| shares.iter().enumerate().map(|(k, x)| (format!("Opening {}", k + 2), *x)).collect::<Vec<_>>();
        let three = of(&[0.284, 0.256, 0.46]);
        assert_eq!(divided_in_words(&three, false), "28 % leaves through Opening 2, 26 % through Opening 3 and 46 % through Opening 4");
        assert_eq!(divided_in_words(&three, true), "28 % går ut gjennom Opening 2, 26 % gjennom Opening 3 og 46 % gjennom Opening 4");
        assert_eq!(divided_in_words(&of(&[1.0, 0.0]), false), "100 % leaves through Opening 2 and 0 % through Opening 3");
        // of many the two that differ most
        let many = of(&[0.2, 0.1, 0.12, 0.13, 0.14, 0.15, 0.16]);
        assert_eq!(divided_in_words(&many, false), "10 % (Opening 3) to 20 % (Opening 2) leaves through each of the 7 openings");
    }

    #[test]
    fn numbers_have_four_significant_digits() {
        assert_eq!(number(12.3125), "12.31");
        assert_eq!(number(0.0023456), "0.002346");
        assert_eq!(number(1234.6), "1235");
        assert_eq!(number(2.0e-6), "2.000e-6");
        assert_eq!(number(0.0), "0");
    }
}
