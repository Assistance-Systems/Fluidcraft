// SPDX-License-Identifier: AGPL-3.0-or-later
//! The values of a case's reports as one table, a row per report: its latest value, the mean,
//! minimum and maximum over the last quarter of the run (or the report's averaging window), its unit, the number of samples and
//! where the values come from, with the reference values a coefficient divided by. Studio's
//! Report values tab, `report.get`, `run.status`, `report.compute` and `report.export` all take
//! it from here, so they show the same numbers.

use crate::run::{Progress, RunSpec};
use crate::session::Session;
use fluidcraft::case::{ObjectList, ReferenceValues, Report, ReportContext, ReportKind};
use fluidcraft::tunnel::Sample;
use serde::Serialize;

/// Where values that need no run come from.
pub const GEOMETRY: &str = "geometry";

/// One report's values.
#[derive(Clone, Debug, Serialize, PartialEq)]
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
    /// Step and physical time (s) of the latest value.
    pub step: Option<usize>,
    pub time: Option<f64>,
    /// Where the values come from: "run 3", "this run" (one not saved), "geometry" (a report
    /// that needs no run), or "" (no values yet).
    pub source: String,
    /// The reference values a coefficient divides by, with where each comes from.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference: Option<ReferenceValues>,
    /// When a report the run does not sample yet gets values: [`NEXT_SAMPLE`] or [`NEXT_RUN`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pending: Option<&'static str>,
}

/// When a report added or changed while the run goes (or waits with its solution) gets values:
/// the run samples it from its next sample on, and its plots start there.
pub const NEXT_SAMPLE: &str = "starts at the next sample";
/// … or, what the run's solver cannot take as it goes (a force on named surfaces in a lattice
/// run that started without any, a surface statistic on a derived part made since the run
/// started), once the case runs again.
pub const NEXT_RUN: &str = "takes effect when the run restarts or resumes";

fn finite(v: f64) -> Option<f64> {
    v.is_finite().then_some(v)
}

/// The rows of `reports` from `samples` (oldest first) with context `ctx`, the values coming from
/// `source` ("run 3"). Reports that need no run take their value from `ctx`, whatever the samples.
pub fn rows(reports: &ObjectList<Report>, samples: &[Sample], ctx: Option<&ReportContext>, source: &str) -> Vec<Row> {
    let q = samples.len() * 3 / 4;
    // every report's values through the run: statistics and running averages need them all
    let series = ctx.map(|c| fluidcraft::reports::Series::new(reports, samples, c));
    reports
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let reference = ctx.and_then(|c| r.reference(c));
            // in the report's display unit
            let size = r.shown_factor();
            let value = |s: &Sample, c: &ReportContext| r.value(s, c) / size;
            let base = Row { name: r.name.clone(), unit: r.shown_unit(), latest: None, mean: None, min: None, max: None, samples: 0, step: None, time: None, source: String::new(), reference, pending: None };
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
                    let values: Vec<f64> = window.iter().map(|v| v / size).filter(|v| v.is_finite()).collect();
                    let n = values.len();
                    let stat = |f: fn(f64, f64) -> f64, init: f64| (n > 0).then(|| values.iter().copied().fold(init, f));
                    Row {
                        latest: all.last().and_then(|v| finite(v / size)),
                        mean: (n > 0).then(|| values.iter().sum::<f64>() / n as f64),
                        min: stat(f64::min, f64::INFINITY),
                        max: stat(f64::max, f64::NEG_INFINITY),
                        samples: n,
                        step: Some(last.step),
                        time: Some(last.time),
                        source: source.into(),
                        ..base
                    }
                }
                _ => base,
            }
        })
        .collect()
}

/// A sample with nothing in it, for reports that need none.
pub(crate) const EMPTY: Sample = Sample { step: 0, time: 0.0, force: [f64::NAN; 3], moment: [f64::NAN; 3], cd: f64::NAN, probes: [(0, f64::NAN); fluidcraft::case::MAX_PROBES], loads: [(0, f64::NAN); fluidcraft::case::MAX_SURFACE_REPORTS], courant: [f64::NAN; 2], surface_stats: Vec::new() };

/// What the session's run is called in the table: "run 3" for a run saved in the output
/// folder, "this run" otherwise.
pub fn run_label(s: &Session) -> String {
    match s.run_dir.as_ref().and_then(|d| d.file_name()?.to_str()?.parse::<u32>().ok()) {
        Some(n) => format!("run {n}"),
        None => "this run".into(),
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
    let Some(run) = s.run.as_ref() else { return rows(&s.case.reports_with_parameters(), &[], s.report_context().as_ref(), &run_label(s)) };
    run.progress(|p| run_rows(s, &run.spec, p))
}

/// The table of the session's case from a stored run `st` (its reports as they are now), "run 3"
/// the source of its values.
pub fn stored_rows(s: &Session, st: &crate::report::StoredRun) -> Vec<Row> {
    let ctx = context_for(&s.case.reports, st.ctx, s.report_context());
    rows(&s.case.reports_with_parameters(), &st.samples, ctx.as_ref(), &format!("run {}", st.manifest.run))
}

/// The rows of the session's reports from its run (`spec`, as far as `p` has gone), each that
/// has no value yet saying when it gets one ([`pending`]).
pub fn run_rows(s: &Session, spec: &RunSpec, p: &Progress) -> Vec<Row> {
    let reports = s.case.reports_with_parameters();
    let ctx = context_for(&s.case.reports, p.ctx, s.report_context());
    let mut v = rows(&reports, &p.samples, ctx.as_ref(), &run_label(s));
    for (row, r) in v.iter_mut().zip(reports.iter()) {
        if row.latest.is_none() {
            row.pending = pending(&reports, &s.case, spec, p, r);
        }
    }
    v
}

/// When report `r` (one of `reports`, of `case`) gets values from the run `spec` that has gone
/// as far as `p`, while the run does not sample it yet: it was added or changed since the run
/// last took the case's reports, or since its latest sample ([`NEXT_SAMPLE`]), or the run's
/// solver cannot take it as it goes ([`NEXT_RUN`]). A statistic or an expression waits for what
/// it uses. None when the run samples it, or needs not (a force on the whole part, worked out
/// from the force the run samples at every step), or has no solution.
pub fn pending(reports: &ObjectList<Report>, case: &fluidcraft::case::Case, spec: &RunSpec, p: &Progress, r: &Report) -> Option<&'static str> {
    pending_at(reports, case, spec, p, r, 0)
}

fn pending_at(reports: &ObjectList<Report>, case: &fluidcraft::case::Case, spec: &RunSpec, p: &Progress, r: &Report, depth: usize) -> Option<&'static str> {
    // a loop of reports has no values at all; the case check says why
    let last = p.samples.last().filter(|_| depth < 16 && (p.state.active() || p.can_go_on()))?;
    if matches!(r.kind, ReportKind::Statistic { .. } | ReportKind::Expression { .. }) {
        let waits: Vec<&str> = fluidcraft::reports::needs(r).iter().filter_map(|n| reports.by_name(n)).filter_map(|o| pending_at(reports, case, spec, p, o, depth + 1)).collect();
        return waits.iter().find(|w| **w == NEXT_RUN).or(waits.first()).copied();
    }
    let key = crate::run::sample_key(r)?;
    match &spec.fv {
        // the lattice gives no values on boundary faces (the report's panel says so), and finds
        // the part's named surfaces as a run starts that has reports on them
        None if r.needs_finite_volume() => return None,
        None if r.surface_load().is_some() && fluidcraft::case::surface_load_specs(&spec.reports).is_empty() => return Some(NEXT_RUN),
        // the finite-volume run takes the derived parts as they were when it started
        Some(job) if r.parts().iter().any(|n| case.derived_parts.find(n).is_some() && job.case.derived_parts.find(n).is_none()) => return Some(NEXT_RUN),
        _ => {}
    }
    match p.sampled.get(&key) {
        Some(from) if last.step > *from => None,
        _ => Some(NEXT_SAMPLE),
    }
}

/// A number as the table shows it: four significant digits, in powers of ten when very large or
/// small ("12.31", "0.002345", "1.234e-6").
pub fn number(v: f64) -> String {
    let a = v.abs();
    if v == 0.0 || !v.is_finite() {
        return format!("{v}");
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
        (Some(v), Some(step)) => format!("{} = {}{unit} ({}, step {step})", r.name, number(v), r.source),
        (Some(v), None) => format!("{} = {}{unit} (from the {})", r.name, number(v), r.source),
        _ if r.source.is_empty() => format!("{}: no value yet (run the case)", r.name),
        _ => format!("{}: no value ({})", r.name, r.source),
    }
}

/// The column headings of [`text`].
pub const HEADINGS: [&str; 9] = ["Report", "Latest", "Mean", "Minimum", "Maximum", "Unit", "Samples", "Source", "Reference values"];

/// A coefficient's reference values in words: "A = 0.785 m² (frontal area along X), U = 10 m/s
/// (inlet), ρ = 1.2 kg/m³ (fluid)".
pub fn reference_words(r: &ReferenceValues) -> String {
    let mut s = format!("A = {} m² ({})", number(r.area), r.area_from);
    if let (Some(l), Some(from)) = (r.length, &r.length_from) {
        s += &format!(", L = {} m ({from})", number(l));
    }
    s += &format!(", U = {} m/s ({}), ρ = {} kg/m³ ({})", number(r.speed), r.speed_from, number(r.density), r.density_from);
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
    fn rows_have_the_last_quarters_statistics() {
        let mut reports = ObjectList::default();
        reports.add(Report::force("Drag force", [1.0, 0.0, 0.0]));
        reports.add(Report::coefficient("Drag coefficient", [1.0, 0.0, 0.0]));
        reports.add(Report::frontal_area("Frontal area X", [1.0, 0.0, 0.0]));
        let samples: Vec<Sample> = (1..=8).map(|k| sample(k * 10, k as f64)).collect();
        let ctx = ReportContext::new(2.0, 1.0, 0.5, 1.0).with_statics([("Frontal area X", 0.5)]);
        let rows = rows(&reports, &samples, Some(&ctx), "run 3");
        let f = &rows[0];
        assert_eq!((f.latest, f.mean, f.min, f.max, f.samples, f.step), (Some(8.0), Some(7.5), Some(7.0), Some(8.0), 2, Some(80)));
        assert_eq!(line(f), "Drag force = 8.000 N (run 3, step 80)");
        // q A = ½ · 2 · 1² · 0.5
        assert_eq!(rows[1].latest, Some(16.0));
        assert_eq!(rows[1].reference.as_ref().unwrap().area_from, "frontal area along X");
        assert_eq!(line(&rows[2]), "Frontal area X = 0.5000 m² (from the geometry)");
        assert!(matches!(reports.by_name("Frontal area X").unwrap().kind, ReportKind::FrontalArea { .. }));
        // without samples only what needs no run has a value
        let none = super::rows(&reports, &[], Some(&ctx), "run 3");
        assert_eq!((none[0].latest, none[0].source.as_str()), (None, ""));
        assert_eq!(none[2].latest, Some(0.5));
        assert_eq!(line(&none[0]), "Drag force: no value yet (run the case)");
    }

    #[test]
    fn text_is_tab_separated_or_csv() {
        let mut reports = ObjectList::default();
        reports.add(Report::force("Drag, total", [1.0, 0.0, 0.0]));
        let rows = rows(&reports, &[sample(1, 2.5)], Some(&ReportContext::new(1.0, 1.0, 1.0, 1.0)), "this run");
        let tsv = text(&rows, '\t');
        assert!(tsv.starts_with("Report\tLatest\tMean"), "{tsv}");
        assert!(tsv.contains("Drag, total\t2.5\t2.5\t2.5\t2.5\tN\t1\tthis run\t\n"), "{tsv}");
        assert!(text(&rows, ',').contains("\"Drag, total\",2.5"));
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
