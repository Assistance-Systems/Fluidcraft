// SPDX-License-Identifier: AGPL-3.0-or-later
//! Histogram plots ([`fluidcraft::reports::Histogram`]): how a field's values spread over the
//! cells of regions and derived parts or the faces of boundaries and surfaces, in bins, each
//! bin holding a count, a volume, an area or a mass flow (STAR-CCM+: histogram plot; Fluent:
//! Histogram). Drawn as steps from the flow as it is or from a saved step of a run; `plot.data`
//! gives the bins themselves.

use crate::session::Session;
use fluidcraft::case::{Case, Monitor};
use fluidcraft::reports::{Bins, Histogram};
use fluidcraft_post::{Evaluator, FieldSet, Values};
use fluidcraft_report::model::{Plot, Series};
use std::sync::Arc;

/// The fields a histogram reads: its saved step of its run, or the latest saved fields of the run
/// (the session's run, or the newest stored run), or the flow as it is.
pub fn source(s: &Session, h: &Histogram) -> Result<Arc<FieldSet>, String> {
    match (h.run, h.step) {
        (Some(n), step) => s.load_fields(n, step),
        (None, Some(step)) => {
            let n = s
                .run_dir
                .as_ref()
                .and_then(|d| d.file_name()?.to_str()?.parse().ok())
                .or_else(|| fluidcraft_case::results::list(&s.output_dir()).last().map(|r| r.0))
                .ok_or("the histogram's step is a saved step of a run: run the case first (with Save fields every …)")?;
            s.load_fields(n, Some(step))
        }
        (None, None) => s.fields().or_else(|e| fluidcraft_case::results::list(&s.output_dir()).iter().rev().find_map(|(n, _)| s.load_fields(*n, None).ok()).ok_or(e)),
    }
}

/// The bins of histogram `h` of `case` from `set`, and notes.
pub fn bins(case: &Case, h: &Histogram, set: &FieldSet) -> Result<(Bins, Vec<String>), String> {
    let (values, notes) = crate::surface_reports::histogram_values(case, set, h)?;
    Ok((fluidcraft::reports::histogram(&values, h.bins, h.range, h.cumulative), notes))
}

/// The plot of histogram plot `m` from `set`: one series drawn as steps, its bins' edges along
/// the horizontal axis; with the bins and notes on what was left out.
pub fn plot(case: &Case, m: &Monitor, set: &FieldSet) -> Result<(Plot, Bins, Vec<String>), String> {
    let h = m.histogram.as_ref().ok_or_else(|| format!("plot \"{}\" is not a histogram", m.name))?;
    let (b, mut notes) = bins(case, h, set)?;
    if b.edges.is_empty() {
        return Err(format!("no values of \"{}\" to count: its parts hold no cells or faces with a number", h.field.label()));
    }
    if b.skipped > 0 {
        notes.push(format!("{} of {} values were not numbers and are left out", b.skipped, b.values));
    }
    if b.outside > 0.0 {
        notes.push(format!("{} {} lie outside the range", crate::report_table::number(b.outside), if h.weighting.unit().is_empty() { "values".to_string() } else { h.weighting.unit().to_string() }));
    }
    let functions = crate::scenes::functions(case);
    let ev = Evaluator::new(set, &functions);
    let unit = ev.unit(&h.field.name);
    // steps: up the edge, along the bin, down again
    let (mut x, mut y) = (vec![b.edges[0]], vec![0.0]);
    for (k, w) in b.weights.iter().enumerate() {
        x.extend([b.edges[k], b.edges[k + 1]]);
        y.extend([*w, *w]);
    }
    x.push(*b.edges.last().unwrap());
    y.push(0.0);
    let y_label = format!("{}{}", if h.cumulative { "Cumulative " } else { "" }, h.weighting.label().to_lowercase());
    let y_label = match h.weighting.unit() {
        "" => y_label,
        u => format!("{y_label} [{u}]"),
    };
    let name = if h.cumulative { format!("Cumulative {}", h.weighting.label().to_lowercase()) } else { h.weighting.label().to_string() };
    let x_label = if unit.is_empty() { h.field.label() } else { format!("{} [{unit}]", h.field.label()) };
    let series = vec![Series { name, x, y, unit: h.weighting.unit().into() }];
    Ok((Plot { title: m.name.clone(), x_label, y_label, series, style: m.style.clone() }, b, notes))
}

/// What a histogram can be taken on, with a word for each: the regions (their cells), derived
/// parts and boundaries.
pub fn part_choices(case: &Case) -> Vec<(String, &'static str)> {
    let regions = case.setup.regions.iter().map(|r| (r.name.clone(), "Region"));
    regions.chain(crate::xyplot::part_choices(case)).collect()
}
