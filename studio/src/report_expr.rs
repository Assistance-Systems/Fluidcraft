// SPDX-License-Identifier: AGPL-3.0-or-later
//! The expression box of an Expression report.
//!
//! Type `${Drag force} / ${Lift force}`, or `${Pressure drop} / (0.5 * rho * U_inf^2)`: reports
//! and parameters as `${Name}` (or bare when one word), numbers with units, Time and Step. Tab
//! completes a report's or a parameter's name from the list that opens as you type. Below the
//! box: what the report comes to at the run's last sample and what kind of value it gives, or
//! what is wrong in red, with the expression put right to take when a name is nearly right. When
//! you are done (Enter, or a click elsewhere) the report takes the expression (`object.set`),
//! unless it is wrong: then it stays in the box, in red, to put right; Esc puts it back. (STAR-CCM+:
//! an expression report's definition; Fluent: a named expression of report definitions.)

use crate::tree::Command;
use eframe::egui::{self, RichText};
use fluidcraft::case::{Kind, ObjectList, Report, ReportKind};
use fluidcraft::reports::{expression_dim, ExpressionError, STEP, TIME};
use fluidcraft_case::params::{self, Values};
use fluidcraft_case::units::Dim;
use serde_json::json;

/// The box's text while it is typed in, kept in egui's memory between frames.
#[derive(Clone, Default)]
struct Draft {
    text: String,
}

/// The expression of report `r` (one of `reports`), with the parameters' `values`. `latest`:
/// its value at the run's last sample in `unit`, its display unit. Returns what it asks for.
pub fn expression_box(ui: &mut egui::Ui, reports: &ObjectList<Report>, values: &Values, r: &Report, latest: Option<f64>, unit: &str) -> Vec<Command> {
    let mut out = vec![];
    let ReportKind::Expression { expression, .. } = &r.kind else { return out };
    let id = egui::Id::unique(("expression report", r.name.as_str()));
    let saved = ui.data(|d| d.get_temp::<Draft>(id));
    let mut d = saved.clone().unwrap_or_else(|| Draft { text: expression.clone() });
    // the report with the typed expression, checked as report.add checks it
    let check = |text: &str| -> Result<Dim, ExpressionError> {
        let mut with = reports.clone();
        if let Some(ReportKind::Expression { expression, .. }) = with.find(&r.name).and_then(|i| with.get_mut(i)).map(|x| &mut x.kind) {
            *expression = text.to_string();
        }
        expression_dim(&with, values, &r.name, text)
    };
    let now = check(d.text.trim());
    let mut te = egui::TextEdit::singleline(&mut d.text).desired_width(260.0).font(egui::TextStyle::Monospace).hint_text("${Drag force} / ${Lift force}");
    if now.is_err() {
        te = te.text_color(crate::preflight::ERR);
    }
    let names: Vec<(String, String)> = reports
        .iter()
        .filter(|o| o.name != r.name)
        .map(|o| (o.name.clone(), if o.unit().is_empty() { "report".to_string() } else { format!("report, {}", o.unit()) }))
        .chain(values.names().filter(|n| reports.find(n).is_none()).map(|n| (n.to_string(), value_text(values, n))))
        .chain([(TIME.to_string(), "the sample's time, s".to_string()), (STEP.to_string(), "the sample's step".to_string())])
        .collect();
    let resp = egui::CompletionPopup::new(id.with("complete"))
        .word_boundary(|c| !(c.is_alphanumeric() || matches!(c, '_' | '$' | '{')))
        .accept_keys([egui::Key::Tab])
        .show(ui, te, |q| suggestions(q, &names))
        .text_edit
        .response
        .response;
    let text = d.text.trim().to_string();
    let mut fix = None;
    match &now {
        Ok(dim) => {
            let gives = params::describe_dim(*dim);
            match latest.filter(|_| text == *expression) {
                Some(v) => ui.label(RichText::new(format!("= {}{}", fluidcraft_api::report_table::number(v), if unit.is_empty() { String::new() } else { format!(" {unit}") })).weak()).on_hover_text(format!("At the run's last sample; it gives {gives}")),
                None => ui.weak(format!("gives {gives}")),
            };
        }
        Err(e) => {
            ui.colored_label(crate::preflight::ERR, &e.message).on_hover_text(at(&text, e));
            if !e.hint.is_empty() {
                ui.weak(&e.hint);
            }
            if let Some(f) = &e.fixed {
                if ui.small_button(format!("Use {f}")).clicked() {
                    fix = Some(f.clone());
                }
            }
        }
    }
    let set = |text: &str| {
        let mut obj = r.clone();
        if let ReportKind::Expression { expression, unit, .. } = &mut obj.kind {
            *expression = text.to_string();
            // from what it uses now
            unit.clear();
        }
        Command::Exec("object.set".into(), json!({ "kind": Kind::Report, "name": r.name, "object": obj }))
    };
    if let Some(f) = fix {
        ui.data_mut(|m| m.remove::<Draft>(id));
        out.push(set(&f));
        return out;
    }
    if resp.has_focus() {
        ui.data_mut(|m| m.insert_temp(id, d));
        return out;
    }
    if resp.lost_focus() {
        ui.data_mut(|m| m.remove::<Draft>(id));
        if ui.input(|i| i.key_pressed(egui::Key::Escape)) || text == *expression {
            return out;
        }
        if now.is_err() {
            // kept, in red, to be put right
            ui.data_mut(|m| m.insert_temp(id, d));
        } else {
            out.push(set(&text));
        }
        return out;
    }
    if saved.is_some() {
        ui.data_mut(|m| m.insert_temp(id, d));
    }
    out
}

/// Where in `text` problem `e` is: the text with the part it is about marked »so«.
fn at(text: &str, e: &ExpressionError) -> String {
    let chars: Vec<char> = text.chars().collect();
    let (a, b) = (e.start.min(chars.len()), e.end.min(chars.len()));
    if a >= b {
        return text.to_string();
    }
    format!("{}»{}«{}", chars[..a].iter().collect::<String>(), chars[a..b].iter().collect::<String>(), chars[b..].iter().collect::<String>())
}

/// "= 12 m/s", or "?" for a parameter with a problem.
fn value_text(values: &Values, name: &str) -> String {
    match values.get(name) {
        Some(Ok(q)) => format!("parameter = {}", params::format(*q)),
        _ => "parameter, ?".into(),
    }
}

/// The reports and parameters whose name starts with the word being typed.
fn suggestions(q: &egui::CompletionQuery<'_>, names: &[(String, String)]) -> Vec<egui::Suggestion> {
    let (braced, typed) = match q.word.strip_prefix("${").or_else(|| q.word.strip_prefix('$')) {
        Some(w) => (true, w),
        None => (false, q.word),
    };
    // a word right after a number is its unit (10 m/s), not a name
    let before = q.text.chars().take(q.word_range.start.0).filter(|c| !c.is_whitespace()).last();
    if typed.contains(['$', '{']) || (!braced && (typed.is_empty() || before.is_some_and(|c| c.is_ascii_digit() || c == '.'))) {
        return vec![];
    }
    let low = typed.to_lowercase();
    names
        .iter()
        .filter(|(n, _)| n.to_lowercase().starts_with(&low) && (braced || *n != typed))
        .map(|(n, about)| {
            let insert = if braced || !params::is_word(n) { params::reference(n) } else { n.clone() };
            egui::Suggestion::new(insert).content(n.clone()).description(about.clone())
        })
        .collect()
}
