// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a run found, where the eye is: its main numbers and whether they have settled in the box
//! above the simulation tree, and each report's value after its name in the tree. The numbers are
//! the Report values table's ([`fluidcraft_api::report_table`]), worked out a few times a second
//! at most: a long run's statistics go through every sample it has.

use crate::preflight::{error_text, ok_text, warning_text};
use eframe::egui::{self, RichText};
use fluidcraft_api::report::StoredRun;
use fluidcraft_api::report_table::{self, Answer, Row, Trend};
use fluidcraft_api::Session;
use std::collections::HashMap;
use std::time::{Duration, Instant};

/// How long the values shown stand while a run goes.
const EVERY: Duration = Duration::from_millis(250);

/// A report's value as the tree shows it after its name.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Value {
    /// "1.139", "12.31 N", "1.139 ± 0.052".
    pub text: String,
    /// Where it comes from and whether it has settled.
    pub tip: String,
    /// The run ended while it still changed.
    pub unsettled: bool,
}

/// What the values were worked out from: the run and its samples, whether it goes, and the
/// commands so far (a changed report or reference value).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Key {
    run: u64,
    samples: usize,
    /// How many times the run has given changed reports their values ([`fluidcraft_api::run::Progress::reports_taken`]).
    reports_taken: usize,
    going: bool,
    commands: u64,
}

/// The run's values as shown, kept between frames.
#[derive(Default)]
pub struct Answers {
    key: Option<Key>,
    at: Option<Instant>,
    /// The Report values table, as `report.get` gives it.
    pub rows: Vec<Row>,
    /// What the run found, in a line.
    pub answer: Option<Answer>,
    /// The value of each report that has one, by name.
    pub values: HashMap<String, Value>,
}

impl Answers {
    /// Work the values out again when the run or the case moved on: from the session's run, or in
    /// a case opened again that has not run since, from its newest stored run.
    pub fn update(&mut self, s: &Session, stored: Option<&StoredRun>, ctx: &egui::Context) {
        let stored = stored.filter(|_| s.run.is_none());
        let (run, samples, reports_taken, going) = match (stored, s.run.as_ref()) {
            (Some(st), _) => (st.manifest.run as u64, st.samples.len(), 0, false),
            (None, Some(r)) => r.progress(|p| (s.run_id, p.samples.len(), p.reports_taken, p.state.active())),
            (None, None) => (0, 0, 0, false),
        };
        let key = Key { run, samples, reports_taken, going, commands: s.history.last_seq() };
        if self.key == Some(key) {
            return;
        }
        if let Some(wait) = self.at.and_then(|t| EVERY.checked_sub(t.elapsed())).filter(|w| !w.is_zero()) {
            // the change is looked at in time, also when nothing else moves
            ctx.request_repaint_after(wait);
            return;
        }
        let rows = match stored {
            Some(st) => report_table::stored_rows(s, st),
            None => report_table::table(s),
        };
        let what = crate::solution::step_word(match stored {
            Some(st) => st.case.solver.method.run_kind(),
            None => s.run.as_ref().map_or_else(|| s.case.solver.method.run_kind(), |r| report_table::kind_of(&r.spec)),
        });
        self.answer = if key.samples > 0 { report_table::answer(&s.case, &rows, going) } else { None };
        self.values = rows.iter().filter_map(|r| Some((r.name.clone(), value(r, going, what)?))).collect();
        self.rows = rows;
        self.key = Some(key);
        self.at = Some(Instant::now());
    }
}

/// The value of `r` in the tree, if it has one; `what` is the word for a step of its run.
fn value(r: &Row, going: bool, what: &str) -> Option<Value> {
    let text = report_table::at_a_glance(r)?;
    let Some(step) = r.step else {
        return Some(Value { text, tip: "From the part and the flow alone: it needs no run.".into(), unsettled: false });
    };
    let mean = r.mean.filter(|_| !r.made_after).map(|m| format!("\nMean over the last quarter of the run: {}", report_table::number(m))).unwrap_or_default();
    let tip = format!("From {} at {what} {step}. {}{mean}", r.source, report_table::in_words(r, going));
    Some(Value { text, tip, unsettled: !going && r.trend == Some(Trend::Changing) })
}

/// Where the run stands, for the box above the tree.
#[derive(Clone, Debug, PartialEq)]
pub enum Stand {
    /// It has no values to show: what it does before its first step, or that its history was
    /// cleared.
    NoValues(String),
    Running,
    /// It ended by itself.
    Done,
    /// The user stopped it at this step ("iteration 51"); none when it has no results.
    Stopped(Option<String>),
    /// An error ended it: which, in short ([`cause`]).
    Failed(String),
    /// A case opened again: its newest stored run ("Run 3, finished 2 h ago").
    Stored(String),
}

/// Why a run failed, in short: the first thing its error says, without the place in brackets
/// ("the flow diverged", of "the flow diverged (at solvers/solver). lower Momentum …"). The
/// Output window has all of it.
pub fn cause(error: &str) -> String {
    const LONG: usize = 90;
    let end = [" (", ". ", ": ", "; ", "\n"].iter().filter_map(|p| error.find(p)).min().unwrap_or(error.len());
    let first = error[..end].trim().trim_end_matches('.');
    if first.chars().count() <= LONG {
        return first.to_string();
    }
    let cut: String = first.chars().take(LONG).collect();
    format!("{} …", cut.rsplit_once(' ').map_or(cut.as_str(), |(a, _)| a))
}

/// How a line of the box is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Tone {
    Good,
    Warn,
    Bad,
    Plain,
    /// The numbers, a row each.
    Numbers,
    /// The numbers of a set-up that is no more.
    Old,
}

/// The run's lines in the box above the tree: how it stands, what it found and how far to trust
/// that. `outdated`: what changed since the run, which makes its values an earlier set-up's.
fn lines(stand: &Stand, answer: Option<&Answer>, outdated: Option<&str>) -> Vec<(Tone, String)> {
    let numbers = |tone| answer.map(|_| (tone, String::new()));
    let trust = answer.map(|a| {
        let tone = match a.trend {
            Some(Trend::Settled) => Tone::Good,
            Some(Trend::Changing) => Tone::Warn,
            _ => Tone::Plain,
        };
        (tone, a.in_words.clone())
    });
    let mut v = vec![];
    if let (Some(why), Some(old)) = (outdated, numbers(Tone::Old)) {
        v.push(old);
        v.push((Tone::Plain, format!("From before a change: {why}. Run makes a new run.")));
        return v;
    }
    match stand {
        Stand::NoValues(t) => v.push((Tone::Plain, t.clone())),
        Stand::Running if answer.is_none() => v.push((Tone::Good, "Running.".into())),
        Stand::Running => {
            v.push((Tone::Good, "Running. So far:".into()));
            v.extend(numbers(Tone::Numbers));
        }
        Stand::Done if answer.is_none() => v.push((Tone::Good, "Done. Look at the scenes and the plots.".into())),
        Stand::Done => {
            v.extend(numbers(Tone::Numbers));
            v.extend(trust);
        }
        Stand::Stopped(Some(at)) => {
            v.extend(numbers(Tone::Numbers));
            v.extend(trust);
            v.push((Tone::Plain, format!("Stopped at {at}: Run goes on from there.")));
        }
        Stand::Stopped(None) => v.push((Tone::Plain, "Stopped before its first step, so there are no results. Run starts again.".into())),
        Stand::Failed(why) if why.is_empty() => v.push((Tone::Bad, "The run failed: the Output window says why.".into())),
        Stand::Failed(why) => v.push((Tone::Bad, format!("The run failed: {why}. The Output window says more."))),
        Stand::Stored(when) => {
            v.extend(numbers(Tone::Numbers));
            v.extend(trust);
            v.push((Tone::Plain, format!("{when}.")));
        }
    }
    v
}

/// Draw the run's lines in the box above the tree. Returns true when the numbers were clicked
/// (they open the Report values table).
pub fn show(ui: &mut egui::Ui, stand: &Stand, answer: Option<&Answer>, outdated: Option<&str>) -> bool {
    let mut open = false;
    for (tone, text) in lines(stand, answer, outdated) {
        let t = RichText::new(text);
        match tone {
            Tone::Numbers | Tone::Old => open |= numbers(ui, answer, tone == Tone::Old),
            Tone::Good => {
                let r = ui.label(t.color(ok_text(ui)));
                if *stand == Stand::Running {
                    r.on_hover_text("Stopping criteria, reports, plots and scenes can be changed while it runs");
                }
            }
            Tone::Warn => {
                ui.label(t.color(warning_text(ui)));
            }
            Tone::Bad => {
                ui.label(t.color(error_text(ui)));
            }
            Tone::Plain => {
                ui.label(t.weak());
            }
        }
    }
    open
}

/// The answer's numbers, a row each: the report and its value. True when clicked.
fn numbers(ui: &mut egui::Ui, answer: Option<&Answer>, old: bool) -> bool {
    let Some(a) = answer else { return false };
    let r = egui::Grid::new("the run's answer").num_columns(2).spacing([12.0, 2.0]).show(ui, |ui| {
        for f in &a.values {
            ui.label(&f.report);
            let v = RichText::new(&f.value).size(15.0);
            ui.label(if old { v.weak() } else { v.strong() });
            ui.end_row();
        }
    });
    let r = r.response.interact(egui::Sense::click()).on_hover_cursor(egui::CursorIcon::PointingHand);
    r.on_hover_text("The run's main report, the force behind it and how warm the solids are. Click for every report with its mean, minimum and maximum.").clicked()
}

/// The value after a report's name in the tree.
pub fn beside(ui: &mut egui::Ui, v: &Value) {
    let t = RichText::new(format!("· {}", v.text));
    ui.label(if v.unsettled { t.color(warning_text(ui)) } else { t }).on_hover_text(&v.tip);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn found(trend: Option<Trend>) -> Answer {
        let of = |report: &str, value: &str| report_table::Found { report: report.into(), value: value.into() };
        Answer { values: vec![of("Drag coefficient", "1.139"), of("Drag force", "12.31 N")], trend, in_words: "It is so.".into() }
    }

    #[test]
    fn the_box_says_what_the_run_found_and_how_it_ended() {
        let said = |stand: Stand, a: Option<&Answer>, outdated: Option<&str>| -> Vec<(Tone, String)> { lines(&stand, a, outdated) };
        let settled = found(Some(Trend::Settled));
        let numbers = (Tone::Numbers, String::new());
        assert_eq!(said(Stand::Done, Some(&settled), None), [numbers.clone(), (Tone::Good, "It is so.".into())]);
        assert_eq!(said(Stand::Running, Some(&settled), None), [(Tone::Good, "Running. So far:".into()), numbers.clone()]);
        // still on its way at the end: the numbers stand, with a warning under them
        assert_eq!(said(Stand::Done, Some(&found(Some(Trend::Changing))), None)[1].0, Tone::Warn);
        // stopped: how to go on
        let v = said(Stand::Stopped(Some("iteration 51".into())), Some(&found(None)), None);
        assert_eq!(v.last().unwrap().1, "Stopped at iteration 51: Run goes on from there.");
        assert_eq!(said(Stand::Stopped(None), None, None).len(), 1);
        // changed since: the numbers are the old set-up's, however the run ended
        let v = said(Stand::Done, Some(&settled), Some("the mesh changed since run 3 started"));
        assert_eq!(v[0].0, Tone::Old);
        assert!(v[1].1.contains("the mesh changed since run 3 started") && v.len() == 2, "{v:?}");
        // before its first step a run has no numbers, and a run without reports says it is done
        assert_eq!(said(Stand::NoValues("Making the mesh: snapping 60 %.".into()), None, None), [(Tone::Plain, "Making the mesh: snapping 60 %.".into())]);
        assert_eq!(said(Stand::Done, None, None)[0].0, Tone::Good);
        // a run that failed has no numbers to show, and says why it did
        let failed = |e: &str| said(Stand::Failed(cause(e)), Some(&settled), None);
        assert_eq!(
            failed("the flow diverged (at solvers/solver). lower Momentum under-relaxation (now 0.6)"),
            [(Tone::Bad, "The run failed: the flow diverged. The Output window says more.".into())]
        );
        assert_eq!(failed(fluidcraft::tunnel::DIVERGED)[0].1, "The run failed: the flow diverged. The Output window says more.");
        assert_eq!(failed("")[0].1, "The run failed: the Output window says why.");
        assert!(cause(&"a long word ".repeat(20)).chars().count() <= 92);
    }

    /// The values follow a run as it goes, and a change to a report; between them nothing is
    /// worked out again.
    #[test]
    fn the_values_follow_the_run_and_the_reports() {
        use serde_json::json;
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-answer-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let mut s = Session::default();
        let ok = |s: &mut Session, c: &str, p: serde_json::Value| fluidcraft_api::execute(s, c, p).unwrap_or_else(|e| panic!("{c}: {e}"));
        ok(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
        ok(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")}));
        ok(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}}));
        ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
        ok(&mut s, "solver.use_mesh", json!({"mesh": "Block"}));
        ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
        ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
        let ctx = egui::Context::default();
        let mut a = Answers::default();
        a.update(&s, None, &ctx);
        assert!(a.answer.is_none() && a.values.is_empty(), "no run yet: {:?}", a.values);
        ok(&mut s, "run.start", json!({}));
        ok(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));
        std::thread::sleep(EVERY);
        a.update(&s, None, &ctx);
        let answer = a.answer.clone().expect("the run's answer");
        assert_eq!(answer.values.iter().map(|f| f.report.as_str()).collect::<Vec<_>>(), ["Drag coefficient", "Drag force"], "{answer:?}");
        assert_eq!(answer.in_words, "Too few steps to tell whether it has settled.");
        let v = &a.values["Drag force"];
        assert!(v.text.ends_with(" N") && v.tip.starts_with("From run 1 at iteration 5. ") && !v.unsettled, "{v:?}");
        // a report renamed shows under its new name
        ok(&mut s, "object.rename", json!({"kind": "report", "name": "Drag force", "new_name": "Pull"}));
        std::thread::sleep(EVERY);
        a.update(&s, None, &ctx);
        assert!(a.values.contains_key("Pull") && !a.values.contains_key("Drag force"), "{:?}", a.values.keys());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
