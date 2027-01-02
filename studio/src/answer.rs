// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a run found, where the eye is: its main numbers and whether they have settled in the box
//! above the simulation tree, beside what they were in the run before it and what was changed since
//! ([`fluidcraft_api::runs`]), and each report's value after its name in the tree. The numbers are
//! the Report values table's ([`fluidcraft_api::report_table`]), worked out a few times a second
//! at most: a long run's statistics go through every sample it has.

use crate::preflight::{error_text, ok_text, warning_text};
use eframe::egui::{self, RichText};
use fluidcraft_api::changes::{self, Changed};
use fluidcraft_api::meshstudy::{self, MeshStudy};
use fluidcraft_api::report::StoredRun;
use fluidcraft_api::report_table::{self, Answer, Row, Trend};
use fluidcraft_api::runs::{self, Beside, CaseRun};
use fluidcraft_api::Session;
use std::collections::HashMap;
use std::sync::Arc;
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
    /// The run ended while it still changed, or with a flow that is wrong.
    pub unsettled: bool,
}

/// What the values were worked out from: the run and its samples, whether it goes, and the
/// case's revision (a changed report or reference value, other units).
#[derive(Clone, Copy, Debug, PartialEq)]
struct Key {
    run: u64,
    samples: usize,
    /// How many times the run has given changed reports their values ([`fluidcraft_api::run::Progress::reports_taken`]).
    reports_taken: usize,
    going: bool,
    revision: u64,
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
    /// The run beside the one before it.
    pub beside: Option<Beside>,
    /// That one.
    then: Option<Arc<CaseRun>>,
    /// What was changed since the run that its answer does not hold for any more.
    pub since: Option<Since>,
    /// How far a finer mesh may still move the answer, once runs at other fidelities tell.
    pub mesh: Option<MeshStudy>,
    /// How many runs the case has.
    pub runs: usize,
}

/// What was changed since a run was made.
#[derive(Clone, Debug, PartialEq)]
pub struct Since {
    pub run: u32,
    pub changed: Vec<Changed>,
    /// Another run had the set-up as it is now ([`runs::as_now`]): which, and what it answered.
    pub now: Option<(u32, String)>,
}

impl Answers {
    /// Work the values out again when the run or the case moved on: from the session's run, or in
    /// a case opened again that has not run since, from its newest stored run.
    pub fn update(&mut self, s: &Session, stored: Option<&StoredRun>, ctx: &egui::Context) {
        let stored = stored.filter(|_| s.run.is_none());
        let (run, samples, reports_taken, going) = match (stored, s.run.as_ref()) {
            (Some(st), _) => (st.manifest.run as u64, st.samples.len(), st.given, s.study_makes(st)),
            (None, Some(r)) => r.progress(|p| (s.run_id, p.samples.len(), p.reports_taken, p.state.active())),
            (None, None) => (0, 0, 0, false),
        };
        let key = Key { run, samples, reports_taken, going, revision: s.revision() };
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
        let wrong = match stored {
            Some(st) => st.manifest.energy_spot.clone(),
            None => s.run.as_ref().and_then(|r| r.progress(|p| p.energy_spot.clone())),
        };
        self.answer = if key.samples > 0 { report_table::answer(&s.case, &rows, going, wrong.as_ref()) } else { None };
        // what is changed from run to run is looked up when it can have become something else, not
        // for every sample of a run that goes
        let same_run = |k: Key| (k.run, k.going, k.revision) == (key.run, key.going, key.revision);
        if !self.key.is_some_and(same_run) {
            let shown = runs::shown(s);
            self.runs = s.runs_of_case().len();
            self.then = shown.as_ref().and_then(|r| runs::before(s, r.run));
            self.beside = shown.as_ref().zip(self.then.as_ref()).map(|(r, t)| r.beside(t));
            self.mesh = shown.as_ref().filter(|_| !going).and_then(|r| meshstudy::of_run(s, r));
            self.since = shown.filter(|_| !going).map(|r| Since { run: r.run, changed: runs::since(s, &r), now: None }).filter(|x| x.changed.iter().any(|c| !c.how()));
            if let Some(since) = &mut self.since {
                since.now = runs::as_now(s).and_then(|r| Some((r.run, r.answer()?.line())));
            }
        }
        if let (Some(b), Some(then), Some(a)) = (&mut self.beside, &self.then, &self.answer) {
            b.was = runs::were(&rows, then, a.values.iter().map(|f| f.report.as_str()));
        }
        let wrong = self.answer.as_ref().filter(|a| a.wrong).map(|a| a.in_words.as_str());
        self.values = rows.iter().filter_map(|r| Some((r.name.clone(), value(r, going, what, wrong)?))).collect();
        self.rows = rows;
        self.key = Some(key);
        self.at = Some(Instant::now());
    }
}

/// The value of `r` in the tree, if it has one; `what` is the word for a step of its run, and `wrong`
/// what is wrong with the flow it ended with.
fn value(r: &Row, going: bool, what: &str, wrong: Option<&str>) -> Option<Value> {
    let text = report_table::at_a_glance(r)?;
    let Some(step) = r.step else {
        return Some(Value { text, tip: "From the part and the flow alone: it needs no run.".into(), unsettled: false });
    };
    let mean = r.mean.filter(|_| !r.made_after).map(|m| format!("\nMean over the last quarter of the run: {}", report_table::number(r.read(m)))).unwrap_or_default();
    let stands = wrong.map_or_else(|| report_table::in_words(r, going), String::from);
    let tip = format!("From {} at {what} {step}. {stands}{mean}", r.source);
    Some(Value { text, tip, unsettled: wrong.is_some() || !going && r.trend == Some(Trend::Changing) })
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
/// ("the flow diverged", of "the flow diverged at (0, 1, 2) m (at solvers/solver). lower Momentum …"),
/// and with whose error it is where that is told first ("boundary Inlet: …"). The Output window has
/// all of it.
pub fn cause(error: &str) -> String {
    const LONG: usize = 90;
    /// Words that make what stands before a colon or a bracket more than a name.
    const SAYS: [&str; 14] = ["diverged", "failed", "is", "are", "was", "has", "have", "does", "cannot", "needs", "must", "no", "not", "unknown"];
    let says = |i: &usize| error[..*i].split_whitespace().any(|w| SAYS.contains(&w));
    let after_a_name = [" at (", " (", ": "].iter().filter_map(|p| error.match_indices(p).map(|(i, _)| i).find(says));
    let end = [" (at ", ". ", "; ", "\n"].iter().filter_map(|p| error.find(p)).chain(after_a_name).min().unwrap_or(error.len());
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
    /// What was changed from run to run: a click opens their table.
    Changed,
    /// How far a finer mesh may still move the answer.
    Mesh,
    /// The numbers, a row each.
    Numbers,
    /// The numbers of a set-up that is no more.
    Old,
}

/// What the box says of the run: its answer, how that stands beside the run before it, and what was
/// changed since, which makes it an earlier set-up's.
#[derive(Clone, Copy, Default)]
pub struct Said<'a> {
    pub answer: Option<&'a Answer>,
    pub mesh: Option<&'a MeshStudy>,
    pub beside: Option<&'a Beside>,
    pub since: Option<&'a Since>,
    /// The same as the solver sees it ([`Session::solution_outdated`]), for a change that `since`
    /// does not tell.
    pub outdated: Option<&'a str>,
    /// A study goes on, and the case can start no run before it has ended.
    pub waits: bool,
}

/// How many changes a line of the box writes out.
const CHANGES: usize = 3;

/// The run's lines in the box above the tree: how it stands, what it found and how far to trust
/// that, and what was changed since the run before it.
fn lines(stand: &Stand, said: Said) -> Vec<(Tone, String)> {
    let answer = said.answer;
    // (the numbers of a wrong flow are drawn as those of a set-up that is no more: not to be used)
    let numbers = |tone| answer.map(|a| (if a.wrong { Tone::Old } else { tone }, String::new()));
    let more = answer.into_iter().flat_map(|a| [&a.over, &a.divided]).flatten().map(|x| (Tone::Plain, format!("{x}.")));
    let pick = |b: &Beside| b.to_pick_one.map(|p| format!(" {p}.")).unwrap_or_default();
    let beside = answer.and(said.beside).map(|b| (Tone::Changed, format!("{}.{}", b.line(CHANGES), pick(b))));
    let trust = answer.map(|a| {
        let tone = match a.trend {
            _ if a.wrong => Tone::Bad,
            Some(Trend::Settled) => Tone::Good,
            Some(Trend::Changing) => Tone::Warn,
            _ => Tone::Plain,
        };
        (tone, a.in_words.clone())
    });
    // how sure it is: whether it has settled, and how far the mesh decides it
    let trust = more.chain(trust).chain(answer.and(said.mesh).map(|m| (Tone::Mesh, m.in_words.clone())));
    let mut v = vec![];
    if let (true, Some(old)) = (said.outdated.is_some() || said.since.is_some(), numbers(Tone::Old)) {
        v.push(old);
        let (tone, why) = match (said.since, said.outdated) {
            (Some(s), _) => (Tone::Changed, format!("Changed since run {}: {}", s.run, changes::line(&s.changed, CHANGES))),
            (None, why) => (Tone::Plain, format!("From before a change: {}", why.unwrap_or_default())),
        };
        // (a run may have been made with what the case has now: by a study, or before a change was
        // taken back)
        let next = match said.since.and_then(|s| s.now.as_ref()) {
            Some((run, answer)) => format!(" Run {run} had the set-up as it is now: {answer}."),
            None if said.waits => String::new(),
            None => " Run makes a new run.".into(),
        };
        v.push((tone, format!("{why}.{next}")));
        return v;
    }
    match stand {
        Stand::NoValues(t) => v.push((Tone::Plain, t.clone())),
        Stand::Running if answer.is_none() => v.push((Tone::Good, "Running.".into())),
        Stand::Running => {
            v.push((Tone::Good, "Running. So far:".into()));
            v.extend(numbers(Tone::Numbers));
            v.extend(beside);
        }
        Stand::Done if answer.is_none() => v.push((Tone::Good, "Done. Look at the scenes and the plots.".into())),
        Stand::Done => {
            v.extend(numbers(Tone::Numbers));
            v.extend(trust);
            v.extend(beside);
        }
        Stand::Stopped(Some(at)) => {
            v.extend(numbers(Tone::Numbers));
            v.extend(trust);
            v.extend(beside);
            v.push((Tone::Plain, format!("Stopped at {at}: Run goes on from there.")));
        }
        Stand::Stopped(None) => v.push((Tone::Plain, "Stopped before its first step, so there are no results. Run starts again.".into())),
        Stand::Failed(why) if why.is_empty() => v.push((Tone::Bad, "The run failed: the Output window says why.".into())),
        Stand::Failed(why) => v.push((Tone::Bad, format!("The run failed: {why}. The Output window says more."))),
        Stand::Stored(when) => {
            v.extend(numbers(Tone::Numbers));
            v.extend(trust);
            v.extend(beside);
            v.push((Tone::Plain, format!("{when}.")));
        }
    }
    v
}

/// The table that a click in the box opens.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Table {
    /// Every report's value.
    Values,
    /// The case's runs side by side.
    Runs,
}

/// Draw the run's lines in the box above the tree. Returns the table to open when a line was
/// clicked: the numbers open the reports' values, what was changed the runs.
pub fn show(ui: &mut egui::Ui, stand: &Stand, said: Said) -> Option<Table> {
    let mut open = None;
    for (tone, text) in lines(stand, said) {
        let t = RichText::new(text);
        match tone {
            Tone::Numbers | Tone::Old => {
                if numbers(ui, said, tone == Tone::Old, *stand == Stand::Running) {
                    open = Some(Table::Values);
                }
            }
            Tone::Changed => {
                let r = ui.add(egui::Label::new(t.weak()).sense(egui::Sense::click())).on_hover_cursor(egui::CursorIcon::PointingHand);
                if r.on_hover_text("Click for the runs side by side: what each answered, and what was changed from one to the next").clicked() {
                    open = Some(Table::Runs);
                }
            }
            Tone::Mesh => {
                let how = said.mesh.map(how_far).unwrap_or_default();
                ui.label(t.weak()).on_hover_text(how);
            }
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

/// Each number of the answer with how far a finer mesh may move it, and how that is known.
pub fn how_far(m: &MeshStudy) -> String {
    let one = |e: &fluidcraft_report::uncertainty::Estimate| {
        let unit = if e.unit.is_empty() { String::new() } else { format!(" {}", e.unit) };
        let by = meshstudy::move_of(e).map_or_else(|| "it cannot be told how far".to_string(), |by| format!("± {by}"));
        format!("{} {}{unit}, {by}", e.goal, report_table::number(e.value))
    };
    let runs: Vec<String> = m.grids.iter().map(|g| format!("run {} with {} cells", g.run, fluidcraft_api::meshcheck::count(g.cells as usize))).collect();
    let numbers: Vec<String> = m.estimates.iter().map(one).collect();
    let more = if m.grids.len() < 3 { " A third fidelity gives a better estimate." } else { "" };
    format!(
        "{}.\n\nWorked out from how far the answer moved between {}, with the same set-up otherwise.{more} It says nothing of errors in the models.",
        numbers.join("\n"),
        runs.join(", ")
    )
}

/// The answer's numbers, a row each: the report, its value and how far that is from the run before
/// it (while the run goes, what it was there). True when clicked.
fn numbers(ui: &mut egui::Ui, said: Said, old: bool, going: bool) -> bool {
    let Some(a) = said.answer else { return false };
    let beside = said.beside.filter(|_| !old);
    let r = egui::Grid::new("the run's answer").num_columns(3).spacing([12.0, 2.0]).show(ui, |ui| {
        for f in &a.values {
            ui.label(&f.report);
            let v = RichText::new(&f.value).size(15.0);
            ui.label(if old { v.weak() } else { v.strong() });
            if let Some(w) = beside.and_then(|b| b.was.iter().find(|w| w.report == f.report)) {
                ui.label(match &w.change {
                    Some(c) if !going => c.clone(),
                    _ => format!("was {}", w.value),
                });
            }
            ui.end_row();
        }
    });
    let then = beside.filter(|b| !b.was.is_empty()).map(|b| {
        let was: Vec<String> = b.was.iter().map(|w| format!("{} {}", w.report, w.value)).collect();
        format!("In run {}, before it: {}.\n\n", b.before, was.join(", "))
    });
    let r = r.response.interact(egui::Sense::click()).on_hover_cursor(egui::CursorIcon::PointingHand);
    r.on_hover_text(format!(
        "{}The run's main report, the force behind it and how warm the solids are. Click for every report with its mean, minimum and maximum.",
        then.unwrap_or_default()
    ))
    .clicked()
}

/// The value after a report's name in the tree.
pub fn beside(ui: &mut egui::Ui, v: &Value) {
    let t = RichText::new(format!("· {}", v.text));
    ui.label(if v.unsettled { t.color(warning_text(ui)) } else { t }).on_hover_text(&v.tip);
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::Case;

    fn found(trend: Option<Trend>) -> Answer {
        let of = |report: &str, value: &str| report_table::Found { report: report.into(), value: value.into() };
        Answer { values: vec![of("Drag coefficient", "1.139"), of("Drag force", "12.31 N")], over: None, divided: None, trend, in_words: "It is so.".into(), wrong: false }
    }

    #[test]
    fn the_box_says_what_the_run_found_and_how_it_ended() {
        let said = |stand: Stand, a: Option<&Answer>, outdated: Option<&str>| -> Vec<(Tone, String)> { lines(&stand, Said { answer: a, outdated, ..Said::default() }) };
        let settled = found(Some(Trend::Settled));
        let numbers = (Tone::Numbers, String::new());
        assert_eq!(said(Stand::Done, Some(&settled), None), [numbers.clone(), (Tone::Good, "It is so.".into())]);
        assert_eq!(said(Stand::Running, Some(&settled), None), [(Tone::Good, "Running. So far:".into()), numbers.clone()]);
        // what else the numbers tell stands between them and how sure they are
        let (over, divided) = ("17 °C over the air: 0.85 °C/W", "28 % leaves through Opening 2 and 72 % through Opening 3");
        let more = Answer { over: Some(over.into()), divided: Some(divided.into()), ..settled.clone() };
        let plain = |x: &str| (Tone::Plain, format!("{x}."));
        assert_eq!(said(Stand::Done, Some(&more), None), [numbers.clone(), plain(over), plain(divided), (Tone::Good, "It is so.".into())]);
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
        assert_eq!(cause("the temperature diverged at (0.060, -1.200, 2.600) m (at solvers/solver). lower Energy under-relaxation"), "the temperature diverged");
        assert_eq!(cause("the flow diverged: its speed reached 1.2e6 m/s at (0.060, -1.200, 2.600) m (at solvers/solver)"), "the flow diverged");
        // whose error it is says nothing alone
        for (error, told) in [
            ("boundary Inlet: the function of velocity: unknown name \"q\" (at regions/Fluid)", "boundary Inlet: the function of velocity: unknown name \"q\""),
            ("part \"wing (2)\": the surface is not closed (12 open edges): repair it", "part \"wing (2)\": the surface is not closed"),
            ("C:\\cases\\my part (1).stl: not an STL file. choose another", "C:\\cases\\my part (1).stl: not an STL file"),
        ] {
            assert_eq!(cause(error), told);
        }
        assert_eq!(failed(fluidcraft::tunnel::DIVERGED)[0].1, "The run failed: the flow diverged. The Output window says more.");
        assert_eq!(failed("")[0].1, "The run failed: the Output window says why.");
        assert!(cause(&"a long word ".repeat(20)).chars().count() <= 92);
    }

    /// A flow that the solver found to be wrong: the numbers are drawn as no answer, and the line under
    /// them says so however still they stand.
    #[test]
    fn the_numbers_of_a_wrong_flow_are_no_answer() {
        let a = Answer { wrong: true, trend: None, in_words: "Do not use this answer: the flow is wrong in 12 cells.".into(), ..found(Some(Trend::Settled)) };
        for stand in [Stand::Done, Stand::Stopped(Some("iteration 300".into())), Stand::Stored("Run 3, finished 2 h ago".into())] {
            let v = lines(&stand, Said { answer: Some(&a), ..Said::default() });
            assert_eq!(v[..2], [(Tone::Old, String::new()), (Tone::Bad, a.in_words.clone())], "{stand:?}");
        }
        // the values in the tree have it on their hover, in the colour of what is not final
        let r = Row { name: "Drag force".into(), latest: Some(10.0), step: Some(300), trend: Some(Trend::Settled), ..Row::default() };
        let v = value(&r, false, "iteration", Some(&a.in_words)).unwrap();
        assert!(v.unsettled && v.tip.contains("the flow is wrong in 12 cells") && !v.tip.contains("Settled"), "{v:?}");
        assert!(!value(&r, false, "iteration", None).unwrap().unsettled);
    }

    /// Under the numbers stands what was changed since the run before, and once something is changed
    /// after the run, that.
    #[test]
    fn the_box_says_what_was_changed_from_run_to_run() {
        let (a, b) = (Case::default(), {
            let mut b = Case::default();
            b.tunnel.speed *= 2.0;
            b
        });
        let changed = changes::between(&a, &b, Default::default(), &[]);
        let beside = |changed: &[Changed]| Beside { before: 8, changed: changed.to_vec(), goes_on: false, was: vec![], others: vec![], to_pick_one: None };
        let settled = found(Some(Trend::Settled));
        let (one, none) = (beside(&changed), beside(&[]));
        let said = Said { answer: Some(&settled), beside: Some(&one), ..Said::default() };
        let speed = changed[0].text();
        assert!(speed.starts_with("Speed ") && speed.ends_with(" m/s"), "{speed}");
        assert_eq!(lines(&Stand::Done, said).last().unwrap().1, format!("Changed since run 8: {speed}."));
        assert_eq!(lines(&Stand::Running, said).last().unwrap().1, format!("Changed since run 8: {speed}."));
        assert_eq!(lines(&Stand::Done, Said { beside: Some(&none), ..said }).last().unwrap().1, "Nothing was changed since run 8.");
        // two designs on large cells: what tells them apart
        let designs = Beside { to_pick_one: Some("Run both at Final"), ..one.clone() };
        assert_eq!(lines(&Stand::Done, Said { beside: Some(&designs), ..said }).last().unwrap().1, format!("Changed since run 8: {speed}. Run both at Final."));
        // without an answer there is nothing to set beside another
        assert_eq!(lines(&Stand::Done, Said { answer: None, ..said }).len(), 1);
        // how far a finer mesh may move it stands with how far it has settled
        let mesh = MeshStudy { grids: vec![], estimates: vec![], finest: None, in_words: "A finer mesh may still move it by about 4 %.".into() };
        let v = lines(&Stand::Done, Said { mesh: Some(&mesh), ..said });
        assert_eq!(v.iter().map(|l| l.0).collect::<Vec<_>>(), [Tone::Numbers, Tone::Good, Tone::Mesh, Tone::Changed]);
        let mut since = Since { run: 9, changed, now: None };
        let v = lines(&Stand::Stored("Run 9, finished 2 h ago".into()), Said { since: Some(&since), ..said });
        assert_eq!(v, [(Tone::Old, String::new()), (Tone::Changed, format!("Changed since run 9: {speed}. Run makes a new run."))]);
        // while a study goes on there is no Run to press
        assert_eq!(lines(&Stand::Done, Said { since: Some(&since), waits: true, ..said })[1].1, format!("Changed since run 9: {speed}."));
        // a study made one with what the case has now
        since.now = Some((12, "Drag coefficient 0.351".into()));
        let v = lines(&Stand::Done, Said { since: Some(&since), ..said });
        assert_eq!(v[1].1, format!("Changed since run 9: {speed}. Run 12 had the set-up as it is now: Drag coefficient 0.351."));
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
        // a study's run of the case as it is counts as its newest: while it goes, these are its values so far
        ok(&mut s, "case.set", json!({"speed": 2.0}));
        ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 1_000_000}}));
        let file = dir.join("ball.fluidcraft.toml");
        ok(&mut s, "case.save", json!({"path": file}));
        let mut s = Session::default();
        ok(&mut s, "case.open", json!({"path": file}));
        let mut a = Answers::default();
        a.update(&s, s.stored_run(None).unwrap().as_ref(), &ctx);
        assert_eq!(a.since.as_ref().map(|x| x.run), Some(1), "the speed was changed since");
        ok(&mut s, "study.start", json!({"parameters": [{"key": "speed", "values": [2]}]}));
        let t = std::time::Instant::now();
        let going = loop {
            assert!(t.elapsed().as_secs() < 60, "the study's run gives no values");
            std::thread::sleep(EVERY);
            match s.stored_run(None).unwrap() {
                Some(st) if st.manifest.run == 2 && !st.samples.is_empty() => break st,
                _ => {}
            }
        };
        assert!(s.study_makes(&going));
        a.update(&s, Some(&going), &ctx);
        assert!(a.since.is_none() && a.answer.as_ref().is_some_and(|x| x.in_words.starts_with("So far")), "{:?}", a.answer);
        ok(&mut s, "study.stop", json!({}));
        let ended = s.stored_run(None).unwrap().unwrap();
        assert!(ended.manifest.run == 2 && !s.study_makes(&ended));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
