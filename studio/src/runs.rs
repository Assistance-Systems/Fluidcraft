// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Runs tab: the runs of the case in a table, newest first, each with its answer, how far that
//! is from the run before it and what was changed since; and for the one picked its flow, its
//! set-up and its folder. Other reports than those of the answer can have a column, also those that
//! came after the runs. The table is the command layer's ([`fluidcraft_api::runs::table`]), as
//! `results.list` gives it.

use crate::preflight::{error_text, ok_text, warning_text};
use eframe::egui::containers::menu::{MenuButton, MenuConfig};
use eframe::egui::{self, PopupCloseBehavior, RichText};
use fluidcraft::case::Case;
use fluidcraft_api::changes;
use fluidcraft_api::meshstudy::{self, MeshStudy};
use fluidcraft_api::report_table::{at_a_glance, in_words, trend_words, Row, Trend};
use fluidcraft_api::runs::{self, Line, Reading, ReportsSince};
use fluidcraft_api::{study, Session};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::{Duration, Instant};

/// How long reading runs may hold up a frame.
const FRAME: Duration = Duration::from_millis(12);
/// How often the runs are looked at when nothing here changed: a queued job can end one.
const EVERY: Duration = Duration::from_secs(1);
/// The same while the flows of runs are being read.
const READING: Duration = Duration::from_millis(100);
/// The reports that get a column at most where none were picked.
const REPORTS: usize = 3;

/// What was asked for in the tab.
#[derive(Clone, Debug, PartialEq)]
pub enum Ask {
    /// Look at the flow the run ended with.
    Flow(u32),
    /// Make its set-up the case's.
    SetUp(u32),
    Folder(PathBuf),
    /// Try several values of something.
    Study,
    /// The table went to the clipboard, with this many runs.
    Copied(usize),
}

#[derive(Default)]
pub struct RunsTab {
    /// The runs read so far, newest first.
    lines: Vec<Arc<Line>>,
    /// How many are still to be read.
    left: usize,
    /// The reports with a column, where they were picked; none: those of the newest answer.
    pub columns: Option<Vec<String>>,
    /// The reports that came after the runs, and how many runs are still to be looked at for them.
    since: ReportsSince,
    to_look_at: usize,
    /// The flows of the runs being read for those.
    reading: Option<Reading>,
    /// The run the others are compared with; none: each with the one before it.
    with: Option<u32>,
    picked: Option<u32>,
    /// What the runs say of the mesh of the one picked, and its number.
    mesh: Option<(u32, Option<MeshStudy>)>,
    /// What the lines were made from: the case's revision, the session's run, whether it goes, and how many flows were read.
    key: Option<(u64, u64, bool, usize)>,
    at: Option<Instant>,
}

impl RunsTab {
    /// The tab of another case, with `columns` as they were picked for it.
    pub fn of(columns: Option<Vec<String>>) -> RunsTab {
        RunsTab { columns, ..Default::default() }
    }

    /// Read the runs, a bit in each frame until all are here.
    fn update(&mut self, s: &Session, ctx: &egui::Context) {
        if self.reading.as_ref().is_some_and(Reading::is_finished) {
            (self.reading, self.at) = (None, None);
        }
        let read = self.reading.as_ref().map_or(0, |r| r.progress().0);
        let key = Some((s.revision(), s.run_id, s.running(), read));
        let due = self.at.is_none_or(|t| t.elapsed() >= EVERY);
        if self.reading.is_some() {
            ctx.request_repaint_after(READING);
        }
        if self.left == 0 && self.to_look_at == 0 && self.key == key && !due {
            return;
        }
        if self.key != key {
            self.mesh = None;
        }
        (self.lines, self.left) = runs::table(s, self.with, Some(FRAME));
        (self.key, self.at) = (key, Some(Instant::now()));
        // (what was found stands until all the runs were looked at again)
        if self.left == 0 {
            let (since, left) = s.reports_since_runs(Some(FRAME));
            self.to_look_at = left;
            if left == 0 {
                self.since = since;
            }
        }
        if self.left + self.to_look_at > 0 {
            ctx.request_repaint();
        } else {
            ctx.request_repaint_after(EVERY);
        }
        // the case is another one now, or the run is gone
        if self.left == 0 && self.with.is_some_and(|n| self.lines.iter().all(|l| l.run != n)) {
            (self.with, self.at) = (None, None);
        }
    }

    /// The reports that a column can be of: first those of the newest answer, then the case's others, then those that only runs
    /// have.
    fn all(&self, case: &Case) -> Vec<String> {
        let newest = self.lines.iter().find_map(|l| l.answer.as_ref());
        let answered = newest.iter().flat_map(|a| &a.values).map(|f| &f.report);
        let of_runs = self.lines.iter().flat_map(|l| &l.rows).map(|r| &r.name);
        let mut all: Vec<String> = vec![];
        for n in answered.chain(case.reports.iter().map(|r| &r.name)).chain(of_runs) {
            if !all.contains(n) {
                all.push(n.clone());
            }
        }
        all
    }

    /// The reports with a column: those picked, or else those that the newest run with an answer was made for.
    fn reports(&self, case: &Case) -> Vec<String> {
        match &self.columns {
            Some(picked) => self.all(case).into_iter().filter(|n| picked.contains(n)).collect(),
            None => {
                let newest = self.lines.iter().find_map(|l| l.answer.as_ref());
                newest.map(|a| a.values.iter().take(REPORTS).map(|f| f.report.clone()).collect()).unwrap_or_default()
            }
        }
    }

    /// The menu that picks the reports with a column.
    fn pick_columns(&mut self, ui: &mut egui::Ui, case: &Case, reports: &[String]) {
        let stays = MenuConfig::new().close_behavior(PopupCloseBehavior::CloseOnClickOutside);
        let (r, _) = MenuButton::new("Columns").config(stays).ui(ui, |ui| {
            egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| {
                for n in self.all(case) {
                    let mut on = reports.contains(&n);
                    if ui.checkbox(&mut on, &n).changed() {
                        let mut picked: Vec<String> = reports.iter().filter(|r| **r != n).cloned().collect();
                        picked.extend(on.then_some(n));
                        self.columns = Some(picked);
                    }
                }
            });
            ui.separator();
            if ui.add_enabled(self.columns.is_some(), egui::Button::new("Those of the answer")).clicked() {
                self.columns = None;
            }
        });
        r.on_hover_text("The reports that have a column");
    }

    /// What is told of the reports that came after the runs, with the button that has them read from the flows.
    fn reports_since(&mut self, ui: &mut egui::Ui, s: &Session, reports: &[String]) {
        if let Some((done, of)) = self.reading.as_ref().map(Reading::progress) {
            ui.horizontal(|ui| {
                ui.spinner();
                ui.label(format!("Reading the flow of run {} of {of} …", (done + 1).min(of)));
            });
        } else if !self.since.runs.is_empty() {
            let ReportsSince { added, changed, runs } = self.since.clone();
            let new = study::ReportsSince { added, changed, runs: 0 };
            let (since, button, tip) = crate::study::with_the_reports(&new, runs.len(), &which(&runs, self.lines.len()));
            ui.horizontal_wrapped(|ui| {
                ui.label(since);
                if ui.button(button).on_hover_text(tip).clicked() {
                    self.read(s, reports);
                }
            });
        }
    }

    /// Have the reports that came after the runs read from their flows, and give each a column beside `reports`.
    fn read(&mut self, s: &Session, reports: &[String]) {
        self.reading = Reading::start(s, &self.since.runs);
        let new = self.since.added.iter().chain(&self.since.changed).filter(|n| !reports.contains(n));
        let columns: Vec<String> = reports.iter().chain(new).cloned().collect();
        if columns != reports {
            self.columns = Some(columns);
        }
        self.since = ReportsSince::default();
    }

    pub fn show(&mut self, ui: &mut egui::Ui, s: &Session) -> Option<Ask> {
        self.update(s, ui.ctx());
        if self.lines.is_empty() {
            let t = if self.left > 0 {
                "Reading the runs …"
            } else {
                "No runs yet. Each run of the case comes to stand here, with its answer and what was changed since the run before it."
            };
            ui.centered_and_justified(|ui| ui.weak(t));
            return None;
        }
        let mut ask = None;
        let reports = self.reports(&s.case);
        ui.horizontal(|ui| {
            if ui.button("Copy").on_hover_text("Copy the table, tab-separated: it pastes into a spreadsheet as rows and columns").clicked() {
                ui.ctx().copy_text(text(&self.lines, &reports));
                ask = Some(Ask::Copied(self.lines.len()));
            }
            if ui.button("Try several values…").on_hover_text("A parameter study: the case with several speeds, angles, sizes or anything else it has, a run for each").clicked()
            {
                ask = Some(Ask::Study);
            }
            self.pick_columns(ui, &s.case, &reports);
            if let Some(n) = self.with {
                if ui.button("Compare each with the run before it").clicked() {
                    (self.with, self.at) = (None, None);
                }
                ui.weak(format!("Compared with run {n}."));
            }
            if self.left > 0 {
                ui.weak(format!("Reading {} more …", self.left));
            }
        });
        self.reports_since(ui, s, &reports);
        ui.separator();
        let picked = self.picked.and_then(|n| self.lines.iter().find(|l| l.run == n)).cloned();
        if let Some(l) = picked.as_ref().filter(|l| self.mesh.as_ref().is_none_or(|m| m.0 != l.run)) {
            self.mesh = Some((l.run, runs::find(s, l.run).and_then(|r| meshstudy::of_run(s, &r))));
        }
        let mesh = self.mesh.as_ref().and_then(|m| m.1.as_ref());
        egui::Panel::bottom("the run picked").resizable(true).default_size(150.0).min_size(60.0).show(ui, |ui| {
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| match &picked {
                Some(l) => {
                    let asked = details(ui, l, mesh, self.with == Some(l.run));
                    if let Some(Details::CompareWith(n)) = asked {
                        (self.with, self.at) = (Some(n), None);
                    }
                    if let Some(Details::Ask(a)) = asked {
                        ask = Some(a);
                    }
                }
                None => {
                    ui.weak("Click a run to see all that was changed, look at its flow or go back to its set-up.");
                }
            });
        });
        let mut pick = None;
        egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
            let since = if self.with.is_some() { "Changed since that run" } else { "Changed since the run before" };
            // the widest value of each report: what it changed by stands in line after it
            let widest = |n: &String| self.lines.iter().filter_map(|l| Some(at_a_glance(l.of(n)?)?.chars().count())).max().unwrap_or(1);
            let columns: Vec<(&String, usize)> = reports.iter().map(|n| (n, widest(n))).collect();
            egui::Grid::new("runs").striped(true).num_columns(8 + reports.len()).spacing([14.0, 4.0]).show(ui, |ui| {
                ui.strong("Run");
                for r in &reports {
                    ui.strong(heading(r));
                }
                for h in [since, "At the end", "Fidelity", "Cells", "Took", "Started"] {
                    ui.strong(heading(h));
                }
                ui.end_row();
                for l in &self.lines {
                    if row(ui, l, &columns, self.picked == Some(l.run)) {
                        pick = Some(l.run);
                    }
                }
            });
        });
        if let Some(n) = pick {
            // (a second click puts it back)
            self.picked = Some(n).filter(|n| self.picked != Some(*n));
        }
        ask
    }
}

/// `runs`, newest first, of the `all` in the table: "run 3", "runs 1 and 2", "these runs".
fn which(runs: &[u32], all: usize) -> String {
    const NAMED: usize = 4;
    match runs {
        [one] => format!("run {one}"),
        _ if runs.len() >= all => "these runs".into(),
        _ if runs.len() <= NAMED => format!("runs {}", meshstudy::and(&runs.iter().rev().map(u32::to_string).collect::<Vec<_>>())),
        _ => format!("{} of these runs", runs.len()),
    }
}

/// A column's heading, on two lines when it is long: a column is as wide as the values in it need.
pub fn heading(t: &str) -> String {
    const LONG: usize = 18;
    let middle = t.len() / 2;
    match t.match_indices(' ').min_by_key(|(i, _)| i.abs_diff(middle)).filter(|_| t.chars().count() > LONG) {
        Some((i, _)) => format!("{}\n{}", &t[..i], &t[i + 1..]),
        None => t.to_string(),
    }
}

/// A run's row of the table, with its `reports` and how wide each one's values are; true when it was
/// clicked.
fn row(ui: &mut egui::Ui, l: &Line, reports: &[(&String, usize)], picked: bool) -> bool {
    let r = ui.selectable_label(picked, l.run.to_string());
    let first = r.rect;
    let mut clicked = match &l.variant {
        Some(v) => r.on_hover_text(format!("Made by a parameter study, with {v}")),
        None => r,
    }
    .clicked();
    let wrong = l.answer.as_ref().is_some_and(|a| a.wrong);
    // what the run was made for, or without an answer the first of the columns
    let main = l.answer.as_ref().and_then(|a| a.values.first()).map(|f| f.report.as_str()).or(reports.first().map(|(n, _)| n.as_str()));
    for (n, wide) in reports {
        ui.horizontal(|ui| {
            match l.of(n).and_then(|r| Some((r, at_a_glance(r)?))) {
                Some((r, v)) => {
                    let v = RichText::new(format!("{v:<wide$}")).monospace();
                    ui.label(if wrong { v.weak() } else { v }).on_hover_text(whole(r, l.state == "running"))
                }
                None => ui.weak("–"),
            };
            if let Some((w, c)) = l.was(n).and_then(|w| Some((w, w.change.clone()?))) {
                ui.label(c).on_hover_text(format!("{} in run {}", w.value, l.beside.as_ref().map_or(0, |b| b.before)));
            }
        });
    }
    let (short, all) = changed(l);
    let r = ui.add(egui::Label::new(short).sense(egui::Sense::click()));
    clicked |= if all.is_empty() { r } else { r.on_hover_text(all) }.clicked();
    ending(ui, l, main.and_then(|n| l.of(n)));
    ui.label(l.fidelity.unwrap_or("–"));
    ui.label(l.cells.map_or("–".into(), |n| fluidcraft_api::meshcheck::count(n as usize)));
    ui.label(l.took_s.map_or("–".into(), fluidcraft::preflight::duration));
    let last = ui.label(crate::manage::ago(l.started_ms));
    clicked |= row_clicked(ui, first, &last);
    ui.end_row();
    clicked
}

/// Whether the row of a table from the rectangle `first` to `last` was clicked, wherever on it.
pub fn row_clicked(ui: &egui::Ui, first: egui::Rect, last: &egui::Response) -> bool {
    ui.rect_contains_pointer(first.union(last.rect)) && ui.input(|i| i.pointer.primary_clicked())
}

/// A report's value with all it has to say. `going`: the run is not at its end.
fn whole(r: &Row, going: bool) -> String {
    if r.made_after {
        return in_words(r, going);
    }
    let n = |v: Option<f64>| v.map(|v| fluidcraft_api::report_table::number(r.read(v))).unwrap_or_else(|| "–".into());
    format!("At the end {}, mean {}, from {} to {} {}\n{}", n(r.latest), n(r.mean), n(r.min), n(r.max), r.unit, in_words(r, going))
}

/// What was changed for a run, in the table and in full.
fn changed(l: &Line) -> (RichText, String) {
    const SHOWN: usize = 2;
    match &l.beside {
        None => (RichText::new("the first run").weak(), String::new()),
        Some(b) if b.changed.is_empty() && b.goes_on => (RichText::new("went on from an earlier run").weak(), String::new()),
        Some(b) if b.changed.is_empty() => (RichText::new("nothing").weak(), "The same set-up as the run it is compared with".into()),
        Some(b) => {
            let all: Vec<String> = b.changed.iter().map(|c| c.text()).collect();
            (RichText::new(changes::line(&b.changed, SHOWN)), all.join("\n"))
        }
    }
}

/// How a run ended, or how its first report stood then.
fn ending(ui: &mut egui::Ui, l: &Line, main: Option<&Row>) {
    let trend = main.map(trend_words).unwrap_or_default();
    let wrong = l.answer.as_ref().filter(|a| a.wrong);
    let (text, color) = match (l.state.as_str(), main.and_then(|r| r.trend)) {
        ("running", _) => ("running".to_string(), Some(ok_text(ui))),
        ("failed", _) => ("failed".into(), Some(error_text(ui))),
        _ if wrong.is_some() => ("wrong".into(), Some(error_text(ui))),
        ("stopped", _) if trend.is_empty() => ("stopped".into(), None),
        ("stopped", t) => (format!("stopped, {trend}"), (t == Some(Trend::Changing)).then(|| warning_text(ui))),
        (_, Some(Trend::Changing)) => (trend, Some(warning_text(ui))),
        _ => (trend, None),
    };
    let r = match color {
        Some(c) => ui.colored_label(c, text),
        None => ui.label(text),
    };
    let what = if l.steady { "iterations" } else { "time steps" };
    let ended = match &l.reason {
        Some(why) => format!("{} after {} {what}: {why}", upper_first(&l.state), l.steps),
        None => format!("{} after {} {what}", upper_first(&l.state), l.steps),
    };
    r.on_hover_text(match wrong {
        Some(a) => format!("{}\n\n{ended}", a.in_words),
        None => ended,
    });
}

fn upper_first(t: &str) -> String {
    let mut c = t.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

enum Details {
    CompareWith(u32),
    Ask(Ask),
}

/// All there is to say of the run picked, and what can be done with it.
fn details(ui: &mut egui::Ui, l: &Line, mesh: Option<&MeshStudy>, is_base: bool) -> Option<Details> {
    let mut asked = None;
    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        ui.strong(format!("Run {}", l.run));
        let flow = ui
            .add_enabled(l.state != "running", egui::Button::new("Show its flow"))
            .on_hover_text("The scenes show the flow this run ended with, until you close it or run the case again");
        if flow.clicked() {
            asked = Some(Details::Ask(Ask::Flow(l.run)));
        }
        let again = ui.button("Use its set-up").on_hover_text(
            "The part, the physics, the mesh and the solver settings as this run had them. Scenes, plots and reports stay as they are now, and Undo brings back what you have.",
        );
        if again.clicked() {
            asked = Some(Details::Ask(Ask::SetUp(l.run)));
        }
        let base = ui
            .add_enabled(!is_base, egui::Button::new("Compare the others with it"))
            .on_hover_text("Every run then says what differs from this one, instead of from the run before it");
        if base.clicked() {
            asked = Some(Details::CompareWith(l.run));
        }
        if ui.button("Open its folder").on_hover_text(l.folder.display().to_string()).clicked() {
            asked = Some(Details::Ask(Ask::Folder(l.folder.clone())));
        }
    });
    if let Some(v) = &l.variant {
        ui.label(format!("Made by a parameter study, with {v}. The case itself was not changed."));
    }
    if let Some(a) = &l.answer {
        let more: String = [&a.over, &a.divided].into_iter().flatten().map(|x| format!("{x}. ")).collect();
        ui.label(format!("{}. {more}{}", a.line(), a.in_words));
    }
    if let Some(m) = mesh {
        ui.label(&m.in_words).on_hover_text(crate::answer::how_far(m));
    }
    if let Some(b) = &l.beside {
        if b.changed.is_empty() {
            ui.label(format!("{}.", b.line(1)));
        } else {
            ui.label(format!("Changed since run {}:", b.before));
            for c in &b.changed {
                ui.label(format!("  •  {}", c.text()));
            }
        }
        if let Some(t) = b.to_pick_one {
            ui.label(format!("{t}."));
        }
    }
    asked
}

/// The table for a spreadsheet: the numbers in full, a column each.
fn text(lines: &[Arc<Line>], reports: &[String]) -> String {
    let head = |r: &String| {
        let unit = lines.iter().flat_map(|l| &l.rows).find(|x| x.name == *r && !x.unit.is_empty()).map(|x| format!(" [{}]", x.unit));
        format!("{r}{}\t{r}, change", unit.unwrap_or_default())
    };
    let mut out = format!("Run\t{}\tChanged since\tChanges\tState\tFidelity\tCells\tSteps\tSeconds\tFolder\n", reports.iter().map(head).collect::<Vec<_>>().join("\t"));
    for l in lines {
        let mut cells = vec![l.run.to_string()];
        for n in reports {
            let r = l.rows.iter().find(|r| r.name == *n);
            let v = r.and_then(|r| if r.trend == Some(Trend::Swings) { r.mean } else { r.latest });
            cells.push(v.map(|v| v.to_string()).unwrap_or_default());
            cells.push(l.was(n).and_then(|w| w.change.clone()).unwrap_or_default());
        }
        let b = l.beside.as_ref();
        cells.push(b.map(|b| format!("run {}", b.before)).unwrap_or_default());
        cells.push(b.map(|b| b.changed.iter().map(|c| c.text()).collect::<Vec<_>>().join("; ")).unwrap_or_default());
        cells.push(l.state.clone());
        cells.push(l.fidelity.unwrap_or_default().to_string());
        cells.push(l.cells.map(|n| n.to_string()).unwrap_or_default());
        cells.push(l.steps.to_string());
        cells.push(l.took_s.map(|t| t.to_string()).unwrap_or_default());
        cells.push(l.folder.display().to_string());
        out += &cells.iter().map(|c| c.replace(['\t', '\n'], " ")).collect::<Vec<_>>().join("\t");
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_api::report_table::{Answer, Found};

    fn line(run: u32, answered: &[&str], rows: &[&str]) -> Arc<Line> {
        let values = answered.iter().map(|n| Found { report: n.to_string(), value: "1".into() }).collect();
        let answer = Answer { values, trend: None, in_words: String::new(), over: None, divided: None, wrong: false };
        let rows = rows.iter().map(|n| Row { name: n.to_string(), latest: Some(1.0), ..Default::default() }).collect();
        Arc::new(Line {
            run,
            folder: PathBuf::new(),
            state: "finished".into(),
            reason: None,
            started_ms: 0,
            took_s: None,
            steps: 5,
            steady: true,
            fidelity: None,
            cells: None,
            variant: None,
            answer: Some(answer),
            beside: None,
            rows,
        })
    }

    /// The answer's reports have the columns until others are picked, and those stand in one order whatever they were picked in.
    #[test]
    fn a_column_can_be_of_any_report_of_the_case_or_of_a_run() {
        let case = Case::default();
        let own: Vec<String> = case.reports.iter().map(|r| r.name.clone()).collect();
        let mut t = RunsTab { lines: vec![line(2, &[&own[1]], &[&own[1], "One since deleted"]), line(1, &[&own[0]], &[&own[0]])], ..Default::default() };
        assert_eq!(t.reports(&case), own[1..2]);
        let all = t.all(&case);
        assert_eq!((&all[..2], all.len(), all.last().unwrap().as_str()), (&[own[1].clone(), own[0].clone()][..], own.len() + 1, "One since deleted"));
        t.columns = Some(vec!["One since deleted".into(), own[0].clone(), "One that is nowhere".into(), own[1].clone()]);
        assert_eq!(t.reports(&case), [&own[1], &own[0], "One since deleted"]);
        t.columns = Some(vec![]);
        assert!(t.reports(&case).is_empty());
    }

    #[test]
    fn the_runs_a_report_came_after_are_named() {
        let said = [which(&[3], 1), which(&[2, 1], 2), which(&[2, 1], 3), which(&[4, 3, 1], 9), which(&[6, 5, 4, 3, 2, 1], 7)];
        assert_eq!(said, ["run 3", "these runs", "runs 1 and 2", "runs 1, 3 and 4", "6 of these runs"]);
    }

    /// What came after the runs gets a column when it is read, beside those there are; one that has a column keeps it.
    #[test]
    fn what_is_read_from_the_flows_gets_a_column() {
        let s = Session::default();
        let mut t = RunsTab { lines: vec![line(1, &["Drag force"], &["Drag force", "Speed there"])], ..Default::default() };
        t.since = ReportsSince { added: vec![], changed: vec!["Drag force".into()], runs: vec![1] };
        t.read(&s, &t.reports(&s.case));
        assert_eq!((&t.columns, &t.since), (&None, &ReportsSince::default()));
        t.since = ReportsSince { added: vec!["Side force".into()], changed: vec!["Speed there".into()], runs: vec![1] };
        t.read(&s, &t.reports(&s.case));
        assert_eq!(t.columns, Some(vec!["Drag force".into(), "Side force".into(), "Speed there".into()]));
    }
}
