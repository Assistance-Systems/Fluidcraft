// SPDX-License-Identifier: AGPL-3.0-or-later
//! Edit > History…: the steps Undo and Redo go through, newest first, in plain words with when and
//! who made them (you, an agent, a script); a click on one goes back or forward to just after it
//! as one move (`case.undo {steps}`, `case.redo {steps}`), and the last row, Start, goes back to
//! before them all. The Journal tab lists every command of this session as `journal.get` gives it,
//! those that failed or changed nothing too, and saves the successful ones as a macro
//! (`journal.save`) that Play macro… runs again (`script.run`), on this case or another.

use eframe::egui::{self, RichText};
use fluidcraft_api::journal::Step;
use fluidcraft_api::Session;

/// The journal's rows shown at most; a macro saves them all.
const JOURNAL_ROWS: usize = 300;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Tab {
    #[default]
    Steps,
    Journal,
}

/// What the window asks Studio to do.
#[derive(Debug, PartialEq)]
pub enum Act {
    /// Undo (with `redo`: redo) this many steps at once.
    Go { redo: bool, steps: usize },
    /// Save the journal's successful commands as a macro.
    SaveMacro,
    /// Run a macro saved before.
    PlayMacro,
}

#[derive(Default)]
pub struct HistoryWindow {
    pub open: bool,
    tab: Tab,
}

/// Who made a step, as the window says it.
pub fn who(by: &str) -> &str {
    match by {
        "user" | "" => "you",
        other => other,
    }
}

/// Where a click on `t` goes, and whether it can while a run goes: `back` and `forward` are how
/// many steps of undo and redo can be done now.
fn go(t: &Step, back: usize, forward: usize) -> (Option<Act>, bool) {
    match (t.undone, t.steps) {
        (false, 0) => (None, true),
        (true, n) => (Some(Act::Go { redo: true, steps: n }), n <= forward),
        (false, n) => (Some(Act::Go { redo: false, steps: n }), n <= back),
    }
}

impl HistoryWindow {
    /// The window, when open; what it asks for. `running`: a run goes, so only the steps on what
    /// it takes as it goes can be undone or redone.
    pub fn show(&mut self, ctx: &egui::Context, s: &Session, running: bool) -> Option<Act> {
        if !self.open {
            return None;
        }
        let mut act = None;
        let mut open = self.open;
        crate::modal::window(ctx, "History").open(&mut open).default_size([560.0, 420.0]).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut self.tab, Tab::Steps, "Undo history").on_hover_text("The steps Undo and Redo go through");
                ui.selectable_value(&mut self.tab, Tab::Journal, "Journal").on_hover_text("Every command of this session, also those that failed or changed nothing");
            });
            ui.separator();
            act = match self.tab {
                Tab::Steps => steps(ui, s, running),
                Tab::Journal => journal(ui, s),
            };
        });
        self.open = open;
        act
    }
}

/// The Undo history tab.
fn steps(ui: &mut egui::Ui, s: &Session, running: bool) -> Option<Act> {
    let list = s.history.steps(&s.case);
    if list.is_empty() {
        ui.weak("No changes yet. Each change to the case is listed here, newest first, and a click on one goes back to it.");
        return None;
    }
    // while a run goes, only steps on what it takes as it goes can be undone or redone
    let (back, forward) = if running { (s.live_steps(false, usize::MAX), s.live_steps(true, usize::MAX)) } else { (usize::MAX, usize::MAX) };
    ui.weak("Click a step to go back, or forward, to just after it; the last row, Start, goes back to before them all. Undone steps are grey until a new change replaces them.");
    let mut act = None;
    egui::ScrollArea::vertical().auto_shrink([false, true]).show(ui, |ui| {
        egui::Grid::new("history steps").num_columns(3).striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
            for t in &list {
                let here = !t.undone && t.steps == 0;
                let (to, can) = go(t, back, forward);
                let text = if t.undone { RichText::new(&t.label).weak().italics() } else { RichText::new(&t.label) };
                let r = ui.add_enabled(can, egui::Button::selectable(here, text));
                let r = match &to {
                    _ if here => r.on_hover_text("The case is here now"),
                    Some(Act::Go { redo: true, steps }) => r.on_hover_text(format!("Go forward to just after this step: redo {}", count(*steps))),
                    Some(Act::Go { steps, .. }) => r.on_hover_text(format!("Go back to just after this step: undo {}", count(*steps))),
                    _ => r,
                }
                .on_disabled_hover_text("Waits until the run stops: while a run goes, only steps on stopping criteria, reports, plots, scenes, derived parts, field functions, the numerics and the Step count");
                if r.clicked() {
                    act = to;
                }
                ui.label(who(&t.by));
                ui.weak(if t.at_ms > 0 { crate::manage::ago(t.at_ms) } else { String::new() });
                ui.end_row();
            }
            // before them all
            let n = s.history.undo_steps();
            let r = ui.add_enabled(n > 0 && n <= back, egui::Button::selectable(n == 0, RichText::new("Start: the case before these steps").weak()));
            let r = if n > 0 { r.on_hover_text(format!("Go back to before every step listed: undo {}", count(n))) } else { r.on_hover_text("The case is here now") };
            if r.on_disabled_hover_text("Waits until the run stops").clicked() && n > 0 {
                act = Some(Act::Go { redo: false, steps: n });
            }
            ui.label("");
            ui.label("");
            ui.end_row();
        });
    });
    act
}

/// "1 step", "3 steps".
fn count(n: usize) -> String {
    format!("{n} step{}", if n == 1 { "" } else { "s" })
}

/// The Journal tab.
fn journal(ui: &mut egui::Ui, s: &Session) -> Option<Act> {
    let entries = s.history.entries();
    let mut act = None;
    ui.horizontal(|ui| {
        let any = entries.iter().any(|e| e.ok);
        if ui
            .add_enabled(any, egui::Button::new("Save as macro…"))
            .on_hover_text("Write the commands that worked to a file (JSON lines), to run again with Play macro… or by an agent (script.run)")
            .on_disabled_hover_text("No command has worked yet")
            .clicked()
        {
            act = Some(Act::SaveMacro);
        }
        if ui.button("Play macro…").on_hover_text("Run the commands of a macro saved before on this case, each a step Undo takes back; it stops at the first that fails").clicked() {
            act = Some(Act::PlayMacro);
        }
    });
    ui.separator();
    if entries.is_empty() {
        ui.weak("No commands yet. Every change made in Studio, by an agent or by a script is listed here.");
        return act;
    }
    if entries.len() > JOURNAL_ROWS {
        ui.weak(format!("The latest {JOURNAL_ROWS} of {} commands; Save as macro saves them all.", entries.len()));
    }
    egui::ScrollArea::vertical().auto_shrink([false, true]).show(ui, |ui| {
        egui::Grid::new("journal").num_columns(4).striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
            for e in entries.iter().rev().take(JOURNAL_ROWS) {
                let what = if e.label.is_empty() { e.command.clone() } else { e.label.clone() };
                let r = if e.ok { ui.label(what) } else { ui.colored_label(crate::preflight::ERR, what) };
                let mut tip = format!("{} {}", e.command, e.params);
                if let Some(err) = &e.error {
                    tip = format!("{tip}\nfailed: {err}");
                } else if !e.undoable {
                    tip.push_str("\nchanged nothing Undo takes back");
                }
                r.on_hover_text(tip);
                ui.label(if e.ok { "" } else { "failed" });
                ui.label(who(&e.by));
                ui.weak(crate::manage::ago(e.at_ms));
                ui.end_row();
            }
        });
    });
    act
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_api::execute;
    use serde_json::json;

    #[test]
    fn a_step_goes_back_or_forward_to_right_after_it() {
        let mut s = Session::default();
        execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
        execute(&mut s, "case.set", json!({"speed": 14.0})).unwrap();
        execute(&mut s, "case.set", json!({"speed": 16.0})).unwrap();
        execute(&mut s, "case.undo", json!({})).unwrap();
        let list = s.history.steps(&s.case);
        let all = usize::MAX;
        // newest first: the undone one, the latest done (here), the first
        assert_eq!(go(&list[0], all, all).0, Some(Act::Go { redo: true, steps: 1 }));
        assert_eq!(go(&list[1], all, all), (None, true));
        assert_eq!(go(&list[2], all, all).0, Some(Act::Go { redo: false, steps: 1 }));
        // during a run that lets nothing be undone, the steps are greyed
        assert!(!go(&list[2], 0, 0).1);
        assert!(!go(&list[0], 0, 0).1);
        assert_eq!(who("user"), "you");
        assert_eq!(who("agent"), "agent");
    }

    #[test]
    fn the_window_draws_both_tabs() {
        let ctx = egui::Context::default();
        let mut s = Session::default();
        execute(&mut s, "case.set", json!({"speed": 12.0})).unwrap();
        assert!(execute(&mut s, "object.delete", json!({"kind": "report", "name": "nope"})).is_err());
        let mut w = HistoryWindow { open: true, ..Default::default() };
        for tab in [Tab::Steps, Tab::Journal] {
            w.tab = tab;
            let out = ctx.run_ui(egui::RawInput::default(), |ui| {
                assert_eq!(w.show(ui.ctx(), &s, false), None);
            });
            out.drop_without_applying_deltas();
        }
        assert!(w.open);
    }
}
