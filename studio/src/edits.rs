// SPDX-License-Identifier: AGPL-3.0-or-later
//! Edits that settings fields make in place, and the commands they become. A property panel's
//! field changes the case it shows as it is dragged or typed in (so the viewport and the
//! numbers next to it follow); when the field is let go (the drag is released, Enter or Tab, the
//! field loses the keyboard, or a click or a pick from a list, which is done at once) the change
//! is undone and made again through the command layer (`object.patch`, `case.set`; several
//! changes together as `case.batch`). So every edit has one journal line, one undo step with a
//! readable label and an MCP equivalent, however many frames the drag took.

use eframe::egui;
use fluidcraft::case::Case;
use fluidcraft_api::objectpatch::commands_for;
use fluidcraft_api::Session;
use serde_json::{json, Value};

/// What [`Edits::settle`] did at the end of a frame.
#[derive(Debug, PartialEq)]
pub enum Settled {
    /// No field changed the case.
    Nothing,
    /// A field is being dragged or typed in: its change shows, and waits for the field to be let go.
    Editing,
    /// The edit went through the command layer, as `commands` commands (one undo step).
    Done { commands: usize },
    /// The command layer refused the edit (a run that goes, a value that does not fit): the case
    /// is as it was before it; this says why.
    Refused(String),
    /// The case changed in a way no command is made for (an object added or renamed in place, a
    /// setting of the solver): it stays as it is, outside the journal. A panel that does this
    /// should run a command instead.
    Unmapped,
}

/// The state of the edits of fields in Studio's panels.
#[derive(Default)]
pub struct Edits {
    /// The case as the frame began, or as the last command left it.
    frame_start: Option<Case>,
    /// The case as it was when the edit that is going on began.
    open: Option<Case>,
}

/// True while a field is being dragged or typed in.
fn in_progress(ctx: &egui::Context) -> bool {
    ctx.dragged_id().is_some() || ctx.egui_wants_keyboard_input()
}

impl Edits {
    /// The frame begins with `case`.
    pub fn begin_frame(&mut self, case: Case) {
        self.frame_start = Some(case);
    }

    /// A command changed the case: what changes after it is the fields'.
    pub fn rebase(&mut self, case: &Case) {
        self.frame_start = Some(case.clone());
    }

    /// True while an edit waits for its field to be let go.
    pub fn editing(&self) -> bool {
        self.open.is_some()
    }

    /// Make the edit that waits (or that a field made earlier in this frame) a command now, before
    /// another command runs on the case. `None` when there is none.
    pub fn flush(&mut self, s: &mut Session) -> Option<Settled> {
        let base = self.open.take().or_else(|| self.frame_start.as_ref().filter(|b| s.case != **b).cloned())?;
        let r = commit(s, base);
        self.rebase(&s.case.clone());
        Some(r)
    }

    /// The frame ends: an edit that began is made a command when its field is let go; `commanded`:
    /// a command ran this frame.
    pub fn settle(&mut self, ctx: &egui::Context, s: &mut Session, commanded: bool) -> Settled {
        let changed = self.frame_start.as_ref().is_some_and(|b| s.case != *b);
        if changed && self.open.is_none() {
            if commanded {
                // what the command did
                return Settled::Nothing;
            }
            self.open = self.frame_start.clone();
        }
        let Some(base) = self.open.as_ref() else { return Settled::Nothing };
        if in_progress(ctx) {
            return Settled::Editing;
        }
        let base = base.clone();
        self.open = None;
        let r = commit(s, base);
        self.rebase(&s.case.clone());
        r
    }
}

/// Undo the change from `base` to the case, and make it again as commands.
fn commit(s: &mut Session, base: Case) -> Settled {
    if s.case == base {
        return Settled::Nothing;
    }
    let after = std::mem::replace(&mut s.case, base.clone());
    let c = commands_for(&base, &after);
    if c.unmapped || c.commands.is_empty() {
        s.case = after;
        return if c.unmapped { Settled::Unmapped } else { Settled::Nothing };
    }
    let n = c.commands.len();
    let (id, params) = match c.commands.as_slice() {
        [(id, p)] => (id.clone(), p.clone()),
        many => ("case.batch".to_string(), json!({ "commands": many.iter().map(|(c, p)| json!({"command": c, "params": p})).collect::<Vec<Value>>() })),
    };
    match fluidcraft_api::execute(s, &id, params) {
        Ok(_) => Settled::Done { commands: n },
        Err(e) => Settled::Refused(e.message),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, PointerButton, Pos2, RawInput, Rect};

    /// A stopping criterion with `passes` for the fields to edit.
    fn session() -> Session {
        let mut s = Session::default();
        fluidcraft_api::execute(&mut s, "stopping.add", json!({"criterion": {"name": "Passes", "type": "flow_throughs", "passes": 2.0}})).unwrap();
        s
    }

    fn passes(s: &Session) -> f64 {
        match s.case.stopping.by_name("Passes").unwrap().kind {
            fluidcraft::case::StopKind::FlowThroughs { passes } => passes,
            _ => unreachable!(),
        }
    }

    /// One frame of a window with a number field and a check box bound to the criterion, as the
    /// panels bind theirs; the frame ends the way Studio's does.
    fn frame(ctx: &egui::Context, s: &mut Session, edits: &mut Edits, events: Vec<Event>) -> (Rect, Settled) {
        edits.begin_frame(s.case.clone());
        let mut rect = Rect::NOTHING;
        let screen = Rect::from_min_size(Pos2::ZERO, egui::vec2(400.0, 200.0));
        let out = ctx.run_ui(RawInput { screen_rect: Some(screen), events, ..Default::default() }, |ui| {
            let i = s.case.stopping.find("Passes").unwrap();
            let c = s.case.stopping.get_mut(i).unwrap();
            if let fluidcraft::case::StopKind::FlowThroughs { passes } = &mut c.kind {
                rect = ui.add(egui::DragValue::new(passes).speed(0.1)).rect;
            }
            ui.checkbox(&mut c.enabled, "on");
        });
        out.drop_without_applying_deltas();
        let settled = edits.settle(ctx, s, false);
        (rect, settled)
    }

    fn button(pos: Pos2, pressed: bool) -> Event {
        Event::PointerButton { pos, button: PointerButton::Primary, pressed, modifiers: Default::default() }
    }

    fn drag(ctx: &egui::Context, s: &mut Session, edits: &mut Edits, from: Pos2, steps: usize) -> Vec<Settled> {
        let mut seen = vec![];
        seen.push(frame(ctx, s, edits, vec![Event::PointerMoved(from)]).1);
        seen.push(frame(ctx, s, edits, vec![button(from, true)]).1);
        let mut at = from;
        for _ in 0..steps {
            at += egui::vec2(8.0, 0.0);
            seen.push(frame(ctx, s, edits, vec![Event::PointerMoved(at)]).1);
        }
        seen.push(frame(ctx, s, edits, vec![button(at, false)]).1);
        seen.push(frame(ctx, s, edits, vec![]).1);
        seen
    }

    fn journal_lines(s: &mut Session) -> usize {
        fluidcraft_api::execute(s, "journal.get", json!({})).map(|o| o.json.to_string().matches("object.patch").count()).unwrap_or(0)
    }

    #[test]
    fn a_drag_of_a_number_is_one_command_one_journal_line_and_one_undo_step() {
        let ctx = egui::Context::default();
        let mut s = session();
        let mut edits = Edits::default();
        let steps_before = s.history.undo_steps();
        let (rect, _) = frame(&ctx, &mut s, &mut edits, vec![]);
        let seen = drag(&ctx, &mut s, &mut edits, rect.center(), 20);
        assert!(passes(&s) > 2.0 + 1.0, "the drag moved the number: {}", passes(&s));
        // it shows while the drag goes, and is a command only when it is let go
        assert!(seen.iter().filter(|x| **x == Settled::Editing).count() >= 5, "{seen:?}");
        assert_eq!(seen.iter().filter(|x| matches!(x, Settled::Done { .. })).count(), 1, "{seen:?}");
        assert_eq!(s.history.undo_steps(), steps_before + 1, "one drag, one undo step");
        assert_eq!(journal_lines(&mut s), 1);
        let label = s.history.label(false, &s.case).unwrap();
        assert!(label.starts_with("set passes of stopping criterion \"Passes\" to "), "{label}");
        // the next drag is a step of its own, and Ctrl+Z takes the first whole drag back
        drag(&ctx, &mut s, &mut edits, rect.center(), 5);
        assert_eq!(s.history.undo_steps(), steps_before + 2);
        fluidcraft_api::execute(&mut s, "case.undo", json!({})).unwrap();
        fluidcraft_api::execute(&mut s, "case.undo", json!({})).unwrap();
        assert_eq!(passes(&s), 2.0);
        assert!(!edits.editing());
    }

    #[test]
    fn a_click_is_a_command_at_once() {
        let ctx = egui::Context::default();
        let mut s = session();
        let mut edits = Edits::default();
        let steps_before = s.history.undo_steps();
        let (rect, _) = frame(&ctx, &mut s, &mut edits, vec![]);
        // the check box is the next row
        let at = rect.left_bottom() + egui::vec2(8.0, 14.0);
        frame(&ctx, &mut s, &mut edits, vec![Event::PointerMoved(at)]);
        frame(&ctx, &mut s, &mut edits, vec![button(at, true)]);
        let (_, done) = frame(&ctx, &mut s, &mut edits, vec![button(at, false)]);
        assert_eq!(done, Settled::Done { commands: 1 });
        assert!(!s.case.stopping.by_name("Passes").unwrap().enabled);
        assert_eq!(s.history.undo_steps(), steps_before + 1);
        assert_eq!(s.history.label(false, &s.case).unwrap(), "switch stopping criterion \"Passes\" off");
    }

    #[test]
    fn a_command_in_the_frame_gets_the_edit_first() {
        let mut s = session();
        let mut edits = Edits::default();
        edits.begin_frame(s.case.clone());
        let i = s.case.stopping.find("Passes").unwrap();
        s.case.stopping.get_mut(i).unwrap().kind = fluidcraft::case::StopKind::FlowThroughs { passes: 9.0 };
        assert_eq!(edits.flush(&mut s), Some(Settled::Done { commands: 1 }));
        assert_eq!(passes(&s), 9.0);
        assert_eq!(edits.flush(&mut s), None);
        assert!(s.history.label(false, &s.case).unwrap().contains("passes"));
    }

    #[test]
    fn a_refused_edit_leaves_the_case_as_it_was_and_says_why() {
        let mut s = session();
        let mut edits = Edits::default();
        edits.begin_frame(s.case.clone());
        let was = s.case.clone();
        // a unit of another kind than the report's is refused by the command layer
        s.case.reports.get_mut(0).unwrap().display_unit = Some("m/s".into());
        let steps = s.history.undo_steps();
        match edits.flush(&mut s) {
            Some(Settled::Refused(why)) => assert!(!why.is_empty()),
            other => panic!("{other:?}"),
        }
        assert!(s.case == was, "the refused edit is gone");
        assert_eq!(s.history.undo_steps(), steps);
    }

    #[test]
    fn a_change_no_command_is_made_for_stays_and_is_reported() {
        let mut s = session();
        let mut edits = Edits::default();
        edits.begin_frame(s.case.clone());
        s.case.solver.mesh = "elsewhere".into();
        assert_eq!(edits.flush(&mut s), Some(Settled::Unmapped));
        assert_eq!(s.case.solver.mesh, "elsewhere");
    }
}
