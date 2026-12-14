// SPDX-License-Identifier: AGPL-3.0-or-later
//! Several nodes selected together ([`crate::selection`]): Ctrl+click, Shift+click and Ctrl+A
//! in the tree, the status bar's "3 boundaries selected", and the properties panel of the
//! settings they share, whose edits go to all of them as one step (`case.batch`).

use super::Studio;
use crate::tree::NodeId;
use crate::viewport::Highlight;
use eframe::egui;
use fluidcraft::case::{Case, Kind};
use serde_json::json;

/// What the 3D view highlights: the selected node's boundary (or the tunnel), or every boundary
/// of the nodes selected together.
pub(super) fn highlighted(selected: &NodeId, selection: &[NodeId], case: &Case) -> Option<Highlight> {
    if selection.len() < 2 {
        return super::mesh_highlight(selected, case);
    }
    let (mut faces, mut part, mut any) = (0u8, false, false);
    for n in selection {
        match super::mesh_highlight(n, case) {
            Some(Highlight::Boundary { faces: f, part: p }) => {
                faces |= f;
                part |= p;
                any = true;
            }
            Some(Highlight::Domain) => return Some(Highlight::Domain),
            None => {}
        }
    }
    any.then_some(Highlight::Boundary { faces, part })
}

impl Studio {
    /// The tree paths of the nodes selected together.
    fn selection_paths(&self) -> Vec<String> {
        self.selection.iter().map(NodeId::path).collect()
    }

    /// What the nodes selected together are: "3 boundaries".
    pub(super) fn selection_word(&self) -> String {
        fluidcraft_api::selection::word(&self.session.case, &self.selection_paths())
    }

    /// The nodes the tree drew last, in order.
    fn drawn(&self) -> Vec<NodeId> {
        self.tree_filter.pass.rows.iter().map(|r| r.node.clone()).collect()
    }

    /// Ctrl+click on `n`: add it to the nodes selected together, or take it away.
    pub(super) fn select_toggle(&mut self, n: NodeId) {
        if self.selection.is_empty() {
            self.selection.push(self.selected.clone());
        }
        match self.selection.iter().position(|x| *x == n) {
            Some(i) => {
                self.selection.remove(i);
                if self.selected == n {
                    if let Some(last) = self.selection.last() {
                        self.selected = last.clone();
                    }
                }
            }
            None => {
                self.selection.push(n.clone());
                self.selected = n.clone();
            }
        }
        self.anchor = Some(n);
        if self.selection.len() < 2 {
            self.selection.clear();
        }
    }

    /// Shift+click on `n`: the nodes of its folder from the last one clicked to it. Outside the
    /// folder of that one, `n` alone.
    pub(super) fn select_range(&mut self, n: NodeId) {
        let anchor = self.anchor.clone().unwrap_or_else(|| self.selected.clone());
        match crate::selection::range(&self.drawn(), &anchor, &n) {
            Some(v) if v.len() > 1 => {
                self.selection = v;
                self.selected = n;
            }
            _ => {
                if crate::selection::folder(&anchor).is_some() && crate::selection::folder(&anchor) != crate::selection::folder(&n) {
                    self.note("Shift+click picks nodes of one folder; Ctrl+click adds any node");
                }
                self.selection.clear();
                self.anchor = Some(n.clone());
                self.selected = n;
            }
        }
    }

    /// Ctrl+A: every node of the selected node's folder, as the tree shows it.
    pub(super) fn select_all(&mut self) {
        let all = crate::selection::all_in_folder(&self.drawn(), &self.selected);
        match all.len() {
            0 => self.note(format!("Ctrl+A selects the nodes of a folder: \"{}\" is the only one of its kind", self.selected.label())),
            1 => self.selection.clear(),
            _ => {
                self.selection = all;
                self.note(format!("{} selected", self.selection_word()));
            }
        }
    }

    /// Keep the selection to nodes that are there, with the selected one among them: after an
    /// undo or a delete, or a pick by other means (a key, the search, a link).
    pub(super) fn tidy_selection(&mut self) {
        let case = &self.session.case;
        self.selection.retain(|n| n.exists(case));
        if !self.selection.contains(&self.selected) {
            self.selection.clear();
        }
        if self.selection.len() < 2 {
            self.selection.clear();
        }
    }

    /// The status bar's words for several nodes selected: "3 boundaries selected".
    pub(super) fn selection_status(&self, ui: &mut egui::Ui) {
        if self.selection.len() > 1 {
            ui.separator();
            ui.label(format!("{} selected", self.selection_word())).on_hover_text("Ctrl+click adds or takes away a node, Shift+click picks a range of one folder, Ctrl+A the whole folder; a click or Esc picks one node again");
        }
    }

    /// The properties of several nodes selected together: what they are, and the settings
    /// they share, each set in all of them as one step.
    pub(super) fn selection_props(&mut self, ui: &mut egui::Ui) {
        let paths = self.selection_paths();
        let case = &self.session.case;
        let word = fluidcraft_api::selection::word(case, &paths);
        crate::app::field(ui, &format!("{word} selected")).on_hover_text("Ctrl+click adds or takes away a node, Shift+click picks a range of one folder, Ctrl+A the whole folder; a click or Esc picks one node again");
        ui.weak("What you set here goes to all of them, as one step that one Undo takes back. Their menu (right-click) deletes, duplicates or copies them all.");
        ui.separator();
        let fields = match fluidcraft_api::selection::shared(case, &paths) {
            Ok(f) if f.is_empty() => {
                ui.weak("They have no settings in common to set together.");
                return;
            }
            Ok(f) => f,
            Err(why) => {
                ui.weak(why);
                return;
            }
        };
        // while a run goes, only what it takes as it goes can change
        let live = self.selection.iter().all(|n| matches!(n, NodeId::Obj(Kind::Stop | Kind::Report | Kind::Monitor | Kind::Scene | Kind::DerivedPart | Kind::FieldFunction, _)));
        if self.running() && !live {
            crate::tree::locked_note(ui, true);
        }
        let id = egui::Id::unique(("selection", &paths));
        let edit = ui.add_enabled_ui(!self.running() || live, |ui| crate::selection::fields(ui, id, &fields)).inner;
        let Some(e) = edit else { return };
        match fluidcraft_api::selection::set(&self.session.case, &paths, &e.key, &e.value) {
            Ok(steps) if steps.is_empty() => {}
            Ok(steps) => {
                let label = crate::selection::label(&word, &e);
                self.exec_command("case.batch", json!({ "commands": steps, "label": label }), false);
                self.note(format!("{label}{}", crate::undo::hint(&self.session)));
            }
            Err(why) => self.note(why),
        }
    }
}
