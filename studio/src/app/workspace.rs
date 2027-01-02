// SPDX-License-Identifier: AGPL-3.0-or-later
//! The work area as a workspace: split views (View > Layout, the tabs' right-click menu), linked
//! cameras, the selection history (Back and Forward), Expand all / Collapse all in the tree, and
//! what Studio remembers of each case between sessions (tabs, selection, open folders, layout).
//! All of it is view state kept in Studio's storage: no undo step, nothing in the case file.
//! The logic itself is in [`crate::layout`], [`crate::history_nav`], [`crate::folds`] and
//! [`crate::casestate`], which have their tests.

use super::Studio;
use crate::casestate::CaseView;
use crate::layout::{Preset, Side};
use crate::tree::NodeId;
use fluidcraft::case::Kind;
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;

/// A tab's node from its tree path (None when the object is gone or is no view).
pub(super) fn node_at(case: &Case, path: &str) -> Option<NodeId> {
    let n = match path {
        "reports/values" => Some(NodeId::ReportValues),
        "runs" => Some(NodeId::Runs),
        "study" => Some(NodeId::Study),
        "tools/render_test" => Some(NodeId::RenderTest),
        p => crate::setuptree::node_of(case, p),
    };
    n.filter(|n| n.exists(case))
}

/// What a click in the tab row asked for.
enum TabAct {
    Pick(usize),
    Beside(usize, bool),
    Close(usize),
    Others(usize),
    All,
}

impl Studio {
    pub(super) fn tab_keys(&self) -> Vec<String> {
        self.tabs.iter().map(|t| t.path()).collect()
    }

    /// The pane that has the focus shows the active tab, and the active tab follows the focus.
    pub(super) fn follow_focus(&mut self) {
        if let Some(k) = self.layout.focused().map(str::to_string) {
            if let Some(i) = self.tabs.iter().position(|t| t.path() == k) {
                self.active = i;
            }
            self.layout_active = Some(k);
        }
    }

    pub(super) fn work_area(&mut self, ui: &mut egui::Ui) {
        let keys = self.tab_keys();
        self.layout.retain(&keys);
        self.layout.normalize();
        let active_key = self.tabs.get(self.active).map(|t| t.path());
        if active_key != self.layout_active {
            self.layout.sync_active(active_key.as_deref());
            self.layout_active = active_key;
        }
        let single = self.layout.is_single();
        let tabs: Vec<(String, bool)> = self.tabs.iter().map(|t| (t.label(), self.layout.shows(&t.path()))).collect();
        let mut act = None;
        // wraps: a row wider than the work area would widen the views under it
        ui.horizontal_wrapped(|ui| {
            for (i, (label, shown)) in tabs.iter().enumerate() {
                // a tab that shows in another pane than the active one is in bold
                let text = if *shown && i != self.active { RichText::new(label).strong() } else { RichText::new(label) };
                let r = ui.selectable_label(i == self.active, text);
                if r.clicked() {
                    act = Some(TabAct::Pick(i));
                }
                if r.middle_clicked() || (i == self.active && ui.small_button("×").on_hover_text("Close").clicked()) {
                    act = Some(TabAct::Close(i));
                }
                r.context_menu(|ui| {
                    if ui.button("Show side by side").on_hover_text("Split the work area along X: this tab beside the active one").clicked() {
                        act = Some(TabAct::Beside(i, false));
                        ui.close();
                    }
                    if ui.button("Show stacked").on_hover_text("Split the work area along Y: this tab under the active one").clicked() {
                        act = Some(TabAct::Beside(i, true));
                        ui.close();
                    }
                    ui.separator();
                    if ui.button("Close").clicked() {
                        act = Some(TabAct::Close(i));
                        ui.close();
                    }
                    if ui.add_enabled(tabs.len() > 1, egui::Button::new("Close others")).clicked() {
                        act = Some(TabAct::Others(i));
                        ui.close();
                    }
                    if ui.button("Close all").clicked() {
                        act = Some(TabAct::All);
                        ui.close();
                    }
                });
            }
            if !single {
                ui.separator();
                ui.checkbox(&mut self.layout.link_cameras, "Link cameras").on_hover_text("Two scenes turn, pan and zoom together");
            }
        });
        match act {
            Some(TabAct::Pick(i)) => {
                self.active = i;
                let key = self.tabs[i].path();
                self.layout.sync_active(Some(&key));
                self.follow_focus();
            }
            Some(TabAct::Beside(i, stacked)) => {
                let key = self.tabs[i].path();
                if let Some(a) = self.tabs.get(self.active).map(|t| t.path()) {
                    self.layout.sync_active(Some(&a));
                }
                self.layout.show_beside(&key, stacked);
                self.follow_focus();
            }
            Some(TabAct::Close(i)) => {
                self.tabs.remove(i);
                self.active = self.active.min(self.tabs.len().saturating_sub(1));
            }
            Some(TabAct::Others(i)) => {
                let keep = self.tabs[i].clone();
                self.tabs = vec![keep];
                self.active = 0;
            }
            Some(TabAct::All) => {
                self.tabs.clear();
                self.active = 0;
            }
            None => {}
        }
        ui.separator();
        if self.tabs.is_empty() && self.prefs.workspace == crate::prefs::Workspace::Focus {
            ui.centered_and_justified(|ui| {
                if ui.link("Show browser to open a scene or plot").clicked() {
                    self.show_browser();
                }
            });
            return;
        }
        if self.layout.is_single() {
            match self.tabs.get(self.active).cloned() {
                Some(n) => self.view(ui, &n),
                None => {
                    ui.centered_and_justified(|ui| ui.weak("Double-click a scene or plot in the simulation tree."));
                }
            }
            return;
        }
        self.panes(ui);
    }

    /// The divided work area: each pane its own tab, the focused one outlined.
    fn panes(&mut self, ui: &mut egui::Ui) {
        const GAP: f32 = 6.0;
        let area = ui.available_rect_before_wrap();
        let rects = self.layout.rects([area.min.x, area.min.y, area.width(), area.height()], GAP);
        let press = ui.ctx().input(|i| if i.pointer.any_pressed() { i.pointer.interact_pos() } else { None });
        let rects: Vec<egui::Rect> = rects.iter().map(|r| egui::Rect::from_min_size(egui::pos2(r[0], r[1]), egui::vec2(r[2], r[3]))).collect();
        // a click in a pane gives it the focus
        if let Some(p) = press {
            if let Some(i) = rects.iter().position(|r| r.contains(p)) {
                if i != self.layout.focus {
                    self.layout.focus = i;
                    self.follow_focus();
                }
            }
        }
        for (i, rect) in rects.iter().enumerate() {
            let node = self.layout.pane(i).and_then(|k| self.tabs.iter().find(|t| t.path() == k)).cloned();
            let focused = i == self.layout.focus;
            ui.scope_builder(egui::UiBuilder::new().max_rect(*rect).id_salt(("pane", i)), |ui| {
                ui.set_clip_rect(rect.intersect(ui.clip_rect()));
                let stroke = if focused { ui.visuals().selection.stroke } else { ui.visuals().widgets.noninteractive.bg_stroke };
                ui.painter().rect_stroke(*rect, 2.0, stroke, egui::StrokeKind::Inside);
                ui.add_space(2.0);
                match &node {
                    Some(n) => {
                        ui.horizontal(|ui| {
                            ui.add_space(4.0);
                            ui.strong(n.label());
                        });
                        self.view(ui, n);
                    }
                    None => {
                        ui.centered_and_justified(|ui| ui.weak("Empty. Click this pane, then a tab above, to show it here."));
                    }
                }
            });
        }
        ui.allocate_rect(area, egui::Sense::hover());
        self.link_cameras(ui.ctx());
    }

    /// Link cameras: the first two scenes drawn on the graphics card turn together.
    fn link_cameras(&mut self, ctx: &egui::Context) {
        if !self.layout.link_cameras {
            self.link_sync.reset();
            return;
        }
        let names: Vec<String> = (0..self.layout.panes.len())
            .filter_map(|i| self.layout.pane(i))
            .filter_map(|k| self.tabs.iter().find(|t| t.path() == k))
            .filter_map(|t| match t {
                NodeId::Obj(Kind::Scene, n) => Some(n.clone()),
                _ => None,
            })
            .filter(|n| self.field_views.pose(n).is_some())
            .take(2)
            .collect();
        let [a, b] = names.as_slice() else {
            self.link_sync.reset();
            return;
        };
        let (Some(pa), Some(pb)) = (self.field_views.pose(a), self.field_views.pose(b)) else { return };
        if let Some((side, p)) = self.link_sync.step(pa, pb) {
            self.field_views.set_pose(if side == Side::Second { b } else { a }, p);
            ctx.request_repaint();
        }
    }

    /// View > Layout, Reset layout and Link cameras.
    pub(super) fn layout_menu(&mut self, ui: &mut egui::Ui) {
        let keys = self.tab_keys();
        ui.menu_button("Layout", |ui| {
            for p in Preset::ALL {
                if ui.radio(self.layout.preset == p, p.label()).clicked() {
                    self.layout.set_preset(p, &keys);
                    self.follow_focus();
                    ui.close();
                }
            }
            ui.separator();
            let two = !self.layout.is_single();
            ui.add_enabled(two, egui::Checkbox::new(&mut self.layout.link_cameras, "Link cameras")).on_hover_text("Two scenes turn, pan and zoom together");
        });
        if ui.button("Reset layout").on_hover_text("One view, as when Studio starts").clicked() {
            self.reset_layout();
            ui.close();
        }
    }

    pub(super) fn reset_layout(&mut self) {
        let active = self.tabs.get(self.active).map(|t| t.path());
        self.layout.reset(active.as_deref());
        self.link_sync.reset();
    }

    /// Palette: Split view. Two views side by side, or back to one.
    pub(super) fn split_view(&mut self) {
        let keys = self.tab_keys();
        let to = if self.layout.is_single() { Preset::SideBySide } else { Preset::Single };
        self.layout.set_preset(to, &keys);
        self.follow_focus();
    }

    // ---- selection history ----

    /// Tell the history the selection now (once a frame).
    pub(super) fn observe_selection(&mut self) {
        if !self.start_page && self.selected.exists(&self.session.case) {
            self.nav.observe(&self.selected);
        }
    }

    fn go_to(&mut self, n: NodeId) {
        if n.is_view() {
            self.open_tab(n);
        } else {
            self.show_browser();
            self.selected = n;
        }
        self.reveal = true;
    }

    pub(super) fn selection_back(&mut self) {
        let case = &self.session.case;
        if let Some(n) = self.nav.back(|n| n.exists(case)) {
            self.go_to(n);
        }
    }

    pub(super) fn selection_forward(&mut self) {
        let case = &self.session.case;
        if let Some(n) = self.nav.forward(|n| n.exists(case)) {
            self.go_to(n);
        }
    }

    pub(super) fn can_go_back(&self) -> bool {
        self.nav.can_back(|n| n.exists(&self.session.case))
    }

    pub(super) fn can_go_forward(&self) -> bool {
        self.nav.can_forward(|n| n.exists(&self.session.case))
    }

    /// Alt+Left and Alt+Right (unless a text field has the keys) and the mouse's back and forward
    /// buttons.
    pub(super) fn nav_keys(&mut self, ctx: &egui::Context) {
        let (mut back, mut fwd) = ctx.input(|i| (i.pointer.button_pressed(egui::PointerButton::Extra1), i.pointer.button_pressed(egui::PointerButton::Extra2)));
        if !ctx.egui_wants_keyboard_input() && !self.start_page {
            back |= ctx.input_mut(|i| crate::keys::consume(i, crate::keys::Do::Back));
            fwd |= ctx.input_mut(|i| crate::keys::consume(i, crate::keys::Do::Forward));
        }
        if self.start_page {
            return;
        }
        if back {
            self.selection_back();
        } else if fwd {
            self.selection_forward();
        }
    }

    /// View menu: Back, Forward, Expand all, Collapse all.
    pub(super) fn history_menu(&mut self, ui: &mut egui::Ui) {
        let (b, f) = (crate::keys::text(ui.ctx(), crate::keys::Do::Back), crate::keys::text(ui.ctx(), crate::keys::Do::Forward));
        if ui.add_enabled(self.can_go_back(), egui::Button::new("Back").shortcut_text(b)).on_hover_text("The previous selection in the tree").clicked() {
            self.selection_back();
            ui.close();
        }
        if ui.add_enabled(self.can_go_forward(), egui::Button::new("Forward").shortcut_text(f)).on_hover_text("The next selection in the tree").clicked() {
            self.selection_forward();
            ui.close();
        }
        ui.separator();
        if ui.button("Expand all").on_hover_text("Open every folder of the simulation tree").clicked() {
            self.fold_all(true);
            ui.close();
        }
        if ui.button("Collapse all").on_hover_text("Close every folder of the simulation tree").clicked() {
            self.fold_all(false);
            ui.close();
        }
    }

    pub(super) fn fold_all(&mut self, open: bool) {
        crate::folds::with(|f| if open { f.expand_all() } else { f.collapse_all() });
    }

    // ---- what a case remembers ----

    fn capture_view(&self) -> CaseView {
        let (folds, fold_mode) = crate::folds::with(|f| (f.open.clone(), f.mode));
        CaseView { tabs: self.tab_keys(), active: self.active, selected: self.selected.path(), folds, fold_mode, layout: self.layout.clone(), runs: self.runs.columns.clone() }
    }

    /// Keep the open tabs, selection, folders and layout of the case now (not yet written).
    pub(super) fn remember_view(&mut self) {
        if let Some(p) = self.session.case_path.clone() {
            let v = self.capture_view();
            self.view_states.put(&p, v);
        }
    }

    /// Bring back what was kept for the case opened (objects that are gone are skipped); a case
    /// not seen before starts with its folders and layout as they come.
    pub(super) fn restore_view(&mut self) {
        self.nav.clear();
        self.link_sync.reset();
        let kept = self.session.case_path.as_deref().and_then(|p| self.view_states.get(p)).cloned();
        self.runs = crate::runs::RunsTab::of(kept.as_ref().and_then(|v| v.runs.clone()));
        let Some(v) = kept else {
            crate::folds::with(|f| f.restore(Default::default(), None));
            self.layout = Default::default();
            self.layout_active = None;
            return;
        };
        let case = &self.session.case;
        let (found, active) = v.tabs_found(|p| node_at(case, p).filter(|n| n.is_view()));
        self.tabs = found.into_iter().map(|(_, n)| n).collect();
        self.active = active;
        if let Some(n) = node_at(case, &v.selected) {
            self.selected = n;
        }
        self.reveal = true;
        crate::folds::with(|f| f.restore(v.folds.clone(), v.fold_mode));
        self.layout = v.layout;
        self.layout.normalize();
        self.layout_active = None;
    }

    /// Write the remembered views to Studio's storage.
    pub(super) fn store_views(&mut self, storage: &mut dyn eframe::Storage) {
        self.remember_view();
        self.view_states.store(storage);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tabs_come_back_from_their_paths() {
        let case = Case::default();
        for n in case.scenes.iter().map(|s| NodeId::obj(Kind::Scene, &s.name)).chain(case.monitors.iter().map(|m| NodeId::obj(Kind::Monitor, &m.name))).chain([NodeId::ReportValues]) {
            assert_eq!(node_at(&case, &n.path()), Some(n.clone()), "{}", n.path());
        }
        assert_eq!(node_at(&case, "scenes/No such scene"), None);
        assert_eq!(node_at(&case, "plots/No such plot"), None);
    }
}
