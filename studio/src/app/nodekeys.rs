// SPDX-License-Identifier: AGPL-3.0-or-later
//! The keys, the Edit menu and the search (Ctrl+K) on the selected node: Enter, F2, Ctrl+D,
//! Ctrl+C, Ctrl+V, Ctrl+Shift+V and Del do what the node's menu offers ([`crate::nodeactions`]), so a key, the
//! menu and the search can never disagree. What the node cannot do says why in the status bar.
//!
//! Copy puts a clip of the node on the system clipboard (`clipboard.copy`), as text that pastes
//! into another case, another Studio window, a text file or an agent's chat. Paste reads the
//! clipboard and adds its objects (`clipboard.paste`) as one step that one undo takes back.
//!
//! Once a click in the tree gives it the keyboard, the arrow keys, Home, End and typed letters
//! move through it ([`crate::treefilter`]).

use super::Studio;
use crate::nodeactions::{self, NodeAction, Role};
use crate::tree::{Command, NodeId};
use eframe::egui;
use serde_json::{json, Value};

/// How long a Paste of a menu waits for the clipboard's text (it comes with the next frame).
const PASTE_WAIT: std::time::Duration = std::time::Duration::from_secs(2);

impl Studio {
    /// The menu of `node`, as the tree shows it now.
    fn menu_of(&self, node: &NodeId) -> Vec<NodeAction> {
        nodeactions::actions(&self.session.case, node, nodeactions::state(self.running(), self.part.is_some()))
    }

    /// The menu of the selected node, or of the nodes selected together.
    pub(super) fn node_menu(&self) -> Vec<NodeAction> {
        if self.selection.len() > 1 {
            return nodeactions::selection_actions(&self.session.case, &self.selection, nodeactions::state(self.running(), self.part.is_some()));
        }
        self.menu_of(&self.selected)
    }

    /// Do what `a` of the selected node's menu does, as a click in the menu would; say why when
    /// the node cannot.
    fn act(&mut self, ctx: &egui::Context, a: &NodeAction) {
        if let Some(why) = &a.why_not {
            self.note(format!("{}: {why}", a.label));
            return;
        }
        // the entries of several nodes name them in their parameters
        let node = (self.selection.len() <= 1).then(|| self.selected.clone());
        for c in nodeactions::commands(node.as_ref(), a) {
            self.command(ctx, c);
        }
    }

    /// Do what the entry of `role` of the selected node's menu does: what its key asks for.
    pub(super) fn node_act(&mut self, ctx: &egui::Context, role: Role) {
        if let Some(a) = nodeactions::find(&self.node_menu(), role).cloned() {
            self.act(ctx, &a);
            // Edit, the default of an object, goes to its first property field
            if role == Role::Default && a.studio == Some("edit") && a.why_not.is_none() {
                crate::defaultact::ask(ctx);
                self.activating = Some(crate::defaultact::Wait { since: ctx.cumulative_pass_nr() });
            }
        }
    }

    /// Do what the search picked of the selected node's menu: entry `i`, or choice `item` of it.
    pub(super) fn node_pick(&mut self, ctx: &egui::Context, i: usize, item: Option<usize>) {
        let list = self.node_menu();
        let Some(a) = list.get(i) else { return };
        match item {
            // a choice of a greyed submenu is greyed too
            Some(j) if a.enabled => {
                if let Some(c) = a.items.get(j).cloned() {
                    self.act(ctx, &c);
                }
            }
            _ => self.act(ctx, &a.clone()),
        }
    }

    /// Enter, F2, Ctrl+D, Ctrl+C, Ctrl+V and Del on the selected node, as its menu offers them.
    /// Returns whether one was pressed.
    pub(super) fn node_keys(&mut self, ctx: &egui::Context) -> bool {
        // Ctrl+C and Ctrl+V come as copy and paste events, with the clipboard's text; Ctrl+C
        // copies the text selected in a label, when there is some
        let selecting = ctx.plugin_opt::<egui::text_selection::LabelSelectionState>().is_some_and(|p| p.lock().has_selection());
        let (copy, paste) = ctx.input(|i| {
            let copy = !selecting && i.events.iter().any(|e| matches!(e, egui::Event::Copy));
            let paste = i.events.iter().find_map(|e| match e {
                egui::Event::Paste(t) => Some(t.clone()),
                _ => None,
            });
            (copy, paste)
        });
        use crate::keys::{pressed, Do};
        // Ctrl+Shift+V: the settings of the clipboard's object onto the selected one (the paste
        // event comes with it, or with the next frame)
        let values = ctx.input(|i| pressed(i, Do::PasteValues));
        if let Some(text) = paste {
            if values {
                self.paste_values_text(&text);
            } else {
                self.paste_text(&text);
            }
            return true;
        }
        if values {
            self.ask_paste(ctx, json!({ "values": true }));
            return true;
        }
        let role = ctx.input(|i| {
            if copy {
                Some(Role::Copy)
            } else {
                // the keys of the menu's entries, as the keymap has them
                [Role::Rename, Role::Delete, Role::Duplicate, Role::Default].into_iter().find(|r| crate::keys::of_role(*r).is_some_and(|d| pressed(i, d)))
            }
        });
        // Ctrl+A: every node of the selected one's folder; Esc: the selected node alone again
        let (all, esc) = ctx.input(|i| (pressed(i, Do::SelectAll), pressed(i, Do::SelectOne)));
        if all {
            self.select_all();
            return true;
        }
        if esc && self.selection.len() > 1 {
            self.selection.clear();
            return true;
        }
        match role {
            Some(r) => {
                self.node_act(ctx, r);
                true
            }
            None => self.tree_keys(ctx),
        }
    }

    /// The tree's keys, once a click in it (or Enter in its filter line) gave it the keyboard:
    /// Up, Down, Home and End move the selection, Right and Left open and close a node or go into
    /// it and out of it (with Ctrl: everything below it), and a typed letter goes to the next
    /// node whose name starts with it. Returns whether one was pressed.
    fn tree_keys(&mut self, ctx: &egui::Context) -> bool {
        use crate::treefilter::{step, Key, Nav};
        // the filter line handed the keyboard over: the first node it shows
        if let Some(n) = self.tree_filter.take_first(&self.selected) {
            self.pick(ctx, n);
            return true;
        }
        if !self.tree_filter.has_keys(ctx, false) {
            return false;
        }
        let key = ctx.input(|i| {
            use crate::keys::Do;
            [
                (Do::Previous, Key::Up),
                (Do::Next, Key::Down),
                (Do::First, Key::Home),
                (Do::Last, Key::End),
                (Do::Into, Key::Right),
                (Do::OutOf, Key::Left),
                (Do::OpenAll, Key::AllRight),
                (Do::CloseAll, Key::AllLeft),
            ]
            .into_iter()
            .find_map(|(d, key)| crate::keys::pressed(i, d).then_some(key))
        });
        let nav = match key {
            Some(k) => step(&self.tree_filter.pass.rows, &self.selected, k),
            None => {
                let typed = ctx.input(|i| {
                    i.events.iter().find_map(|e| match e {
                        egui::Event::Text(t) => t.chars().find(|c| c.is_alphanumeric()),
                        _ => None,
                    })
                });
                match typed.filter(|_| self.tree_filter.has_keys(ctx, true)) {
                    Some(c) => self.tree_filter.type_ahead(c, ctx.input(|i| i.time), &self.selected).map_or(Nav::Nothing, Nav::Select),
                    None => return false,
                }
            }
        };
        match nav {
            Nav::Select(n) => self.pick(ctx, n),
            Nav::Fold(f) => self.tree_filter.fold(ctx, &f),
            Nav::Nothing => {}
        }
        ctx.request_repaint();
        true
    }

    /// Select `n` as a click would, and show it in the tree.
    fn pick(&mut self, ctx: &egui::Context, n: NodeId) {
        self.command(ctx, Command::Select(n));
        self.reveal = true;
    }

    /// Rename `node` to `new`, with the command of its Rename entry.
    pub(super) fn rename_node(&mut self, node: &NodeId, new: &str) {
        let new = new.trim();
        if new.is_empty() || new == node.label() {
            return;
        }
        let list = self.menu_of(node);
        let Some(a) = nodeactions::find(&list, Role::Rename) else { return };
        if let Some(why) = &a.why_not {
            self.note(format!("Rename: {why}"));
            return;
        }
        let (Some(id), Some(mut p), Some(fill)) = (a.command.clone(), a.params.clone(), a.fill) else { return };
        p[fill] = json!(new);
        match nodeactions::to_command(&id, &p) {
            Command::Edit(e) => self.edit(e),
            Command::Exec(id, p) => self.exec_command(&id, p, true),
            _ => {}
        }
    }

    /// Copy the objects at tree `paths` to the system clipboard (`clipboard.copy`).
    pub(super) fn copy_nodes(&mut self, ctx: &egui::Context, paths: Vec<String>) {
        match fluidcraft_api::execute(&mut self.session, "clipboard.copy", json!({ "paths": paths })) {
            Ok(r) => {
                let r = r.json;
                ctx.copy_text(r["clip"].as_str().unwrap_or_default().to_string());
                nodeactions::remember_clip(r["clip"].as_str().map(str::to_string));
                let what = match r["objects"].as_array().map(Vec::as_slice) {
                    Some([one]) => format!("\"{}\"", one["name"].as_str().unwrap_or_default()),
                    Some(many) => format!("{} objects", many.len()),
                    None => "it".into(),
                };
                self.note(format!("Copied {what}: Ctrl+V pastes it here or in another case"));
                for x in r["skipped"].as_array().into_iter().flatten() {
                    self.info(format!("not copied: {}: {}", x["path"].as_str().unwrap_or_default(), x["why"].as_str().unwrap_or_default()));
                }
            }
            Err(e) => self.note(e.message),
        }
    }

    /// Paste what the clipboard holds, with these parameters (the region boundaries go into):
    /// the clipboard's text comes with the next frame.
    pub(super) fn ask_paste(&mut self, ctx: &egui::Context, params: Value) {
        if !params["view_scene"].is_string() {
            self.show_browser();
            self.reveal = true;
        }
        self.paste_into = Some((params, std::time::Instant::now()));
        ctx.send_viewport_cmd(egui::ViewportCommand::RequestPaste);
        ctx.request_repaint();
        ctx.request_repaint_after(PASTE_WAIT);
    }

    /// A menu paste is a reply to an explicit request, independent of tree keyboard focus.
    /// Consume its event once, without enabling other tree shortcuts in Focus.
    pub(super) fn poll_paste(&mut self, ctx: &egui::Context) -> bool {
        let Some((_, since)) = &self.paste_into else { return false };
        if since.elapsed() >= PASTE_WAIT {
            self.paste_into = None;
            self.note("Nothing to paste: the clipboard holds no text");
            return false;
        }
        let event = ctx.input_mut(|i| {
            let at = i.events.iter().position(|e| matches!(e, egui::Event::Paste(_)))?;
            Some(i.events.remove(at))
        });
        if let Some(egui::Event::Paste(text)) = event {
            self.paste_text(&text);
            return true;
        }
        false
    }

    /// Paste `text` from the clipboard (`clipboard.paste`): into the region the menu's Paste
    /// named, else the selected node's.
    fn paste_text(&mut self, text: &str) {
        let asked = self.paste_into.take().map(|(p, _)| p);
        if let Some(scene) = asked.as_ref().and_then(|p| p["view_scene"].as_str()).map(str::to_string) {
            self.paste_view(&scene, text);
            return;
        }
        if asked.as_ref().is_some_and(|p| p["values"] == true) {
            self.paste_values_text(text);
            return;
        }
        let here = || nodeactions::find(&self.node_menu(), Role::Paste).and_then(|a| a.params.clone());
        let mut p = asked.or_else(here).filter(Value::is_object).unwrap_or_else(|| json!({}));
        let Some(items) = fluidcraft_api::clipboard::from_text(text) else {
            self.note("Nothing to paste: the clipboard holds no FluidCraft objects (copy a node with Ctrl+C first)");
            return;
        };
        // a run takes stopping criteria, reports, plots and scenes as it goes; the set-up waits
        if self.running() && !fluidcraft_api::clipboard::live(&items) {
            let what = fluidcraft_api::clipboard::describe(&items);
            self.note(format!("Paste {what}: {}", nodeactions::LOCKED));
            return;
        }
        p["clip"] = json!(text);
        match self.exec("clipboard.paste", p) {
            Ok(r) => {
                let pasted: Vec<&Value> = r["pasted"].as_array().into_iter().flatten().collect();
                let what = match pasted.as_slice() {
                    [one] => format!("\"{}\"", one["name"].as_str().unwrap_or_default()),
                    many => format!("{} objects", many.len()),
                };
                let undo = crate::undo::hint(&self.session);
                self.note(format!("Pasted {what}{undo}"));
                // what was left out, and what could not go in
                for d in r["dropped"].as_array().into_iter().flatten() {
                    let s = |k: &str| d[k].as_str().unwrap_or_default().to_string();
                    self.info(format!("left out of \"{}\": {} ({})", s("object"), s("what"), s("why")));
                }
                for x in r["skipped"].as_array().into_iter().flatten() {
                    let s = |k: &str| x[k].as_str().unwrap_or_default().to_string();
                    self.info(format!("not pasted: {} \"{}\": {}", s("kind"), s("name"), s("why")));
                }
                // the first object pasted is picked
                let first = pasted.first().and_then(|x| x["node"].as_str()).and_then(|n| crate::setuptree::node_of(&self.session.case, n));
                if let Some(n) = first.filter(|n| n.exists(&self.session.case)) {
                    self.show_properties(n);
                }
                self.after_agent();
            }
            Err(e) => self.note(e),
        }
    }

    /// Paste values (`clipboard.paste_values`): the settings of the object `text` holds onto the
    /// selected node, or onto the nodes selected together, as one step.
    fn paste_values_text(&mut self, text: &str) {
        let list = self.node_menu();
        let Some(a) = nodeactions::find(&list, Role::PasteValues).cloned() else {
            self.note("Paste values: this node takes no settings from another object");
            return;
        };
        if let Some(why) = &a.why_not {
            self.note(format!("Paste values: {why}"));
            return;
        }
        let mut p = a.params.clone().filter(Value::is_object).unwrap_or_else(|| json!({}));
        // the reason it does not fit, in the status bar, before anything is asked of the command
        let onto: Vec<String> = p["onto"].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(str::to_string)).collect();
        if let Some(why) = onto.iter().find_map(|path| fluidcraft_api::clipboard::values_fit(&self.session.case, text, path).err()) {
            self.note(format!("Paste values: {why}"));
            return;
        }
        if let Some(items) = fluidcraft_api::clipboard::from_text(text) {
            if self.running() && !fluidcraft_api::clipboard::live(&items) {
                self.note(format!("Paste values: {}", nodeactions::LOCKED));
                return;
            }
        }
        p["clip"] = json!(text);
        match self.exec("clipboard.paste_values", p) {
            Ok(r) => {
                let n = r["pasted_onto"].as_array().map_or(0, Vec::len);
                let what = if n == 1 { "1 object".to_string() } else { format!("{n} objects") };
                let undo = crate::undo::hint(&self.session);
                self.note(format!("Pasted values onto {what}{undo}"));
                self.after_agent();
            }
            Err(e) => self.note(e),
        }
    }

    /// Paste view: scene `scene` looks from the camera `text` holds (as Copy view wrote it).
    fn paste_view(&mut self, scene: &str, text: &str) {
        let Ok(view) = serde_json::from_str::<fluidcraft_case::scene::View>(text.trim()) else {
            self.note("Nothing to paste: the clipboard holds no view (right-click a scene and choose Copy view first)");
            return;
        };
        if crate::tree::field_scene_of(&self.session.case, scene).is_none() {
            self.note("Paste view needs an editable 3D field scene");
            return;
        }
        let Some(obj) = self.session.case.scenes.by_name(scene).and_then(|s| serde_json::to_value(s).ok()).map(|mut j| {
            j["view"] = serde_json::to_value(view).unwrap_or_default();
            j
        }) else {
            return;
        };
        match self.exec("object.set", json!({"kind": "scene", "name": scene, "object": obj})) {
            Ok(_) => {
                let undo = crate::undo::hint(&self.session);
                self.note(format!("Pasted the view into \"{scene}\"{undo}"));
                self.after_agent();
            }
            Err(e) => self.note(e),
        }
    }

    /// What is this?: the glossary at `word`.
    pub(super) fn explain(&mut self, ctx: &egui::Context, word: &str) {
        match fluidcraft_api::glossary::lookup(word) {
            Some(t) => self.glossary.show_term(t.term),
            None => self.glossary.open = true,
        }
        ctx.request_repaint();
    }

    /// Copy, Paste, Duplicate, Rename and Delete of the Edit menu: the selected node's, greyed
    /// with the reason when it cannot.
    pub(super) fn edit_menu_entries(&mut self, ui: &mut egui::Ui) {
        let list = self.node_menu();
        for role in [Role::Copy, Role::Paste, Role::PasteValues, Role::Duplicate, Role::Rename, Role::Delete] {
            let Some(a) = nodeactions::find(&list, role) else { continue };
            let key = a.shortcut.and(crate::keys::of_role(role)).map(|d| crate::keys::text(ui.ctx(), d)).unwrap_or_default();
            let b = egui::Button::new(&a.label).shortcut_text(key);
            let r = ui.add_enabled(a.enabled, b);
            let r = match &a.why_not {
                Some(w) => r.on_disabled_hover_text(w),
                None if self.selection.len() > 1 => r.on_hover_text(format!("{} {}", a.label, self.selection_word())),
                None => r.on_hover_text(format!("{} \"{}\"", a.label, self.selected.label())),
            };
            if r.clicked() {
                let a = a.clone();
                self.act(ui.ctx(), &a);
            }
        }
        // Select all: the nodes of the selected node's folder
        let all = crate::selection::all_in_folder(&self.tree_filter.pass.rows.iter().map(|r| r.node.clone()).collect::<Vec<_>>(), &self.selected).len();
        let r = ui.add_enabled(all > 1, egui::Button::new("Select all").shortcut_text(crate::keys::text(ui.ctx(), crate::keys::Do::SelectAll)));
        let r = if all > 1 { r.on_hover_text(format!("The {all} nodes of this folder: set what they share, or delete, duplicate or copy them together")) } else { r.on_disabled_hover_text("Select a node of a folder that has several, such as a boundary or a report") };
        if r.clicked() {
            self.select_all();
        }
    }
}
