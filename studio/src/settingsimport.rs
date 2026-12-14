// SPDX-License-Identifier: AGPL-3.0-or-later
//! File > Import settings from a case…: pick a case file, tick the folders to bring in and see,
//! before anything changes, what each object of the other case goes to ("Inlet -> Inlet",
//! "Hull -> no match, skipped"). Import runs `case.import_settings`; the preview is
//! `case.import_settings_preview`, so what is shown is what the import does.

use eframe::egui::{self, RichText};
use fluidcraft_api::Session;
use serde_json::{json, Value};
use std::path::PathBuf;

#[derive(Default)]
pub struct ImportDialog {
    pub open: bool,
    path: Option<PathBuf>,
    /// (key, name, objects in the other case, ticked)
    folders: Vec<(String, String, usize, bool)>,
    entries: Vec<Value>,
    blocked: Vec<String>,
    error: Option<String>,
    stale: bool,
}

impl ImportDialog {
    /// Open the dialog on `path`, asking for the file when none is given.
    pub fn start(&mut self, path: Option<PathBuf>) {
        let path = path.or_else(|| rfd::FileDialog::new().set_title("Case to import settings from").add_filter("FluidCraft case", &["toml"]).pick_file());
        let Some(path) = path else { return };
        *self = ImportDialog { open: true, path: Some(path), stale: true, ..Default::default() };
    }

    /// The folders ticked, as `include` takes them.
    fn include(&self) -> Vec<String> {
        self.folders.iter().filter(|f| f.3).map(|f| f.0.clone()).collect()
    }

    fn refresh(&mut self, session: &mut Session) {
        self.stale = false;
        let Some(path) = self.path.clone() else { return };
        // the first time, all folders say how many objects the other case has
        let first = self.folders.is_empty();
        let include = if first { vec![] } else { self.include() };
        if !first && include.is_empty() {
            self.entries.clear();
            self.error = None;
            return;
        }
        match fluidcraft_api::execute(session, "case.import_settings_preview", json!({"path": path, "include": include})) {
            Ok(o) => {
                self.error = None;
                if first {
                    self.folders = o.json["folders"].as_array().into_iter().flatten().map(|f| (f["key"].as_str().unwrap_or("").to_string(), f["name"].as_str().unwrap_or("").to_string(), f["count"].as_u64().unwrap_or(0) as usize, f["count"].as_u64().unwrap_or(0) > 0)).collect();
                    self.stale = true;
                }
                self.entries = o.json["entries"].as_array().cloned().unwrap_or_default();
                self.blocked = o.json["blocked_by_run"].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(str::to_string)).collect();
            }
            Err(e) => {
                self.entries.clear();
                self.error = Some(e.message);
            }
        }
    }

    /// Draw the dialog; the `case.import_settings` parameters when Import is pressed.
    pub fn show(&mut self, ctx: &egui::Context, session: &mut Session) -> Option<Value> {
        if !self.open {
            return None;
        }
        if self.stale {
            self.refresh(session);
        }
        let mut go = None;
        let mut close = false;
        let mut changed = false;
        egui::Modal::new(egui::Id::unique("import settings dialog")).show(ctx, |ui| {
            ui.set_width(560.0);
            ui.label(RichText::new("Import settings from a case").size(20.0).strong());
            if let Some(p) = &self.path {
                ui.weak(p.display().to_string());
            }
            ui.add_space(4.0);
            ui.label("Tick what to bring in. Objects are matched by name: one this case has gets the other's settings, one it lacks is added, and a boundary with no match is skipped.");
            ui.add_space(6.0);
            for (key, name, count, on) in self.folders.iter_mut() {
                let blocked = self.blocked.contains(key);
                let r = ui.add_enabled(*count > 0 && !blocked, egui::Checkbox::new(on, format!("{name} ({count})")));
                if r.changed() {
                    changed = true;
                }
                if blocked {
                    r.on_disabled_hover_text("A run is going: this folder is imported when it stops");
                }
            }
            ui.separator();
            ui.label(RichText::new("What it does").strong());
            egui::ScrollArea::vertical().max_height(260.0).show(ui, |ui| {
                if let Some(e) = &self.error {
                    ui.colored_label(crate::preflight::ERR, e);
                }
                for f in self.folders.iter().filter(|f| f.3) {
                    let mine: Vec<&Value> = self.entries.iter().filter(|e| e["folder"] == f.0.as_str()).collect();
                    if mine.is_empty() {
                        continue;
                    }
                    ui.label(RichText::new(&f.1).strong());
                    for e in mine {
                        let label = e["label"].as_str().unwrap_or("");
                        let text = if e["action"] == "skip" { RichText::new(label).weak() } else { RichText::new(label) };
                        let r = ui.label(text);
                        if let Some(n) = e["note"].as_str().filter(|n| !n.is_empty()) {
                            r.on_hover_text(n);
                        }
                    }
                }
            });
            ui.separator();
            let n = self.entries.iter().filter(|e| e["action"] != "skip").count();
            ui.horizontal(|ui| {
                if ui.add_enabled(n > 0, egui::Button::new(RichText::new("  Import  ").strong())).on_disabled_hover_text("Nothing in the ticked folders matches").clicked() {
                    go = Some(json!({"path": self.path, "include": self.include()}));
                }
                if ui.button("Cancel").clicked() {
                    close = true;
                }
                ui.weak(format!("{n} objects; one Undo takes it all back"));
            });
        });
        if ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
            close = true;
        }
        if changed {
            self.stale = true;
        }
        if go.is_some() || close {
            self.open = false;
        }
        go
    }
}
