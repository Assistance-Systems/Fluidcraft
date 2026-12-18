// SPDX-License-Identifier: AGPL-3.0-or-later
//! File > Compare with a case…: what differs between the open case and another case file
//! (STAR-CCM+: Simulation Tree Comparison), row by row, each with **Take this value**, which
//! puts the other case's value into this one. The window drives `case.diff` and `case.take`, so
//! a take is one undo step, is journaled, and an agent does the same with the same commands.

use crate::manage::Outcome;
use eframe::egui::{self, RichText};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};
use std::path::PathBuf;

#[derive(Default)]
pub struct CompareWindow {
    pub open: bool,
    /// Pick a file at the next frame.
    ask: bool,
    path: Option<PathBuf>,
    result: Option<Value>,
    filter: String,
}

/// A value for a table cell: short, with the whole of it on hover.
fn show(v: Option<&Value>) -> (String, Option<String>) {
    let Some(v) = v else { return ("(not there)".into(), None) };
    let text = match v {
        Value::String(s) => s.clone(),
        Value::Number(n) => n.as_f64().map_or_else(|| n.to_string(), |f| if f.fract() == 0.0 && f.abs() < 1e15 { format!("{f}") } else { format!("{f:.6}").trim_end_matches('0').trim_end_matches('.').to_string() }),
        other => other.to_string(),
    };
    if text.chars().count() > 48 {
        let short: String = text.chars().take(45).collect();
        (format!("{short}..."), Some(serde_json::to_string_pretty(v).unwrap_or(text)))
    } else {
        (text, None)
    }
}

impl CompareWindow {
    /// Ask for a case file at the next frame, and compare with it.
    pub fn choose(&mut self) {
        self.ask = true;
    }

    fn refresh(&mut self, s: &mut Session, out: &mut Outcome) {
        let Some(path) = self.path.clone() else { return };
        match execute(s, "case.diff", json!({ "path": path })) {
            Ok(o) => self.result = Some(o.json),
            Err(e) => {
                out.log.push((true, format!("case.diff: {}", e.message)));
                self.result = None;
            }
        }
    }

    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session) -> Outcome {
        let mut out = Outcome::default();
        if std::mem::take(&mut self.ask) {
            let start = s.case_path.as_deref().and_then(|p| p.parent()).map(|p| p.to_path_buf());
            let mut dlg = rfd::FileDialog::new().add_filter("FluidCraft case", &["toml"]).set_title("Compare with a case");
            if let Some(d) = start {
                dlg = dlg.set_directory(d);
            }
            if let Some(p) = dlg.pick_file() {
                self.path = Some(p);
                self.filter.clear();
                self.refresh(s, &mut out);
                self.open = true;
            }
        }
        if !self.open {
            return out;
        }
        let running = s.running();
        let name = self.path.as_deref().and_then(|p| p.file_name()).map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        let mut take: Option<String> = None;
        let mut again = false;
        let mut open = self.open;
        crate::modal::window(ctx, "Compare with a case").open(&mut open).default_size([760.0, 440.0]).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(format!("This case and {name}"));
                if ui.small_button("Another case…").clicked() {
                    self.ask = true;
                }
                if ui.small_button("Compare again").on_hover_text("Read the file again").clicked() {
                    again = true;
                }
            });
            if let Some(p) = &self.path {
                ui.weak(p.display().to_string());
            }
            let Some(r) = &self.result else {
                ui.weak("The file could not be compared: see the output window.");
                return;
            };
            let rows = r["changes"].as_array().cloned().unwrap_or_default();
            if rows.is_empty() {
                ui.add_space(6.0);
                ui.label("No differences: the two cases have the same settings.");
                return;
            }
            ui.horizontal(|ui| {
                ui.label(format!("{} difference{}", rows.len(), if rows.len() == 1 { "" } else { "s" }));
                ui.add(egui::TextEdit::singleline(&mut self.filter).hint_text("filter").desired_width(200.0));
            });
            if running {
                ui.weak("Stop the run to take values.");
            }
            ui.separator();
            let f = self.filter.trim().to_lowercase();
            egui::ScrollArea::both().show(ui, |ui| {
                egui::Grid::new("compare rows").num_columns(4).striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
                    for h in ["Setting", "This case", name.as_str(), ""] {
                        ui.strong(h);
                    }
                    ui.end_row();
                    for c in rows.iter().filter(|c| f.is_empty() || c["path"].as_str().unwrap_or("").to_lowercase().contains(&f)) {
                        let path = c["path"].as_str().unwrap_or("");
                        ui.label(RichText::new(path.replace('/', " > ")).monospace());
                        for key in ["from", "to"] {
                            let (t, full) = show(c.get(key));
                            let l = ui.label(if c.get(key).is_none() { RichText::new(t).weak() } else { RichText::new(t) });
                            if let Some(f) = full {
                                l.on_hover_text(f);
                            }
                        }
                        let hint = c["take"]["does"].as_str().unwrap_or("");
                        if ui.add_enabled(!running, egui::Button::new("Take this value")).on_hover_text(hint).on_disabled_hover_text("Stop the run to change the set-up").clicked() {
                            take = Some(path.to_string());
                        }
                        ui.end_row();
                    }
                });
            });
        });
        self.open = open;
        if again {
            self.refresh(s, &mut out);
        }
        if let (Some(change), Some(path)) = (take, self.path.clone()) {
            match execute(s, "case.take", json!({"path": path, "change": change})) {
                Ok(_) => {
                    out.log.push((false, format!("took {change} from {name}{}", crate::undo::hint(s))));
                    out.case_changed = true;
                }
                Err(e) => out.log.push((true, format!("case.take: {}", e.message))),
            }
            self.refresh(s, &mut out);
        }
        out
    }
}
