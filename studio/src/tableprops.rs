// SPDX-License-Identifier: AGPL-3.0-or-later
//! The properties of a file table (Tools > Tables): where it came from, its columns with units
//! you can correct, Reload file, the first rows, and the plots that draw it. Edits go through
//! the command layer (`table.set_unit`, `table.reload`, `monitor.table_series`).

use crate::tree::Command;
use eframe::egui;
use fluidcraft::case::Case;
use serde_json::json;

/// How many rows the preview shows.
const PREVIEW: usize = 12;

pub fn show(ui: &mut egui::Ui, case: &Case, name: &str) -> Vec<Command> {
    let mut out = vec![];
    let Some(t) = case.tables.by_name(name) else { return out };
    egui::Grid::new(("table props", name)).num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
        ui.label("Source").on_hover_text("The file it was imported from; Reload file reads it again");
        ui.label(if t.source.is_empty() { "(unknown)" } else { t.source.as_str() });
        ui.end_row();
        ui.label("Copy in the case").on_hover_text("Kept next to the case file when the case is saved, so the case stays portable");
        ui.label(t.file.display().to_string());
        ui.end_row();
        ui.label("Rows");
        ui.label(t.rows.len().to_string());
        ui.end_row();
        ui.label("");
        let r = ui.add_enabled(!t.source.is_empty(), egui::Button::new("Reload file")).on_hover_text("Read the file again: the rows are replaced and plots that draw the table follow");
        if r.clicked() {
            out.push(Command::Exec("table.reload".into(), json!({"name": name})));
        }
        ui.end_row();
    });
    ui.add_space(6.0);
    ui.strong("Columns");
    egui::Grid::new(("table columns", name)).num_columns(2).spacing([8.0, 4.0]).show(ui, |ui| {
        ui.weak("Name");
        ui.weak("Unit");
        ui.end_row();
        for c in &t.columns {
            ui.label(&c.name);
            let id = egui::Id::unique(("table unit", name, &c.name));
            let mut text = ui.data_mut(|d| d.get_temp::<String>(id)).unwrap_or_else(|| c.unit.clone());
            let r = ui.add(egui::TextEdit::singleline(&mut text).desired_width(90.0).hint_text("none")).on_hover_text("Free text that labels plots, e.g. m/s or N; the numbers are not converted");
            if r.has_focus() {
                ui.data_mut(|d| d.insert_temp(id, text.clone()));
            } else {
                ui.data_mut(|d| d.remove::<String>(id));
            }
            if r.lost_focus() && text.trim() != c.unit {
                out.push(Command::Exec("table.set_unit".into(), json!({"name": name, "column": c.name, "unit": text.trim()})));
            }
            ui.end_row();
        }
    });
    ui.add_space(6.0);
    let used: Vec<String> = case.monitors.iter().filter(|m| m.tables.iter().any(|x| x.table == name)).map(|m| m.name.clone()).collect();
    ui.horizontal_wrapped(|ui| {
        ui.strong("Drawn in");
        ui.label(if used.is_empty() { "no plot: right-click the table > Show in plot".to_string() } else { used.join(", ") });
    });
    ui.add_space(6.0);
    egui::CollapsingHeader::new(format!("First {} rows", PREVIEW.min(t.rows.len()))).id_salt(("table rows", name)).default_open(true).show(ui, |ui| {
        egui::Grid::new(("table rows grid", name)).striped(true).show(ui, |ui| {
            for c in &t.columns {
                ui.strong(if c.unit.is_empty() { c.name.clone() } else { format!("{} [{}]", c.name, c.unit) });
            }
            ui.end_row();
            for r in t.rows.iter().take(PREVIEW) {
                for v in r {
                    ui.label(if v.is_nan() { String::new() } else { format!("{v}") });
                }
                ui.end_row();
            }
        });
    });
    out
}
