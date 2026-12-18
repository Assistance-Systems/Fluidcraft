// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tools > Field functions: fields made from others by an expression, such as
//! `mag($Velocity) / 10` (STAR-CCM+: field functions; Fluent: custom field functions). Each is
//! checked while you type against every field the solution has, and says what it gives (a
//! number, a vector or a tensor, and its unit) or what is wrong, in plain words.
//!
//! The window changes the case only through commands of the command layer (`field_function.add`,
//! `object.patch` when a field is let go, `field_function.delete`, `object.rename`), so each
//! change is one undo step, is journaled, and an agent makes it the same way.

use crate::preflight::{OK, WARN};
use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, Kind};
use fluidcraft_case::scene::FieldFunction;
use fluidcraft_post::expr::{FUNCTIONS, VARIABLES};
use fluidcraft_post::{FieldInfo, FieldKind, Origin};
use serde_json::{json, Value};
use std::collections::HashMap;

#[derive(Default)]
pub struct Window {
    pub open: bool,
    /// Names, expressions and units being typed, by function name and column; a change is set
    /// (a rename followed into the scenes) when you leave the field.
    typing: HashMap<(String, u8), String>,
    /// Why the last change did not go through.
    pub problem: Option<String>,
}

pub fn kind_word(k: FieldKind) -> &'static str {
    match k {
        FieldKind::Scalar => "a number",
        FieldKind::Vector => "a vector",
        FieldKind::Tensor => "a tensor",
    }
}

/// What a field function gives with the fields there are: "a number in m/s", or what is wrong.
pub fn gives(catalog: &[FieldInfo], name: &str) -> Option<Result<String, String>> {
    let c = catalog.iter().find(|c| c.origin == Origin::Function && c.name == name)?;
    Some(match &c.error {
        None => Ok(format!("{}{}", kind_word(c.kind), if c.unit.is_empty() { String::new() } else { format!(" in {}", c.unit) })),
        Some(e) => Err(e.clone()),
    })
}

/// A text field of a function, typed into a draft: the command to set it when it is let go
/// with another value. `col`: 0 name, 1 expression, 2 unit.
fn cell(ui: &mut egui::Ui, typing: &mut HashMap<(String, u8), String>, f: &FieldFunction, col: u8, width: f32) -> Option<(String, Value)> {
    let now = match col {
        0 => &f.name,
        1 => &f.expression,
        _ => &f.unit,
    };
    let key = (f.name.clone(), col);
    let text = typing.entry(key.clone()).or_insert_with(|| now.clone());
    let h = ui.spacing().interact_size.y;
    let mut edit = egui::TextEdit::singleline(text);
    if col == 1 {
        edit = edit.font(egui::TextStyle::Monospace);
    }
    if col == 2 {
        edit = edit.hint_text("auto");
    }
    let r = ui.add_sized([width, h], edit);
    if r.lost_focus() {
        let typed = typing.remove(&key).unwrap_or_default();
        if typed != *now {
            return Some(match col {
                0 => ("object.rename".into(), json!({"kind": Kind::FieldFunction, "name": f.name, "new_name": typed.trim()})),
                1 => ("object.patch".into(), json!({"kind": Kind::FieldFunction, "name": f.name, "path": "/expression", "value": typed})),
                _ => ("object.patch".into(), json!({"kind": Kind::FieldFunction, "name": f.name, "path": "/unit", "value": typed.trim()})),
            });
        }
    } else if !r.has_focus() {
        *text = now.clone();
    }
    None
}

impl Window {
    /// The window. Returns the commands its changes make (id, parameters), for the app to run.
    pub fn show(&mut self, ctx: &egui::Context, case: &Case, catalog: &[FieldInfo]) -> Vec<(String, Value)> {
        let mut out = vec![];
        let mut open = self.open;
        crate::modal::window(ctx, "Field functions").open(&mut open).default_width(620.0).resizable(true).show(ctx, |ui| {
            ui.label("Fields made from others, to colour a scene by, set an isosurface or a threshold on. Write a field as $Name, or ${Name with spaces}.");
            ui.add_space(4.0);
            egui::Grid::new("field_functions").num_columns(5).striped(true).spacing([8.0, 6.0]).show(ui, |ui| {
                ui.strong("Name");
                ui.strong("Expression");
                ui.strong("Unit");
                ui.strong("Gives");
                ui.label("");
                ui.end_row();
                // fixed widths: a grid sizes its columns from the frame before, so text fields
                // asking for a width would stay as narrow as they first were
                for (i, f) in case.field_functions.iter().enumerate() {
                    for (col, width) in [(0u8, 140.0), (1, 280.0), (2, 60.0)] {
                        ui.push_id((i, col), |ui| out.extend(cell(ui, &mut self.typing, f, col, width)));
                    }
                    match gives(catalog, &f.name) {
                        Some(Ok(g)) => {
                            ui.colored_label(OK, g);
                        }
                        Some(Err(e)) => {
                            ui.colored_label(WARN, "check").on_hover_text(e);
                        }
                        None => {
                            ui.weak("—");
                        }
                    }
                    let users = case.field_users(&f.name);
                    let r = ui.small_button("Delete");
                    let r = if users.is_empty() {
                        r
                    } else {
                        let list: Vec<String> = users.iter().map(|(k, n)| format!("{} \"{n}\"", fluidcraft::case::kind_word(*k))).collect();
                        r.on_hover_text(format!("Used by {}: it cannot be deleted until they no longer use it", list.join(", ")))
                    };
                    if r.clicked() {
                        out.push(("field_function.delete".into(), json!({"name": f.name})));
                    }
                    ui.end_row();
                    if let Some(Err(e)) = gives(catalog, &f.name) {
                        ui.label("");
                        ui.colored_label(WARN, e);
                        ui.end_row();
                    }
                }
            });
            if let Some(p) = &self.problem {
                ui.colored_label(WARN, p);
            }
            ui.horizontal(|ui| {
                if ui.button("Add").clicked() {
                    let name = case.field_functions.unique_name("Field function");
                    out.push(("field_function.add".into(), json!({"function": FieldFunction::new(name, "mag($Velocity)")})));
                }
                if ui.button("Import…").on_hover_text("Import field functions from a TOML file another case exported").clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("Field functions", &["toml"]).pick_file() {
                        out.push(("field_function.import".into(), json!({"path": p})));
                    }
                }
                let r = ui.add_enabled(!case.field_functions.is_empty(), egui::Button::new("Export…"));
                if r.on_hover_text("Export the field functions to a TOML file, to import them into another case").clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("Field functions", &["toml"]).set_file_name("field_functions.toml").save_file() {
                        out.push(("field_function.export".into(), json!({"path": p})));
                    }
                }
            });
            ui.add_space(6.0);
            egui::CollapsingHeader::new("What can I write?").default_open(case.field_functions.is_empty()).show(ui, |ui| {
                egui::ScrollArea::vertical().max_height(320.0).show(ui, |ui| help(ui, catalog));
            });
        });
        self.open = open;
        if !out.is_empty() {
            self.problem = None;
        }
        out
    }
}

/// The fields there are to write, and the functions.
fn help(ui: &mut egui::Ui, catalog: &[FieldInfo]) {
    ui.label(RichText::new("Fields").strong());
    ui.horizontal_wrapped(|ui| {
        for c in catalog.iter().filter(|c| c.origin != Origin::Function) {
            let r = fluidcraft_post::expr::reference(&c.name);
            if ui.small_button(&r).on_hover_text(format!("{}: {}", kind_word(c.kind), c.description)).clicked() {
                ui.ctx().copy_text(r);
            }
        }
    });
    ui.weak("Click a field to copy it.");
    ui.add_space(4.0);
    ui.label(RichText::new("Functions").strong());
    egui::Grid::new("expr_help").num_columns(2).striped(true).show(ui, |ui| {
        for h in FUNCTIONS.iter().chain(VARIABLES) {
            ui.monospace(h.usage);
            ui.label(h.description);
            ui.end_row();
        }
    });
}
