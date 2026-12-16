// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tools > Units…: the unit each kind of quantity is shown and typed in, everywhere (number
//! fields, report values, plot axes, probe readouts, the HTML report). A preset sets them all;
//! each kind has its own drop-down with an example ("1 m/s = 3.6 km/h"). The choice is yours and
//! goes with Studio's settings; "Use these units for this case" saves it in the case instead, so
//! it opens in its author's units. A right-click on a number field > "Show speeds in" changes one
//! kind. It all goes through `units.set` (a preference: no undo step); stored values stay SI.
//! (STAR-CCM+: Tools > Units; Fluent: Set Units.)

use eframe::egui::{self, RichText};
use fluidcraft_api::{execute, Session};
use fluidcraft_case::units::{self, KINDS, PRESETS};
use serde_json::json;

/// Where Studio keeps the person's units in its storage.
pub const KEY: &str = "preferred_units";

/// The units the person had last time (SI without storage).
pub fn load(storage: Option<&dyn eframe::Storage>) {
    if let Some(p) = storage.and_then(|s| s.get_string(KEY)).and_then(|t| serde_json::from_str::<units::Preferred>(&t).ok()) {
        units::set_user(p);
    }
}

/// Keep the person's units for the next session.
pub fn store(storage: &mut dyn eframe::Storage) {
    if let Ok(t) = serde_json::to_string(&units::user()) {
        storage.set_string(KEY, t);
    }
}

/// The id a number field's "Show speeds in" menu leaves its request under: (kind, unit).
pub fn asked_id() -> egui::Id {
    egui::Id::unique("preferred-units-asked")
}

#[derive(Default)]
pub struct UnitsWindow {
    pub open: bool,
}

/// What the window and the fields asked for, as lines for the status bar (errors).
pub fn set(s: &mut Session, params: serde_json::Value) -> Option<String> {
    execute(s, "units.set", params).err().map(|e| e.message)
}

/// A kind of quantity changed from a number field's menu: in the case's units when it has its
/// own, else the person's.
pub fn apply_asked(ctx: &egui::Context, s: &mut Session, window: &mut UnitsWindow) -> Option<String> {
    let (quantity, unit) = ctx.data_mut(|d| d.remove_temp::<(String, String)>(asked_id()))?;
    if quantity == "window" {
        window.open = true;
        return None;
    }
    let scope = if s.case.units.is_some() { "case" } else { "user" };
    set(s, json!({"quantity": quantity, "unit": unit, "scope": scope}))
}

impl UnitsWindow {
    /// Show the window; returns an error to report, if a change was refused.
    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session) -> Option<String> {
        if !self.open {
            return None;
        }
        let mut err = None;
        let mut open = self.open;
        egui::Window::new("Units").open(&mut open).default_width(470.0).show(ctx, |ui| err = body(ui, s));
        self.open = open;
        err
    }
}

/// The units page: the unit system, a unit per kind of quantity and whether the case keeps its
/// own; in the Units window and on the Units page of Settings. Returns a refused change.
pub fn body(ui: &mut egui::Ui, s: &mut Session) -> Option<String> {
    let mut err = None;
    {
        {
            let own = s.case.units.is_some();
            let now = units::active();
            ui.label("The units numbers are shown and typed in: fields, report values, plots, probes and the HTML report. Values are stored in SI whatever is shown.");
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.label("Unit system");
                for p in PRESETS {
                    if ui.selectable_label(now.preset_name() == p, p).clicked() {
                        err = err.take().or(set(s, json!({"preset": p, "scope": if own { "case" } else { "user" }})));
                    }
                }
                if now.preset_name() == "Custom" {
                    ui.weak("Custom");
                }
            });
            ui.separator();
            egui::Grid::new("units-table").num_columns(3).spacing([12.0, 5.0]).show(ui, |ui| {
                ui.strong("Quantity");
                ui.strong("Shown in");
                ui.strong("Example");
                ui.end_row();
                for k in KINDS {
                    let chosen = now.unit_for(k.dim);
                    let label = chosen.map(str::to_string).unwrap_or_else(|| "default (SI)".to_string());
                    let mut pick = None;
                    ui.label(k.name);
                    egui::ComboBox::from_id_salt(("units", k.name)).selected_text(label).width(110.0).show_ui(ui, |ui| {
                        if ui.selectable_label(chosen.is_none(), "default (SI)").on_hover_text("Each field and report as it is: SI, or the unit its field has by itself").clicked() {
                            pick = Some("default");
                        }
                        for c in k.choices {
                            if ui.selectable_label(chosen == Some(*c), *c).clicked() {
                                pick = Some(*c);
                            }
                        }
                    });
                    ui.label(RichText::new(k.example(chosen.unwrap_or(k.si))).weak());
                    ui.end_row();
                    if let Some(u) = pick {
                        err = err.take().or(set(s, json!({"quantity": k.name, "unit": u, "scope": if own { "case" } else { "user" }})));
                    }
                }
            });
            ui.separator();
            let mut case_own = own;
            if ui
                .checkbox(&mut case_own, "Use these units for this case")
                .on_hover_text("Saves them in the case file, so it opens in its author's units whoever opens it. Off: the case is shown in your own units.")
                .changed()
            {
                if case_own {
                    // start from yours
                    let mine = units::user();
                    err = err.take().or(set(s, json!({"scope": "case", "preset": "SI"})));
                    for (q, u) in &mine.by_quantity {
                        err = err.take().or(set(s, json!({"scope": "case", "quantity": q, "unit": u})));
                    }
                } else {
                    err = err.take().or(set(s, json!({"scope": "case", "reset": true})));
                }
            }
            ui.weak("Right-click a number > Show speeds in… changes one kind. Type any unit into a field (\"60 km/h\", \"2 in\") whatever is shown. (STAR-CCM+: Tools > Units; Fluent: Set Units)");
        }
    }
    err
}
