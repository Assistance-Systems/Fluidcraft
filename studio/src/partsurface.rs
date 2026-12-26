// SPDX-License-Identifier: AGPL-3.0-or-later
//! The panel of a part's surface (Geometry > Parts > part > Surfaces > surface): rename it, split
//! it by angle with a Preview of how many pieces that makes, split it apart, combine it with
//! another. Each change runs as a command (`part.surface.*`), which keeps it on the part so a
//! re-import of the file keeps it, and makes boundaries and reports on the surface follow.

use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft::surfaceops::SPLIT_ANGLE_DEG;
use serde_json::{json, Value};

/// What the panel keeps between frames.
pub struct Draft {
    /// The surface the draft is for: part and surface name.
    of: (String, String),
    /// Degrees for split by angle.
    angle: f64,
    /// The pieces a Preview counted, at this angle (degrees).
    preview: Option<(f64, usize)>,
    /// The new name.
    name: String,
}

impl Default for Draft {
    fn default() -> Draft {
        Draft { of: Default::default(), angle: SPLIT_ANGLE_DEG, preview: None, name: String::new() }
    }
}

impl Draft {
    /// Keep the pieces a Preview counted (`None` when it could not).
    pub fn set_preview(&mut self, angle: f64, pieces: Option<usize>) {
        self.preview = pieces.map(|n| (angle, n));
    }
}

/// What the panel asks for.
pub enum Ask {
    /// A command to run, selecting what it names.
    Exec(&'static str, Value),
    /// Count the pieces of a split by angle at this angle.
    Preview { part: String, surface: String, angle: f64 },
}

/// Draw the panel of surface `surface` of part `part`.
pub fn show(ui: &mut egui::Ui, case: &Case, part: &str, surface: &str, d: &mut Draft, busy: bool) -> Vec<Ask> {
    let mut out = vec![];
    if d.of != (part.to_string(), surface.to_string()) {
        *d = Draft { of: (part.into(), surface.into()), name: surface.into(), ..Draft::default() };
    }
    let all = fluidcraft_api::nodeactions::part_surfaces(case, part).unwrap_or_default();
    let feature = case.tunnel.parts.iter().find(|p| p.name == part).map(|p| p.feature_angle.value);
    ui.label(RichText::new(format!("A surface of part {part}. Boundaries, bodies and reports name it {part}/{surface}. What you do here is kept on the part, so importing its file again keeps it.")).weak());
    ui.add_space(4.0);
    ui.add_enabled_ui(!busy, |ui| {
        egui::Grid::new(("part surface", part, surface)).num_columns(2).striped(true).show(ui, |ui| {
            ui.label("Name");
            crate::app::in_row(ui, |ui| {
                let r = ui.add(egui::TextEdit::singleline(&mut d.name).desired_width(180.0));
                let go = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                let new = d.name.trim().to_string();
                if (ui.add_enabled(!new.is_empty() && new != surface, egui::Button::new("Rename")).clicked() || go) && !new.is_empty() && new != surface {
                    out.push(Ask::Exec("part.surface.rename", json!({"part": part, "from": surface, "to": new})));
                }
            });
            ui.end_row();

            ui.label("Split by angle").on_hover_text("Cut the surface where neighbouring triangles' normals differ by more than this angle (STAR-CCM+: Split by Angle, 89 degrees)");
            crate::app::in_row(ui, |ui| {
                if ui.add(egui::DragValue::new(&mut d.angle).range(1.0..=179.0).speed(0.5).suffix(" deg")).changed() {
                    d.preview = None;
                }
                if let Some(f) = feature {
                    if ui.small_button(format!("Use the feature angle ({f:.0} deg)")).on_hover_text("The part's feature angle, set in the part's panel").clicked() {
                        d.angle = f;
                        d.preview = None;
                    }
                }
            });
            ui.end_row();
            ui.label("");
            crate::app::in_row(ui, |ui| {
                if ui.button("Preview").on_hover_text("Count the surfaces a split at this angle would make, without splitting").clicked() {
                    out.push(Ask::Preview { part: part.into(), surface: surface.into(), angle: d.angle });
                }
                match d.preview {
                    Some((a, n)) if (a - d.angle).abs() < 1e-9 => {
                        ui.label(if n < 2 { "It stays one surface".to_string() } else { format!("Makes {n} surfaces") });
                    }
                    _ => {
                        ui.weak("not counted yet");
                    }
                }
                let enough = matches!(d.preview, Some((a, n)) if (a - d.angle).abs() < 1e-9 && n < 2);
                if ui.add_enabled(!enough, egui::Button::new("Split by angle")).clicked() {
                    out.push(Ask::Exec("part.surface.split", json!({"part": part, "surface": surface, "by": "angle", "angle_deg": d.angle})));
                }
            });
            ui.end_row();

            ui.label("Split apart").on_hover_text("One surface for each piece that touches no other (STAR-CCM+: Split Non-Contiguous)");
            if ui.button("Split apart").clicked() {
                out.push(Ask::Exec("part.surface.split", json!({"part": part, "surface": surface, "by": "apart"})));
            }
            ui.end_row();

            ui.label("Combine with").on_hover_text("One surface of both, named after this one");
            crate::app::in_row(ui, |ui| {
                ui.menu_button("pick a surface", |ui| {
                    for o in all.iter().filter(|o| *o != surface) {
                        if ui.button(o).clicked() {
                            out.push(Ask::Exec("part.surface.combine", json!({"part": part, "surfaces": [surface, o], "into": surface})));
                            ui.close();
                        }
                    }
                    if all.len() < 2 {
                        ui.weak("it is the part's only surface");
                    }
                });
            });
            ui.end_row();
        });
    });
    if busy {
        ui.weak("Stop the run to change the set-up.");
    }
    out
}

/// The feature angle row of a part's panel: its value, why it is what it is, and Reset. Returns the
/// command to run when it changed.
pub fn feature_angle_row(ui: &mut egui::Ui, part: &fluidcraft::parts::Part) -> Option<(&'static str, Value)> {
    let mut out = None;
    let mut a = part.feature_angle.value;
    crate::app::in_row(ui, |ui| {
        ui.label("Feature angle").on_hover_text(fluidcraft_api::glossary::lookup("Feature angle").map(|t| t.plain).unwrap_or_default());
        let r = ui.add(egui::DragValue::new(&mut a).range(1.0..=179.0).speed(0.5).suffix(" deg"));
        if r.drag_stopped() || r.lost_focus() {
            if (a - part.feature_angle.value).abs() > 1e-9 {
                out = Some(("part.feature_angle", json!({"part": part.name, "angle_deg": a})));
            }
        }
        if part.feature_angle.is_auto() {
            ui.weak("automatic");
        } else if ui.small_button("Reset").on_hover_text("Let FluidCraft choose (30 degrees)").clicked() {
            out = Some(("part.feature_angle", json!({"part": part.name, "reset": true})));
        }
    })
    .response
    .on_hover_text(part.feature_angle.explain("Feature angle"));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_panel_draws_and_asks_for_nothing_by_itself() {
        let mut c = Case::default();
        c.tunnel.parts = vec![fluidcraft::parts::Part {
            name: "Rod".into(),
            source: fluidcraft::parts::PartSource::Cylinder { radius: 0.1, length: 1.0, axis: fluidcraft::parts::Axis::Z },
            placement: Default::default(),
            surface_ops: vec![],
            feature_angle: fluidcraft::parts::auto_feature_angle(),
        }];
        let ctx = egui::Context::default();
        let mut d = Draft::default();
        let surface = fluidcraft_api::nodeactions::part_surfaces(&c, "Rod").unwrap()[0].clone();
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(500.0, 600.0))), ..Default::default() };
            let out = ctx.run_ui(input, |ui| assert!(show(ui, &c, "Rod", &surface, &mut d, false).is_empty(), "drawing asked for nothing"));
            out.drop_without_applying_deltas();
        }
        let past = crate::app::past_the_edge(|ui| drop(show(ui, &c, "Rod", &surface, &mut Draft::default(), false)));
        assert!(past.is_empty(), "cut off in a narrow panel: {past:#?}");
        assert_eq!(d.angle, 89.0, "split by angle starts at 89 degrees");
        d.set_preview(89.0, Some(3));
        assert_eq!(d.preview, Some((89.0, 3)));
    }
}
