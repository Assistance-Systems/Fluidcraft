// SPDX-License-Identifier: AGPL-3.0-or-later
//! File > Create HTML report…: what goes into the report before it is written. Each scene is
//! ticked for the report on its own, and so is each plot (the scene's or plot's `in_report`, set through `object.set`, so it
//! is kept with the case and undone like any change) and drawn from the run's saved fields at
//! the step picked here. The report itself is the `report.html` command, as an agent runs it.

use eframe::egui::{self, RichText};
use fluidcraft::case::{Case, Monitor, RunKind, Scene, SceneKind};
use fluidcraft_api::Session;
use serde_json::{json, Value};

/// What the window asks Studio to do.
pub enum Asked {
    /// A scene ticked or unticked for the report: the scene, changed.
    Scene(Scene),
    /// A plot ticked or unticked for the report: the plot, changed.
    Plot(Box<Monitor>),
    /// Write the report: the `report.html` parameters but the file.
    Create(Value),
}

#[derive(Default)]
pub struct ReportWindow {
    pub open: bool,
    /// Draw the scenes at this saved step of the run (None: its latest).
    step: Option<u64>,
    /// The saved steps of the run the report reads, looked up when the window opens.
    steps: Vec<u64>,
    title: String,
    norwegian: bool,
}

impl ReportWindow {
    /// Open the window for the run the report reads: the session's own run, else the latest
    /// stored run of the case's output folder.
    pub fn open_for(&mut self, s: &Session) {
        let dir = s.run_dir.clone().or_else(|| fluidcraft_case::results::list(&s.output_dir()).last().map(|r| r.1.clone()));
        self.steps = dir.and_then(|d| fluidcraft_case::results::read_manifest(&d).ok()).map(|m| m.post.iter().map(|h| h.step).collect()).unwrap_or_default();
        if self.step.is_some_and(|n| !self.steps.contains(&n)) {
            self.step = None;
        }
        self.open = true;
    }

    pub fn show(&mut self, ctx: &egui::Context, case: &Case) -> Option<Asked> {
        if !self.open {
            return None;
        }
        let mut asked = None;
        let mut open = self.open;
        crate::modal::window(ctx, "Create HTML report").open(&mut open).default_width(440.0).show(ctx, |ui| {
            ui.label("One page with the results, every setting with its source, the plots, the scenes and a QA stamp, to hand over or keep with the case.");
            ui.add_space(6.0);
            ui.label(RichText::new("Scenes").strong()).on_hover_text("Each ticked scene is drawn from the run's saved fields, 1600 × 900 pixels, as scene.render draws it");
            let mut any = false;
            for sc in case.scenes.iter() {
                let what = match &sc.kind {
                    SceneKind::Field(_) => "field scene",
                    SceneKind::VelocityHorizontal | SceneKind::VelocityVertical => "velocity plane",
                    _ => continue,
                };
                any = true;
                let mut on = sc.in_report;
                if ui.checkbox(&mut on, format!("{}  ({what})", sc.name)).changed() {
                    let mut changed = sc.clone();
                    changed.in_report = on;
                    asked = Some(Asked::Scene(changed));
                }
            }
            if !any {
                ui.weak("The case has no scenes to draw: right-click Scenes, then New scene.");
            }
            ui.add_space(6.0);
            ui.label(RichText::new("Plots").strong()).on_hover_text("Each ticked plot is drawn in the report: residuals, reports, XY plots and histograms");
            if case.monitors.is_empty() {
                ui.weak("The case has no plots: right-click Plots, then add one.");
            }
            for m in case.monitors.iter() {
                let what = if m.xy.is_some() {
                    "XY plot"
                } else if m.histogram.is_some() {
                    "histogram"
                } else if m.residuals {
                    "residuals"
                } else {
                    "plot of reports"
                };
                let mut on = m.in_report;
                if ui.checkbox(&mut on, format!("{}  ({what})", m.name)).changed() {
                    let mut changed = m.clone();
                    changed.in_report = on;
                    asked = Some(Asked::Plot(Box::new(changed)));
                }
            }
            ui.add_space(6.0);
            egui::Grid::new("report_window").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                ui.label("Scenes at").on_hover_text("The saved step of the run whose fields the scenes are drawn from");
                let counted = if case.solver.method.run_kind() == RunKind::Steady { "Iteration" } else { "Step" };
                let text = |s: Option<u64>| s.map_or_else(|| "The latest saved".to_string(), |s| format!("{counted} {s}"));
                egui::ComboBox::from_id_salt("report_step").selected_text(text(self.step)).show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.step, None, text(None));
                    for s in self.steps.iter().rev() {
                        ui.selectable_value(&mut self.step, Some(*s), text(Some(*s)));
                    }
                });
                ui.end_row();
                ui.label("Title");
                ui.add(egui::TextEdit::singleline(&mut self.title).hint_text("Simulation report: <part>").desired_width(280.0));
                ui.end_row();
                ui.label("Language").on_hover_text("The language of the report's own words");
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.norwegian, false, "English");
                    ui.selectable_value(&mut self.norwegian, true, "Norsk");
                });
                ui.end_row();
            });
            ui.add_space(6.0);
            if ui.button("Create…").on_hover_text("Pick where to save it; it opens in the browser").clicked() {
                let mut p = json!({});
                if let Some(s) = self.step {
                    p["step"] = json!(s);
                }
                if !self.title.trim().is_empty() {
                    p["title"] = json!(self.title.trim());
                }
                if self.norwegian {
                    p["lang"] = json!("nb");
                }
                asked = Some(Asked::Create(p));
            }
        });
        self.open = open && !matches!(asked, Some(Asked::Create(_)));
        asked
    }
}
