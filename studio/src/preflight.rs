// SPDX-License-Identifier: AGPL-3.0-or-later
//! Before a run: the fidelity level (Draft / Standard / Final) with the time each one
//! promises, the device the run will really use, and a one-screen summary when anything
//! needs a look before the user commits to a long run.

use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::CaseIssue;
use fluidcraft::preflight::{duration, Estimate, GpuFit, Level};
use fluidcraft_api::Session;
use serde_json::{json, Value};

pub const WARN: Color32 = Color32::from_rgb(200, 130, 30);
pub const ERR: Color32 = Color32::from_rgb(200, 50, 40);
pub const OK: Color32 = Color32::from_rgb(40, 150, 70);

// Text needs more contrast than the small, filled status indicators above.
pub fn ok_text(ui: &egui::Ui) -> Color32 {
    if ui.visuals().dark_mode { Color32::from_rgb(110, 220, 152) } else { Color32::from_rgb(23, 111, 52) }
}

pub fn warning_text(ui: &egui::Ui) -> Color32 {
    if ui.visuals().dark_mode { Color32::from_rgb(255, 198, 103) } else { Color32::from_rgb(137, 84, 7) }
}

pub fn error_text(ui: &egui::Ui) -> Color32 {
    if ui.visuals().dark_mode { Color32::from_rgb(255, 143, 138) } else { Color32::from_rgb(176, 41, 36) }
}

/// Time and device of each level for the case as it is.
pub fn level_costs(s: &Session) -> Vec<(Level, Option<Estimate>)> {
    Level::ALL
        .into_iter()
        .map(|l| {
            let mut c = s.case.clone();
            let e = fluidcraft::preflight::set_level(&mut c, l).ok().and_then(|_| {
                let part = s.part.as_ref()?;
                let o = c.tunnel_opts();
                Some(fluidcraft::preflight::estimate(&o, &c.stopping, part.size.map(|v| v * o.scale), c.gpu()))
            });
            (l, e)
        })
        .collect()
}

/// What the user asked for in the toolbar or the summary.
pub enum Action {
    Level(Level),
    /// Start the run now.
    Run,
    /// Run on the CPU instead of the GPU.
    UseCpu,
    /// Use this many cells across the part (so it fits the GPU).
    Cells(usize),
    /// Apply the fix of the issue with this rule at this node.
    Fix(String, String),
}

/// The level picker: "Draft · about 2 min on the GPU".
pub fn level_picker(ui: &mut egui::Ui, s: &Session, est: Option<&Estimate>, enabled: bool) -> Option<Action> {
    let mut out = None;
    // without a part there is no estimate, but the level still follows from the settings
    let current = match est {
        Some(e) => e.level,
        None => Level::of(s.case.tunnel_opts().cells, fluidcraft::preflight::flow_throughs_of(&s.case.stopping)),
    };
    let text = match current {
        Some(l) => l.label().to_string(),
        None => "Custom".into(),
    };
    ui.label("Fidelity");
    ui.add_enabled_ui(enabled, |ui| {
        egui::ComboBox::from_id_salt("fidelity")
            .selected_text(RichText::new(text).strong())
            .width(96.0)
            .show_ui(ui, |ui| {
                for (l, e) in level_costs(s) {
                    let t = match &e {
                        Some(e) => format!("{}  ·  {}", l.label(), e.time_text()),
                        None => l.label().into(),
                    };
                    let r = ui.selectable_label(current == Some(l), t).on_hover_text(format!(
                        "{}.\n{} cells across the part, {} flow-throughs.\n(STAR-CCM+: base size + physical time; Fluent: mesh sizing + number of time steps)",
                        capital(l.purpose()),
                        l.cells(),
                        l.flow_throughs()
                    ));
                    if r.clicked() {
                        out = Some(Action::Level(l));
                    }
                }
                if current.is_none() {
                    ui.weak("Custom: you changed the grid or the run length.");
                }
            })
            .response
            .on_hover_text("How much accuracy to buy with run time. Draft gives a rough answer in minutes; pick Standard or Final once the set-up looks right.");
    });
    if let Some(e) = est {
        let r = ui.label(RichText::new(e.time_text()).weak());
        r.on_hover_text(time_tip(e));
    }
    out
}

fn time_tip(e: &Estimate) -> String {
    format!(
        "{} cells ({} × {} × {}), {:.1} GB, {} steps.\nSpeed {:.0} million cell updates per second{}.",
        group(e.cells),
        e.dims[0],
        e.dims[1],
        e.dims[2],
        e.memory as f64 / 1e9,
        e.steps.map_or("until stopped".into(), group),
        e.mlups,
        if e.measured { ", measured on this computer" } else { ", a rough figure until the first run here measures it" }
    )
}

/// The device the run uses: what the case asks for unless the GPU cannot take it. While a
/// run goes, `running_on` is the device it really uses.
pub fn device_chip(ui: &mut egui::Ui, est: Option<&Estimate>, running_on: Option<(&str, bool)>) {
    if let Some((d, active)) = running_on {
        let fallback = d.contains("GPU not used");
        let short = if d.starts_with("GPU") { "the GPU" } else { "the CPU" };
        let mut t = RichText::new(if active { format!("running on {short}") } else { format!("last run used {short}") });
        if fallback {
            t = t.color(warning_text(ui)).strong();
        }
        let r = ui.label(t);
        r.on_hover_text(if fallback { format!("Asked for the GPU, but the run uses the CPU:\n{d}") } else { d.to_string() });
        return;
    }
    if let Some(e) = est {
        if let Some(p) = e.gpu.problem() {
            ui.label(RichText::new("GPU not used").color(warning_text(ui)).strong()).on_hover_text(p);
        }
    }
}

/// What an issue says first: the plain-words sentence of its rule when it has one, as the Best
/// practice window shows it, else its message. The message follows as [`details`].
pub fn lead(i: &CaseIssue) -> &str {
    fluidcraft_advisor::plain_for(i).unwrap_or(&i.message)
}

/// The message with the numbers, under the plain sentence that leads; none when the message
/// itself leads.
pub fn details(i: &CaseIssue) -> Option<&str> {
    fluidcraft_advisor::plain_for(i).map(|_| i.message.as_str())
}

/// The rule that says the solver's generated mesh is out of date: a tip the summary shows too.
pub const OUT_OF_DATE: &str = "mesh.out_of_date";

/// The advisor's rule for a lattice grid that cannot resolve the Reynolds number: a tip at the
/// Draft level, shown here in plain text, a warning above it.
const LATTICE_UNDER_RESOLVED: &str = "bp.mesh.lattice_under_resolved";

/// True when the summary should be shown before the run: something is yellow, or the run is
/// long.
pub fn needs_summary(issues: &[CaseIssue], est: Option<&Estimate>) -> bool {
    issues.iter().any(|i| i.severity == fluidcraft::case::Severity::Warning || i.rule == OUT_OF_DATE)
        || est.is_some_and(|e| e.gpu.problem().is_some() || e.under_resolved || e.seconds.is_none_or(|s| s > 600.0))
}

/// The summary window. Returns what the user picked.
pub fn summary(ctx: &egui::Context, open: &mut bool, s: &Session, est: Option<&Estimate>, issues: &[CaseIssue]) -> Option<Action> {
    let mut out = None;
    let mut keep = *open;
    egui::Window::new("Before you run").open(&mut keep).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
        ui.set_max_width(460.0);
        if let Some(e) = est {
            egui::Grid::new("preflight").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                if !s.case.solver.method.is_fv() {
                    ui.label("Fidelity");
                    ui.label(match e.level {
                        Some(l) => format!("{}: {}", l.label(), l.purpose()),
                        None => "Custom".into(),
                    });
                    ui.end_row();
                }
                ui.label("Grid");
                ui.label(format!("{} cells, {} across the part", group(e.cells), e.cells_across));
                ui.end_row();
                ui.label("Memory");
                ui.label(format!("{:.1} GB", e.memory as f64 / 1e9));
                ui.end_row();
                ui.label("Runs on");
                ui.label(&e.device);
                ui.end_row();
                ui.label("Time");
                ui.label(RichText::new(e.time_text()).strong()).on_hover_text(time_tip(e));
                ui.end_row();
            });
            ui.add_space(6.0);
            if let GpuFit::TooBig { max_cells, .. } = &e.gpu {
                ui.colored_label(warning_text(ui), e.gpu.problem().unwrap_or_default());
                // what the grid that fits would cost
                let mut c = s.case.clone();
                let fits = s.part.as_ref().and_then(|p| {
                    let i = c.meshes.find(&c.solver.mesh)?;
                    if let fluidcraft::case::MeshKind::Lattice { cells } = &mut c.meshes.get_mut(i)?.kind {
                        *cells = *max_cells;
                    }
                    let o = c.tunnel_opts();
                    Some(fluidcraft::preflight::estimate(&o, &c.stopping, p.size.map(|v| v * o.scale), true))
                });
                ui.horizontal_wrapped(|ui| {
                    if ui.button(format!("Run on the CPU ({})", e.seconds.map_or("until stopped".into(), duration))).clicked() {
                        out = Some(Action::UseCpu);
                    }
                    if let Some(f) = fits {
                        if ui.button(format!("Use {max_cells} cells so it fits the GPU ({})", f.time_text().trim_start_matches("about "))).clicked() {
                            out = Some(Action::Cells(*max_cells));
                        }
                    }
                });
                ui.add_space(4.0);
            } else if let Some(p) = e.gpu.problem() {
                ui.colored_label(warning_text(ui), p);
            }
            // the advisor's rule says the same, with its fix: it is listed below, once
            if e.under_resolved && !issues.iter().any(|i| i.rule == LATTICE_UNDER_RESOLVED) {
                ui.colored_label(
                    warning_text(ui),
                    format!("The grid is coarse for this flow (Reynolds number {:.1e}): a turbulence model (LES) is switched on and the result is indicative.", e.reynolds),
                );
            }
            if e.seconds.is_none() {
                ui.colored_label(warning_text(ui), "No stopping criterion limits the run: it goes on until you press Stop.");
            }
        }
        // each rule once per node: the same advice is not shown twice
        let mut seen: Vec<(&str, &str)> = Vec::new();
        for i in issues.iter().filter(|i| i.severity != fluidcraft::case::Severity::Info || i.rule == OUT_OF_DATE || i.rule == LATTICE_UNDER_RESOLVED) {
            if !i.rule.is_empty() {
                if seen.contains(&(i.rule.as_str(), i.node.0.as_str())) {
                    continue;
                }
                seen.push((i.rule.as_str(), i.node.0.as_str()));
            }
            ui.horizontal_wrapped(|ui| {
                // a tip reads as plain text, a warning or an error in colour; the plain sentence leads
                if i.severity == fluidcraft::case::Severity::Info {
                    ui.label(lead(i));
                } else {
                    ui.colored_label(if i.is_error() { error_text(ui) } else { warning_text(ui) }, lead(i));
                }
                if let Some(f) = &i.fix {
                    if ui.small_button(&f.label).on_hover_text(format!("command {}", f.command)).clicked() {
                        out = Some(Action::Fix(i.rule.clone(), i.node.0.clone()));
                    }
                }
            });
            if let Some(d) = details(i) {
                ui.weak(d);
            }
        }
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            if let Some(e) = est {
                for l in Level::ALL.into_iter().filter(|l| Some(*l) != e.level) {
                    if ui.button(format!("Switch to {}", l.label())).on_hover_text(capital(l.purpose())).clicked() {
                        out = Some(Action::Level(l));
                    }
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let blocked = issues.iter().any(CaseIssue::is_error);
                let go = ui.add_enabled(!blocked, egui::Button::new(RichText::new("Run").strong().color(ok_text(ui)))).on_hover_text("Enter");
                if go.clicked() || (!blocked && ui.input(|i| i.key_pressed(egui::Key::Enter))) {
                    out = Some(Action::Run);
                }
                if ui.button("Cancel").clicked() {
                    *open = false;
                }
            });
        });
    });
    *open = *open && keep;
    out
}

/// The command-layer form of an action that changes the case.
pub fn command_of(a: &Action) -> Option<(&'static str, Value)> {
    match a {
        Action::Level(l) => Some(("case.level", json!({ "level": l }))),
        Action::UseCpu => Some(("case.set", json!({"device": "cpu"}))),
        Action::Cells(n) => Some(("case.set", json!({ "cells": n }))),
        Action::Run | Action::Fix(..) => None,
    }
}

fn capital(s: &str) -> String {
    let mut c = s.chars();
    c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
}

/// 4300000 → "4 300 000".
pub fn group(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(' ');
        }
        out.push(ch);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn status_text_is_legible_on_panels_and_dialogs_in_both_themes() {
        fn luminance(c: Color32) -> f32 {
            let linear = |v: u8| {
                let s = v as f32 / 255.0;
                if s <= 0.04045 { s / 12.92 } else { ((s + 0.055) / 1.055).powf(2.4) }
            };
            0.2126 * linear(c.r()) + 0.7152 * linear(c.g()) + 0.0722 * linear(c.b())
        }
        let ctx = egui::Context::default();
        for choice in [crate::theme::Choice::Light, crate::theme::Choice::Dark] {
            crate::theme::apply(&ctx, choice);
            ctx.run_ui(Default::default(), |ui| {
                for fg in [ok_text(ui), warning_text(ui), error_text(ui)] {
                    for bg in [ui.visuals().panel_fill, ui.visuals().window_fill] {
                        let (a, b) = (luminance(fg), luminance(bg));
                        assert!((a.max(b) + 0.05) / (a.min(b) + 0.05) >= 4.5, "{choice:?}: {fg:?} on {bg:?}");
                    }
                }
            })
            .drop_without_applying_deltas();
        }
    }

    #[test]
    fn groups_digits() {
        assert_eq!(group(4_300_000), "4 300 000");
        assert_eq!(group(999), "999");
    }

    #[test]
    fn device_commands() {
        assert_eq!(command_of(&Action::UseCpu).unwrap().1["device"], "cpu");
        assert_eq!(command_of(&Action::Level(Level::Draft)).unwrap().0, "case.level");
        assert!(command_of(&Action::Run).is_none());
    }
}
