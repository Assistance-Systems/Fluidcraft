// SPDX-License-Identifier: AGPL-3.0-or-later
//! Before a run: the fidelity level (Draft / Standard / Final) with the time each one
//! promises, the device the run will really use, and a one-screen summary when anything
//! needs a look before the user commits to a long run.

use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::{Case, CaseIssue, RunKind};
use fluidcraft::preflight::{duration, level_of, takes_level, Estimate, GpuFit, Level};
use fluidcraft_api::cost::FvEstimate;
use fluidcraft_api::mesh::MeshStatus;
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

/// Where Studio keeps the speeds that runs on this computer have measured, in its storage.
const SPEEDS: &str = "run_speeds";

/// Go by the speeds measured in earlier sessions.
pub fn load_speeds(storage: Option<&dyn eframe::Storage>) {
    if let Some(t) = storage.and_then(|s| s.get_string(SPEEDS)) {
        fluidcraft_api::cost::use_speeds(&t);
    }
}

/// Keep the measured speeds for the next session.
pub fn store_speeds(storage: &mut dyn eframe::Storage) {
    storage.set_string(SPEEDS, fluidcraft_api::cost::speeds());
}

/// What a run of the case will cost: from the lattice's grid, or from the mesh of the
/// finite-volume solver.
pub enum Cost {
    Lattice(Estimate),
    Fv(FvEstimate),
}

impl Cost {
    /// Of the case as it is set up now. `mesh` is where the solver's mesh stands, as the tree's
    /// check in the background knows it: until then the cost of a finite-volume run is unknown.
    pub fn of(s: &Session, mesh: Option<&MeshStatus>) -> Option<Cost> {
        if s.case.solver.method.is_fv() {
            s.fv_estimate(Some(mesh?)).map(Cost::Fv)
        } else {
            s.estimate().map(Cost::Lattice)
        }
    }

    /// Of the case at each fidelity.
    pub fn of_levels(s: &Session, mesh: Option<&MeshStatus>) -> Vec<(Level, Option<Cost>)> {
        if s.case.solver.method.is_fv() {
            let mut costs = mesh.map(|m| s.fv_levels(Some(m))).unwrap_or_default();
            return Level::ALL.into_iter().map(|l| (l, costs.iter().position(|c| c.0 == l).map(|i| Cost::Fv(costs.swap_remove(i).1)))).collect();
        }
        let cost = |l: Level| {
            let mut c = s.case.clone();
            fluidcraft::preflight::set_level(&mut c, l).ok()?;
            let part = s.part.as_ref()?;
            let o = c.tunnel_opts();
            Some(Cost::Lattice(fluidcraft::preflight::estimate(&o, &c.stopping, part.size.map(|v| v * o.scale), c.gpu())))
        };
        Level::ALL.into_iter().map(|l| (l, cost(l))).collect()
    }

    /// "about 3 min on the GPU", or "2 to 8 min on the CPU" for a run that stops when its answer has
    /// settled; none for a finite-volume run in time before one has gone on this computer.
    pub fn time_text(&self) -> Option<String> {
        match self {
            Cost::Lattice(e) => Some(e.time_text()),
            Cost::Fv(e) => e.time_text(),
        }
    }

    /// The cells and the time in one line: "about 54 k cells, 1 to 2 min on the CPU". The cells
    /// of a lattice are in the hover text, as its level names them.
    pub fn line(&self) -> String {
        match self {
            Cost::Lattice(e) => e.time_text(),
            Cost::Fv(e) => [Some(e.cells_text()), e.time_text()].into_iter().flatten().collect::<Vec<_>>().join(", "),
        }
    }

    /// Where the numbers come from, on hover.
    pub fn tip(&self) -> String {
        match self {
            Cost::Lattice(e) => format!(
                "{} cells ({}{} × {} × {}), {:.1} GB, {} steps.\nSpeed {:.0} million cell updates per second{}.",
                group(e.cells),
                if e.levels > 1 { format!("of {} sizes, the coarsest ones ", e.levels) } else { String::new() },
                e.dims[0],
                e.dims[1],
                e.dims[2],
                e.memory as f64 / 1e9,
                e.steps.map_or("until stopped".into(), group),
                e.mlups,
                if e.measured { ", measured on this computer" } else { ", a rough figure until the first run here measures it" }
            ),
            Cost::Fv(e) => e.details(),
        }
    }

    /// Why the run does not use the graphics card you asked for.
    pub fn gpu_problem(&self) -> Option<String> {
        match self {
            Cost::Lattice(e) => e.gpu.problem(),
            Cost::Fv(e) => e.problem(),
        }
    }

    /// The run is long, or nothing says how long, or its answer is a rough one: worth a look first.
    fn wants_a_look(&self) -> bool {
        self.gpu_problem().is_some()
            || match self {
                Cost::Lattice(e) => e.under_resolved || e.seconds.is_none_or(|s| s > LONG),
                Cost::Fv(e) => e.seconds.is_some_and(|s| s > LONG),
            }
    }
}

/// A run longer than this (s) is shown with its cost before it starts.
const LONG: f64 = 600.0;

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

/// The level picker with what the level costs: "Fidelity [Draft] about 2 min on the GPU". A mesh
/// whose cells are given has no level: its cells and time show alone.
pub fn level_and_cost(ui: &mut egui::Ui, s: &Session, mesh: Option<&MeshStatus>, enabled: bool) -> Option<Action> {
    let out = level_picker(ui, s, mesh, enabled);
    if let Some(c) = Cost::of(s, mesh) {
        ui.label(RichText::new(c.line()).weak()).on_hover_text(c.tip());
    }
    out
}

/// "Fidelity [Draft]". Nothing for a case that has no level.
pub fn level_picker(ui: &mut egui::Ui, s: &Session, mesh: Option<&MeshStatus>, enabled: bool) -> Option<Action> {
    let mut out = None;
    if takes_level(&s.case) {
        let fv = s.case.solver.method.is_fv();
        // without a part there is no estimate, but the level still follows from the settings
        let current = level_of(&s.case);
        ui.label("Fidelity");
        ui.add_enabled_ui(enabled, |ui| {
            egui::ComboBox::from_id_salt("fidelity")
                .selected_text(RichText::new(current.map_or("Custom", |l| l.label())).strong())
                .width(96.0)
                .show_ui(ui, |ui| {
                    for (l, cost) in Cost::of_levels(s, mesh) {
                        let t = match &cost {
                            Some(c) => format!("{}  ·  {}", l.label(), c.line()),
                            None => l.label().into(),
                        };
                        if ui.selectable_label(current == Some(l), t).on_hover_text(level_tip(l, &s.case)).clicked() {
                            out = Some(Action::Level(l));
                        }
                    }
                    if current.is_none() {
                        ui.weak(if fv {
                            "Custom: the mesh has a cell size of your own. A fidelity takes FluidCraft's."
                        } else {
                            "Custom: you changed the grid or the run length."
                        });
                    }
                })
                .response
                .on_hover_text("How much accuracy to buy with run time. Draft gives a rough answer in minutes; pick Standard or Final once the set-up looks right.");
        });
    }
    out
}

/// What a level is for, and what it sets in `case`: its cells, and what its run goes on until.
fn level_tip(l: Level, case: &Case) -> String {
    let sets = if case.solver.method.is_fv() {
        let cells = match l {
            Level::Draft => "Cells twice the Standard size",
            Level::Standard if case.fluid_inside() => "A base size of a sixteenth of the fluid's hydraulic diameter",
            Level::Standard => "A base size of a fifth of the part's length",
            Level::Final => "Cells half the Standard size",
        };
        let until = case.headline_report().map(|r| {
            let within = l.settles_within();
            format!("when \"{}\" stays within {} %{}{} over 100 iterations, ", r.name, within * 100.0, case.share_of(&r.name), case.rest_within(&r.name, within))
        });
        match case.solver.method.run_kind() {
            RunKind::Steady => format!("{cells}. The run stops {}after {} iterations at most.", until.unwrap_or_default(), l.iterations()),
            _ => format!("{cells}. The run lasts {} flow-throughs.", l.flow_throughs()),
        }
    } else {
        format!("{} cells across the part, {} flow-throughs.", l.cells(), l.flow_throughs())
    };
    format!("{}.\n{sets}\n(STAR-CCM+: base size + stopping criteria; Fluent: mesh sizing + number of iterations or time steps)", capital(l.purpose()))
}

/// The device the run uses: what the case asks for unless the GPU cannot take it. While a
/// run goes, `running_on` is the device it really uses.
pub fn device_chip(ui: &mut egui::Ui, cost: Option<&Cost>, running_on: Option<(&str, bool)>) {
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
    match cost {
        Some(c) if c.gpu_problem().is_some() => {
            ui.label(RichText::new("GPU not used").color(warning_text(ui)).strong()).on_hover_text(c.gpu_problem().unwrap_or_default());
        }
        // Auto picks the device: say which, and why not the graphics card when the mesh is large enough for it
        Some(Cost::Fv(e)) => {
            let r = ui.weak(if e.on_gpu { "→ the GPU" } else { "→ the CPU" });
            r.on_hover_text(match &e.not_on_gpu {
                Some(why) => format!("{}.\nThis run stays on the CPU: {why}.", e.device),
                None => e.device.clone(),
            });
        }
        _ => {}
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

/// True when the summary should be shown before the run: something is yellow or red, or the run is
/// long.
pub fn needs_summary(issues: &[CaseIssue], cost: Option<&Cost>) -> bool {
    issues.iter().any(|i| i.severity != fluidcraft::case::Severity::Info || i.rule == OUT_OF_DATE) || cost.is_some_and(Cost::wants_a_look)
}

/// The summary window. Returns what the user picked.
pub fn summary(ctx: &egui::Context, open: &mut bool, s: &Session, mesh: Option<&MeshStatus>, issues: &[CaseIssue]) -> Option<Action> {
    let mut out = None;
    let mut keep = *open;
    let cost = Cost::of(s, mesh);
    egui::Window::new("Before you run").open(&mut keep).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
        ui.set_max_width(460.0);
        egui::Grid::new("preflight").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            if takes_level(&s.case) {
                ui.label("Fidelity");
                ui.label(match level_of(&s.case) {
                    Some(l) => format!("{}: {}", l.label(), l.purpose()),
                    None => "Custom".into(),
                });
                ui.end_row();
            }
            let Some(c) = &cost else { return };
            let (grid, memory, device) = match c {
                Cost::Lattice(e) => (("Grid", format!("{} cells, {} across the part", group(e.cells), e.cells_across)), e.memory, &e.device),
                Cost::Fv(e) => (("Mesh", capital(&e.cells_text())), e.memory, &e.device),
            };
            ui.label(grid.0);
            ui.label(grid.1);
            ui.end_row();
            ui.label("Memory");
            ui.label(format!("{:.1} GB", memory as f64 / 1e9));
            ui.end_row();
            ui.label("Runs on");
            ui.label(device);
            ui.end_row();
            ui.label("Time");
            ui.label(match c.time_text() {
                Some(t) => RichText::new(t).strong(),
                None => RichText::new("known once a run in time has gone on this computer").weak(),
            })
            .on_hover_text(c.tip());
            ui.end_row();
        });
        if let Some(Cost::Fv(e)) = &cost {
            // what else decides how long it takes, and why not on the graphics card
            if !e.sooner.is_empty() {
                let most = e.like.as_ref().and(e.seconds).map_or(String::new(), |t| format!("takes at most {}, and ", duration(t)));
                ui.weak(format!("It {most}stops sooner when {}.", e.sooner.join(", or when ")));
            }
            match (e.problem(), &e.not_on_gpu) {
                (Some(p), _) => {
                    ui.colored_label(warning_text(ui), p);
                }
                (None, Some(why)) => {
                    ui.weak(format!("On the CPU: {why}."));
                }
                _ => {}
            }
        }
        ui.add_space(6.0);
        if let Some(Cost::Lattice(e)) = &cost {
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
                    format!("The grid is coarse for this flow (Reynolds number {:.1e}): {} is switched on and the result is indicative.", e.reynolds, e.turbulence_model()),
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
            if takes_level(&s.case) {
                let now = level_of(&s.case);
                for (l, cost) in Cost::of_levels(s, mesh).into_iter().filter(|(l, _)| Some(*l) != now) {
                    let tip = [cost.map(|c| capital(&c.line())), Some(level_tip(l, &s.case))].into_iter().flatten().collect::<Vec<_>>().join(".\n");
                    if ui.button(format!("Switch to {}", l.label())).on_hover_text(tip).clicked() {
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

    /// An error that only the check before a run finds, such as a mesh too large for the memory, is not passed by.
    #[test]
    fn what_keeps_a_run_from_starting_is_shown_before_it() {
        let shown = |i: CaseIssue| needs_summary(&[i], None);
        let node = "meshes/Automated";
        assert!(shown(CaseIssue::error(node, "too large")) && shown(CaseIssue::warning(node, "large")));
        assert!(!shown(CaseIssue::info(node, "a tip")) && shown(CaseIssue::info(node, "an old mesh").rule(OUT_OF_DATE)));
    }

    /// What a fidelity does is told of the case at hand: what is made for a pressure drop or a temperature does not end by a
    /// drag.
    #[test]
    fn a_fidelity_says_what_the_run_goes_on_until() {
        let mut s = Session::default();
        let ok = |s: &mut Session, id: &str, p: Value| drop(fluidcraft_api::execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {e}")));
        ok(&mut s, "template.apply", json!({"inputs": {"template": "wind_tunnel", "speed": 5.0, "fluid": "Air"}}));
        s.case.tunnel.stl = "parts/chip.stl".into();
        let tip = level_tip(Level::Draft, &s.case);
        let drag = "Cells twice the Standard size. The run stops when \"Drag coefficient\" stays within 1 % and the rest of the force within ";
        assert!(tip.contains(drag) && tip.contains(" over 100 iterations, after 500 iterations at most."), "{tip}");
        ok(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15}}));
        let solid = json!({"name": "Chip", "shape": {"type": "part", "part": "chip"}, "material": "Copper", "heat_source": {"type": "total", "value": 10.0}});
        ok(&mut s, "solid.add", json!({ "solid": solid }));
        ok(&mut s, "report.add", json!({"report": fluidcraft::case::Report::highest_temperature("Chip")}));
        let tip = level_tip(Level::Final, &s.case);
        let warm = "\"Highest temperature of Chip\" stays within 0.2 % of its change from the start temperature over 100 iterations, after 2000 iterations at most.";
        assert!(tip.contains(warm), "{tip}");
        s.case.setup.regions.get_mut(0).unwrap().domain = fluidcraft_case::setup::Domain::inside();
        let tip = level_tip(Level::Standard, &s.case);
        assert!(tip.contains("A base size of a sixteenth of the fluid's hydraulic diameter. The run stops "), "{tip}");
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
