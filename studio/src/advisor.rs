// SPDX-License-Identifier: AGPL-3.0-or-later
//! The best-practice advisor window (Tools > Best practice…): where the case stands on the
//! validity ladder, and every piece of advice by category with why it matters, its source, a
//! fix button, and a way to accept a deliberate deviation with a reason. Everything goes
//! through the same commands an agent uses (`advice.accept`, `advice.revoke`, the fixes).

use crate::manage::Outcome;
use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::{CaseIssue, Severity};
use fluidcraft_advisor::{Category, Stage, Verdict};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

#[derive(Default)]
pub struct AdvisorWindow {
    pub open: bool,
    /// The advice whose deviation is being accepted (rule, node) and the reason typed so far.
    accepting: Option<(String, String, String)>,
    /// Show tips (info) as well as warnings.
    tips: bool,
}

pub fn stage_colour(s: Stage) -> Color32 {
    match s {
        Stage::NotRunnable => crate::preflight::ERR,
        Stage::AgainstBestPractice => crate::preflight::WARN,
        Stage::ReadyToRun => Color32::from_rgb(70, 120, 190),
        Stage::Valid | Stage::Verified => crate::preflight::OK,
    }
}

/// The ladder as a row of steps, the current one filled. Returns true when clicked.
pub fn ladder(ui: &mut egui::Ui, v: &Verdict) -> bool {
    let mut clicked = false;
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing.x = 3.0;
        for s in Stage::ALL {
            let reached = s <= v.stage;
            let c = if reached { stage_colour(v.stage) } else { ui.visuals().weak_text_color() };
            let (rect, r) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), egui::Sense::click());
            let p = ui.painter();
            if s == v.stage {
                p.circle_filled(rect.center(), 5.0, c);
            } else if reached {
                p.circle_filled(rect.center(), 3.5, c);
            } else {
                p.circle_stroke(rect.center(), 3.5, egui::Stroke::new(1.0, c));
            }
            clicked |= r.on_hover_text(format!("{}: {}", s.label(), s.meaning())).clicked();
        }
        ui.add_space(4.0);
        let r = ui
            .add(egui::Label::new(RichText::new(&v.label).color(stage_colour(v.stage)).strong()).sense(egui::Sense::click()))
            .on_hover_text(format!("{}.\nNext: {}\n\nClick for the best-practice advisor.", capital(&v.meaning), v.next));
        clicked |= r.clicked();
    });
    clicked
}

fn capital(s: &str) -> String {
    let mut c = s.chars();
    c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
}

impl AdvisorWindow {
    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session, statuses: &crate::meshstatus::MeshStatuses) -> Outcome {
        let mut out = Outcome::default();
        if !self.open {
            return out;
        }
        let (issues, facts) = statuses.advice(s);
        let verdict = fluidcraft_advisor::verdict(&issues, facts.run.as_ref(), &facts.study);
        let mut act: Option<(String, Value)> = None;
        let mut open = self.open;
        egui::Window::new("Best practice").open(&mut open).default_pos([160.0, 140.0]).default_size([560.0, 520.0]).min_height(480.0).show(ctx, |ui| {
            ui.label("FluidCraft checks the whole case against published CFD guidelines and helps you to a valid simulation. Advice never blocks a run; accept a deliberate deviation with your reason, and it is kept with the case.");
            ui.add_space(4.0);
            egui::Frame::group(ui.style()).show(ui, |ui| {
                ui.set_width(ui.available_width());
                ladder(ui, &verdict);
                ui.label(capital(&verdict.meaning));
                ui.label(RichText::new(format!("Next: {}", verdict.next)).strong());
                if facts.run.is_none() && s.run.is_some() {
                    ui.weak("The last run was made before the setup changed, so its checks are left out.");
                }
            });
            // Start with the one thing that matters most, in plain words; the detail comes below.
            if let Some(i) = fluidcraft_advisor::main_problem(&issues) {
                egui::Frame::group(ui.style()).show(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.label(RichText::new("Start here").strong());
                    let text = fluidcraft_advisor::plain_for(i).map(str::to_string).unwrap_or_else(|| capital(&i.message));
                    ui.label(text);
                    if let Some(f) = &i.fix {
                        if ui.button(&f.label).on_hover_text(format!("command {}", f.command)).clicked() {
                            act = Some((f.command.clone(), f.params.clone()));
                        }
                    }
                    ui.weak("Expand the group for the technical detail, the reason and the source.");
                });
            } else {
                ui.weak("Nothing to fix for now.");
            }
            ui.checkbox(&mut self.tips, "Show tips too");
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                for st in &verdict.categories {
                    let mine: Vec<&CaseIssue> =
                        issues.iter().filter(|i| fluidcraft_advisor::category_of(i) == st.category && (self.tips || i.severity != Severity::Info || fluidcraft_advisor::is_accepted(i))).collect();
                    let mut head = st.category.label().to_string();
                    if st.open > 0 {
                        head += &format!("  ({} open)", st.open);
                    }
                    if st.accepted > 0 {
                        head += &format!("  ({} accepted)", st.accepted);
                    }
                    let colour = match st.worst {
                        Some(Severity::Error) => crate::preflight::ERR,
                        Some(Severity::Warning) => crate::preflight::WARN,
                        _ => crate::preflight::OK,
                    };
                    egui::CollapsingHeader::new(RichText::new(head).color(colour)).id_salt(st.category).default_open(st.open > 0).show(ui, |ui| {
                        ui.weak(fluidcraft_advisor::category_intro(st.category));
                        if mine.is_empty() {
                            ui.weak(if st.category == Category::Verification { "Checked after a run." } else { "Nothing to report." });
                        }
                        for i in mine {
                            self.item(ui, i, &mut act);
                        }
                    });
                }
            });
        });
        self.open = open;
        if let Some((id, p)) = act {
            match execute(s, &id, p) {
                Ok(_) => {
                    out.log.push((false, format!("{id} done")));
                    out.case_changed = true;
                }
                Err(e) => out.log.push((true, format!("{id}: {}", e.message))),
            }
        }
        out
    }

    fn item(&mut self, ui: &mut egui::Ui, i: &CaseIssue, act: &mut Option<(String, Value)>) {
        let accepted = fluidcraft_advisor::is_accepted(i);
        let c = match i.severity {
            Severity::Error => crate::preflight::ERR,
            Severity::Warning => crate::preflight::WARN,
            Severity::Info => ui.visuals().text_color(),
        };
        let rule = fluidcraft_advisor::rule(&i.rule);
        egui::Frame::NONE.inner_margin(egui::Margin::symmetric(0, 3)).show(ui, |ui| {
            let plain = fluidcraft_advisor::plain_for(i);
            if let Some(p) = plain {
                // The plain sentence first; the technical text is one click away.
                ui.horizontal_wrapped(|ui| {
                    ui.colored_label(c, p);
                });
                egui::CollapsingHeader::new(RichText::new("Technical detail").weak()).id_salt((&i.rule, &i.node.0)).show(ui, |ui| {
                    ui.label(capital(&i.message));
                    if let Some(h) = &i.hint {
                        ui.weak(capital(h));
                    }
                });
            } else {
                ui.horizontal_wrapped(|ui| {
                    ui.colored_label(c, capital(&i.message));
                });
                if let Some(h) = &i.hint {
                    ui.weak(capital(h));
                }
            }
            ui.horizontal_wrapped(|ui| {
                if let Some(r) = rule {
                    ui.weak(format!("at {}", i.node)).on_hover_text(format!("{}\n\nWhy: {}\n\nSource: {}", r.title, r.why, r.source));
                    ui.label(RichText::new("Why?").underline()).on_hover_text(format!("{}\n\nSource: {}", r.why, r.source));
                }
                if let Some(f) = &i.fix {
                    if ui.button(&f.label).on_hover_text(format!("command {}", f.command)).clicked() {
                        *act = Some((f.command.clone(), f.params.clone()));
                    }
                }
                if accepted {
                    if ui.button("Take back").on_hover_text("Show this advice as a warning again (advice.revoke)").clicked() {
                        *act = Some(("advice.revoke".into(), json!({"rule": i.rule, "node": i.node.0})));
                    }
                } else if rule.is_some() && i.severity == Severity::Warning {
                    let me = self.accepting.as_ref().is_some_and(|(r, n, _)| *r == i.rule && *n == i.node.0);
                    if !me && ui.button("Accept deviation…").on_hover_text("You deviate on purpose: give the reason, and it is kept with the case and shown in reports").clicked() {
                        self.accepting = Some((i.rule.clone(), i.node.0.clone(), String::new()));
                    }
                }
            });
            let mut cancel = false;
            if let Some((r, n, reason)) = self.accepting.as_mut().filter(|(r, n, _)| *r == i.rule && *n == i.node.0) {
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(reason).hint_text("why this is fine for this case").desired_width(300.0));
                    if ui.add_enabled(!reason.trim().is_empty(), egui::Button::new("Accept")).clicked() {
                        *act = Some(("advice.accept".into(), json!({"rule": r, "node": n, "reason": reason})));
                    }
                    cancel = ui.button("Cancel").clicked();
                });
            }
            if cancel {
                self.accepting = None;
            }
        });
        if matches!(act, Some((id, _)) if id == "advice.accept") {
            self.accepting = None;
        }
    }
}
