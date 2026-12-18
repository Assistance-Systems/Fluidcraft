// SPDX-License-Identifier: AGPL-3.0-or-later
//! Two small windows over the command layer: the job queue (runs that go on after Studio is
//! closed: `job.submit/list/cancel`) and named versions of the case (`version.save/list/
//! diff/restore/delete`). They drive the same commands an agent uses.

#![allow(clippy::collapsible_match)]

use eframe::egui::{self, RichText};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// What a window did: lines for the output window (error?, text), and whether the case
/// changed (so Studio refreshes and does not make a second undo point).
#[derive(Default)]
pub struct Outcome {
    pub log: Vec<(bool, String)>,
    pub case_changed: bool,
}

fn run(s: &mut Session, id: &str, p: Value, out: &mut Outcome) -> Option<Value> {
    match execute(s, id, p) {
        Ok(o) => Some(o.json),
        Err(e) => {
            out.log.push((true, format!("{id}: {}", e.message)));
            None
        }
    }
}

/// How long ago a time (ms since 1970) was: "40 s ago", "12 min ago", "3.5 h ago".
pub(crate) fn ago(ms: u64) -> String {
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(ms);
    let s = now.saturating_sub(ms) / 1000;
    match s {
        0..=59 => format!("{s} s ago"),
        60..=5399 => format!("{} min ago", s / 60),
        _ => format!("{:.1} h ago", s as f64 / 3600.0),
    }
}

// ------------------------------------------------------------------------------- jobs

#[derive(Default)]
pub struct JobsWindow {
    pub open: bool,
    name: String,
    list: Option<Value>,
    last: Option<std::time::Instant>,
    /// The job whose log is shown in its own window: its id and name.
    log_of: Option<(String, String)>,
    log_lines: Vec<String>,
}

/// What a click on a job's row asked for.
enum Row {
    Cancel(String),
    ShowLog(String, String),
    Again(String),
    Move(String, usize),
}

/// The thread count of a job as the row shows it.
fn threads_text(job: &Value) -> String {
    job["threads"].as_u64().map_or_else(|| "auto".to_string(), |t| t.to_string())
}

impl JobsWindow {
    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session) -> Outcome {
        let mut out = Outcome::default();
        if !self.open {
            return out;
        }
        // the queue changes on its own: read it every two seconds while the window is open
        if self.last.is_none_or(|t| t.elapsed().as_secs_f64() > 2.0) {
            self.list = run(s, "job.list", json!({}), &mut out);
            if let Some((id, _)) = &self.log_of {
                if let Some(r) = run(s, "job.log", json!({ "id": id, "lines": 1000 }), &mut out) {
                    self.log_lines = r["lines"].as_array().into_iter().flatten().filter_map(|l| l.as_str().map(str::to_string)).collect();
                }
            }
            self.last = Some(std::time::Instant::now());
        }
        ctx.request_repaint_after(std::time::Duration::from_secs(2));
        let mut submit = false;
        let mut act: Option<Row> = None;
        let mut open = self.open;
        crate::modal::window(ctx, "Jobs").open(&mut open).default_size([760.0, 320.0]).show(ctx, |ui| {
            ui.label("Runs in the background: they go on when Studio is closed, one after the other. (STAR-CCM+: batch run; Fluent: batch mode / queue)");
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut self.name).hint_text("name (default: the case file's name)").desired_width(240.0));
                // a finite-volume case on an imported mesh needs no part
                let missing = s.missing_for_run();
                submit = ui
                    .add_enabled(missing.is_none(), egui::Button::new("Run this case in the background"))
                    .on_hover_text("Queues a copy of the case as it is now (job.submit)")
                    .on_disabled_hover_text(missing.unwrap_or_default())
                    .clicked();
            });
            ui.separator();
            let jobs = self.list.as_ref().and_then(|l| l["jobs"].as_array().cloned()).unwrap_or_default();
            if jobs.is_empty() {
                ui.weak("No jobs yet.");
                return;
            }
            egui::ScrollArea::vertical().show(ui, |ui| {
                egui::Grid::new("jobs").num_columns(6).striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                    for h in ["Job", "State", "Progress", "Threads", "Started", ""] {
                        ui.strong(h);
                    }
                    ui.end_row();
                    let queued = jobs.iter().filter(|j| j["position"].is_u64()).count();
                    for j in jobs.iter().rev() {
                        let job = &j["job"];
                        let state = job["state"].as_str().unwrap_or("");
                        ui.label(job["name"].as_str().unwrap_or(""))
                            .on_hover_text(job["run_dir"].as_str().map(|d| format!("results in {d}")).unwrap_or_else(|| "not started yet".into()));
                        let c = match state {
                            "failed" => crate::preflight::ERR,
                            "running" | "finished" => crate::preflight::OK,
                            _ => ui.visuals().text_color(),
                        };
                        let r = ui.colored_label(c, state);
                        if let Some(why) = job["reason"].as_str() {
                            r.on_hover_text(why);
                        }
                        ui.label(match &j["progress"] {
                            Value::Null => String::new(),
                            p => format!("step {}, t = {:.3} s", p["steps"].as_u64().unwrap_or(0), p["time_s"].as_f64().unwrap_or(0.0)),
                        });
                        let place = j["position"].as_u64().map(|p| p as usize);
                        ui.label(threads_text(job)).on_hover_text("The CPU threads the job was submitted with; auto: the case's own value, else all the cores less one");
                        ui.label(match (job["started_ms"].as_u64(), place) {
                            (Some(t), _) => ago(t),
                            (None, Some(p)) => format!("queued, #{p}"),
                            (None, None) => String::new(),
                        });
                        let id = job["id"].as_str().unwrap_or("").to_string();
                        let name = job["name"].as_str().unwrap_or("").to_string();
                        ui.horizontal(|ui| {
                            if matches!(state, "queued" | "running") && ui.small_button("Cancel").clicked() {
                                act = Some(Row::Cancel(id.clone()));
                            }
                            if ui.small_button("Show log").on_hover_text("The job's output: notes, the iteration table and how it ended").clicked() {
                                act = Some(Row::ShowLog(id.clone(), name.clone()));
                            }
                            if ui.small_button("Run again").on_hover_text("The same case and settings as a new job at the end of the queue").clicked() {
                                act = Some(Row::Again(id.clone()));
                            }
                            if let Some(p) = place {
                                if ui.add_enabled(p > 1, egui::Button::new("Earlier").small()).on_hover_text("One place nearer the front of the queue").clicked() {
                                    act = Some(Row::Move(id.clone(), p - 1));
                                }
                                if ui.add_enabled(p < queued, egui::Button::new("Later").small()).on_hover_text("One place further back in the queue").clicked() {
                                    act = Some(Row::Move(id.clone(), p + 1));
                                }
                            }
                            if let Some(d) = job["run_dir"].as_str() {
                                if ui.small_button("Open folder").on_hover_text("Results: forces, saved states, the case as run").clicked() {
                                    crate::app::open_in_browser(std::path::Path::new(d));
                                }
                            }
                        });
                        ui.end_row();
                    }
                });
            });
        });
        self.open = open;
        if submit {
            let name = (!self.name.trim().is_empty()).then(|| self.name.trim().to_string());
            if let Some(r) = run(s, "job.submit", json!({ "name": name }), &mut out) {
                out.log.push((false, format!("job \"{}\" queued ({} ahead)", r["job"]["name"].as_str().unwrap_or(""), r["ahead_in_queue"])));
                self.name.clear();
                self.last = None;
            }
        }
        match act {
            Some(Row::Cancel(id)) => {
                if run(s, "job.cancel", json!({ "id": id }), &mut out).is_some() {
                    out.log.push((false, "job cancelled".into()));
                    self.last = None;
                }
            }
            Some(Row::ShowLog(id, name)) => {
                self.log_of = Some((id, name));
                self.log_lines.clear();
                self.last = None;
            }
            Some(Row::Again(id)) => {
                if let Some(r) = run(s, "job.rerun", json!({ "id": id }), &mut out) {
                    out.log.push((false, format!("job \"{}\" queued again ({} ahead)", r["job"]["name"].as_str().unwrap_or(""), r["ahead_in_queue"])));
                    self.last = None;
                }
            }
            Some(Row::Move(id, position)) => {
                run(s, "job.move", json!({ "id": id, "position": position }), &mut out);
                self.last = None;
            }
            None => {}
        }
        self.log_window(ctx);
        out
    }

    /// The window of one job's output.
    fn log_window(&mut self, ctx: &egui::Context) {
        let Some((_, name)) = &self.log_of else { return };
        let mut open = true;
        crate::modal::window(ctx, format!("Job log: {name}")).open(&mut open).default_size([640.0, 360.0]).show(ctx, |ui| {
            if self.log_lines.is_empty() {
                ui.weak("No output yet: the job is waiting in the queue, or it was submitted before jobs kept a log.");
            } else if ui.button("Copy").clicked() {
                ui.ctx().copy_text(self.log_lines.join("\n"));
            }
            egui::ScrollArea::both().stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
                for l in &self.log_lines {
                    ui.label(RichText::new(l).monospace());
                }
            });
        });
        if !open {
            self.log_of = None;
        }
    }
}

// ------------------------------------------------------------------------------- versions

#[derive(Default)]
pub struct VersionsWindow {
    pub open: bool,
    name: String,
    note: String,
    /// The last comparison: (title, lines).
    diff: Option<(String, Vec<String>)>,
}

impl VersionsWindow {
    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session) -> Outcome {
        let mut out = Outcome::default();
        if !self.open {
            return out;
        }
        let list = run(s, "version.list", json!({}), &mut out).unwrap_or_default();
        enum Do {
            Save,
            Diff(String),
            Restore(String),
            Delete(String),
            SinceSaved,
        }
        let mut act = None;
        let mut open = self.open;
        crate::modal::window(ctx, "Versions").open(&mut open).default_size([520.0, 380.0]).show(ctx, |ui| {
            ui.label("Keep the case as it is now under a name, compare it later and go back to it. Versions are stored next to the case file when you save.");
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut self.name).hint_text("name, e.g. before finer mesh").desired_width(180.0));
                ui.add(egui::TextEdit::singleline(&mut self.note).hint_text("note (optional)").desired_width(180.0));
                if ui.add_enabled(!self.name.trim().is_empty(), egui::Button::new("Save version")).clicked() {
                    act = Some(Do::Save);
                }
            });
            if list["unsaved_changes"] == true && ui.button("What changed since the last save?").clicked() {
                act = Some(Do::SinceSaved);
            }
            ui.separator();
            let versions = list["versions"].as_array().cloned().unwrap_or_default();
            if versions.is_empty() {
                ui.weak("No versions yet.");
            }
            egui::Grid::new("versions").num_columns(4).striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                for v in versions.iter().rev() {
                    let name = v["name"].as_str().unwrap_or("").to_string();
                    ui.strong(&name).on_hover_text(v["note"].as_str().unwrap_or(""));
                    ui.label(v["at_ms"].as_u64().map(ago).unwrap_or_default());
                    let n = v["differences_from_current"].as_u64().unwrap_or(0);
                    ui.label(if n == 0 { "same as now".to_string() } else { format!("{n} differences") });
                    ui.horizontal(|ui| {
                        if ui.add_enabled(n > 0, egui::Button::new("Compare").small()).clicked() {
                            act = Some(Do::Diff(name.clone()));
                        }
                        if ui.add_enabled(n > 0, egui::Button::new("Restore").small()).on_hover_text("Undo brings the current case back").clicked() {
                            act = Some(Do::Restore(name.clone()));
                        }
                        if ui.small_button("Delete").clicked() {
                            act = Some(Do::Delete(name.clone()));
                        }
                    });
                    ui.end_row();
                }
            });
            if let Some((title, lines)) = &self.diff {
                ui.separator();
                ui.strong(title);
                egui::ScrollArea::vertical().max_height(160.0).show(ui, |ui| {
                    if lines.is_empty() {
                        ui.weak("No differences.");
                    }
                    for l in lines {
                        ui.label(RichText::new(l).monospace());
                    }
                });
            }
        });
        self.open = open;
        let lines = |r: &Value| r["summary"].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(str::to_string)).collect::<Vec<_>>();
        match act {
            Some(Do::Save) => {
                if run(s, "version.save", json!({"name": self.name.trim(), "note": self.note.trim()}), &mut out).is_some() {
                    out.log.push((false, format!("saved version \"{}\"", self.name.trim())));
                    self.name.clear();
                    self.note.clear();
                }
            }
            Some(Do::Diff(n)) => {
                if let Some(r) = run(s, "version.diff", json!({"from": n, "to": "current"}), &mut out) {
                    self.diff = Some((format!("From \"{n}\" to now"), lines(&r)));
                }
            }
            Some(Do::SinceSaved) => {
                if let Some(r) = run(s, "version.diff", json!({"from": "saved", "to": "current"}), &mut out) {
                    self.diff = Some(("Since the last save".into(), lines(&r)));
                }
            }
            Some(Do::Restore(n)) => {
                if run(s, "version.restore", json!({ "name": n }), &mut out).is_some() {
                    out.log.push((false, format!("restored version \"{n}\"{}", crate::undo::hint(s))));
                    out.case_changed = true;
                    self.diff = None;
                }
            }
            Some(Do::Delete(n)) => {
                if run(s, "version.delete", json!({ "name": n }), &mut out).is_some() {
                    out.log.push((false, format!("deleted version \"{n}\"")));
                }
            }
            None => {}
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_jobs_threads_show_as_a_number_or_auto() {
        assert_eq!(threads_text(&json!({"threads": 4})), "4");
        assert_eq!(threads_text(&json!({})), "auto");
    }
}
