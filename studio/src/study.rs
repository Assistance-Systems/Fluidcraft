// SPDX-License-Identifier: AGPL-3.0-or-later
//! The parameter-study window: vary inputs from a table, run every variant, read the
//! envelope. No scripting: it drives the same `study.*` commands an agent uses.

use eframe::egui::{self, Color32, RichText};
use fluidcraft_api::{execute, Session};
use serde_json::{json, Value};

/// One row of the parameter table.
#[derive(PartialEq)]
struct Row {
    /// What it varies: one of [`fluidcraft_api::study::KEYS`], or a part's value as
    /// `Part/value`.
    key: String,
    values: String,
}

impl Row {
    /// The first row of a table: the inlet speed, from 80 % to 120 % of the case's (the same
    /// spread a part's value gets), so the table starts around the case instead of at numbers
    /// that have nothing to do with it.
    fn speed_row(speed: f64) -> Row {
        Row { key: "speed".into(), values: if speed > 0.0 { format!("{}, {}, {}", short(0.8 * speed), short(speed), short(1.2 * speed)) } else { "5, 10, 20".into() } }
    }
}

/// Every input a study of `case` can vary, as (key, label): the case's settings, then each
/// value of each part.
fn inputs(case: &fluidcraft::case::Case) -> Vec<(String, String)> {
    let with_unit = |label: String, unit: &str| if unit.is_empty() { label } else { format!("{label} [{unit}]") };
    let mut v: Vec<(String, String)> = fluidcraft_api::study::KEYS.iter().map(|(k, label, unit)| (k.to_string(), with_unit(label.to_string(), unit))).collect();
    for p in &case.tunnel.parts {
        for (var, _) in p.variables() {
            let key = format!("{}/{var}", p.name);
            v.push((key.clone(), with_unit(key, fluidcraft::parts::unit(&var))));
        }
    }
    v
}

/// A number for a values list: at most six decimals, no trailing zeros.
fn short(x: f64) -> String {
    let r = (x * 1e6).round() / 1e6;
    if r == 0.0 {
        "0".into()
    } else {
        r.to_string()
    }
}

pub struct StudyWindow {
    pub open: bool,
    rows: Vec<Row>,
    /// The speed (m/s) the first row was made from while it is untouched: it follows the case's
    /// speed until you change it.
    seed: f64,
    one_at_a_time: bool,
    /// The last plan (study.plan) or the reason it failed, for the current table.
    plan: Result<Value, String>,
    planned_for: String,
    /// Uncertainty estimates of a finished grid study.
    uncertainty: Option<Result<Value, String>>,
}

impl Default for StudyWindow {
    fn default() -> Self {
        StudyWindow {
            open: false,
            rows: vec![Row::speed_row(10.0)],
            seed: 10.0,
            one_at_a_time: false,
            plan: Err(String::new()),
            planned_for: String::new(),
            uncertainty: None,
        }
    }
}

/// Values typed as "10, 20, 30" or as a range "10..30 / 5" (5 values from 10 to 30).
pub fn parse_values(s: &str) -> Result<Value, String> {
    let s = s.trim();
    if let Some((range, count)) = s.split_once('/') {
        let (a, b) = range.split_once("..").ok_or("write a range as from..to / count, e.g. 10..30 / 5")?;
        let num = |x: &str| x.trim().replace(',', ".").parse::<f64>().map_err(|_| format!("`{}` is not a number", x.trim()));
        let n: usize = count.trim().parse().map_err(|_| format!("`{}` is not a whole number of values", count.trim()))?;
        return Ok(json!({"from": num(a)?, "to": num(b)?, "count": n}));
    }
    let v: Result<Vec<f64>, String> =
        s.split([',', ';', ' ']).filter(|x| !x.trim().is_empty()).map(|x| x.trim().parse::<f64>().map_err(|_| format!("`{}` is not a number", x.trim()))).collect();
    let v = v?;
    if v.is_empty() {
        return Err("type one or more values, e.g. 5, 10, 20".into());
    }
    Ok(json!(v))
}

impl StudyWindow {
    fn params(&self) -> Result<Value, String> {
        let rows: Result<Vec<Value>, String> = self.rows.iter().map(|r| Ok(json!({"key": r.key, "values": parse_values(&r.values).map_err(|e| format!("{}: {e}", r.key))?}))).collect();
        Ok(json!({"parameters": rows?, "design": if self.one_at_a_time { "one_at_a_time" } else { "full" }}))
    }

    /// Open the window with `target` (`Part/value`) as an input, its values around the part's
    /// value now. The untouched first row (the inlet speed) gives way to it.
    pub fn add_input(&mut self, target: &str, case: &fluidcraft::case::Case) {
        self.open = true;
        if self.rows.iter().any(|r| r.key == target) {
            return;
        }
        if self.rows.len() == 1 && self.rows[0] == Row::speed_row(self.seed) {
            self.rows.clear();
        }
        let now = target.split_once('/').and_then(|(part, var)| {
            let p = case.tunnel.parts.iter().find(|p| p.name == part)?;
            p.variables().into_iter().find(|(k, _)| k == var).and_then(|(_, v)| v.trim().parse::<f64>().ok())
        });
        let values = match now {
            Some(v) if v != 0.0 => format!("{}, {}, {}", short(0.8 * v), short(v), short(1.2 * v)),
            Some(_) if target.contains("/rotate.") => "-5, 0, 5".into(),
            _ => String::new(),
        };
        self.rows.push(Row { key: target.to_string(), values });
    }

    /// Draw the window. Returns log lines (ok, text) for the output panel and, when the user
    /// asked for the study page, the file written.
    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session) -> Vec<(bool, String)> {
        let mut log = vec![];
        if !self.open {
            return log;
        }
        // the untouched first row follows the case's speed
        let speed = s.case.tunnel.speed;
        if speed != self.seed {
            if self.rows.len() == 1 && self.rows[0] == Row::speed_row(self.seed) {
                self.rows[0] = Row::speed_row(speed);
            }
            self.seed = speed;
        }
        let mut open = self.open;
        crate::modal::window(ctx, "Parameter study").open(&mut open).default_width(640.0).show(ctx, |ui| {
            ui.label("Vary inputs of the case and run every variant on a copy of it. The case itself is not changed.");
            ui.label(RichText::new("Values: a list (5, 10, 20) or a range (10..30 / 5 gives 5 values). Inputs: the case's speed, fluid, grid and run length, and any value of a part (sizes, design parameters, position). STAR-CCM+: Design Manager.").weak());
            ui.add_space(4.0);
            let inputs = inputs(&s.case);
            let mut remove = None;
            egui::Grid::new("study_params").num_columns(4).striped(true).show(ui, |ui| {
                ui.strong("Input");
                ui.strong("Values");
                ui.strong("");
                ui.end_row();
                for (i, r) in self.rows.iter_mut().enumerate() {
                    let shown = inputs.iter().find(|(k, _)| *k == r.key).map_or(r.key.as_str(), |(_, label)| label.as_str()).to_string();
                    egui::ComboBox::from_id_salt(("study_key", i)).selected_text(shown).width(200.0).show_ui(ui, |ui| {
                        for (k, label) in &inputs {
                            ui.selectable_value(&mut r.key, k.clone(), label);
                        }
                    });
                    ui.add_sized([220.0, 20.0], egui::TextEdit::singleline(&mut r.values).hint_text("5, 10, 20  or  10..30 / 5"));
                    match parse_values(&r.values) {
                        Ok(v) => ui.label(RichText::new(v.as_array().map_or_else(|| format!("{} values", v["count"]), |a| format!("{} values", a.len()))).weak()),
                        Err(e) => ui.label(RichText::new(e).color(Color32::from_rgb(200, 60, 40))),
                    };
                    if ui.small_button("Remove").on_hover_text("Remove this input").clicked() {
                        remove = Some(i);
                    }
                    ui.end_row();
                }
            });
            if let Some(i) = remove {
                self.rows.remove(i);
            }
            ui.horizontal(|ui| {
                if ui.button("+ Add input").clicked() {
                    let key = inputs.iter().map(|(k, _)| k).find(|k| !self.rows.iter().any(|r| &r.key == *k)).cloned().unwrap_or_else(|| "speed".into());
                    self.rows.push(Row { key, values: String::new() });
                }
                ui.separator();
                ui.radio_value(&mut self.one_at_a_time, false, "Every combination").on_hover_text("A full matrix: every value of every input with every other (load-case matrix).");
                ui.radio_value(&mut self.one_at_a_time, true, "One input at a time")
                    .on_hover_text("A base case (middle values), then each input through its values with the others at base. Few runs; shows each input's effect alone.");
            });

            // plan whenever the table or the parts change (a part value needs its part)
            let params = self.params();
            let key = format!("{params:?}|{:?}", s.case.tunnel.parts);
            if key != self.planned_for {
                self.planned_for = key;
                self.plan = params.clone().and_then(|p| execute(s, "study.plan", p).map(|o| o.json).map_err(|e| e.message));
            }
            match &self.plan {
                Ok(p) => {
                    // a finite-volume study has no lattice to size (its cells are in the mesh plan)
                    let mem = p["largest_memory_gb"].as_f64().map(|m| format!(" · largest grid needs {m:.2} GB")).unwrap_or_default();
                    let bad = p["invalid"].as_u64().unwrap_or(0);
                    ui.label(format!(
                        "{} variants{}{}",
                        p["count"],
                        mem,
                        if bad > 0 { format!(" · {bad} variants cannot run") } else { String::new() }
                    ));
                }
                Err(e) if !e.is_empty() => {
                    ui.colored_label(Color32::from_rgb(200, 60, 40), e);
                }
                _ => {}
            }

            let running = s.study.as_ref().is_some_and(|h| h.running());
            ui.horizontal(|ui| {
                let can = self.plan.is_ok() && !running && s.part.is_some() && !s.running();
                let start = ui.add_enabled(can, egui::Button::new("Run study")).on_disabled_hover_text(if s.part.is_none() {
                    "Import a part first"
                } else {
                    "Stop the running simulation or study first"
                });
                if start.clicked() {
                    match params.clone().and_then(|p| execute(s, "study.start", p).map_err(|e| e.message)) {
                        Ok(_) => {
                            self.uncertainty = None;
                            log.push((true, "parameter study started".into()));
                        }
                        Err(e) => log.push((false, format!("study: {e}"))),
                    }
                }
                if ui.add_enabled(running, egui::Button::new("Stop")).clicked() {
                    if let Some(h) = &s.study {
                        h.stop();
                    }
                }
                let has = s.study.is_some();
                if ui.add_enabled(has, egui::Button::new("Write study report…")).clicked() {
                    if let Some(path) = rfd::FileDialog::new().add_filter("HTML", &["html"]).set_file_name("study.html").save_file() {
                        match execute(s, "study.report", json!({"path": path})) {
                            Ok(_) => {
                                log.push((true, format!("wrote {}", path.display())));
                                crate::app::open_in_browser(&path);
                            }
                            Err(e) => log.push((false, format!("study report: {}", e.message))),
                        }
                    }
                }
            });

            if s.study.is_none() {
                return;
            }
            let st = execute(s, "study.status", json!({})).map(|o| o.json).unwrap_or(Value::Null);
            let (done, count) = (st["done"].as_u64().unwrap_or(0), st["count"].as_u64().unwrap_or(1).max(1));
            ui.separator();
            ui.horizontal(|ui| {
                ui.add(egui::ProgressBar::new(done as f32 / count as f32).desired_width(260.0).text(format!("{done} / {count}")));
                if let Some(v) = st["running_variant"].as_str() {
                    ui.label(format!("running {v}"));
                } else {
                    ui.label(st["state"].as_str().unwrap_or(""));
                }
            });
            if running {
                ctx.request_repaint_after(std::time::Duration::from_millis(500));
            }
            let env = &st["envelope"];
            if let Some(g) = env["governing"].as_str() {
                ui.label(RichText::new(format!("Governing variant: {g} (worst for the most goals)")).strong());
            }
            let goals: Vec<String> = env["goals"].as_array().map(|a| a.iter().filter_map(|g| g["goal"].as_str().map(String::from)).collect()).unwrap_or_default();
            let worst = |goal: &str, id: &str| env["goals"].as_array().is_some_and(|a| a.iter().any(|g| g["goal"] == goal && g["worst_variant"] == id));
            let h = s.study.as_ref().unwrap();
            let labels: Vec<String> = h.progress(|p| p.spec.parameters.iter().map(|x| x.label().to_string()).collect());
            let variants = h.progress(|p| p.variants.clone());
            let grid_only = labels.len() == 1 && h.progress(|p| p.spec.parameters[0].key == "cells");
            let outcomes = st["outcomes"].as_array().cloned().unwrap_or_default();
            egui::ScrollArea::both().max_height(260.0).show(ui, |ui| {
                egui::Grid::new("study_results").striped(true).show(ui, |ui| {
                    ui.strong("Variant");
                    for l in &labels {
                        ui.strong(l);
                    }
                    for g in &goals {
                        ui.strong(g);
                    }
                    ui.strong("Status");
                    ui.strong("Stored run").on_hover_text("The run folder (<output>/runs/NNN) the variant's numbers were read from");
                    ui.end_row();
                    for v in &variants {
                        let o = outcomes.iter().find(|o| o["id"] == v.id.as_str());
                        let gov = env["governing"] == v.id.as_str();
                        ui.label(if gov { RichText::new(&v.id).strong().color(Color32::from_rgb(200, 60, 40)) } else { RichText::new(&v.id) });
                        for x in &v.values {
                            ui.label(fluidcraft_report::html::num(*x));
                        }
                        for g in &goals {
                            let t = o.and_then(|o| o["goals"][g].as_f64()).map(fluidcraft_report::html::num).unwrap_or_else(|| "–".into());
                            ui.label(if worst(g, &v.id) { RichText::new(t).strong() } else { RichText::new(t) });
                        }
                        let state = o.and_then(|o| o["state"].as_str()).unwrap_or("queued");
                        match o.and_then(|o| o["error"].as_str()) {
                            Some(e) => {
                                ui.label(RichText::new(format!("{state} (why?)")).color(Color32::from_rgb(200, 60, 40))).on_hover_text(e);
                            }
                            None => {
                                ui.label(state);
                            }
                        }
                        ui.label(o.and_then(|o| o["run"].as_u64()).map_or("–".into(), |n| format!("{n:03}")));
                        ui.end_row();
                    }
                });
            });
            // a finished grid family: offer the uncertainty
            if grid_only && !running && done >= 3 {
                if self.uncertainty.is_none() {
                    self.uncertainty = Some(execute(s, "uncertainty.estimate", json!({})).map(|o| o.json).map_err(|e| e.message));
                }
                ui.separator();
                ui.strong("Numerical uncertainty from this grid family");
                match self.uncertainty.as_ref().unwrap() {
                    Ok(u) => {
                        for e in u["estimates"].as_array().into_iter().flatten() {
                            let rel = e["u_rel"].as_f64().map(|r| format!("± {:.1} %", r * 100.0)).unwrap_or_else(|| "no estimate".into());
                            ui.label(format!(
                                "{}: {} {rel} ({})",
                                e["goal"].as_str().unwrap_or(""),
                                fluidcraft_report::html::num(e["value"].as_f64().unwrap_or(f64::NAN)),
                                e["convergence"].as_str().unwrap_or("")
                            ))
                            .on_hover_text(e["rule"].as_str().unwrap_or(""));
                        }
                    }
                    Err(e) => {
                        ui.label(RichText::new(e).weak());
                    }
                }
            }
        });
        self.open = open;
        log
    }
}

#[cfg(test)]
mod tests {
    use super::{parse_values, Row, StudyWindow};
    use serde_json::json;

    #[test]
    fn values() {
        assert_eq!(parse_values("5, 10, 20").unwrap(), json!([5.0, 10.0, 20.0]));
        assert_eq!(parse_values("1 2;3").unwrap(), json!([1.0, 2.0, 3.0]));
        assert_eq!(parse_values("10..30 / 5").unwrap(), json!({"from": 10.0, "to": 30.0, "count": 5}));
        assert!(parse_values("").is_err());
        assert!(parse_values("ten").unwrap_err().contains("not a number"));
    }

    #[test]
    fn the_first_row_starts_around_the_cases_speed() {
        assert_eq!(Row::speed_row(30.0).values, "24, 30, 36");
        assert_eq!(Row::speed_row(10.0).values, "8, 10, 12");
        // a case without a speed gets the old example
        assert_eq!(Row::speed_row(0.0).values, "5, 10, 20");
        // a part's input takes the untouched row's place; one you changed stays
        let case = fluidcraft::case::Case::default();
        let mut w = StudyWindow::default();
        w.add_input("Part/x", &case);
        assert_eq!(w.rows.iter().map(|r| r.key.as_str()).collect::<Vec<_>>(), ["Part/x"]);
        let mut w = StudyWindow::default();
        w.rows[0].values = "1, 2".into();
        w.add_input("Part/x", &case);
        assert_eq!(w.rows.iter().map(|r| r.key.as_str()).collect::<Vec<_>>(), ["speed", "Part/x"]);
    }
}
