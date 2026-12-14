// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tools > Tables in Studio. An extracted table's tab shows its rows (X, Y, Z and a column per
//! field, headed with their units) with Extract, Copy and Export CSV…; its panel sets what it
//! reads: the boundaries and derived parts, the fields, where the rows are (face centres, cell
//! centres or vertices) and which solution. Every change goes through `object.set`, the rows
//! through `table.extract` and the files through `table.export`, as an agent's would. A file
//! table's tab shows the rows it read from its file, with Reload file, Copy and Export CSV…
//! (its panel is [`crate::tableprops`]).

use crate::scene_editor::Context;
use eframe::egui::{self, RichText};
use fluidcraft_case::scene::FieldRef;
use fluidcraft_case::table::{ExtractAt, Table};
use serde_json::Value;
use std::collections::HashMap;
use std::time::{Duration, Instant};

/// The rows a table gave when it was last extracted.
pub struct Extracted {
    /// Headings with their units ("Pressure [Pa]").
    pub columns: Vec<String>,
    /// A value per column, None where a field has none.
    pub rows: Vec<Vec<Option<f64>>>,
    /// The solution they were read from, in words.
    pub source: String,
    pub notes: Vec<String>,
}

impl Extracted {
    /// A file table's rows as the case holds them.
    pub fn of_file(t: &Table) -> Extracted {
        Extracted {
            columns: t.columns.iter().map(|c| if c.unit.is_empty() { c.name.clone() } else { format!("{} [{}]", c.name, c.unit) }).collect(),
            rows: t.rows.iter().map(|r| r.iter().map(|v| (!v.is_nan()).then_some(*v)).collect()).collect(),
            source: if t.source.is_empty() { t.file.display().to_string() } else { t.source.clone() },
            notes: vec![],
        }
    }

    fn from_json(v: &Value) -> Extracted {
        let strings = |k: &str| v[k].as_array().into_iter().flatten().filter_map(|x| x.as_str().map(str::to_string)).collect::<Vec<_>>();
        let rows = v["rows"].as_array().into_iter().flatten().map(|r| r.as_array().into_iter().flatten().map(Value::as_f64).collect()).collect();
        Extracted { columns: strings("columns"), rows, source: v["source"].as_str().unwrap_or_default().to_string(), notes: strings("notes") }
    }

    /// The headings and rows, `sep` between the values (a tab pastes into a spreadsheet).
    pub fn text(&self, sep: char) -> String {
        let mut out = self.columns.join(&sep.to_string());
        out.push('\n');
        for r in &self.rows {
            out.push_str(&r.iter().map(|v| v.map(|x| x.to_string()).unwrap_or_default()).collect::<Vec<_>>().join(&sep.to_string()));
            out.push('\n');
        }
        out
    }
}

/// What a table's tab asks Studio to do.
pub enum Asked {
    /// Read the rows again (table.extract).
    Extract,
    /// Read a file table's file again (table.reload).
    Reload,
    /// Pick a CSV file and write the rows (table.export).
    Export,
    /// Pick a file name and write one CSV file per saved step of the run.
    ExportEveryStep,
    /// Say this in the status bar.
    Info(String),
}

/// The tables' tabs: what each table gave when it was last extracted.
#[derive(Default)]
pub struct Tables {
    views: HashMap<String, (Table, Result<Extracted, String>)>,
    /// The runs with saved fields and their saved steps, for the Solution picker.
    runs: Option<(Instant, Vec<(u32, Vec<u64>)>)>,
}

impl Tables {
    /// Whether table `t` is to be extracted: never yet, or its settings changed since. A file
    /// table never is: its rows are in the case.
    pub fn stale(&self, t: &Table) -> bool {
        t.extract.is_some() && self.views.get(&t.name).is_none_or(|(made, _)| made != t)
    }

    /// Keep what `table.extract` gave for `t`.
    pub fn set(&mut self, t: &Table, r: Result<Value, String>) {
        self.views.insert(t.name.clone(), (t.clone(), r.map(|v| Extracted::from_json(&v))));
    }

    /// The runs with saved states and their saved steps, looked up every few seconds.
    pub fn runs(&mut self, s: &fluidcraft_api::Session) -> &[(u32, Vec<u64>)] {
        if self.runs.as_ref().is_none_or(|(t, _)| t.elapsed() > Duration::from_secs(3)) {
            let mut v: Vec<(u32, Vec<u64>)> = vec![];
            if let Ok(l) = fluidcraft_api::states::list(&s.output_dir()) {
                for st in &l.states {
                    let (Some(run), Some(step)) = (st.run, st.step) else { continue };
                    match v.iter_mut().find(|(r, _)| *r == run) {
                        Some((_, steps)) => {
                            if !steps.contains(&step) {
                                steps.push(step);
                            }
                        }
                        None => v.push((run, vec![step])),
                    }
                }
            }
            for (_, steps) in &mut v {
                steps.sort();
            }
            v.sort_by_key(|x| std::cmp::Reverse(x.0));
            self.runs = Some((Instant::now(), v));
        }
        self.runs.as_ref().map(|x| x.1.as_slice()).unwrap_or_default()
    }

    /// The tab of table `t`: its buttons, where its rows came from and the rows.
    pub fn ui(&mut self, ui: &mut egui::Ui, t: &Table) -> Option<Asked> {
        let Some(x) = t.extraction() else { return file_ui(ui, t) };
        let mut asked = None;
        let view = self.views.get(&t.name).map(|(_, r)| r);
        let rows = view.and_then(|r| r.as_ref().ok());
        ui.horizontal(|ui| {
            if ui.button("Extract").on_hover_text("Read the rows again from the solution (table.extract)").clicked() {
                asked = Some(Asked::Extract);
            }
            let some = rows.is_some_and(|r| !r.rows.is_empty());
            if ui.add_enabled(some, egui::Button::new("Copy")).on_hover_text("Copy the rows with their headings, tab-separated: they paste into a spreadsheet as rows and columns").clicked() {
                if let Some(r) = rows {
                    ui.ctx().copy_text(r.text('\t'));
                    asked = Some(Asked::Info(format!("copied {} rows of \"{}\"", r.rows.len(), t.name)));
                }
            }
            if ui.button("Export CSV…").on_hover_text("Write the rows to a CSV file, with the units in the headings (table.export)").clicked() {
                asked = Some(Asked::Export);
            }
            if ui.button("Export every saved step…").on_hover_text("One CSV file per step the run saved, numbered by step: name_000100.csv, …").clicked() {
                asked = Some(Asked::ExportEveryStep);
            }
            ui.separator();
            match view {
                Some(Ok(r)) => {
                    ui.weak(format!("{} rows at {} from {}", r.rows.len(), x.at.label().to_lowercase(), r.source));
                }
                Some(Err(_)) => {}
                None => {
                    ui.weak("Not extracted yet.");
                }
            };
        });
        match view {
            Some(Err(e)) => {
                ui.separator();
                ui.colored_label(ui.visuals().warn_fg_color, e);
                ui.weak("Its settings are in the panel when you select it in the tree.");
                return asked;
            }
            Some(Ok(r)) => {
                for n in &r.notes {
                    ui.colored_label(ui.visuals().warn_fg_color, n);
                }
                ui.separator();
                rows_ui(ui, r);
            }
            None => {}
        }
        asked
    }
}

/// A file table's tab: Reload file, Copy, Export CSV… and the rows it read from its file.
fn file_ui(ui: &mut egui::Ui, t: &Table) -> Option<Asked> {
    let mut asked = None;
    let r = Extracted::of_file(t);
    ui.horizontal(|ui| {
        let r_btn = ui.add_enabled(!t.source.is_empty(), egui::Button::new("Reload file")).on_hover_text("Read the file again: the rows are replaced and plots that draw the table follow (table.reload)");
        if r_btn.clicked() {
            asked = Some(Asked::Reload);
        }
        if ui.add_enabled(!r.rows.is_empty(), egui::Button::new("Copy")).on_hover_text("Copy the rows with their headings, tab-separated: they paste into a spreadsheet as rows and columns").clicked() {
            ui.ctx().copy_text(r.text('\t'));
            asked = Some(Asked::Info(format!("copied {} rows of \"{}\"", r.rows.len(), t.name)));
        }
        if ui.button("Export CSV…").on_hover_text("Write the rows to a CSV file, with the units in the headings (table.export)").clicked() {
            asked = Some(Asked::Export);
        }
        ui.separator();
        ui.weak(format!("{} rows from {}", r.rows.len(), r.source));
    });
    ui.separator();
    rows_ui(ui, &r);
    asked
}

/// A number for the table: seven significant digits.
fn number(v: f64) -> String {
    let a = v.abs();
    if v == 0.0 {
        "0".into()
    } else if (1e-3..1e7).contains(&a) {
        let decimals = (6 - a.log10().floor() as i32).max(0) as usize;
        format!("{v:.decimals$}")
    } else {
        format!("{v:.6e}")
    }
}

/// The rows; only those in view are laid out, so a long table scrolls smoothly.
fn rows_ui(ui: &mut egui::Ui, r: &Extracted) {
    let row_h = ui.text_style_height(&egui::TextStyle::Monospace) + 4.0;
    let widths: Vec<f32> = r.columns.iter().map(|h| (h.chars().count().max(13) as f32) * 7.5 + 10.0).collect();
    egui::ScrollArea::horizontal().id_salt("table across").show(ui, |ui| {
        ui.vertical(|ui| {
            ui.horizontal(|ui| {
                for (h, w) in r.columns.iter().zip(&widths) {
                    ui.add_sized([*w, row_h], egui::Label::new(RichText::new(h).strong()));
                }
            });
            ui.separator();
            egui::ScrollArea::vertical().id_salt("table rows").auto_shrink([false, false]).show_rows(ui, row_h, r.rows.len(), |ui, range| {
                for row in &r.rows[range] {
                    ui.horizontal(|ui| {
                        for (v, w) in row.iter().zip(&widths) {
                            let l = ui.add_sized([*w, row_h], egui::Label::new(RichText::new(v.map(number).unwrap_or_default()).monospace()));
                            if let Some(v) = v {
                                l.on_hover_text(format!("{v}"));
                            }
                        }
                    });
                }
            });
        });
    });
}

/// What a table reads, in a line: "Pressure, Velocity: x on Inlet, at face centres"; a file
/// table's rows and columns: "3 rows, columns t, Drag".
pub fn describe(t: &Table) -> String {
    let Some(x) = t.extraction() else {
        return format!("{} rows, columns {}", t.rows.len(), t.columns.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "));
    };
    let fields: Vec<String> = x.fields.iter().map(FieldRef::label).collect();
    let on = if x.parts.is_empty() { "no parts yet".to_string() } else { x.parts.join(", ") };
    format!("{} on {on}, at {}", if fields.is_empty() { "no fields yet".to_string() } else { fields.join(", ") }, x.at.label().to_lowercase())
}

/// The settings of table `t`: its parts (the setup's boundaries, the derived parts, other
/// surfaces of the solution), its fields, where the rows are and which solution. Returns the
/// table changed, for `object.set`.
pub fn props(ui: &mut egui::Ui, t: &Table, cx: &Context, boundaries: &[String], runs: &[(u32, Vec<u64>)]) -> Option<Table> {
    let mut n = t.clone();
    let x = n.extraction_mut()?;
    ui.label(RichText::new("Parts").strong()).on_hover_text("The boundaries and derived parts whose values the table reads, their rows one after the other");
    let toggle = |ui: &mut egui::Ui, parts: &mut Vec<String>, name: &str, text: String| {
        let mut on = parts.iter().any(|p| p == name);
        if ui.checkbox(&mut on, text).changed() {
            if on {
                parts.push(name.to_string());
            } else {
                parts.retain(|p| p != name);
            }
        }
    };
    ui.indent("table parts", |ui| {
        if !boundaries.is_empty() {
            ui.label(RichText::new("Boundaries").weak().small());
            for b in boundaries {
                toggle(ui, &mut x.parts, b, b.clone());
            }
        }
        if !cx.parts.is_empty() {
            ui.label(RichText::new("Derived parts").weak().small());
            for (p, label, _) in cx.parts {
                toggle(ui, &mut x.parts, p, format!("{p}  ({})", label.to_lowercase()));
            }
        }
        // what it names that is neither (a surface of the solution, a part gone since)
        let known = |p: &String| boundaries.contains(p) || cx.parts.iter().any(|d| d.0 == *p);
        let others: Vec<String> = x.parts.iter().filter(|p| !known(p)).cloned().collect();
        for p in others {
            toggle(ui, &mut x.parts, &p, format!("{p}  (not a boundary or derived part of the case)"));
        }
        if boundaries.is_empty() && cx.parts.is_empty() {
            ui.weak("The case has no boundaries or derived parts yet.");
        }
    });
    ui.add_space(4.0);
    ui.label(RichText::new("Fields").strong()).on_hover_text("A column each, after X, Y and Z: any field of the solution, derived fields and your field functions; a vector by its component or its magnitude");
    let mut remove = None;
    for (i, f) in x.fields.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            crate::scene_editor::field_picker(ui, &format!("table field {i}"), f, cx, false, true);
            if ui.small_button("Remove").on_hover_text("Leave this column out").clicked() {
                remove = Some(i);
            }
        });
    }
    if let Some(i) = remove {
        x.fields.remove(i);
    }
    if ui.button("Add a field").on_hover_text("Another column").clicked() {
        let next = cx.catalog.iter().find(|i| i.error.is_none() && !x.fields.iter().any(|f| f.name == i.name)).map_or("Pressure".to_string(), |i| i.name.clone());
        x.fields.push(FieldRef::new(next));
    }
    ui.add_space(4.0);
    egui::Grid::new("table where").num_columns(2).show(ui, |ui| {
        ui.label("Values at").on_hover_text("Face centres: a boundary's faces, a derived surface's pieces (one per cell it cuts). Cell centres: the cells beside a boundary or that a part passes through, with their own values. Vertices: the corners, with the values the scenes colour them by.");
        egui::ComboBox::from_id_salt("table at").selected_text(x.at.label()).show_ui(ui, |ui| {
            for a in ExtractAt::ALL {
                ui.selectable_value(&mut x.at, a, a.label());
            }
        });
        ui.end_row();
        ui.label("Solution").on_hover_text("The fields the rows are read from");
        let run_text = |r: Option<u32>| r.map_or_else(|| "The solution shown".to_string(), |r| format!("Run {r}"));
        egui::ComboBox::from_id_salt("table run").selected_text(run_text(x.run)).show_ui(ui, |ui| {
            let r = ui.selectable_label(x.run.is_none(), run_text(None)).on_hover_text("The saved state opened, else the run in memory, else the latest saved fields");
            if r.clicked() {
                (x.run, x.step) = (None, None);
            }
            for (run, _) in runs {
                if ui.selectable_label(x.run == Some(*run), run_text(Some(*run))).clicked() && x.run != Some(*run) {
                    (x.run, x.step) = (Some(*run), None);
                }
            }
        });
        ui.end_row();
        if let Some(run) = x.run {
            ui.label("Step");
            let step_text = |s: Option<u64>| s.map_or_else(|| "Latest saved".to_string(), |s| format!("Step {s}"));
            egui::ComboBox::from_id_salt("table step").selected_text(step_text(x.step)).show_ui(ui, |ui| {
                ui.selectable_value(&mut x.step, None, step_text(None));
                for s in runs.iter().find(|r| r.0 == run).map(|r| r.1.as_slice()).unwrap_or_default().iter().rev() {
                    ui.selectable_value(&mut x.step, Some(*s), step_text(Some(*s)));
                }
            });
            ui.end_row();
        }
    });
    ui.add_space(4.0);
    ui.weak("Open the table (double-click it) to see its rows, copy them or export them as CSV.");
    (n != *t).then_some(n)
}
