// SPDX-License-Identifier: AGPL-3.0-or-later
//! File > Export flow field…: the flow field for ParaView from any solution: the run in memory,
//! the saved state opened, or a saved state of any run (its latest, a step, or every saved step
//! as a time series), as STAR-CCM+ exports any saved state and Fluent any data file it read. The
//! window only gathers the choices: the export itself is the `export.vtk` command, as an agent
//! runs it.

use eframe::egui;
use fluidcraft_api::states::{self, Listing, SavedState, StateKind};
use fluidcraft_api::Session;
use fluidcraft_post::{FieldInfo, FieldKind, FieldSet, Origin};
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::path::PathBuf;

/// Which saved step of a run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Step {
    Latest,
    At(u64),
    /// Every saved step: a time series with a .pvd collection.
    All,
}

/// The solution to write.
#[derive(Clone, Debug, PartialEq)]
enum Pick {
    /// What the scenes show now: the saved state opened, else the run in memory.
    Current,
    /// A run of the case's output folder.
    Run(u32, Step),
    /// One saved state of any folder (the saved-states list's Export for ParaView).
    File { state: SavedState, folder: PathBuf },
}

pub struct ExportWindow {
    pub open: bool,
    pick: Pick,
    listing: Option<Listing>,
    listed: Option<std::time::Instant>,
    /// Write only the fields ticked in `chosen` (else every field the solver saved).
    pick_fields: bool,
    chosen: BTreeSet<String>,
    /// Write the case's derived parts as .vtp files beside the flow field.
    parts: bool,
    /// Write the field scenes' streamlines as lines too.
    streamlines: bool,
    /// Surfaces also as STL.
    stl: bool,
}

impl Default for ExportWindow {
    fn default() -> Self {
        ExportWindow { open: false, pick: Pick::Current, listing: None, listed: None, pick_fields: false, chosen: BTreeSet::new(), parts: false, streamlines: false, stl: false }
    }
}

impl ExportWindow {
    /// The saved states of the case's output folder, listed again every few seconds (runs go on
    /// writing them).
    fn refresh(&mut self, s: &Session) {
        if self.listed.is_none_or(|t| t.elapsed().as_secs_f64() > 3.0) {
            self.listing = states::list(&s.output_dir()).ok();
            self.listed = Some(std::time::Instant::now());
        }
    }

    /// Whether there is anything to export: a run in memory, a saved state opened, or a saved
    /// state of a run.
    pub fn available(&mut self, s: &Session) -> bool {
        self.refresh(s);
        s.run.is_some() || s.opened.is_some() || self.listing.as_ref().is_some_and(|l| !l.states.is_empty())
    }

    /// Open the window on what the scenes show now (or, without that, the latest saved state).
    pub fn open_current(&mut self, s: &Session) {
        self.open = true;
        self.listed = None;
        self.refresh(s);
        self.pick = if s.run.is_some() || s.opened.is_some() {
            Pick::Current
        } else {
            match self.listing.as_ref().and_then(|l| l.runs.last()) {
                Some(r) => Pick::Run(r.run, Step::Latest),
                None => Pick::Current,
            }
        };
    }

    /// Open the window on one saved state (of the case's runs, or of another folder).
    pub fn open_state(&mut self, state: SavedState, folder: PathBuf, own: bool) {
        self.open = true;
        self.listed = None;
        self.pick = match (own, state.run, state.step) {
            (true, Some(r), Some(n)) => Pick::Run(r, Step::At(n)),
            _ => Pick::File { state, folder },
        };
    }

    /// The parameters of `export.vtk` for what is picked, without the path. `catalog` orders the
    /// fields ticked.
    fn params(&self, s: &Session, catalog: &[FieldInfo]) -> Value {
        let mut p = match &self.pick {
            Pick::Current => json!({}),
            Pick::Run(r, Step::Latest) => json!({ "run": r, "step": "latest" }),
            Pick::Run(r, Step::At(n)) => json!({ "run": r, "step": n }),
            Pick::Run(r, Step::All) => json!({ "run": r, "step": "all" }),
            Pick::File { state, folder } => json!({ "file": state.file, "folder": folder }),
        };
        if self.pick_fields {
            let names: Vec<&str> = catalog.iter().map(|i| i.name.as_str()).filter(|n| self.chosen.contains(*n)).collect();
            p["fields"] = json!(names);
        }
        let mut parts: Vec<String> = vec![];
        if self.parts {
            parts.extend(s.case.derived_parts.iter().map(|d| d.name.clone()));
        }
        if self.streamlines {
            parts.extend(fluidcraft_api::export::streamline_names(&s.case));
        }
        if !parts.is_empty() {
            p["parts"] = json!(parts);
            if self.stl {
                p["stl"] = json!(true);
            }
        }
        p
    }

    /// The fields the picked solution can give: its solver fields (from the saved state's file,
    /// or the fields at hand), the derived fields they allow and the case's field functions.
    fn catalog(&self, s: &Session, now: Option<&FieldSet>) -> Vec<FieldInfo> {
        let state = match &self.pick {
            Pick::Current => None,
            Pick::File { state, .. } => Some(state.clone()),
            Pick::Run(r, step) => self.listing.as_ref().and_then(|l| {
                let of_run = l.states.iter().filter(|st| st.run == Some(*r));
                match step {
                    Step::At(n) => of_run.filter(|st| st.step == Some(*n)).min_by_key(|st| st.kind != StateKind::Fields).cloned(),
                    _ => of_run.max_by(|a, b| a.time.total_cmp(&b.time).then((b.kind != StateKind::Fields).cmp(&(a.kind != StateKind::Fields)))).cloned(),
                }
            }),
        };
        let saved: Option<Vec<(String, String, FieldKind)>> = state.filter(|st| st.kind == StateKind::Fields).and_then(|st| fluidcraft_post::io::read_header(&st.file).ok()).map(|h| {
            let mut v: Vec<(String, String, FieldKind)> = vec![];
            for f in h.zones.iter().flat_map(|z| &z.fields) {
                if !v.iter().any(|x| x.0 == f.name) {
                    v.push((f.name.clone(), f.unit.clone(), f.kind.into()));
                }
            }
            v
        });
        match saved {
            Some(v) => {
                let solver: Vec<(&str, &str, FieldKind)> = v.iter().map(|(n, u, k)| (n.as_str(), u.as_str(), *k)).collect();
                fluidcraft_post::derived::planned_catalog(&solver, &fluidcraft_api::scenes::functions(&s.case))
            }
            None => fluidcraft_api::scenes::catalog(&s.case, now.filter(|_| self.pick == Pick::Current)),
        }
        .into_iter()
        .filter(|i| i.error.is_none() && !fluidcraft_case::particles::TRACK_QUANTITIES.iter().any(|q| q.0 == i.name))
        .collect()
    }

    /// The fields and parts to write.
    fn contents(&mut self, ui: &mut egui::Ui, s: &Session, catalog: &[FieldInfo]) {
        ui.horizontal(|ui| {
            ui.label("Fields");
            ui.radio_value(&mut self.pick_fields, false, "Every field the solver saved");
            ui.radio_value(&mut self.pick_fields, true, "Pick fields").on_hover_text("Derived fields (vorticity, Q-criterion, pressure coefficient, …) and field functions are computed before they are written");
        });
        if self.pick_fields {
            if self.chosen.is_empty() {
                self.chosen.extend(catalog.iter().filter(|i| i.origin == Origin::Solver).map(|i| i.name.clone()));
            }
            egui::ScrollArea::vertical().max_height(200.0).id_salt("export_fields").show(ui, |ui| {
                for origin in [Origin::Solver, Origin::Derived, Origin::Function] {
                    let of: Vec<&FieldInfo> = catalog.iter().filter(|i| i.origin == origin).collect();
                    if of.is_empty() {
                        continue;
                    }
                    ui.weak(match origin {
                        Origin::Solver => "From the solver",
                        Origin::Derived => "Derived fields",
                        Origin::Function => "Field functions",
                    });
                    for i in of {
                        let mut on = self.chosen.contains(&i.name);
                        let label = if i.unit.is_empty() { i.name.clone() } else { format!("{} [{}]", i.name, i.unit) };
                        if ui.checkbox(&mut on, label).on_hover_text(&i.description).changed() {
                            if on {
                                self.chosen.insert(i.name.clone());
                            } else {
                                self.chosen.remove(&i.name);
                            }
                        }
                    }
                }
            });
        }
        ui.add_space(4.0);
        let n = s.case.derived_parts.len();
        let why = (n == 0).then_some("The case has no derived parts: add one under Derived parts");
        ui.add_enabled(n > 0, egui::Checkbox::new(&mut self.parts, format!("Include derived parts ({n})")))
            .on_hover_text("Each derived part as a .vtp file next to the flow field: sections, isosurfaces and thresholds as surfaces, line probes as lines, point probes as points, with the same fields at their points")
            .on_disabled_hover_text(why.unwrap_or_default());
        let lines = fluidcraft_api::export::streamline_names(&s.case).len();
        ui.add_enabled(lines > 0, egui::Checkbox::new(&mut self.streamlines, format!("Include the scenes' streamlines ({lines})")))
            .on_hover_text("The streamlines of every field scene, as lines with the fields along them (.vtp)")
            .on_disabled_hover_text("No field scene draws streamlines");
        ui.add_enabled(self.parts || self.streamlines, egui::Checkbox::new(&mut self.stl, "Surfaces also as STL (for CAD)")).on_hover_text("Each surface part also as an STL file, in metres: an isosurface for CAD, for example");
    }

    /// Show the window. Returns the parameters of `export.vtk` (with the path picked) when Export
    /// was pressed.
    pub fn show(&mut self, ctx: &egui::Context, s: &Session, now: Option<&FieldSet>) -> Option<Value> {
        if !self.open {
            return None;
        }
        self.refresh(s);
        let catalog = self.catalog(s, now);
        let mut go = false;
        let mut open = self.open;
        crate::modal::window(ctx, "Export flow field").open(&mut open).default_width(480.0).show(ctx, |ui| {
            ui.label("Write the flow field for ParaView: every cell with its fields (.vtu; a .vtm groups several zones). Any saved state of any run can be written, also with no run in memory, and every saved step of a run as a time series that ParaView plays (.pvd). (STAR-CCM+: export of a saved state; Fluent: File > Export > Solution Data)");
            ui.add_space(6.0);
            egui::Grid::new("export_source").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                ui.label("Solution");
                let current = match &s.opened {
                    Some(o) => format!("The saved state opened ({})", o.state.describe()),
                    None if s.run.is_some() => "The run in memory".to_string(),
                    None => "No run in memory".to_string(),
                };
                let runs: Vec<(u32, String)> = self.listing.as_ref().map_or(vec![], |l| {
                    l.runs.iter().filter(|r| l.states.iter().any(|st| st.run == Some(r.run))).map(|r| (r.run, format!("Run {} ({}, {})", r.run, r.solver, r.state))).collect()
                });
                let text = match &self.pick {
                    Pick::Current => current.clone(),
                    Pick::Run(r, _) => runs.iter().find(|x| x.0 == *r).map_or_else(|| format!("Run {r}"), |x| x.1.clone()),
                    Pick::File { state, .. } => state.file.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(),
                };
                egui::ComboBox::from_id_salt("export_run").selected_text(text).width(300.0).show_ui(ui, |ui| {
                    if s.run.is_some() || s.opened.is_some() {
                        ui.selectable_value(&mut self.pick, Pick::Current, current);
                    }
                    for (r, label) in &runs {
                        let on = matches!(self.pick, Pick::Run(x, _) if x == *r);
                        if ui.selectable_label(on, label).clicked() && !on {
                            self.pick = Pick::Run(*r, Step::Latest);
                        }
                    }
                });
                ui.end_row();
                if let Pick::Run(r, step) = self.pick {
                    ui.label("Step");
                    let saved: Vec<&SavedState> = self.listing.as_ref().map_or(vec![], |l| l.states.iter().filter(|st| st.run == Some(r) && st.step.is_some()).collect());
                    let label = |st: &SavedState| format!("Step {}, t = {:.4} s ({})", st.step.unwrap_or_default(), st.time, st.kind.label());
                    let text = match step {
                        Step::Latest => "Latest saved".to_string(),
                        Step::At(n) => saved.iter().find(|st| st.step == Some(n)).map_or_else(|| format!("Step {n}"), |st| label(st)),
                        Step::All => "Every saved step (time series)".to_string(),
                    };
                    let mut pick = step;
                    egui::ComboBox::from_id_salt("export_step").selected_text(text).width(300.0).show_ui(ui, |ui| {
                        ui.selectable_value(&mut pick, Step::Latest, "Latest saved");
                        ui.selectable_value(&mut pick, Step::All, "Every saved step (time series)").on_hover_text("One file per saved step and a .pvd collection with their times: ParaView plays it as a time series");
                        for st in saved.iter().rev() {
                            ui.selectable_value(&mut pick, Step::At(st.step.unwrap_or_default()), label(st));
                        }
                    });
                    self.pick = Pick::Run(r, pick);
                    ui.end_row();
                }
                if let Pick::File { state, folder } = &self.pick {
                    ui.label("Saved state");
                    ui.label(state.describe()).on_hover_text(folder.display().to_string());
                    ui.end_row();
                }
            });
            ui.add_space(6.0);
            ui.separator();
            self.contents(ui, s, &catalog);
            ui.separator();
            let ready = match &self.pick {
                Pick::Current => s.run.is_some() || s.opened.is_some(),
                _ => true,
            } && !(self.pick_fields && self.chosen.is_empty());
            ui.horizontal(|ui| {
                let b = ui.add_enabled(ready, egui::Button::new("Export…")).on_disabled_hover_text("Pick a run whose saved states to write (no run in memory), and at least one field");
                if b.clicked() {
                    go = true;
                }
            });
        });
        self.open = open;
        if !go {
            return None;
        }
        let series = matches!(self.pick, Pick::Run(_, Step::All));
        // a lattice Boltzmann run in memory is written by its solver as a legacy VTK file
        let legacy = self.pick == Pick::Current && s.opened.is_none() && s.run.as_ref().is_some_and(|r| r.spec.fv.is_none()) && !self.pick_fields && !self.parts && !self.streamlines;
        let (filter, ext, name) = match (series, legacy) {
            (true, _) => ("ParaView time series", "pvd", "flow.pvd"),
            (false, true) => ("VTK", "vtk", "flow.vtk"),
            (false, false) => ("VTK", "vtu", "flow.vtu"),
        };
        let mut dlg = rfd::FileDialog::new().add_filter(filter, &[ext]).set_file_name(name);
        if let Some(d) = s.case_path.as_ref().and_then(|p| p.parent()) {
            dlg = dlg.set_directory(d);
        }
        let path = dlg.save_file()?;
        let mut p = self.params(s, &catalog);
        p["path"] = json!(path);
        Some(p)
    }
}
