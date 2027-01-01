// SPDX-License-Identifier: AGPL-3.0-or-later
//! Import part…: the files picked, each with the unit its coordinates are in (preset to the
//! guess) and the size that makes, and whether each file or each solid of an STL file becomes a
//! part. It runs `geometry.import`, as an agent would.

use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft::parts::{file_has_unit, LengthUnit};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

/// One file picked.
pub struct Row {
    path: PathBuf,
    /// The unit of an STL file's coordinates, the guess until one is picked; none for a 3MF or
    /// STEP file, which carries its own.
    pub unit: Option<LengthUnit>,
    /// What was read: its size in its own units (in metres for a 3MF file; none for a STEP file,
    /// which SolidCraft reads on import) and the names of an STL file's solids; or why not.
    pub read: Result<(Option<[f64; 3]>, Vec<String>), String>,
    /// How closed an STL file's surface is (all its solids together); none for other files.
    closure: Option<fluidcraft::surfaceops::Closure>,
}

impl Row {
    pub fn new(path: PathBuf) -> Row {
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
        let mut closure = None;
        let read = match ext.as_str() {
            "stl" => fluidcraft::parts::stl_solids(&path).and_then(|solids| {
                let all: Vec<_> = solids.iter().flat_map(|(_, t)| t.iter().copied()).collect();
                closure = Some(fluidcraft::surfaceops::closure(&all));
                let s = size(solids.iter().flat_map(|(_, t)| t.iter())).ok_or_else(|| format!("{} has no triangles", name_of(&path)))?;
                Ok((Some(s), solids.into_iter().map(|(n, _)| n).collect()))
            }),
            "3mf" => fluidcraft::threemf::read(&path).map_err(|e| e.to_string()).map(|bodies| (size(bodies.iter().flat_map(|b| b.tris.iter())), vec![])),
            "step" | "stp" => Ok((None, vec![])),
            other => Err(format!("{}: FluidCraft reads STL, 3MF and STEP files, not .{other}. Export the part as STL or 3MF from your CAD or mesh program and import that.", name_of(&path))),
        };
        let unit = (!file_has_unit(&path)).then(|| match &read {
            Ok((Some(s), _)) => LengthUnit::guess(s.iter().copied().fold(0.0, f64::max)),
            _ => LengthUnit::M,
        });
        Row { path, unit, read, closure }
    }

    /// The size it makes, in words; or what is known instead.
    fn size_text(&self) -> String {
        self.size_in(self.unit)
    }

    /// [`Row::size_text`] with the coordinates in `unit` (none: the file's own).
    pub fn size_in(&self, unit: Option<LengthUnit>) -> String {
        match (&self.read, unit) {
            (Ok((Some(s), _)), u) => {
                let k = u.map_or(1.0, LengthUnit::metres);
                crate::quantity::sides(s.map(|v| v * k))
            }
            (Ok((None, _)), _) => "read by SolidCraft on import".into(),
            (Err(e), _) => e.clone(),
        }
    }

    /// Take an STL file to be in metres when it is no more than `metres` of its units large, else in mm.
    pub fn guess_beyond(&mut self, metres: f64) {
        if let (Some(unit), Ok((Some(s), _))) = (self.unit.as_mut(), &self.read) {
            *unit = LengthUnit::guess_beyond(s.iter().copied().fold(0.0, f64::max), metres);
        }
    }

    fn solids(&self) -> usize {
        self.read.as_ref().map_or(0, |(_, s)| s.len())
    }
}

/// The size of the box around triangles, if there are any.
fn size<'a>(tris: impl Iterator<Item = &'a [[f64; 3]; 3]>) -> Option<[f64; 3]> {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in tris.flatten() {
        for a in 0..3 {
            lo[a] = lo[a].min(v[a]);
            hi[a] = hi[a].max(v[a]);
        }
    }
    (lo[0] <= hi[0]).then(|| [0, 1, 2].map(|a| hi[a] - lo[a]))
}

fn name_of(p: &Path) -> String {
    p.file_name().map_or_else(|| p.display().to_string(), |n| n.to_string_lossy().into_owned())
}

/// The import dialog: open while it has files.
#[derive(Default)]
pub struct ImportDialog {
    rows: Vec<Row>,
    per_solid: bool,
}

impl ImportDialog {
    /// Show the dialog for the files picked, each read for its size and solids.
    pub fn open(&mut self, files: Vec<PathBuf>) {
        self.rows = files.into_iter().map(Row::new).collect();
        self.per_solid = false;
    }

    /// Whether the files take the place of the case's one part (one STL file, a part for the
    /// file, in a case not made of parts) rather than being added as parts of their own.
    fn replaces(&self, case: &Case) -> bool {
        matches!(self.rows.as_slice(), [r] if r.unit.is_some()) && !self.per_solid && case.tunnel.parts.is_empty()
    }

    /// The command that imports the files as picked: `geometry.import`.
    fn command(&self, case: &Case) -> (String, Value) {
        let params = if self.replaces(case) {
            json!({"path": self.rows[0].path, "unit": self.rows[0].unit})
        } else {
            let files: Vec<Value> = self.rows.iter().map(|r| json!({"path": r.path, "unit": r.unit})).collect();
            json!({"files": files, "parts": if self.per_solid { "per_solid" } else { "per_file" }})
        };
        ("geometry.import".to_string(), params)
    }

    /// Draw the dialog while it has files. Returns the command to run once Import is clicked.
    pub fn show(&mut self, ctx: &egui::Context, case: &Case) -> Option<(String, Value)> {
        if self.rows.is_empty() {
            return None;
        }
        // a case of the setup tree, not made of parts, takes one STL file
        let one_file = crate::setuptree::is_setup_case(case) && case.tunnel.parts.is_empty();
        let (mut run, mut cancel) = (None, false);
        let m = crate::modal::new(ctx, "import parts dialog").show(ctx, |ui| {
            ui.set_width(560.0);
            ui.label(RichText::new(if self.rows.len() == 1 { "Import a part" } else { "Import parts" }).size(18.0).strong());
            ui.add_space(4.0);
            ui.label("Pick the unit each STL file's coordinates are in: the size shows what it makes. CAD programs often write millimetres. A 3MF or STEP file carries its own unit.");
            ui.weak("Supported: STL (text or binary), 3MF and STEP. Not OBJ: export it as STL or 3MF first.");
            ui.add_space(6.0);
            egui::ScrollArea::vertical().id_salt("import parts files").max_height(260.0).show(ui, |ui| {
                egui::Grid::new("import parts grid").num_columns(4).striped(true).spacing([10.0, 6.0]).show(ui, |ui| {
                    ui.strong("File");
                    ui.strong("Unit");
                    ui.strong("Size");
                    ui.strong("Solids");
                    ui.end_row();
                    for (i, r) in self.rows.iter_mut().enumerate() {
                        ui.label(name_of(&r.path)).on_hover_text(r.path.display().to_string());
                        match &mut r.unit {
                            Some(u) => {
                                egui::ComboBox::from_id_salt(("import unit", i)).selected_text(u.label()).width(60.0).show_ui(ui, |ui| {
                                    for x in LengthUnit::ALL {
                                        ui.selectable_value(u, x, x.label());
                                    }
                                });
                            }
                            None => {
                                ui.weak("its own");
                            }
                        }
                        let size = r.size_text();
                        match &r.read {
                            Err(_) => ui.colored_label(crate::preflight::WARN, size),
                            Ok(_) => ui.label(size),
                        };
                        match r.solids() {
                            n if n > 1 => ui.label(n.to_string()),
                            _ => ui.weak("1"),
                        };
                        ui.end_row();
                    }
                });
            });
            ui.add_space(6.0);
            let several = self.rows.iter().any(|r| r.solids() > 1);
            ui.horizontal(|ui| {
                crate::app::field(ui, "Parts");
                ui.radio_value(&mut self.per_solid, false, "One part per file").on_hover_text("Each file is a part; the solids of an STL file are its surfaces");
                let r = ui
                    .add_enabled(several && !one_file, egui::RadioButton::new(self.per_solid, "One part per solid"))
                    .on_hover_text("Each solid of an STL file is a part of its own, named after the solid")
                    .on_disabled_hover_text("No STL file picked has more than one solid, or the case takes one file");
                if r.clicked() {
                    self.per_solid = true;
                }
            });
            if !several {
                self.per_solid = false;
            }
            // one line per STL file: closed, or how many open edges it has
            for r in self.rows.iter().filter(|r| r.read.is_ok()) {
                if let Some(c) = r.closure {
                    let line = if self.rows.len() > 1 { format!("{}: {}", name_of(&r.path), c.line()) } else { c.line() };
                    if c.open_edges == 0 && c.non_manifold_edges == 0 {
                        ui.weak(line);
                    } else {
                        ui.colored_label(crate::preflight::WARN, line);
                    }
                }
            }
            let problem = if let Some(r) = self.rows.iter().find(|r| r.read.is_err()) {
                Some(format!("{} cannot be read.", name_of(&r.path)))
            } else if one_file && (self.rows.len() > 1 || self.rows[0].unit.is_none()) {
                Some("This case is set up in the setup tree with one STL part: import one STL file, which takes its place.".to_string())
            } else {
                None
            };
            ui.add_space(4.0);
            match &problem {
                Some(p) => {
                    ui.colored_label(crate::preflight::WARN, p);
                }
                None if self.replaces(case) && !case.tunnel.stl.as_os_str().is_empty() => {
                    ui.weak(format!("It takes the place of the case's part, {}.", name_of(&case.tunnel.stl)));
                }
                None if case.tunnel.parts.is_empty() && !case.tunnel.stl.as_os_str().is_empty() => {
                    ui.weak("They are added to the case's parts; the case's part stays, as a part of its own.");
                }
                None => {}
            }
            ui.add_space(8.0);
            ui.separator();
            ui.horizontal(|ui| {
                if ui.add_enabled(problem.is_none(), egui::Button::new(RichText::new("Import").strong())).clicked() {
                    run = Some(self.command(case));
                }
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
            });
        });
        if run.is_some() || cancel || m.should_close() {
            self.rows.clear();
        }
        run
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fluidcraft-import-dialog-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// SET-15: each file starts in the unit guessed from its size, the size shows what the unit
    /// makes, and the files picked become one import: one STL file in place of the case's part,
    /// several as parts, a part per file or per solid.
    #[test]
    fn files_are_imported_with_a_unit_each() {
        let d = tmp("units");
        // a 200 mm ball (in mm) and a 0.1 m ball (in m), and a file with two solids
        let big = d.join("big.stl");
        fluidcraft::stl::write_stl(&big, &fluidcraft::stl::icosphere([0.0; 3], 100.0, 1)).unwrap();
        let small = d.join("small.stl");
        fluidcraft::stl::write_stl(&small, &fluidcraft::stl::icosphere([0.0; 3], 0.05, 1)).unwrap();
        let mut dialog = ImportDialog::default();
        dialog.open(vec![big.clone(), small.clone(), d.join("notes.txt")]);
        assert_eq!(dialog.rows[0].unit, Some(LengthUnit::Mm), "larger than 20 units: millimetres");
        assert_eq!(dialog.rows[1].unit, Some(LengthUnit::M));
        assert!(dialog.rows[0].size_text().starts_with("0.2 × "), "{}", dialog.rows[0].size_text());
        dialog.rows[0].unit = Some(LengthUnit::Um);
        assert!(dialog.rows[0].size_text().starts_with("0.0002 × "), "{}", dialog.rows[0].size_text());
        assert!(dialog.rows[2].read.is_err(), "not a part file");

        let case = Case::default();
        dialog.rows.pop();
        let (id, p) = dialog.command(&case);
        assert_eq!(id, "geometry.import");
        assert_eq!(p["files"][0]["unit"], "um");
        assert_eq!(p["files"][1]["unit"], "m");
        assert_eq!(p["parts"], "per_file");
        dialog.rows.pop();
        let (_, p) = dialog.command(&case);
        assert_eq!((p["path"].as_str(), &p["unit"]), (big.to_str(), &json!("um")), "one STL file takes the place of the case's part: {p}");

        // drawn: the files, their units and sizes, and the choice of parts
        let ctx = egui::Context::default();
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(900.0, 700.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| assert!(dialog.show(ui.ctx(), &case).is_none(), "nothing clicked"));
            text.clear();
            fn walk(s: &egui::Shape, out: &mut Vec<String>) {
                match s {
                    egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                    _ => {}
                }
            }
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        for t in ["big.stl", "µm", "One part per file", "One part per solid", "Import"] {
            assert!(text.iter().any(|x| x == t), "{t}: {text:?}");
        }
        assert!(text.iter().any(|x| x.starts_with("0.0002 × ")), "{text:?}");
        assert!(text.iter().any(|x| x.ends_with("Surface is closed")), "{text:?}");
        assert!(text.iter().any(|x| x.starts_with("Supported: STL")), "{text:?}");
        std::fs::remove_dir_all(&d).ok();
    }
}
